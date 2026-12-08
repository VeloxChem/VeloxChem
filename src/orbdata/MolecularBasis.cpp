//
//                                   VELOXCHEM
//              ----------------------------------------------------
//                          An Electronic Structure Code
//
//  SPDX-License-Identifier: BSD-3-Clause
//
//  Copyright VeloxChem developers
//
//  Redistribution and use in source and binary forms, with or without modification,
//  are permitted provided that the following conditions are met:
//
//  1. Redistributions of source code must retain the above copyright notice, this
//     list of conditions and the following disclaimer.
//  2. Redistributions in binary form must reproduce the above copyright notice,
//     this list of conditions and the following disclaimer in the documentation
//     and/or other materials provided with the distribution.
//  3. Neither the name of the copyright holder nor the names of its contributors
//     may be used to endorse or promote products derived from this software without
//     specific prior written permission.
//
//  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
//  ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
//  WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
//  DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
//  FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
//  DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
//  SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
//  HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
//  LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
//  OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

#include "MolecularBasis.hpp"

#include <algorithm>
#include <numeric>
#include <ranges>
#include <sstream>

#include "ChemicalElement.hpp"
#include "ErrorHandler.hpp"
#include "StringFormat.hpp"
#include "TensorComponents.hpp"
#include "TensorLabels.hpp"

CMolecularBasis::CMolecularBasis()

    : _basis_sets{}

    , _indices{}
{
}

CMolecularBasis::CMolecularBasis(const std::vector<CAtomBasis> &basis_sets, const std::vector<int> &indices)

    : _basis_sets(basis_sets)

    , _indices(indices)
{
}

CMolecularBasis::CMolecularBasis(const CMolecularBasis &other)

    : _basis_sets(other._basis_sets)

    , _indices(other._indices)
{
}

CMolecularBasis::CMolecularBasis(CMolecularBasis &&other) noexcept

    : _basis_sets(std::move(other._basis_sets))

    , _indices(std::move(other._indices))
{
}

auto
CMolecularBasis::operator=(const CMolecularBasis &other) -> CMolecularBasis &
{
    _basis_sets = other._basis_sets;

    _indices = other._indices;

    return *this;
}

auto
CMolecularBasis::operator=(CMolecularBasis &&other) noexcept -> CMolecularBasis &
{
    if (this != &other)
    {
        _basis_sets = std::move(other._basis_sets);

        _indices = std::move(other._indices);
    }

    return *this;
}

auto
CMolecularBasis::operator==(const CMolecularBasis &other) const -> bool
{
    if (_indices != other._indices)
    {
        return false;
    }
    else
    {
        return _basis_sets == other._basis_sets;
    }
}

auto
CMolecularBasis::operator!=(const CMolecularBasis &other) const -> bool
{
    return !(*this == other);
}

auto
CMolecularBasis::add(const CAtomBasis &basis) -> void
{
    // An atom basis is reused only when it equals the one added, ECP included.
    // MolecularBasis.read gives a ghost atom (Bq_I) the identifier, name and
    // functions of its element but no ECP, so it does not share the atom basis
    // of a real atom of that element that has an ECP.
    auto pos = std::ranges::find_if(_basis_sets, [&](const auto &abas) { return abas == basis; });

    if (pos == _basis_sets.end())
    {
        _indices.push_back(static_cast<int>(_basis_sets.size()));

        _basis_sets.push_back(basis);
    }
    else
    {
        _indices.push_back(static_cast<int>(std::distance(_basis_sets.begin(), pos)));
    }
}

auto
CMolecularBasis::reduce_to_valence_basis() const -> CMolecularBasis
{
    std::vector<CAtomBasis> rbasis_sets;

    rbasis_sets.reserve(_basis_sets.size());

    std::ranges::transform(_basis_sets, std::back_inserter(rbasis_sets), [](const auto &abas) { return abas.reduce_to_valence_basis(); });

    return CMolecularBasis(rbasis_sets, _indices);
}

auto
CMolecularBasis::slice(const std::vector<int> &atoms) const -> CMolecularBasis
{
    CMolecularBasis mbasis;

    std::ranges::for_each(atoms, [&](const int i) { mbasis.add(_basis_sets[_indices.at(i)]); });

    return mbasis;
}

auto
CMolecularBasis::basis_groups() const -> std::vector<CAtomBasisGroup>
{
    std::vector<std::vector<int>> atoms(_basis_sets.size());

    std::ranges::for_each(std::views::iota(0, static_cast<int>(_indices.size())), [&](const int i) { atoms[_indices[i]].push_back(i); });

    std::vector<CAtomBasisGroup> groups;

    groups.reserve(_basis_sets.size());

    std::ranges::for_each(std::views::iota(size_t{0}, _basis_sets.size()),
                          [&](const auto i) { groups.push_back(CAtomBasisGroup(_basis_sets[i], atoms[i], static_cast<int>(i))); });

    return groups;
}

auto
CMolecularBasis::basis_pair_groups() const -> std::vector<CAtomBasisPairGroup>
{
    // NOTE: pair groups refer to atom bases owned by this molecular basis, not
    // by the transient groups below, so they stay valid after groups expires.

    // NOTE: the atom pairs of the groups are formed by the threads, as they are
    // as many as the square of the atoms of the molecule and forming them one
    // after another is a large part of the description of a sparse matrix.

    return CAtomBasisPairGroup::make_pair_groups(basis_groups());
}

auto
CMolecularBasis::basis_pair_groups(const CMolecularBasis &other) const -> std::vector<CAtomBasisPairGroup>
{
    // NOTE: pair groups are non-symmetric by contract, i.e. the full direct
    // product of bra and ket atoms is retained, even if the molecular bases
    // share an atom basis.

    const auto bra_groups = basis_groups();

    const auto ket_groups = other.basis_groups();

    std::vector<CAtomBasisPairGroup> pair_groups;

    pair_groups.reserve(bra_groups.size() * ket_groups.size());

    std::ranges::for_each(bra_groups, [&](const auto &bra) {
        std::ranges::for_each(ket_groups, [&](const auto &ket) { pair_groups.push_back(CAtomBasisPairGroup(bra, ket)); });
    });

    return pair_groups;
}

auto
CMolecularBasis::basis_sets() const -> const std::vector<CAtomBasis> &
{
    return _basis_sets;
}

auto
CMolecularBasis::basis_set(const int index) const -> const CAtomBasis &
{
    errors::assertMsgCritical((index >= 0) && (index < static_cast<int>(_basis_sets.size())),
                              std::string("MolecularBasis.basis_set: Index of atom basis is out of range"));

    return _basis_sets[index];
}

auto
CMolecularBasis::basis_sets_indices() const -> std::vector<int>
{
    return _indices;
}

auto
CMolecularBasis::max_angular_momentum() const -> int
{
    if (_basis_sets.empty()) return -1;

    return std::ranges::max(_basis_sets | std::views::transform([](const auto &abas) { return abas.max_angular_momentum(); }));
}

auto
CMolecularBasis::max_angular_momentum(const std::vector<int> &atoms) const -> int
{
    if (atoms.empty()) return -1;

    return std::ranges::max(atoms | std::views::transform([&](const int i) { return _basis_sets[_indices[i]].max_angular_momentum(); }));
}

auto
CMolecularBasis::basis_functions() const -> std::vector<CBasisFunction>
{
    std::vector<CBasisFunction> bfs;

    std::ranges::for_each(_indices, [&](const int i) {
        const auto &cbfs = _basis_sets[i].functions();
        bfs.insert(bfs.end(), cbfs.begin(), cbfs.end());
    });

    return bfs;
}

auto
CMolecularBasis::basis_functions(const int angular_momentum) const -> std::vector<CBasisFunction>
{
    std::vector<CBasisFunction> bfs;

    std::ranges::for_each(_indices, [&](const int i) {
        auto cbfs = _basis_sets[i].basis_functions(angular_momentum);
        bfs.insert(bfs.end(), cbfs.begin(), cbfs.end());
    });

    return bfs;
}

auto
CMolecularBasis::basis_functions(const int angular_momentum, const size_t npgtos) const -> std::vector<CBasisFunction>
{
    std::vector<CBasisFunction> bfs;

    std::ranges::for_each(_indices, [&](const int i) {
        auto cbfs = _basis_sets[i].basis_functions(angular_momentum, npgtos);
        bfs.insert(bfs.end(), cbfs.begin(), cbfs.end());
    });

    return bfs;
}

auto
CMolecularBasis::basis_functions(const std::vector<int> &atoms) const -> std::vector<CBasisFunction>
{
    std::vector<CBasisFunction> bfs;

    std::ranges::for_each(atoms, [&](const int i) {
        const auto &cbfs = _basis_sets[_indices.at(i)].functions();
        bfs.insert(bfs.end(), cbfs.begin(), cbfs.end());
    });

    return bfs;
}

auto
CMolecularBasis::basis_functions(const std::vector<int> &atoms, const int angular_momentum) const -> std::vector<CBasisFunction>
{
    std::vector<CBasisFunction> bfs;

    std::ranges::for_each(atoms, [&](const int i) {
        auto cbfs = _basis_sets[_indices.at(i)].basis_functions(angular_momentum);
        bfs.insert(bfs.end(), cbfs.begin(), cbfs.end());
    });

    return bfs;
}

auto
CMolecularBasis::basis_functions(const std::vector<int> &atoms, const int angular_momentum, const size_t npgtos) const -> std::vector<CBasisFunction>
{
    std::vector<CBasisFunction> bfs;

    std::ranges::for_each(atoms, [&](const int i) {
        auto cbfs = _basis_sets[_indices.at(i)].basis_functions(angular_momentum, npgtos);
        bfs.insert(bfs.end(), cbfs.begin(), cbfs.end());
    });

    return bfs;
}

auto
CMolecularBasis::atomic_indices() const -> std::vector<int>
{
    std::vector<int> atom_indices;

    std::ranges::for_each(std::views::iota(0, static_cast<int>(_indices.size())), [&](const int i) {
        atom_indices.insert(atom_indices.end(), _basis_sets[_indices[i]].number_of_basis_functions(), i);
    });

    return atom_indices;
}

auto
CMolecularBasis::atomic_indices(const int angular_momentum) const -> std::vector<int>
{
    std::vector<int> atom_indices;

    std::ranges::for_each(std::views::iota(0, static_cast<int>(_indices.size())), [&](const int i) {
        atom_indices.insert(atom_indices.end(), _basis_sets[_indices[i]].number_of_basis_functions(angular_momentum), i);
    });

    return atom_indices;
}

auto
CMolecularBasis::atomic_indices(const int angular_momentum, const size_t npgtos) const -> std::vector<int>
{
    std::vector<int> atom_indices;

    std::ranges::for_each(std::views::iota(0, static_cast<int>(_indices.size())), [&](const int i) {
        atom_indices.insert(atom_indices.end(), _basis_sets[_indices[i]].number_of_basis_functions(angular_momentum, npgtos), i);
    });

    return atom_indices;
}

auto
CMolecularBasis::atomic_indices(const std::vector<int> &atoms) const -> std::vector<int>
{
    std::vector<int> atom_indices;

    std::ranges::for_each(atoms, [&](const int i) {
        atom_indices.insert(atom_indices.end(), _basis_sets[_indices[i]].number_of_basis_functions(), i);
    });

    return atom_indices;
}

auto
CMolecularBasis::atomic_indices(const std::vector<int> &atoms, const int angular_momentum) const -> std::vector<int>
{
    std::vector<int> atom_indices;

    std::ranges::for_each(atoms, [&](const int i) {
        atom_indices.insert(atom_indices.end(), _basis_sets[_indices[i]].number_of_basis_functions(angular_momentum), i);
    });

    return atom_indices;
}

auto
CMolecularBasis::atomic_indices(const std::vector<int> &atoms, const int angular_momentum, const size_t npgtos) const -> std::vector<int>
{
    std::vector<int> atom_indices;

    std::ranges::for_each(atoms, [&](const int i) {
        atom_indices.insert(atom_indices.end(), _basis_sets[_indices[i]].number_of_basis_functions(angular_momentum, npgtos), i);
    });

    return atom_indices;
}

auto
CMolecularBasis::number_of_basis_functions() const -> size_t
{
    return std::accumulate(
        _indices.begin(), _indices.end(), size_t{0}, [&](const size_t &sum, const int &i) { return sum + _basis_sets[i].number_of_basis_functions(); });
}

auto
CMolecularBasis::number_of_basis_functions(const int angular_momentum) const -> size_t
{
    return std::accumulate(_indices.begin(), _indices.end(), size_t{0}, [&](const size_t &sum, const int &i) {
        return sum + _basis_sets[i].number_of_basis_functions(angular_momentum);
    });
}

auto
CMolecularBasis::number_of_basis_functions(const int angular_momentum, const size_t npgtos) const -> size_t
{
    return std::accumulate(_indices.begin(), _indices.end(), size_t{0}, [&](const size_t &sum, const int &i) {
        return sum + _basis_sets[i].number_of_basis_functions(angular_momentum, npgtos);
    });
}

auto
CMolecularBasis::number_of_basis_functions(const std::vector<int> &atoms, const int angular_momentum) const -> size_t
{
    return std::accumulate(atoms.begin(), atoms.end(), size_t{0}, [&](const size_t &sum, const int &i) {
        return sum + _basis_sets[_indices.at(i)].number_of_basis_functions(angular_momentum);
    });
}

auto
CMolecularBasis::number_of_basis_functions(const std::vector<int> &atoms, const int angular_momentum, const size_t npgtos) const -> size_t
{
    return std::accumulate(atoms.begin(), atoms.end(), size_t{0}, [&](const size_t &sum, const int &i) {
        return sum + _basis_sets[_indices.at(i)].number_of_basis_functions(angular_momentum, npgtos);
    });
}

auto
CMolecularBasis::number_of_primitive_functions(const int angular_momentum) const -> size_t
{
    return std::accumulate(_indices.begin(), _indices.end(), size_t{0}, [&](const size_t &sum, const int &i) {
        return sum + _basis_sets[i].number_of_primitive_functions(angular_momentum);
    });
}

auto
CMolecularBasis::number_of_primitive_functions(const std::vector<int> &atoms, const int angular_momentum) const -> size_t
{
    return std::accumulate(atoms.begin(), atoms.end(), size_t{0}, [&](const size_t &sum, const int &i) {
        return sum + _basis_sets[_indices.at(i)].number_of_primitive_functions(angular_momentum);
    });
}

auto
CMolecularBasis::contraction_depths(const int angular_momentum) const -> std::set<size_t>
{
    std::set<size_t> depths;

    std::ranges::for_each(_basis_sets, [&](const auto &abas) {
        auto cdepths = abas.contraction_depths(angular_momentum);
        depths.insert(cdepths.begin(), cdepths.end());
    });

    return depths;
}

auto
CMolecularBasis::contraction_depths(const std::vector<int> &atoms, const int angular_momentum) const -> std::set<size_t>
{
    std::set<size_t> depths;

    std::ranges::for_each(atoms, [&](const int i) {
        auto cdepths = _basis_sets[_indices.at(i)].contraction_depths(angular_momentum);
        depths.insert(cdepths.begin(), cdepths.end());
    });

    return depths;
}

auto
CMolecularBasis::dimensions_of_basis() const -> size_t
{
    return dimensions_of_basis(max_angular_momentum() + 1);
}

auto
CMolecularBasis::dimensions_of_basis(const int angular_momentum) const -> size_t
{
    size_t naos = 0;

    std::ranges::for_each(std::views::iota(0, angular_momentum),
                          [&](const int i) { naos += number_of_basis_functions(i) * tensor::number_of_spherical_components(std::array<int, 1>{i}); });

    return naos;
}

auto
CMolecularBasis::dimensions_of_primitive_basis() const -> size_t
{
    size_t npaos = 0;

    std::ranges::for_each(std::views::iota(0, max_angular_momentum() + 1), [&](const int i) {
        npaos += number_of_primitive_functions(i) * tensor::number_of_spherical_components(std::array<int, 1>{i});
    });

    return npaos;
}

auto
CMolecularBasis::get_label() const -> std::string
{
    std::vector<std::string> bas_names;

    for(const auto& bas : _basis_sets)
    {
        auto name = bas.get_name();

        // Dummy atoms (Bq) are not counted, as in _labels_frequency_map.
        const bool is_dummy = (bas.get_identifier() == 0) && name.empty();

        if ((!is_dummy) && (std::find(bas_names.begin(), bas_names.end(), name) == bas_names.end()))
        {
            bas_names.push_back(name);
        }
    }

    if (bas_names.size() == 0)
    {
        return std::string("");
    }
    else if (bas_names.size() == 1)
    {
        return format::upper_case(bas_names[0]);
    }
    else
    {
        return std::string("MIXED-BASIS-SETS");
    }
}

auto
CMolecularBasis::index_map(const int angular_momentum, const size_t npgtos) const -> std::vector<size_t>
{
    std::vector<size_t> ao_indices;

    ao_indices.push_back(number_of_basis_functions(angular_momentum));

    auto offset = dimensions_of_basis(angular_momentum);

    auto bf_index = [&](const auto &bf) {
        if (bf.number_of_primitive_functions() == npgtos) ao_indices.push_back(offset);
        offset++;
    };

    std::ranges::for_each(_indices, [&](const int i) {
        std::ranges::for_each(_basis_sets[i].functions(), [&](const auto &bf) {
            if (bf.get_angular_momentum() == angular_momentum) bf_index(bf);
        });
    });

    return ao_indices;
}

auto
CMolecularBasis::index_map(const std::vector<int> &atoms, const int angular_momentum, const size_t npgtos) const -> std::vector<size_t>
{
    const auto tot_orb_indices = index_map(angular_momentum, npgtos);
    
    const auto tot_atm_indices = atomic_indices(angular_momentum, npgtos);
    
    std::vector<size_t> ao_indices;

    ao_indices.push_back(tot_orb_indices[0]);
    
    for (const auto atom : atoms)
    {
        for (size_t i = 0; i < tot_atm_indices.size(); i++)
        {
            if (tot_atm_indices[i] == atom)
            {
                ao_indices.push_back(tot_orb_indices[i + 1]);
            }
        }
    }
    
    return ao_indices;
    
//
//    
//    std::ranges::for_each(std::views::iota(0, static_cast<int>(_indices.size())), [&](const int i) {
//        bool not_found = true;
//        std::ranges::for_each(atoms, [&](const int j) {
//            if (j == i)
//            {
//                std::ranges::for_each(_basis_sets[_indices[i]].basis_functions(angular_momentum), [&](const auto &bf) {
//                    if (bf.number_of_primitive_functions() == npgtos) ao_indices.push_back(offset);
//                    offset++;
//                });
//                not_found = false;
//            }
//        });
//        if (not_found) offset += _basis_sets[_indices[i]].number_of_basis_functions(angular_momentum);
//    });
}

auto
CMolecularBasis::main_basis_label() const -> std::string
{
    auto mlabels = _labels_frequency_map();

    auto pos = std::ranges::max_element(mlabels, [&](const auto &lhs, const auto rhs) { return lhs.second < rhs.second; });

    return (pos == mlabels.end()) ? std::string() : pos->first;
}

auto
CMolecularBasis::_labels_frequency_map() const -> std::unordered_map<std::string, int>
{
    std::unordered_map<std::string, int> freqmap;

    // MolecularBasis.read gives a dummy atom (Bq) an atom basis with
    // identifier 0, an empty name and no functions; it is not counted. A ghost
    // atom (Bq_O) gets the atom basis of its element, with the identifier of
    // the element and the name of the basis set, and is counted.
    std::ranges::for_each(_indices, [&](const int i) {
        const auto &abas = _basis_sets[i];
        const bool is_dummy = (abas.get_identifier() == 0) && abas.get_name().empty();
        if (!is_dummy) { freqmap[abas.get_name()]++; }
    });

    return freqmap;
}

auto
CMolecularBasis::get_ao_basis_map(const CMolecule& molecule) const -> std::vector<std::string>
{
    std::vector<std::string> strmap;

    auto natoms = molecule.number_of_atoms();

    auto idselm = molecule.identifiers();

    for (int i = 0; i <= max_angular_momentum(); i++)
    {
        for (int j = 0; j < tensor::number_of_spherical_components(std::array<int, 1>{i}); j++)
        {
            for (int k = 0; k < natoms; k++)
            {
                std::vector<int> atom_ids({k});

                auto gtos = basis_functions(atom_ids, i);

                auto ngtos = static_cast<int>(gtos.size());

                for (int l = 0; l < ngtos; l++)
                {
                    std::stringstream st;

                    st.setf(std::ios::fixed);

                    st.width(4);

                    st << k + 1;

                    st << " ";

                    auto lbl = molecule.label(k);

                    st << lbl;

                    if (lbl.size() == 1) st << " ";

                    st << " ";

                    st.setf(std::ios::fixed);

                    st.width(2);

                    st << l + 1;

                    st.setf(std::ios::left);

                    st.width(3);

                    st << format::lower_case(tensor::spherical_labels(i)[j]);

                    strmap.push_back(st.str());
                }
            }
        }
    }

    return strmap;
}

auto
CMolecularBasis::get_ecp_potential(const int atom) const -> CAtomCorePotential
{
    return _basis_sets[_indices.at(atom)].get_ecp_potential(); 
}
