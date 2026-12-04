//
//                                   VELOXCHEM
//              ----------------------------------------------------
//                          An Electronic Structure Code
//
//  SPDX-License-Identifier: BSD-3-Clause
//
//  Copyright 2018-2025 VeloxChem developers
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

#ifndef MolecularBasis_hpp
#define MolecularBasis_hpp

#include <set>
#include <string>
#include <unordered_map>
#include <vector>

#include "AtomBasis.hpp"
#include "AtomBasisGroup.hpp"
#include "AtomBasisPairGroup.hpp"
#include "Molecule.hpp"
#include "AtomCorePotential.hpp"

/// @brief Class CMolecularBasis stores data about molecular basis and provides
/// set of methods for handling of molecular basis data.
class CMolecularBasis
{
   public:
    /// @brief The default constructor.
    CMolecularBasis();

    /// @brief The constructor witj vector of unique atom bases and vector of
    /// atom bases indices.
    /// @param basis_sets The vector of unique atom bases.
    /// @param indices The vector of atom bases indices.
    CMolecularBasis(const std::vector<CAtomBasis> &basis_sets, const std::vector<int> &indices);

    /// @brief The default copy constructor.
    /// @param other The molecular basis to be copied.
    CMolecularBasis(const CMolecularBasis &other);

    /// @brief The default move constructor.
    /// @param other The molecular basis to be moved.
    CMolecularBasis(CMolecularBasis &&other) noexcept;

    /// @brief The default destructor.
    ~CMolecularBasis() = default;

    /// @brief The default copy assignment operator.
    /// @param other The molecular basis to be copy assigned.
    /// @return The assigned molecular basis.
    auto operator=(const CMolecularBasis &other) -> CMolecularBasis &;

    /// @brief The default move assignment operator.
    /// @param other The molecular basis to be move assigned.
    /// @return The assigned molecular basis.
    auto operator=(CMolecularBasis &&other) noexcept -> CMolecularBasis &;

    /// @brief The equality operator.
    /// @param other The molecular basis to be compared.
    /// @return True if molecular bases are equal, False otherwise.
    auto operator==(const CMolecularBasis &other) const -> bool;

    /// @brief The equality operator.
    /// @param other The molecular basis to be compared.
    /// @return True if molecular bases are not equal, False otherwise.
    auto operator!=(const CMolecularBasis &other) const -> bool;

    /// @brief Adds atom basis to molecular basis.
    /// @param basis The atom basis to be added.
    auto add(const CAtomBasis &basis) -> void;

    /// @brief Reduces molecular basis to valence molecular basis.
    /// @return The valence molecular basis.
    auto reduce_to_valence_basis() const -> CMolecularBasis;

    /// @brief Slice fraction of molecular basis for specific atoms.
    /// @param atoms The vector of atoms.
    /// @return The molecular basis for selected atoms.
    auto slice(const std::vector<int> &atoms) const -> CMolecularBasis;

    /// @brief Gets vector of atom basis groups, one per unique atom basis in
    /// molecular basis. Groups refer to atom bases owned by this molecular
    /// basis and are invalidated by any modification of it.
    /// @return The vector of atom basis groups.
    auto basis_groups() const -> std::vector<CAtomBasisGroup>;

    /// @brief Gets vector of atom basis pair groups for unique pairs of atom
    /// bases in molecular basis. Groups refer to atom bases owned by this
    /// molecular basis and are invalidated by any modification of it.
    /// @return The vector of atom basis pair groups.
    auto basis_pair_groups() const -> std::vector<CAtomBasisPairGroup>;

    /// @brief Gets vector of atom basis pair groups pairing atom bases of this
    /// molecular basis on bra side with atom bases of other molecular basis on
    /// ket side. Groups refer to atom bases owned by both molecular bases, which
    /// must outlive the groups and invalidate them when modified.
    /// @param other The molecular basis on ket side.
    /// @return The vector of atom basis pair groups.
    auto basis_pair_groups(const CMolecularBasis &other) const -> std::vector<CAtomBasisPairGroup>;

    /// @brief Gets vector of unique atom bases.
    /// @return The vector of atom bases.
    auto basis_sets() const -> const std::vector<CAtomBasis> &;

    /// @brief Gets unique atom basis with specific index.
    /// @param index The index of unique atom basis.
    /// @return The constant reference to atom basis.
    auto basis_set(const int index) const -> const CAtomBasis &;

    /// @brief Gets vector of indices for atom bases.
    /// @return The vector of indices for atom bases.
    auto basis_sets_indices() const -> std::vector<int>;

    /// @brief Gets maximum angular momentum of molecular basis.
    /// @return The maximum angular momentum.
    auto max_angular_momentum() const -> int;

    /// @brief Gets maximum angular momentum of molecular basis for selected
    /// atoms.
    /// @param atoms The vector of atoms to select atom bases.
    /// @return The maximum angular momentum.
    auto max_angular_momentum(const std::vector<int> &atoms) const -> int;

    /// Gets vector of contracted GTOs.

    /// @brief Gets vector of basis functions.
    /// @return The vector of basis functions.
    auto basis_functions() const -> std::vector<CBasisFunction>;

    /// @brief Gets vector of basis functions with specific angular momentum in
    /// molecular basis.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @return The vector of basis functions.
    auto basis_functions(const int angular_momentum) const -> std::vector<CBasisFunction>;

    /// @brief Gets vector of basis functions with specific angular momentum and
    /// number of primitives in molecular basis.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @param npgtos The number of primitive basis functions in basis function.
    /// @return The vector of basis functions.
    auto basis_functions(const int angular_momentum, const size_t npgtos) const -> std::vector<CBasisFunction>;

    /// @brief Gets vector of basis functions in molecular basis for vector of
    /// specific atoms.
    /// @param atoms The vector of selected atoms.
    /// @return The vector of basis functions.
    auto basis_functions(const std::vector<int> &atoms) const -> std::vector<CBasisFunction>;

    /// @brief Gets vector of basis functions with specific angular momentum in
    /// molecular basis for specific atoms.
    /// @param atoms The vector of selected atoms.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @return The vector of basis functions.
    auto basis_functions(const std::vector<int> &atoms, const int angular_momentum) const -> std::vector<CBasisFunction>;

    /// @brief Gets vector of basis functions with specific angular momentum and
    /// number of primitives in molecular basis for specific atoms.
    /// @param atoms The vector of selected atoms.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @param npgtos The number of primitive basis functions in basis function.
    /// @return The vector of basis functions.
    auto basis_functions(const std::vector<int> &atoms, const int angular_momentum, const size_t npgtos) const -> std::vector<CBasisFunction>;

    /// @brief Gets vector of atomic indices.
    /// @return The vector of atomic indices.
    auto atomic_indices() const -> std::vector<int>;

    /// @brief Gets vector of atomic indices for basis functions of specific
    /// angular momentum in molecular basis.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @return The vector of atomic indices.
    auto atomic_indices(const int angular_momentum) const -> std::vector<int>;

    /// @brief Gets vector of atomic indices for basis functions with specific
    /// angular momentum and number of primitives in molecular basis.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @param npgtos The number of primitive basis functions in basis function.
    /// @return The vector of atomic indices.
    auto atomic_indices(const int angular_momentum, const size_t npgtos) const -> std::vector<int>;

    /// @brief Gets vector of atomic indices for selected atoms.
    /// @param atoms The vector of selected atoms.
    /// @return The vector of atomic indices.
    auto atomic_indices(const std::vector<int> &atoms) const -> std::vector<int>;

    /// @brief Gets vector of atomic indices for basis functions of specific
    /// angular momentum in molecular basis for selected atoms.
    /// @param atoms The vector of selected atoms.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @return The vector of atomic indices.
    auto atomic_indices(const std::vector<int> &atoms, const int angular_momentum) const -> std::vector<int>;

    /// @brief Gets vector of atomic indices for basis functions of specific
    /// angular momentum and of number of primitives in molecular basis.
    /// @param atoms The vector of selected atoms.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @param npgtos The number of primitive basis functions in basis function.
    /// @return The vector of atomic indices.
    auto atomic_indices(const std::vector<int> &atoms, const int angular_momentum, const size_t npgtos) const -> std::vector<int>;

    /// @brief Determines number of basis functions in molecular basis.
    /// @return The number of basis functions.
    auto number_of_basis_functions() const -> size_t;

    /// @brief Determines number of basis functions with specific angular
    /// momentum in molecular basis.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @return The number of basis functions.
    auto number_of_basis_functions(const int angular_momentum) const -> size_t;

    /// @brief Determines number of basis functions with specific angular
    /// momentum and number of primitives in molecular basis.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @param npgtos The number of primitive basis functions in basis function.
    /// @return The number of basis functions.
    auto number_of_basis_functions(const int angular_momentum, const size_t npgtos) const -> size_t;

    /// @brief Determines number of basis functions with specific angular
    /// momentum in molecular basis for selected atoms.
    /// @param atoms The vector of selected atoms.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @return The number of basis functions.
    auto number_of_basis_functions(const std::vector<int> &atoms, const int angular_momentum) const -> size_t;

    /// @brief Determines number of basis functions with specific angular
    /// momentum and number of primitives in molecular basis for selected atoms.
    /// @param atoms The vector of selected atoms.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @param npgtos The number of primitive basis functions in basis function.
    /// @return The number of basis functions.
    auto number_of_basis_functions(const std::vector<int> &atoms, const int angular_momentum, const size_t npgtos) const -> size_t;

    /// @brief Determines number of primitive basis functions with specific
    /// angular momentum in molecular basis.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @return The number of primitive basis functions.
    auto number_of_primitive_functions(const int angular_momentum) const -> size_t;

    /// @brief Determines number of primitive basis functions with specific
    /// angular momentum in molecular basis for selected atoms.
    /// @param atoms The vector of selected atoms.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @return The number of primitive basis functions.
    auto number_of_primitive_functions(const std::vector<int> &atoms, const int angular_momentum) const -> size_t;

    /// @brief Gets set of unique contraction numbers of basis functions with
    /// given angular momentum in molecular basis.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @return The set of unique contraction numbers of basis functions.
    auto contraction_depths(const int angular_momentum) const -> std::set<size_t>;

    /// @brief Gets set of unique contraction numbers of basis functions with
    /// given angular momentum in molecular basis for selected atoms.
    /// @param atoms The vector of selected atoms.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @return The set of unique contraction numbers of basis functions.
    auto contraction_depths(const std::vector<int> &atoms, const int angular_momentum) const -> std::set<size_t>;

    /// @brief Determines size of atomic orbitals basis.
    /// @return The number of atomic orbitals.
    auto dimensions_of_basis() const -> size_t;

    /// @brief Determines partial size up to specific angular momentum of atomic
    /// orbitals basis.
    /// @param angular_momentum The angular momentum upper bound of atomic
    /// arbitals.
    /// @return The number of atomic orbitals.
    auto dimensions_of_basis(const int angular_momentum) const -> size_t;

    /// @brief Determines size of primitive atomic orbitals basis.
    /// @return The number of primitive atomic orbitals.
    auto dimensions_of_primitive_basis() const -> size_t;

    /// @brief Gets name of molecular basis, dummy atoms (Bq) not counted and
    /// ghost atoms (Bq_O) counted.
    /// @return the name of molecular basis.
    std::string get_label() const;

    /// @brief Creates map indices for basis functions with specific angular
    /// momentum and number of primitives in molecular basis.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @param npgtos The number of primitive basis functions in basis function.
    /// @return The vector of basis function indices.
    auto index_map(const int angular_momentum, const size_t npgtos) const -> std::vector<size_t>;

    /// @brief Creates map indices for basis functions with specific angular
    /// momentum and number of primitives in molecular basis for selected atoms.
    /// @param atoms The vector of selected atoms.
    /// @param angular_momentum The angular momentum of basis functions.
    /// @param npgtos The number of primitive basis functions in basis function.
    /// @return The vector of basis function indices.
    auto index_map(const std::vector<int> &atoms, const int angular_momentum, const size_t npgtos) const -> std::vector<size_t>;

    /// @brief Gets main atom basis label in molecular basis, the label on the
    /// most atoms, dummy atoms (Bq) not counted and ghost atoms (Bq_O) counted.
    /// @return The main atom basis label, or an empty string if there are only
    /// dummy atoms.
    auto main_basis_label() const -> std::string;

    /// @brief Creates string representation map of basis functions.
    /// @param molecule the molecule.
    /// @return the string map of basis functions.
    auto get_ao_basis_map(const CMolecule& molecule) const -> std::vector<std::string>;
    
    /// @brief Gets ECP potential of requested atom.
    /// @param atom The index of atom.
    /// @return the ECP potential of atom.
    auto get_ecp_potential(const int atom) const -> CAtomCorePotential;

   private:
    /// @brief The vector of atom basis sets.
    std::vector<CAtomBasis> _basis_sets;

    /// @brief The vector of atom basis sets indices.
    std::vector<int> _indices;

    /// @brief Gets atom basis labels frequency map, dummy atoms (Bq) not
    /// counted and ghost atoms (Bq_O) counted.
    /// @return The labels frequency map.
    auto _labels_frequency_map() const -> std::unordered_map<std::string, int>;
};

#endif /* MolecularBasis_hpp */
