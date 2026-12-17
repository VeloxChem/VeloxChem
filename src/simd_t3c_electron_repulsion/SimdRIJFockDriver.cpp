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

#include "SimdRIJFockDriver.hpp"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <string>

#ifdef __GLIBC__
#include <malloc.h>
#endif

#include "ErrorHandler.hpp"
#include "SimdThreeCenterElectronRepulsionDriver.hpp"
#include "SimdTwoCenterElectronRepulsionDriver.hpp"

auto
CSimdRIJFockDriver::required_memory(const CMolecule        &molecule,
                                    const CMolecularBasis  &basis,
                                    const CMolecularBasis  &aux_basis,
                                    const double            threshold,
                                    const std::vector<int> &aux_atoms) const -> size_t
{
    return simdri::pattern_memory(molecule, basis, aux_basis, threshold, aux_atoms);
}

auto
CSimdRIJFockDriver::peak_memory(const CMolecule       &molecule,
                                const CMolecularBasis &basis,
                                const CMolecularBasis &aux_basis,
                                const double           threshold,
                                const size_t           memory_budget,
                                const size_t           rank,
                                const size_t           nodes) const -> size_t
{
    const CSimdThreeCenterElectronRepulsionDriver eri_drv;

    const auto pattern = eri_drv.make_pattern(molecule, basis, aux_basis, threshold);

    const auto parts =
        simdri::make_parts(molecule, basis, aux_basis, threshold, pattern, std::max(nodes, size_t{1}), memory_budget);

    // NOTE: the integrals of the parts this rank holds, and the most the threads
    // hold beside them while one part is formed, which is the part with the widest
    // arena rather than the last one.

    const auto owned = _deal_parts(parts.size(), rank, nodes);

    size_t held = 0, threads = 0, tensors = 0;

    for (const auto index : owned)
    {
        const auto &part = parts[static_cast<size_t>(index)];

        held += simdri::pattern_memory(part);

        threads = std::max(threads, _drv.integrals_memory(part, basis, aux_basis));

        tensors += part.description_memory();
    }

    // NOTE: the descriptions are counted, not allowed for. Every rank keeps the
    // descriptions of every part, and each tensor it holds a copy of its own part's;
    // while the parts are cut, the description of the whole pattern they are cut
    // from is alive as well. An allowance of a share of the values charged every
    // rank for the descriptions of the whole molecule at that share: 7.5 GB on a
    // rank of 228 waters in def2-SVPD over sixteen ranks, against 0.2 GB measured.

    size_t described = tensors;

    for (const auto &part : parts) described += part.description_memory();

    const auto cutting = pattern.description_memory();

    // NOTE: the metric is a packed triangle. While the integrals are formed, the
    // caller's metric and the copy the driver keeps are both alive.

    const auto naux = aux_basis.dimensions_of_basis();

    const auto metric = naux * (naux + 1) / 2 * sizeof(double);

    const auto forming = held + threads + described + cutting + 2 * metric;

    const auto build = held + described + metric + _drv.coulomb_build_memory(basis.dimensions_of_basis(), naux);

    const auto peak = std::max(forming, build);

    const auto margin = std::max(peak / _peak_margin_divisor, _peak_margin_floor);

    if (std::getenv("VLX_RIJK_PROFILE") != nullptr)
    {
        const auto gb = [](const size_t n) { return static_cast<double>(n) / 1.0e9; };

        std::printf("RIJ memory peak: %zu of %zu parts held, integrals %.3f GB of %.3f, descriptions %.3f, cutting "
                    "%.3f, metric %.3f GB\n",
                    owned.size(), parts.size(), gb(held), gb(simdri::pattern_memory(pattern)), gb(described),
                    gb(cutting), gb(metric));

        std::printf("RIJ memory peak: forming %.3f GB (threads %.3f), build %.3f GB (buffers %.3f), %.3f GB with "
                    "the margin\n",
                    gb(forming), gb(threads), gb(build),
                    gb(_drv.coulomb_build_memory(basis.dimensions_of_basis(), naux)),
                    gb(peak + margin));
    }

    return peak + margin;
}

auto
CSimdRIJFockDriver::_deal_parts(const size_t nparts, const size_t rank, const size_t nodes) -> std::vector<int>
{
    std::vector<int> owned;

    const auto stride = std::max(nodes, size_t{1});

    for (size_t i = rank; i < nparts; i += stride) owned.push_back(static_cast<int>(i));

    return owned;
}

auto
CSimdRIJFockDriver::make_metric(const CMolecule       &molecule,
                                const CMolecularBasis &aux_basis,
                                const double           metric_threshold) const -> CPackedMatrix
{
    const CSimdTwoCenterElectronRepulsionDriver t2c_drv;

    return simdri::factor_metric_full(t2c_drv.compute(molecule, aux_basis), metric_threshold);
}

auto
CSimdRIJFockDriver::prepare(const CMolecule       &molecule,
                            const CMolecularBasis &basis,
                            const CMolecularBasis &aux_basis,
                            const double           threshold,
                            const size_t           memory_budget,
                            const double           metric_threshold,
                            const rimode           mode,
                            const CPackedMatrix   &metric,
                            const size_t           rank,
                            const size_t           nodes) -> void
{
    _molecule = molecule;

    _basis = basis;

    _aux_basis = aux_basis;

    _metric = (metric.number_of_rows() > 0) ? metric : make_metric(molecule, aux_basis, metric_threshold);

    const auto naux = aux_basis.dimensions_of_basis();

    errors::assertMsgCritical((_metric.number_of_rows() == naux) && (_metric.number_of_columns() == naux),
                              std::string("RIJFockDriver: The metric does not match the auxiliary basis"));

    errors::assertMsgCritical(
        (_metric.get_type() == mat_t::lower_triangular) || (_metric.get_type() == mat_t::symmetric),
        std::string("RIJFockDriver: The metric must be a Cholesky factor (lower triangular) or an inverse (symmetric)"));

    // NOTE: the parts are what a sweep takes one at a time, and the ranks of a
    // communicator take some parts each, so there have to be at least as many parts
    // as there are ranks or a rank is given nothing to do.

    const CSimdThreeCenterElectronRepulsionDriver eri_drv;

    const auto pattern = eri_drv.make_pattern(molecule, basis, aux_basis, threshold);

    _parts = simdri::make_parts(molecule, basis, aux_basis, threshold, pattern, std::max(nodes, size_t{1}),
                                memory_budget);

    // NOTE: the parts this rank sweeps, dealt round robin as the caller of a
    // communicator would deal them. The driver deals them rather than the caller so
    // that there is one answer and not two which have to agree: a rank asked for a
    // part it did not hold would form the integrals again and be right, silently,
    // at the price of the memory it was meant to save.

    _owned = _deal_parts(_parts.size(), rank, nodes);

    // NOTE: holding the integrals is a choice about memory and nothing else. Either
    // way the same sweeps run over the same parts; the way which holds them forms
    // them once and the way which does not forms them on every build. There is no
    // transformation between the two, which is why the choice is so much less
    // consequential here than it is for a driver which also forms the exchange.

    // NOTE: **what this rank would hold and not what the molecule would.** The parts
    // of a rank are its share, so measuring the whole of them would send every rank
    // to the direct way for a calculation each of them holds an eighth of -- and the
    // direct way is five to nine times slower, which is a poor thing to choose by
    // accident.

    size_t owned_memory = 0;

    for (const auto index : _owned)
    {
        owned_memory += simdri::pattern_memory(_parts[static_cast<size_t>(index)]);
    }

    _mode = mode;

    if (_mode == rimode::automatic)
    {
        _mode = (owned_memory > memory_budget) ? rimode::direct : rimode::in_memory;
    }

    _integrals.clear();

    if (_mode == rimode::in_memory)
    {
        // NOTE: as long as the parts, so an index means the same thing in both. The
        // parts this rank does not own stay empty and cost nothing.
        _integrals.resize(_parts.size());

        for (const auto index : _owned)
        {
            const auto i = static_cast<size_t>(index);

            _integrals[i] = simdri::integrals_of_part(_parts[i], _molecule, _basis, _aux_basis);
        }
    }

    // NOTE: forming the integrals frees the arena of every thread in blocks small
    // enough that the allocator keeps them rather than handing them back, and kept
    // they would stay resident under every build, which peak_memory does not count.
    // They are returned here, as the driver which also forms the exchange does.

#ifdef __GLIBC__
    malloc_trim(0);
#endif

    _prepared = true;
}

auto
CSimdRIJFockDriver::is_prepared() const -> bool
{
    return _prepared;
}

auto
CSimdRIJFockDriver::get_mode() const -> rimode
{
    return _mode;
}

auto
CSimdRIJFockDriver::get_metric() const -> const CPackedMatrix &
{
    return _metric;
}

auto
CSimdRIJFockDriver::number_of_parts() const -> size_t
{
    return _parts.size();
}

auto
CSimdRIJFockDriver::owned_parts() const -> std::vector<int>
{
    return _owned;
}

auto
CSimdRIJFockDriver::_check_part(const int index) const -> void
{
    errors::assertMsgCritical((index >= 0) && (static_cast<size_t>(index) < _parts.size()),
                              std::string("RIJFockDriver: A part of the auxiliary basis was asked for which the "
                                          "driver does not sweep"));

    // NOTE: a part this rank does not own has no integrals held for it, and the way
    // which holds them would answer with an empty tensor rather than with nothing.
    // It is refused here instead: a caller which divided the parts its own way is
    // asking a rank for work which belongs to another, and a silent zero would be a
    // Coulomb matrix missing a share of itself.
    errors::assertMsgCritical(std::find(_owned.begin(), _owned.end(), index) != _owned.end(),
                              std::string("RIJFockDriver: A part of the auxiliary basis was asked for which this "
                                          "rank does not own. Take the parts from owned_parts."));
}

auto
CSimdRIJFockDriver::_part_integrals(const size_t index, CSparseTensor &formed) -> const CSparseTensor *
{
    if (_mode == rimode::in_memory) return &_integrals[index];

    formed = simdri::integrals_of_part(_parts[index], _molecule, _basis, _aux_basis);

    return &formed;
}

auto
CSimdRIJFockDriver::compute_gamma(const CPackedMatrix &density, const std::vector<int> &parts) -> std::vector<double>
{
    errors::assertMsgCritical(_prepared, std::string("RIJFockDriver: The driver has not been prepared"));

    const auto nao = _basis.dimensions_of_basis();

    errors::assertMsgCritical((density.number_of_rows() == nao) && (density.number_of_columns() == nao),
                              std::string("RIJFockDriver: The density does not match the molecular basis"));

    auto gamma = std::vector<double>(_aux_basis.dimensions_of_basis(), 0.0);

    for (const auto index : parts)
    {
        _check_part(index);

        CSparseTensor formed;

        const auto *integrals = _part_integrals(static_cast<size_t>(index), formed);

        // NOTE: a part carries the auxiliary functions of its own atoms and nothing
        // else, so what comes back is zero everywhere but there and the parts add
        // into one vector without any of them overwriting another.

        const auto partial = _drv.compute_y_vector(*integrals, _basis, _aux_basis, density);

        errors::assertMsgCritical(partial.size() == gamma.size(),
                                  std::string("RIJFockDriver: A part answered a right hand side which is not one "
                                              "value per auxiliary basis function"));

        for (size_t i = 0; i < gamma.size(); i++) gamma[i] += partial[i];
    }

    return gamma;
}

auto
CSimdRIJFockDriver::solve_fitting(const std::vector<double> &gamma) const -> std::vector<double>
{
    errors::assertMsgCritical(_prepared, std::string("RIJFockDriver: The driver has not been prepared"));

    const auto naux = _aux_basis.dimensions_of_basis();

    errors::assertMsgCritical(gamma.size() == naux,
                              std::string("RIJFockDriver: The right hand side of the fitting is not one value per "
                                          "auxiliary basis function"));

    const auto *metric = _metric.data();

    auto fitted = std::vector<double>(naux, 0.0);

    if (_metric.get_type() == mat_t::lower_triangular)
    {
        // NOTE: the metric is L L transposed with L held row major in the packed lower
        // triangle, so the fitting is two triangular solves: L y = gamma forward, then
        // L transposed c = y backward. Row i of L is contiguous, so the forward solve
        // reads rows; the backward one subtracts each solved value times its row from
        // the values before it, which reads the same rows and never a column.

        for (size_t i = 0; i < naux; i++)
        {
            const auto *row = metric + i * (i + 1) / 2;

            double sum = gamma[i];

            for (size_t j = 0; j < i; j++) sum -= row[j] * fitted[j];

            fitted[i] = sum / row[i];
        }

        for (size_t i = naux; i-- > 0;)
        {
            const auto *row = metric + i * (i + 1) / 2;

            fitted[i] /= row[i];

            const auto value = fitted[i];

            for (size_t j = 0; j < i; j++) fitted[j] -= row[j] * value;
        }

        return fitted;
    }

    errors::assertMsgCritical(_metric.get_type() == mat_t::symmetric,
                              std::string("RIJFockDriver: The metric is neither a Cholesky factor nor an inverse"));

    // NOTE: a symmetric metric is an inverse, the pseudo inverse of a metric which is
    // close to singular or one a caller formed, and is multiplied by. Row i of the
    // packed lower triangle holds the elements up to the diagonal and the rest of
    // row i of the inverse is column i below it, so each stored element adds to two
    // values of the product.

    for (size_t i = 0; i < naux; i++)
    {
        const auto *row = metric + i * (i + 1) / 2;

        double sum = row[i] * gamma[i];

        for (size_t j = 0; j < i; j++)
        {
            sum += row[j] * gamma[j];

            fitted[j] += row[j] * gamma[i];
        }

        fitted[i] += sum;
    }

    return fitted;
}

auto
CSimdRIJFockDriver::compute_coulomb(const std::vector<double> &gamma,
                                    const std::vector<int>    &parts,
                                    CPackedMatrix             &matrix) -> void
{
    errors::assertMsgCritical(_prepared, std::string("RIJFockDriver: The driver has not been prepared"));

    const auto nao = _basis.dimensions_of_basis();

    errors::assertMsgCritical(gamma.size() == _aux_basis.dimensions_of_basis(),
                              std::string("RIJFockDriver: The coefficients of the fitting are not one value per "
                                          "auxiliary basis function"));

    errors::assertMsgCritical((matrix.number_of_rows() == nao) && (matrix.number_of_columns() == nao),
                              std::string("RIJFockDriver: The matrix to add the Coulomb matrix to does not match the "
                                          "molecular basis"));

    for (const auto index : parts)
    {
        _check_part(index);

        CSparseTensor formed;

        const auto *integrals = _part_integrals(static_cast<size_t>(index), formed);

        // NOTE: the blocks of atom pairs of one part write elements no other part
        // writes, so the parts are added and nothing is counted twice.

        const auto part_fock = _drv.compute_fock_matrix(*integrals, _basis, _aux_basis, gamma);

        auto *values = matrix.data();

        const auto *added = part_fock.data();

        const auto nvalues = static_cast<int>(matrix.number_of_elements());

#pragma omp parallel for schedule(static) if (nvalues > 1)
        for (int i = 0; i < nvalues; i++)
        {
            values[static_cast<size_t>(i)] += added[static_cast<size_t>(i)];
        }
    }
}

auto
CSimdRIJFockDriver::compute(const CPackedMatrix &density) -> CPackedMatrix
{
    errors::assertMsgCritical(_prepared, std::string("RIJFockDriver: The driver has not been prepared"));

    const auto gamma = solve_fitting(compute_gamma(density, _owned));

    const auto nao = _basis.dimensions_of_basis();

    auto matrix = CPackedMatrix(nao, nao, mat_t::symmetric);

    matrix.zero();

    compute_coulomb(gamma, _owned, matrix);

    return matrix;
}
