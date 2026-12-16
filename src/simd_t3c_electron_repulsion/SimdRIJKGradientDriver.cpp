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

#include "SimdRIJKGradientDriver.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <numeric>
#include <set>
#include <string>

#ifdef __GLIBC__
#include <malloc.h>
#endif

#include "DenseIndexFunc.hpp"
#include "ErrorHandler.hpp"
#include "OpenMPFunc.hpp"
#include "SimdRIFockCommon.hpp"
#include "SimdThreeCenterElectronRepulsionDriver.hpp"
#include "SimdThreeCenterElectronRepulsionGradientDriver.hpp"
#include "SimdThreeCenterElectronRepulsionGradientRsDriver.hpp"
#include "SimdTwoCenterElectronRepulsionGradientDriver.hpp"
#include "SimdTwoCenterElectronRepulsionGradientRsDriver.hpp"
#include "TensorComponents.hpp"
#include "ThreadedDenseLinearAlgebra.hpp"

auto
CSimdRIJKGradientDriver::get_threshold() const -> double
{
    return _threshold;
}

auto
CSimdRIJKGradientDriver::get_block_size() const -> size_t
{
    return _block_size;
}

/// @brief Applies the transpose of the inverted metric to a set of columns held
/// one after another.
/// @param triangular True where the factor is the inverted Cholesky factor, which
/// is lower triangular, and false where it is the inverted square root, which is
/// symmetric.
/// @note Both close the same sum -- M transposed times M is the inverse of the
/// metric for either of them, which is why the energy takes either. What differs is
/// the storage: a triangular factor lets the element p of the result read the rows
/// at and below p alone, and a symmetric root does not. Reading a root that way
/// drops every term below the diagonal and answers something which is not a
/// gradient of anything.
/// @note A range separated gradient cannot choose. The attenuated metric is
/// numerically singular and its Cholesky factorization fails on some fitting sets
/// and succeeds on others, so both kinds arrive and both have to work.
/// @brief The same, over a factor which the caller has already expanded.
///
/// @note The expansion is the square of the auxiliary basis and is the same array
/// every time. Forming it inside this routine costs nothing when the routine is
/// called once, and everything when it is called once per element of a matrix:
/// ninety-two megabytes written eight thousand times over on a molecule of this
/// size, which is memory traffic of a wholly different order to the arithmetic it
/// serves. The caller which loops expands it once and hands it in.
static auto
_multiply_transposed(const double *factor,
                     const size_t  naux,
                     double       *values,
                     const size_t  ncols,
                     const bool    triangular) -> void
{
    auto column = std::vector<double>(naux, 0.0);

    for (size_t icol = 0; icol < ncols; icol++)
    {
        auto *target = values + icol * naux;

        std::fill(column.begin(), column.end(), 0.0);

        for (size_t p = 0; p < naux; p++)
        {
            double sum = 0.0;

            // NOTE: a lower triangular factor has nothing above its diagonal, so
            // the element p of the result reads the rows at and below p alone. A
            // symmetric root has to be read whole.

            for (size_t q = (triangular ? p : 0); q < naux; q++)
            {
                sum += factor[q * naux + p] * target[q];
            }

            column[p] = sum;
        }

        std::copy(column.begin(), column.end(), target);
    }
}

static auto
_multiply_transposed(const CPackedMatrix &metric, double *values, const size_t ncols) -> void
{
    const auto naux = metric.number_of_rows();

    auto factor = std::vector<double>(naux * naux, 0.0);

    metric.to_dense(factor.data());

    _multiply_transposed(factor.data(), naux, values, ncols, metric.get_type() != mat_t::symmetric);
}

auto
CSimdRIJKGradientDriver::_apply_transposed_factor(const CPackedMatrix &metric,
                                                  double              *values,
                                                  const size_t         ncols) const -> void
{
    _multiply_transposed(metric, values, ncols);
}

auto
CSimdRIJKGradientDriver::_apply_transposed_factor(const CPackedMatrix        &metric,
                                                  std::vector<CPackedMatrix> &matrices) const -> void
{
    // NOTE: the auxiliary index is the one the factor is applied over, and it is
    // the index of the vector rather than an index inside a matrix. The elements
    // of one place of the matrices are therefore gathered into a column, the
    // factor applied to it, and the column scattered back.

    if (matrices.empty()) return;

    const auto naux = matrices.size();

    const auto nelements = matrices.front().number_of_elements();

    // NOTE: the transpose of the factor, written out once. For the inverted
    // Cholesky factor the element of the result at p reads the rows at and below p,
    // which is the transpose of a lower triangular matrix read as it stands. For the
    // inverted square root there is nothing to skip: it is symmetric, so its
    // transpose is itself and the whole of it is written. The expansion it is built
    // from is released before the arrays which are the size of the whole phase are
    // taken.

    const auto triangular = (metric.get_type() != mat_t::symmetric);

    auto transposed = std::vector<double>(naux * naux, 0.0);

    {
        auto factor = std::vector<double>(naux * naux, 0.0);

        metric.to_dense(factor.data());

        for (size_t p = 0; p < naux; p++)
        {
            for (size_t q = (triangular ? p : 0); q < naux; q++)
            {
                transposed[p * naux + q] = factor[q * naux + p];
            }
        }
    }

    // NOTE: the auxiliary index is the one the factor is applied over, and it is
    // the index of the vector rather than an index inside a matrix. Gathering the
    // matrices into one array indexed by the auxiliary function and then by the
    // element makes that index the one a single product contracts, so the whole
    // phase is one multiply of the library's instead of one of ours for every
    // element of a matrix -- eight thousand calls on a molecule of any size, each
    // of them a multiply of a matrix by a single column.

    // NOTE: the elements in panels, so the two arrays which are the auxiliary
    // basis times the elements are bounded by the budget rather than by the
    // problem. The factor is the square of the auxiliary basis and cannot be
    // divided, so it is taken off the budget before the panel is sized. At the
    // default budget a molecule of any size this driver holds B vectors for is
    // one panel, and the division costs nothing; it is there for the case the
    // note above describes, where the elements alone are gigabytes.

    const auto fixed = naux * naux * sizeof(double);

    const auto spare = (_budget > fixed) ? _budget - fixed : size_t{0};

    const auto per_element = 2 * naux * sizeof(double);

    const auto by_memory = spare / std::max(per_element, size_t{1});

    const auto npanel = std::min(nelements, std::max(_min_batch, by_memory));

    auto gathered = std::vector<double>(naux * npanel, 0.0);

    auto result = std::vector<double>(naux * npanel, 0.0);

    const auto nrange = static_cast<int>(naux);

    for (size_t first = 0; first < nelements; first += npanel)
    {
        const auto count = std::min(npanel, nelements - first);

        // NOTE: the panel is packed with the width it actually has and not with
        // the width of the storage, so the last and shorter one is a matrix the
        // multiply reads as it stands rather than one with a stride of its own.

#pragma omp parallel for schedule(static)
        for (int at = 0; at < nrange; at++)
        {
            const auto q = static_cast<size_t>(at);

            std::copy_n(matrices[q].data() + first, count, gathered.data() + q * count);
        }

        tdenblas::threadedMultAB(naux, count, naux, 1.0, transposed.data(), naux, gathered.data(), count, 0.0,
                                 result.data(), count);

#pragma omp parallel for schedule(static)
        for (int at = 0; at < nrange; at++)
        {
            const auto q = static_cast<size_t>(at);

            std::copy_n(result.data() + q * count, count, matrices[q].data() + first);
        }
    }
}

auto
CSimdRIJKGradientDriver::_close_orbitals(const std::vector<double> &transposed,
                                         const size_t               nao,
                                         const size_t               norbs,
                                         const CPackedMatrix       &half) const -> CPackedMatrix
{
    // NOTE: the second half of the transformation, d(q)_ij = sum over mu of
    // C_mu,i W(q)_mu,j, which is one product of the transposed coefficients with
    // the half transformed matrix. The result is symmetric and only its lower
    // triangle is kept, but the product forms the square: the symmetric product
    // of the library would need the two factors to be the same matrix, and these
    // are not.

    auto dense_w = std::vector<double>(nao * norbs, 0.0);

    half.to_dense(dense_w.data());

    auto square = std::vector<double>(norbs * norbs, 0.0);

    tdenblas::threadedMultAB(norbs, norbs, nao, 1.0, transposed.data(), nao, dense_w.data(), norbs, 0.0,
                             square.data(), norbs);

    auto closed = CPackedMatrix(norbs, norbs, mat_t::symmetric);

    for (size_t i = 0; i < norbs; i++)
    {
        for (size_t j = 0; j <= i; j++)
        {
            closed.data()[closed.index(i, j)] = square[i * norbs + j];
        }
    }

    return closed;
}

auto
CSimdRIJKGradientDriver::_close_general(const std::vector<double> &transposed_right,
                                        const size_t               nao,
                                        const size_t               nleft,
                                        const size_t               nright,
                                        const CPackedMatrix       &half) const -> CPackedMatrix
{
    // NOTE: e(q) = R transposed B(q) L, one full matrix per auxiliary function.
    // The half transformed vector is B(q) L; closing it with R transposed is one
    // product of the right factor with the half transformed one.

    auto dense_half = std::vector<double>(nao * nleft, 0.0);

    half.to_dense(dense_half.data());

    auto closed = CPackedMatrix(nright, nleft, mat_t::general);

    tdenblas::threadedMultAB(nright, nleft, nao, 1.0, transposed_right.data(), nao,
                             dense_half.data(), nleft, 0.0, closed.data(), nleft);

    return closed;
}

auto
CSimdRIJKGradientDriver::_check_metric(const CPackedMatrix &metric, const CMolecularBasis &aux_basis) const -> void
{
    // NOTE: the gradient needs the inverse of the metric applied twice, once as
    // the factor and once as its transpose. **Either inversion gives that**: M
    // transposed times M is the inverse of the metric for the inverted Cholesky
    // factor and for the inverted square root alike, which is why the energy takes
    // either. This driver once refused the root, and said it was because the two do
    // not close the same sum; they do. What the refusal was really protecting was a
    // multiply which skipped everything below the diagonal, and that now reads the
    // type and takes the whole matrix where it has to.
    //
    // Which of them it was handed is read from the type -- a factor is lower
    // triangular and a root is symmetric -- rather than from a flag beside it, the
    // way the Fock driver reads it.
    //
    // A range separated gradient has no choice in the matter: the attenuated metric
    // is numerically singular and its factorization fails on some fitting sets and
    // succeeds on others, so both kinds arrive.

    errors::assertMsgCritical(
        metric.number_of_rows() > 0,
        std::string("SimdRIJKGradientDriver: The metric is empty. The direct mode forms no inverted "
                    "factor, and this driver needs the one the mode which holds the B vectors forms"));

    errors::assertMsgCritical(
        metric.number_of_rows() == aux_basis.dimensions_of_basis(),
        std::string("SimdRIJKGradientDriver: The metric is not of the auxiliary basis"));
}

auto
CSimdRIJKGradientDriver::_gram(const std::vector<CPackedMatrix> &orbital_densities,
                               const size_t                      naux,
                               const size_t                      norbs) const -> std::vector<double>
{
    auto gram = std::vector<double>();

        // the elements of one packed matrix of the orbitals, which is what the
        // Gram product sums over

        const auto nelements = orbital_densities.front().number_of_elements();

        gram.assign(naux * naux, 0.0);

        auto weight = std::vector<double>(nelements, 0.0);

        for (size_t i = 0; i < norbs; i++)
        {
            for (size_t j = 0; j <= i; j++)
            {
                weight[i * (i + 1) / 2 + j] = (i == j) ? 1.0 : std::sqrt(2.0);
            }
        }

        // NOTE: the elements in panels, as the factor above is, so the weighted
        // copy is bounded by the budget. The result it adds into is the square of
        // the auxiliary basis and cannot be divided, so it is taken off first.

        const auto fixed = naux * naux * sizeof(double);

        const auto spare = (_budget > fixed) ? _budget - fixed : size_t{0};

        const auto per_element = naux * sizeof(double);

        const auto by_memory = spare / std::max(per_element, size_t{1});

        const auto npanel = std::min(nelements, std::max(_min_batch, by_memory));

        auto scaled = std::vector<double>(naux * npanel, 0.0);

        const auto nrange = static_cast<int>(naux);

        for (size_t first = 0; first < nelements; first += npanel)
        {
            const auto count = std::min(npanel, nelements - first);

#pragma omp parallel for schedule(static)
            for (int at = 0; at < nrange; at++)
            {
                const auto q = static_cast<size_t>(at);

                const auto *values = orbital_densities[q].data() + first;

                for (size_t c = 0; c < count; c++)
                {
                    scaled[q * count + c] = weight[first + c] * values[c];
                }
            }

            tdenblas::threadedMultABt(naux, naux, count, 1.0, scaled.data(), count, scaled.data(), count, 1.0,
                                      gram.data(), naux);
        }

    return gram;
}

auto
CSimdRIJKGradientDriver::_orbital_densities(const CSparseTensor   &bq_vectors,
                                            const CMolecularBasis &basis,
                                            const CMolecularBasis &aux_basis,
                                            const CPackedMatrix   &metric,
                                            const CPackedMatrix   &coefficients) const
    -> std::vector<CPackedMatrix>
{
    const auto naux = aux_basis.dimensions_of_basis();

    const auto norbs = coefficients.number_of_columns();

    const auto nao = coefficients.number_of_rows();

    // NOTE: a spin which occupies nothing has no fitted densities and no exchange.
    // The hydrogen atom is one: one alpha orbital and no beta. Left to run, the
    // transformation asks the library for a product of no columns and it refuses.
    if (norbs == 0) return {};

    auto orbital_densities = std::vector<CPackedMatrix>();

    orbital_densities.reserve(naux);

    for (size_t q = 0; q < naux; q++)
    {
        orbital_densities.push_back(CPackedMatrix(norbs, norbs, mat_t::symmetric));
    }

    // NOTE: the half transformed W matrices are the basis functions times the
    // orbitals for every auxiliary function, which is the largest thing this
    // phase could hold and the one thing it must not hold whole: at two thousand
    // functions, two hundred orbitals and eight thousand auxiliary functions it
    // is twenty six gigabytes, where the fitted densities it closes them into are
    // one and a half. They are formed for a batch of the auxiliary basis, closed,
    // and the storage reused for the next batch.

    // NOTE: the transpose of the coefficients, formed once for the whole phase.
    // It is the basis functions times the orbitals, which is nothing beside the
    // matrices it multiplies, and it saves a transposed product per auxiliary
    // function and the reading of a transposed array in the inner loop.

    auto dense_c = std::vector<double>(nao * norbs, 0.0);

    coefficients.to_dense(dense_c.data());

    auto transposed = std::vector<double>(norbs * nao, 0.0);

    for (size_t mu = 0; mu < nao; mu++)
    {
        for (size_t i = 0; i < norbs; i++)
        {
            transposed[i * nao + mu] = dense_c[mu * norbs + i];
        }
    }

    const auto per_function = nao * norbs * sizeof(double);

    const auto by_memory = std::max(size_t{1}, _budget / std::max(per_function, size_t{1}));

    const auto nbatch = std::min(naux, std::max(_min_batch, by_memory));

    auto half = std::vector<CPackedMatrix>();

    for (size_t at = 0; at < nbatch; at++)
    {
        half.push_back(CPackedMatrix(nao, norbs, mat_t::general));
    }

    for (size_t first = 0; first < naux; first += nbatch)
    {
        const auto last = std::min(first + nbatch, naux);

        const auto count = last - first;

        auto functions = std::vector<size_t>(count);

        std::iota(functions.begin(), functions.end(), first);

        // NOTE: the last batch is shorter than the others and the transformation
        // fills what it is handed, so it is handed the front of the storage.

        if (count == nbatch)
        {
            _drv.compute_w_vectors(bq_vectors, basis, aux_basis, coefficients, functions, half);
        }
        else
        {
            auto tail = std::vector<CPackedMatrix>(half.begin(), half.begin() + static_cast<long>(count));

            _drv.compute_w_vectors(bq_vectors, basis, aux_basis, coefficients, functions, tail);

            std::copy(tail.begin(), tail.end(), half.begin());
        }

        const auto nrange = static_cast<int>(count);

#pragma omp parallel for schedule(static) if (nrange > 1)
        for (int at = 0; at < nrange; at++)
        {
            const auto q = static_cast<size_t>(at);

            orbital_densities[first + q] = _close_orbitals(transposed, nao, norbs, half[q]);
        }
    }

    _apply_transposed_factor(metric, orbital_densities);

    return orbital_densities;
}

// NOTE: the distributed phases. What divides is the auxiliary index: a rank owns
// the functions of the atoms whose B vectors it holds, forms their fitted densities
// from its own integrals, and never sees another rank's. The one place the index
// does not divide is the transposed factor of the metric, which reaches across the
// whole of it, and that is the one place the ranks talk. See the notes on
// TDistributedFit and on mpi_panel_partial.

auto
CSimdRIJKGradientDriver::_local_densities_for(const CSparseTensor        &bq_vectors,
                                              const CMolecularBasis      &basis,
                                              const CMolecularBasis      &aux_basis,
                                              const CPackedMatrix        &coefficients,
                                              const std::vector<size_t>  &functions,
                                              const size_t                naux,
                                              const size_t                budget,
                                              std::vector<CPackedMatrix> &target) const -> void
{
    const auto norbs = coefficients.number_of_columns();

    const auto nao = coefficients.number_of_rows();

    target.clear();

    // NOTE: a spin which occupies nothing has no fitted densities and no exchange.

    if ((norbs == 0) || functions.empty()) return;

    target.resize(naux);

    auto transposed = std::vector<double>(norbs * nao, 0.0);

    {
        auto dense_c = std::vector<double>(nao * norbs, 0.0);

        coefficients.to_dense(dense_c.data());

        for (size_t mu = 0; mu < nao; mu++)
        {
            for (size_t ii = 0; ii < norbs; ii++) transposed[ii * nao + mu] = dense_c[mu * norbs + ii];
        }
    }

    const auto per_function = nao * norbs * sizeof(double);

    const auto batch_by_memory = std::max(size_t{1}, budget / std::max(per_function, size_t{1}));

    const auto nbatch = std::min(functions.size(), std::max(_min_batch, batch_by_memory));

    auto half = std::vector<CPackedMatrix>();

    for (size_t at = 0; at < nbatch; at++)
    {
        half.push_back(CPackedMatrix(nao, norbs, mat_t::general));
    }

    for (size_t first = 0; first < functions.size(); first += nbatch)
    {
        const auto last = std::min(first + nbatch, functions.size());

        const auto count = last - first;

        auto wanted = std::vector<size_t>(functions.begin() + static_cast<long>(first),
                                          functions.begin() + static_cast<long>(last));

        if (count == nbatch)
        {
            _drv.compute_w_vectors(bq_vectors, basis, aux_basis, coefficients, wanted, half);
        }
        else
        {
            auto tail = std::vector<CPackedMatrix>(half.begin(), half.begin() + static_cast<long>(count));

            _drv.compute_w_vectors(bq_vectors, basis, aux_basis, coefficients, wanted, tail);

            std::copy(tail.begin(), tail.end(), half.begin());
        }

        const auto nrange = static_cast<int>(count);

#pragma omp parallel for schedule(static) if (nrange > 1)
        for (int at = 0; at < nrange; at++)
        {
            const auto local = static_cast<size_t>(at);

            target[functions[first + local]] = _close_orbitals(transposed, nao, norbs, half[local]);
        }
    }
}

auto
CSimdRIJKGradientDriver::_local_densities_for_general(const CSparseTensor       &bq_vectors,
                                                      const CMolecularBasis     &basis,
                                                      const CMolecularBasis     &aux_basis,
                                                      const CPackedMatrix       &left,
                                                      const CPackedMatrix       &right,
                                                      const std::vector<size_t> &functions,
                                                      const size_t               naux,
                                                      const size_t               budget,
                                                      std::vector<CPackedMatrix> &target) const -> void
{
    const auto nao = left.number_of_rows();

    const auto nleft = left.number_of_columns();

    const auto nright = right.number_of_columns();

    target.clear();

    if ((nleft == 0) || (nright == 0) || (nleft != nright) || functions.empty()) return;

    target.resize(naux);

    auto transposed_right = std::vector<double>(nright * nao, 0.0);

    {
        auto dense_right = std::vector<double>(nao * nright, 0.0);

        right.to_dense(dense_right.data());

        for (size_t mu = 0; mu < nao; mu++)
        {
            for (size_t ii = 0; ii < nright; ii++) transposed_right[ii * nao + mu] = dense_right[mu * nright + ii];
        }
    }

    const auto per_function = nao * nleft * sizeof(double);

    const auto batch_by_memory = std::max(size_t{1}, budget / std::max(per_function, size_t{1}));

    const auto nbatch = std::min(functions.size(), std::max(_min_batch, batch_by_memory));

    auto half = std::vector<CPackedMatrix>();

    for (size_t at = 0; at < nbatch; at++)
    {
        half.push_back(CPackedMatrix(nao, nleft, mat_t::general));
    }

    for (size_t first = 0; first < functions.size(); first += nbatch)
    {
        const auto last = std::min(first + nbatch, functions.size());

        const auto count = last - first;

        auto wanted = std::vector<size_t>(functions.begin() + static_cast<long>(first),
                                          functions.begin() + static_cast<long>(last));

        if (count == nbatch)
        {
            _drv.compute_w_vectors(bq_vectors, basis, aux_basis, left, wanted, half);
        }
        else
        {
            auto tail = std::vector<CPackedMatrix>(half.begin(), half.begin() + static_cast<long>(count));

            _drv.compute_w_vectors(bq_vectors, basis, aux_basis, left, wanted, tail);

            std::copy(tail.begin(), tail.end(), half.begin());
        }

        const auto nrange = static_cast<int>(count);

#pragma omp parallel for schedule(static) if (nrange > 1)
        for (int at = 0; at < nrange; at++)
        {
            const auto local = static_cast<size_t>(at);

            target[functions[first + local]] =
                _close_general(transposed_right, nao, nleft, nright, half[local]);
        }
    }
}

auto
CSimdRIJKGradientDriver::mpi_local_densities(const CMolecule        &molecule,
                                             const CMolecularBasis  &basis,
                                             const CMolecularBasis  &aux_basis,
                                             const CSparseTensor    &bq_vectors,
                                             const CPackedMatrix    &density,
                                             const CPackedMatrix    &coefficients,
                                             const CPackedMatrix    &coefficients_beta,
                                             const std::vector<int> &aux_atoms,
                                             const size_t            budget) const -> TDistributedFit
{
    auto fit = TDistributedFit();

    fit.naux = aux_basis.dimensions_of_basis();

    const auto norbs = coefficients.number_of_columns();

    // NOTE: these are the atoms a rank was dealt, and a rank dealt none owns no
    // functions. When an empty list still meant every atom to aux_functions_of,
    // such a rank asked the transformation for every auxiliary function in the
    // molecule while holding the B vectors of none of them.

    fit.functions = simdri::aux_functions_of(aux_basis, aux_atoms);

    // the right hand side of the fitting, summed over this rank's B vectors alone.
    // The caller adds the ranks' and hands the sum back to mpi_set_fitting.

    fit.fitting = _drv.compute_y_vector(bq_vectors, basis, aux_basis, density);

    if (norbs == 0) return fit;

    fit.nelements = norbs * (norbs + 1) / 2;

    // NOTE: the panel is what the ranks exchange and what a rank holds of the whole
    // auxiliary basis at once, so it is sized from the budget this phase was given
    // rather than from the driver's. Under a communicator the ranks share a node and
    // the budget of one of them is not the budget of the machine.

    const auto by_memory = _panel_elements(fit.naux, budget);

    fit.npanel = std::min(fit.nelements, std::max(_min_batch, by_memory));

    // NOTE: **both spins' panel geometry is settled before anything returns.** The
    // second spin's used to be worked out further down, after the early return
    // below, so a rank which owned no auxiliary functions came back reporting no
    // beta panels while every other rank reported some. The caller loops over the
    // panels and reduces each one, so those ranks ran different numbers of
    // collectives and the job sat in Allreduce until it was killed -- which reads
    // as water taking minutes, not as the deadlock it is.

    if (coefficients_beta.number_of_columns() > 0)
    {
        const auto norbs_beta = coefficients_beta.number_of_columns();

        fit.nelements_beta = norbs_beta * (norbs_beta + 1) / 2;

        fit.npanel_beta = std::min(fit.nelements_beta, std::max(_min_batch, by_memory));
    }

    fit.densities.resize(fit.naux);

    fit.gram_rows.assign(fit.functions.size() * fit.naux, 0.0);

    if (fit.functions.empty()) return fit;

    // NOTE: the same B vectors serve both spins. What differs between them is the
    // orbitals the half transformed vectors are closed into, so a second spin is a
    // second closing and not a second pass over the integrals.

    _local_densities_for(bq_vectors, basis, aux_basis, coefficients, fit.functions, fit.naux, budget,
                         fit.densities);

    if (coefficients_beta.number_of_columns() > 0)
    {
        errors::assertMsgCritical(coefficients_beta.number_of_elements() == 0 ||
                                      (coefficients_beta.number_of_rows() == coefficients.number_of_rows()),
                                  std::string("SimdRIJKGradientDriver: The two spins' orbitals are not of "
                                              "the same basis"));

        _local_densities_for(bq_vectors, basis, aux_basis, coefficients_beta, fit.functions, fit.naux, budget,
                             fit.densities_beta);
    }

    // NOTE: the batch of half transformed vectors is freed here as in
    // mpi_local_densities_general, and returned for the same reason.

#ifdef __GLIBC__
    malloc_trim(0);
#endif

    return fit;
}

auto
CSimdRIJKGradientDriver::mpi_set_fitting(TDistributedFit           &fit,
                                         const CPackedMatrix       &metric,
                                         const std::vector<double> &total) const -> void
{
    errors::assertMsgCritical(total.size() == fit.naux,
                              std::string("SimdRIJKGradientDriver: The summed fitting is not of the "
                                          "auxiliary basis"));

    fit.fitting = total;

    _apply_transposed_factor(metric, fit.fitting.data(), 1);
}

auto
CSimdRIJKGradientDriver::mpi_clear_fitting(TDistributedFit &fit) const -> void
{
    fit.fitting.clear();
}

auto
CSimdRIJKGradientDriver::mpi_local_densities_general(const CMolecule        &molecule,
                                                     const CMolecularBasis  &basis,
                                                     const CMolecularBasis  &aux_basis,
                                                     const CSparseTensor    &bq_vectors,
                                                     const CPackedMatrix    &density_for_coulomb,
                                                     const CPackedMatrix    &left,
                                                     const CPackedMatrix    &right,
                                                     const std::vector<int> &aux_atoms,
                                                     const size_t            budget,
                                                     const bool              with_coulomb) const
    -> TGeneralDistributedFit
{
    auto fit = TGeneralDistributedFit();

    fit.naux = aux_basis.dimensions_of_basis();

    fit.norbs = left.number_of_columns();

    errors::assertMsgCritical(left.number_of_columns() == right.number_of_columns(),
                              std::string("SimdRIJKGradientDriver: The two factors of a general density have "
                                          "different ranks"));

    errors::assertMsgCritical(left.number_of_rows() == right.number_of_rows(),
                              std::string("SimdRIJKGradientDriver: The two factors of a general density have "
                                          "different basis dimensions"));

    // NOTE: a rank dealt no auxiliary atoms owns no functions, as in the packed
    // share.

    fit.functions = simdri::aux_functions_of(aux_basis, aux_atoms);

    if (with_coulomb)
    {
        fit.fitting = _drv.compute_y_vector(bq_vectors, basis, aux_basis, density_for_coulomb);
    }

    fit.gram_rows.assign(fit.functions.size() * fit.naux, 0.0);

    if (fit.norbs == 0)
    {
        fit.nelements = 0;

        fit.npanel = 0;

        return fit;
    }

    fit.nelements = fit.norbs * fit.norbs;

    const auto by_memory = _panel_elements(fit.naux, budget);

    fit.npanel = std::min(fit.nelements, std::max(_min_batch, by_memory));

    fit.densities.resize(fit.naux);

    if (fit.functions.empty()) return fit;

    _local_densities_for_general(bq_vectors, basis, aux_basis, left, right, fit.functions,
                                 fit.naux, budget, fit.densities);

    // NOTE: forming the fitted densities frees the batch of half transformed
    // vectors and the buffers of every thread, in blocks small enough that the
    // allocator keeps them rather than handing them back. Kept, they stayed
    // resident while the caller formed the panels, which were allocated beside
    // them, and the peak was no longer what peak_memory_general answers: for the
    // TDDFT gradient of two guanine molecules (C12H14N10O2) in def2-SVPD with
    // def2-universal-jkfit, one rank of 12 threads, a density of rank 316 grew
    // the peak by 6.8 GB, against 6.1 GB predicted for rank 344 (5.6 GB before
    // the margin), and by 4.9 GB with the blocks returned. They are returned
    // here.

#ifdef __GLIBC__
    malloc_trim(0);
#endif

    return fit;
}

auto
CSimdRIJKGradientDriver::mpi_set_fitting_general(TGeneralDistributedFit   &fit,
                                                 const CPackedMatrix       &metric,
                                                 const std::vector<double> &total) const -> void
{
    errors::assertMsgCritical(total.size() == fit.naux,
                              std::string("SimdRIJKGradientDriver: The summed general fitting is not of "
                                          "the auxiliary basis"));

    fit.fitting = total;

    _apply_transposed_factor(metric, fit.fitting.data(), 1);
}

auto
CSimdRIJKGradientDriver::mpi_clear_fitting_general(TGeneralDistributedFit &fit) const -> void
{
    fit.fitting.clear();
}

auto
CSimdRIJKGradientDriver::mpi_panel_partial_general(const TGeneralDistributedFit &fit,
                                                   const CPackedMatrix           &metric,
                                                   const size_t                   ipanel) const
    -> std::vector<double>
{
    const auto range = fit.panel_range(ipanel);

    const auto first = range.first;

    const auto count = range.second;

    if (count == 0) return {};

    auto partial = std::vector<double>(fit.naux * count, 0.0);

    if (fit.functions.empty() || fit.densities.empty()) return partial;

    auto gathered = std::vector<double>(fit.functions.size() * count, 0.0);

    const auto nowned = static_cast<int>(fit.functions.size());

#pragma omp parallel for schedule(static)
    for (int at = 0; at < nowned; at++)
    {
        const auto k = static_cast<size_t>(at);

        const auto &matrix = fit.densities[fit.functions[k]];

        if (matrix.number_of_elements() == 0) continue;

        std::copy_n(matrix.data() + first, count, gathered.data() + k * count);
    }

    // NOTE: the columns are cut from the whole factor at the first panel and kept,
    // as every panel reads the same ones.
    if (fit.columns.empty()) fit.columns = _transposed_columns(metric, fit.functions, fit.naux);

    tdenblas::threadedMultAB(fit.naux, count, fit.functions.size(), 1.0, fit.columns.data(),
                             fit.functions.size(), gathered.data(), count, 0.0, partial.data(),
                             count);

    return partial;
}

auto
CSimdRIJKGradientDriver::mpi_panel_absorb_general(TGeneralDistributedFit &fit,
                                                  const size_t            ipanel,
                                                  const double           *reduced,
                                                  const size_t            size) const -> void
{
    const auto range = fit.panel_range(ipanel);

    const auto first = range.first;

    const auto count = range.second;

    if (count == 0) return;

    errors::assertMsgCritical(size == fit.naux * count,
                              std::string("SimdRIJKGradientDriver: The reduced general panel is not of "
                                          "the auxiliary basis"));

    const auto nowned = static_cast<int>(fit.functions.size());

#pragma omp parallel for schedule(static)
    for (int at = 0; at < nowned; at++)
    {
        const auto k = static_cast<size_t>(at);

        auto &matrix = fit.densities[fit.functions[k]];

        if (matrix.number_of_elements() == 0) continue;

        std::copy_n(reduced + fit.functions[k] * count, count, matrix.data() + first);
    }
}

auto
CSimdRIJKGradientDriver::mpi_gram_panel_partial_general(const TGeneralDistributedFit &fit,
                                                        const size_t                   ipanel) const
    -> std::vector<double>
{
    const auto range = fit.panel_range(ipanel);

    const auto first = range.first;

    const auto count = range.second;

    if (count == 0) return {};

    auto partial = std::vector<double>(fit.naux * count, 0.0);

    if (fit.functions.empty() || fit.densities.empty() || (fit.norbs == 0)) return partial;

    const auto nowned = static_cast<int>(fit.functions.size());

#pragma omp parallel for schedule(static)
    for (int at = 0; at < nowned; at++)
    {
        const auto k = static_cast<size_t>(at);

        const auto &matrix = fit.densities[fit.functions[k]];

        if (matrix.number_of_elements() == 0) continue;

        for (size_t c = 0; c < count; c++)
        {
            const auto element = first + c;

            const auto i = element / fit.norbs;

            const auto j = element % fit.norbs;

            partial[fit.functions[k] * count + c] = matrix.data()[j * fit.norbs + i];
        }
    }

    return partial;
}

auto
CSimdRIJKGradientDriver::mpi_gram_panel_absorb_general(TGeneralDistributedFit &fit,
                                                       const size_t            ipanel,
                                                       const double           *reduced,
                                                       const size_t            size) const -> void
{
    const auto range = fit.panel_range(ipanel);

    const auto first = range.first;

    const auto count = range.second;

    if (count == 0) return;

    errors::assertMsgCritical(size == fit.naux * count,
                              std::string("SimdRIJKGradientDriver: The reduced general Gram panel is "
                                          "not of the auxiliary basis"));

    const auto nowned = fit.functions.size();

    if (nowned == 0) return;

    auto local = std::vector<double>(nowned * count, 0.0);

#pragma omp parallel for schedule(static)
    for (int at = 0; at < static_cast<int>(nowned); at++)
    {
        const auto k = static_cast<size_t>(at);

        const auto &matrix = fit.densities[fit.functions[k]];

        if (matrix.number_of_elements() == 0) continue;

        std::copy_n(matrix.data() + first, count, local.data() + k * count);
    }

    tdenblas::threadedMultABt(nowned, fit.naux, count, 1.0, local.data(), count, reduced, count,
                              1.0, fit.gram_rows.data(), fit.naux);
}

auto
CSimdRIJKGradientDriver::mpi_omega_general(const TGeneralDistributedFit &fit,
                                           const double                 *gram,
                                           const size_t                  size,
                                           const double                  exchange_scaling_factor) const
    -> CPackedMatrix
{
    const auto naux = fit.naux;

    auto omega = CPackedMatrix(naux, naux, mat_t::symmetric);

    omega.zero();

    const auto has_gram = (gram != nullptr) && (size > 0) && (exchange_scaling_factor != 0.0);

    errors::assertMsgCritical((!has_gram) || (size == naux * naux),
                              std::string("SimdRIJKGradientDriver: The gathered general Gram is not the "
                                          "square of the auxiliary basis"));

    const auto has_coulomb = (!fit.fitting.empty());

    for (size_t p = 0; p < naux; p++)
    {
        for (size_t q = 0; q <= p; q++)
        {
            auto value = has_coulomb ? 2.0 * fit.fitting[p] * fit.fitting[q] : 0.0;

            if (has_gram) value -= exchange_scaling_factor * gram[p * naux + q];

            omega.data()[omega.index(p, q)] = value;
        }
    }

    return omega;
}

auto
CSimdRIJKGradientDriver::mpi_compute_share_general(const CMolecule                &molecule,
                                                   const CMolecularBasis          &basis,
                                                   const CMolecularBasis          &aux_basis,
                                                   const TGeneralDistributedFit   &fit,
                                                   const CPackedMatrix            &density_for_coulomb,
                                                   const CPackedMatrix            &left,
                                                   const CPackedMatrix            &right,
                                                   const CPackedMatrix            &omega,
                                                   const double                    exchange_scaling_factor,
                                                   const std::vector<int>         &atoms,
                                                   const std::vector<int>         &aux_atoms) const
    -> CPackedMatrix
{
    const auto natoms = molecule.number_of_atoms();

    auto gradient = CPackedMatrix(natoms, 3, mat_t::general);

    gradient.zero();

    auto wanted = std::vector<bool>(natoms, false);

    for (const auto iatom : atoms)
    {
        errors::assertMsgCritical((iatom >= 0) && (static_cast<size_t>(iatom) < natoms),
                                  std::string("SimdRIJKGradientDriver: An atom outside the molecule was "
                                              "asked for"));

        wanted[static_cast<size_t>(iatom)] = true;
    }

    const auto spins = std::vector<TExchangeSpin>{{&left, &fit.densities, &right}};

    const auto coulomb_factor = fit.fitting.empty() ? 0.0 : 4.0;

    const auto exchange_factor = -2.0 * exchange_scaling_factor;

    _compute_three_center(gradient, molecule, basis, aux_basis, fit.fitting, density_for_coulomb, spins,
                          coulomb_factor, exchange_factor, wanted, aux_atoms);

    if (omega.number_of_elements() > 0)
    {
        const auto two_center = CSimdTwoCenterElectronRepulsionGradientDriver(_block_size);

        const auto metric_part = two_center.compute(molecule, aux_basis, omega, atoms);

        for (size_t iatom = 0; iatom < natoms; iatom++)
        {
            for (size_t c = 0; c < 3; c++)
            {
                gradient.data()[gradient.index(iatom, c)] -= metric_part.at(iatom, c);
            }
        }
    }

    return gradient;
}

auto
CSimdRIJKGradientDriver::mpi_compute_share_rs_general(const CMolecule                &molecule,
                                                      const CMolecularBasis          &basis,
                                                      const CMolecularBasis          &aux_basis,
                                                      const TGeneralDistributedFit   &fit,
                                                      const TGeneralDistributedFit   &fit_erf,
                                                      const CPackedMatrix            &density_for_coulomb,
                                                      const CPackedMatrix            &left,
                                                      const CPackedMatrix            &right,
                                                      const CPackedMatrix            &omega_plain,
                                                      const CPackedMatrix            &omega_erf,
                                                      const double                    exchange_scaling_factor,
                                                      const double                    erf_exchange_scaling_factor,
                                                      const double                    omega,
                                                      const std::vector<int>         &atoms,
                                                      const std::vector<int>         &aux_atoms) const
    -> CPackedMatrix
{
    errors::assertMsgCritical(omega > 0.0,
                              std::string("SimdRIJKGradientDriver: A range separated general share was "
                                          "asked for without a range separation parameter"));

    const auto natoms = molecule.number_of_atoms();

    auto gradient = CPackedMatrix(natoms, 3, mat_t::general);

    gradient.zero();

    auto wanted = std::vector<bool>(natoms, false);

    for (const auto iatom : atoms)
    {
        errors::assertMsgCritical((iatom >= 0) && (static_cast<size_t>(iatom) < natoms),
                                  std::string("SimdRIJKGradientDriver: An atom outside the molecule was "
                                              "asked for"));

        wanted[static_cast<size_t>(iatom)] = true;
    }

    const auto spins = std::vector<TExchangeSpin>{{&left, &fit.densities, &right}};

    const auto spins_erf = std::vector<TExchangeSpin>{{&left, &fit_erf.densities, &right}};

    const auto coulomb_factor = fit.fitting.empty() ? 0.0 : 4.0;

    const auto exchange_factor = -2.0 * exchange_scaling_factor;

    const auto erf_factor = -2.0 * erf_exchange_scaling_factor;

    _compute_three_center(gradient, molecule, basis, aux_basis, fit.fitting, density_for_coulomb, spins,
                          coulomb_factor, exchange_factor, wanted, aux_atoms, spins_erf, erf_factor, omega);

    if (omega_plain.number_of_elements() > 0)
    {
        const auto two_center = CSimdTwoCenterElectronRepulsionGradientRsDriver(_block_size);

        const auto parts = two_center.compute(molecule, aux_basis, omega_plain, omega_erf, omega, atoms);

        for (size_t iatom = 0; iatom < natoms; iatom++)
        {
            for (size_t c = 0; c < 3; c++)
            {
                gradient.data()[gradient.index(iatom, c)] -= parts.first.at(iatom, c);

                gradient.data()[gradient.index(iatom, c)] -= parts.second.at(iatom, c);
            }
        }
    }

    return gradient;
}

auto
CSimdRIJKGradientDriver::_panel_elements(const size_t naux, const size_t budget) -> size_t
{
    // NOTE: a panel and the copy of it which goes to the reduction are what the
    // budget bounds, hence the two. The cap holds the panel itself to a size which
    // is small beside the rest of the gradient: the reduction of it takes scratch
    // of its own size, and a panel of half the budget was several gigabytes.

    const auto by_memory = budget / std::max(2 * naux * sizeof(double), size_t{1});

    const auto by_cap = _max_panel / std::max(naux * sizeof(double), size_t{1});

    return std::min(by_memory, by_cap);
}

auto
CSimdRIJKGradientDriver::_transposed_columns(const CPackedMatrix       &metric,
                                             const std::vector<size_t> &columns,
                                             const size_t               naux) const -> std::vector<double>
{
    // NOTE: the columns of the transposed factor this rank owns, and not the whole
    // of it. The serial phase writes out the square of the auxiliary basis; here
    // only the columns of the owned functions are ever multiplied, and on eight
    // ranks that is an eighth of the array.

    const auto triangular = (metric.get_type() != mat_t::symmetric);

    auto factor = std::vector<double>(naux * naux, 0.0);

    metric.to_dense(factor.data());

    auto columns_of = std::vector<double>(naux * columns.size(), 0.0);

    const auto nrange = static_cast<int>(naux);

#pragma omp parallel for schedule(static)
    for (int at = 0; at < nrange; at++)
    {
        const auto p = static_cast<size_t>(at);

        for (size_t k = 0; k < columns.size(); k++)
        {
            const auto q = columns[k];

            // the transpose: the element at (p, q) of it is the element at (q, p) of
            // the factor, and a triangular factor has nothing below the diagonal.

            if (triangular && (q < p)) continue;

            columns_of[p * columns.size() + k] = factor[q * naux + p];
        }
    }

    return columns_of;
}

auto
CSimdRIJKGradientDriver::mpi_panel_partial(const TDistributedFit &fit,
                                           const CPackedMatrix   &metric,
                                           const size_t           ipanel,
                                           const bool             beta) const -> std::vector<double>
{
    const auto range = fit.panel_range(ipanel, beta);

    const auto first = range.first;

    const auto count = range.second;

    if (count == 0) return {};

    auto partial = std::vector<double>(fit.naux * count, 0.0);

    const auto &densities = beta ? fit.densities_beta : fit.densities;

    if (fit.functions.empty() || densities.empty()) return partial;

    // this rank's rows of the panel, gathered so that the owned auxiliary index is
    // the one a single product contracts

    auto gathered = std::vector<double>(fit.functions.size() * count, 0.0);

    const auto nowned = static_cast<int>(fit.functions.size());

#pragma omp parallel for schedule(static)
    for (int at = 0; at < nowned; at++)
    {
        const auto k = static_cast<size_t>(at);

        const auto &matrix = densities[fit.functions[k]];

        if (matrix.number_of_elements() == 0) continue;

        std::copy_n(matrix.data() + first, count, gathered.data() + k * count);
    }

    // NOTE: the columns are cut from the whole factor at the first panel and kept.
    // Cutting them again for every panel expanded the whole factor every time, which
    // the cap on a panel would have multiplied: 417 atoms of water in def2-SVP over
    // sixteen ranks take 29 panels under the cap against eight without it, and
    // the factor of their auxiliary basis is two gigabytes.
    if (fit.columns.empty()) fit.columns = _transposed_columns(metric, fit.functions, fit.naux);

    tdenblas::threadedMultAB(fit.naux, count, fit.functions.size(), 1.0, fit.columns.data(), fit.functions.size(),
                             gathered.data(), count, 0.0, partial.data(), count);

    return partial;
}

auto
CSimdRIJKGradientDriver::mpi_panel_absorb(TDistributedFit &fit,
                                          const size_t     ipanel,
                                          const double    *reduced,
                                          const size_t     size,
                                          const bool       beta) const -> void
{
    const auto range = fit.panel_range(ipanel, beta);

    const auto first = range.first;

    const auto count = range.second;

    if (count == 0) return;

    errors::assertMsgCritical(size == fit.naux * count,
                              std::string("SimdRIJKGradientDriver: The reduced panel is not the auxiliary "
                                          "basis by the elements of the panel"));

    auto &densities = beta ? fit.densities_beta : fit.densities;

    // the rows this rank owns, written back over the ones it formed. What was there
    // was the fitted density before the metric; what goes in is after it.

    const auto nowned = static_cast<int>(fit.functions.size());

#pragma omp parallel for schedule(static)
    for (int at = 0; at < nowned; at++)
    {
        const auto k = static_cast<size_t>(at);

        auto &matrix = densities[fit.functions[k]];

        if (matrix.number_of_elements() == 0) continue;

        std::copy_n(reduced + fit.functions[k] * count, count, matrix.data() + first);
    }

    // and this rank's rows of the Gram, from the whole of the panel while it is
    // here. The weights are the ones the serial phase uses: an element off the
    // diagonal of a packed matrix stands for two of the sum over the pairs of
    // orbitals, and the root of that multiplies once from each side.

    // NOTE: the two spins add into one Gram, as they do in the serial phase, so the
    // second is accumulated into the same rows rather than into rows of its own.

    // NOTE: the weights are written out over the whole of the elements and the
    // panel's slice taken, which is the same double loop the serial Gram uses. It
    // is the orbitals squared over two doubles and is nothing beside the products
    // below; working the row of an element out from the element instead would be an
    // inverse triangular number, and getting it wrong would weight the Gram wrongly
    // in a way no dimension check would catch.

    size_t norbs = 0;

    for (const auto q : fit.functions)
    {
        if (densities[q].number_of_elements() > 0)
        {
            norbs = densities[q].number_of_rows();

            break;
        }
    }

    if (norbs == 0) return;

    auto all_weights = std::vector<double>(beta ? fit.nelements_beta : fit.nelements, 0.0);

    for (size_t i = 0; i < norbs; i++)
    {
        for (size_t j = 0; j <= i; j++)
        {
            all_weights[i * (i + 1) / 2 + j] = (i == j) ? 1.0 : std::sqrt(2.0);
        }
    }

    auto weight = std::vector<double>(all_weights.begin() + static_cast<long>(first),
                                      all_weights.begin() + static_cast<long>(first + count));

    auto scaled = std::vector<double>(fit.naux * count, 0.0);

    const auto nrange = static_cast<int>(fit.naux);

#pragma omp parallel for schedule(static)
    for (int at = 0; at < nrange; at++)
    {
        const auto q = static_cast<size_t>(at);

        for (size_t c = 0; c < count; c++)
        {
            scaled[q * count + c] = weight[c] * reduced[q * count + c];
        }
    }

    // rows of this rank against the whole: gram_rows(|owned| x naux) += owned(|owned| x count) * scaled^T

    auto owned = std::vector<double>(fit.functions.size() * count, 0.0);

#pragma omp parallel for schedule(static)
    for (int at = 0; at < nowned; at++)
    {
        const auto k = static_cast<size_t>(at);

        std::copy_n(scaled.data() + fit.functions[k] * count, count, owned.data() + k * count);
    }

    tdenblas::threadedMultABt(fit.functions.size(), fit.naux, count, 1.0, owned.data(), count, scaled.data(), count,
                              1.0, fit.gram_rows.data(), fit.naux);
}

auto
CSimdRIJKGradientDriver::mpi_omega(const TDistributedFit &fit,
                                   const double          *gram,
                                   const size_t           size,
                                   const double           exchange_scaling_factor,
                                   const bool             open_shell) const -> CPackedMatrix
{
    const auto naux = fit.naux;

    auto omega = CPackedMatrix(naux, naux, mat_t::symmetric);

    omega.zero();

    const auto has_gram = (gram != nullptr) && (size > 0) && (exchange_scaling_factor != 0.0);

    errors::assertMsgCritical((!has_gram) || (size == naux * naux),
                              std::string("SimdRIJKGradientDriver: The gathered Gram is not the square of "
                                          "the auxiliary basis"));

    // NOTE: the same factors the serial phases carry, and for the same reasons. A
    // closed shell is handed one spin's density and carries two on the Coulomb and
    // one on a single spin's Gram; an open shell is handed the total and carries a
    // half on each, the two spins having been added into one Gram already.

    const auto coulomb_factor = open_shell ? 0.5 : 2.0;

    const auto exchange_factor = open_shell ? 0.5 * exchange_scaling_factor : exchange_scaling_factor;

    // NOTE: an empty fitting is how the attenuated operator says it has no Coulomb
    // term, which is the same signal the serial phase uses: it returns the fitting
    // empty rather than as zeros, so that a caller which reaches for it gets an
    // error and not a number which looks like an answer.

    const auto has_coulomb = (!fit.fitting.empty());

    for (size_t p = 0; p < naux; p++)
    {
        for (size_t q = 0; q <= p; q++)
        {
            auto value = has_coulomb ? coulomb_factor * fit.fitting[p] * fit.fitting[q] : 0.0;

            if (has_gram) value -= exchange_factor * gram[p * naux + q];

            omega.data()[omega.index(p, q)] = value;
        }
    }

    return omega;
}

auto
CSimdRIJKGradientDriver::mpi_compute_share(const CMolecule        &molecule,
                                           const CMolecularBasis  &basis,
                                           const CMolecularBasis  &aux_basis,
                                           const TDistributedFit  &fit,
                                           const CPackedMatrix    &density,
                                           const CPackedMatrix    &coefficients,
                                           const CPackedMatrix    &coefficients_beta,
                                           const CPackedMatrix    &omega,
                                           const double            exchange_scaling_factor,
                                           const std::vector<int> &atoms,
                                           const std::vector<int> &aux_atoms) const -> CPackedMatrix
{
    const auto natoms = molecule.number_of_atoms();

    auto gradient = CPackedMatrix(natoms, 3, mat_t::general);

    gradient.zero();

    auto wanted = std::vector<bool>(natoms, false);

    for (const auto iatom : atoms)
    {
        errors::assertMsgCritical((iatom >= 0) && (static_cast<size_t>(iatom) < natoms),
                                  std::string("SimdRIJKGradientDriver: An atom outside the molecule was "
                                              "asked for"));

        wanted[static_cast<size_t>(iatom)] = true;
    }

    // NOTE: the fitted densities are the length of the whole auxiliary basis with
    // only this rank's entries filled, and the contraction below reads them only for
    // the auxiliary atoms it is given, which are this rank's. An entry of another
    // rank's is never touched, which is what lets the serial contraction stand
    // unchanged under a communicator.

    const auto open_shell = (!fit.densities_beta.empty());

    // NOTE: each spin with its own orbitals. Handing the first spin's for both is
    // the kind of mistake which leaves a gradient that looks like a gradient.

    const auto spins = open_shell
                           ? std::vector<TExchangeSpin>{{&coefficients, &fit.densities},
                                                        {&coefficients_beta, &fit.densities_beta}}
                           : std::vector<TExchangeSpin>{{&coefficients, &fit.densities}};

    const auto coulomb_factor = open_shell ? 1.0 : 4.0;

    const auto exchange_factor = open_shell ? -exchange_scaling_factor : -2.0 * exchange_scaling_factor;

    // NOTE: a rank dealt no auxiliary atoms adds no three-center term, which is
    // what the contraction answers for an empty list.

    _compute_three_center(gradient, molecule, basis, aux_basis, fit.fitting, density, spins, coulomb_factor,
                          exchange_factor, wanted, aux_atoms);

    // NOTE: the two-center term is asked of one rank alone. Omega is of the whole
    // auxiliary basis on every rank, so every rank could form it and the ranks would
    // then add it as many times as there are of them. An empty matrix is how a rank
    // says it is not the one.

    if (omega.number_of_elements() > 0)
    {
        const auto two_center = CSimdTwoCenterElectronRepulsionGradientDriver(_block_size);

        const auto metric_part = two_center.compute(molecule, aux_basis, omega, atoms);

        for (size_t iatom = 0; iatom < natoms; iatom++)
        {
            for (size_t c = 0; c < 3; c++)
            {
                gradient.data()[gradient.index(iatom, c)] -= metric_part.at(iatom, c);
            }
        }
    }

    return gradient;
}

auto
CSimdRIJKGradientDriver::mpi_compute_share_rs(const CMolecule        &molecule,
                                              const CMolecularBasis  &basis,
                                              const CMolecularBasis  &aux_basis,
                                              const TDistributedFit  &fit,
                                              const TDistributedFit  &fit_erf,
                                              const CPackedMatrix    &density,
                                              const CPackedMatrix    &coefficients,
                                              const CPackedMatrix    &coefficients_beta,
                                              const CPackedMatrix    &omega_plain,
                                              const CPackedMatrix    &omega_erf,
                                              const double            exchange_scaling_factor,
                                              const double            erf_exchange_scaling_factor,
                                              const double            omega,
                                              const std::vector<int> &atoms,
                                              const std::vector<int> &aux_atoms) const -> CPackedMatrix
{
    errors::assertMsgCritical(omega > 0.0,
                              std::string("SimdRIJKGradientDriver: A range separated share was asked for "
                                          "without a range separation parameter"));

    const auto natoms = molecule.number_of_atoms();

    auto gradient = CPackedMatrix(natoms, 3, mat_t::general);

    gradient.zero();

    auto wanted = std::vector<bool>(natoms, false);

    for (const auto iatom : atoms)
    {
        errors::assertMsgCritical((iatom >= 0) && (static_cast<size_t>(iatom) < natoms),
                                  std::string("SimdRIJKGradientDriver: An atom outside the molecule was "
                                              "asked for"));

        wanted[static_cast<size_t>(iatom)] = true;
    }

    const auto open_shell = (!fit.densities_beta.empty());

    const auto spins = open_shell
                           ? std::vector<TExchangeSpin>{{&coefficients, &fit.densities},
                                                        {&coefficients_beta, &fit.densities_beta}}
                           : std::vector<TExchangeSpin>{{&coefficients, &fit.densities}};

    const auto spins_erf = open_shell
                               ? std::vector<TExchangeSpin>{{&coefficients, &fit_erf.densities},
                                                            {&coefficients_beta, &fit_erf.densities_beta}}
                               : std::vector<TExchangeSpin>{{&coefficients, &fit_erf.densities}};

    // NOTE: the factors of the serial entry. The two operators come out of one call
    // of the derivative driver, so the attenuated term costs a second contraction
    // and not a second pass over the integrals; and the attenuated operator has no
    // Coulomb term, which is why only one Coulomb factor appears.

    const auto coulomb_factor = open_shell ? 1.0 : 4.0;

    const auto exchange_factor = open_shell ? -exchange_scaling_factor : -2.0 * exchange_scaling_factor;

    const auto erf_factor = open_shell ? -erf_exchange_scaling_factor : -2.0 * erf_exchange_scaling_factor;

    _compute_three_center(gradient, molecule, basis, aux_basis, fit.fitting, density, spins, coulomb_factor,
                          exchange_factor, wanted, aux_atoms, spins_erf, erf_factor, omega);

    if (omega_plain.number_of_elements() > 0)
    {
        const auto two_center = CSimdTwoCenterElectronRepulsionGradientRsDriver(_block_size);

        // NOTE: the attenuated driver answers with the two terms apart, the plain
        // operator's and the attenuated one's, and both are subtracted.

        const auto parts = two_center.compute(molecule, aux_basis, omega_plain, omega_erf, omega, atoms);

        for (size_t iatom = 0; iatom < natoms; iatom++)
        {
            for (size_t c = 0; c < 3; c++)
            {
                gradient.data()[gradient.index(iatom, c)] -= parts.first.at(iatom, c);

                gradient.data()[gradient.index(iatom, c)] -= parts.second.at(iatom, c);
            }
        }
    }

    return gradient;
}

auto
CSimdRIJKGradientDriver::fitted_densities(const CSparseTensor   &bq_vectors,
                                          const CMolecularBasis &basis,
                                          const CMolecularBasis &aux_basis,
                                          const CPackedMatrix   &metric,
                                          const CPackedMatrix   &density,
                                          const CPackedMatrix   &coefficients,
                                          const double           exchange_scaling_factor) const
    -> TFittedDensities
{
    _check_metric(metric, aux_basis);

    const auto naux = aux_basis.dimensions_of_basis();

    const auto norbs = coefficients.number_of_columns();

    // the fitting coefficients. compute_y_vector closes the sum over the basis
    // functions of the B vectors against the density, which is the factor already
    // applied once; the transpose of it applied to that is the inverse.

    auto fitting = _drv.compute_y_vector(bq_vectors, basis, aux_basis, density);

    _apply_transposed_factor(metric, fitting.data(), 1);

    // the fitted densities of the occupied orbitals. The first index is
    // transformed by the driver which holds the B vectors and the second here,
    // which leaves a symmetric matrix of the orbitals for each auxiliary
    // function; the metric is applied to those and never in the basis of the
    // atomic orbitals.

    auto orbital_densities = _orbital_densities(bq_vectors, basis, aux_basis, metric, coefficients);

    // and the two index fitted density, which the derivative of the metric is
    // contracted against. The exchange part is the Gram product of the fitted
    // densities of the orbitals and the Coulomb part is the outer product of the
    // fitting coefficients.

    auto omega = CPackedMatrix(naux, naux, mat_t::symmetric);

    omega.zero();

    // NOTE: the exchange part is the Gram product of the fitted densities over
    // every pair of auxiliary functions, which as a sum written out is the square
    // of the auxiliary basis times the square of the orbitals and was the whole
    // of this phase on a molecule of any size, on one thread. It is a product of
    // one matrix by its own transpose, so it is taken as one.
    //
    // The packed matrices hold the lower triangle, so an element off the diagonal
    // stands for two of the sum over the pairs of orbitals. Scaling each element
    // by the root of what it counts for puts that weight into the product: the
    // root multiplies twice, once from each side, and returns the two.

    auto gram = std::vector<double>();

    if (exchange_scaling_factor != 0.0)
    {
        gram = _gram(orbital_densities, naux, norbs);
    }

    for (size_t p = 0; p < naux; p++)
    {
        for (size_t q = 0; q <= p; q++)
        {
            auto value = 2.0 * fitting[p] * fitting[q];

            if (!gram.empty())
            {
                value -= exchange_scaling_factor * gram[p * naux + q];
            }

            omega.data()[omega.index(p, q)] = value;
        }
    }

    return {std::move(fitting), std::move(orbital_densities), {}, std::move(omega)};
}

auto
CSimdRIJKGradientDriver::compute_rs(const CMolecule        &molecule,
                                    const CMolecularBasis  &basis,
                                    const CMolecularBasis  &aux_basis,
                                    const CSparseTensor    &bq_vectors,
                                    const CSparseTensor    &bq_vectors_erf,
                                    const CPackedMatrix    &metric,
                                    const CPackedMatrix    &metric_erf,
                                    const CPackedMatrix    &density,
                                    const CPackedMatrix    &coefficients,
                                    const double            exchange_scaling_factor,
                                    const double            erf_exchange_scaling_factor,
                                    const double            omega,
                                    const std::vector<int> &atoms,
                                    const std::vector<int> &aux_atoms) const -> CPackedMatrix
{
    const auto natoms = molecule.number_of_atoms();

    for (const auto iatom : atoms)
    {
        errors::assertMsgCritical(
            (iatom >= 0) && (static_cast<size_t>(iatom) < natoms),
            std::string("SimdRIJKGradientDriver.compute_rs: Atom is not an atom of the molecule"));
    }

    errors::assertMsgCritical(
        std::set<int>(atoms.begin(), atoms.end()).size() == atoms.size(),
        std::string("SimdRIJKGradientDriver.compute_rs: An atom is named more than once"));

    errors::assertMsgCritical(
        density.get_type() == mat_t::symmetric,
        std::string("SimdRIJKGradientDriver.compute_rs: The density matrix is expected to be symmetric"));

    errors::assertMsgCritical(
        omega > 0.0,
        std::string("SimdRIJKGradientDriver.compute_rs: The range separation parameter must be positive. A "
                    "functional which is not range separated is served by compute"));

    auto gradient = CPackedMatrix(natoms, 3, mat_t::general);

    gradient.zero();

    if (atoms.empty()) return gradient;

    auto wanted = std::vector<bool>(natoms, false);

    for (const auto iatom : atoms) wanted[static_cast<size_t>(iatom)] = true;

    // NOTE: two sets of fitted densities. The plain one carries the Coulomb term
    // and the plain exchange; the attenuated one carries its exchange alone, is
    // fitted in its own metric, and comes back with an empty fitting.

    const auto fitted = fitted_densities(bq_vectors, basis, aux_basis, metric, density, coefficients,
                                         exchange_scaling_factor);

    const auto fitted_erf = fitted_densities_rs(bq_vectors_erf, basis, aux_basis, metric_erf, coefficients,
                                                erf_exchange_scaling_factor);

    // NOTE: the factors of a closed shell, as in compute above: the density handed
    // in is one spin's, so the Coulomb carries four and each exchange twice its
    // coefficient.

    const auto spins = std::vector<TExchangeSpin>{{&coefficients, &fitted.orbital_densities}};

    const auto spins_erf = std::vector<TExchangeSpin>{{&coefficients, &fitted_erf.orbital_densities}};

    _compute_three_center(gradient, molecule, basis, aux_basis, fitted.coefficients, density, spins,
                          4.0, -2.0 * exchange_scaling_factor, wanted, aux_atoms, spins_erf,
                          -2.0 * erf_exchange_scaling_factor, omega);

    // NOTE: both metric terms, from one call of the two-center range separated
    // driver. Each operator's derivative is contracted with its own weighted
    // density; crossing them would be a gradient of nothing.

    const auto two_center = CSimdTwoCenterElectronRepulsionGradientRsDriver(_block_size);

    const auto [metric_part, metric_part_erf] =
        two_center.compute(molecule, aux_basis, fitted.omega, fitted_erf.omega, omega, atoms);

    for (size_t iatom = 0; iatom < natoms; iatom++)
    {
        for (size_t c = 0; c < 3; c++)
        {
            gradient.data()[gradient.index(iatom, c)] -= metric_part.at(iatom, c);

            gradient.data()[gradient.index(iatom, c)] -= metric_part_erf.at(iatom, c);
        }
    }

    return gradient;
}

auto
CSimdRIJKGradientDriver::compute_rs(const CMolecule       &molecule,
                                    const CMolecularBasis &basis,
                                    const CMolecularBasis &aux_basis,
                                    const CSparseTensor   &bq_vectors,
                                    const CSparseTensor   &bq_vectors_erf,
                                    const CPackedMatrix   &metric,
                                    const CPackedMatrix   &metric_erf,
                                    const CPackedMatrix   &density,
                                    const CPackedMatrix   &coefficients,
                                    const double           exchange_scaling_factor,
                                    const double           erf_exchange_scaling_factor,
                                    const double           omega) const -> CPackedMatrix
{
    auto atoms = std::vector<int>(molecule.number_of_atoms());

    std::iota(atoms.begin(), atoms.end(), 0);

    return compute_rs(molecule, basis, aux_basis, bq_vectors, bq_vectors_erf, metric, metric_erf, density,
                      coefficients, exchange_scaling_factor, erf_exchange_scaling_factor, omega, atoms, atoms);
}

auto
CSimdRIJKGradientDriver::compute_open_shell_rs(const CMolecule        &molecule,
                                               const CMolecularBasis  &basis,
                                               const CMolecularBasis  &aux_basis,
                                               const CSparseTensor    &bq_vectors,
                                               const CSparseTensor    &bq_vectors_erf,
                                               const CPackedMatrix    &metric,
                                               const CPackedMatrix    &metric_erf,
                                               const CPackedMatrix    &density,
                                               const CPackedMatrix    &coefficients_alpha,
                                               const CPackedMatrix    &coefficients_beta,
                                               const double            exchange_scaling_factor,
                                               const double            erf_exchange_scaling_factor,
                                               const double            omega,
                                               const std::vector<int> &atoms,
                                               const std::vector<int> &aux_atoms) const -> CPackedMatrix
{
    const auto natoms = static_cast<size_t>(molecule.number_of_atoms());

    for (const auto iatom : atoms)
    {
        errors::assertMsgCritical(
            (iatom >= 0) && (static_cast<size_t>(iatom) < natoms),
            std::string("SimdRIJKGradientDriver.compute_open_shell_rs: Atom is not an atom of the molecule"));
    }

    errors::assertMsgCritical(
        std::set<int>(atoms.begin(), atoms.end()).size() == atoms.size(),
        std::string("SimdRIJKGradientDriver.compute_open_shell_rs: An atom is named more than once"));

    errors::assertMsgCritical(
        density.get_type() == mat_t::symmetric,
        std::string("SimdRIJKGradientDriver.compute_open_shell_rs: The density matrix is expected to be symmetric"));

    errors::assertMsgCritical(
        omega > 0.0,
        std::string("SimdRIJKGradientDriver.compute_open_shell_rs: The range separation parameter must be "
                    "positive. A functional which is not range separated is served by compute_open_shell"));

    auto gradient = CPackedMatrix(natoms, 3, mat_t::general);

    gradient.zero();

    if (atoms.empty()) return gradient;

    auto wanted = std::vector<bool>(natoms, false);

    for (const auto iatom : atoms) wanted[static_cast<size_t>(iatom)] = true;

    const auto fitted = fitted_densities_open_shell(bq_vectors, basis, aux_basis, metric, density,
                                                    coefficients_alpha, coefficients_beta,
                                                    exchange_scaling_factor);

    const auto fitted_erf = fitted_densities_open_shell_rs(bq_vectors_erf, basis, aux_basis, metric_erf,
                                                           coefficients_alpha, coefficients_beta,
                                                           erf_exchange_scaling_factor);

    // NOTE: the factors of an open shell, as in compute_open_shell above: the
    // density is the total one, so the Coulomb carries one and each spin's
    // exchange carries its coefficient once.

    const auto spins = std::vector<TExchangeSpin>{{&coefficients_alpha, &fitted.orbital_densities},
                                                  {&coefficients_beta, &fitted.orbital_densities_beta}};

    const auto spins_erf = std::vector<TExchangeSpin>{{&coefficients_alpha, &fitted_erf.orbital_densities},
                                                      {&coefficients_beta, &fitted_erf.orbital_densities_beta}};

    _compute_three_center(gradient, molecule, basis, aux_basis, fitted.coefficients, density, spins,
                          1.0, -exchange_scaling_factor, wanted, aux_atoms, spins_erf,
                          -erf_exchange_scaling_factor, omega);

    const auto two_center = CSimdTwoCenterElectronRepulsionGradientRsDriver(_block_size);

    const auto [metric_part, metric_part_erf] =
        two_center.compute(molecule, aux_basis, fitted.omega, fitted_erf.omega, omega, atoms);

    for (size_t iatom = 0; iatom < natoms; iatom++)
    {
        for (size_t c = 0; c < 3; c++)
        {
            gradient.data()[gradient.index(iatom, c)] -= metric_part.at(iatom, c);

            gradient.data()[gradient.index(iatom, c)] -= metric_part_erf.at(iatom, c);
        }
    }

    return gradient;
}

auto
CSimdRIJKGradientDriver::fitted_densities_rs(const CSparseTensor   &bq_vectors_erf,
                                             const CMolecularBasis &basis,
                                             const CMolecularBasis &aux_basis,
                                             const CPackedMatrix   &metric_erf,
                                             const CPackedMatrix   &coefficients,
                                             const double           erf_exchange_scaling_factor) const
    -> TFittedDensities
{
    _check_metric(metric_erf, aux_basis);

    const auto naux = aux_basis.dimensions_of_basis();

    const auto norbs = coefficients.number_of_columns();

    // NOTE: no fitting coefficients and no Coulomb part of Omega. The attenuated
    // operator appears in the Fock matrix only through the exchange; the Coulomb
    // term of a range separated functional is the whole of 1 / r and is fitted in
    // the plain metric by the routine above. Fitting the density in the attenuated
    // metric would be a well formed calculation of a quantity nothing wants.

    auto orbital_densities = _orbital_densities(bq_vectors_erf, basis, aux_basis, metric_erf, coefficients);

    auto omega = CPackedMatrix(naux, naux, mat_t::symmetric);

    omega.zero();

    if ((erf_exchange_scaling_factor != 0.0) && (norbs > 0))
    {
        const auto gram = _gram(orbital_densities, naux, norbs);

        for (size_t p = 0; p < naux; p++)
        {
            for (size_t q = 0; q <= p; q++)
            {
                omega.data()[omega.index(p, q)] = -erf_exchange_scaling_factor * gram[p * naux + q];
            }
        }
    }

    // NOTE: the fitting is returned empty rather than as zeros, so that a caller
    // which passes it to the three-center term with a Coulomb factor which is not
    // zero is stopped rather than quietly given nothing.

    return {std::vector<double>(), std::move(orbital_densities), {}, std::move(omega)};
}

auto
CSimdRIJKGradientDriver::fitted_densities_open_shell_rs(const CSparseTensor   &bq_vectors_erf,
                                                        const CMolecularBasis &basis,
                                                        const CMolecularBasis &aux_basis,
                                                        const CPackedMatrix   &metric_erf,
                                                        const CPackedMatrix   &coefficients_alpha,
                                                        const CPackedMatrix   &coefficients_beta,
                                                        const double           erf_exchange_scaling_factor) const
    -> TFittedDensities
{
    _check_metric(metric_erf, aux_basis);

    const auto naux = aux_basis.dimensions_of_basis();

    const auto norbs_alpha = coefficients_alpha.number_of_columns();

    const auto norbs_beta = coefficients_beta.number_of_columns();

    auto alpha = _orbital_densities(bq_vectors_erf, basis, aux_basis, metric_erf, coefficients_alpha);

    auto beta = _orbital_densities(bq_vectors_erf, basis, aux_basis, metric_erf, coefficients_beta);

    auto omega = CPackedMatrix(naux, naux, mat_t::symmetric);

    omega.zero();

    if (erf_exchange_scaling_factor != 0.0)
    {
        auto gram = std::vector<double>();

        if (norbs_alpha > 0) gram = _gram(alpha, naux, norbs_alpha);

        if (norbs_beta > 0)
        {
            auto other = _gram(beta, naux, norbs_beta);

            if (gram.empty())
            {
                gram = std::move(other);
            }
            else
            {
                for (size_t i = 0; i < gram.size(); i++) gram[i] += other[i];
            }
        }

        // NOTE: the half which the open shell carries, as in the routine above:
        // writing the closed shell expression in terms of a sum over the spins puts
        // a half on the exchange. Setting the two spins equal returns the closed
        // shell Omega of the attenuated operator exactly, which is the first check
        // to make on this.

        if (!gram.empty())
        {
            for (size_t p = 0; p < naux; p++)
            {
                for (size_t q = 0; q <= p; q++)
                {
                    omega.data()[omega.index(p, q)] =
                        -0.5 * erf_exchange_scaling_factor * gram[p * naux + q];
                }
            }
        }
    }

    return {std::vector<double>(), std::move(alpha), std::move(beta), std::move(omega)};
}

auto
CSimdRIJKGradientDriver::fitted_densities_open_shell(const CSparseTensor   &bq_vectors,
                                                     const CMolecularBasis &basis,
                                                     const CMolecularBasis &aux_basis,
                                                     const CPackedMatrix   &metric,
                                                     const CPackedMatrix   &density,
                                                     const CPackedMatrix   &coefficients_alpha,
                                                     const CPackedMatrix   &coefficients_beta,
                                                     const double           exchange_scaling_factor) const
    -> TFittedDensities
{
    _check_metric(metric, aux_basis);

    const auto naux = aux_basis.dimensions_of_basis();

    // NOTE: the density handed in is the total one, of both spins, so the fitting
    // coefficients are of the total density. The closed shell routine is handed
    // one spin's and carries the factors of two which follow from that; here they
    // are absent and the factors below are the plain ones.

    auto fitting = _drv.compute_y_vector(bq_vectors, basis, aux_basis, density);

    _apply_transposed_factor(metric, fitting.data(), 1);

    // the fitted densities of each spin's occupied orbitals

    auto alpha = _orbital_densities(bq_vectors, basis, aux_basis, metric, coefficients_alpha);

    auto beta = _orbital_densities(bq_vectors, basis, aux_basis, metric, coefficients_beta);

    auto omega = CPackedMatrix(naux, naux, mat_t::symmetric);

    omega.zero();

    // NOTE: the Gram product of each spin, added. A spin which occupies nothing
    // contributes none, which is the hydrogen atom and is not a special case here:
    // its list of fitted densities is empty and the product is skipped.

    auto gram = std::vector<double>();

    if (exchange_scaling_factor != 0.0)
    {
        const auto norbs_alpha = coefficients_alpha.number_of_columns();

        const auto norbs_beta = coefficients_beta.number_of_columns();

        if (norbs_alpha > 0) gram = _gram(alpha, naux, norbs_alpha);

        if (norbs_beta > 0)
        {
            auto other = _gram(beta, naux, norbs_beta);

            if (gram.empty())
            {
                gram = std::move(other);
            }
            else
            {
                for (size_t i = 0; i < gram.size(); i++) gram[i] += other[i];
            }
        }
    }

    // NOTE: the two centre term of an open shell. Writing the closed shell one in
    // terms of the total density and a sum over the spins gives a half on the
    // Coulomb, where the closed shell has two against a one spin density, and a
    // half on the exchange, where it has one against a single spin's Gram. Setting
    // the two spins equal returns the closed shell expression exactly, which is
    // what the first of the checks on this exercises.

    for (size_t p = 0; p < naux; p++)
    {
        for (size_t q = 0; q <= p; q++)
        {
            auto value = 0.5 * fitting[p] * fitting[q];

            if (!gram.empty())
            {
                value -= 0.5 * exchange_scaling_factor * gram[p * naux + q];
            }

            omega.data()[omega.index(p, q)] = value;
        }
    }

    return {std::move(fitting), std::move(alpha), std::move(beta), std::move(omega)};
}

auto
CSimdRIJKGradientDriver::compute_open_shell(const CMolecule        &molecule,
                                            const CMolecularBasis  &basis,
                                            const CMolecularBasis  &aux_basis,
                                            const CSparseTensor    &bq_vectors,
                                            const CPackedMatrix    &metric,
                                            const CPackedMatrix    &density,
                                            const CPackedMatrix    &coefficients_alpha,
                                            const CPackedMatrix    &coefficients_beta,
                                            const double            exchange_scaling_factor,
                                            const std::vector<int> &atoms,
                                            const std::vector<int> &aux_atoms) const -> CPackedMatrix
{
    const auto natoms = static_cast<size_t>(molecule.number_of_atoms());

    for (const auto iatom : atoms)
    {
        errors::assertMsgCritical(
            (iatom >= 0) && (static_cast<size_t>(iatom) < natoms),
            std::string("SimdRIJKGradientDriver.compute_open_shell: Atom is not an atom of the molecule"));
    }

    errors::assertMsgCritical(
        std::set<int>(atoms.begin(), atoms.end()).size() == atoms.size(),
        std::string("SimdRIJKGradientDriver.compute_open_shell: An atom is named more than once"));

    errors::assertMsgCritical(
        density.get_type() == mat_t::symmetric,
        std::string("SimdRIJKGradientDriver.compute_open_shell: The density matrix is expected to be symmetric"));

    auto gradient = CPackedMatrix(natoms, 3, mat_t::general);

    gradient.zero();

    if (atoms.empty()) return gradient;

    auto wanted = std::vector<bool>(natoms, false);

    for (const auto iatom : atoms) wanted[static_cast<size_t>(iatom)] = true;

    const auto fitted = fitted_densities_open_shell(bq_vectors, basis, aux_basis, metric, density,
                                                    coefficients_alpha, coefficients_beta,
                                                    exchange_scaling_factor);

    // NOTE: two spins, and the factors of an open shell. The density is the total
    // one and the fitting coefficients are of it, so the Coulomb carries one where
    // the closed shell carries four, and each spin's exchange carries the fraction
    // of exact exchange once where the closed shell carries it twice for both.

    const auto spins = std::vector<TExchangeSpin>{{&coefficients_alpha, &fitted.orbital_densities},
                                                  {&coefficients_beta, &fitted.orbital_densities_beta}};

    _compute_three_center(gradient, molecule, basis, aux_basis, fitted.coefficients, density, spins,
                          1.0, -exchange_scaling_factor, wanted, aux_atoms);

    const auto two_center = CSimdTwoCenterElectronRepulsionGradientDriver(_block_size);

    const auto metric_part = two_center.compute(molecule, aux_basis, fitted.omega, atoms);

    for (size_t iatom = 0; iatom < natoms; iatom++)
    {
        for (size_t c = 0; c < 3; c++)
        {
            gradient.data()[gradient.index(iatom, c)] -= metric_part.at(iatom, c);
        }
    }

    return gradient;
}

auto
CSimdRIJKGradientDriver::compute_open_shell(const CMolecule       &molecule,
                                            const CMolecularBasis &basis,
                                            const CMolecularBasis &aux_basis,
                                            const CSparseTensor   &bq_vectors,
                                            const CPackedMatrix   &metric,
                                            const CPackedMatrix   &density,
                                            const CPackedMatrix   &coefficients_alpha,
                                            const CPackedMatrix   &coefficients_beta,
                                            const double           exchange_scaling_factor) const -> CPackedMatrix
{
    auto atoms = std::vector<int>(molecule.number_of_atoms());

    std::iota(atoms.begin(), atoms.end(), 0);

    return compute_open_shell(molecule, basis, aux_basis, bq_vectors, metric, density,
                              coefficients_alpha, coefficients_beta, exchange_scaling_factor,
                              atoms, atoms);
}

auto
CSimdRIJKGradientDriver::get_memory_budget() const -> size_t
{
    return _budget;
}

auto
CSimdRIJKGradientDriver::peak_memory(const CMolecule           &molecule,
                                     const CMolecularBasis     &basis,
                                     const CMolecularBasis     &aux_basis,
                                     const std::vector<int>    &aux_atoms,
                                     const std::vector<size_t> &norbitals,
                                     const bool                 range_separated,
                                     const bool                 distributed,
                                     const size_t               panel_budget,
                                     const bool                 with_metric) const -> size_t
{
    constexpr auto dsize = sizeof(double);

    const auto nthreads = static_cast<size_t>(omp::get_number_of_threads());

    const auto nao = basis.dimensions_of_basis();

    const auto naux = aux_basis.dimensions_of_basis();

    const auto natoms = static_cast<size_t>(molecule.number_of_atoms());

    const size_t nops = range_separated ? 2 : 1;

    // NOTE: the serial phases hold the whole auxiliary basis and the distributed
    // ones the functions of this rank's atoms, but both size what they hold of it
    // from a budget: the driver's own for the first and the one handed over for the
    // second.

    const auto nheld = simdri::aux_functions_of(aux_basis, aux_atoms).size();

    const auto budget = distributed ? panel_budget : _budget;

    const auto square = naux * naux * dsize;

    const auto spare = (budget > square) ? budget - square : size_t{0};

    // NOTE: the squares of the half transformation, one of the basis a thread,
    // which the driver of the B vectors keeps from the first transformation to the
    // end of this driver. They are counted from the start.

    size_t held = nthreads * nao * nao * dsize;

    size_t peak = held;

    // NOTE: the most each phase reaches, which the profile prints.

    std::map<std::string, size_t> phases;

    const auto reach = [&](const char *phase, const size_t extra) {
        peak = std::max(peak, held + extra);

        phases[phase] = std::max(phases[phase], held + extra);
    };

    // NOTE: the index the transformation forms over the B vectors, at most every
    // entry of the functions held, with a vector for each function and the table of
    // where each function goes.

    const auto index = (nheld == 0) ? size_t{0}
                                    : _drv.bq_vectors_memory(molecule, basis, aux_basis, _threshold, aux_atoms, 1).index +
                                          nheld * sizeof(std::vector<int>) + naux * sizeof(long);

    // the half transformation of the B vectors of the functions held into the
    // orbitals of one spin, and the closing of it into fitted densities

    const auto transform = [&](const size_t norbs, const size_t nfunctions, const size_t ndensities) {
        if ((norbs == 0) || (nfunctions == 0)) return;

        const auto per_function = nao * norbs * dsize;

        const auto nbatch = std::min(nfunctions, std::max(_min_batch, std::max(size_t{1}, budget / per_function)));

        const auto half = nbatch * (per_function + sizeof(CPackedMatrix));

        // NOTE: the last batch is copied out of the storage and back when it is
        // shorter than the others.

        const auto rest = nfunctions % nbatch;

        const auto tail = ((nfunctions > nbatch) && (rest > 0)) ? rest * (per_function + sizeof(CPackedMatrix)) : 0;

        // NOTE: a thread closes one function at a time, into a square of the
        // orbitals and the triangle it keeps, from the half transformed one it
        // expands.

        const auto nelements = norbs * (norbs + 1) / 2;

        const auto close = nthreads * (per_function + norbs * norbs * dsize + nelements * dsize);

        // the orbitals and their transpose

        const auto orbitals = 2 * per_function;

        const auto densities = ndensities * nelements * dsize;

        reach("transform", densities + orbitals + half + tail + index + close + nthreads * _thread_allowance);

        // NOTE: the serial phase applies the transposed factor of the metric to the
        // fitted densities while the batch is still held: the factor and its
        // transpose, and then the transpose beside two panels of the elements.

        if (!distributed)
        {
            const auto npanel = std::min(nelements, std::max(_min_batch, spare / (2 * naux * dsize)));

            reach("factor", densities + orbitals + half + std::max(2 * square, square + 2 * naux * npanel * dsize));
        }
    };

    for (size_t iop = 0; iop < nops; iop++)
    {
        // NOTE: only the plain operator is fitted. The right hand side of the
        // fitting is summed in a row of the auxiliary basis a thread, and the
        // factor is applied to it from a square.

        const auto coulomb = (iop == 0);

        // NOTE: the distributed phases sum the right hand side for the attenuated
        // operator as well, and empty it afterwards.

        if (coulomb || distributed) reach("fitting", std::max((nthreads + 1) * naux, 2 * naux + naux * naux) * dsize);

        if (coulomb) held += naux * dsize;

        if (!distributed)
        {
            // NOTE: the fitted densities of each spin, for the whole auxiliary
            // basis, held as they are formed; then the two-index fitted density and,
            // beside it, the Gram product of each spin, which an open shell adds into
            // the first.

            for (const auto norbs : norbitals)
            {
                transform(norbs, naux, naux);

                if (norbs > 0) held += naux * (norbs * (norbs + 1) / 2 * dsize + sizeof(CPackedMatrix));
            }

            held += naux * (naux + 1) / 2 * dsize;

            size_t ngrams = 0;

            for (const auto norbs : norbitals)
            {
                if (norbs == 0) continue;

                const auto nelements = norbs * (norbs + 1) / 2;

                const auto npanel = std::min(nelements, std::max(_min_batch, spare / (naux * dsize)));

                ngrams = std::min(ngrams + 1, size_t{2});

                reach("gram", ngrams * square + nelements * dsize + naux * npanel * dsize);
            }
        }
        else
        {
            // NOTE: the fitted densities of the functions this rank owns, in a vector
            // of the whole auxiliary basis for each spin, and its rows of the Gram.

            held += naux * norbitals.size() * sizeof(CPackedMatrix) + nheld * naux * dsize;

            for (const auto norbs : norbitals)
            {
                transform(norbs, nheld, nheld);

                held += nheld * norbs * (norbs + 1) / 2 * dsize;
            }

            // NOTE: the caller adds the right hand sides of the ranks, and the factor
            // is applied to the sum.

            if (coulomb) reach("fitting", square + 3 * naux * dsize);

            // NOTE: a panel of every spin in turn. A rank forms its partial of the
            // panel from the columns of the factor it owns, which are cut from the
            // whole factor at the first panel and kept, and the caller copies it to
            // reduce it; the panel the ranks add up is then held beside its weighted
            // copy while this rank's rows of the Gram are taken from it.
            //
            // NOTE: the reduction in place of a panel takes scratch of the panel's
            // size, which is counted for as long as panels are reduced. Water
            // clusters of 228 to 417 atoms in def2-SVP over two nodes of eight ranks
            // reached up to a panel more in this phase than the panels held could
            // account for, which is what the scratch of the reduction kept between
            // panels would be.

            const auto columns = nheld * naux * dsize;

            bool reduced = false;

            for (const auto norbs : norbitals)
            {
                if (norbs == 0) continue;

                const auto nelements = norbs * (norbs + 1) / 2;

                const auto npanel = std::min(nelements, std::max(_min_batch, _panel_elements(naux, budget)));

                const auto panel = naux * npanel * dsize;

                const auto owned = nheld * npanel * dsize;

                const auto scratch = panel;

                // NOTE: the first panel cuts the columns from the whole factor and
                // holds no scratch yet; the others reuse the columns beside the scratch
                // of the reduction before them. Either way the partial is copied for
                // the reduction.

                if (reduced)
                {
                    reach("panel partial", 2 * panel + owned + scratch);
                }
                else
                {
                    reach("panel partial", panel + owned + columns + std::max(square, panel));
                }

                reach("panel reduce", panel + scratch);

                reach("panel absorb", 2 * panel + owned + nelements * dsize + scratch);

                if (!reduced) held += columns;

                reduced = true;
            }

            // NOTE: the caller gathers the Gram as a square, from a copy of the rows,
            // and reduces it in place, which takes scratch of the square's size. The
            // rank which forms the two-index fitted density forms it beside the
            // square.

            const auto omega = with_metric ? naux * (naux + 1) / 2 * dsize : size_t{0};

            reach("gram", 2 * square + nheld * naux * dsize + omega);

            held += omega;
        }
    }

    // NOTE: the three-center term. The density as a square, the orbitals of each
    // spin and their transpose for each operator, and the most one auxiliary atom
    // holds: its derivative and, for each of its functions, the exchange of every
    // operator back transformed into a square of the basis, formed from a square of
    // the orbitals and a half transformed one.

    size_t orbitals = 0, nmax = 0;

    for (const auto norbs : norbitals)
    {
        orbitals += nops * 2 * nao * norbs * dsize;

        nmax = std::max(nmax, norbs);
    }

    const auto exchange = nops * nao * nao * dsize;

    const auto per_atom = _drv.derivative_memory(molecule, basis, aux_basis, _threshold, aux_atoms, nops, exchange);

    if (!aux_atoms.empty())
    {
        reach("three-center", nao * nao * dsize + orbitals + nao * nmax * dsize + per_atom + (nmax * nmax + nao * nmax) * dsize);
    }

    // the two-center term, of the rank which forms the two-index fitted density

    if (with_metric) reach("two-center", _drv.metric_derivative_memory(aux_basis, natoms, nops));

    if (std::getenv("VLX_RIJK_PROFILE") != nullptr)
    {
        const auto gb = [](const size_t n) { return static_cast<double>(n) / 1.0e9; };

        std::printf("RIJK gradient memory: held %.3f GB, one auxiliary atom %.3f GB, peak %.3f GB with the margin\n",
                    gb(held), gb(per_atom), gb(peak + peak / _peak_margin_divisor));

        for (const auto &[phase, memory] : phases)
        {
            std::printf("RIJK gradient memory: %s %.3f GB\n", phase.c_str(), gb(memory));
        }
    }

    return peak + peak / _peak_margin_divisor;
}

auto
CSimdRIJKGradientDriver::peak_memory_general(const CMolecule        &molecule,
                                             const CMolecularBasis  &basis,
                                             const CMolecularBasis  &aux_basis,
                                             const std::vector<int> &aux_atoms,
                                             const size_t            norbs,
                                             const bool              range_separated,
                                             const size_t            panel_budget,
                                             const bool              with_metric) const -> size_t
{
    constexpr auto dsize = sizeof(double);

    const auto nthreads = static_cast<size_t>(omp::get_number_of_threads());

    const auto nao = basis.dimensions_of_basis();

    const auto naux = aux_basis.dimensions_of_basis();

    const auto natoms = static_cast<size_t>(molecule.number_of_atoms());

    const size_t nops = range_separated ? 2 : 1;

    const auto nheld = simdri::aux_functions_of(aux_basis, aux_atoms).size();

    const auto budget = panel_budget;

    const auto square = naux * naux * dsize;

    // NOTE: the squares of the half transformation, one of the basis a thread,
    // which the driver of the B vectors keeps from the first transformation to the
    // end of this driver, as peak_memory counts them.

    size_t held = nthreads * nao * nao * dsize;

    size_t peak = held;

    std::map<std::string, size_t> phases;

    const auto reach = [&](const char *phase, const size_t extra) {
        peak = std::max(peak, held + extra);

        phases[phase] = std::max(phases[phase], held + extra);
    };

    // NOTE: the index the transformation forms over the B vectors, as peak_memory
    // counts it.

    const auto index = (nheld == 0) ? size_t{0}
                                    : _drv.bq_vectors_memory(molecule, basis, aux_basis, _threshold, aux_atoms, 1).index +
                                          nheld * sizeof(std::vector<int>) + naux * sizeof(long);

    // NOTE: one half transformed vector, B(q) L, and one fitted density, a full
    // norbs by norbs matrix.

    const auto per_function = nao * norbs * dsize;

    const auto nelements = norbs * norbs;

    const auto fitted = nheld * nelements * dsize;

    for (size_t iop = 0; iop < nops; iop++)
    {
        // NOTE: only the plain operator carries a Coulomb term. Its right hand side
        // is summed in a row of the auxiliary basis a thread and then held.

        const auto coulomb = (iop == 0);

        if (coulomb)
        {
            reach("fitting", (nthreads + 1) * naux * dsize);

            held += naux * dsize;
        }

        // NOTE: the functions this rank owns, its rows of the Gram, and a vector of
        // the whole auxiliary basis for the fitted densities, with only the owned
        // entries allocated.

        held += nheld * sizeof(size_t) + nheld * naux * dsize + naux * sizeof(CPackedMatrix);

        if ((norbs > 0) && (nheld > 0))
        {
            // NOTE: _local_densities_for_general holds the transposed right factor and
            // compute_w_vectors a copy of the left one, a batch of half transformed
            // vectors, a copy of the last batch where it is shorter than the others,
            // and for each thread the half transformed vector it closes as a dense
            // array. The closed matrix is the fitted density itself.

            const auto nbatch = std::min(nheld, std::max(_min_batch, std::max(size_t{1}, budget / per_function)));

            const auto half = nbatch * (per_function + sizeof(CPackedMatrix));

            const auto rest = nheld % nbatch;

            const auto tail = ((nheld > nbatch) && (rest > 0)) ? rest * (per_function + sizeof(CPackedMatrix)) : 0;

            const auto factors = 2 * per_function;

            const auto close = nthreads * per_function;

            reach("transform", fitted + factors + half + tail + index + close + nthreads * _thread_allowance);
        }

        held += fitted;

        // NOTE: the caller adds the right hand sides of the ranks, and the factor
        // is applied to the sum.

        if (coulomb) reach("fitting", square + 3 * naux * dsize);

        if (norbs > 0)
        {
            const auto npanel = std::min(nelements, std::max(_min_batch, _panel_elements(naux, budget)));

            const auto npanels = (nelements + npanel - 1) / npanel;

            const auto panel = naux * npanel * dsize;

            const auto owned = nheld * npanel * dsize;

            const auto columns = nheld * naux * dsize;

            const auto scratch = panel;

            // NOTE: the panels of the factor applied to the fitted densities.
            // mpi_panel_partial_general holds the partial and the owned elements
            // of the panel gathered from the fitted densities; the first panel cuts
            // the columns of the factor this rank owns from the whole factor, a
            // square, and keeps them. The gathered elements are freed when it
            // returns, and the binding then copies the partial for the caller to
            // reduce. The reduction in place takes scratch of the panel's size,
            // which peak_memory counts for as long as panels are reduced.
            // mpi_panel_absorb_general copies the reduced panel into the fitted
            // densities and holds nothing of its own.

            reach("panel partial", std::max(panel + owned + columns + square, 2 * panel + columns));

            held += columns;

            if (npanels > 1) reach("panel partial", std::max(panel + owned, 2 * panel) + scratch);

            reach("panel reduce", panel + scratch);

            // NOTE: the Gram is taken in a second pass over the panels. A partial is
            // the transposed elements of the owned fitted densities, which the caller
            // copies and reduces; mpi_gram_panel_absorb_general gathers the owned
            // elements of the panel and adds their product with the reduced panel to
            // this rank's rows of the Gram.

            reach("gram panel", 2 * panel + scratch);

            reach("gram panel", panel + owned + scratch);
        }

        // NOTE: the caller gathers the Gram as a square, from a copy of the rows,
        // and reduces it in place, which takes scratch of the square's size. The
        // rank which forms the two-index fitted density forms it beside the square,
        // and the caller holds it to the end.

        const auto omega = with_metric ? naux * (naux + 1) / 2 * dsize : size_t{0};

        reach("gram", 2 * square + nheld * naux * dsize + omega);

        held += omega;
    }

    // NOTE: the three-center term, as peak_memory counts it with the factors in
    // place of the orbitals: the Coulomb density as a square, the left factor and
    // the transposed right one for each operator, the right factor as it is
    // transposed, and the most one auxiliary atom holds, which is its derivative
    // and, for each of its functions, the exchange of every operator back
    // transformed into a square of the basis, formed from a fitted density and a
    // half transformed one.

    const auto factors = nops * 2 * per_function;

    const auto exchange = nops * nao * nao * dsize;

    const auto per_atom = _drv.derivative_memory(molecule, basis, aux_basis, _threshold, aux_atoms, nops, exchange);

    if (!aux_atoms.empty())
    {
        reach("three-center", nao * nao * dsize + factors + per_function + per_atom + nelements * dsize + per_function);
    }

    // the two-center term, of the rank which forms the two-index fitted density

    if (with_metric) reach("two-center", _drv.metric_derivative_memory(aux_basis, natoms, nops));

    if (std::getenv("VLX_RIJK_PROFILE") != nullptr)
    {
        const auto gb = [](const size_t n) { return static_cast<double>(n) / 1.0e9; };

        std::printf("RIJK general gradient memory: held %.3f GB, one auxiliary atom %.3f GB, peak %.3f GB with the margin\n",
                    gb(held), gb(per_atom), gb(peak + peak / _peak_margin_divisor));

        for (const auto &[phase, memory] : phases)
        {
            std::printf("RIJK general gradient memory: %s %.3f GB\n", phase.c_str(), gb(memory));
        }
    }

    return peak + peak / _peak_margin_divisor;
}

auto
CSimdRIJKGradientDriver::compute(const CMolecule        &molecule,
                                 const CMolecularBasis  &basis,
                                 const CMolecularBasis  &aux_basis,
                                 const CSparseTensor    &bq_vectors,
                                 const CPackedMatrix    &metric,
                                 const CPackedMatrix    &density,
                                 const CPackedMatrix    &coefficients,
                                 const double            exchange_scaling_factor,
                                 const std::vector<int> &atoms,
                                 const std::vector<int> &aux_atoms) const -> CPackedMatrix
{
    const auto natoms = molecule.number_of_atoms();

    // NOTE: an atom named twice would be accumulated twice, and an atom which is
    // not in the molecule has no row to accumulate into. Both are caught here
    // rather than by the arithmetic, which would give a gradient that is merely
    // wrong.
    for (const auto iatom : atoms)
    {
        errors::assertMsgCritical(
            (iatom >= 0) && (static_cast<size_t>(iatom) < natoms),
            std::string("SimdRIJKGradientDriver.compute: Atom is not an atom of the molecule"));
    }

    errors::assertMsgCritical(
        std::set<int>(atoms.begin(), atoms.end()).size() == atoms.size(),
        std::string("SimdRIJKGradientDriver.compute: An atom is named more than once"));

    errors::assertMsgCritical(
        density.get_type() == mat_t::symmetric,
        std::string("SimdRIJKGradientDriver.compute: The density matrix is expected to be symmetric"));

    auto gradient = CPackedMatrix(natoms, 3, mat_t::general);

    gradient.zero();

    if (atoms.empty()) return gradient;

    auto wanted = std::vector<bool>(natoms, false);

    for (const auto iatom : atoms) wanted[static_cast<size_t>(iatom)] = true;

    // the fitted densities, which read no integrals

    const auto fitted = fitted_densities(bq_vectors, basis, aux_basis, metric, density, coefficients,
                                         exchange_scaling_factor);

    // the three-center term, plus in the gradient

    // NOTE: one spin, and the factors of a closed shell: the density handed in is
    // one spin's and the fitting coefficients are of that density, so the Coulomb
    // carries four and the exchange twice the fraction of exact exchange.
    const auto spins = std::vector<TExchangeSpin>{{&coefficients, &fitted.orbital_densities}};

    _compute_three_center(gradient, molecule, basis, aux_basis, fitted.coefficients, density, spins,
                          4.0, -2.0 * exchange_scaling_factor, wanted, aux_atoms);

    // and the two-center one, which the note carries with a minus. The driver of
    // it returns the sum of Omega against the derivative with no sign applied, so
    // the sign is taken here, where it is known which term is being asked for.

    const auto two_center = CSimdTwoCenterElectronRepulsionGradientDriver(_block_size);

    const auto metric_part = two_center.compute(molecule, aux_basis, fitted.omega, atoms);

    for (size_t iatom = 0; iatom < natoms; iatom++)
    {
        for (size_t c = 0; c < 3; c++)
        {
            gradient.data()[gradient.index(iatom, c)] -= metric_part.at(iatom, c);
        }
    }

    return gradient;
}

auto
CSimdRIJKGradientDriver::compute(const CMolecule       &molecule,
                                 const CMolecularBasis &basis,
                                 const CMolecularBasis &aux_basis,
                                 const CSparseTensor   &bq_vectors,
                                 const CPackedMatrix   &metric,
                                 const CPackedMatrix   &density,
                                 const CPackedMatrix   &coefficients,
                                 const double           exchange_scaling_factor) const -> CPackedMatrix
{
    // NOTE: every atom of the molecule, which is what a gradient usually means.
    // The form which takes a list is for a caller holding a share of them.
    auto atoms = std::vector<int>(molecule.number_of_atoms());

    std::iota(atoms.begin(), atoms.end(), 0);

    return compute(molecule, basis, aux_basis, bq_vectors, metric, density, coefficients,
                   exchange_scaling_factor, atoms, atoms);
}

auto
CSimdRIJKGradientDriver::_compute_three_center(CPackedMatrix                    &gradient,
                                               const CMolecule                  &molecule,
                                               const CMolecularBasis            &basis,
                                               const CMolecularBasis            &aux_basis,
                                               const std::vector<double>        &fitting,
                                               const CPackedMatrix              &density,
                                               const std::vector<TExchangeSpin> &spins,
                                               const double                      coulomb_factor,
                                               const double                      exchange_factor,
                                               const std::vector<bool>          &wanted,
                                               const std::vector<int>           &aux_atoms,
                                               const std::vector<TExchangeSpin> &spins_erf,
                                               const double                      erf_exchange_factor,
                                               const double                      omega) const -> void
{
    // a rank dealt no auxiliary atoms adds no three-center term

    if (aux_atoms.empty()) return;

    const auto nao = basis.dimensions_of_basis();

    const auto indices = denseidx::index_functions(basis);

    const auto aux_indices = denseidx::index_functions(aux_basis);

    const auto starts = denseidx::make_dense_starts(basis);

    const auto strides = denseidx::make_dense_strides(basis);

    const auto aux_starts = denseidx::make_dense_starts(aux_basis);

    const auto aux_strides = denseidx::make_dense_strides(aux_basis);

    const auto nmoms = strides.size();

    const auto aux_nmoms = aux_strides.size();

    // the density as a square, read once for every auxiliary atom below

    auto dense_d = std::vector<double>(nao * nao, 0.0);

    density.to_dense(dense_d.data());

    // NOTE: one of these per spin. An open shell has two, with a number of
    // orbitals of its own in each, and the exchange of a given auxiliary function
    // is their sum. A closed shell has one and reads exactly as it did.

    struct TDenseSpin
    {
        size_t              norbs_left;
        size_t              norbs_right;
        std::vector<double> dense_c;
        std::vector<double> transposed;
    };

    // NOTE: a positive omega is what makes this a range separated gradient. It
    // carries a second set of B vectors, a second set of fitted densities and a
    // second derivative tensor; what it does not carry is a second Coulomb term,
    // the attenuated operator entering the Fock matrix through the exchange alone.

    const auto range_separated = (omega > 0.0);

    errors::assertMsgCritical(range_separated || spins_erf.empty(),
                              std::string("SimdRIJKGradientDriver: Attenuated spins were given without a range "
                                          "separation parameter"));

    auto dense_spins = std::vector<TDenseSpin>();

    for (const auto &spin : spins)
    {
        const auto norbs_left = spin.coefficients->number_of_columns();

        const auto &right = (spin.right == nullptr) ? *spin.coefficients : *spin.right;

        const auto norbs_right = right.number_of_columns();

        auto dense_c = std::vector<double>(nao * norbs_left, 0.0);

        spin.coefficients->to_dense(dense_c.data());

        auto dense_right = std::vector<double>(nao * norbs_right, 0.0);

        right.to_dense(dense_right.data());

        auto transposed = std::vector<double>(norbs_right * nao, 0.0);

        for (size_t mu = 0; mu < nao; mu++)
        {
            for (size_t ii = 0; ii < norbs_right; ii++)
                transposed[ii * nao + mu] = dense_right[mu * norbs_right + ii];
        }

        dense_spins.push_back(
            {norbs_left, norbs_right, std::move(dense_c), std::move(transposed)});
    }

    // NOTE: the attenuated operator's spins carry the same orbitals -- a spin
    // occupies what it occupies whatever operator is being fitted -- so these are
    // the same dense arrays. They are built again rather than shared because the
    // list may be empty, and a reference into an empty list is worse than a copy.

    auto dense_spins_erf = std::vector<TDenseSpin>();

    for (const auto &spin : spins_erf)
    {
        const auto norbs_left = spin.coefficients->number_of_columns();

        const auto &right = (spin.right == nullptr) ? *spin.coefficients : *spin.right;

        const auto norbs_right = right.number_of_columns();

        auto dense_c = std::vector<double>(nao * norbs_left, 0.0);

        spin.coefficients->to_dense(dense_c.data());

        auto dense_right = std::vector<double>(nao * norbs_right, 0.0);

        right.to_dense(dense_right.data());

        auto transposed = std::vector<double>(norbs_right * nao, 0.0);

        for (size_t mu = 0; mu < nao; mu++)
        {
            for (size_t ii = 0; ii < norbs_right; ii++)
                transposed[ii * nao + mu] = dense_right[mu * norbs_right + ii];
        }

        dense_spins_erf.push_back(
            {norbs_left, norbs_right, std::move(dense_c), std::move(transposed)});
    }

    const auto naux = aux_basis.dimensions_of_basis();

    const auto aux_sets = aux_basis.basis_sets_indices();

    // the atoms of the auxiliary basis the caller holds

    const auto &atoms = aux_atoms;

    const auto eri_drv = CSimdThreeCenterElectronRepulsionDriver();

    const auto grad_drv = CSimdThreeCenterElectronRepulsionGradientDriver(_block_size);

    const auto grad_rs_drv = CSimdThreeCenterElectronRepulsionGradientRsDriver(_block_size);

    for (const auto iaux : atoms)
    {
        // NOTE: the pattern of this atom alone, described with the threshold the
        // calculation formed the B vectors with, so the derivative indexes the
        // same atom pairs they were formed over.

        const auto pattern = eri_drv.make_pattern(molecule, basis, aux_basis, _threshold, {iaux});

        // NOTE: the two operators come out of one call, so the attenuated term
        // costs a second contraction and not a second pass over the integrals.

        auto derivatives = std::vector<CSparseTensor>();

        if (range_separated)
        {
            auto pair = grad_rs_drv.compute(pattern, molecule, basis, aux_basis, omega);

            derivatives.push_back(std::move(pair.first));

            derivatives.push_back(std::move(pair.second));
        }
        else
        {
            derivatives.push_back(grad_drv.compute(pattern, molecule, basis, aux_basis));
        }

        // NOTE: the exchange part of Gamma, back transformed into the atomic
        // orbitals for every auxiliary function of this atom and held while its
        // derivative integrals are contracted. It was formed inside the loop over
        // the atom pairs before, which is the same matrix built again for every
        // pair of every block: two products of the basis functions squared by the
        // orbitals, where the whole term is meant to cost two of them per
        // auxiliary function.

        auto build_exchanges = [&](const std::vector<TExchangeSpin> &which,
                                   const std::vector<TDenseSpin>    &dense_which,
                                   const double                      factor,
                                   std::vector<size_t>              &slot_of,
                                   std::vector<std::vector<double>> &exchanges) {
            slot_of.assign(naux, naux);

            exchanges.clear();

            if (factor == 0.0) return;

            const auto &aux_set = aux_indices[static_cast<size_t>(aux_sets[static_cast<size_t>(iaux)])];

            for (const auto [lq, kq] : aux_set)
            {
                const auto nq = static_cast<size_t>(tensor::number_of_spherical_components(std::array<int, 1>{lq}));

                for (size_t mq = 0; mq < nq; mq++)
                {
                    const auto q = aux_starts[static_cast<size_t>(iaux) * aux_nmoms + lq] + kq + mq * aux_strides[lq];

                    auto matrix = std::vector<double>(nao * nao, 0.0);

                    // NOTE: the spins add into one matrix. For a closed shell the
                    // list is one long and this is the term it always was.

                    for (size_t is = 0; is < which.size(); is++)
                    {
                        const auto &dense = dense_which[is];

                        const auto norbs_left = dense.norbs_left;

                        const auto norbs_right = dense.norbs_right;

                        if ((norbs_left == 0) || (norbs_right == 0) || (norbs_left != norbs_right)) continue;

                        auto dense_q = std::vector<double>(norbs_left * norbs_right, 0.0);

                        (*which[is].orbital_densities)[q].to_dense(dense_q.data());

                        // C_o d(q), then that against the transposed orbitals

                        auto half = std::vector<double>(nao * norbs_left, 0.0);

                        tdenblas::threadedMultAB(nao, norbs_left, norbs_left, 1.0, dense.dense_c.data(),
                                                 norbs_left, dense_q.data(), norbs_left, 0.0,
                                                 half.data(), norbs_left);

                        // NOTE: added and not assigned. The spins accumulate into
                        // one matrix, and the overwriting product kept only the
                        // last of them.
                        tdenblas::threadedMultAB(nao, nao, norbs_left, 1.0, half.data(), norbs_left,
                                                 dense.transposed.data(), nao, 1.0, matrix.data(),
                                                 nao);
                    }

                    for (auto &value : matrix) value *= factor;

                    slot_of[q] = exchanges.size();

                    exchanges.push_back(std::move(matrix));
                }
            }
        };

        auto slot_of = std::vector<size_t>();

        auto exchanges = std::vector<std::vector<double>>();

        auto slot_of_erf = std::vector<size_t>();

        auto exchanges_erf = std::vector<std::vector<double>>();

        build_exchanges(spins, dense_spins, exchange_factor, slot_of, exchanges);

        if (range_separated)
        {
            build_exchanges(spins_erf, dense_spins_erf, erf_exchange_factor, slot_of_erf, exchanges_erf);
        }

        // NOTE: one operator at a time, and the same body for both of them. What
        // differs between the two calls is the derivative tensor, the weighted
        // densities it is contracted with, and whether there is a Coulomb term:
        // the attenuated operator has none.

        auto contract = [&](const CSparseTensor                    &derivative,
                            const double                            coulomb_factor,
                            const double                            exchange_factor,
                            const std::vector<std::vector<double>> &exchanges,
                            const std::vector<size_t>              &slot_of) {
        const auto nblocks = static_cast<size_t>(pattern.number_of_blocks());

        for (size_t iblk = 0; iblk < nblocks; iblk++)
        {
            const auto &block = pattern.block(iblk);

            const auto npairs = block.number_of_pairs();

            const auto natoms = block.number_of_c_atoms();

            if ((npairs == 0) || (natoms == 0)) continue;

            const auto &a_atoms = block.a_atoms();

            const auto &b_atoms = block.b_atoms();

            const auto &c_atoms = block.c_atoms();

            const auto &a_index = indices[static_cast<size_t>(block.a_index())];

            const auto &b_index = indices[static_cast<size_t>(block.b_index())];

            const auto &c_index = aux_indices[static_cast<size_t>(block.c_index())];

            for (size_t i = 0; i < a_index.size(); i++)
            {
                for (size_t j = 0; j < b_index.size(); j++)
                {
                    for (size_t k = 0; k < c_index.size(); k++)
                    {
                        const auto [la, ia] = a_index[i];

                        const auto [lb, jb] = b_index[j];

                        const auto [lc, kc] = c_index[k];

                        // NOTE: the atom pairs this combination reaches, which is
                        // what the kernel wrote and is not the atom pairs of the
                        // block: a combination which the screening cut short holds
                        // fewer, and they are the leading ones. Sizing the run by
                        // the block instead read past the end of its values.

                        const auto reached = block.number_of_pairs(la, ia, lb, jb, lc, kc);

                        if (reached == 0) continue;

                        const auto na = static_cast<size_t>(tensor::number_of_spherical_components(std::array<int, 1>{la}));

                        const auto nb = static_cast<size_t>(tensor::number_of_spherical_components(std::array<int, 1>{lb}));

                        const auto nc = static_cast<size_t>(tensor::number_of_spherical_components(std::array<int, 1>{lc}));

                        const auto ncomps = na * nb * nc;

                        const auto *values = derivative.values(iblk, la, ia, lb, jb, lc, kc);

                        const auto run = natoms * reached;

                        // NOTE: the components of a combination are the slowest
                        // index, the three of the first center then the three of
                        // the second, and the angular components sit inside them.

                        for (size_t ma = 0; ma < na; ma++)
                        {
                            for (size_t mb = 0; mb < nb; mb++)
                            {
                                for (size_t mc = 0; mc < nc; mc++)
                                {
                                    const auto angular = (ma * nb + mb) * nc + mc;

                                    for (size_t n = 0; n < natoms; n++)
                                    {
                                        const auto catom = static_cast<size_t>(c_atoms[n]);

                                        const auto q = aux_starts[catom * aux_nmoms + lc] + kc + mc * aux_strides[lc];

                                        // Gamma of this auxiliary function: the
                                        // Coulomb part is a scalar times the
                                        // density and is never stored, the
                                        // exchange part is the back transform of
                                        // the fitted density of the orbitals.

                                        const auto cp = (coulomb_factor != 0.0 && !fitting.empty()) ? coulomb_factor * fitting[q] : 0.0;

                                        const double *exchange =
                                            (exchange_factor != 0.0) ? exchanges[slot_of[q]].data() : nullptr;

                                        for (size_t p = 0; p < reached; p++)
                                        {
                                            const auto aatom = static_cast<size_t>(a_atoms[p]);

                                            const auto batom = static_cast<size_t>(b_atoms[p]);

                                            const auto mu = starts[aatom * nmoms + la] + ia + ma * strides[la];

                                            const auto nu = starts[batom * nmoms + lb] + jb + mb * strides[lb];

                                            auto gamma = cp * dense_d[mu * nao + nu];

                                            if (exchange != nullptr) gamma += exchange[mu * nao + nu];

                                            // NOTE: the pattern holds each unordered
                                            // pair of atoms once, so a pair of two
                                            // different atoms stands for the term of
                                            // the sum with its two orbitals the other
                                            // way round as well. A pair of one atom
                                            // holds both orders already and is not
                                            // counted twice.

                                            if (aatom != batom) gamma *= 2.0;

                                            for (size_t c = 0; c < 3; c++)
                                            {
                                                const auto at = ((c * ncomps) + angular) * run + n * reached + p;

                                                const auto bt = (((3 + c) * ncomps) + angular) * run + n * reached + p;

                                                const auto ta = gamma * values[at];

                                                const auto tb = gamma * values[bt];

                                                if (wanted[aatom]) gradient.data()[gradient.index(aatom, c)] += ta;

                                                if (wanted[batom]) gradient.data()[gradient.index(batom, c)] += tb;

                                                // NOTE: the three derivatives of
                                                // an integral sum to zero, so the
                                                // auxiliary center takes what the
                                                // other two leave.

                                                if (wanted[catom]) gradient.data()[gradient.index(catom, c)] -= ta + tb;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        };

        contract(derivatives[0], coulomb_factor, exchange_factor, exchanges, slot_of);

        if (range_separated)
        {
            // NOTE: a Coulomb factor of zero, and the fitting of the attenuated
            // operator is empty for the same reason: it has no Coulomb term. Passing
            // anything else here would read a vector which was deliberately left
            // unfilled.

            contract(derivatives[1], 0.0, erf_exchange_factor, exchanges_erf, slot_of_erf);
        }
    }
}
