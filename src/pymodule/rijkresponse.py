#
#                                   VELOXCHEM
#              ----------------------------------------------------
#                          An Electronic Structure Code
#
#  SPDX-License-Identifier: BSD-3-Clause
#
#  Copyright VeloxChem developers
#
#  Redistribution and use in source and binary forms, with or without modification,
#  are permitted provided that the following conditions are met:
#
#  1. Redistributions of source code must retain the above copyright notice, this
#     list of conditions and the following disclaimer.
#  2. Redistributions in binary form must reproduce the above copyright notice,
#     this list of conditions and the following disclaimer in the documentation
#     and/or other materials provided with the distribution.
#  3. Neither the name of the copyright holder nor the names of its contributors
#     may be used to endorse or promote products derived from this software without
#     specific prior written permission.
#
#  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
#  ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
#  WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#  DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
#  FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
#  DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
#  SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
#  HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
#  LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
#  OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

"""The resolution of the identity for the Fock matrices of a response calculation.

The linear solver and the nonlinear one are separate classes which do not share a
base, and both of them need the B vectors formed once and a Fock matrix built
from densities given as their factors. They are written here as functions of
the solver rather than twice as methods of it. The memory the B vectors are
allowed, and their lending to the solvers a driver drives, are in riresponse,
which RI-J (rijresponse) shares.

A density is given as the factors it was made from, and three shapes are taken:

    (left, rights)                     D = left rights[k]^T
    (left, rights, transposed_rights)  D = left rights[k]^T + transposed[k] left^T
    (left_a, rights_a, left_b, rights_b)
                                       D = left_a rights_a[k]^T + left_b rights_b[k]^T

The last of them carries any density and not only a block diagonal one. Split the
left index of the molecular orbital density into its occupied and virtual halves and

    r_a = C(occ) M(oo)^T + C(vir) M(ov)^T
    r_b = C(occ) M(vo)^T + C(vir) M(vv)^T

give it exactly, whatever blocks of M are nonzero. A batch which mixes the orders,
as a three-time perturbed calculation does, therefore needs no telling apart of its
densities: one set of factors with C(occ) and C(vir) as the shared halves carries all
of them. It costs the basis times the orbitals where a density which is only between
the occupied orbitals and the virtual ones would cost the basis times twice the
occupied, so it is the general form and not the cheapest one.

The first is a trial vector of the Tamm-Dancoff approximation, the second one of
linear response or a density of third order in the perturbation, and the third a
density of second order, which is block diagonal in the orbitals: the occupied block
carries the occupied orbitals on both sides and the virtual block the virtual ones.
The third is two calls of the first added together, the Fock matrix being linear in
the density.

A three-time perturbed calculation has densities of both the second and the third
order in one batch, cut from two arrays with strides of their own. That is not a
shape of factors but two of them, and the caller holds them apart and calls this
twice rather than this module learning about batches it cannot see.
"""

import numpy as np
import time as tm

from .veloxchemlib import SimdRIJKFockDriver
from .veloxchemlib import SimdRIJKResponseDriver
from .veloxchemlib import PackedMatrix
from .veloxchemlib import mat_t
from .veloxchemlib import rimode
from .molecularbasis import MolecularBasis
from .sanitychecks import get_ri_auxiliary_basis
from .errorhandler import assert_msg_critical
from .profiler import Profiler
from .riresponse import get_ri_memory_budget
from .riresponse import get_ri_reserve_floor_text
from .riresponse import print_ri_reserve_floor
from .riresponse import mark_ri_setup
from .riresponse import get_ri_chunks
from .riresponse import release_ri_jk
from .riresponse import check_ri_jk_not_lent


def range_separation(solver):
    """The range separation parameter the solver's functional asks for.

    :param solver:
        The solver.

    :return:
        The parameter, or zero where the functional is not range separated and the
        plain B vectors are the whole of what is needed.

    .. note::
        This is read from the functional and not from the parameters of a build.
        Those are settled per call and say what that call wants; what the B vectors
        are is settled once, before any of them.
    """

    if not getattr(solver, '_dft', False):
        return 0.0

    xcfun = getattr(solver, 'xcfun', None)

    if xcfun is None or not xcfun.is_range_separated():
        return 0.0

    return xcfun.get_rs_omega()


def initialize_ri_jk(solver, molecule, basis, reuse=False):
    """
    Forms the B vectors the response driver contracts, on the solver, or checks
    that the solver holds the ones it is to use again.

    :param solver:
        The solver, which is given the drivers and the auxiliary basis.
    :param molecule:
        The molecule.
    :param basis:
        The AO basis set.
    :param reuse:
        True where the solver formed the B vectors, or fell back, earlier in
        the same calculation with the same molecule and basis, and uses that
        again: nothing is formed, and an error is raised if there is nothing to
        use. Callers pass it for the second setup of one calculation, which is
        a nonlinear driver's after it formed the B vectors to lend them (see
        riresponse.lend_ri) and an orbital response's omega after its compute.
    """

    check_ri_jk_not_lent(solver)

    # A solver which borrows the B vectors of the driver that drives it
    # (see riresponse.lend_ri) uses them for the call they were lent for and
    # forms none of its own. The driver formed them for its own functional;
    # every driver copies its xcfun to a solver among the keywords it sets
    # before lending, and the check below fails if one ever does not.
    if solver._ri_jk_borrowing:
        assert_msg_critical(
            solver._ri_jk_fallback or
            solver._ri_jk_drv.get_omega() == range_separation(solver),
            f'{type(solver).__name__}: the RI-JK B vectors it borrows are ' +
            'not formed for the range separation of its functional')
        return

    if reuse:
        assert_msg_critical(
            solver._ri_jk_fallback or solver._ri_jk_drv is not None,
            f'{type(solver).__name__}: no RI-JK B vectors were formed ' +
            'earlier in this calculation')
        return

    # B vectors held from an earlier calculation are let go before new
    # ones are formed. They belong to the molecule and basis of that
    # calculation, which may not be this one (a solver computed again at
    # another geometry), and let go here they are freed before the new ones
    # are allocated rather than after. The fallback is decided again as well.
    release_ri_jk(solver)

    ri_setup_t0 = tm.time()

    mark_ri_setup(solver)

    ri_aux_label = get_ri_auxiliary_basis(solver.ri_auxiliary_basis, 'RI-JK')

    assert_msg_critical(
        'jkfit' in ri_aux_label.lower(),
        f'{type(solver).__name__}: RI-JK needs a jkfit auxiliary basis, and ' +
        f'{ri_aux_label} fits the Coulomb alone')

    solver._ri_jk_aux_basis = MolecularBasis.read(molecule,
                                                  ri_aux_label,
                                                  ostream=None,
                                                  auxiliary_basis=True)

    solver._ri_jk_drv = SimdRIJKFockDriver()

    # A hybrid range-separated functional needs the B vectors of the attenuated
    # operator beside the plain ones, each fitted in its own metric;
    # fixed_memory below counts both where omega is positive.
    omega = range_separation(solver)

    # The atoms of the auxiliary basis this rank holds. Every term of the
    # Coulomb and of the exchange is a sum over the auxiliary basis, so a rank given
    # a share of its atoms forms a share of each Fock matrix and the reduction the
    # solver already makes adds the shares. One rank is given the whole of it.
    #
    # The atoms are divided by the work they carry and not by their number, as the
    # Fock build divides them: dealt round robin, the ranks get equal counts of
    # auxiliary functions but unequal counts of the B-vector values kept after
    # screening, and a build ends when its last rank ends.
    #
    # A list of atoms is those atoms. One rank is given every atom by name, and a
    # rank dealt none of them has an empty list, which holds nothing and needs no
    # memory for it.
    if solver.nodes == 1:
        aux_atoms = list(range(molecule.number_of_atoms()))
    else:
        weights = solver._ri_jk_drv.aux_atom_weights(molecule, basis,
                                                     solver._ri_jk_aux_basis,
                                                     solver.eri_thresh)
        aux_atoms = molecule.partition_atoms_by_weight(solver.comm, weights)

    # A nonlinear driver sets the floor of its rank reserve before this; the
    # linear solvers have none.
    reserve_floor = getattr(solver, '_ri_reserve_floor', 0)

    # NOTE: the budget is the smallest of the ranks', so that every rank takes
    # the same decision (fall back or form the B vectors) against the largest
    # of their peaks; the ranks that form them then meet in collectives. The
    # free memory and the reserve of the rank whose budget is the smallest go
    # with it into the fallback warning.
    budget = get_ri_memory_budget(solver, molecule, basis, reserve_floor)
    budget, budget_free, budget_reserve = min(
        solver.comm.allgather(
            (budget, solver._ri_memory_free, solver._ri_memory_reserve)),
        key=lambda entry: entry[0])

    # The exchange work arrays are a transient on top of the B vectors and the
    # rest of the live set, so they take a fraction of the rank's share and not
    # all of it. This keeps the peak from growing with the size of the node and
    # replaces the driver's fixed 4 GiB default, which is derived neither from
    # the machine nor from the rank's share. The fraction is an eighth of the
    # budget, at least 1 GiB and at most 8 GiB, and never more than the budget.
    exchange_budget = min(
        budget, max(1 * 1024**3, min(8 * 1024**3, budget // 8)))

    response_drv = SimdRIJKResponseDriver(solver.eri_thresh, 0,
                                          exchange_budget)

    # The peak is not the B vectors alone. Forming them holds the
    # integrals of a batch beside them, and a build holds the transformed
    # factors, the Coulomb buffers and its densities. The densities of a build
    # are taken in chunks small enough to fit (see _max_densities), so the
    # check here is that forming fits and that a build of one density of the
    # largest shape the solvers hand over does.
    forming, build, nheld = response_drv.fixed_memory(molecule, basis,
                                                      solver._ri_jk_aux_basis,
                                                      solver.eri_thresh,
                                                      aux_atoms, omega > 0.0)

    peak = max(
        response_drv.peak_memory(forming, build, *shape, 1, nheld)
        for shape in _worst_shapes(molecule, basis))

    peaks = solver.comm.allgather(peak)

    where = ('available' if solver.nodes == 1 else 'on the largest rank')

    # An SCF asked for force_ri hands it on through its results.
    if (max(peaks) > budget) and getattr(solver, '_force_ri', False):
        solver.ostream.print_warning(
            'RI-JK would need roughly ' +
            f'{Profiler.memory_to_string(max(peaks))} of ' +
            f'{Profiler.memory_to_string(budget)} {where}; force_ri is set ' +
            'on the SCF, so the response uses RI-JK.')
        solver.ostream.print_blank()
        solver.ostream.flush()

    elif max(peaks) > budget:
        # The solver falls back to the four-center integrals, and so does
        # every solver this one lends its B vectors to (see
        # riresponse.lend_ri). ri, ri_jk and ri_coulomb are left as they were
        # set.
        solver._ri_jk_fallback = True
        solver._ri_jk_drv = None
        solver._ri_jk_response_drv = None
        solver._ri_jk_aux_basis = None
        solver._ri_jk_memory = None

        # Where the floor of a nonlinear driver set the reserve of the
        # rank with the smallest budget, the warning gives that rank's free
        # memory and the floor.
        floor_text = get_ri_reserve_floor_text(reserve_floor, budget_free,
                                               budget_reserve)

        solver.ostream.print_warning(
            'RI-JK would need roughly ' +
            f'{Profiler.memory_to_string(max(peaks))} of ' +
            f'{Profiler.memory_to_string(budget)} {where}{floor_text}, so ' +
            'the response Fock matrices are formed from the four-center ' +
            'integrals.')
        solver.ostream.print_blank()
        solver.ostream.flush()
        return

    b_vectors_t0 = tm.time()

    # The metric is inverted through its Cholesky factor (the False passed
    # as use_inverse_square_root here and to prepare) with the solver's own
    # ri_metric_threshold. The SCF's ri_metric_route and ri_metric_threshold are
    # not handed to response, so a response after an SCF which inverted its
    # metric through its eigenvalues still takes the Cholesky route. With the
    # SCF's defaults (cholesky, 1e-12) the two invert the metric the same way.
    metric_erf = PackedMatrix()

    if omega > 0.0:
        # The two come out of one call, which forms both operators over one set
        # of primitive pairs. make_metric_rs returns no mode, as make_metric
        # does: a range-separated build has only the mode which holds the B
        # vectors.
        metric, metric_erf = solver._ri_jk_drv.make_metric_rs(
            molecule, solver._ri_jk_aux_basis, solver.ri_metric_threshold, False,
            rimode.in_memory, omega)
        mode = rimode.in_memory
    else:
        # The response driver contracts the B vectors and cannot form them
        # again, so the mode which holds them (rimode.in_memory) is the only
        # one it can use.
        metric, mode = solver._ri_jk_drv.make_metric(molecule,
                                                     solver._ri_jk_aux_basis,
                                                     solver.ri_metric_threshold,
                                                     False, rimode.in_memory)

    # An empty share means this rank was dealt no auxiliary atoms, and not, as
    # in the Fock build's own call, that it takes all of them.
    solver._ri_jk_drv.prepare(molecule, basis, solver._ri_jk_aux_basis,
                              solver.eri_thresh, budget,
                              solver.ri_metric_threshold, False, mode,
                              aux_atoms, metric, solver.nodes, omega,
                              metric_erf)

    # The ranks' shares have to cover the auxiliary basis once between them, as
    # in the SCF; otherwise the exchange the ranks add up is not the whole one.
    naux = solver._ri_jk_aux_basis.get_dimensions_of_basis()

    held = solver.comm.allgather(solver._ri_jk_drv.number_of_aux_functions())

    assert_msg_critical(
        sum(held) == naux,
        f'{type(solver).__name__}: the ranks hold {held} of {naux} ' +
        'auxiliary functions, which is not the auxiliary basis once over ' +
        'the ranks')

    b_vectors_time = tm.time() - b_vectors_t0

    solver._ri_jk_response_drv = response_drv

    # What a build may take, which _max_densities cuts its densities by.
    solver._ri_jk_memory = (budget, forming, build, nheld)

    # The most this rank was predicted to reach so far, which the builds
    # raise as they take more densities (see _note_peak).
    solver._ri_jk_predicted_peak = peak

    # The B vectors are a share of the auxiliary basis on more than one rank, and
    # the response driver is told which functions that share carries. Left to
    # sweep the whole basis it would form, zero and multiply a matrix for every
    # function another rank holds, which repeats that rank's work as zeros and
    # keeps the build time from falling with the ranks. A rank dealt no atoms is
    # told an empty share, which is not the same as the whole basis; the
    # functions are named rather than counted for that reason.
    solver._ri_jk_response_drv.set_aux_functions(
        solver._ri_jk_drv.get_aux_functions())

    solver.ostream.print_info(
        'Using the SIMD resolution of the identity (RI-JK) for response.')
    if omega > 0.0:
        solver.ostream.print_info(
            'Range-separated functional: two sets of B vectors at ' +
            f'omega = {omega:.3f}.')

    if solver.nodes > 1:
        solver.ostream.print_info(
            f'The auxiliary basis is divided over {solver.nodes} ranks.')

    where = ('available' if solver.nodes == 1 else 'on the largest rank')
    solver.ostream.print_info(
        'RI-JK needs roughly ' +
        f'{Profiler.memory_to_string(max(peaks))} of ' +
        f'{Profiler.memory_to_string(budget)} {where} for a build of one ' +
        'density; larger batches are cut to fit.')
    print_ri_reserve_floor(solver, reserve_floor)

    # The RI setup is the time from the choice of the auxiliary basis to
    # the end of the B vectors, the memory estimate and the metric included.
    ri_setup_time = tm.time() - ri_setup_t0
    solver.ostream.print_info(
        f'RI setup done in {ri_setup_time:.2f} sec, including ' +
        f'{b_vectors_time:.2f} sec for the metric and the B vectors.')
    solver.ostream.print_blank()
    solver.ostream.flush()


def _worst_shapes(molecule, basis):
    """The shapes of a build of one density which the setup checks.

    :param molecule:
        The molecule.
    :param basis:
        The AO basis set.

    :return:
        The arguments of the response driver's peak_memory after forming and
        build, as (nao, nvec, nterms, ncalls, nspins), for each shape a solver
        may hand over.

    .. note::
        A linear response trial vector has two terms over the occupied orbitals;
        a block diagonal density is two calls, the second over the virtual
        orbitals, which may be nearly as many as the basis; an open shell has
        two spins of two terms. The virtual orbitals are bounded by the basis
        less the occupied ones, as the orbitals may be fewer than the basis.
    """

    nao = basis.get_dimensions_of_basis()
    nalpha = molecule.number_of_alpha_occupied_orbitals(basis)
    nbeta = molecule.number_of_beta_occupied_orbitals(basis)

    shapes = [
        (nao, nalpha, 2, 1, 1),
        (nao, max(nalpha, nao - nbeta), 1, 2, 1),
    ]

    if nalpha != nbeta:
        shapes.append((nao, max(nalpha, nbeta), 2, 1, 2))

    return shapes


def _max_densities(solver, nao, nvec, nterms, ncalls, nspins):
    """The most densities one call of a build may take within the budget.

    :param solver:
        The solver holding the B vectors and the memory they were checked with.
    :param nao:
        The number of basis functions.
    :param nvec:
        The columns of the largest left factor of the call.
    :param nterms:
        One for densities of one term, two for densities of two terms.
    :param ncalls:
        One, or two for a block diagonal density.
    :param nspins:
        One for a restricted reference, two for an unrestricted one.

    :return:
        The number of densities, at least one, or None where the solver was
        handed B vectors without the memory they were checked with and nothing
        is cut.
    """

    memory = getattr(solver, '_ri_jk_memory', None)

    if memory is None:
        return None

    budget, forming, build, nheld = memory

    drv = solver._ri_jk_response_drv

    # At least one: the setup checked that a build of one density of every
    # shape a solver hands over fits in the budget.
    count = max(
        drv.max_densities(budget, forming, build, nao, nvec, nterms, ncalls,
                          nspins, nheld), 1)

    return count


def _note_peak(solver, nao, nvec, nterms, ncalls, nspins, ndens):
    """Records the most a build was predicted to reach, for memory profiling.

    :param solver:
        The solver holding the B vectors.
    :param ndens:
        The densities of the call.

    The other parameters are those of _max_densities.
    """

    memory = getattr(solver, '_ri_jk_memory', None)

    if memory is None:
        return

    _, forming, build, nheld = memory

    peak = solver._ri_jk_response_drv.peak_memory(forming, build, nao, nvec,
                                                  nterms, ncalls, nspins,
                                                  ndens, nheld)

    solver._ri_jk_predicted_peak = max(
        getattr(solver, '_ri_jk_predicted_peak', 0), peak)


def _spin_factors(solver, dens_factors, spin):
    """The left factor and the one or two right factors of one spin.

    Two shapes are taken, as in the restricted case: a trial vector of the
    Tamm-Dancoff approximation carries one right factor, and one of linear response
    carries two, the second standing to the left of the shared factor transposed.

    :param solver:
        The solver, named in the error message.
    :param dens_factors:
        The factors of one spin, as (left, rights) or
        (left, rights, transposed_rights).
    :param spin:
        'alpha' or 'beta', for the error message.

    :return:
        The left factor, the right factors and the transposed right factors
        (an empty list for the first shape).
    """
    if len(dens_factors) == 2:
        left, rights = dens_factors
        transposed_rights = []
    elif len(dens_factors) == 3:
        left, rights, transposed_rights = dens_factors
    else:
        assert_msg_critical(
            False, f'{type(solver).__name__}: the factors of the {spin} spin ' +
            'are of a shape an unrestricted build does not take')

    return left, rights, transposed_rights


def ri_jk_fock_matrices_unrestricted(solver,
                                     basis,
                                     dens_factors_alpha,
                                     dens_factors_beta,
                                     exchange_scaling_factor,
                                     erf_exchange_scaling_factor=0.0):
    """
    Computes the two-electron part for a batch of factorized densities of an
    unrestricted reference.

    :param solver:
        The solver holding the B vectors and the response driver.
    :param basis:
        The AO basis set.
    :param dens_factors_alpha:
        The factors of the alpha densities, as (left, rights) or
        (left, rights, transposed_rights): the left factor the batch shares
        (the occupied orbitals of that spin, as the callers pass it) and the
        right factors of each density.
    :param dens_factors_beta:
        The same for the beta spin, whose left factor has a number of columns of its
        own.
    :param exchange_scaling_factor:
        The fraction of exact exchange.
    :param erf_exchange_scaling_factor:
        The coefficient of the exchange of the attenuated operator, zero for a
        functional which is not range separated.

    :return:
        The Fock matrices as numpy arrays, interleaved alpha and beta, which is
        the order the dense path appends them in and the order the callers unpack.

    .. note::
        The driver has one routine for a range-separated functional and another for
        the rest, and this picks between them. They are separate there so that a
        plain calculation cannot reach the attenuated code at all.
    """
    check_ri_jk_not_lent(solver)

    drv = solver._ri_jk_response_drv
    bq = solver._ri_jk_drv.get_bq_vectors()
    aux = solver._ri_jk_aux_basis

    left_a, rights_a, transposed_a = _spin_factors(solver, dens_factors_alpha, 'alpha')
    left_b, rights_b, transposed_b = _spin_factors(solver, dens_factors_beta, 'beta')

    assert_msg_critical(
        len(rights_a) == len(rights_b),
        f'{type(solver).__name__}: the two spins do not carry the same ' +
        'number of densities')

    if not rights_a:
        return []

    bq_erf = (solver._ri_jk_drv.get_bq_vectors_erf()
              if erf_exchange_scaling_factor != 0.0 else None)

    # The densities are taken in chunks small enough that a call stays within
    # the budget the B vectors were checked with. The Fock matrix is linear in
    # the density, so the chunks are independent.
    nao = basis.get_dimensions_of_basis()
    nvec = max(left_a.shape[1], left_b.shape[1])
    nterms = 2 if (transposed_a or transposed_b) else 1
    ndens = len(rights_a)

    count = _max_densities(solver, nao, nvec, nterms, 1, 2)

    # Alpha and beta of one density side by side, which is what the
    # four-center path appends and what every caller of it unpacks.
    fock_arrays = []

    for start, end in get_ri_chunks(ndens, count):
        _note_peak(solver, nao, nvec, nterms, 1, 2, end - start)

        shared = (basis, aux, _packed(left_a),
                  [_packed(r) for r in rights_a[start:end]],
                  [_packed(r) for r in transposed_a[start:end]],
                  _packed(left_b), [_packed(r) for r in rights_b[start:end]],
                  [_packed(r) for r in transposed_b[start:end]])

        if bq_erf is not None:
            focks_a, focks_b = drv.compute_unrestricted_rs(
                bq, bq_erf, *shared, exchange_scaling_factor,
                erf_exchange_scaling_factor)
        else:
            focks_a, focks_b = drv.compute_unrestricted(
                bq, *shared, exchange_scaling_factor)

        for fock_a, fock_b in zip(focks_a, focks_b):
            fock_arrays.append(fock_a.to_numpy())
            fock_arrays.append(fock_b.to_numpy())

        # Freed before the next chunk is formed, which the count was
        # taken for, rather than when the names are bound again after it.
        del shared, focks_a, focks_b

    return fock_arrays


def ri_jk_general_factors(mo, nocc, mo_density):
    """The two right factors any density is carried by.

    Splitting the left index of a density in the molecular orbitals into its
    occupied and its virtual half gives

        D = C(occ) r_a^T + C(vir) r_b^T

    with r_a and r_b as below, whatever blocks of the density are nonzero. It is
    the general form: a density which lives only between the occupied orbitals and
    the virtual ones is carried more cheaply by the two-term shape, and a block
    diagonal one by its own blocks, but a batch which mixes them needs one shape
    for all of them and this is it.

    :param mo:
        The molecular orbital coefficients.
    :param nocc:
        The number of occupied orbitals.
    :param mo_density:
        The density in the molecular orbitals, real.

    :return:
        The right factor of the occupied half and of the virtual half.
    """

    mo_occ = mo[:, :nocc]
    mo_vir = mo[:, nocc:]

    right_a = (np.matmul(mo_occ, mo_density[:nocc, :nocc].T) +
               np.matmul(mo_vir, mo_density[:nocc, nocc:].T))

    right_b = (np.matmul(mo_occ, mo_density[nocc:, :nocc].T) +
               np.matmul(mo_vir, mo_density[nocc:, nocc:].T))

    return right_a, right_b


def ri_jk_slice_factors(dens_factors, start, end):
    """The factors of the densities of one batch.

    The Fock build takes the densities in batches, so the factors are cut the same
    way. The shared left factors are the same for every batch and only the lists of
    right factors are cut.

    :param dens_factors:
        The factors of the whole set.
    :param start:
        The first density of the batch.
    :param end:
        The density past the last of the batch.

    :return:
        The factors of that batch, in the shape they were given in.
    """

    if dens_factors is None:
        return None

    if len(dens_factors) == 4:
        left_a, rights_a, left_b, rights_b = dens_factors
        return (left_a, rights_a[start:end], left_b, rights_b[start:end])

    if len(dens_factors) == 2:
        left, rights = dens_factors
        return (left, rights[start:end])

    left, rights, transposed_rights = dens_factors
    return (left, rights[start:end], transposed_rights[start:end])


def _packed(array):
    """The array as a general packed matrix."""

    array = np.ascontiguousarray(array)
    matrix = PackedMatrix(array.shape[0], array.shape[1], mat_t.general)
    matrix.from_numpy(array)
    return matrix


def ri_jk_fock_matrices(solver, basis, dens_factors, exchange_scaling_factor,
                        erf_exchange_scaling_factor=0.0):
    """
    Computes the two-electron part for a batch of factorized densities.

    :param solver:
        The solver holding the B vectors and the response driver.
    :param basis:
        The AO basis set.
    :param dens_factors:
        The factors, in one of the three shapes this module describes.
    :param exchange_scaling_factor:
        The fraction of exact exchange.
    :param erf_exchange_scaling_factor:
        The coefficient of the exchange of the attenuated operator, which is the
        erf coefficient of a hybrid range-separated functional and zero for every
        other calculation. It is subtracted as the plain exchange is, so this is
        the same number the four-center build is passed.

    :return:
        The Fock matrices as numpy arrays, one for each density.
    """

    check_ri_jk_not_lent(solver)

    drv = solver._ri_jk_response_drv
    bq = solver._ri_jk_drv.get_bq_vectors()
    aux = solver._ri_jk_aux_basis

    # The attenuated B vectors, or nothing where the functional does not ask
    # for them. The driver refuses a coefficient without them rather than leaving
    # the long-range term out in silence.
    bq_erf = (solver._ri_jk_drv.get_bq_vectors_erf()
              if erf_exchange_scaling_factor != 0.0 else None)

    # What comes back is twice the Coulomb less the scaled exchange
    # already, which is what the builders are asked for, so nothing is scaled
    # here. A pure functional asks for a scaling of zero and is given twice the
    # Coulomb, where the dense path forms the Coulomb and doubles it.

    # The densities are taken in chunks small enough that a call stays within
    # the budget the B vectors were checked with. The Fock matrix is linear in
    # the density, so the chunks are independent; each one transforms
    # the shared left factor again, which is the price of the bound.
    nao = basis.get_dimensions_of_basis()

    fock_arrays = []

    if len(dens_factors) == 4:
        # A block diagonal density, taken as the sum of its blocks. The
        # Fock matrix is linear in the density, so two batches added is the Fock
        # matrix of the sum, and neither block needs a factor the driver does not
        # already take.
        left_a, rights_a, left_b, rights_b = dens_factors

        nvec = max(left_a.shape[1], left_b.shape[1])

        count = _max_densities(solver, nao, nvec, 1, 2, 1)

        for start, end in get_ri_chunks(len(rights_a), count):
            _note_peak(solver, nao, nvec, 1, 2, 1, end - start)

            first = drv.compute(bq, basis, aux, _packed(left_a),
                                [_packed(r) for r in rights_a[start:end]],
                                exchange_scaling_factor, bq_erf,
                                erf_exchange_scaling_factor)

            second = drv.compute(bq, basis, aux, _packed(left_b),
                                 [_packed(r) for r in rights_b[start:end]],
                                 exchange_scaling_factor, bq_erf,
                                 erf_exchange_scaling_factor)

            fock_arrays += [
                a.to_numpy() + b.to_numpy() for a, b in zip(first, second)
            ]

            # Freed before the next chunk is formed.
            del first, second

        return fock_arrays

    if len(dens_factors) == 2:
        left, rights = dens_factors
        transposed_rights = None
    else:
        left, rights, transposed_rights = dens_factors

    nvec = left.shape[1]
    nterms = 1 if transposed_rights is None else 2

    count = _max_densities(solver, nao, nvec, nterms, 1, 1)

    for start, end in get_ri_chunks(len(rights), count):
        _note_peak(solver, nao, nvec, nterms, 1, 1, end - start)

        args = [
            bq, basis, aux,
            _packed(left), [_packed(r) for r in rights[start:end]]
        ]

        if transposed_rights is not None:
            args.append(
                [_packed(r) for r in transposed_rights[start:end]])

        focks = drv.compute(*args, exchange_scaling_factor, bq_erf,
                            erf_exchange_scaling_factor)

        fock_arrays += [fock.to_numpy() for fock in focks]

        # Freed before the next chunk is formed.
        del args, focks

    return fock_arrays


def ri_jk_exchange_matrices(solver, basis, dens_factors,
                            exchange_scaling_factor,
                            erf_exchange_scaling_factor=0.0):
    """
    Computes the scaled exchange for a batch of factorized densities, without
    the Coulomb term.

    The triplet excitations of a closed-shell reference take the exchange
    alone: the spin-integrated transition density of a triplet is zero, and
    so is its Coulomb matrix.

    :param solver:
        The solver holding the B vectors and the response driver.
    :param basis:
        The AO basis set.
    :param dens_factors:
        The factors as (left, rights), the shape of a trial vector of the
        Tamm-Dancoff approximation.
    :param exchange_scaling_factor:
        The fraction of exact exchange.
    :param erf_exchange_scaling_factor:
        The coefficient of the exchange of the attenuated operator, as for
        ri_jk_fock_matrices.

    :return:
        The exchange matrices as numpy arrays, one for each density: the
        exchange scaled by exchange_scaling_factor plus the attenuated one
        scaled by erf_exchange_scaling_factor. This is what ri_jk_fock_matrices
        subtracts from twice the Coulomb.
    """

    check_ri_jk_not_lent(solver)

    assert_msg_critical(
        len(dens_factors) == 2,
        f'{type(solver).__name__}: the exchange alone is formed for ' +
        'factors as (left, rights) only')

    drv = solver._ri_jk_response_drv
    bq = solver._ri_jk_drv.get_bq_vectors()
    aux = solver._ri_jk_aux_basis

    attenuated = (erf_exchange_scaling_factor != 0.0)

    bq_erf = solver._ri_jk_drv.get_bq_vectors_erf() if attenuated else None

    left, rights = dens_factors

    nao = basis.get_dimensions_of_basis()
    nvec = left.shape[1]

    # The chunks are those of a Fock build of the same densities, whose
    # exchange part is this call.
    count = _max_densities(solver, nao, nvec, 1, 1, 1)

    exchange_arrays = []

    for start, end in get_ri_chunks(len(rights), count):
        _note_peak(solver, nao, nvec, 1, 1, 1, end - start)

        packed_left = _packed(left)
        packed_rights = [_packed(r) for r in rights[start:end]]

        if attenuated:
            # returned with its scaling
            exchanges = drv.compute_exchange(bq, bq_erf, basis, aux,
                                             packed_left, packed_rights,
                                             exchange_scaling_factor,
                                             erf_exchange_scaling_factor)
            exchange_arrays += [k.to_numpy() for k in exchanges]
        else:
            # returned without scaling
            exchanges = drv.compute_exchange(bq, basis, aux, packed_left,
                                             packed_rights)
            exchange_arrays += [
                exchange_scaling_factor * k.to_numpy() for k in exchanges
            ]

        # Freed before the next chunk is formed.
        del packed_left, packed_rights, exchanges

    return exchange_arrays
