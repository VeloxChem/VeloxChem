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

from mpi4py import MPI
import numpy as np
import time as tm
import math
import sys

from .veloxchemlib import (mpi_master, hartree_in_wavenumber, hartree_in_ev,
                           hartree_in_inverse_nm, fine_structure_constant,
                           extinction_coefficient_from_beta, avogadro_constant,
                           bohr_in_angstrom)
from .outputstream import OutputStream
from .profiler import Profiler
from .distributedarray import DistributedArray
from .linearsolver import LinearSolver
from .sanitychecks import (molecule_sanity_check, scf_results_sanity_check,
                           dft_and_ri_sanity_check, pe_sanity_check,
                           solvation_model_sanity_check, gostshyp_sanity_check,
                           environment_compatibility_sanity_check)
from .errorhandler import assert_msg_critical
from .mathutils import safe_solve
from .checkpoint import check_rsp_hdf5, write_rsp_hdf5
from .inputparser import parse_seq_fixed
from .resultsio import (clear_group_in_hdf5, write_rsp_full_solution_to_hdf5,
                        write_rsp_results_to_hdf5)

try:
    import matplotlib.pyplot as plt
    from scipy.interpolate import make_interp_spline
except ImportError:
    pass


class ComplexResponseTdaSolver(LinearSolver):
    """
    Implements the complex linear response solver using the Tamm-Dancoff
    approximation.

    :param comm:
        The MPI communicator, None for MPI.COMM_WORLD.
    :param ostream:
        The output stream, None for stdout on the master rank.

    Instance variables
        - a_operator: The A operator.
        - a_components: Cartesian components of the A operator.
        - b_operator: The B operator.
        - b_components: Cartesian components of the B operator.
        - frequencies: The frequencies.
        - damping: The damping parameter (in Hartree).
        - property: The CPP property (absorption or ecd), None for none;
          set_cpp_property sets the operators from it.
    """

    def __init__(self, comm=None, ostream=None):
        """
        Initializes complex linear response solver to default setup.
        """

        if comm is None:
            comm = MPI.COMM_WORLD

        if ostream is None:
            if comm.Get_rank() == mpi_master():
                ostream = OutputStream(sys.stdout)
            else:
                ostream = OutputStream(None)

        super().__init__(comm, ostream)

        self.a_operator = 'electric dipole'
        self.a_components = 'xyz'
        self.b_operator = 'electric dipole'
        self.b_components = 'xyz'

        self.property = None

        self.frequencies = (0,)
        self.damping = 1000.0 / hartree_in_wavenumber()

        self._input_keywords['response'].update({
            'a_operator': ('str_lower', 'A operator'),
            'a_components': ('str_lower', 'Cartesian components of A operator'),
            'b_operator': ('str_lower', 'B operator'),
            'b_components': ('str_lower', 'Cartesian components of B operator'),
            'frequencies': ('seq_range', 'frequencies'),
            'damping': ('float', 'damping parameter'),
        })

    def update_settings(self, rsp_dict, method_dict=None):
        """
        Updates response and method settings in complex linear response solver.

        :param rsp_dict:
            The dictionary of response input.
        :param method_dict:
            The dictionary of method settings.
        """

        if method_dict is None:
            method_dict = {}

        super().update_settings(rsp_dict, method_dict)

    def set_cpp_property(self, prop):
        """
        Sets CPP property (absorption or ecd).

        :param prop:
            The CPP property (absorption or ecd).
        """

        assert_msg_critical(prop.lower() in ['absorption', 'ecd'],
                            f'{type(self).__name__}: invalid CPP property')

        self.property = prop.lower()

        if self.property == 'absorption':
            self.a_operator = 'electric dipole'
            self.a_components = 'xyz'
            self.b_operator = 'electric dipole'
            self.b_components = 'xyz'

        elif self.property == 'ecd':
            self.a_operator = 'magnetic dipole'
            self.a_components = 'xyz'
            self.b_operator = 'linear momentum'
            self.b_components = 'xyz'

    def _get_precond(self, orb_ene, nocc, norb, w, d):
        """
        Constructs the preconditioners.

        :param orb_ene:
            The orbital energies.
        :param nocc:
            The number of doubly occupied orbitals.
        :param norb:
            The number of orbitals.
        :param w:
            The frequency.
        :param d:
            The damping parameter.

        :return:
            The distributed preconditioners, two columns.
        """

        # spawning needed components

        ediag, sdiag_unused = self.construct_ediag_sdiag_half(
            orb_ene, nocc, norb)

        # constructing matrix block diagonals

        A0mg = ediag - w
        invdiag = 1.0 / (A0mg * A0mg + d * d)

        pa_diag = invdiag * A0mg
        pb_diag = invdiag * d

        p_mat = np.hstack((
            pa_diag.reshape(-1, 1),
            pb_diag.reshape(-1, 1),
        ))

        return DistributedArray(p_mat, self.comm)

    def _preconditioning(self, precond, v_in):
        """
        Applies the preconditioner to a distributed vector with real and
        imaginary columns.

        :param precond:
            The preconditioner.
        :param v_in:
            The input vector, with real and imaginary columns.

        :return:
            The preconditioned vector, with real and imaginary columns.
        """

        pa = precond.data[:, 0]
        pb = precond.data[:, 1]

        v_in_rg = v_in.data[:, 0]
        v_in_ig = v_in.data[:, 1]

        v_out_rg = (pa * v_in_rg + pb * v_in_ig)
        v_out_ig = (pb * v_in_rg - pa * v_in_ig)

        v_mat = np.hstack((
            v_out_rg.reshape(-1, 1),
            v_out_ig.reshape(-1, 1),
        ))

        return DistributedArray(v_mat, self.comm, distribute=False)

    def _precond_trials(self, vectors, precond):
        """
        Applies preconditioner to distributed trial vectors.

        :param vectors:
            The vectors, keyed by (operator component, frequency).
        :param precond:
            The preconditioners, keyed by frequency.

        :return:
            The preconditioned trial vectors, the real and imaginary parts as
            separate columns.
        """

        trials_ger = []

        for (op, w), vec in vectors.items():
            v = self._preconditioning(precond[w], vec)
            norms_2 = v.squared_norm(axis=0)
            vn = np.sqrt(np.sum(norms_2))

            if vn > self.norm_thresh:
                norms = np.sqrt(norms_2)
                # real part
                if norms[0] > self.norm_thresh:
                    trials_ger.append(v.data[:, 0])
                # imaginary part
                if norms[1] > self.norm_thresh:
                    trials_ger.append(v.data[:, 1])

        new_ger = np.array(trials_ger).T

        dist_new_ger = DistributedArray(new_ger, self.comm, distribute=False)

        return dist_new_ger

    def compute(self, molecule, basis, scf_results, v_grad=None):
        """
        Solves for the response vector iteratively while checking the residuals
        for convergence.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param v_grad:
            The right-hand sides, keyed by (operator component, frequency),
            as given by nonlinear response (which sets nonlinear); None to
            compute them for the B operator.

        :return:
            On the master rank, a dictionary of the operators, components,
            frequencies, response functions and solutions; on the other ranks,
            the solutions only. With v_grad given, the Fock matrices and
            solutions. An empty dictionary if not converged.
        """

        # take care of quadrupole components
        if self.is_quadrupole(self.a_operator):
            if isinstance(self.a_components, str):
                self.a_components = parse_seq_fixed(self.a_components, 'str')
        if self.is_quadrupole(self.b_operator):
            if isinstance(self.b_components, str):
                self.b_components = parse_seq_fixed(self.b_components, 'str')

        # check operator components
        for comp in self.a_components:
            assert_msg_critical(
                self.is_valid_component(comp, self.a_operator),
                f'{type(self).__name__}: Undefined or invalid a_component')
        for comp in self.b_components:
            assert_msg_critical(
                self.is_valid_component(comp, self.b_operator),
                f'{type(self).__name__}: Undefined or invalid b_component')

        if self.norm_thresh is None:
            self.norm_thresh = self.conv_thresh * 1.0e-6
        if self.lindep_thresh is None:
            self.lindep_thresh = self.conv_thresh * 1.0e-2

        self._dist_bger = None
        self._dist_e2bger = None

        self.nonlinear = False
        self._dist_fock_ger = None

        # make sure that cpp_property is properly set
        if self.property is not None:
            self.set_cpp_property(self.property)

        # check molecule
        molecule_sanity_check(molecule, 'restricted', type(self).__name__)

        # check SCF results
        scf_results_sanity_check(self, scf_results)

        # update checkpoint_file after scf_results_sanity_check
        if self.filename is not None and self.checkpoint_file is None:
            self.checkpoint_file = f'{self.filename}_rsp.h5'

        # check DFT and RI setup
        dft_and_ri_sanity_check(self, 'compute')

        # check pe setup
        pe_sanity_check(self, molecule=molecule)

        # check solvation model setup
        solvation_model_sanity_check(self)

        # check GOSTSHYP setup
        gostshyp_sanity_check(self)

        # check pairwise compatibility of the environment settings
        environment_compatibility_sanity_check(self)

        # check print level (verbosity of output)
        self.print_level = max(1, min(self.print_level, 3))

        # initialize profiler
        profiler = Profiler({
            'timing': self.timing,
            'profiling': self.profiling,
            'memory_profiling': self.memory_profiling,
            'memory_tracing': self.memory_tracing,
        })

        if self.rank == mpi_master():
            self._print_header('TDA Complex Response Solver',
                               n_freqs=len(self.frequencies))

        self.start_time = tm.time()
        if self.rank == mpi_master():
            orb_ene = scf_results['E_alpha']
        else:
            orb_ene = None
        orb_ene = self.comm.bcast(orb_ene, root=mpi_master())
        norb = orb_ene.shape[0]
        nocc = molecule.number_of_alpha_occupied_orbitals(basis)

        self._check_mpi_oversubscription(
            self._get_excitation_space_dimension_restricted(nocc, norb),
            'response space')

        # ERI information
        eri_dict = self._init_eri(molecule, basis)

        # DFT information
        dft_dict = self._init_dft(molecule, scf_results)

        # PE information
        pe_dict = self._init_pe(molecule, basis)

        # CPCM information
        self._init_cpcm(molecule, basis)

        # GOSTSHYP information
        self._init_gostshyp(molecule, basis, scf_results)

        # right-hand side (gradient)
        if self.rank == mpi_master():
            self.nonlinear = (v_grad is not None)
        self.nonlinear = self.comm.bcast(self.nonlinear, root=mpi_master())

        if not self.nonlinear:
            b_grad = self.get_complex_prop_grad(self.b_operator,
                                                self.b_components, molecule,
                                                basis, scf_results)
            if self.rank == mpi_master():
                v_grad = {
                    (op, w): v for op, v in zip(self.b_components, b_grad)
                    for w in self.frequencies
                }

        # operators, frequencies and preconditioners
        if self.rank == mpi_master():
            op_freq_keys = list(v_grad.keys())
        else:
            op_freq_keys = None
        op_freq_keys = self.comm.bcast(op_freq_keys, root=mpi_master())

        d = self.damping

        self.frequencies = []
        for (op, w) in op_freq_keys:
            if w not in self.frequencies:
                self.frequencies.append(w)

        precond = {
            w: self._get_precond(orb_ene, nocc, norb, w, d)
            for w in self.frequencies
        }

        # distribute the gradient and right-hand side:
        # dist_grad will be used for calculating the subspace matrix
        # equation and residuals, dist_rhs for the initial guess

        dist_grad = {}
        dist_rhs = {}
        for key in op_freq_keys:
            if self.rank == mpi_master():
                # no gerade/ungerade split in TDA
                gradger = v_grad[key]
                grad_mat = np.hstack((
                    gradger.real.reshape(-1, 1),
                    gradger.imag.reshape(-1, 1),
                ))
                rhs_mat = np.hstack((
                    gradger.real.reshape(-1, 1),
                    -gradger.imag.reshape(-1, 1),
                ))
            else:
                grad_mat = None
                rhs_mat = None

            dist_grad[key] = DistributedArray(grad_mat, self.comm)
            dist_rhs[key] = DistributedArray(rhs_mat, self.comm)

        if self.nonlinear:
            rsp_vector_labels = ['CLR_bger', 'CLR_e2bger', 'CLR_Fock_ger']
        else:
            rsp_vector_labels = ['CLR_bger', 'CLR_e2bger']

        # check validity of checkpoint file
        if self.restart:
            if self.rank == mpi_master():
                self.restart = check_rsp_hdf5(self.checkpoint_file,
                                              rsp_vector_labels, molecule,
                                              basis, dft_dict, pe_dict)
                if self.restart:
                    self.restart = self.match_settings(self.checkpoint_file)
            self.restart = self.comm.bcast(self.restart, root=mpi_master())

        # read initial guess from restart file
        if self.restart:
            self._read_checkpoint(rsp_vector_labels)

        # generate initial guess from scratch
        else:
            bger = self._setup_trials_full_size(dist_rhs, precond)

            profiler.set_timing_key('Preparation')

            # sigma vectors from the Fock matrices of the trial vectors
            # (_get_sigmas): with no gerade/ungerade split, _e2n_half_size
            # does not apply

            bger_loc = bger.get_full_matrix(root=mpi_master())

            tdens = self._get_trans_densities(bger_loc, scf_results, molecule,
                                              basis)
            tfactors = self._get_trans_density_factors(
                bger_loc, scf_results, molecule, basis)

            fock = self._comp_lr_fock(tdens, molecule, basis, eri_dict,
                                      dft_dict, pe_dict, profiler,
                                      dens_factors=tfactors)

            if self.rank == mpi_master():
                sig_mat = self._get_sigmas(fock, scf_results, molecule, basis,
                                           bger_loc)
            else:
                sig_mat = None

            sig_mat = DistributedArray(sig_mat, self.comm)

            self._append_trial_sigma_vectors(bger, sig_mat)

        profiler.check_memory_usage('Initial guess')

        focks = {}
        solutions = {}
        residuals = {}
        relative_residual_norm = {}

        iter_per_trial_in_hours = None

        # start iterations
        for iteration in range(self.max_iter):

            iter_start_time = tm.time()

            profiler.set_timing_key(f'Iteration {iteration + 1}')

            profiler.start_timer('ReducedSpace')

            xvs = []
            self._cur_iter = iteration

            n_ger = self._dist_bger.shape(1)

            e2gg = self._dist_bger.matmul_AtB(self._dist_e2bger)
            s2gg = self._dist_bger.matmul_AtB(self._dist_bger)

            for op, w in op_freq_keys:
                if (iteration == 0 or
                        relative_residual_norm[(op, w)] > self.conv_thresh):

                    grad_rg = dist_grad[(op, w)].get_column(0)
                    grad_ig = dist_grad[(op, w)].get_column(1)

                    g_realger = self._dist_bger.matmul_AtB(grad_rg)
                    g_imagger = self._dist_bger.matmul_AtB(grad_ig)

                    # creating gradient and matrix for linear equation

                    size = 2 * n_ger

                    if self.rank == mpi_master():

                        g = np.zeros(size)

                        g[:n_ger] = g_realger[:]
                        g[size - n_ger:] = -g_imagger[:]

                        mat = np.zeros((size, size))

                        mat[:n_ger, :n_ger] += e2gg[:, :]
                        mat[size - n_ger:, size - n_ger:] += -e2gg[:, :]

                        mat[:n_ger, :n_ger] += -w * s2gg[:, :]

                        mat[:n_ger, size - n_ger:] += d * s2gg[:, :]

                        mat[size - n_ger:, :n_ger] += d * s2gg[:, :]

                        mat[size - n_ger:, size - n_ger:] += w * s2gg[:, :]

                        # solving matrix equation

                        c = safe_solve(mat, g)

                    else:
                        c = None
                    c = self.comm.bcast(c, root=mpi_master())

                    # extracting the real and imaginary parts of c...

                    c_realger = c[:n_ger]
                    c_imagger = c[size - n_ger:]

                    # ...and projecting them onto respective subspace

                    x_realger = self._dist_bger.matmul_AB_no_gather(c_realger)
                    x_imagger = self._dist_bger.matmul_AB_no_gather(c_imagger)

                    # composing E2 matrices projected onto solution subspace

                    e2realger = self._dist_e2bger.matmul_AB_no_gather(c_realger)
                    e2imagger = self._dist_e2bger.matmul_AB_no_gather(c_imagger)

                    if self.nonlinear:
                        fock_realger = self._dist_fock_ger.matmul_AB_no_gather(
                            c_realger)
                        fock_imagger = self._dist_fock_ger.matmul_AB_no_gather(
                            c_imagger)

                        fock_full_data = (fock_realger.data -
                                          1j * fock_imagger.data)

                        focks[(op, w)] = DistributedArray(fock_full_data,
                                                          self.comm,
                                                          distribute=False)

                    # calculating the residual components

                    s2realger = x_realger.data
                    s2imagger = x_imagger.data

                    r_realger = (e2realger.data - w * s2realger +
                                 d * s2imagger - grad_rg.data)
                    r_imagger = (-e2imagger.data + w * s2imagger +
                                 d * s2realger + grad_ig.data)

                    r_data = np.hstack((
                        r_realger.reshape(-1, 1),
                        r_imagger.reshape(-1, 1),
                    ))

                    r = DistributedArray(r_data, self.comm, distribute=False)

                    # calculating relative residual norm
                    # for convergence check

                    x_data = np.hstack((
                        x_realger.data.reshape(-1, 1),
                        x_imagger.data.reshape(-1, 1),
                    ))

                    x = DistributedArray(x_data, self.comm, distribute=False)

                    x_full = self.get_full_solution_vector(x)
                    if self.rank == mpi_master():
                        xv = np.dot(x_full, v_grad[(op, w)])
                        xvs.append((op, w, xv))

                    r_norms_2 = r.squared_norm(axis=0)
                    x_norms_2 = x.squared_norm(axis=0)

                    rn = np.sqrt(np.sum(r_norms_2))
                    xn = np.sqrt(np.sum(x_norms_2))

                    if xn != 0:
                        relative_residual_norm[(op, w)] = rn / xn
                    else:
                        relative_residual_norm[(op, w)] = rn

                    if relative_residual_norm[(op, w)] < self.conv_thresh:
                        solutions[(op, w)] = x
                    else:
                        residuals[(op, w)] = r

            # write to output
            if self.rank == mpi_master():

                self.ostream.print_info(
                    '{:d} trial vectors in reduced space'.format(n_ger))
                self.ostream.print_blank()

                if self.print_level > 1:
                    profiler.print_memory_subspace(
                        {
                            'dist_bger': self._dist_bger,
                            'dist_e2bger': self._dist_e2bger,
                            'precond': precond,
                            'solutions': solutions,
                            'residuals': residuals,
                        }, self.ostream)

                profiler.check_memory_usage(
                    'Iteration {:d} subspace'.format(iteration + 1))

                profiler.print_memory_tracing(self.ostream)

                self._print_iteration(relative_residual_norm, xvs)

                self._print_gostshyp_neg_amp_info()

            profiler.stop_timer('ReducedSpace')

            # check convergence

            self._check_convergence(relative_residual_norm)

            if self.is_converged:
                break

            profiler.start_timer('Orthonorm.')

            # spawning new trial vectors from residuals

            new_trials_ger = self._setup_trials_full_size(
                residuals, precond, self._dist_bger)

            residuals.clear()

            profiler.stop_timer('Orthonorm.')

            if self.rank == mpi_master():
                n_new_trials = new_trials_ger.shape(1)
            else:
                n_new_trials = None
            n_new_trials = self.comm.bcast(n_new_trials, root=mpi_master())

            if iter_per_trial_in_hours is not None:
                next_iter_in_hours = iter_per_trial_in_hours * n_new_trials
                if self._need_graceful_exit(next_iter_in_hours):
                    self._graceful_exit(molecule, basis, dft_dict, pe_dict,
                                        rsp_vector_labels)

            if self.force_checkpoint:
                self._write_checkpoint(molecule, basis, dft_dict, pe_dict,
                                       rsp_vector_labels)

            # creating new sigma and rho linear transformations

            # sigma vectors as for the initial guess

            new_trials_ger_loc = new_trials_ger.get_full_matrix(
                root=mpi_master())

            tdens = self._get_trans_densities(new_trials_ger_loc, scf_results,
                                              molecule, basis)
            tfactors = self._get_trans_density_factors(
                new_trials_ger_loc, scf_results, molecule, basis)

            fock = self._comp_lr_fock(tdens, molecule, basis, eri_dict,
                                      dft_dict, pe_dict, profiler,
                                      dens_factors=tfactors)

            if self.rank == mpi_master():
                sig_mat = self._get_sigmas(fock, scf_results, molecule, basis,
                                           new_trials_ger_loc)
            else:
                sig_mat = None

            sig_mat = DistributedArray(sig_mat, self.comm)

            self._append_trial_sigma_vectors(new_trials_ger, sig_mat)

            iter_in_hours = (tm.time() - iter_start_time) / 3600
            iter_per_trial_in_hours = iter_in_hours / n_new_trials

            profiler.check_memory_usage(
                'Iteration {:d} sigma build'.format(iteration + 1))

        self._write_checkpoint(molecule, basis, dft_dict, pe_dict,
                               rsp_vector_labels)

        # converged?
        if self.rank == mpi_master():
            self._print_convergence('Complex response')

        profiler.print_timing(self.ostream)
        profiler.print_profiling_summary(self.ostream)

        profiler.check_memory_usage('End of CPP solver')
        profiler.print_memory_usage(self.ostream)
        self._print_ri_memory_check()

        self._dist_bger = None
        self._dist_e2bger = None

        self._dist_fock_ger = None

        self._release_freed_memory()

        # calculate response functions
        if not self.nonlinear:
            a_grad = self.get_complex_prop_grad(self.a_operator,
                                                self.a_components, molecule,
                                                basis, scf_results)

            if self.is_converged:
                if self.rank == mpi_master():
                    va = {op: v for op, v in zip(self.a_components, a_grad)}
                    rsp_funcs = {}

                    solutions_write_time = 0.0

                    # final h5 file for response solutions
                    if self.filename is not None:
                        final_h5_fname = f'{self.filename}.h5'
                        # clear stale group in final h5
                        clear_group_in_hdf5(final_h5_fname, 'rsp')
                    else:
                        final_h5_fname = None

                for op_w_ind, (bop, w) in enumerate(solutions):
                    x = self.get_full_solution_vector(solutions[(bop, w)])

                    if self.rank == mpi_master():
                        for aop in self.a_components:
                            rsp_funcs[(aop, bop, w)] = -np.dot(va[aop], x)

                            # flip sign for imaginary a_operator
                            if self.is_imag(self.a_operator):
                                rsp_funcs[(aop, bop, w)] *= -1.0

                        # write solutions to h5 file
                        if (self.save_solutions and final_h5_fname is not None):
                            write_t0 = tm.time()
                            write_rsp_full_solution_to_hdf5(
                                final_h5_fname, x, op_w_ind, len(solutions))
                            solutions_write_time += tm.time() - write_t0

                if self.rank == mpi_master():
                    # print information about h5 file for response solutions
                    if (self.save_solutions and final_h5_fname is not None):
                        self.ostream.print_info(
                            'Response solution vectors written to file: ' +
                            f'{final_h5_fname} ' +
                            f'(took {solutions_write_time:.2f} sec).')
                        self.ostream.print_blank()
                        self.ostream.flush()

                    ret_dict = {
                        'a_operator': self.a_operator,
                        'a_components': self.a_components,
                        'b_operator': self.b_operator,
                        'b_components': self.b_components,
                        'frequencies': list(self.frequencies),
                        'damping': self.damping,
                        'response_functions': rsp_funcs,
                        'solutions': solutions,
                    }

                    if (self.save_solutions and
                            final_h5_fname is not None):
                        full_solutions_keys = [
                            '{:s}_{:.8f}'.format(bop, w)
                            for bop, w in solutions
                        ]
                        write_rsp_results_to_hdf5(
                            final_h5_fname,
                            {'full_solutions_keys': full_solutions_keys})

                    # add rsp type
                    ret_dict.update({'rsp_type': 'tdacpp'})

                    self._print_results(ret_dict)

                    # write spectrum to h5 file
                    if final_h5_fname is not None:
                        h5_ret_dict = {
                            key: value
                            for key, value in ret_dict.items()
                            if key != 'solutions'
                        }
                        self.write_cpp_rsp_results_to_hdf5(
                            final_h5_fname, h5_ret_dict)

                    return ret_dict
                else:
                    # non-master rank
                    return {'solutions': solutions}
            else:
                # not converged
                return {}

        else:
            # nonlinear
            if self.is_converged:
                return {'focks': focks, 'solutions': solutions}
            else:
                return {}

    @staticmethod
    def get_full_solution_vector(solution):
        """
        Gets a full solution vector from the distributed solution.

        :param solution:
            The distributed solution, with real and imaginary columns.

        :return:
            The complex solution vector (excitation part) on the master rank,
            None on the other ranks.
        """

        x_realger = solution.get_full_vector(0)
        x_imagger = solution.get_full_vector(1)

        if solution.rank == mpi_master():
            return x_realger + 1j * x_imagger
        else:
            return None

    def _get_trans_densities(self, trial_mat, tensors, molecule, basis):
        """
        Computes the transition densities.

        :param trial_mat:
            The matrix containing the Z vectors as columns.
        :param tensors:
            The dictionary of tensors from converged SCF wavefunction.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.

        :return:
            The transition densities in the AO basis on the master rank, None
            on the other ranks.
        """

        # form transition densities

        if self.rank == mpi_master():
            nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            norb = tensors['C_alpha'].shape[1]
            nvir = norb - nocc

            mo_occ = tensors['C_alpha'][:, :nocc].copy()
            mo_vir = tensors['C_alpha'][:, nocc:].copy()

            tdens = []
            for k in range(trial_mat.shape[1]):
                mat = trial_mat[:, k].reshape(nocc, nvir)
                mat = np.matmul(mo_occ, np.matmul(mat, mo_vir.T))
                tdens.append(mat)
        else:
            tdens = None

        return tdens

    def _get_trans_density_factors(self, trial_mat, tensors, molecule, basis):
        """
        Computes the transition densities as the factors they are made from.

        The density of a trial vector is C(occ) Z C(vir)^T. RI-JK takes it as
        factors: the exchange of a factorized density of rank k scales with the
        square of the basis times k, that of a density matrix with the cube of
        the basis. The occupied orbitals are the left factor of every density
        of the batch and are transformed once for all of it.

        :param trial_mat:
            The matrix containing the Z vectors as columns.
        :param tensors:
            The dictionary of tensors from converged SCF wavefunction.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.

        :return:
            The left factor mo_occ and one right factor for each trial vector,
            so that the density is mo_occ rights[k]^T; None away from the
            master rank or without RI-JK.
        """

        if self.rank != mpi_master():
            return None

        # only RI-JK takes the factors
        if not self._uses_ri_jk():
            return None

        nocc = molecule.number_of_alpha_occupied_orbitals(basis)
        norb = tensors['C_alpha'].shape[1]
        nvir = norb - nocc

        mo_occ = tensors['C_alpha'][:, :nocc].copy()
        mo_vir = tensors['C_alpha'][:, nocc:].copy()

        rights = []

        for k in range(trial_mat.shape[1]):
            mat = trial_mat[:, k].reshape(nocc, nvir)
            rights.append(np.matmul(mo_vir, mat.T))

        return (mo_occ, rights)

    def _get_sigmas(self, fock, tensors, molecule, basis, trial_mat):
        """
        Computes the sigma vectors.

        :param fock:
            The Fock matrices of the trial vectors.
        :param tensors:
            The dictionary of tensors from converged SCF wavefunction.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param trial_mat:
            The trial vectors as 2D Numpy array.

        :return:
            The sigma vectors as 2D Numpy array.
        """

        nocc = molecule.number_of_alpha_occupied_orbitals(basis)
        norb = tensors['C_alpha'].shape[1]
        nvir = norb - nocc

        mo_occ = tensors['C_alpha'][:, :nocc].copy()
        mo_vir = tensors['C_alpha'][:, nocc:].copy()
        orb_ene = tensors['E_alpha']

        sigma_vecs = []

        for fockind in range(len(fock)):
            # 2e contribution
            mat = fock[fockind].copy()
            mat = np.matmul(mo_occ.T, np.matmul(mat, mo_vir))
            # 1e contribution
            cjb = trial_mat[:, fockind].reshape(nocc, nvir)
            mat += np.matmul(cjb, np.diag(orb_ene[nocc:]).T)
            mat -= np.matmul(np.diag(orb_ene[:nocc]), cjb)
            sigma_vecs.append(mat.reshape(nocc * nvir, 1))

        sigma_mat = sigma_vecs[0]
        for vec in sigma_vecs[1:]:
            sigma_mat = np.hstack((sigma_mat, vec))

        return sigma_mat

    def _append_trial_sigma_vectors(self, b, e2b):
        """
        Appends distributed trial vectors and sigma vectors.

        :param b:
            The distributed trial vectors.
        :param e2b:
            The distributed sigma vectors.
        """

        if self._dist_bger is None:
            self._dist_bger = DistributedArray(b.data,
                                               self.comm,
                                               distribute=False)
        else:
            self._dist_bger.append(b, axis=1)

        if self._dist_e2bger is None:
            self._dist_e2bger = DistributedArray(e2b.data,
                                                 self.comm,
                                                 distribute=False)
        else:
            self._dist_e2bger.append(e2b, axis=1)

    def _print_iteration(self, relative_residual_norm, xvs):
        """
        Prints information of the iteration.

        :param relative_residual_norm:
            Relative residual norms.
        :param xvs:
            A list of tuples containing operator component, frequency, and
            property.
        """

        width = 92

        output_header = '*** Iteration:   {} '.format(self._cur_iter + 1)
        output_header += '* Residuals (Max,Min): '
        output_header += '{:.2e} and {:.2e}'.format(
            max(relative_residual_norm.values()),
            min(relative_residual_norm.values()))
        self.ostream.print_header(output_header.ljust(width))
        self.ostream.print_blank()

        if (not self.nonlinear) and (self.print_level > 1):
            output_header = 'Operator:  {} ({})'.format(self.b_operator,
                                                        self.b_components)
            self.ostream.print_header(output_header.ljust(width))
            self.ostream.print_blank()

            for op, freq, xv in xvs:
                ops_label = '<<{};{}>>_{:.4f}'.format(op, op, freq)
                rel_res = relative_residual_norm[(op, freq)]
                output_iter = '{:<15s}: {:15.8f} {:15.8f}j   '.format(
                    ops_label, -xv.real, -xv.imag)
                output_iter += 'Residual Norm: {:.8f}'.format(rel_res)
                self.ostream.print_header(output_iter.ljust(width))
            self.ostream.print_blank()

        self.ostream.flush()

    def get_spectrum(self, rsp_results, x_unit):
        """
        Gets spectrum.

        :param rsp_results:
            The dictionary containing response results.
        :param x_unit:
            The unit of x-axis ('au', 'ev' or 'nm').

        :return:
            A dictionary containing the spectrum, None for no property.
        """

        if self.property == 'absorption':
            return self._get_absorption_spectrum(rsp_results, x_unit)

        elif self.property == 'ecd':
            return self._get_ecd_spectrum(rsp_results, x_unit)

        return None

    def write_cpp_rsp_results_to_hdf5(self, fname, rsp_results):
        """
        Writes the results of a linear response calculation, with the
        spectrum of the property, to HDF5 file.

        :param fname:
            The name of the HDF5 file.
        :param rsp_results:
            The dictionary containing response results.
        """

        h5_rsp_results = dict(rsp_results)

        spectrum = self.get_spectrum(rsp_results, 'au')

        if spectrum is not None:
            y_data = np.array(spectrum['y_data'])

            if self.property == 'absorption':
                assert_msg_critical(
                    '[a.u.]' in spectrum['y_label'],
                    f'{type(self).__name__}.write_cpp_rsp_results_to_hdf5: '
                    + 'Invalid unit in y_label')
                h5_rsp_results['sigma'] = y_data
            elif self.property == 'ecd':
                h5_rsp_results['delta-epsilon'] = y_data

        write_rsp_results_to_hdf5(fname, h5_rsp_results)

    def _get_absorption_spectrum(self, rsp_results, x_unit):
        """
        Gets absorption spectrum.

        :param rsp_results:
            The dictionary containing response results.
        :param x_unit:
            The unit of x-axis ('au', 'ev' or 'nm').

        :return:
            A dictionary containing the absorption spectrum.
        """

        assert_msg_critical(
            x_unit.lower() in ['au', 'ev', 'nm'],
            f'{type(self).__name__}.get_spectrum: x_unit should be au, ev or nm'
        )

        au2ev = hartree_in_ev()
        auxnm = 1.0 / hartree_in_inverse_nm()

        spectrum = {'x_data': [], 'y_data': []}

        if x_unit.lower() == 'au':
            spectrum['x_label'] = 'Photon energy [a.u.]'
        elif x_unit.lower() == 'ev':
            spectrum['x_label'] = 'Photon energy [eV]'
        elif x_unit.lower() == 'nm':
            spectrum['x_label'] = 'Wavelength [nm]'

        spectrum['y_label'] = 'Absorption cross-section [a.u.]'

        freqs = rsp_results['frequencies']
        rsp_funcs = rsp_results['response_functions']

        for w in freqs:
            if w == 0.0:
                continue

            if x_unit.lower() == 'au':
                spectrum['x_data'].append(w)
            elif x_unit.lower() == 'ev':
                spectrum['x_data'].append(au2ev * w)
            elif x_unit.lower() == 'nm':
                spectrum['x_data'].append(auxnm / w)

            axx = -rsp_funcs[('x', 'x', w)].imag
            ayy = -rsp_funcs[('y', 'y', w)].imag
            azz = -rsp_funcs[('z', 'z', w)].imag

            alpha_bar = (axx + ayy + azz) / 3.0
            sigma = 4.0 * math.pi * w * alpha_bar * fine_structure_constant()

            spectrum['y_data'].append(sigma)

        return spectrum

    def _get_ecd_spectrum(self, rsp_results, x_unit):
        """
        Gets circular dichroism spectrum.

        :param rsp_results:
            The dictionary containing response results.
        :param x_unit:
            The unit of x-axis ('au', 'ev' or 'nm').

        :return:
            A dictionary containing the circular dichroism spectrum.
        """

        assert_msg_critical(
            x_unit.lower() in ['au', 'ev', 'nm'],
            f'{type(self).__name__}.get_spectrum: x_unit should be au, ev or nm'
        )

        au2ev = hartree_in_ev()
        auxnm = 1.0 / hartree_in_inverse_nm()

        spectrum = {'x_data': [], 'y_data': []}

        if x_unit.lower() == 'au':
            spectrum['x_label'] = 'Photon energy [a.u.]'
        elif x_unit.lower() == 'ev':
            spectrum['x_label'] = 'Photon energy [eV]'
        elif x_unit.lower() == 'nm':
            spectrum['x_label'] = 'Wavelength [nm]'

        spectrum['y_label'] = 'Molar circular dichroism '
        spectrum['y_label'] += '[L mol$^{-1}$ cm$^{-1}$]'

        freqs = rsp_results['frequencies']
        rsp_funcs = rsp_results['response_functions']

        for w in freqs:
            if w == 0.0:
                continue

            if x_unit.lower() == 'au':
                spectrum['x_data'].append(w)
            elif x_unit.lower() == 'ev':
                spectrum['x_data'].append(au2ev * w)
            elif x_unit.lower() == 'nm':
                spectrum['x_data'].append(auxnm / w)

            Gxx = -rsp_funcs[('x', 'x', w)].imag / w
            Gyy = -rsp_funcs[('y', 'y', w)].imag / w
            Gzz = -rsp_funcs[('z', 'z', w)].imag / w

            beta = -(Gxx + Gyy + Gzz) / (3.0 * w)
            Delta_epsilon = beta * w**2 * extinction_coefficient_from_beta()

            spectrum['y_data'].append(Delta_epsilon)

        return spectrum

    def plot(self, cpp_results, x_unit='nm', plot_scatter=True):
        """
        Plots the absorption or ECD spectrum from the CPP calculation.

        :param cpp_results:
            The dictionary containing CPP results.
        :param x_unit:
            The unit of x-axis ('au', 'ev' or 'nm').
        :param plot_scatter:
            The flag for marking the computed frequencies.
        """

        assert_msg_critical(
            x_unit.lower() in ['au', 'ev', 'nm'],
            f'{type(self).__name__}.plot: x_unit should be au, ev or nm')

        assert_msg_critical('matplotlib' in sys.modules,
                            'matplotlib is required.')

        assert_msg_critical('scipy' in sys.modules, 'scipy is required.')

        cpp_spec = self.get_spectrum(cpp_results, x_unit)

        if cpp_spec is None:
            print('Nothing to plot for this complex response calculation.')
            return

        if x_unit.lower() == 'nm':
            # make sure the values in x_data are strictly increasing
            x_data = np.array(cpp_spec['x_data'][::-1])
            y_data = np.array(cpp_spec['y_data'][::-1])
        else:
            x_data = np.array(cpp_spec['x_data'])
            y_data = np.array(cpp_spec['y_data'])

        if self.property == 'absorption':
            assert_msg_critical(
                '[a.u.]' in cpp_spec['y_label'],
                f'{type(self).__name__}.plot: Invalid unit in y_label')
            # molar absorption coefficient (epsilon) for absorption
            NA = avogadro_constant()
            a_0 = bohr_in_angstrom() * 1.0e-10
            sigma_to_epsilon = a_0**2 * 10**4 * NA / (np.log(10) * 10**3)
            y_data *= sigma_to_epsilon

        spl = make_interp_spline(x_data, y_data, k=3)
        x_spl = np.linspace(x_data[0], x_data[-1], x_data.size * 10)
        y_spl = spl(x_spl)

        fig, ax = plt.subplots(figsize=(8, 5))

        if x_unit.lower() == 'nm':
            ax.set_xlabel('Wavelength [nm]')
        else:
            ax.set_xlabel(f'Excitation Energy [{x_unit.lower()}]')

        y_max = np.max(np.abs(y_data))

        if self.property == 'absorption':
            # molar absorption coefficient (epsilon) for absorption
            ax.set_ylabel(r'$\epsilon$ [L mol$^{-1}$ cm$^{-1}$]')
            ax.set_title("Absorption Spectrum")

            ax.set_ylim(0.0, y_max * 1.1)

        elif self.property == 'ecd':
            ax.set_ylabel(r'$\Delta \epsilon$ [L mol$^{-1}$ cm$^{-1}$]')
            ax.set_title("ECD Spectrum")

            ax.set_ylim(-y_max * 1.1, y_max * 1.1)

            ax.axhline(y=0,
                       marker=',',
                       color='k',
                       linestyle='-.',
                       markersize=0,
                       linewidth=0.2)

        plt.plot(x_spl, y_spl, color='black', alpha=0.8, linewidth=2.0)

        if plot_scatter:
            plt.scatter(x_data, y_data, color='darkcyan', alpha=0.9, s=15)

        plt.show()

    def _setup_trials_full_size(self,
                                vectors,
                                precond,
                                dist_b=None,
                                renormalize=True):
        """
        Computes orthonormalized trial vectors. The full-size counterpart of
        LinearSolver._setup_trials, for one subspace without a
        gerade/ungerade split.

        :param vectors:
            The vectors, keyed by (operator component, frequency).
        :param precond:
            The preconditioners, keyed by frequency.
        :param dist_b:
            The distributed subspace, None for none.
        :param renormalize:
            The flag for normalization.

        :return:
            The orthonormalized trial vectors.
        """
        dist_new_b = self._precond_trials(vectors, precond)

        if self.rank == mpi_master():
            no_trials = (dist_new_b.data.size == 0)
            # At the initial guess (no reduced space yet) the vectors are the
            # right-hand sides, and an empty set means that all of them were
            # below norm_thresh after preconditioning.
            if no_trials and dist_b is None:
                self.ostream.print_warning(
                    'All right-hand sides are zero; the response functions '
                    'vanish.')
                self.ostream.flush()
            assert_msg_critical(
                not no_trials,
                f'{type(self).__name__}: trial vectors are empty')

        if dist_new_b.data.size == 0:
            dist_new_b.data = np.zeros((dist_new_b.shape(0), 0))

        if dist_b is not None:
            # t = t - (b (b.T t))
            bT_new = dist_b.matmul_AtB_allreduce(dist_new_b)
            dist_new_proj = dist_b.matmul_AB_no_gather(bT_new)
            dist_new_b.data -= dist_new_proj.data

        if renormalize:
            has_global_rows = self.comm.allreduce(
                int(dist_new_b.data.ndim > 0 and dist_new_b.shape(0) > 0),
                op=MPI.SUM) > 0
            if has_global_rows:
                dist_new_b = self._remove_linear_dependence_full_size(
                    dist_new_b, self.lindep_thresh)

                dist_new_b = self._orthogonalize_gram_schmidt_full_size(
                    dist_new_b)

                dist_new_b = self._normalize_full_size(dist_new_b)

        # The preconditioned vectors can all be removed above when what is
        # left of them after the projection is too small, for example when the
        # residuals lie inside the reduced space. The iteration could not make
        # progress without new vectors.
        if self.rank == mpi_master():
            assert_msg_critical(
                dist_new_b.data.size > 0,
                f'{type(self).__name__}: No new trial vectors can be added to '
                'the reduced space. The remaining equations cannot be '
                'converged.')

        return dist_new_b

    @staticmethod
    def lrmat2vec(mat, nocc, norb):
        """
        Converts matrices to vectors.

        :param mat:
            The matrices.
        :param nocc:
            Number of occupied orbitals.
        :param norb:
            Number of orbitals.

        :return:
            The vectors.
        """

        # Overrides LinearSolver.lrmat2vec with the excitation part only, so
        # that get_complex_prop_grad gives the TDA right-hand sides.

        # TODO: Should be changed at some point to still call linearsolver.py
        # function

        nvir = norb - nocc

        n_ov = nocc * nvir
        vec = np.zeros(n_ov, dtype=mat.dtype)
        # excitation only
        vec[:n_ov] = mat[:nocc, nocc:].reshape(n_ov)

        return vec

    def _print_results(self, rsp_results, ostream=None):
        """
        Prints response results to output stream.

        :param rsp_results:
            The dictionary containing response results.
        :param ostream:
            The output stream.
        """

        self._print_response_functions(rsp_results, ostream)

        if self.property == 'absorption':
            self._print_absorption_results(rsp_results, ostream)

        elif self.property == 'ecd':
            self._print_ecd_results(rsp_results, ostream)

    def _print_response_functions(self, rsp_results, ostream=None):
        """
        Prints response functions to output stream.

        :param rsp_results:
            The dictionary containing response results.
        :param ostream:
            The output stream.
        """

        if ostream is None:
            ostream = self.ostream

        width = 92

        freqs = rsp_results['frequencies']
        rsp_funcs = rsp_results['response_functions']

        title = 'Response Functions at Given Frequencies'
        ostream.print_header(title.ljust(width))
        ostream.print_header(('=' * len(title)).ljust(width))
        ostream.print_blank()

        operator_to_name = {
            'dipole': 'Dipole',
            'electric dipole': 'Dipole',
            'electric_dipole': 'Dipole',
            'quadrupole': 'Quadru',
            'electric quadrupole': 'Quadru',
            'electric_quadrupole': 'Quadru',
            'linear_momentum': 'LinMom',
            'linear momentum': 'LinMom',
            'angular_momentum': 'AngMom',
            'angular momentum': 'AngMom',
            'magnetic dipole': 'MagDip',
            'magnetic_dipole': 'MagDip',
        }
        a_name = operator_to_name[self.a_operator]
        b_name = operator_to_name[self.b_operator]

        for w in freqs:
            title = '{:<7s} {:<7s} {:>10s} {:>15s} {:>16s}'.format(
                a_name, b_name, 'Frequency', 'Real', 'Imaginary')
            ostream.print_header(title.ljust(width))
            ostream.print_header(('-' * len(title)).ljust(width))

            for a in self.a_components:
                for b in self.b_components:
                    rsp_func_val = rsp_funcs[(a, b, w)]
                    ops_label = '<<{:>3s}  ;  {:<3s}>> {:10.4f}'.format(
                        a.lower(), b.lower(), w)
                    output = '{:<15s} {:15.8f} {:15.8f}j'.format(
                        ops_label, rsp_func_val.real, rsp_func_val.imag)
                    ostream.print_header(output.ljust(width))
            ostream.print_blank()
        ostream.flush()

    def _print_absorption_results(self, rsp_results, ostream=None):
        """
        Prints absorption results to output stream.

        :param rsp_results:
            The dictionary containing response results.
        :param ostream:
            The output stream.
        """

        if ostream is None:
            ostream = self.ostream

        width = 92

        spectrum = self.get_spectrum(rsp_results, 'au')

        title = 'Linear Absorption Cross-Section'
        ostream.print_header(title.ljust(width))
        ostream.print_header(('=' * len(title)).ljust(width))
        ostream.print_blank()

        freqs = rsp_results['frequencies']

        if len(freqs) == 1 and freqs[0] == 0.0:
            text = '*** No linear absorption spectrum at zero frequency.'
            ostream.print_header(text.ljust(width))
            ostream.print_blank()
            return

        title = 'Reference: '
        title += 'J. Kauczor and P. Norman, '
        title += 'J. Chem. Theory Comput. 2014, 10, 2449-2455.'
        ostream.print_header(title.ljust(width))
        ostream.print_blank()

        assert_msg_critical(
            '[a.u.]' in spectrum['x_label'],
            f'{type(self).__name__}._print_absorption_results: Invalid unit in x_label'
        )
        assert_msg_critical(
            '[a.u.]' in spectrum['y_label'],
            f'{type(self).__name__}._print_absorption_results: Invalid unit in y_label'
        )

        title = '{:<20s}{:<20s}{:>15s}'.format('Frequency[a.u.]',
                                               'Frequency[eV]',
                                               'sigma(w)[a.u.]')
        ostream.print_header(title.ljust(width))
        ostream.print_header(('-' * len(title)).ljust(width))

        for w, sigma in zip(spectrum['x_data'], spectrum['y_data']):
            output = '{:<20.4f}{:<20.5f}{:>13.8f}'.format(
                w, w * hartree_in_ev(), sigma)
            ostream.print_header(output.ljust(width))

        ostream.print_blank()
        ostream.flush()

    def _print_ecd_results(self, rsp_results, ostream=None):
        """
        Prints ECD results to output stream.

        :param rsp_results:
            The dictionary containing response results.
        :param ostream:
            The output stream.
        """

        if ostream is None:
            ostream = self.ostream

        width = 92

        spectrum = self.get_spectrum(rsp_results, 'au')

        title = 'Circular Dichroism Spectrum'
        ostream.print_header(title.ljust(width))
        ostream.print_header(('=' * len(title)).ljust(width))
        ostream.print_blank()

        freqs = rsp_results['frequencies']

        if len(freqs) == 1 and freqs[0] == 0.0:
            text = '*** No circular dichroism spectrum at zero frequency.'
            ostream.print_header(text.ljust(width))
            ostream.print_blank()
            return

        title = 'Reference: '
        title += 'A. Jiemchooroj and P. Norman, '
        title += 'J. Chem. Phys. 126, 134102 (2007).'
        ostream.print_header(title.ljust(width))
        ostream.print_blank()

        assert_msg_critical(
            '[a.u.]' in spectrum['x_label'],
            f'{type(self).__name__}._print_ecd_results: Invalid unit in x_label'
        )
        assert_msg_critical(
            r'[L mol$^{-1}$ cm$^{-1}$]' in spectrum['y_label'],
            f'{type(self).__name__}._print_ecd_results: Invalid unit in y_label'
        )

        title = '{:<20s}{:<20s}{:>28s}'.format('Frequency[a.u.]',
                                               'Frequency[eV]',
                                               'Delta_epsilon[L mol^-1 cm^-1]')
        ostream.print_header(title.ljust(width))
        ostream.print_header(('-' * len(title)).ljust(width))

        for w, Delta_epsilon in zip(spectrum['x_data'], spectrum['y_data']):
            output = '{:<20.4f}{:<20.5f}{:>18.8f}'.format(
                w, w * hartree_in_ev(), Delta_epsilon)
            ostream.print_header(output.ljust(width))

        ostream.print_blank()
        ostream.flush()

    def _write_checkpoint(self, molecule, basis, dft_dict, pe_dict, labels):
        """
        Writes checkpoint file with the trial, sigma and (with nonlinear)
        Fock vectors, which have no ungerade part in TDA.

        :param molecule:
            The molecule.
        :param basis:
            The basis set.
        :param dft_dict:
            The dictionary containing DFT information.
        :param pe_dict:
            The dictionary containing PE information.
        :param labels:
            The list of labels.
        """

        if self.checkpoint_file is None and self.filename is None:
            return

        if self.checkpoint_file is None and self.filename is not None:
            self.checkpoint_file = f'{self.filename}_rsp.h5'

        t0 = tm.time()

        if self.rank == mpi_master():
            # No ostream: the arrays are added below, and the line about the
            # file is printed after them.
            success = write_rsp_hdf5(self.checkpoint_file, [], [], molecule,
                                     basis, dft_dict, pe_dict, None)
        else:
            success = False
        success = self.comm.bcast(success, root=mpi_master())

        if success:
            self._write_settings_to_checkpoint(self.checkpoint_file)

            if self.nonlinear:
                dist_arrays = [
                    self._dist_bger, self._dist_e2bger, self._dist_fock_ger
                ]
            else:
                dist_arrays = [self._dist_bger, self._dist_e2bger]

            for dist_array, label in zip(dist_arrays, labels):
                dist_array.append_to_hdf5_file(self.checkpoint_file, label)

            self.ostream.print_info(
                f'Checkpoint written to file: {self.checkpoint_file} ' +
                f'(took {tm.time() - t0:.2f} sec).')
            self.ostream.print_blank()

    def _read_checkpoint(self, rsp_vector_labels):
        """
        Reads distributed arrays from checkpoint file (trial, sigma and, with
        nonlinear, Fock vectors; no ungerade part in TDA).

        :param rsp_vector_labels:
            The list of labels of vectors.
        """

        dist_arrays = [
            DistributedArray.read_from_hdf5_file(self.checkpoint_file, label,
                                                 self.comm)
            for label in rsp_vector_labels
        ]

        if self.nonlinear:
            (self._dist_bger, self._dist_e2bger,
             self._dist_fock_ger) = dist_arrays
        else:
            (self._dist_bger, self._dist_e2bger) = dist_arrays

        checkpoint_text = 'Restarting from checkpoint file: '
        checkpoint_text += self.checkpoint_file
        self.ostream.print_info(checkpoint_text)
        self.ostream.print_blank()

    def get_cpp_property_densities(self,
                                   molecule,
                                   basis,
                                   scf_results,
                                   cpp_results,
                                   w,
                                   normalize_densities=True):
        """
        Gets CPP property densities.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The SCF results dictionary.
        :param cpp_results:
            The CPP results dictionary.
        :param w:
            The given frequency.
        :param normalize_densities:
            The flag for dividing both densities by |Tr(D S)| of the
            detachment density D.

        :return:
            A dictionary containing property densities at given frequency.
        """

        assert_msg_critical(self.property in ['absorption', 'ecd'],
                            'get_cpp_property_densities: Invalid CPP property')

        assert_msg_critical(
            ('x', w) in cpp_results['solutions'] and
            ('y', w) in cpp_results['solutions'] and
            ('z', w) in cpp_results['solutions'],
            'get_cpp_property_densities: Could not find frequency ' +
            f'{w} in CPP results')

        # solution vectors
        cpp_solution_vector_x = self.get_full_solution_vector(
            cpp_results['solutions'][('x', w)])
        cpp_solution_vector_y = self.get_full_solution_vector(
            cpp_results['solutions'][('y', w)])
        cpp_solution_vector_z = self.get_full_solution_vector(
            cpp_results['solutions'][('z', w)])

        # property gradient for a operator
        a_prop_grad = self.get_complex_prop_grad(self.a_operator,
                                                 self.a_components, molecule,
                                                 basis, scf_results)

        if self.rank == mpi_master():
            nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            norb = scf_results['E_alpha'].shape[0]
            nvir = norb - nocc

            mo_occ = scf_results['C_alpha'][:, :nocc].copy()
            mo_vir = scf_results['C_alpha'][:, nocc:].copy()

            if self.property == 'absorption':
                # vector representation of absorption cross-section
                vec = (a_prop_grad[0] * cpp_solution_vector_x +
                       a_prop_grad[1] * cpp_solution_vector_y +
                       a_prop_grad[2] * cpp_solution_vector_z).imag / 3.0
                vec *= 4.0 * np.pi * w * fine_structure_constant()
            elif self.property == 'ecd':
                # vector representation of Delta epsilon
                vec = (a_prop_grad[0] * cpp_solution_vector_x / w +
                       a_prop_grad[1] * cpp_solution_vector_y / w +
                       a_prop_grad[2] * cpp_solution_vector_z / w).imag
                vec /= (3.0 * w)
                vec *= w**2 * extinction_coefficient_from_beta()

            # excitation
            t_mat_ov = vec.reshape(nocc, nvir)

            prop_diag_D = np.sum(t_mat_ov, axis=1)
            prop_diag_A = np.sum(t_mat_ov, axis=0)

            prop_dens_D = -np.linalg.multi_dot(
                [mo_occ, np.diag(prop_diag_D), mo_occ.T])
            prop_dens_A = np.linalg.multi_dot(
                [mo_vir, np.diag(prop_diag_A), mo_vir.T])

            if normalize_densities:
                abs_sum_val = abs(np.sum(prop_dens_D * scf_results['S']))
                prop_dens_D /= abs_sum_val
                prop_dens_A /= abs_sum_val

            return {
                'property_density_detachment': prop_dens_D,
                'property_density_attachment': prop_dens_A,
            }
        else:
            return None
