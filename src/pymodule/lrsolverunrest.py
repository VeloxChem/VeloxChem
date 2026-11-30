#
#                                   VELOXCHEM
#              ----------------------------------------------------
#                          An Electronic Structure Code
#
#  SPDX-License-Identifier: BSD-3-Clause
#
#  Copyright 2018-2025 VeloxChem developers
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

import numpy as np
import time as tm

from .veloxchemlib import mpi_master
from .profiler import Profiler
from .distributedarray import DistributedArray
from .lrsolverbase import LinearResponseSolverBase
from .sanitychecks import (molecule_sanity_check, scf_results_sanity_check,
                           dft_and_ri_sanity_check, pe_sanity_check,
                           solvation_model_sanity_check, gostshyp_sanity_check,
                           environment_compatibility_sanity_check)
from .errorhandler import assert_msg_critical
from .mathutils import safe_solve
from .checkpoint import check_rsp_hdf5
from .resultsio import (clear_group_in_hdf5, write_rsp_full_solution_to_hdf5,
                        write_rsp_results_to_hdf5)


class LinearResponseUnrestrictedSolver(LinearResponseSolverBase):
    """
    Implements linear response solver for an unrestricted reference.

    # vlxtag: UHF, Polarizability, LR
    # vlxtag: UKS, Polarizability, LR

    :param comm:
        The MPI communicator.
    :param ostream:
        The output stream.

    Instance variables
        - a_operator: The A operator.
        - a_components: Cartesian components of the A operator.
        - b_operator: The B operator.
        - b_components: Cartesian components of the B operator.
        - frequencies: The frequencies.
        - property: The linear response property (polarizability), None for
          none; set_lr_property sets the operators from it.
    """

    def compute(self, molecule, basis, scf_results, v_grad=None):
        """
        Performs linear response calculation for a molecule and a basis set.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param v_grad:
            Not supported for an unrestricted reference; None computes the
            right-hand sides for the B operator.

        :return:
            On the master rank, a dictionary of the operators, components,
            frequencies, response functions and solutions; on the other ranks,
            the solutions only. An empty dictionary if not converged.
        """

        if self.norm_thresh is None:
            self.norm_thresh = self.conv_thresh * 1.0e-6
        if self.lindep_thresh is None:
            self.lindep_thresh = self.conv_thresh * 1.0e-2

        self._dist_bger = None
        self._dist_bung = None
        self._dist_e2bger = None
        self._dist_e2bung = None

        self.has_external_rhs = False

        # make sure that lr_property is properly set
        if self.property is not None:
            self.set_lr_property(self.property)

        # check molecule
        molecule_sanity_check(molecule)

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
            self._print_header('Linear Response Solver',
                               n_freqs=len(self.frequencies))

        self.start_time = tm.time()

        if self.rank == mpi_master():
            orb_ene_a = scf_results['E_alpha']
            orb_ene_b = scf_results['E_beta']
        else:
            orb_ene_a = None
            orb_ene_b = None

        orb_ene_a = self.comm.bcast(orb_ene_a, root=mpi_master())
        orb_ene_b = self.comm.bcast(orb_ene_b, root=mpi_master())

        norb = orb_ene_a.shape[0]

        nocc_a = molecule.number_of_alpha_occupied_orbitals(basis)
        nocc_b = molecule.number_of_beta_occupied_orbitals(basis)

        self._check_mpi_oversubscription(
            self._get_excitation_space_dimension_unrestricted(
                nocc_a, nocc_b, norb), 'response space')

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
            self.has_external_rhs = (v_grad is not None)
        self.has_external_rhs = self.comm.bcast(self.has_external_rhs,
                                                root=mpi_master())

        # an external right-hand side is not supported here
        assert_msg_critical(
            not self.has_external_rhs,
            f'{type(self).__name__}: ' + 'not implemented for external rhs')

        sqrt_2 = np.sqrt(2.0)

        if not self.has_external_rhs:
            b_grad_alpha = self.get_prop_grad(self.b_operator,
                                              self.b_components,
                                              molecule,
                                              basis,
                                              scf_results,
                                              spin='alpha')
            b_grad_beta = self.get_prop_grad(self.b_operator,
                                             self.b_components,
                                             molecule,
                                             basis,
                                             scf_results,
                                             spin='beta')

            # get_prop_grad includes the factor sqrt(2) of a restricted
            # reference; one spin has none
            b_grad_alpha /= sqrt_2
            b_grad_beta /= sqrt_2

            if self.rank == mpi_master():
                v_grad = {
                    (op, w): (va, vb) for op, va, vb in zip(
                        self.b_components, b_grad_alpha, b_grad_beta)
                    for w in self.frequencies
                }

        # operators, frequencies and preconditioners
        if self.rank == mpi_master():
            op_freq_keys = list(v_grad.keys())
        else:
            op_freq_keys = None
        op_freq_keys = self.comm.bcast(op_freq_keys, root=mpi_master())

        self.frequencies = []
        for (op, w) in op_freq_keys:
            if w not in self.frequencies:
                self.frequencies.append(w)

        precond = {
            w: self._get_precond((orb_ene_a, orb_ene_b), (nocc_a, nocc_b), norb,
                                 w) for w in self.frequencies
        }

        # distribute the right-hand side
        # dist_grad will also serve as initial guess

        dist_grad = {}
        for key in op_freq_keys:
            if self.rank == mpi_master():
                gradger_a, gradung_a = self._decomp_grad(v_grad[key][0])
                gradger_b, gradung_b = self._decomp_grad(v_grad[key][1])

                grad_mat_a = np.hstack((
                    gradger_a.reshape(-1, 1),
                    gradung_a.reshape(-1, 1),
                ))
                grad_mat_b = np.hstack((
                    gradger_b.reshape(-1, 1),
                    gradung_b.reshape(-1, 1),
                ))

                # put alpha and beta together
                grad_mat = np.vstack((grad_mat_a, grad_mat_b))
            else:
                grad_mat = None
            dist_grad[key] = DistributedArray(grad_mat, self.comm)

        rsp_vector_labels = [
            'LR_bger_half_size',
            'LR_bung_half_size',
            'LR_e2bger_half_size',
            'LR_e2bung_half_size',
        ]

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

            checkpoint_frequencies = self._read_frequencies_from_checkpoint()

            # A restart with additional frequencies is handled only without
            # nonlinear and without an external right-hand side.

            # print warning if frequencies is not present in the restart file
            if checkpoint_frequencies is None and not (self.nonlinear or
                                                       self.has_external_rhs):
                self.ostream.print_warning(
                    'Could not find the frequencies key in the checkpoint file.'
                )
                self.ostream.print_blank()
                self.ostream.print_info(
                    'Assuming that frequencies is not changed before and after '
                    + 'the restart.')
                self.ostream.print_blank()
                self.ostream.flush()

            # generate necessary initial guesses if more frequencies are requested
            # in a restart calculation
            elif not (self.nonlinear or self.has_external_rhs):
                extra_freqs = []
                for w in self.frequencies:
                    if w not in checkpoint_frequencies:
                        extra_freqs.append(w)

                if extra_freqs:
                    self.ostream.print_info(
                        f'Generating initial guesses for {len(extra_freqs)} ' +
                        'more frequencies...')
                    self.ostream.print_blank()

                    if self.rank == mpi_master():
                        extra_v_grad = {
                            (op, w): (va, vb) for op, va, vb in zip(
                                self.b_components, b_grad_alpha, b_grad_beta)
                            for w in extra_freqs
                        }
                        extra_op_freq_keys = list(extra_v_grad.keys())
                    else:
                        extra_op_freq_keys = None
                    extra_op_freq_keys = self.comm.bcast(extra_op_freq_keys,
                                                         root=mpi_master())

                    extra_precond = {
                        w: self._get_precond((orb_ene_a, orb_ene_b),
                                             (nocc_a, nocc_b), norb,
                                             w) for w in extra_freqs
                    }

                    extra_dist_grad = {}
                    for key in extra_op_freq_keys:
                        if self.rank == mpi_master():
                            gradger_a, gradung_a = self._decomp_grad(
                                extra_v_grad[key][0])
                            gradger_b, gradung_b = self._decomp_grad(
                                extra_v_grad[key][1])

                            grad_mat_a = np.hstack((
                                gradger_a.reshape(-1, 1),
                                gradung_a.reshape(-1, 1),
                            ))
                            grad_mat_b = np.hstack((
                                gradger_b.reshape(-1, 1),
                                gradung_b.reshape(-1, 1),
                            ))

                            # put alpha and beta together
                            grad_mat = np.vstack((grad_mat_a, grad_mat_b))
                        else:
                            grad_mat = None
                        extra_dist_grad[key] = DistributedArray(
                            grad_mat, self.comm)

                    dist_grad.update(extra_dist_grad)

                    # projected onto the complement of the subspace restored
                    # from the checkpoint; nothing may be left when it already
                    # contains the guesses
                    bger, bung = self._setup_trials(extra_dist_grad,
                                                    extra_precond,
                                                    self._dist_bger,
                                                    self._dist_bung,
                                                    allow_empty=True)

                    if self._get_num_trial_vectors(bger, bung) > 0:
                        profiler.set_timing_key('Preparation')

                        self._e2n_half_size(bger,
                                            bung,
                                            molecule,
                                            basis,
                                            scf_results,
                                            eri_dict,
                                            dft_dict,
                                            pe_dict,
                                            profiler,
                                            method_type='unrestricted')

        # generate initial guess from scratch
        else:
            bger, bung = self._setup_trials(dist_grad, precond)

            profiler.set_timing_key('Preparation')

            self._e2n_half_size(bger,
                                bung,
                                molecule,
                                basis,
                                scf_results,
                                eri_dict,
                                dft_dict,
                                pe_dict,
                                profiler,
                                method_type='unrestricted')

        profiler.check_memory_usage('Initial guess')

        solutions = {}
        residuals = {}
        relative_residual_norm = {}

        iter_per_trial_in_hours = None

        # start iterations
        for iteration in range(self.max_iter):

            iter_start_time = tm.time()

            profiler.set_timing_key(f'Iteration {iteration + 1}')

            profiler.start_timer('ReducedSpace')

            n_ger = self._dist_bger.shape(1)
            n_ung = self._dist_bung.shape(1)

            e2gg = self._dist_bger.matmul_AtB(self._dist_e2bger)
            e2uu = self._dist_bung.matmul_AtB(self._dist_e2bung)
            s2ug = self._dist_bung.matmul_AtB(self._dist_bger)

            xvs = []
            self._cur_iter = iteration

            for op, freq in op_freq_keys:
                if (iteration > 0 and
                        relative_residual_norm[(op, freq)] < self.conv_thresh):
                    continue

                gradger = dist_grad[(op, freq)].get_column(0)
                gradung = dist_grad[(op, freq)].get_column(1)

                g_ger = self._dist_bger.matmul_AtB(gradger)
                g_ung = self._dist_bung.matmul_AtB(gradung)

                if self.rank == mpi_master():
                    mat = np.zeros((n_ger + n_ung, n_ger + n_ung))
                    mat[:n_ger, :n_ger] = e2gg[:, :]
                    mat[:n_ger, n_ger:] = -freq * s2ug.T[:, :]
                    mat[n_ger:, :n_ger] = -freq * s2ug[:, :]
                    mat[n_ger:, n_ger:] = e2uu[:, :]

                    g = np.zeros(n_ger + n_ung)
                    g[:n_ger] = g_ger[:]
                    g[n_ger:] = g_ung[:]

                    c = safe_solve(mat, g)
                else:
                    c = None
                c = self.comm.bcast(c, root=mpi_master())

                c_ger = c[:n_ger]
                c_ung = c[n_ger:]

                x_ger = self._dist_bger.matmul_AB_no_gather(c_ger)
                x_ung = self._dist_bung.matmul_AB_no_gather(c_ung)

                e2x_ger = self._dist_e2bger.matmul_AB_no_gather(c_ger)
                e2x_ung = self._dist_e2bung.matmul_AB_no_gather(c_ung)

                s2x_ger = x_ger.data
                s2x_ung = x_ung.data

                r_ger = e2x_ger.data - freq * s2x_ung - gradger.data
                r_ung = e2x_ung.data - freq * s2x_ger - gradung.data

                r_data = np.hstack((
                    r_ger.reshape(-1, 1),
                    r_ung.reshape(-1, 1),
                ))

                r = DistributedArray(r_data, self.comm, distribute=False)

                x_data = np.hstack((
                    x_ger.data.reshape(-1, 1),
                    x_ung.data.reshape(-1, 1),
                ))

                x = DistributedArray(x_data, self.comm, distribute=False)

                x_full = self.get_full_solution_vector(x)

                if self.rank == mpi_master():
                    n_ov_a = nocc_a * (norb - nocc_a)
                    n_ov_b = nocc_b * (norb - nocc_b)

                    x_full_a = np.hstack((
                        x_full[:n_ov_a],
                        x_full[n_ov_a + n_ov_b:n_ov_a + n_ov_b + n_ov_a],
                    ))
                    x_full_b = np.hstack((
                        x_full[n_ov_a:n_ov_a + n_ov_b],
                        x_full[n_ov_a + n_ov_b + n_ov_a:],
                    ))

                    xv = (np.dot(x_full_a, v_grad[(op, freq)][0]) +
                          np.dot(x_full_b, v_grad[(op, freq)][1]))
                    xvs.append((op, freq, xv))

                r_norms_2 = r.squared_norm(axis=0)
                x_norms_2 = x.squared_norm(axis=0)

                rn = np.sqrt(np.sum(r_norms_2))
                xn = np.sqrt(np.sum(x_norms_2))

                if xn != 0:
                    relative_residual_norm[(op, freq)] = 2.0 * rn / xn
                else:
                    relative_residual_norm[(op, freq)] = 2.0 * rn

                if relative_residual_norm[(op, freq)] < self.conv_thresh:
                    solutions[(op, freq)] = x
                else:
                    residuals[(op, freq)] = r

            # write to output
            if self.rank == mpi_master():
                self.ostream.print_info(
                    '{:d} gerade trial vectors in reduced space'.format(n_ger))
                self.ostream.print_info(
                    '{:d} ungerade trial vectors in reduced space'.format(
                        n_ung))
                self.ostream.print_blank()

                if self.print_level > 1:
                    profiler.print_memory_subspace(
                        {
                            'dist_bger': self._dist_bger,
                            'dist_bung': self._dist_bung,
                            'dist_e2bger': self._dist_e2bger,
                            'dist_e2bung': self._dist_e2bung,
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

            # update trial vectors
            new_trials_ger, new_trials_ung = self._setup_trials(
                residuals, precond, self._dist_bger, self._dist_bung)

            residuals.clear()

            profiler.stop_timer('Orthonorm.')

            n_new_trials = self._get_num_trial_vectors(new_trials_ger,
                                                       new_trials_ung)

            if iter_per_trial_in_hours is not None:
                next_iter_in_hours = iter_per_trial_in_hours * n_new_trials
                if self._need_graceful_exit(next_iter_in_hours):
                    self._graceful_exit(molecule, basis, dft_dict, pe_dict,
                                        rsp_vector_labels)

            if self.force_checkpoint:
                self._write_checkpoint(molecule, basis, dft_dict, pe_dict,
                                       rsp_vector_labels)
                self._add_frequencies_to_checkpoint()

            self._e2n_half_size(new_trials_ger,
                                new_trials_ung,
                                molecule,
                                basis,
                                scf_results,
                                eri_dict,
                                dft_dict,
                                pe_dict,
                                profiler,
                                method_type='unrestricted')

            iter_in_hours = (tm.time() - iter_start_time) / 3600
            iter_per_trial_in_hours = iter_in_hours / n_new_trials

            profiler.check_memory_usage(
                'Iteration {:d} sigma build'.format(iteration + 1))

        self._write_checkpoint(molecule, basis, dft_dict, pe_dict,
                               rsp_vector_labels)
        self._add_frequencies_to_checkpoint()

        # converged?
        if self.rank == mpi_master():
            self._print_convergence('Linear response')

        profiler.print_timing(self.ostream)
        profiler.print_profiling_summary(self.ostream)

        profiler.check_memory_usage('End of LR solver')
        profiler.print_memory_usage(self.ostream)
        self._print_ri_memory_check()

        self._dist_bger = None
        self._dist_bung = None
        self._dist_e2bger = None
        self._dist_e2bung = None

        self._release_freed_memory()

        # calculate response functions
        if not self.has_external_rhs:
            a_grad_alpha = self.get_prop_grad(self.a_operator,
                                              self.a_components,
                                              molecule,
                                              basis,
                                              scf_results,
                                              spin='alpha')
            a_grad_beta = self.get_prop_grad(self.a_operator,
                                             self.a_components,
                                             molecule,
                                             basis,
                                             scf_results,
                                             spin='beta')

            # get_prop_grad includes the factor sqrt(2) of a restricted
            # reference; one spin has none
            a_grad_alpha /= sqrt_2
            a_grad_beta /= sqrt_2

            if self.is_converged:
                if self.rank == mpi_master():
                    v_op_a = {
                        op: (va, vb) for op, va, vb in zip(
                            self.a_components, a_grad_alpha, a_grad_beta)
                    }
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
                        n_ov_a = nocc_a * (norb - nocc_a)
                        n_ov_b = nocc_b * (norb - nocc_b)

                        x_alpha = np.hstack((
                            x[:n_ov_a],
                            x[n_ov_a + n_ov_b:n_ov_a + n_ov_b + n_ov_a],
                        ))
                        x_beta = np.hstack((
                            x[n_ov_a:n_ov_a + n_ov_b],
                            x[n_ov_a + n_ov_b + n_ov_a:],
                        ))

                        for aop in self.a_components:
                            rsp_funcs[(aop, bop, w)] = (
                                -1.0) * (np.dot(v_op_a[aop][0], x_alpha) +
                                         np.dot(v_op_a[aop][1], x_beta))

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
                        'frequencies': np.array(self.frequencies),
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
                    ret_dict.update({'rsp_type': 'lr'})

                    self._print_results(rsp_funcs, self.ostream)

                    if final_h5_fname is not None:
                        h5_ret_dict = {
                            key: value
                            for key, value in ret_dict.items()
                            if key != 'solutions'
                        }
                        write_rsp_results_to_hdf5(final_h5_fname, h5_ret_dict)

                    return ret_dict
                else:
                    # non-master rank
                    return {'solutions': solutions}
            else:
                # not converged
                return {}

        else:
            # has_external_rhs
            if self.is_converged:
                return {'solutions': solutions}
            else:
                return {}

    def _get_precond(self, orb_ene, nocc, norb, w):
        """
        Constructs the preconditioners.

        :param orb_ene:
            The alpha and beta orbital energies.
        :param nocc:
            The numbers of alpha and beta occupied orbitals.
        :param norb:
            The number of orbitals.
        :param w:
            The frequency.

        :return:
            The distributed preconditioners.
        """

        orb_ene_a, orb_ene_b = orb_ene
        nocc_a, nocc_b = nocc

        # spawning needed components

        ediag_a, sdiag_a = self.construct_ediag_sdiag_half(
            orb_ene_a, nocc_a, norb)
        ediag_b, sdiag_b = self.construct_ediag_sdiag_half(
            orb_ene_b, nocc_b, norb)

        ediag_a_sq = ediag_a**2
        sdiag_a_sq = sdiag_a**2

        ediag_b_sq = ediag_b**2
        sdiag_b_sq = sdiag_b**2

        w_sq = w**2

        # constructing matrix block diagonals

        pa_alpha_diag = ediag_a / (ediag_a_sq - w_sq * sdiag_a_sq)
        pb_alpha_diag = (w * sdiag_a) / (ediag_a_sq - w_sq * sdiag_a_sq)

        pa_beta_diag = ediag_b / (ediag_b_sq - w_sq * sdiag_b_sq)
        pb_beta_diag = (w * sdiag_b) / (ediag_b_sq - w_sq * sdiag_b_sq)

        p_mat_alpha = np.hstack((
            pa_alpha_diag.reshape(-1, 1),
            pb_alpha_diag.reshape(-1, 1),
        ))
        p_mat_beta = np.hstack((
            pa_beta_diag.reshape(-1, 1),
            pb_beta_diag.reshape(-1, 1),
        ))

        # put alpha and beta together
        p_mat = np.vstack((p_mat_alpha, p_mat_beta))

        return DistributedArray(p_mat, self.comm)
