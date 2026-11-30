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

from .oneeints import compute_electric_dipole_integrals
from .veloxchemlib import mpi_master, rotatory_strength_in_cgs
from .veloxchemlib import denmat
from .aodensitymatrix import AODensityMatrix
from .profiler import Profiler
from .distributedarray import DistributedArray
from .lreigensolverbase import LinearResponseEigenSolverBase
from .molecularorbitals import MolecularOrbitals
from .visualizationdriver import VisualizationDriver
from .cubicgrid import CubicGrid
from .sanitychecks import (molecule_sanity_check, scf_results_sanity_check,
                           dft_and_ri_sanity_check, pe_sanity_check,
                           solvation_model_sanity_check, gostshyp_sanity_check,
                           environment_compatibility_sanity_check)
from .errorhandler import assert_msg_critical
from .mathutils import screened_eigh, symmetric_matrix_function
from .checkpoint import check_rsp_hdf5
from .resultsio import (write_rsp_results_to_hdf5,
                        write_detach_attach_to_hdf5, clear_group_in_hdf5,
                        write_rsp_full_solution_to_hdf5)


class LinearResponseEigenSolver(LinearResponseEigenSolverBase):
    """
    Implements linear response eigensolver.

    # vlxtag: RHF, Absorption, ECD, TDHF
    # vlxtag: RKS, Absorption, ECD, TDDFT

    :param comm:
        The MPI communicator.
    :param ostream:
        The output stream.

    Instance variables
        - restricted_subspace: The flag for the restricted subspace
          approximation.
        - num_valence_orbitals: The number of valence orbitals involved in
          the restricted subspace.
        - num_virtual_orbitals: The number of virtual orbitals involved in
          the restricted subspace.
        - detach_attach_charges: The flag for printing detachment/attachment
          charges on atoms.

        The other instance variables are those of
        LinearResponseEigenSolverBase.
    """

    def __init__(self, comm=None, ostream=None):
        """
        Initializes linear response eigensolver to default setup.
        """

        super().__init__(comm, ostream)

        self.restricted_subspace = False
        self.num_virtual_orbitals = 0
        self.num_valence_orbitals = 0
        self.detach_attach_charges = False

        self._input_keywords['response'].update({
            'restricted_subspace':
                ('bool', 'restricted subspace approximation'),
            'num_valence_orbitals':
                ('int', 'number of involved valence orbitals'),
            'num_virtual_orbitals':
                ('int', 'number of involved virtual orbitals'),
            'detach_attach_charges':
                ('bool', 'print detachment/attachment charges on atoms'),
        })

    def compute(self, molecule, basis, scf_results):
        """
        Performs linear response calculation for a molecule and a basis set.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.

        :return:
            On the master rank, a dictionary containing eigenvalues,
            eigenvectors, transition dipole moments, oscillator strengths and
            rotatory strengths; on the other ranks, the eigenvalues and
            eigenvectors. With nonlinear, the eigenvalues, eigenvectors, Fock
            matrices, oscillator strengths, excitation details and electric
            transition dipoles on every rank. An empty dictionary if not
            converged.
        """

        if self.norm_thresh is None:
            self.norm_thresh = self.conv_thresh * 1.0e-6
        if self.lindep_thresh is None:
            self.lindep_thresh = self.conv_thresh * 1.0e-2

        self._dist_bger = None
        self._dist_bung = None
        self._dist_e2bger = None
        self._dist_e2bung = None

        self._dist_fock_ger = None
        self._dist_fock_ung = None

        self._reference_instability = None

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
            self._print_header('Linear Response EigenSolver',
                               nstates=self.nstates)

        self.start_time = tm.time()
        if self.rank == mpi_master():
            orb_ene = scf_results['E_alpha']
        else:
            orb_ene = None
        orb_ene = self.comm.bcast(orb_ene, root=mpi_master())
        norb = orb_ene.shape[0]
        nocc = molecule.number_of_alpha_occupied_orbitals(basis)

        # check number of excited states, core excitation, restricted subspace
        assert_msg_critical(self.nstates <= nocc * (norb - nocc),
                            f'{type(self).__name__}: too many excited states')

        if self.core_excitation:
            assert_msg_critical(
                self.num_core_orbitals > 0,
                f'{type(self).__name__}: num_core_orbitals not set or invalid')
            assert_msg_critical(
                self.num_core_orbitals < nocc,
                f'{type(self).__name__}: num_core_orbitals too large')

        elif getattr(self, 'restricted_subspace', False):
            assert_msg_critical(
                self.nstates
                <= ((self.num_core_orbitals + self.num_valence_orbitals) *
                    (self.num_virtual_orbitals)),
                f'{type(self).__name__}: too many excited states')

        self._check_mpi_oversubscription(
            self._get_excitation_space_dimension_restricted(nocc, norb),
            'excitation space')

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

        if self.nonlinear:
            rsp_vector_labels = [
                'LR_eigen_bger_half_size',
                'LR_eigen_bung_half_size',
                'LR_eigen_e2bger_half_size',
                'LR_eigen_e2bung_half_size',
                'LR_eigen_fock_ger',
                'LR_eigen_fock_ung',
            ]
        else:
            rsp_vector_labels = [
                'LR_eigen_bger_half_size',
                'LR_eigen_bung_half_size',
                'LR_eigen_e2bger_half_size',
                'LR_eigen_e2bung_half_size',
            ]

        # check validity of restart file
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

            checkpoint_nstates = self._read_nstates_from_checkpoint()

            # A restart with additional states is handled only without
            # nonlinear.

            # print warning if nstates is not present in the restart file
            if checkpoint_nstates is None and not self.nonlinear:
                self.ostream.print_warning(
                    'Could not find the nstates key in the checkpoint file.')
                self.ostream.print_blank()
                self.ostream.print_info(
                    'Assuming that nstates is not changed before and after ' +
                    'the restart.')
                self.ostream.print_blank()
                self.ostream.flush()

            # generate necessary initial guesses if more states are requested
            # in a restart calculation
            elif checkpoint_nstates < self.nstates and not self.nonlinear:
                self.ostream.print_info(
                    'Generating initial guesses for ' +
                    f'{self.nstates - checkpoint_nstates} more states...')
                self.ostream.print_blank()

                igs = self._initial_excitations(self.nstates, orb_ene, nocc,
                                                norb, checkpoint_nstates)
                if igs:
                    # projected onto the complement of the subspace restored
                    # from the checkpoint; nothing may be left when it already
                    # contains the guesses
                    bger, bung = self._setup_trials(igs,
                                                    None,
                                                    self._dist_bger,
                                                    self._dist_bung,
                                                    allow_empty=True)

                    if self._get_num_trial_vectors(bger, bung) > 0:
                        profiler.set_timing_key('Preparation')

                        self._e2n_half_size(bger, bung, molecule, basis,
                                            scf_results, eri_dict, dft_dict,
                                            pe_dict, profiler)

        # generate initial guess from scratch
        else:
            igs = self._initial_excitations(self.nstates, orb_ene, nocc, norb)
            bger, bung = self._setup_trials(igs, None)

            profiler.set_timing_key('Preparation')

            self._e2n_half_size(bger, bung, molecule, basis, scf_results,
                                eri_dict, dft_dict, pe_dict, profiler)

        profiler.check_memory_usage('Initial guess')

        exc_energies = {}
        exc_focks = {}
        exc_solutions = {}
        exc_residuals = {}
        relative_residual_norm = {}

        iter_per_trial_in_hours = None

        # start iterations
        for iteration in range(self.max_iter):

            iter_start_time = tm.time()

            profiler.set_timing_key(f'Iteration {iteration + 1}')

            profiler.start_timer('ReducedSpace')

            self._cur_iter = iteration

            self.collapsed_subspace = False
            self.collapsed_from_dim = None
            self.collapsed_to_dim = None

            nroots = max(self.nstates, self._get_collapse_nvec())

            wn_all, c_ger_all, c_ung_all = self._solve_reduced_space(nroots)

            # roots above nstates are refined as well, see
            # LinearSolver._get_num_refined_roots
            nrefine = self._get_num_refined_roots_for(wn_all)
            wn = wn_all[:nrefine].copy()
            c_ger = c_ger_all[:, :nrefine].copy()
            c_ung = c_ung_all[:, :nrefine].copy()

            for k in range(nrefine):
                w = wn[k]

                x_ger = self._dist_bger.matmul_AB_no_gather(c_ger[:, k])
                x_ung = self._dist_bung.matmul_AB_no_gather(c_ung[:, k])

                e2x_ger = self._dist_e2bger.matmul_AB_no_gather(c_ger[:, k])
                e2x_ung = self._dist_e2bung.matmul_AB_no_gather(c_ung[:, k])

                if self.nonlinear and k < self.nstates:
                    fock_realger = self._dist_fock_ger.matmul_AB_no_gather(
                        c_ger[:, k])
                    fock_realung = self._dist_fock_ung.matmul_AB_no_gather(
                        c_ung[:, k])

                    fock_full_data = (fock_realger.data + fock_realung.data)

                    exc_focks[k] = DistributedArray(fock_full_data,
                                                    self.comm,
                                                    distribute=False)

                s2x_ger = x_ger.data
                s2x_ung = x_ung.data

                r_ger = e2x_ger.data - w * s2x_ung
                r_ung = e2x_ung.data - w * s2x_ger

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

                r_norms_2 = 2.0 * r.squared_norm(axis=0)
                x_norms_2 = 2.0 * x.squared_norm(axis=0)

                rn = np.sqrt(np.sum(r_norms_2))
                xn = np.sqrt(np.sum(x_norms_2))

                if xn != 0:
                    rel_res = 2.0 * rn / xn
                else:
                    rel_res = 2.0 * rn

                # a root above nstates receives a trial vector when its
                # residual norm is at or above conv_thresh; it is not reported
                # and not part of the convergence check
                if k >= self.nstates:
                    if rel_res >= self.conv_thresh:
                        exc_residuals[k] = r
                    continue

                relative_residual_norm[k] = rel_res

                if relative_residual_norm[k] < self.conv_thresh:
                    exc_energies[k] = w
                    exc_solutions[k] = x
                else:
                    exc_residuals[k] = r

            # write to output
            if self.rank == mpi_master():
                self.ostream.print_info(
                    '{:d} gerade trial vectors in reduced space'.format(
                        self._dist_bger.shape(1)))
                self.ostream.print_info(
                    '{:d} ungerade trial vectors in reduced space'.format(
                        self._dist_bung.shape(1)))
                self.ostream.print_blank()

                if self.print_level > 1:
                    profiler.print_memory_subspace(
                        {
                            'dist_bger': self._dist_bger,
                            'dist_bung': self._dist_bung,
                            'dist_e2bger': self._dist_e2bger,
                            'dist_e2bung': self._dist_e2bung,
                            'exc_solutions': exc_solutions,
                            'exc_residuals': exc_residuals,
                        }, self.ostream)

                profiler.check_memory_usage(
                    'Iteration {:d} subspace'.format(iteration + 1))

                profiler.print_memory_tracing(self.ostream)

                self._print_iteration(relative_residual_norm, wn[:self.nstates])

                self._print_gostshyp_neg_amp_info()

            profiler.stop_timer('ReducedSpace')

            # check convergence
            self._check_convergence(relative_residual_norm)

            if self.is_converged:
                break

            if self._should_collapse_subspace():
                self.ostream.print_info('Collapsing reduced space...')
                self.ostream.print_blank()

                self._collapse_current_subspace(c_ger_all, c_ung_all, molecule,
                                                basis, scf_results, eri_dict,
                                                dft_dict, pe_dict, profiler)

                collapse_str = 'Collapsed reduced space: {:d}->{:d}'.format(
                    self.collapsed_from_dim, self.collapsed_to_dim)
                self.ostream.print_info(collapse_str)
                self.ostream.print_blank()
                self.ostream.flush()

            profiler.start_timer('Orthonorm.')

            # update trial vectors
            precond = {
                k: self._get_precond(orb_ene, nocc, norb, w)
                for k, w in enumerate(list(wn))
            }

            new_trials_ger, new_trials_ung = self._setup_trials(
                exc_residuals, precond, self._dist_bger, self._dist_bung)

            exc_residuals.clear()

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
                self._add_nstates_to_checkpoint()

            self._e2n_half_size(new_trials_ger, new_trials_ung, molecule, basis,
                                scf_results, eri_dict, dft_dict, pe_dict,
                                profiler)

            iter_in_hours = (tm.time() - iter_start_time) / 3600
            iter_per_trial_in_hours = iter_in_hours / n_new_trials

            profiler.check_memory_usage(
                'Iteration {:d} sigma build'.format(iteration + 1))

        self._write_checkpoint(molecule, basis, dft_dict, pe_dict,
                               rsp_vector_labels)
        self._add_nstates_to_checkpoint()

        # converged?
        if self.rank == mpi_master():
            self._print_convergence('Linear response')

        profiler.print_timing(self.ostream)
        profiler.print_profiling_summary(self.ostream)

        profiler.check_memory_usage('End of LR eigensolver')
        profiler.print_memory_usage(self.ostream)
        self._print_ri_memory_check()

        self._dist_bger = None
        self._dist_bung = None
        self._dist_e2bger = None
        self._dist_e2bung = None

        self._dist_fock_ger = None
        self._dist_fock_ung = None

        self._release_freed_memory()

        # calculate properties
        if self.is_converged:
            edip_grad = self.get_prop_grad('electric dipole', 'xyz', molecule,
                                           basis, scf_results)
            lmom_grad = self.get_prop_grad('linear momentum', 'xyz', molecule,
                                           basis, scf_results)
            mdip_grad = self.get_prop_grad('magnetic dipole', 'xyz', molecule,
                                           basis, scf_results)

            eigvals = np.array([exc_energies[s] for s in range(self.nstates)])

            elec_trans_dipoles = np.zeros((self.nstates, 3))
            velo_trans_dipoles = np.zeros((self.nstates, 3))
            magn_trans_dipoles = np.zeros((self.nstates, 3))

            if self.restricted_subspace:
                orbital_details = {
                    'nstates': self.nstates,
                    'num_core': self.num_core_orbitals,
                    'num_valence': self.num_valence_orbitals,
                    'num_virtual': self.num_virtual_orbitals
                }
            else:
                orbital_details = {
                    'nstates': self.nstates,
                    'num_core': self.num_core_orbitals,
                    'num_valence': nocc,
                    'num_virtual': norb - nocc
                }

            if self.rank == mpi_master():
                solutions_write_time = 0.0

                # final h5 file for response solutions
                if self.filename is not None:
                    final_h5_fname = f'{self.filename}.h5'
                    # clear stale group in final h5
                    clear_group_in_hdf5(final_h5_fname, 'rsp')
                else:
                    final_h5_fname = None

            nto_lambdas = []
            nto_cube_files = []
            dens_cube_files = []

            excitation_details = []

            detachment_charges = []
            attachment_charges = []

            if self.rank == mpi_master():
                mo_occ, mo_vir = self._get_mo_occ_and_mo_vir(scf_results, nocc)

            for s in range(self.nstates):
                eigvec = self.get_full_solution_vector(exc_solutions[s])

                if self.rank == mpi_master():
                    z_mat, y_mat = self._get_z_mat_and_y_mat(eigvec, nocc)

                if self.nto or self.detach_attach:
                    vis_drv = VisualizationDriver(self.comm)

                    if self.detach_attach_charges:
                        atom_to_ao = vis_drv.map_atom_to_atomic_orbitals(
                            molecule, basis)
                        if self.rank == mpi_master():
                            S = scf_results['S']
                            S_sqrt = symmetric_matrix_function(S,
                                                               np.sqrt,
                                                               thresh=1.0e-12)

                    if self.cube_origin is None or self.cube_stepsize is None:
                        cubic_grid = vis_drv.gen_cubic_grid(
                            molecule, self.cube_points)
                    else:
                        cubic_grid = CubicGrid(self.cube_origin,
                                               self.cube_stepsize,
                                               self.cube_points)

                if self.nto:
                    self.ostream.print_info(
                        'Running NTO analysis for S{:d}...'.format(s + 1))
                    self.ostream.flush()

                    if self.rank == mpi_master():
                        nto_mo = self._compute_nto(z_mat - y_mat, mo_occ,
                                                   mo_vir)

                        nto_lam = nto_mo.occa_to_numpy()
                        lam_start = mo_occ.shape[1]
                        lam_end = lam_start + min(mo_occ.shape[1],
                                                  mo_vir.shape[1])
                        nto_lambdas.append(nto_lam[lam_start:lam_end])

                        # write the NTOs to the final h5 file
                        nto_label = f'NTO_S{s + 1}'
                        if final_h5_fname is not None:
                            nto_mo.write_hdf5(final_h5_fname,
                                              label=f'rsp/nto/{nto_label}_')
                    else:
                        nto_mo = MolecularOrbitals()
                    nto_mo = nto_mo.broadcast(self.comm, root=mpi_master())

                    if self.nto_cubes:
                        lam_diag, nto_cube_fnames = self.write_nto_cubes(
                            cubic_grid, molecule, basis, s, nto_mo,
                            self.nto_pairs)

                        if self.rank == mpi_master():
                            nto_cube_files.append(nto_cube_fnames)

                if self.detach_attach:
                    self.ostream.print_info(
                        'Running detachment/attachment analysis for S{:d}...'.
                        format(s + 1))
                    self.ostream.flush()

                    if self.rank == mpi_master():
                        dens_D, dens_A = self.get_detach_attach_densities(
                            z_mat, y_mat, mo_occ, mo_vir)

                        chg_detach, chg_attach = None, None

                        if self.detach_attach_charges:
                            diag_DS = np.diag(
                                np.linalg.multi_dot([S_sqrt, dens_D, S_sqrt]))
                            diag_AS = np.diag(
                                np.linalg.multi_dot([S_sqrt, dens_A, S_sqrt]))

                            chg_detach = np.zeros(molecule.number_of_atoms())
                            chg_attach = np.zeros(molecule.number_of_atoms())
                            for atomidx, aoinds in enumerate(atom_to_ao):
                                chg_detach[atomidx] += np.sum(diag_DS[aoinds])
                                chg_attach[atomidx] += np.sum(diag_AS[aoinds])

                            detachment_charges.append(chg_detach)
                            attachment_charges.append(chg_attach)

                            text = f'{"Atom index":>12s} '
                            text += f'{"Detachment charge":>20s} '
                            text += f'{"Attachment charge":>20s}'
                            self.ostream.print_blank()
                            self.ostream.print_header(text.ljust(92))
                            self.ostream.print_header(
                                ('-' * (len(text))).ljust(92))
                            for atomidx in range(molecule.number_of_atoms()):
                                text = f'{atomidx + 1:>12d} '
                                text += f'{chg_detach[atomidx]:20.5f} '
                                text += f'{chg_attach[atomidx]:20.5f}'
                                self.ostream.print_header(text.ljust(92))
                            self.ostream.print_blank()

                        # write the detachment and attachment densities to
                        # the final h5 file
                        state_label = f'S{s + 1}'
                        if final_h5_fname is not None:
                            write_detach_attach_to_hdf5(final_h5_fname,
                                                        state_label, dens_D,
                                                        dens_A, chg_detach,
                                                        chg_attach)

                    if self.detach_attach_cubes:
                        if self.rank == mpi_master():
                            dens_DA = AODensityMatrix([dens_D, dens_A],
                                                      denmat.rest)
                        else:
                            dens_DA = AODensityMatrix()
                        dens_DA = dens_DA.broadcast(self.comm,
                                                    root=mpi_master())

                        dens_cube_fnames = self.write_detach_attach_cubes(
                            cubic_grid, molecule, basis, s, dens_DA)

                        if self.rank == mpi_master():
                            dens_cube_files.append(dens_cube_fnames)

                if self.rank == mpi_master():
                    for ind, comp in enumerate('xyz'):
                        elec_trans_dipoles[s, ind] = np.vdot(
                            edip_grad[ind], eigvec)
                        velo_trans_dipoles[s, ind] = np.vdot(
                            lmom_grad[ind], eigvec) / (-eigvals[s])
                        magn_trans_dipoles[s, ind] = np.vdot(
                            mdip_grad[ind], eigvec)

                    # write response solutions to h5 file
                    if (self.save_solutions and final_h5_fname is not None):
                        write_t0 = tm.time()
                        write_rsp_full_solution_to_hdf5(
                            final_h5_fname, eigvec, s, self.nstates)
                        solutions_write_time += tm.time() - write_t0

                    # save excitation details
                    excitation_details.append(
                        self.get_excitation_details(eigvec, mo_occ.shape[1],
                                                    mo_vir.shape[1]))

            if self.esa:
                if self.esa_from_state is None:
                    source_states = list(range(self.nstates))
                else:
                    source_states = [self.esa_from_state - 1]

                esa_pairs = [(s_1, s_2)
                             for s_1 in source_states
                             for s_2 in range(s_1 + 1, self.nstates)]

                if self.rank == mpi_master():
                    esa_results = []
                    dipole_integrals = compute_electric_dipole_integrals(
                        molecule, basis, [0.0, 0.0, 0.0])

                for s_1, s_2 in esa_pairs:
                    eigvec_1 = self.get_full_solution_vector(
                        exc_solutions[s_1])
                    eigvec_2 = self.get_full_solution_vector(
                        exc_solutions[s_2])

                    if self.rank == mpi_master():
                        z_mat_1, y_mat_1 = self._get_z_mat_and_y_mat(
                            eigvec_1, mo_occ.shape[1])
                        z_mat_2, y_mat_2 = self._get_z_mat_and_y_mat(
                            eigvec_2, mo_occ.shape[1])

                        esa_trans_dens = self._get_esa_transition_density(
                            z_mat_1, y_mat_1, z_mat_2, y_mat_2, mo_occ,
                            mo_vir)

                        esa_trans_dipole = np.array([
                            np.sum(esa_trans_dens * dipole_integrals[i])
                            for i in range(3)
                        ])

                        esa_exc_ene = exc_energies[s_2] - exc_energies[s_1]
                        esa_osc_str = (2.0 / 3.0) * esa_exc_ene * np.sum(
                            esa_trans_dipole**2)

                        esa_results.append({
                            'from_state': f'S{s_1 + 1}',
                            'to_state': f'S{s_2 + 1}',
                            'excitation_energy': esa_exc_ene,
                            'oscillator_strength': esa_osc_str,
                            'transition_dipole': esa_trans_dipole,
                        })

            if self.nto or self.detach_attach:
                self.ostream.print_blank()
                self.ostream.flush()

            if not self.nonlinear:

                if self.rank == mpi_master():
                    osc = (2.0 / 3.0) * np.sum(elec_trans_dipoles**2,
                                               axis=1) * eigvals
                    rot_vel = np.sum(velo_trans_dipoles * magn_trans_dipoles,
                                     axis=1) * rotatory_strength_in_cgs()

                    ret_dict = {
                        'eigenvalues': eigvals,
                        'eigenvectors_distributed': exc_solutions,
                        'electric_transition_dipoles': elec_trans_dipoles,
                        'velocity_transition_dipoles': velo_trans_dipoles,
                        'magnetic_transition_dipoles': magn_trans_dipoles,
                        'oscillator_strengths': osc,
                        'rotatory_strengths': rot_vel,
                        'excitation_details': excitation_details,
                        'number_of_states': self.nstates,
                        'num_core': orbital_details['num_core'],
                        'num_valence': orbital_details['num_valence'],
                        'num_virtual': orbital_details['num_virtual']
                    }

                    # NOTE: TddftOrbitalResponse takes the C-PCM settings of
                    # this response from these results
                    # (rsp_results_solvation_sanity_check);
                    # cpcm_optical_epsilon and non_equilibrium_solv are not in
                    # the SCF results.
                    if self._cpcm:
                        ret_dict['solvation_model'] = self.solvation_model
                        ret_dict['cpcm_optical_epsilon'] = (
                            self.cpcm_optical_epsilon)
                        ret_dict['non_equilibrium_solv'] = (
                            self.non_equilibrium_solv)

                    if (self.save_solutions and
                            final_h5_fname is not None):
                        full_solutions_keys = [
                            'S{:d}'.format(s + 1)
                            for s in range(self.nstates)
                        ]
                        write_rsp_results_to_hdf5(
                            final_h5_fname,
                            {'full_solutions_keys': full_solutions_keys})

                    # add rsp type
                    ret_dict.update({'rsp_type': 'rpa'})

                    if self.nto:
                        ret_dict['nto_lambdas'] = nto_lambdas
                        if self.nto_cubes:
                            ret_dict['nto_cubes'] = nto_cube_files

                    if self.detach_attach:
                        if self.detach_attach_charges:
                            ret_dict['detachment_charges'] = np.array(
                                detachment_charges)
                            ret_dict['attachment_charges'] = np.array(
                                attachment_charges)
                        if self.detach_attach_cubes:
                            ret_dict['density_cubes'] = dens_cube_files

                    if self.esa:
                        ret_dict['esa_results'] = esa_results

                    if (self.save_solutions and final_h5_fname is not None):
                        self.ostream.print_info(
                            'Response solution vectors written to file: ' +
                            f'{final_h5_fname} ' +
                            f'(took {solutions_write_time:.2f} sec).')
                        self.ostream.print_blank()
                        self.ostream.flush()

                    if final_h5_fname is not None:
                        h5_ret_dict = {
                            key: value
                            for key, value in ret_dict.items()
                            if key != 'eigenvectors_distributed'
                        }
                        write_rsp_results_to_hdf5(final_h5_fname, h5_ret_dict)

                    self._print_results(ret_dict)

                    return ret_dict
                else:
                    # non-master rank
                    return {
                        'eigenvalues': eigvals,
                        'eigenvectors_distributed': exc_solutions,
                    }

            else:
                # nonlinear
                if self.rank != mpi_master():
                    elec_trans_dipoles = None
                    excitation_details = None

                elec_trans_dipoles = self.comm.bcast(elec_trans_dipoles,
                                                     root=mpi_master())
                excitation_details = self.comm.bcast(excitation_details,
                                                     root=mpi_master())

                osc = (2.0 / 3.0) * np.sum(elec_trans_dipoles**2,
                                           axis=1) * eigvals

                ret_dict = {
                    'eigenvalues': eigvals,
                    'eigenvectors_distributed': exc_solutions,
                    'focks': exc_focks,
                    'oscillator_strengths': osc,
                    'excitation_details': excitation_details,
                    'electric_transition_dipoles': elec_trans_dipoles,
                }

                return ret_dict

        else:
            # not converged
            return {}

    def _get_mo_occ_and_mo_vir(self, scf_results, nocc):
        """
        Gets occupied MO coefficients and virtual MO coefficients that are
        involved in response calculation.

        :param scf_results:
            The dictionary containing SCF results.
        :param nocc:
            The number of occupied orbitals.
        :return:
            The involved occupied MO coefficients and virtual MO coefficients.
        """

        if self.core_excitation:
            mo_occ = scf_results['C_alpha'][:, :self.num_core_orbitals].copy()
            mo_vir = scf_results['C_alpha'][:, nocc:].copy()

        elif self.restricted_subspace:
            mo_occ = np.hstack(
                (scf_results['C_alpha'][:, :self.num_core_orbitals].copy(),
                 scf_results['C_alpha'][:, nocc -
                                        self.num_valence_orbitals:nocc].copy()))
            mo_vir = scf_results['C_alpha'][:, nocc:nocc +
                                            self.num_virtual_orbitals].copy()

        else:
            mo_occ = scf_results['C_alpha'][:, :nocc].copy()
            mo_vir = scf_results['C_alpha'][:, nocc:].copy()

        return mo_occ, mo_vir

    def _get_z_mat_and_y_mat(self, eigvec, nocc):
        """
        Gets excitation and de-excitation vectors in matrix form.

        :param eigvec:
            The eigenvector.
        :param nocc:
            The number of occupied orbitals.
        :return:
            The excitation and de-excitation vectors in matrix form.
        """

        if self.core_excitation:
            z_mat = eigvec[:eigvec.size // 2].reshape(self.num_core_orbitals,
                                                      -1)
            y_mat = eigvec[eigvec.size // 2:].reshape(self.num_core_orbitals,
                                                      -1)

        elif self.restricted_subspace:
            z_mat = eigvec[:eigvec.size // 2].reshape(
                self.num_core_orbitals + self.num_valence_orbitals, -1)
            y_mat = eigvec[eigvec.size // 2:].reshape(
                self.num_core_orbitals + self.num_valence_orbitals, -1)

        else:
            z_mat = eigvec[:eigvec.size // 2].reshape(nocc, -1)
            y_mat = eigvec[eigvec.size // 2:].reshape(nocc, -1)

        return z_mat, y_mat

    def _solve_reduced_space(self, nroots):
        """
        Solves the reduced-space eigenvalue problem.

        :param nroots:
            The number of Ritz pairs to retain from the reduced problem.

        :return:
            Tuple of excitation energies and gerade/ungerade coefficients.
        """

        e2gg = self._dist_bger.matmul_AtB(self._dist_e2bger, 2.0)
        e2uu = self._dist_bung.matmul_AtB(self._dist_e2bung, 2.0)
        s2ug = self._dist_bung.matmul_AtB(self._dist_bger, 2.0)

        self._check_reference_stability(e2gg, e2uu, 2.0)

        if self.rank == mpi_master():

            # Equations:
            # E[2] X_g - w S[2] X_u = 0
            # E[2] X_u - w S[2] X_g = 0

            # Solutions:
            # (S_gu (E_uu)^-1 S_ug) X_g = 1/w^2 E_gg X_g
            # X_u = w (E_uu)^-1 S_ug X_g

            e2uu_inv = symmetric_matrix_function(e2uu,
                                                 lambda x: 1.0 / x,
                                                 thresh=1.0e-12)
            ses = np.linalg.multi_dot([s2ug.T, e2uu_inv, s2ug])

            tmat = symmetric_matrix_function(e2gg,
                                             lambda x: 1.0 / np.sqrt(x),
                                             thresh=1.0e-12)
            ses_tilde = np.linalg.multi_dot([tmat.T, ses, tmat])

            evals, evecs = screened_eigh(ses_tilde,
                                         thresh=None,
                                         descending=True)

            nroots = min(nroots, evals.size)
            wn = 1.0 / np.sqrt(evals[:nroots])
            c_ger = np.matmul(tmat, evecs[:, :nroots].copy())
            c_ung = wn * np.linalg.multi_dot([e2uu_inv, s2ug, c_ger])

            for k in range(nroots):
                c_ger_k = c_ger[:, k].copy()
                c_ung_k = c_ung[:, k].copy()
                norm = np.sqrt(
                    np.linalg.multi_dot([c_ung_k.T, s2ug, c_ger_k]) +
                    np.linalg.multi_dot([c_ger_k.T, s2ug.T, c_ung_k]))
                c_ger[:, k] /= norm
                c_ung[:, k] /= norm
        else:
            wn = None
            c_ger = None
            c_ung = None

        wn = self.comm.bcast(wn, root=mpi_master())
        c_ger = self.comm.bcast(c_ger, root=mpi_master())
        c_ung = self.comm.bcast(c_ung, root=mpi_master())

        return wn, c_ger, c_ung

    def _collapse_current_subspace(self, c_ger, c_ung, molecule, basis,
                                   scf_results, eri_dict, dft_dict, pe_dict,
                                   profiler):
        """
        Collapses the reduced space to retained Ritz vectors and rebuilds
        associated sigma data.

        :param c_ger:
            The gerade coefficients of the Ritz vectors, lowest first.
        :param c_ung:
            The ungerade coefficients of the Ritz vectors, lowest first.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param eri_dict:
            The dictionary containing ERI information.
        :param dft_dict:
            The dictionary containing DFT information.
        :param pe_dict:
            The dictionary containing PE information.
        :param profiler:
            The profiler.
        """

        keep_nvec = min(self._get_collapse_nvec(), c_ger.shape[1])
        prev_dim = self._reduced_space_size()

        new_bger = self._dist_bger.matmul_AB_no_gather(c_ger[:, :keep_nvec])
        new_bung = self._dist_bung.matmul_AB_no_gather(c_ung[:, :keep_nvec])

        new_bger = self._orthonormalize_collapsed_space(new_bger)
        new_bung = self._orthonormalize_collapsed_space(new_bung)

        self._clear_subspace_data()
        self._e2n_half_size(new_bger, new_bung, molecule, basis, scf_results,
                            eri_dict, dft_dict, pe_dict, profiler)

        self.collapsed_subspace = True
        self.collapsed_from_dim = prev_dim
        self.collapsed_to_dim = self._reduced_space_size()

    def _initial_excitations(self, nstates, ea, nocc, norb, n_excl_states=0):
        """
        Gets initial guess for excitations.

        :param nstates:
            Number of excited states.
        :param ea:
            Orbital energies.
        :param nocc:
            Number of occupied orbitals.
        :param norb:
            Number of orbitals.
        :param n_excl_states:
            Number of states to exclude. Useful for generating initial guess
            for a restarting calculation that requests more states.

        :return:
            The initial guess vectors, distributed with gerade and ungerade
            columns, keyed by index.
        """

        if self.core_excitation:
            excitations = [(i, a)
                           for i in range(self.num_core_orbitals)
                           for a in range(nocc, norb)]
        elif self.restricted_subspace:
            core_and_val_indices = (
                list(range(self.num_core_orbitals)) +
                list(range(nocc - self.num_valence_orbitals, nocc)))
            excitations = [
                (i, a)
                for i in core_and_val_indices
                for a in range(nocc, nocc + self.num_virtual_orbitals)
            ]
        else:
            excitations = [
                (i, a) for i in range(nocc) for a in range(nocc, norb)
            ]

        excitation_energies = [ea[a] - ea[i] for i, a in excitations]

        w = {ia: w for ia, w in zip(excitations, excitation_energies)}
        n_exc = len(excitations)

        final = {}

        # number of excitations to be excluded from initial guess
        guess_excl_nstates = self._get_initial_guess_size_for_excitations(
            n_excl_states)

        # total number of excitations in initial guess
        guess_nstates = self._get_initial_guess_size_for_excitations(nstates)

        for k, (i, a) in enumerate(
                sorted(w, key=w.get)[guess_excl_nstates:guess_nstates]):
            if self.rank == mpi_master():
                ia = excitations.index((i, a))

                Xn = np.zeros(2 * n_exc)
                Xn[ia] = 1.0

                Xn_T = np.zeros(2 * n_exc)
                Xn_T[:n_exc] = Xn[n_exc:]
                Xn_T[n_exc:] = Xn[:n_exc]

                Xn_ger = 0.5 * (Xn + Xn_T)[:n_exc]
                Xn_ung = 0.5 * (Xn - Xn_T)[:n_exc]

                X = np.hstack((
                    Xn_ger.reshape(-1, 1),
                    Xn_ung.reshape(-1, 1),
                ))
            else:
                X = None

            final[k] = DistributedArray(X, self.comm)

        return final

    def _get_precond(self, orb_ene, nocc, norb, w):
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

        :return:
            The distributed preconditioners.
        """

        # spawning needed components

        if self.core_excitation:
            ediag, sdiag = self.construct_ediag_sdiag_half(
                orb_ene, nocc, norb, self.num_core_orbitals)
        elif self.restricted_subspace:
            ediag, sdiag = self.construct_ediag_sdiag_half(
                orb_ene, nocc, norb, self.num_core_orbitals,
                self.num_valence_orbitals, self.num_virtual_orbitals)
        else:
            ediag, sdiag = self.construct_ediag_sdiag_half(orb_ene, nocc, norb)

        ediag_sq = ediag**2
        sdiag_sq = sdiag**2
        w_sq = w**2

        # constructing matrix block diagonals

        pa_diag = ediag / (ediag_sq - w_sq * sdiag_sq)
        pb_diag = (w * sdiag) / (ediag_sq - w_sq * sdiag_sq)

        p_mat = np.hstack((
            pa_diag.reshape(-1, 1),
            pb_diag.reshape(-1, 1),
        ))

        return DistributedArray(p_mat, self.comm)

    def get_e2(self, molecule, basis, scf_results):
        """
        Calculates the E[2] matrix.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.

        :return:
            The E[2] matrix as numpy array on the master rank, None on the
            other ranks.
        """

        if self.norm_thresh is None:
            self.norm_thresh = self.conv_thresh * 1.0e-6
        if self.lindep_thresh is None:
            self.lindep_thresh = self.conv_thresh * 1.0e-2

        self._dist_bger = None
        self._dist_bung = None
        self._dist_e2bger = None
        self._dist_e2bung = None

        molecule_sanity_check(molecule, 'restricted', type(self).__name__)

        # check SCF results
        scf_results_sanity_check(self, scf_results)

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

        if self.rank == mpi_master():
            orb_ene = scf_results['E_alpha']
        else:
            orb_ene = None
        orb_ene = self.comm.bcast(orb_ene, root=mpi_master())
        norb = orb_ene.shape[0]
        nocc = molecule.number_of_alpha_occupied_orbitals(basis)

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

        # generate initial guess from scratch

        igs = {}
        n_exc = nocc * (norb - nocc)

        for i in range(2 * n_exc):
            Xn = np.zeros(2 * n_exc)
            Xn[i] = 1.0

            Xn_T = np.zeros(2 * n_exc)
            Xn_T[:n_exc] = Xn[n_exc:]
            Xn_T[n_exc:] = Xn[:n_exc]

            Xn_ger = 0.5 * (Xn + Xn_T)[:n_exc]
            Xn_ung = 0.5 * (Xn - Xn_T)[:n_exc]

            X = np.hstack((
                Xn_ger.reshape(-1, 1),
                Xn_ung.reshape(-1, 1),
            ))

            igs[i] = DistributedArray(X, self.comm)

        bger, bung = self._setup_trials(igs, precond=None, renormalize=False)

        self._e2n_half_size(bger, bung, molecule, basis, scf_results, eri_dict,
                            dft_dict, pe_dict)

        if self.rank == mpi_master():
            E2 = np.zeros((2 * n_exc, 2 * n_exc))

        for i in range(2 * n_exc):
            e2b_data = np.hstack((
                self._dist_e2bger.data[:, i:i + 1],
                self._dist_e2bung.data[:, i:i + 1],
            ))

            e2b = DistributedArray(e2b_data, self.comm, distribute=False)

            sigma = self.get_full_solution_vector(e2b)

            if self.rank == mpi_master():
                E2[:, i] = sigma[:]

        if self.rank == mpi_master():
            return E2
        else:
            return None

    def get_nto(self, molecule, basis, scf_results, rsp_results, state_label):
        """
        Computes natural transition orbitals for a given excited state.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param rsp_results:
            The dictionary of results from a linear response calculation.
        :param state_label:
            A string label identifying the state, e.g. 'S1', 'S2'.

        :return:
            The NTOs as a MolecularOrbitals object.
        """

        # Extract 1-based state index from label (e.g. 'S1' -> 1)
        state_index = int(state_label[1:])

        # Extract eigenvector from rsp_results
        if 'eigenvectors_distributed' in rsp_results:
            eigvec = self.get_full_solution_vector(
                rsp_results['eigenvectors_distributed'][state_index - 1])
        else:
            if self.rank == mpi_master():
                # for rsp_results read from h5 file
                assert_msg_critical(
                    state_label in rsp_results,
                    f'{type(self).__name__}: No eigenvector found for {state_label}'
                )
                eigvec = rsp_results[state_label].copy()
            else:
                eigvec = None

        if self.rank == mpi_master():
            # Get MO coefficients and orbital information
            nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            mo_occ, mo_vir = self._get_mo_occ_and_mo_vir(scf_results, nocc)

            # Build transition density matrix in MO basis (RPA)
            z_mat, y_mat = self._get_z_mat_and_y_mat(eigvec, nocc)

            nto_mo = self._compute_nto(z_mat - y_mat, mo_occ, mo_vir)
        else:
            nto_mo = MolecularOrbitals()
        nto_mo = nto_mo.broadcast(self.comm, root=mpi_master())

        return nto_mo
