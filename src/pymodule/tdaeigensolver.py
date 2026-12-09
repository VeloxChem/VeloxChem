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

import numpy as np
import time as tm
import math

from .veloxchemlib import mpi_master, rotatory_strength_in_cgs
from .veloxchemlib import hartree_in_ev
from .veloxchemlib import denmat
from .veloxchemlib import xcfun as xcfun_enum
from .aodensitymatrix import AODensityMatrix
from .profiler import Profiler
from .tdaeigensolverbase import TdaEigenSolverBase
from .blockdavidson import BlockDavidsonSolver
from .molecularorbitals import MolecularOrbitals
from .visualizationdriver import VisualizationDriver
from .cubicgrid import CubicGrid
from .sanitychecks import (molecule_sanity_check, scf_results_sanity_check,
                           dft_and_ri_sanity_check, pe_sanity_check,
                           solvation_model_sanity_check, gostshyp_sanity_check,
                           environment_compatibility_sanity_check)
from .errorhandler import assert_msg_critical
from .checkpoint import read_rsp_hdf5, write_rsp_hdf5
from .resultsio import (write_rsp_results_to_hdf5,
                        write_detach_attach_to_hdf5, clear_group_in_hdf5,
                        write_rsp_full_solution_to_hdf5)


class TdaEigenSolver(TdaEigenSolverBase):
    """
    Implements TDA excited states computation scheme for Hartree-Fock/Kohn-Sham
    level of theory.

    # vlxtag: RHF, Absorption, ECD, CIS
    # vlxtag: RKS, Absorption, ECD, TDA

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
        - spin: The spin of the excited states, 'singlet' or 'triplet'.

        The other instance variables are those of TdaEigenSolverBase.
    """

    def __init__(self, comm=None, ostream=None):
        """
        Initializes TDA excited states computation driver to default setup.
        """

        super().__init__(comm, ostream)

        # restricted subspace
        self.restricted_subspace = False
        self.num_virtual_orbitals = 0
        self.num_valence_orbitals = 0

        # spin of the excited states
        self.spin = 'singlet'

        self._input_keywords['response'].update({
            'spin': ('str_lower', 'spin of excited states: singlet, triplet'),
            'restricted_subspace':
                ('bool', 'restricted subspace approximation'),
            'num_valence_orbitals':
                ('int', 'number of involved valence orbitals'),
            'num_virtual_orbitals':
                ('int', 'number of involved virtual orbitals'),
        })

    def compute(self, molecule, basis, scf_results):
        """
        Performs TDA excited states calculation using molecular data.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of results from converged SCF wavefunction.

        :return:
            On the master rank, a dictionary containing eigenvalues,
            eigenvectors, transition dipole moments, oscillator strengths and
            rotatory strengths; on the other ranks, the eigenvalues and
            eigenvectors as None. An empty dictionary if not converged.
        """

        if self.lindep_thresh is None:
            self.lindep_thresh = self.conv_thresh * 1.0e-2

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

        # check spin of excited states
        assert_msg_critical(
            self.spin in ('singlet', 'triplet'),
            f'{type(self).__name__}: spin is singlet or triplet')

        if self.spin == 'triplet' and self._dft:
            assert_msg_critical(
                self.xcfun.get_func_type() != xcfun_enum.mgga,
                f'{type(self).__name__}: triplet excitations are not ' +
                'implemented for meta-GGA functionals')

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
            self._print_header('TDA Eigensolver', nstates=self.nstates)

        # set start time

        self.start_time = tm.time()
        # prepare molecular orbitals

        if self.rank == mpi_master():
            orb_ene = scf_results['E_alpha']
            norb = orb_ene.shape[0]
            nocc = molecule.number_of_alpha_occupied_orbitals(basis)

            # check nstates, core excitation, restricted subspace
            assert_msg_critical(
                self.nstates <= nocc * (norb - nocc),
                f'{type(self).__name__}: too many excited states')

            if self.core_excitation:
                assert_msg_critical(
                    self.nstates <= self.num_core_orbitals * (norb - nocc),
                    f'{type(self).__name__}: too many excited states')

            elif self.restricted_subspace:
                assert_msg_critical(
                    self.nstates
                    <= ((self.num_core_orbitals + self.num_valence_orbitals) *
                        self.num_virtual_orbitals),
                    f'{type(self).__name__}: too many excited states')

        else:
            orb_ene = None
            norb = None
            nocc = None

        norb, nocc = self.comm.bcast((norb, nocc), root=mpi_master())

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

        # set up trial excitation vectors on master node

        diag_mat, trial_mat = self._gen_trial_vectors(molecule, orb_ene, nocc)

        # block Davidson algorithm setup

        self.solver = BlockDavidsonSolver(
            self.max_subspace_dim,
            self.collapse_nvec,
            self.lindep_thresh,
            num_extra_roots=self.num_extra_roots,
            extra_root_cluster_thresh=self.extra_root_cluster_thresh,
            max_extra_cluster_roots=self.max_extra_cluster_roots,
            conv_thresh=self.conv_thresh)

        # read initial guess from restart file

        if self.restart:
            if self.rank == mpi_master():
                rst_trial_mat, rst_sig_mat = read_rsp_hdf5(
                    self.checkpoint_file, ['TDA_trials', 'TDA_sigmas'],
                    molecule, basis, dft_dict, pe_dict, self.ostream)
                self.restart = (rst_trial_mat is not None and
                                rst_sig_mat is not None)
                if self.restart:
                    self.restart = self.match_settings(self.checkpoint_file)
            self.restart = self.comm.bcast(self.restart, root=mpi_master())

        if self.restart:
            if self.rank == mpi_master():
                self.solver.add_iteration_data(rst_sig_mat, rst_trial_mat,
                                               self.nstates)

            checkpoint_nstates = self._read_nstates_from_checkpoint()

            # print warning if nstates is not present in the restart file
            if checkpoint_nstates is None:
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
            elif checkpoint_nstates < self.nstates:
                self.ostream.print_info(
                    'Generating initial guesses for ' +
                    f'{self.nstates - checkpoint_nstates} more states...')
                self.ostream.print_blank()

                diag_mat_not_used, trial_mat = self._gen_trial_vectors(
                    molecule, orb_ene, nocc, checkpoint_nstates)

                # project out trial vector components already in reduced space
                if self.rank == mpi_master():
                    trial_mat = self.solver.project_trial_vectors(trial_mat)
                    n_trials = trial_mat.shape[1]
                else:
                    n_trials = None
                n_trials = self.comm.bcast(n_trials, root=mpi_master())

                if n_trials > 0:
                    profiler.set_timing_key('Preparation')

                    tdens = self._get_trans_densities(trial_mat, scf_results,
                                                      molecule, basis)
                    tfactors = self._get_trans_density_factors(
                        trial_mat, scf_results, molecule, basis)
                    fock = self._comp_lr_fock(tdens,
                                              molecule,
                                              basis,
                                              eri_dict,
                                              dft_dict,
                                              pe_dict,
                                              profiler,
                                              dens_factors=tfactors,
                                              spin=self.spin)
                    if self.rank == mpi_master():
                        sig_mat = self._get_sigmas(fock, scf_results, molecule,
                                                   basis, trial_mat)
                        self.solver.add_iteration_data(sig_mat, trial_mat,
                                                       self.nstates)

            if self.rank == mpi_master():
                trial_mat = self.solver.compute(diag_mat)
                self._check_reference_stability()

        profiler.check_memory_usage('Initial guess')

        # start TDA iteration

        for i in range(self.max_iter):

            # in case of restart, check convergence at first iteration
            if self.restart and i == 0:
                self._check_convergence()
                if self._is_converged:
                    if self.rank == mpi_master():
                        self._print_iter_data(i)
                    break

            profiler.set_timing_key(f'Iteration {i + 1}')

            # perform linear transformation of trial vectors

            tdens = self._get_trans_densities(trial_mat, scf_results, molecule,
                                              basis)
            tfactors = self._get_trans_density_factors(trial_mat, scf_results,
                                                       molecule, basis)
            fock = self._comp_lr_fock(tdens,
                                      molecule,
                                      basis,
                                      eri_dict,
                                      dft_dict,
                                      pe_dict,
                                      profiler,
                                      dens_factors=tfactors,
                                      spin=self.spin)

            profiler.start_timer('ReducedSpace')

            # solve eigenvalues problem on master node

            if self.rank == mpi_master():

                sig_mat = self._get_sigmas(fock, scf_results, molecule, basis,
                                           trial_mat)

                self.solver.add_iteration_data(sig_mat, trial_mat, self.nstates)

                trial_mat = self.solver.compute(diag_mat)

                self._check_reference_stability()

                self._print_iter_data(i)

                self._print_gostshyp_neg_amp_info()

            profiler.stop_timer('ReducedSpace')

            profiler.check_memory_usage(f'Iteration {i + 1}')

            profiler.print_memory_tracing(self.ostream)

            self._cur_iter = i

            # check convergence

            self._check_convergence()

            # write checkpoint file

            if self.rank == mpi_master():
                trials = self.solver.trial_matrices
                sigmas = self.solver.sigma_matrices
                write_rsp_hdf5(self.checkpoint_file, [trials, sigmas],
                               ['TDA_trials', 'TDA_sigmas'], molecule, basis,
                               dft_dict, pe_dict, self.ostream)
            self._write_settings_to_checkpoint()
            self._add_nstates_to_checkpoint()

            # finish TDA after convergence

            if self._is_converged:
                break

        # converged?
        if self.rank == mpi_master():
            self._print_convergence('{:d} excited states'.format(self.nstates))

            solutions_write_time = 0.0

            # final hdf5 file to save response results
            if self.filename is not None:
                final_h5_fname = f'{self.filename}.h5'
                if self._is_converged:
                    # clear stale group in final h5
                    clear_group_in_hdf5(final_h5_fname, 'rsp')
            else:
                final_h5_fname = None

        profiler.print_timing(self.ostream)
        profiler.print_profiling_summary(self.ostream)

        profiler.check_memory_usage('End of TDA eigensolver')
        profiler.print_memory_usage(self.ostream)
        self._print_ri_memory_check()

        self._release_freed_memory()

        # compute 1e dipole integrals

        integrals = self._comp_onee_integrals(molecule, basis)

        # print converged excited states

        if self.rank == mpi_master() and self._is_converged:
            mo_occ, mo_vir = self._get_mo_occ_and_mo_vir(scf_results, nocc)

            eigvals, rnorms = self.solver.get_eigenvalues()
            eigvecs = self.solver.ritz_vectors.copy()

            if self.spin == 'triplet':
                # the spin-integrated transition density of a triplet is zero
                trans_dipoles = {
                    'electric': np.zeros((self.nstates, 3)),
                    'velocity': np.zeros((self.nstates, 3)),
                    'magnetic': np.zeros((self.nstates, 3)),
                }
            else:
                trans_dipoles = self._comp_trans_dipoles(
                    integrals, eigvals, eigvecs, mo_occ, mo_vir)

            oscillator_strengths = (2.0 / 3.0) * np.sum(
                trans_dipoles['electric']**2, axis=1) * eigvals

            rotatory_strengths = np.sum(
                trans_dipoles['velocity'] * trans_dipoles['magnetic'],
                axis=1) * rotatory_strength_in_cgs()

        # natural transition orbitals and detachment/attachment densities

        nto_lambdas = []
        nto_cube_files = []
        dens_cube_files = []

        excitation_details = []

        state_letter = self._get_state_letter()

        for s in range(self.nstates):
            if self.rank == mpi_master() and self._is_converged:
                t_mat = eigvecs[:, s].reshape(mo_occ.shape[1], mo_vir.shape[1])

                # write eigenvectors to h5 file
                if (self.save_solutions and final_h5_fname is not None):
                    eigvec = eigvecs[:, s].copy()
                    write_t0 = tm.time()
                    write_rsp_full_solution_to_hdf5(
                        final_h5_fname, eigvec, s, self.nstates)
                    solutions_write_time += tm.time() - write_t0

                # save excitation details
                excitation_details.append(
                    self.get_excitation_details(eigvecs[:, s], mo_occ.shape[1],
                                                mo_vir.shape[1]))

            if self.nto or self.detach_attach:
                vis_drv = VisualizationDriver(self.comm)
                if self.cube_origin is None or self.cube_stepsize is None:
                    cubic_grid = vis_drv.gen_cubic_grid(molecule,
                                                        self.cube_points)
                else:
                    cubic_grid = CubicGrid(self.cube_origin, self.cube_stepsize,
                                           self.cube_points)

            if self.nto and self._is_converged:
                self.ostream.print_info(
                    'Running NTO analysis for {:s}{:d}...'.format(
                        state_letter, s + 1))
                self.ostream.flush()

                if self.rank == mpi_master():
                    nto_mo = self._compute_nto(t_mat, mo_occ, mo_vir)

                    nto_lam = nto_mo.occa_to_numpy()
                    lam_start = mo_occ.shape[1]
                    lam_end = lam_start + min(mo_occ.shape[1], mo_vir.shape[1])
                    nto_lambdas.append(nto_lam[lam_start:lam_end])

                    # Add the NTO to the final hdf5 file.
                    nto_label = f'NTO_{state_letter}{s + 1}'
                    if final_h5_fname is not None:
                        nto_mo.write_hdf5(final_h5_fname,
                                          label=f'rsp/nto/{nto_label}_')
                else:
                    nto_mo = MolecularOrbitals()
                nto_mo = nto_mo.broadcast(self.comm, root=mpi_master())

                if self.nto_cubes:
                    lam_diag, nto_cube_fnames = self.write_nto_cubes(
                        cubic_grid, molecule, basis, s, nto_mo, self.nto_pairs)

                    if self.rank == mpi_master():
                        nto_cube_files.append(nto_cube_fnames)

            if self.detach_attach and self._is_converged:
                self.ostream.print_info(
                    'Running detachment/attachment analysis for {:s}{:d}...'.
                    format(state_letter, s + 1))
                self.ostream.flush()

                if self.rank == mpi_master():
                    dens_D, dens_A = self.get_detach_attach_densities(
                        t_mat, None, mo_occ, mo_vir)

                    # Add the detachment and attachment density matrices
                    # to the final hdf5 file
                    state_label = f'{state_letter}{s + 1}'
                    if final_h5_fname is not None:
                        write_detach_attach_to_hdf5(final_h5_fname, state_label,
                                                    dens_D, dens_A)

                # Generate and save cube files
                if self.detach_attach_cubes:
                    if self.rank == mpi_master():
                        dens_DA = AODensityMatrix([dens_D, dens_A], denmat.rest)
                    else:
                        dens_DA = AODensityMatrix()
                    dens_DA = dens_DA.broadcast(self.comm, root=mpi_master())

                    dens_cube_fnames = self.write_detach_attach_cubes(
                        cubic_grid, molecule, basis, s, dens_DA)

                    if self.rank == mpi_master():
                        dens_cube_files.append(dens_cube_fnames)

        if (self.nto or self.detach_attach) and self._is_converged:
            self.ostream.print_blank()
            self.ostream.flush()

        # results

        if self.rank == mpi_master() and self._is_converged:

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

            ret_dict = {
                'eigenvalues': eigvals,
                'eigenvectors': eigvecs,
                'electric_transition_dipoles': trans_dipoles['electric'],
                'velocity_transition_dipoles': trans_dipoles['velocity'],
                'magnetic_transition_dipoles': trans_dipoles['magnetic'],
                'oscillator_strengths': oscillator_strengths,
                'rotatory_strengths': rotatory_strengths,
                'excitation_details': excitation_details,
                'number_of_states': self.nstates,
                'num_core': orbital_details['num_core'],
                'num_valence': orbital_details['num_valence'],
                'num_virtual': orbital_details['num_virtual'],
            }

            # NOTE: TddftOrbitalResponse takes the C-PCM settings of this
            # response from these results (rsp_results_solvation_sanity_check);
            # cpcm_optical_epsilon and non_equilibrium_solv are not in the SCF
            # results.
            if self._cpcm:
                ret_dict['solvation_model'] = self.solvation_model
                ret_dict['cpcm_optical_epsilon'] = self.cpcm_optical_epsilon
                ret_dict['non_equilibrium_solv'] = self.non_equilibrium_solv

            if self.save_solutions and final_h5_fname is not None:
                full_solutions_keys = [
                    '{:s}{:d}'.format(state_letter, s + 1)
                    for s in range(self.nstates)
                ]
                write_rsp_results_to_hdf5(
                    final_h5_fname,
                    {'full_solutions_keys': full_solutions_keys})

            # add rsp type
            ret_dict.update({'rsp_type': 'tda'})

            ret_dict['spin'] = self.spin

            if self.nto:
                ret_dict['nto_lambdas'] = nto_lambdas
                if self.nto_cubes:
                    ret_dict['nto_cubes'] = nto_cube_files

            if self.detach_attach_cubes:
                ret_dict['density_cubes'] = dens_cube_files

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
                    if key != 'eigenvectors'
                }
                write_rsp_results_to_hdf5(final_h5_fname, h5_ret_dict)

            self._print_results(ret_dict)

            return ret_dict

        elif self.rank != mpi_master() and self._is_converged:
            # non-master rank
            return {
                'eigenvalues': None,
                'eigenvectors': None,
            }

        else:
            # not converged
            return {}

    def _print_results(self, results):
        """
        Prints results to output stream. For triplet excited states only the
        excitation energies and the character of the excitations are printed:
        their transition moments are zero.

        :param results:
            The dictionary containing response results.
        """

        if self.spin != 'triplet':
            super()._print_results(results)
            return

        title = 'Triplet Excitation Energies'
        self.ostream.print_header(title.ljust(92))
        self.ostream.print_header(('-' * len(title)).ljust(92))
        for s, e in enumerate(results['eigenvalues']):
            valstr = 'Excited State {:>5s}: '.format('T' + str(s + 1))
            valstr += '{:15.8f} a.u. '.format(e)
            valstr += '{:12.5f} eV'.format(e * hartree_in_ev())
            self.ostream.print_header(valstr.ljust(92))
        self.ostream.print_blank()
        self.ostream.print_info(
            'Transition moments to triplet states are zero by spin ' +
            'symmetry (no spin-orbit coupling).')
        self.ostream.print_blank()

        self._print_excitation_details('Character of excitations:', results)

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

    def _gen_trial_vectors(self, molecule, orb_ene, nocc, n_excl_states=0):
        """
        Generates set of TDA trial vectors for given number of excited states
        by selecting primitive excitations with lowest approximate energies
        E_ai = e_a-e_i.

        :param molecule:
            The molecule.
        :param orb_ene:
            The orbital energies.
        :param nocc:
            The number of occupied orbitals.
        :param n_excl_states:
            Number of states to exclude. Useful for generating initial guess
            for a restarting calculation that requests more states.

        :return:
            The approximate diagonal of A and the trial vectors as columns on
            the master rank; None and None on the other ranks.
        """

        if self.rank == mpi_master():
            norb = orb_ene.shape[0]
            ea = orb_ene

            if self.core_excitation:
                excitations = [(i, a)
                               for i in range(self.num_core_orbitals)
                               for a in range(nocc, norb)]
                n_exc = self.num_core_orbitals * (norb - nocc)
            elif self.restricted_subspace:
                core_and_val_indices = list(range(
                    self.num_core_orbitals)) + list(
                        range(nocc - self.num_valence_orbitals, nocc, 1))
                excitations = [
                    (i, a)
                    for i in core_and_val_indices
                    for a in range(nocc, nocc + self.num_virtual_orbitals)
                ]
                n_exc = (self.num_core_orbitals +
                         self.num_valence_orbitals) * self.num_virtual_orbitals
            else:
                excitations = [
                    (i, a) for i in range(nocc) for a in range(nocc, norb)
                ]
                n_exc = nocc * (norb - nocc)

            excitation_energies = [ea[a] - ea[i] for i, a in excitations]

            w = {ia: w for ia, w in zip(excitations, excitation_energies)}

            diag_mat = np.array(excitation_energies)

            trial_mat = np.zeros((n_exc, 0))

            # number of excitations to be excluded from initial guess
            guess_excl_nstates = self._get_initial_guess_size_for_excitations(
                n_excl_states)

            # total number of excitations in initial guess
            guess_nstates = self._get_initial_guess_size_for_excitations(
                self.nstates)

            for i, a in sorted(w, key=w.get)[guess_excl_nstates:guess_nstates]:
                ia = excitations.index((i, a))
                trial_mat_single_col = np.zeros((n_exc, 1))
                trial_mat_single_col[ia, 0] = 1.0
                trial_mat = np.hstack((trial_mat, trial_mat_single_col))

            return diag_mat, trial_mat

        return None, None

    def _get_trans_densities(self, trial_mat, scf_results, molecule, basis):
        """
        Computes the transition densities.

        :param trial_mat:
            The matrix containing the Z vectors as columns.
        :param scf_results:
            The dictionary of results from converged SCF wavefunction.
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
            norb = scf_results['C_alpha'].shape[1]
            nvir = norb - nocc

            mo_occ, mo_vir = self._get_mo_occ_and_mo_vir(scf_results, nocc)

            tdens = []
            for k in range(trial_mat.shape[1]):
                if self.core_excitation:
                    mat = trial_mat[:, k].reshape(self.num_core_orbitals, nvir)
                    mat = np.matmul(mo_occ, np.matmul(mat, mo_vir.T))
                elif self.restricted_subspace:
                    mat = trial_mat[:, k].reshape(
                        self.num_core_orbitals + self.num_valence_orbitals,
                        self.num_virtual_orbitals)
                    mat = np.matmul(mo_occ, np.matmul(mat, mo_vir.T))
                else:
                    mat = trial_mat[:, k].reshape(nocc, nvir)
                    mat = np.matmul(mo_occ, np.matmul(mat, mo_vir.T))
                tdens.append(mat)
        else:
            tdens = None

        return tdens

    def _get_trans_density_factors(self, trial_mat, scf_results, molecule,
                                   basis):
        """
        Computes the transition densities as the factors they are made from.

        The density of a trial vector is C(occ) Z C(vir)^T. RI-JK takes it as
        factors: the exchange of a factorized density of rank k scales with the
        square of the basis times k, that of a density matrix with the cube of
        the basis. The occupied orbitals are the left factor of every density
        of the batch and are transformed once for all of it.

        :param trial_mat:
            The matrix containing the Z vectors as columns.
        :param scf_results:
            The dictionary of results from converged SCF wavefunction.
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
        norb = scf_results['C_alpha'].shape[1]
        nvir = norb - nocc

        mo_occ, mo_vir = self._get_mo_occ_and_mo_vir(scf_results, nocc)

        rights = []

        for k in range(trial_mat.shape[1]):
            if self.core_excitation:
                mat = trial_mat[:, k].reshape(self.num_core_orbitals, nvir)
            elif self.restricted_subspace:
                mat = trial_mat[:, k].reshape(
                    self.num_core_orbitals + self.num_valence_orbitals,
                    self.num_virtual_orbitals)
            else:
                mat = trial_mat[:, k].reshape(nocc, nvir)
            rights.append(np.matmul(mo_vir, mat.T))

        return (mo_occ, rights)

    def _get_sigmas(self, fock, scf_results, molecule, basis, trial_mat):
        """
        Computes the sigma vectors.

        :param fock:
            The Fock matrices of the trial vectors.
        :param scf_results:
            The dictionary of results from converged SCF wavefunction.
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
        norb = scf_results['C_alpha'].shape[1]
        nvir = norb - nocc

        mo_occ, mo_vir = self._get_mo_occ_and_mo_vir(scf_results, nocc)

        orb_ene = scf_results['E_alpha']

        sigma_vecs = []
        for fockind in range(len(fock)):
            # 2e contribution
            mat = fock[fockind].copy()
            mat = np.matmul(mo_occ.T, np.matmul(mat, mo_vir))
            # 1e contribution
            if self.core_excitation:
                cjb = trial_mat[:, fockind].reshape(self.num_core_orbitals,
                                                    nvir)
                mat += np.matmul(cjb, np.diag(orb_ene[nocc:]).T)
                mat -= np.matmul(np.diag(orb_ene[:self.num_core_orbitals]), cjb)
                sigma_vecs.append(mat.reshape(self.num_core_orbitals * nvir, 1))
            elif self.restricted_subspace:
                cjb = trial_mat[:, fockind].reshape(
                    self.num_core_orbitals + self.num_valence_orbitals,
                    self.num_virtual_orbitals)
                mat += np.matmul(
                    cjb,
                    np.diag(orb_ene[nocc:nocc + self.num_virtual_orbitals]).T)
                mat -= np.matmul(
                    np.diag(
                        np.concatenate(
                            (orb_ene[:self.num_core_orbitals],
                             orb_ene[nocc - self.num_valence_orbitals:nocc]))),
                    cjb)
                sigma_vecs.append(
                    mat.reshape(
                        (self.num_core_orbitals + self.num_valence_orbitals) *
                        self.num_virtual_orbitals, 1))
            else:
                cjb = trial_mat[:, fockind].reshape(nocc, nvir)
                mat += np.matmul(cjb, np.diag(orb_ene[nocc:]).T)
                mat -= np.matmul(np.diag(orb_ene[:nocc]), cjb)
                sigma_vecs.append(mat.reshape(nocc * nvir, 1))

        sigma_mat = sigma_vecs[0]
        for vec in sigma_vecs[1:]:
            sigma_mat = np.hstack((sigma_mat, vec))

        return sigma_mat

    def _comp_trans_dipoles(self, integrals, eigvals, eigvecs, mo_occ, mo_vir):
        """
        Computes transition dipole moments.

        :param integrals:
            The one-electron integrals.
        :param eigvals:
            The eigenvalues.
        :param eigvecs:
            The CI vectors.
        :param mo_occ:
            The occupied MO coefficients.
        :param mo_vir:
            The virtual MO coefficients.

        :return:
            The transition dipole moments.
        """

        transition_dipoles = {
            'electric': np.zeros((self.nstates, 3)),
            'velocity': np.zeros((self.nstates, 3)),
            'magnetic': np.zeros((self.nstates, 3))
        }

        sqrt_2 = math.sqrt(2.0)

        for s in range(self.nstates):
            exc_vec = eigvecs[:, s].reshape(mo_occ.shape[1], mo_vir.shape[1])
            trans_dens = sqrt_2 * np.linalg.multi_dot(
                [mo_occ, exc_vec, mo_vir.T])

            transition_dipoles['electric'][s, :] = np.array([
                np.vdot(trans_dens, integrals['electric_dipole'][d].T)
                for d in range(3)
            ])

            transition_dipoles['velocity'][s, :] = np.array([
                np.vdot(trans_dens, integrals['linear_momentum'][d].T)
                for d in range(3)
            ]) / (-eigvals[s])

            transition_dipoles['magnetic'][s, :] = np.array([
                np.vdot(trans_dens, integrals['magnetic_dipole'][d].T)
                for d in range(3)
            ])

        return transition_dipoles

    def get_nto(self, molecule, basis, scf_results, rsp_results, state_label):
        """
        Computes natural transition orbitals for a given excited state.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of results from converged SCF wavefunction.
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
        if 'eigenvectors' in rsp_results:
            if self.rank == mpi_master():
                eigvec = rsp_results['eigenvectors'][:, state_index - 1].copy()
            else:
                eigvec = None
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

            # Build transition density matrix in MO basis (TDA)
            t_mat = eigvec.reshape(mo_occ.shape[1], mo_vir.shape[1])

            nto_mo = self._compute_nto(t_mat, mo_occ, mo_vir)
        else:
            nto_mo = MolecularOrbitals()
        nto_mo = nto_mo.broadcast(self.comm, root=mpi_master())

        return nto_mo
