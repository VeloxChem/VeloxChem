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

from pathlib import Path
import numpy as np
import time

from .oneeints import compute_electric_dipole_integrals
from .riresponse import lend_ri
from .veloxchemlib import (mpi_master, bohr_in_angstrom, hartree_in_ev,
                           hartree_in_inverse_nm, hartree_in_wavenumber,
                           fine_structure_constant,
                           speed_of_light_in_vacuum_in_SI)
from .profiler import Profiler
from .cppsolver import ComplexResponseSolver
from .linearsolver import LinearSolver
from .nonlinearsolver import NonlinearSolver
from .distributedarray import DistributedArray
from .sanitychecks import (molecule_sanity_check, scf_results_sanity_check,
                           dft_and_ri_sanity_check,
                           nonlinear_response_environment_sanity_check)
from .errorhandler import assert_msg_critical
from .resultsio import write_results_to_hdf5
from .spectrumplot import plot_tpa_spectrum


class TpaDriverBase(NonlinearSolver):
    """
    Implements the isotropic cubic response driver for two-photon absorption
    (TPA).

    # vlxtag: RHF, TPA, CR

    :param comm:
        The MPI communicator.
    :param ostream:
        The output stream.

    Instance variables
        - is_converged: The flag for convergence.
        - frequencies: The frequencies.
        - comp: The gamma tensor components and their frequencies
          (get_comp).
        - damping: The damping parameter.
        - conv_thresh: The convergence threshold for the solver.
        - max_iter: The maximum number of solver iterations.
    """

    def __init__(self, comm, ostream):
        """
        Initializes the isotropic cubic response driver for two-photon
        absorption (TPA).
        """

        super().__init__(comm, ostream)

        # cpp settings
        self.frequencies = (0.0,)
        self.comp = None
        self.damping = 1000.0 / hartree_in_wavenumber()

        # input keywords
        self._input_keywords['response'].update({
            'frequencies': ('seq_range', 'frequencies'),
            'damping': ('float', 'damping parameter'),
        })

    def update_settings(self, rsp_dict, method_dict=None):
        """
        Updates response and method settings in TPA driver.

        :param rsp_dict:
            The dictionary of response input.
        :param method_dict:
            The dictionary of method settings.
        """

        if method_dict is None:
            method_dict = {}

        super().update_settings(rsp_dict, method_dict)

    def _get_tpa_type(self):
        """
        Gets the type of TPA calculation.

        :return:
            The TPA calculation type.
        """

        return None

    def compute(self, molecule, ao_basis, scf_results):
        """
        Computes the isotropic cubic response function for two-photon
        absorption

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.

        :return:
            A dictionary of the isotropic gamma ('gamma', keyed by
            (w, -w, w)), its T[4], T[3], X[3], A[3], X[2] and A[2] terms
            ('tpa_terms'), the frequencies, the TPA type and the cross-sections
            in GM, on the master rank; an empty dictionary on the other ranks.
        """

        if self.norm_thresh is None:
            self.norm_thresh = self.conv_thresh * 1.0e-6
        if self.lindep_thresh is None:
            self.lindep_thresh = self.conv_thresh * 1.0e-6

        # check molecule
        molecule_sanity_check(molecule, 'restricted', type(self).__name__)

        # check SCF results
        scf_results_sanity_check(self, scf_results)

        # reject unsupported environment settings inherited from SCF
        nonlinear_response_environment_sanity_check(self)

        # update checkpoint_file after scf_results_sanity_check
        if self.filename is not None and self.checkpoint_file is None:
            self.checkpoint_file = f'{self.filename}_rsp.h5'

        # check DFT and RI setup
        dft_and_ri_sanity_check(self, 'compute', 'nonlinear')

        profiler = Profiler({
            'timing': self.timing,
            'profiling': self.profiling,
            'memory_profiling': self.memory_profiling,
            'memory_tracing': self.memory_tracing,
        })

        if self.rank == mpi_master():
            self._print_header('Two-Photon Absorption Driver Setup')

        start_time = time.time()

        # Set before the RI-JK B vectors or the RI-J integrals are set up:
        # their budget keeps back the smallest batch of the nonlinear Fock
        # builds.
        self._set_ri_reserve_floor(molecule, ao_basis, scf_results)

        eri_dict = self._init_eri(molecule, ao_basis)

        dft_dict = self._init_dft(molecule, scf_results)

        if self.rank == mpi_master():
            S = scf_results['S']
            da = scf_results['D_alpha']
            mo = scf_results['C_alpha']
            d_a_mo = np.linalg.multi_dot([mo.T, S, da, S, mo])
            norb = mo.shape[1]
        else:
            d_a_mo = None
            norb = None
        d_a_mo = self.comm.bcast(d_a_mo, root=mpi_master())
        norb = self.comm.bcast(norb, root=mpi_master())

        # Computing first-order gradient vectors
        if self.rank == mpi_master():
            mu_dipole_mats = compute_electric_dipole_integrals(
                molecule, ao_basis)
            # Nonlinear response uses r instead of mu as the dipole operator
            dipole_mats = (mu_dipole_mats[0] * (-1.0),
                           mu_dipole_mats[1] * (-1.0),
                           mu_dipole_mats[2] * (-1.0))
        else:
            dipole_mats = tuple()

        operator = 'dipole'
        component = 'xyz'

        linear_solver = LinearSolver(self.comm, self.ostream)
        b_grad = linear_solver.get_complex_prop_grad(operator, component,
                                                     molecule, ao_basis,
                                                     scf_results)

        # This is a workaround for the sqrt(2) factor in the property gradient
        if self.rank == mpi_master():
            inv_sqrt_2 = 1.0 / np.sqrt(2.0)
            b_grad = list(b_grad)
            for ind in range(len(b_grad)):
                b_grad[ind] *= inv_sqrt_2
                # Nonlinear response uses r instead of mu as the dipole operator
                if operator == 'dipole':
                    b_grad[ind] *= -1.0

        # use python float
        self.frequencies = [float(x) for x in self.frequencies]

        # Storing the dipole integral matrices used for the X[3],X[2],A[3] and
        # A[2] contractions in MO basis
        if self.rank == mpi_master():
            v_grad = {
                (op, w): v for op, v in zip(component, b_grad)
                for w in self.frequencies
            }
            X = {
                'x': 2 * self.ao2mo(mo, dipole_mats[0]),
                'y': 2 * self.ao2mo(mo, dipole_mats[1]),
                'z': 2 * self.ao2mo(mo, dipole_mats[2])
            }
            self.comp = self.get_comp(self.frequencies)
        else:
            v_grad = None
            X = None
            self.comp = None
        X = self.comm.bcast(X, root=mpi_master())
        self.comp = self.comm.bcast(self.comp, root=mpi_master())

        # Computing the first-order response vectors (3 per frequency)
        Nb_drv = ComplexResponseSolver(self.comm, self.ostream)

        cpp_keywords = {
            'frequencies', 'damping', 'norm_thresh', 'lindep_thresh',
            'conv_thresh', 'max_iter', 'eri_thresh', 'timing',
            'memory_profiling', 'batch_size', 'restart', 'xcfun', 'grid_level',
            'potfile', 'electric_field', 'program_end_time', '_debug',
            '_block_size_factor',
            'ri_auxiliary_basis', 'xc_screening_threshold'
        }

        for key in cpp_keywords:
            setattr(Nb_drv, key, getattr(self, key))

        if self.checkpoint_file is not None:
            fpath = Path(self.checkpoint_file)
            fpath = fpath.with_name(fpath.stem)
            Nb_drv.checkpoint_file = str(fpath) + '_tpa_1.h5'

        with lend_ri(self, Nb_drv):
            Nb_results = Nb_drv.compute(molecule, ao_basis, scf_results, v_grad)

        self._is_converged = Nb_drv.is_converged

        Nx = Nb_results['solutions']
        Focks = {'Fb': Nb_results['focks']}

        # The first-order response vectors with negative frequency are
        # obtained from the first-order response vectors with positive
        # frequency by using flip_yz (see the article printed by _print_reference).

        for (op, w) in Focks['Fb']:

            # The first-order Fock matrices with positive and negative
            # frequencies are each other complex conjugates

            Fb_op_w = Focks['Fb'][(op, w)].get_full_vector()

            if self.rank == mpi_master():
                Fd_op_w = Fb_op_w.reshape(norb, norb).T.conj().reshape(-1)
            else:
                Fd_op_w = None

            Focks['Fb'][(op, w)] = DistributedArray(Fd_op_w, self.comm)

        profiler.check_memory_usage('1st CPP')

        # Computing the third-order gradient and also the contractions of
        # A[3] and A[2] which formally are not part of the third-order gradient
        # but which are used for the cubic response function

        tpa_dict = self.compute_tpa_components(Focks, X, d_a_mo, Nx, self.comp,
                                               scf_results, molecule, ao_basis,
                                               profiler, eri_dict, dft_dict)

        valstr = '*** Time spent in TPA calculation: {:.2f} sec ***'.format(
            time.time() - start_time)
        self.ostream.print_header(valstr)
        self.ostream.print_blank()
        self.ostream.flush()

        profiler.end(self.ostream)

        # The RI memory check of this driver's own Fock builds; the solvers
        # it drives print their own.
        self._print_ri_memory_check()

        self._release_freed_memory()

        if self.rank == mpi_master() and self.filename is not None:
            self._write_final_hdf5(self.filename, tpa_dict)

        return tpa_dict

    def compute_tpa_components(self, Focks, X, d_a_mo, Nx, track,
                               scf_results, molecule, ao_basis, profiler,
                               eri_dict, dft_dict):
        """
        Computes all the relevant terms to third-order isotropic gradient

        :param Focks:
            The Fock matrices of the first-order response vectors, from the
            first complex response solver ('Fb').
        :param X:
            A dictionary of matrices containing all the dipole integrals
        :param d_a_mo:
            The SCF density in MO basis
        :param Nx:
            A dictionary containing all the response vectors in distributed form
        :param track:
            A list that contains all the information about which γ components
            and at what freqs they are to be computed
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis.
        :param profiler:
            The profiler.
        :param eri_dict:
            The dictionary containing ERI information
        :param dft_dict:
            The dictionary containing DFT information

        :return:
            The results dictionary that compute returns, on the master rank;
            an empty dictionary on the other ranks.
        """

        if self.rank == mpi_master():
            mo = scf_results['C_alpha']
            F0 = np.linalg.multi_dot([mo.T, scf_results['F_alpha'], mo])
            norb = mo.shape[1]
        else:
            mo = None
            F0 = None
            norb = None
        F0 = self.comm.bcast(F0, root=mpi_master())
        norb = self.comm.bcast(norb, root=mpi_master())

        nocc = molecule.number_of_alpha_occupied_orbitals(ao_basis)

        # computing all compounded first-order densities
        density_list1, density_list2, density_list3 = self.get_densities(
            self.frequencies, Nx, mo, nocc, norb)

        profiler.check_memory_usage('1st densities')

        fock_profiler = Profiler({
            'timing': self.timing,
            'profiling': self.profiling,
            'memory_profiling': self.memory_profiling,
            'memory_tracing': self.memory_tracing,
        })

        # computing the compounded first-order Fock matrices
        fock_dict = self.get_fock_dict(self.frequencies, density_list1, density_list2,
                                       density_list3, F0, mo, molecule,
                                       ao_basis, eri_dict, dft_dict,
                                       fock_profiler)

        fock_profiler.end(self.ostream)

        profiler.check_memory_usage('1st Focks')

        fock_dict.update(Focks)
        e4_dict = self.get_e4(self.frequencies, Nx, fock_dict, nocc, norb)

        profiler.check_memory_usage('E[4]')

        # computing all the compounded second-order response vectors and
        # extracting some of the second-order Fock matrices from the subspace
        (Nxy_dict, Focks_xy) = self.get_Nxy(self.frequencies, d_a_mo, X, fock_dict, Nx, nocc,
                                            norb, molecule, ao_basis,
                                            scf_results)

        profiler.check_memory_usage('2nd CPP')

        # computing all second-order compounded densities based on the
        # second-order response vectors
        density_list_two1, density_list_two2 = self.get_densities_II(
            self.frequencies, Nx, Nxy_dict, mo, nocc, norb)

        profiler.check_memory_usage('2nd densities')

        fock_profiler_two = Profiler({
            'timing': self.timing,
            'profiling': self.profiling,
            'memory_profiling': self.memory_profiling,
            'memory_tracing': self.memory_tracing,
        })

        # computing the remaining second-order Fock matrices from the
        # second-order densities
        fock_dict_two = self.get_fock_dict_II(self.frequencies, density_list_two1,
                                              density_list_two2, mo, molecule,
                                              ao_basis, eri_dict, dft_dict,
                                              fock_profiler_two)

        fock_profiler_two.end(self.ostream)

        profiler.check_memory_usage('2nd Focks')

        # Adding the Fock matrices extracted from the second-order response
        # vector subspace to the fock_dict's.
        fock_dict_two.update(Focks_xy)

        # computing the compounded E[3] contractions for the isotropic
        # cubic response function
        e3_dict = self.get_e3(self.frequencies, Nx, Nxy_dict, fock_dict, fock_dict_two, nocc,
                              norb)

        profiler.check_memory_usage('E[3]')

        # computing the X[3],A[3],X[2],A[2] contractions for the isotropic
        # cubic response function
        other_dict = self.get_other_terms(self.frequencies, track, X, Nx, Nxy_dict, d_a_mo,
                                          nocc, norb)

        profiler.check_memory_usage('X[3],A[3],X[2],A[2]')

        # Combining all the terms to evaluate the isotropic cubic response
        # function. For full and reduced TPA, see the article printed by _print_reference.

        t4_dict = self.get_t4(self.frequencies, e4_dict, Nx, self.comp, d_a_mo,
                              nocc, norb)
        t3_dict = self.get_t3(self.frequencies, e3_dict, Nx, self.comp, nocc,
                              norb)

        profiler.check_memory_usage('T[4],T[3]')

        ret_dict = {}

        if self.rank == mpi_master():
            gamma = {}

            for w in self.frequencies:
                sum_val = t3_dict[(w, -w, w)]
                if t4_dict is not None:
                    sum_val += t4_dict[(w, -w, w)]
                for key, val in other_dict.items():
                    sum_val += val[(w, -w, w)]
                gamma[(w, -w, w)] = sum_val

            ret_dict.update({
                'tpa_terms': {},
                'gamma': gamma,
                'frequencies': np.array(self.frequencies),
                'tpa_type': self._get_tpa_type(),
            })

            # add rsp type
            ret_dict.update({'rsp_type': 'tpa'})

            ret_dict['tpa_terms'].update(other_dict)
            ret_dict['tpa_terms'].update({
                't4_dict': t4_dict,
                't3_dict': t3_dict,
            })

            tpa_spectrum = self.get_spectrum(ret_dict, 'au')
            assert_msg_critical(
                list(tpa_spectrum['x_data']) == [w for w in self.frequencies if w != 0.0],
                'TpaDriverBase: spectrum x_data must match nonzero frequencies')
            assert_msg_critical(
                '[GM]' in tpa_spectrum['y_label'],
                'TpaDriverBase: Invalid unit in TPA spectrum y_label')
            ret_dict.update({
                'cross_sections': np.array(tpa_spectrum['y_data'])
            })

            self.print_results(ret_dict, section='all')

        profiler.check_memory_usage('End of TPA')

        return ret_dict

    def get_densities(self, wi, Nx, mo, nocc, norb):
        """
        Computes the compounded densities needed for the compounded Fock
        matrices F^{σ},F^{λ+τ},F^{σλτ} used for the isotropic cubic response
        function

        :param wi:
            A list of the frequencies
        :param Nx:
            A dictionary with all the first-order response vectors in distributed form
        :param mo:
            A matrix containing the MO coefficients
        :param nocc:
            Number of occupied orbitals
        :param norb:
            Number of orbitals

        :return:
            The one-, two- and three-time transformed compounded densities,
            as distributed arrays (compute_tpa_components unpacks three).
        """

        return None

    def get_fock_dict(self, wi, density_list, F0, mo, molecule, ao_basis,
                      eri_dict, dft_dict, profiler):
        """
        Computes the compounded Fock matrices F^{σ},F^{λ+τ},F^{σλτ} used for the
        isotropic cubic response function

        :param wi:
            A list of the frequencies
        :param density_list:
            A list of transformed compounded densities
        :param F0:
            The Fock matrix in MO basis
        :param mo:
            A matrix containing the MO coefficients
        :param molecule:
            The molecule
        :param ao_basis:
            The AO basis set
        :param eri_dict:
            The dictionary containing ERI information
        :param dft_dict:
            The dictionary containing DFT information
        :param profiler:
            The profiler.

        :return:
            A dictionary of compounded first-order Fock matrices
        """

        return None

    def get_e4(self, wi, kX, fo, nocc, norb):
        """
        Contracts E[4]NxNyNz for the isotropic cubic response function. Takes
        the Fock matrices from fock_dict and contracts them with the response
        vectors.

        :param wi:
            A list of freqs
        :param kX:
            A dict of the single index response matrices
        :param fo:
            A dictionary of transformed Fock matrices from fock_dict
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals

        :return:
            A dictionary of compounded E[4] tensors for the isotropic cubic
            response function for TPA
        """

        return None

    def get_Nxy(self, w, d_a_mo, X, fock_dict, kX, nocc, norb, molecule,
                ao_basis, scf_results):
        """
        Computes all the second-order response vectors needed for the isotropic
        cubic response computation

        :param w:
            A list of all the frequencies
        :param d_a_mo:
            The density matrix in MO basis
        :param X:
            Dipole integrals
        :param fock_dict:
            A dictionary containing all the Fock matrices
        :param kX:
            A dictionary containing all the response matrices
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The number of total orbitals
        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.

        :return:
            The second-order response vectors and their Fock matrices, from
            the second complex response solver
        """

        return None

    def get_densities_II(self, wi, Nx, Nxy, mo, nocc, norb):
        """
        Computes the compounded densities needed for the compounded
        second-order Fock matrices used for the isotropic cubic response
        function

        :param wi:
            A list of the frequencies
        :param Nx:
            A dictionary with all the first-order response vectors in
            distributed form
        :param Nxy:
            A dict of the two index response vectors in distributed form
        :param mo:
            A matrix containing the MO coefficients
        :param nocc:
            Number of occupied orbitals
        :param norb:
            Number of orbitals

        :return:
            The one-time and two-time transformed compounded densities, as
            distributed arrays (compute_tpa_components unpacks two).
        """

        return None

    def get_fock_dict_II(self, wi, density_list, mo, molecule, ao_basis,
                         eri_dict, dft_dict, profiler):
        """
        Computes the compounded second-order Fock matrices used for the
        isotropic cubic response function

        :param wi:
            A list of the frequencies
        :param density_list:
            A list of transformed compounded densities
        :param mo:
            A matrix containing the MO coefficients
        :param molecule:
            The molecule
        :param ao_basis:
            The AO basis set
        :param eri_dict:
            The dictionary containing ERI information
        :param dft_dict:
            The dictionary containing DFT information
        :param profiler:
            The profiler.

        :return:
            A dictionary of compounded second-order Fock matrices
        """

        return None

    def get_e3(self, wi, Nx, Nxy, fo, fo2, nocc, norb):
        """
        Contracts E[3]

        :param wi:
            A list of freqs
        :param Nx:
            A dict of the single index response vectors in distributed form
        :param Nxy:
            A dict of the two index response vectors in distributed form
        :param fo:
            A dictionary of transformed Fock matrices from fock_dict
        :param fo2:
            A dictionary of transformed Fock matrices from fock_dict_two
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals

        :return:
            A dictionary of compounded E[3] tensors for the isotropic cubic
            response function for TPA
        """

        return None

    def get_other_terms(self, wi, track, X, Nx, Nxy, da, nocc, norb):
        """
        Computes the terms involving X[3],A[3],X[2],A[2] in the isotropic cubic
        response function

        :param wi:
            A list containing all the frequencies
        :param track:
            A list that contains information about what γ components that are
            to be computed and which freqs
        :param X:
            A dictionary with all the property integral matrices
        :param Nx:
            A dictionary with all the response vectors in distributed form
        :param Nxy:
            A dictionary containing all the two-index response vectors in
            distributed form
        :param da:
            The SCF density matrix in MO basis
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals

        :return:
            A dictionary of final X[2],A[2] contraction values
        """

        return None

    def get_t4(self, wi, e4_dict, Nx, track, da, nocc, norb):
        """
        Computes the contraction of the E[4] tensor with that of the S[4] and
        R[4] tensors to return the contraction of T[4] as a dictionary of
        vectors. T[4]NxNyNz = (E^[4]-ω_1S^[4]-ω_1S^[4]-ω_3S^[4]-γiR^[4])

        :param wi:
            A list of all the freqs
        :param e4_dict:
            A dictionary of all the E[4] contraction
        :param Nx:
            A dictionary containing all the response vectors in distributed form
        :param track:
            A list containing information about all the γ components that are to
            be computed
        :param da:
            The SCF density matrix in MO basis
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals

        :return:
            A dictionary of final T[4] contraction values
        """

        return None

    def get_t3(self, freqs, e3_dict, Nx, track, nocc, norb):
        """
        Computes the T[3] contraction, for HF S[3] = 0, R[3] = 0 such that
        the T[3] contraction for the isotropic cubic response function in terms
        of compounded Fock matrices is given as:

                             [(ζ_{α}^{σσ} + ζ_{α}^{λλ+ττ} + f_{α}^{λσ,τ})_is]
        t3term = Σ_{α} N_{α} [(ζ_{α}^{σσ} + ζ_{α}^{λλ+ττ} + f_{α}^{λσ,τ})_si]

        For more details, see the article printed by _print_reference.

        :param freqs:
            List of frequencies of the perturbations
        :param e3_dict:
            A dictionary that contains the contractions of E[3]
        :param Nx:
            A dictionary containing all the response vectors in distributed form
        :param track:
            A list containing information about what tensor components that are
            being computed
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals

        :return:
            A dictionary of the final values for the NaT[3]NxNyz contractions
        """

        t3_term = {}

        for i in range(len(freqs)):
            w = float(track[i * (len(track) // len(freqs))].split(",")[1])

            na_x = ComplexResponseSolver.get_full_solution_vector(Nx[('x', w)])
            na_y = ComplexResponseSolver.get_full_solution_vector(Nx[('y', w)])
            na_z = ComplexResponseSolver.get_full_solution_vector(Nx[('z', w)])

            if self.rank == mpi_master():

                t3val = (np.dot(na_x, e3_dict['f_iso_x'][w]) +
                         np.dot(na_y, e3_dict['f_iso_y'][w]) +
                         np.dot(na_z, e3_dict['f_iso_z'][w]))

                t3_term[(w, -w, w)] = 1. / 15 * t3val

        return t3_term

    def get_x3_a3(self, inp_dict, da, nocc, norb):
        """
        Computes X[3] and A[3] contributions.

        :param inp_dict:
            A dictionary containing input data for computing X[3] and A[3].
        :param da:
            The SCF density matrix in MO basis
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals

        :return:
            A dictionary containing frequencies, X[3] and A[3].
        """

        return None

    def get_x2_a2(self, inp_dict, da, nocc, norb):
        """
        Computes X[2] and A[2] contributions.

        :param inp_dict:
            A dictionary containing input data for computing X[2] and A[2].
        :param da:
            The SCF density matrix in MO basis
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals

        :return:
            A dictionary containing frequencies, X[2] and A[2].
        """

        na_x2_nyz = 0.0
        nx_a2_nyz = 0.0

        w = inp_dict['freq']
        A = inp_dict['A']

        Na = ComplexResponseSolver.get_full_solution_vector(inp_dict['Na'])

        if inp_dict['flag'] == 'CD':
            Ncd = ComplexResponseSolver.get_full_solution_vector(inp_dict['Ncd'])
            Nb = ComplexResponseSolver.get_full_solution_vector(inp_dict['Nb'])

        elif inp_dict['flag'] == 'BD':
            Nbd = ComplexResponseSolver.get_full_solution_vector(inp_dict['Nbd'])
            Nc = ComplexResponseSolver.get_full_solution_vector(inp_dict['Nc'])

        if self.rank == mpi_master():

            if inp_dict['flag'] == 'CD':
                kcd = self.complex_lrvec2mat(Ncd, nocc, norb)
                kb = self.complex_lrvec2mat(Nb, nocc, norb)
                B = inp_dict['B']

                na_x2_nyz += np.dot(Na.T,
                                    self._x2_contract(kcd, B, da, nocc, norb))
                nx_a2_nyz += np.dot(self._a2_contract(kb, A, da, nocc, norb),
                                    Ncd)
                nx_a2_nyz += np.dot(self._a2_contract(kcd, A, da, nocc, norb),
                                    Nb)

            elif inp_dict['flag'] == 'BD':
                Nc = self.flip_yz(Nc)
                kbd = self.complex_lrvec2mat(Nbd, nocc, norb)
                kc = self.complex_lrvec2mat(Nc, nocc, norb)
                C = inp_dict['C']

                na_x2_nyz += np.dot(Na.T,
                                    self._x2_contract(kbd, C, da, nocc, norb))
                nx_a2_nyz += np.dot(self._a2_contract(kc, A, da, nocc, norb),
                                    Nbd)
                nx_a2_nyz += np.dot(self._a2_contract(kbd, A, da, nocc, norb),
                                    Nc)

            return {
                'key': (w, -w, w),
                'x2': -(1. / 15) * na_x2_nyz,
                'a2': -(1. / 15) * nx_a2_nyz,
            }

        else:
            return {}

    def _get_gamma_title(self):
        """
        Gets the gamma-table title for the current TPA driver.

        :return:
            The title for gamma output.
        """

        return 'Isotropic Average of gamma Tensor at Given Frequencies'

    def _write_final_hdf5(self, fname, results):
        """
        Writes gamma-based TPA results to the specified HDF5 file.

        :param fname:
            Name of the HDF5 file.
        :param results:
            The results dictionary returned by compute().
        """

        if not fname:
            return

        fpath = Path(fname)
        if fpath.suffix != '.h5':
            fpath = fpath.with_suffix('.h5')

        if not fpath.is_file():
            return

        write_results_to_hdf5(str(fpath),
                              'rsp',
                              results,
                              value_label='response result')

    def _get_summary_title(self):
        """
        Gets the summary-table title for the current TPA driver.

        :return:
            The title for summary output.
        """

        return 'TPA Summary'

    def _print_note(self):
        """
        Prints any driver-specific note before detailed TPA output.
        """

        return None

    def _print_reference(self, width):
        """
        Prints the literature reference for TPA output.

        :param width:
            The width of the output.
        """

        title = 'Reference: '
        title += 'K. Ahmadzadeh, M. Scott, M. Brand, O. Vahtras, X. Li, '
        self.ostream.print_header(title.ljust(width))
        title = 'Z. Rinkevicius, and P. Norman, '
        title += 'J. Chem. Phys. 154, 024111 (2021)'
        self.ostream.print_header(title.ljust(width))
        self.ostream.print_blank()

    def _print_summary(self, rsp_results):
        """
        Prints a compact summary of gamma-based TPA results.

        :param rsp_results:
            A dictionary containing the results of response calculation.
        """

        width = 82
        gamma = rsp_results['gamma']
        freqs = rsp_results['frequencies']
        cross_sections = rsp_results['cross_sections']

        self.ostream.print_blank()
        title = self._get_summary_title()
        self.ostream.print_header(title)
        self.ostream.print_header('=' * (len(title) + 2))
        self.ostream.print_blank()

        header = '{:>15s}{:>20}{:>20}{:>24s}'.format(
            'Photon Energy', 'Re(gamma)', 'Im(gamma)',
            'TPA cross-section')
        self.ostream.print_header(header.ljust(width))
        self.ostream.print_header('-' * width)

        # zero frequency: only print gamma
        if 0.0 in freqs:
            w = 0.0
            gamma_value = gamma[(w, -w, w)]
            cross_section_str = ''
            line = '{:>12.5f} eV{:>20.8f}{:>20.8f}{:>24s}'.format(
                w * hartree_in_ev(), gamma_value.real, gamma_value.imag,
                cross_section_str)
            self.ostream.print_header(line.ljust(width))

        # nonzero frequency sanity check
        nonzero_freqs = [w for w in freqs if w != 0.0]
        assert_msg_critical(
            len(nonzero_freqs) == len(cross_sections),
            'TpaDriverBase._print_summary: Inconsistent size in nonzero frequencies and cross sections')

        # nonzero frequency: only print gamma and spectrum
        for w, cross_sec in zip(nonzero_freqs, cross_sections):
            gamma_value = gamma[(w, -w, w)]
            cross_section_str = '{:.8f} GM'.format(cross_sec)
            line = '{:>12.5f} eV{:>20.8f}{:>20.8f}{:>24s}'.format(
                w * hartree_in_ev(), gamma_value.real, gamma_value.imag,
                cross_section_str)
            self.ostream.print_header(line.ljust(width))

        self.ostream.print_blank()

    def print_results(self, rsp_results, section='all'):
        """
        Prints the selected sections of TPA results.

        :param rsp_results:
            A dictionary containing the results of response calculation.
        :param section:
            Section label.
        """

        section = section.lower()
        valid_sections = ('summary', 'note', 'gamma', 'reference', 'spectrum',
                          'all')
        assert_msg_critical(
            section in valid_sections,
            'TpaDriverBase.print_results: Invalid section label.')

        if section in ['summary', 'all']:
            self._print_summary(rsp_results)
        if section in ['note', 'all']:
            self._print_note()
        if section in ['reference', 'all']:
            width = len('{:<8s}{:>14s}{:>21s}{:>22s}'.format(
                '', 'Photon Energy', 'Real', 'Imaginary'))
            self._print_reference(width)

        self.ostream.print_blank()
        self.ostream.flush()

    def plot_spectrum(self,
                      rsp_results,
                      x_unit='ev',
                      ax=None,
                      interpolate=True,
                      show_points=True):
        """
        Plots the gamma-based TPA cross-section spectrum.

        :param rsp_results:
            A dictionary containing the results of TPA calculation.
        :param x_unit:
            The unit of x-axis. Either 'au', 'ev', or 'nm'.
        :param ax:
            The matplotlib axis to plot on. If None, a new figure is created.
        :param interpolate:
            If True, use a smooth cubic interpolation when enough points are
            available.
        :param show_points:
            If True, show the discrete computed cross sections as markers.

        :return:
            The matplotlib axis object when ``ax`` is provided, otherwise
            ``None``.
        """

        spectrum = self.get_spectrum(rsp_results, x_unit)
        plotted_ax = plot_tpa_spectrum(spectrum,
                                       ax=ax,
                                       interpolate=interpolate,
                                       show_points=show_points)

        return plotted_ax if ax is not None else None

    def get_comp(self, freqs):
        """
        Makes a list of all the gamma tensor components that are to be computed
        for printing purposes and for the contraction of X[3],X[2],A[3],A[2]

        :param freqs:
            A list of all the frequencies for the TPA calculation

        :return:
            A list of gamma tensors components included in the isotropic cubic
            response with their corresponding frequencies
        """

        comp_iso = []
        spat_A = 'xyz'

        for w in freqs:
            w_key = '{},{},{}'.format(w, -w, w)
            for b in spat_A:
                for a in spat_A:
                    aabb = '{}{}{}{}'.format(a, a, b, b)
                    abab = '{}{}{}{}'.format(a, b, a, b)
                    abba = '{}{}{}{}'.format(a, b, b, a)
                    comp_iso.append(aabb + ',' + w_key)
                    comp_iso.append(abab + ',' + w_key)
                    comp_iso.append(abba + ',' + w_key)

        return sorted(comp_iso, key=comp_iso.index)

    def phi(self, kA, kB, Fb, F0):
        """
        Returns a matrix used for the E[3] contraction

        :param kA:
            First-order or Second-order response matrix
        :param kB:
            First-order or Second-order response matrix
        :param Fb:
            First-order or Second-order perturbed Fock matrix
        :param F0:
            SCF Fock matrix

        :return:
            Returns a matrix
        """

        return self.commut(kA, self.commut(kB, F0) + 3 * Fb)

    def _print_component(self, label, freq, value, width):
        """
        Prints TPA component.

        :param label:
            The label
        :param freq:
            The frequency
        :param value:
            The complex value
        :param width:
            The width for the output
        """

        w_str = '{:<9s} {:12.4f} {:20.8f} {:20.8f}j'.format(
            label, freq, value.real, value.imag)
        self.ostream.print_header(w_str.ljust(width))

    @staticmethod
    def get_spectrum(rsp_results, x_unit):
        """
        Gets two-photon absorption spectrum.

        :param rsp_results:
            A dictionary containing the results of response calculation.
        :param x_unit:
            The unit of x-axis.

        :return:
            A dictionary containing photon energies and TPA cross-sections.
        """

        assert_msg_critical(
            x_unit.lower() in ['au', 'ev', 'nm'],
            'TpaDriverBase.get_spectrum: x_unit should be au, ev or nm')

        au2ev = hartree_in_ev()
        auxnm = 1.0 / hartree_in_inverse_nm()

        # conversion factor for TPA cross-sections in GM
        # * a0 in cm
        # * c in cm/s
        # * broadening parameter not included in au2gm
        alpha = fine_structure_constant()
        a0_in_cm = bohr_in_angstrom() * 1.0e-8
        c_in_cm_per_s = speed_of_light_in_vacuum_in_SI() * 100.0
        au2gm = (4.0 * np.pi**2 * alpha * a0_in_cm**5) / c_in_cm_per_s * 1.0e+50

        gamma = rsp_results['gamma']

        spectrum = {'x_data': [], 'y_data': []}

        if x_unit.lower() == 'au':
            spectrum['x_label'] = 'Photon energy [a.u.]'
        elif x_unit.lower() == 'ev':
            spectrum['x_label'] = 'Photon energy [eV]'
        elif x_unit.lower() == 'nm':
            spectrum['x_label'] = 'Wavelength [nm]'

        spectrum['y_label'] = 'TPA cross-section [GM]'

        freqs = rsp_results['frequencies']

        for w in freqs:
            if w == 0.0:
                continue

            if x_unit.lower() == 'au':
                spectrum['x_data'].append(w)
            elif x_unit.lower() == 'ev':
                spectrum['x_data'].append(au2ev * w)
            elif x_unit.lower() == 'nm':
                spectrum['x_data'].append(auxnm / w)

            cross_section_in_GM = gamma[(w, -w, w)].imag * w**2 * au2gm

            spectrum['y_data'].append(cross_section_in_GM)

        return spectrum

    def _print_spectrum(self, spectrum, width):
        """
        Prints two-photon absorption spectrum.

        :param spectrum:
            The spectrum.
        :param width:
            The width of the output.
        """

        self.ostream.print_blank()

        title = 'Two-Photon Absorption Spectrum'
        self.ostream.print_header(title)
        self.ostream.print_header('=' * (len(title) + 2))
        self.ostream.print_blank()

        if len(self.frequencies) == 1 and self.frequencies[0] == 0.0:
            text = '*** No two-photon absorption spectrum at zero frequency.'
            self.ostream.print_header(text.ljust(width))
            self.ostream.print_blank()
            return

        assert_msg_critical(
            '[a.u.]' in spectrum['x_label'],
            'TpaDriverBase._print_spectrum: Invalid unit in x_label')
        assert_msg_critical(
            '[GM]' in spectrum['y_label'],
            'TpaDriverBase._print_spectrum: Invalid unit in y_label')

        title = '{:<22s}{:<22s}{:>18s}'.format('Photon Energy[a.u.]',
                                               'Photon Energy[eV]',
                                               'TPA cross-section[GM]')
        self.ostream.print_header(title.ljust(width))
        self.ostream.print_header(('-' * len(title)).ljust(width))

        for w, cross_section in zip(spectrum['x_data'], spectrum['y_data']):
            output = '{:<22.4f}{:<22.5f}{:>13.8f}'.format(
                w, w * hartree_in_ev(), cross_section)
            self.ostream.print_header(output.ljust(width))

        self.ostream.print_blank()
        self.ostream.flush()
