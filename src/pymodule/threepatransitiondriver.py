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
from pathlib import Path
import numpy as np
import time
import sys


from .oneeints import compute_electric_dipole_integrals
from .riresponse import lend_ri
from .rijkresponse import initialize_ri_jk
from .rijkresponse import ri_jk_general_factors
from .veloxchemlib import (mpi_master, bohr_in_angstrom, hartree_in_ev,
                           hartree_in_inverse_nm, hartree_in_wavenumber,
                           fine_structure_constant, speed_of_light_in_vacuum_in_SI)
from .profiler import Profiler
from .outputstream import OutputStream, format_float
from .cppsolver import ComplexResponseSolver
from .linearsolver import LinearSolver
from .nonlinearsolver import NonlinearSolver
from .distributedarray import DistributedArray
from .sanitychecks import (molecule_sanity_check, scf_results_sanity_check,
                           dft_and_ri_sanity_check,
                           nonlinear_response_environment_sanity_check)
from .checkpoint import (check_distributed_focks, read_distributed_focks,
                         write_distributed_focks)
from .lreigensolver import LinearResponseEigenSolver
from .firstorderprop import FirstOrderProperties
from .resultsio import write_results_to_hdf5
from .errorhandler import assert_msg_critical
from .spectrumplot import plot_threepa_transition_spectrum


class ThreePATransitionDriver(NonlinearSolver):
    """
    Implements a general quadratic response driver.

    :param comm:
        The MPI communicator.
    :param ostream:
        The output stream.

    Instance variables
        - is_converged: The flag for convergence.
        - lindep_thresh: The threshold for removing linear dependence in the
          trial vectors.
        - conv_thresh: The convergence threshold for the solver.
        - max_iter: The maximum number of solver iterations.
        - a_components: Cartesian components of the A operator.
        - b_components: Cartesian components of the B operator.
        - c_components: Cartesian components of the C operator.
    """

    def __init__(self, comm=None, ostream=None):
        """
        Initializes the three-photon absorption driver.
        """

        if comm is None:
            comm = MPI.COMM_WORLD

        if ostream is None:
            if comm.Get_rank() == mpi_master():
                ostream = OutputStream(sys.stdout)
            else:
                ostream = OutputStream(None)

        super().__init__(comm, ostream)

        # cpp settings
        self.damping = 0.0

        # 3pa transition settings
        self.nstates = 3

        # input keywords
        self._input_keywords['response'].update({
            'nstates': ('int', 'number of excited states'),
        })

    def _write_final_hdf5(self, fname, results):
        """
        Writes 3PA transition results to the specified HDF5 file.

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

    def update_settings(self, rsp_dict, method_dict=None):
        """
        Updates response and method settings

        :param rsp_dict:
            The dictionary of response input.
        :param method_dict:
            The dictionary of method settings.
        """

        if method_dict is None:
            method_dict = {}

        super().update_settings(rsp_dict, method_dict)

    def _get_nonlinear_fock_modes(self):
        """
        Gets the modes of the nonlinear Fock builds this driver makes.

        :return:
            A tuple of modes.
        """

        return ('3pa', '3pa_ii')

    def compute(self, molecule, ao_basis, scf_results):
        """
        Computes the 3PA transition moments and strengths.

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.

        :return:
            A dictionary containing the 3PA transition results on the master
            rank, and None on the other ranks.
        """

        if self.norm_thresh is None:
            self.norm_thresh = self.conv_thresh * 1.0e-6
        if self.lindep_thresh is None:
            self.lindep_thresh = self.conv_thresh * 1.0e-6

        # The transition moments are residues of the undamped response.
        assert_msg_critical(
            self.damping == 0.0,
            f'{type(self).__name__}: damping should be zero')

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
            'timing': False,
            'profiling': self.profiling,
            'memory_profiling': self.memory_profiling,
            'memory_tracing': self.memory_tracing,
        })

        if self.rank == mpi_master():
            self._print_header('3PA Transition Driver Setup')

        start_time = time.time()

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
        linear_solver = LinearSolver(self.comm, self.ostream)
        a_grad = linear_solver.get_complex_prop_grad(operator, 'xyz', molecule,
                                                     ao_basis, scf_results)

        b_grad = linear_solver.get_complex_prop_grad(operator, 'xyz', molecule,
                                                     ao_basis, scf_results)

        if self.rank == mpi_master():
            inv_sqrt_2 = 1.0 / np.sqrt(2.0)

            a_grad = list(a_grad)
            for ind in range(len(a_grad)):
                a_grad[ind] *= inv_sqrt_2
                # Nonlinear response uses r instead of mu as the dipole operator
                if operator == 'dipole':
                    a_grad[ind] *= -1.0

            b_grad = list(b_grad)
            for ind in range(len(b_grad)):
                b_grad[ind] *= inv_sqrt_2
                # Nonlinear response uses r instead of mu as the dipole operator
                if operator == 'dipole':
                    b_grad[ind] *= -1.0

        # Set before the RI-JK B vectors or the RI-J integrals are set up:
        # their budget keeps back the smallest batch of the nonlinear Fock
        # builds.
        self._set_ri_reserve_floor(molecule, ao_basis, scf_results)

        # The RI-JK B vectors are formed before the solvers this driver drives
        # are made and lent to each of them (riresponse.lend_ri), rather than
        # formed by each. The integral setup in compute_cubic_components uses
        # them again.
        #
        # NOTE: not gated on _uses_ri_jk(), for the reason given in
        # NonlinearSolver._init_eri.
        if self.ri_jk and not self._ri_fallback:
            initialize_ri_jk(self, molecule, ao_basis)

        rpa_drv = LinearResponseEigenSolver(self.comm, self.ostream)
        rpa_drv.nonlinear = True

        rpa_keywords = [
            'nstates', 'norm_thresh', 'lindep_thresh', 'conv_thresh',
            'max_iter', 'eri_thresh', 'timing', 'memory_profiling',
            'batch_size', 'restart', 'xcfun', 'grid_level', 'potfile',
            'electric_field', 'program_end_time', '_debug', '_block_size_factor',
            'ri_auxiliary_basis', 'xc_screening_threshold'
        ]

        for key in rpa_keywords:
            setattr(rpa_drv, key, getattr(self, key))

        if self.checkpoint_file is not None:
            fpath = Path(self.checkpoint_file)
            fpath = fpath.with_name(fpath.stem)
            rpa_drv.checkpoint_file = str(fpath) + '_3patrans_1_rpa.h5'

        with lend_ri(self, rpa_drv):
            rpa_results = rpa_drv.compute(molecule, ao_basis, scf_results)

        excitation_details = rpa_results['excitation_details']
        oscillator_strengths = rpa_results['oscillator_strengths']
        elec_trans_dipoles = rpa_results['electric_transition_dipoles']

        Xf = {}
        inv_sqrt_2 = 1.0 / np.sqrt(2.0)
        for i in range(self.nstates):
            Xf[i] = DistributedArray(
                -inv_sqrt_2 * rpa_results['eigenvectors_distributed'][i].data,
                self.comm,
                distribute=False)

        freqs = [-1/3 * a for a in rpa_results['eigenvalues']]
        freqs_for_response_vectors = freqs + [0.0]

        # Storing the dipole integral matrices used for the X[2] and
        # A[2] contractions in MO basis

        B = {}

        if self.rank == mpi_master():
            B.update({
                (op, w): v for op, v in zip('xyz', b_grad)
                for w in freqs_for_response_vectors
            })

            X = {
                'x': 2 * self.ao2mo(mo, dipole_mats[0]),
                'y': 2 * self.ao2mo(mo, dipole_mats[1]),
                'z': 2 * self.ao2mo(mo, dipole_mats[2])
            }
        else:
            X = None

        # Computing the first-order response vectors (3 per frequency)
        N_drv = ComplexResponseSolver(self.comm, self.ostream)

        cpp_keywords = {
            'damping', 'norm_thresh', 'lindep_thresh', 'conv_thresh',
            'max_iter', 'eri_thresh', 'timing', 'memory_profiling',
            'batch_size', 'restart', 'xcfun', 'grid_level', 'potfile',
            'electric_field', 'program_end_time', '_debug', '_block_size_factor',
            'ri_auxiliary_basis', 'xc_screening_threshold'
        }

        for key in cpp_keywords:
            setattr(N_drv, key, getattr(self, key))

        if self.checkpoint_file is not None:
            fpath = Path(self.checkpoint_file)
            fpath = fpath.with_name(fpath.stem)
            N_drv.checkpoint_file = str(fpath) + '_3patrans_1_cpp.h5'

        with lend_ri(self, N_drv):
            N_results = N_drv.compute(molecule, ao_basis, scf_results, B)

        self._is_converged = N_drv.is_converged

        Nx = N_results['solutions']
        Focks = N_results['focks']
        Focks.update(rpa_results['focks'])

        profiler.check_memory_usage('CPP')

        ret_dict = self.compute_cubic_components(Focks, freqs, X, d_a_mo, Nx,
                                                 scf_results, molecule, ao_basis,
                                                 profiler, Xf)

        self.ostream.print_blank()
        valstr = '*** Time spent in 3PA response calculation: '
        valstr += '{:.2f} sec ***'.format(time.time() - start_time)
        self.ostream.print_header(valstr)
        self.ostream.print_blank()
        self.ostream.flush()

        profiler.end(self.ostream)

        # The RI memory check of this driver's own Fock builds; the solvers
        # it drives print their own.
        self._print_ri_memory_check()

        self._release_freed_memory()

        if self.rank == mpi_master():
            # add OPA results
            ret_dict.update({
                'oscillator_strengths': oscillator_strengths,
                'elec_trans_dipoles': elec_trans_dipoles,
                'excitation_details': excitation_details,
            })

            # add rsp type
            ret_dict.update({'rsp_type': '3pa_transition'})

            self.print_results(ret_dict)

            if self.filename is not None:
                self._write_final_hdf5(self.filename, ret_dict)

        return ret_dict

    def compute_cubic_components(self, Focks, freqs, X, d_a_mo, Nx, scf_results,
                                 molecule, ao_basis, profiler, Xf):
        """
        Computes the 3PA transition moments and strengths from the residue
        of the cubic response function.

        :param Focks:
            The Fock matrices of the first-order response vectors, from the
            first complex response solver.
        :param freqs:
            The frequencies of the first-order response vectors, -w_f/3 for
            each excited state f.
        :param X:
            A dictionary of matrices containing all the property integrals
        :param d_a_mo:
            The SCF density in MO basis
        :param Nx:
            A dictionary containing all the first-order response vectors in
            distributed form
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis.
        :param profiler:
            The profiler.
        :param Xf:
            The excitation vectors of the states from the linear response
            eigensolver, scaled by -1/sqrt(2), keyed by state index.

        :return:
            A dictionary of the photon energies, transition moments, 3PA
            strengths and ground-state dipole moment on the master rank; None
            on the other ranks.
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

        eri_dict = self._init_eri(molecule, ao_basis, reuse_ri_jk=True)

        dft_dict = self._init_dft(molecule, scf_results)

        # computing all compounded first-order densities
        (first_order_dens, second_order_dens, third_order_dens,
         ri_jk_factors) = self.get_densities(freqs, Nx, mo, nocc, norb, Xf)

        profiler.check_memory_usage('Densities')

        # computing the compounded first-order Fock matrices
        fock_profiler = Profiler({
            'timing': self.timing,
            'profiling': self.profiling,
            'memory_profiling': self.memory_profiling,
            'memory_tracing': self.memory_tracing,
        })

        fock_dict = self.get_fock_dict(freqs, first_order_dens,
                                       second_order_dens, third_order_dens, F0,
                                       mo, molecule, ao_basis, eri_dict,
                                       dft_dict, ri_jk_factors, fock_profiler)

        # The first-pass factors are not used again; let go of them before
        # the second complex response solve (get_nxy).
        del ri_jk_factors

        fock_profiler.end(self.ostream)

        profiler.check_memory_usage('Focks')

        e4_dict, s4_dict = self.get_es4(freqs, Nx, fock_dict, Focks, nocc, norb, d_a_mo,Xf)

        Nxy, f_xy = self.get_nxy(freqs, Nx, fock_dict, Focks, nocc, norb, d_a_mo, X, molecule, ao_basis, scf_results,Xf)

        # Needs to be fixed
        (density_list1_two, density_list2_two,
         ri_jk_factors_two) = self.get_densities_II(freqs, Nx, Nxy, mo, nocc,
                                                    norb, Xf)

        fock_profiler_two = Profiler({
            'timing': self.timing,
            'profiling': self.profiling,
            'memory_profiling': self.memory_profiling,
            'memory_tracing': self.memory_tracing,
        })

        # Needs to be fixed
        fock_dict_two = self.get_fock_dict_II(freqs, density_list1_two,
                                              density_list2_two, F0, mo,
                                              molecule, ao_basis, eri_dict,
                                              dft_dict, ri_jk_factors_two,
                                              fock_profiler_two)

        fock_profiler_two.end(self.ostream)

        e3_dict = self.get_e3(freqs, Nx, Nxy, Focks, fock_dict_two, f_xy, nocc, norb, Xf)

        profiler.check_memory_usage('E[3]')

        ret_dict = {}
        T_tensors = {}

        # Compute dipole vector
        scf_prop = FirstOrderProperties(self.comm, self.ostream)
        scf_prop.compute_scf_prop(molecule, ao_basis, scf_results)

        for w_ind, w in enumerate(freqs):
            for a_comp in 'xyz':
                for b_comp in 'xyz':
                    for c_comp in 'xyz':

                        Na_raw = ComplexResponseSolver.get_full_solution_vector(Nx[(a_comp, w)])

                        Nb = ComplexResponseSolver.get_full_solution_vector(Nx[(b_comp, w)])
                        Nc = ComplexResponseSolver.get_full_solution_vector(Nx[(c_comp, w)])

                        Ncf = ComplexResponseSolver.get_full_solution_vector(Nxy[(f"f{c_comp}", - 2 * w)])
                        Nbf = ComplexResponseSolver.get_full_solution_vector(Nxy[(f"f{b_comp}", - 2 * w)])
                        try:
                            Nbc = ComplexResponseSolver.get_full_solution_vector(Nxy[(f"{b_comp}{c_comp}", 2 * w)])
                        except KeyError:
                            Nbc = ComplexResponseSolver.get_full_solution_vector(Nxy[(f"{c_comp}{b_comp}", 2 * w)])

                        Nf_raw = LinearResponseEigenSolver.get_full_solution_vector(Xf[w_ind])

                        if self.rank == mpi_master():

                            Na = self.flip_yz(Na_raw)
                            Nf = -Nf_raw

                            op_A = X[a_comp]
                            op_B = X[b_comp]
                            op_C = X[c_comp]

                            kb = LinearSolver.lrvec2mat(Nb, nocc, norb)
                            kc = LinearSolver.lrvec2mat(Nc, nocc, norb)
                            kf = LinearSolver.lrvec2mat(Nf, nocc, norb)
                            kbf = LinearSolver.lrvec2mat(Nbf, nocc, norb)
                            kcf = LinearSolver.lrvec2mat(Ncf, nocc, norb)
                            kbc = LinearSolver.lrvec2mat(Nbc, nocc, norb)

                            # A3 contraction
                            A3NbNcNf = np.dot(self._a3_contract(kb, kc, op_A, d_a_mo, nocc, norb), Nf)
                            A3NbNcNf += np.dot(self._a3_contract(kc, kb, op_A, d_a_mo, nocc, norb), Nf)

                            A3NbNcNf += np.dot(self._a3_contract(kf, kc, op_A, d_a_mo, nocc, norb), Nb)
                            A3NbNcNf += np.dot(self._a3_contract(kc, kf, op_A, d_a_mo, nocc, norb), Nb)

                            A3NbNcNf += np.dot(self._a3_contract(kb, kf, op_A, d_a_mo, nocc, norb), Nc)
                            A3NbNcNf += np.dot(self._a3_contract(kf, kb, op_A, d_a_mo, nocc, norb), Nc)

                            # X3 contraction
                            NaB3NcNf = np.dot(Na.T, self._x3_contract(kc, kf, op_B, d_a_mo, nocc, norb))
                            NaB3NfNc = np.dot(Na.T, self._x3_contract(kf, kc, op_B, d_a_mo, nocc, norb))
                            NaC3NbNf = np.dot(Na.T, self._x3_contract(kb, kf, op_C, d_a_mo, nocc, norb))
                            NaC3NfNb = np.dot(Na.T, self._x3_contract(kf, kb, op_C, d_a_mo, nocc, norb))

                            # A2 contraction
                            NbA2Ncf = np.dot(self._a2_contract(kb, op_A, d_a_mo, nocc, norb), Ncf)
                            NbA2Ncf += np.dot(self._a2_contract(kcf, op_A, d_a_mo, nocc, norb), Nb)

                            NcA2Nbf = np.dot(self._a2_contract(kc, op_A, d_a_mo, nocc, norb), Nbf)
                            NcA2Nbf += np.dot(self._a2_contract(kbf, op_A, d_a_mo, nocc, norb), Nc)

                            NfA2Nbc = np.dot(self._a2_contract(-kf, op_A, d_a_mo, nocc, norb), Nbc)
                            NfA2Nbc += np.dot(self._a2_contract(kbc, op_A, d_a_mo, nocc, norb), -Nf)

                            # X2 contraction
                            NaB2Ncf = np.dot(Na.T,self._x2_contract(kcf, op_B, d_a_mo, nocc, norb))
                            NaC2Nbf = np.dot(Na.T,self._x2_contract(kbf, op_C, d_a_mo, nocc, norb))

                            # E3 contractions
                            NaE3NbNcf = np.dot(Na, e3_dict[(f"{b_comp}{c_comp}", w)])

                            # T4 contraction
                            NaE4NbNcNf = np.dot(Na, e4_dict[(f"{b_comp}{c_comp}", w)])
                            NaS4NbNcNd = np.dot(Na, s4_dict[(f"{b_comp}{c_comp}", w)])

                            # Check signs of the contractions
                            T_abc = A3NbNcNf
                            T_abc += -(NaB3NcNf + NaB3NfNc + NaC3NbNf + NaC3NfNb)
                            T_abc += NbA2Ncf + NcA2Nbf + NfA2Nbc
                            T_abc += NaB2Ncf + NaC2Nbf
                            T_abc += - NaE3NbNcf
                            T_abc += -(NaE4NbNcNf - NaS4NbNcNd)

                            # State indices remain unique for nearly degenerate roots.
                            T_tensors[(f"{a_comp}{b_comp}{c_comp}", w_ind)] = T_abc

        if self.rank == mpi_master():
            T_tensors_np = np.zeros((len(freqs), 3, 3, 3), dtype='complex128')
            for (abc, w_ind), T_abc in T_tensors.items():
                i, j, k = ('xyz'.index(comp) for comp in abc)
                T_tensors_np[w_ind, i, j, k] = T_abc

            abs_tol = 1.0e-10
            rel_tol = 1.0e-8
            for w_ind in range(len(freqs)):
                real_norm = np.linalg.norm(T_tensors_np[w_ind].real)
                imag_norm = np.linalg.norm(T_tensors_np[w_ind].imag)
                assert_msg_critical(
                    imag_norm <= abs_tol + rel_tol * real_norm,
                    f'{type(self).__name__}: unexpected imaginary part in '
                    f'3PA transition tensor for excited state {w_ind} '
                    f'(||Im||_F = {imag_norm:.3e}, '
                    f'||Re||_F = {real_norm:.3e}, '
                    f'abs_tol = {abs_tol:.1e}, rel_tol = {rel_tol:.1e})')

            T_tensors_np = T_tensors_np.real.copy()

            tpa_strengths_np = {'linear': [], 'circular': []}

            for w_ind in range(len(freqs)):
                Df = 0.0
                Dg = 0.0
                for i in range(3):
                    for j in range(3):
                        for k in range(3):
                            Tiij = T_tensors_np[w_ind, i, i, j]
                            Tkkj = T_tensors_np[w_ind, k, k, j]
                            Tijk = T_tensors_np[w_ind, i, j, k]

                            Df += Tiij * Tkkj
                            Dg += Tijk * Tijk
                Df /= 35.0
                Dg /= 35.0

                D_linear = 2.0 * Dg + 3.0 * Df
                D_circular = 5.0 * Dg - 3.0 * Df

                tpa_strengths_np['linear'].append(D_linear)
                tpa_strengths_np['circular'].append(D_circular)

            tpa_strengths_np['linear'] = np.array(tpa_strengths_np['linear'])
            tpa_strengths_np['circular'] = np.array(tpa_strengths_np['circular'])

            profiler.check_memory_usage('End of 3PA')

            ret_dict = {
                'photon_energies': np.array([float(-w) for w in freqs]),
                'transition_moments': T_tensors_np,
                '3pa_strengths': tpa_strengths_np,
                'ground_state_dipole_moments':scf_prop.get_property('dipole moment')
            }

            return ret_dict
        else:
            return None

    def get_es4(self, wi, N, fo, fo2, nocc, norb, D0,Xf):
        """
        Contracts E[4], S[4], R[4]

        :param wi:
            A list of freqs
        :param N:
            A dict of the single index response vectors in distributed form
        :param fo:
            A dictionary of transformed Fock matrices from get_fock_dict
        :param fo2:
            A dictionary of transformed Fock matrices of the first-order
            response vectors, from the first complex response solver
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals
        :param D0:
            The SCF density in MO basis
        :param Xf:
            The excitation vectors of the states from the linear response
            eigensolver, scaled by -1/sqrt(2), keyed by state index.

        :return:
            The dictionaries of the E[4] and the S[4] contractions, on the
            master rank.
        """

        e4_vec = {}
        s4_vec = {}

        for w_ind, w in enumerate(wi):

            vec_pack = np.array([
                fo['Fbfx'][w].data,
                fo['Fbfy'][w].data,
                fo['Fbfz'][w].data,
                fo['Fbc_xx'][w].data,
                fo['Fbc_yy'][w].data,
                fo['Fbc_zz'][w].data,
                fo['Fbc_xy'][w].data,
                fo['Fbc_xz'][w].data,
                fo['Fbc_yz'][w].data,
                fo['Fbcf_yz'][w].data,
                fo['Fbcf_xz'][w].data,
                fo['Fbcf_xy'][w].data,
                fo['Fbcf_xx'][w].data,
                fo['Fbcf_yy'][w].data,
                fo['Fbcf_zz'][w].data,
                fo2[('x', w)].data,
                fo2[('y', w)].data,
                fo2[('z', w)].data,
                fo2[w_ind].data,
            ]).T.copy()

            vec_pack = self._collect_vectors_in_columns(vec_pack)

            Nx = ComplexResponseSolver.get_full_solution_vector(N[('x', w)])
            Ny = ComplexResponseSolver.get_full_solution_vector(N[('y', w)])
            Nz = ComplexResponseSolver.get_full_solution_vector(N[('z', w)])
            Nf = LinearResponseEigenSolver.get_full_solution_vector(Xf[w_ind])

            if self.rank != mpi_master():
                continue

            vec_pack = vec_pack.T.copy().reshape(-1, norb, norb)

            (Fbfx,
             Fbfy,
             Fbfz,
             Fbc_xx,
             Fbc_yy,
             Fbc_zz,
             Fbc_xy,
             Fbc_xz,
             Fbc_yz,
             Fbcf_yz,
             Fbcf_xz,
             Fbcf_xy,
             Fbcf_xx,
             Fbcf_yy,
             Fbcf_zz,
             fx,
             fy,
             fz,
             ff) = vec_pack

            # First-order Fock matrices
            fx = np.conjugate(fx).T
            fy = np.conjugate(fy).T
            fz = np.conjugate(fz).T
            ff = np.conjugate(ff).T * -1 / np.sqrt(2)

            F0_a = fo['F0']

            # Response

            kx = (self.complex_lrvec2mat(Nx, nocc, norb)).T
            ky = (self.complex_lrvec2mat(Ny, nocc, norb)).T
            kz = (self.complex_lrvec2mat(Nz, nocc, norb)).T
            kf = (self.complex_lrvec2mat(Nf, nocc, norb)).T

            # xx
            zi_bcd_xx = self._zi(kx, kx, kf, fx, ff, Fbfx, F0_a)
            zi_cbd_xx = self._zi(kx, kx, kf, fx, ff, Fbfx, F0_a)
            zi_dbc_xx = self._zi(kf, kx, kx, fx, fx, Fbc_xx, F0_a)

            e4fock_xx = (zi_bcd_xx + zi_cbd_xx + zi_dbc_xx) + (Fbcf_xx)
            e4_vec[('xx',w)] = 2. / 6 * self.anti_sym(LinearSolver.lrmat2vec(e4fock_xx.T, nocc, norb))

            # yy
            zi_bcd_yy = self._zi(ky, ky, kf, fy, ff, Fbfy, F0_a)
            zi_cbd_yy = self._zi(ky, ky, kf, fy, ff, Fbfy, F0_a)
            zi_dbc_yy = self._zi(kf, ky, ky, fy, fy, Fbc_yy, F0_a)

            e4fock_yy = (zi_bcd_yy + zi_cbd_yy + zi_dbc_yy) + (Fbcf_yy)
            e4_vec[('yy',w)] = 2. / 6 * self.anti_sym(LinearSolver.lrmat2vec(e4fock_yy.T, nocc, norb))

            # zz
            zi_bcd_zz = self._zi(kz, kz, kf, fz, ff, Fbfz, F0_a)
            zi_cbd_zz = self._zi(kz, kz, kf, fz, ff, Fbfz, F0_a)
            zi_dbc_zz = self._zi(kf, kz, kz, fz, fz, Fbc_zz, F0_a)

            e4fock_zz = (zi_bcd_zz + zi_cbd_zz + zi_dbc_zz) + (Fbcf_zz)
            e4_vec[('zz',w)] = 2. / 6 * self.anti_sym(LinearSolver.lrmat2vec(e4fock_zz.T, nocc, norb))

            # xy
            zi_bcd_xy = self._zi(kx, ky, kf, fy, ff, Fbfy, F0_a)
            zi_cbd_xy = self._zi(ky, kx, kf, fx, ff, Fbfx, F0_a)
            zi_dbc_xy = self._zi(kf, kx, ky, fx, fy, Fbc_xy, F0_a)

            e4fock_xy = (zi_bcd_xy + zi_cbd_xy + zi_dbc_xy) + (Fbcf_xy)
            e4_vec[('xy',w)] = 2. / 6 * self.anti_sym(LinearSolver.lrmat2vec(e4fock_xy.T, nocc, norb))
            e4_vec[('yx',w)] = e4_vec[('xy',w)]

            # xz
            zi_bcd_xz = self._zi(kx, kz, kf, fz, ff, Fbfz, F0_a)
            zi_cbd_xz = self._zi(kz, kx, kf, fx, ff, Fbfx, F0_a)
            zi_dbc_xz = self._zi(kf, kx, kz, fx, fz, Fbc_xz, F0_a)

            e4fock_xz = (zi_bcd_xz + zi_cbd_xz + zi_dbc_xz) + (Fbcf_xz)
            e4_vec[('xz',w)] = 2. / 6 * self.anti_sym(LinearSolver.lrmat2vec(e4fock_xz.T, nocc, norb))
            e4_vec[('zx',w)] = e4_vec[('xz',w)]

            # yz
            zi_bcd_yz = self._zi(ky, kz, kf, fz, ff, Fbfz, F0_a)
            zi_cbd_yz = self._zi(kz, ky, kf, fy, ff, Fbfy, F0_a)
            zi_dbc_yz = self._zi(kf, ky, kz, fy, fz, Fbc_yz, F0_a)

            e4fock_yz = (zi_bcd_yz + zi_cbd_yz + zi_dbc_yz) + (Fbcf_yz)
            e4_vec[('yz',w)] = 2. / 6 * self.anti_sym(LinearSolver.lrmat2vec(e4fock_yz.T, nocc, norb))
            e4_vec[('zy',w)] = e4_vec[('yz',w)]

            # xx
            kx = kx.T
            ky = ky.T
            kz = kz.T
            kf = kf.T

            # xx
            s4_term_xx = w * self._s4(kx, kx, kf, D0, nocc, norb)
            s4_term_xx += w * self._s4(kx, kx, kf, D0, nocc, norb)
            s4_term_xx += - 3 * w * self._s4(kf, kx, kx, D0, nocc, norb)
            s4_vec[('xx',w)] = s4_term_xx

            # yy
            s4_term_yy = w * self._s4(ky, ky, kf, D0, nocc, norb)
            s4_term_yy += w * self._s4(ky, ky, kf, D0, nocc, norb)
            s4_term_yy += - 3 * w * self._s4(kf, ky, ky, D0, nocc, norb)
            s4_vec[('yy',w)] = s4_term_yy

            # zz
            s4_term_zz = w * self._s4(kz, kz, kf, D0, nocc, norb)
            s4_term_zz += w * self._s4(kz, kz, kf, D0, nocc, norb)
            s4_term_zz += - 3 * w * self._s4(kf, kz, kz, D0, nocc, norb)
            s4_vec[('zz',w)] = s4_term_zz

            # xy
            s4_term_xy = w * self._s4(kx, ky, kf, D0, nocc, norb)
            s4_term_xy += w * self._s4(ky, kx, kf, D0, nocc, norb)
            s4_term_xy += - 3 * w * self._s4(kf, kx, ky, D0, nocc, norb)
            s4_vec[('xy',w)] = s4_term_xy
            s4_vec[('yx',w)] = s4_term_xy

            # xz
            s4_term_xz = w * self._s4(kx, kz, kf, D0, nocc, norb)
            s4_term_xz += w * self._s4(kz, kx, kf, D0, nocc, norb)
            s4_term_xz += - 3 * w * self._s4(kf, kx, kz, D0, nocc, norb)
            s4_vec[('xz',w)] = s4_term_xz
            s4_vec[('zx',w)] = s4_term_xz

            # yz
            s4_term_yz = w * self._s4(ky, kz, kf, D0, nocc, norb)
            s4_term_yz += w * self._s4(kz, ky, kf, D0, nocc, norb)
            s4_term_yz += - 3 * w * self._s4(kf, ky, kz, D0, nocc, norb)
            s4_vec[('yz',w)] = s4_term_yz
            s4_vec[('zy',w)] = s4_term_yz

        return e4_vec, s4_vec

    def get_nxy(self, freqs, Nx, fo, fo2, nocc, norb, d_a_mo, X, molecule,ao_basis, scf_results,Xf):
        """
        Computes the two index response vectors (Nxy) with a second complex
        response solver.

        :param freqs:
            A list of freqs
        :param Nx:
            A dict of the single index response vectors in distributed form
        :param fo:
            A dictionary of transformed Fock matrices from get_fock_dict
        :param fo2:
            A dictionary of transformed Fock matrices of the first-order
            response vectors, from the first complex response solver
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals
        :param d_a_mo:
            The SCF density in MO basis
        :param X:
            A dictionary of matrices containing all the property integrals
        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param Xf:
            The excitation vectors of the states from the linear response
            eigensolver, scaled by -1/sqrt(2), keyed by state index.

        :return:
            The two index response vectors and their Fock matrices, from the
            second complex response solver.
        """
        # We need N_xf, N_yf, N_zf

        BC = {}
        XY = {}

        for w_ind, w in enumerate(freqs):

            vec_pack = np.array([
                fo2[('x', w)].data,
                fo2[('y', w)].data,
                fo2[('z', w)].data,
                fo2[w_ind].data,
                fo['Fbfx'][w].data,
                fo['Fbfy'][w].data,
                fo['Fbfz'][w].data,
                fo['Fbc_xx'][w].data,
                fo['Fbc_yy'][w].data,
                fo['Fbc_zz'][w].data,
                fo['Fbc_xy'][w].data,
                fo['Fbc_xz'][w].data,
                fo['Fbc_yz'][w].data,
            ]).T.copy()

            vec_pack = self._collect_vectors_in_columns(vec_pack)

            nx = ComplexResponseSolver.get_full_solution_vector(Nx[('x', w)])
            ny = ComplexResponseSolver.get_full_solution_vector(Nx[('y', w)])
            nz = ComplexResponseSolver.get_full_solution_vector(Nx[('z', w)])

            Nf = LinearResponseEigenSolver.get_full_solution_vector(Xf[w_ind])

            if self.rank != mpi_master():
                continue

            vec_pack = vec_pack.T.copy().reshape(-1, norb, norb)

            # Fix Fock matrices

            (fx,
             fy,
             fz,
             ff,
             Fbfx,
             Fbfy,
             Fbfz,
             Fbc_xx,
             Fbc_yy,
             Fbc_zz,
             Fbc_xy,
             Fbc_xz,
             Fbc_yz) = vec_pack

            fx = np.conjugate(fx).T
            fy = np.conjugate(fy).T
            fz = np.conjugate(fz).T
            ff = np.conjugate(ff).T * -1 / np.sqrt(2)

            F0_a = fo['F0']

            # Response

            kx = (self.complex_lrvec2mat(nx, nocc, norb)).T
            ky = (self.complex_lrvec2mat(ny, nocc, norb)).T
            kz = (self.complex_lrvec2mat(nz, nocc, norb)).T
            kf = LinearSolver.lrvec2mat(Nf, nocc, norb).T

            # N_xf

            xi_x = self._xi(kx, kf, fx, ff, F0_a)
            xi_y = self._xi(ky, kf, fy, ff, F0_a)
            xi_z = self._xi(kz, kf, fz, ff, F0_a)

            e3fock_x = xi_x.T + (0.5 * Fbfx).T
            e3fock_y = xi_y.T + (0.5 * Fbfy).T
            e3fock_z = xi_z.T + (0.5 * Fbfz).T

            E3NbNf_x = self.anti_sym(-LinearSolver.lrmat2vec(e3fock_x, nocc, norb))
            E3NbNf_y = self.anti_sym(-LinearSolver.lrmat2vec(e3fock_y, nocc, norb))
            E3NbNf_z = self.anti_sym(-LinearSolver.lrmat2vec(e3fock_z, nocc, norb))

            X2Nf = 0.5 * self._x2_contract(kf.T, X['x'], d_a_mo, nocc, norb)
            Y2Nf = 0.5 * self._x2_contract(kf.T, X['y'], d_a_mo, nocc, norb)
            Z2Nf = 0.5 * self._x2_contract(kf.T, X['z'], d_a_mo, nocc, norb)

            BC[('fx', - 2 * w)] = E3NbNf_x - X2Nf
            BC[('fy', - 2 * w)] = E3NbNf_y - Y2Nf
            BC[('fz', - 2 * w)] = E3NbNf_z - Z2Nf

            # E3 contractions
            xi_xx = self._xi(kx, kx, fx, fx, F0_a)
            xi_yy = self._xi(ky, ky, fy, fy, F0_a)
            xi_zz = self._xi(kz, kz, fz, fz, F0_a)
            xi_xy = self._xi(kx, ky, fx, fy, F0_a)
            xi_xz = self._xi(kx, kz, fx, fz, F0_a)
            xi_yz = self._xi(ky, kz, fy, fz, F0_a)

            e3fock_xx = xi_xx.T + (0.5 * Fbc_xx).T
            e3fock_yy = xi_yy.T + (0.5 * Fbc_yy).T
            e3fock_zz = xi_zz.T + (0.5 * Fbc_zz).T
            e3fock_xy = xi_xy.T + (0.5 * Fbc_xy).T
            e3fock_xz = xi_xz.T + (0.5 * Fbc_xz).T
            e3fock_yz = xi_yz.T + (0.5 * Fbc_yz).T

            E3NbNf_xx = self.anti_sym(-LinearSolver.lrmat2vec(e3fock_xx, nocc, norb))
            E3NbNf_yy = self.anti_sym(-LinearSolver.lrmat2vec(e3fock_yy, nocc, norb))
            E3NbNf_zz = self.anti_sym(-LinearSolver.lrmat2vec(e3fock_zz, nocc, norb))
            E3NbNf_xy = self.anti_sym(-LinearSolver.lrmat2vec(e3fock_xy, nocc, norb))
            E3NbNf_xz = self.anti_sym(-LinearSolver.lrmat2vec(e3fock_xz, nocc, norb))
            E3NbNf_yz = self.anti_sym(-LinearSolver.lrmat2vec(e3fock_yz, nocc, norb))

            # X2 contractions
            B2Nc_xx = 0.5 * self._x2_contract(kx.T, X['x'], d_a_mo, nocc, norb) + 0.5 * self._x2_contract(kx.T, X['x'], d_a_mo, nocc, norb)
            B2Nc_yy = 0.5 * self._x2_contract(ky.T, X['y'], d_a_mo, nocc, norb) + 0.5 * self._x2_contract(ky.T, X['y'], d_a_mo, nocc, norb)
            B2Nc_zz = 0.5 * self._x2_contract(kz.T, X['z'], d_a_mo, nocc, norb) + 0.5 * self._x2_contract(kz.T, X['z'], d_a_mo, nocc, norb)
            B2Nc_xy = 0.5 * self._x2_contract(kx.T, X['y'], d_a_mo, nocc, norb) + 0.5 * self._x2_contract(ky.T, X['x'], d_a_mo, nocc, norb)
            B2Nc_xz = 0.5 * self._x2_contract(kx.T, X['z'], d_a_mo, nocc, norb) + 0.5 * self._x2_contract(kz.T, X['x'], d_a_mo, nocc, norb)
            B2Nc_yz = 0.5 * self._x2_contract(ky.T, X['z'], d_a_mo, nocc, norb) + 0.5 * self._x2_contract(kz.T, X['y'], d_a_mo, nocc, norb)

            BC[('xx', 2 * w)] = E3NbNf_xx - B2Nc_xx
            BC[('yy', 2 * w)] = E3NbNf_yy - B2Nc_yy
            BC[('zz', 2 * w)] = E3NbNf_zz - B2Nc_zz
            BC[('xy', 2 * w)] = E3NbNf_xy - B2Nc_xy
            BC[('xz', 2 * w)] = E3NbNf_xz - B2Nc_xz
            BC[('yz', 2 * w)] = E3NbNf_yz - B2Nc_yz

            XY.update(BC)

        Nxy_drv = ComplexResponseSolver(self.comm, self.ostream)

        cpp_keywords = {
            'damping', 'norm_thresh', 'lindep_thresh', 'conv_thresh',
            'max_iter', 'eri_thresh', 'timing', 'memory_profiling',
            'batch_size', 'restart', 'xcfun', 'grid_level', 'potfile',
            'electric_field', 'program_end_time', '_debug', '_block_size_factor',
            'ri_auxiliary_basis', 'xc_screening_threshold'
        }

        for key in cpp_keywords:
            setattr(Nxy_drv, key, getattr(self, key))

        if self.checkpoint_file is not None:
            fpath = Path(self.checkpoint_file)
            fpath = fpath.with_name(fpath.stem)
            Nxy_drv.checkpoint_file = str(fpath) + '_3patrans_2.h5'

        with lend_ri(self, Nxy_drv):
            Nxy_results = Nxy_drv.compute(molecule, ao_basis, scf_results, XY)

        self._is_converged = (self._is_converged and Nxy_drv.is_converged)

        Nxy = Nxy_results['solutions']
        Focks = Nxy_results['focks']

        return Nxy, Focks

    def get_densities_II(self, freq, N, N2, mo, nocc, norb,Xf):
        """
        Computes the densities needed for the second nonlinear Fock matrices.

        :param freq:
            A list of the frequencies
        :param N:
            A dictionary with all the first-order response vectors in
            distributed form
        :param N2:
            A dict of the two index response vectors in distributed form
        :param mo:
            A matrix containing the MO coefficients
        :param nocc:
            Number of occupied orbitals
        :param norb:
            Number of orbitals
        :param Xf:
            The excitation vectors of the states from the linear response
            eigensolver, scaled by -1/sqrt(2), keyed by state index.

        :return:
            The one-time and two-time transformed compounded densities as
            distributed arrays, and the RI-JK factors of the two-time ones
            (None where they are not used, or away from the master rank).
        """

        distributed_density_1 = None
        distributed_density_2 = None

        # The factors of the densities which reach the Fock build. Only the
        # two-time perturbed ones are built from here, so this is the one set of
        # the general shape and not the two of the pass before.
        ri_jk_factors = None

        if self.rank == mpi_master() and self._uses_ri_jk():
            ri_jk_factors = (mo[:, :nocc], [], mo[:, nocc:], [])

        for w_ind, w in enumerate(freq):

            Nx = ComplexResponseSolver.get_full_solution_vector(N[('x', w)])
            Ny = ComplexResponseSolver.get_full_solution_vector(N[('y', w)])
            Nz = ComplexResponseSolver.get_full_solution_vector(N[('z', w)])
            Nf = LinearResponseEigenSolver.get_full_solution_vector(Xf[w_ind])

            Nfx = ComplexResponseSolver.get_full_solution_vector(N2[('fx', - 2 * w)])
            Nfy = ComplexResponseSolver.get_full_solution_vector(N2[('fy', - 2 * w)])
            Nfz = ComplexResponseSolver.get_full_solution_vector(N2[('fz', - 2 * w)])

            Nxx = ComplexResponseSolver.get_full_solution_vector(N2[('xx', 2 * w)])
            Nyy = ComplexResponseSolver.get_full_solution_vector(N2[('yy', 2 * w)])
            Nzz = ComplexResponseSolver.get_full_solution_vector(N2[('zz', 2 * w)])
            Nxy = ComplexResponseSolver.get_full_solution_vector(N2[('xy', 2 * w)])
            Nxz = ComplexResponseSolver.get_full_solution_vector(N2[('xz', 2 * w)])
            Nyz = ComplexResponseSolver.get_full_solution_vector(N2[('yz', 2 * w)])

            if self.rank == mpi_master():

                kx = self.complex_lrvec2mat(Nx, nocc, norb)
                ky = self.complex_lrvec2mat(Ny, nocc, norb)
                kz = self.complex_lrvec2mat(Nz, nocc, norb)
                kf = self.complex_lrvec2mat(Nf, nocc, norb)

                kfx = self.complex_lrvec2mat(Nfx, nocc, norb)
                kfy = self.complex_lrvec2mat(Nfy, nocc, norb)
                kfz = self.complex_lrvec2mat(Nfz, nocc, norb)

                kxx = self.complex_lrvec2mat(Nxx, nocc, norb)
                kyy = self.complex_lrvec2mat(Nyy, nocc, norb)
                kzz = self.complex_lrvec2mat(Nzz, nocc, norb)
                kxy = self.complex_lrvec2mat(Nxy, nocc, norb)
                kxz = self.complex_lrvec2mat(Nxz, nocc, norb)
                kyz = self.complex_lrvec2mat(Nyz, nocc, norb)

                # create the first-order single-indexed densities

                Dx = self.commut_mo_density(kx, nocc)
                Dy = self.commut_mo_density(ky, nocc)
                Dz = self.commut_mo_density(kz, nocc)
                Df = self.commut_mo_density(kf, nocc)

                # create the second-order two-indexed densities

                Dfx = self.commut_mo_density(kfx, nocc)
                Dfy = self.commut_mo_density(kfy, nocc)
                Dfz = self.commut_mo_density(kfz, nocc)

                Dxx = self.commut_mo_density(kxx, nocc)
                Dyy = self.commut_mo_density(kyy, nocc)
                Dzz = self.commut_mo_density(kzz, nocc)
                Dxy = self.commut_mo_density(kxy, nocc)
                Dxz = self.commut_mo_density(kxz, nocc)
                Dyz = self.commut_mo_density(kyz, nocc)

                # create the second-order three-indexed densities

                Dx_fx = self.commut(kx, Dfx)
                Dfx_x = self.commut(kfx, Dx)

                Dy_fy = self.commut(ky, Dfy)
                Dfy_y = self.commut(kfy, Dy)

                Dz_fz = self.commut(kz, Dfz)
                Dfz_z = self.commut(kfz, Dz)

                # New terms

                Dx_fy = self.commut(kx, Dfy)
                Dfy_x = self.commut(kfy, Dx)

                Dx_fz = self.commut(kx, Dfz)
                Dfz_x = self.commut(kfz, Dx)

                Dy_fx = self.commut(ky, Dfx)
                Dfx_y = self.commut(kfx, Dy)

                Dy_fz = self.commut(ky, Dfz)
                Dfz_y = self.commut(kfz, Dy)

                Dz_fx = self.commut(kz, Dfx)
                Dfx_z = self.commut(kfx, Dz)

                Dz_fy = self.commut(kz, Dfy)
                Dfy_z = self.commut(kfy, Dz)

                ###

                Df_xx = self.commut(kf, Dxx)
                Dxx_f = self.commut(kxx, Df)

                Df_yy = self.commut(kf, Dyy)
                Dyy_f = self.commut(kyy, Df)

                Df_zz = self.commut(kf, Dzz)
                Dzz_f = self.commut(kzz, Df)

                Df_xy = self.commut(kf, Dxy)
                Dxy_f = self.commut(kxy, Df)

                Df_xz = self.commut(kf, Dxz)
                Dxz_f = self.commut(kxz, Df)

                Df_yz = self.commut(kf, Dyz)
                Dyz_f = self.commut(kyz, Df)

                # Named in the molecular orbitals rather than transformed where
                # they are formed, so that the factors below and the matrices
                # come from the one expression.

                # xx
                # 0.5 * fxfx.T + 0.5 * fxfx.T + 0.5 * ffxx.T
                mo_Dfxx = 2.0 * (Dx_fx + Dfx_x) + Df_xx + Dxx_f

                # yy
                # 0.5 * fyfy.T + 0.5 * fyfy.T + 0.5 * ffyy.T
                mo_Dfyy = 2.0 * (Dy_fy + Dfy_y) + Df_yy + Dyy_f

                # zz
                # 0.5 * fzfz.T + 0.5 * fzfz.T + 0.5 * ffzz.T
                mo_Dfzz = 2.0 * (Dz_fz + Dfz_z) + Df_zz + Dzz_f

                # xy
                # 0.5 * fxfy.T + 0.5 * fyfx.T + 0.5 * ffxy.T
                mo_Dfxy = (Dx_fy + Dfy_x) + (Dy_fx + Dfx_y) + (Df_xy + Dxy_f)

                # xz
                # 0.5 * fxfz.T + 0.5 * fzfx.T + 0.5 * ffxz.T
                mo_Dfxz = (Dx_fz + Dfz_x) + (Dz_fx + Dfx_z) + (Df_xz + Dxz_f)

                # yz
                # 0.5 * fyfz.T + 0.5 * fzyf.T + 0.5 * ffyz.T
                mo_Dfyz = (Dy_fz + Dfz_y) + (Dz_fy + Dfy_z) + (Df_yz + Dyz_f)

                # The factors, in the order the columns are laid out below.
                # The first-order densities beside them are there for the
                # quadrature alone and no Fock matrix is asked of them.
                if ri_jk_factors is not None:
                    for mat in (mo_Dfxx, mo_Dfyy, mo_Dfzz, mo_Dfxy, mo_Dfxz,
                                mo_Dfyz):
                        ra, rb = ri_jk_general_factors(
                            mo, nocc, np.real(mat))
                        ri_jk_factors[1].append(ra)
                        ri_jk_factors[3].append(rb)

                # density transformation from MO to AO basis

                Dfxx = np.linalg.multi_dot([mo, mo_Dfxx, mo.T])
                Dfyy = np.linalg.multi_dot([mo, mo_Dfyy, mo.T])
                Dfzz = np.linalg.multi_dot([mo, mo_Dfzz, mo.T])
                Dfxy = np.linalg.multi_dot([mo, mo_Dfxy, mo.T])
                Dfxz = np.linalg.multi_dot([mo, mo_Dfxz, mo.T])
                Dfyz = np.linalg.multi_dot([mo, mo_Dfyz, mo.T])

                Dx = np.linalg.multi_dot([mo, Dx, mo.T])
                Dy = np.linalg.multi_dot([mo, Dy, mo.T])
                Dz = np.linalg.multi_dot([mo, Dz, mo.T])
                Df = np.linalg.multi_dot([mo, Df, mo.T])

                Dfx = np.linalg.multi_dot([mo, Dfx, mo.T])
                Dfy = np.linalg.multi_dot([mo, Dfy, mo.T])
                Dfz = np.linalg.multi_dot([mo, Dfz, mo.T])

                Dxx = np.linalg.multi_dot([mo, Dxx, mo.T])
                Dyy = np.linalg.multi_dot([mo, Dyy, mo.T])
                Dzz = np.linalg.multi_dot([mo, Dzz, mo.T])
                Dxy = np.linalg.multi_dot([mo, Dxy, mo.T])
                Dxz = np.linalg.multi_dot([mo, Dxz, mo.T])
                Dyz = np.linalg.multi_dot([mo, Dyz, mo.T])

                dist_den_1_freq = np.hstack((
                    Dx.real.reshape(-1, 1),
                    Dy.real.reshape(-1, 1),
                    Dz.real.reshape(-1, 1),
                    Df.real.reshape(-1, 1),
                    Dxx.real.reshape(-1, 1),
                    Dyy.real.reshape(-1, 1),
                    Dzz.real.reshape(-1, 1),
                    Dxy.real.reshape(-1, 1),
                    Dxz.real.reshape(-1, 1),
                    Dyz.real.reshape(-1, 1),
                    Dfx.real.reshape(-1, 1),
                    Dfy.real.reshape(-1, 1),
                    Dfz.real.reshape(-1, 1),
                ))

                dist_den_2_freq = np.hstack((
                    Dfxx.real.reshape(-1, 1),
                    Dfyy.real.reshape(-1, 1),
                    Dfzz.real.reshape(-1, 1),
                    Dfxy.real.reshape(-1, 1),
                    Dfxz.real.reshape(-1, 1),
                    Dfyz.real.reshape(-1, 1),
                ))

            else:

                dist_den_1_freq = None
                dist_den_2_freq = None

            dist_den_1_freq = DistributedArray(dist_den_1_freq, self.comm)
            dist_den_2_freq = DistributedArray(dist_den_2_freq, self.comm)

            if distributed_density_1 is None:
                distributed_density_1 = DistributedArray(dist_den_1_freq.data,
                                                         self.comm,
                                                         distribute=False)
            else:
                distributed_density_1.append(dist_den_1_freq, axis=1)

            if distributed_density_2 is None:
                distributed_density_2 = DistributedArray(dist_den_2_freq.data,
                                                         self.comm,
                                                         distribute=False)
            else:
                distributed_density_2.append(dist_den_2_freq, axis=1)

        return distributed_density_1, distributed_density_2, ri_jk_factors

    def get_densities(self, freqs, Nx, mo, nocc, norb, Xf):
        """
        Computes the densities needed for the perturbed Fock matrices.

        :param freqs:
            A list of the frequencies
        :param Nx:
            A dictionary with all the first-order response vectors in
            distributed form
        :param mo:
            A matrix containing the MO coefficients
        :param nocc:
            Number of occupied orbitals
        :param norb:
            Number of orbitals
        :param Xf:
            The excitation vectors of the states from the linear response
            eigensolver, scaled by -1/sqrt(2), keyed by state index.

        :return:
            The first-order one-, two- and three-time transformed compounded
            densities as distributed arrays, and the RI-JK factors of the two-
            and three-time ones (None where they are not used, or away from
            the master rank).
        """

        distributed_density_1 = None
        distributed_density_2 = None
        distributed_density_3 = None

        # The factors of the two orders which reach the Fock build, kept
        # apart as lists of the occupied and the virtual right factor. The
        # densities of this driver are real, so each of them is one factor and
        # not the two a complex one is carried by.
        ri_jk_factors = None

        if self.rank == mpi_master() and self._uses_ri_jk():
            ri_jk_factors = {
                'left_occ': mo[:, :nocc],
                'left_vir': mo[:, nocc:],
                'second': ([], []),
                'third': ([], []),
            }

        for w_ind, w in enumerate(freqs):

            nx = ComplexResponseSolver.get_full_solution_vector(Nx[('x', w)])
            ny = ComplexResponseSolver.get_full_solution_vector(Nx[('y', w)])
            nz = ComplexResponseSolver.get_full_solution_vector(Nx[('z', w)])

            Nf = LinearResponseEigenSolver.get_full_solution_vector(Xf[w_ind])

            if self.rank == mpi_master():

                kx = LinearSolver.lrvec2mat(nx, nocc, norb)
                ky = LinearSolver.lrvec2mat(ny, nocc, norb)
                kz = LinearSolver.lrvec2mat(nz, nocc, norb)

                kf = LinearSolver.lrvec2mat(Nf, nocc, norb)

                # create the first-order single-indexed densities

                Dx = self.commut_mo_density(kx, nocc)
                Dy = self.commut_mo_density(ky, nocc)
                Dz = self.commut_mo_density(kz, nocc)
                Df = self.commut_mo_density(kf, nocc)

                # create the first-order two-indexed densities

                Dbfx = self.commut(kx, Df) + self.commut(kf, Dx)
                Dbfy = self.commut(ky, Df) + self.commut(kf, Dy)
                Dbfz = self.commut(kz, Df) + self.commut(kf, Dz)
                Dbc_xx = self.commut(kx, Dx) + self.commut(kx, Dx)
                Dbc_yy = self.commut(ky, Dy) + self.commut(ky, Dy)
                Dbc_zz = self.commut(kz, Dz) + self.commut(kz, Dz)
                Dbc_xy = self.commut(kx, Dy) + self.commut(ky, Dx)
                Dbc_xz = self.commut(kx, Dz) + self.commut(kz, Dx)
                Dbc_yz = self.commut(ky, Dz) + self.commut(kz, Dy)

                # create the first-order three-indexed densities

                # xx
                Dbcf_xx = self.commut(kx, Dbfx)  # bcd + bdc
                Dbcf_xx += self.commut(kx, Dbfx)  # cbd + cdb
                Dbcf_xx += self.commut(kf, Dbc_xx)  # dbc + dcb

                # yy
                Dbcf_yy = self.commut(ky, Dbfy)  # bcd + bdc
                Dbcf_yy += self.commut(ky, Dbfy)  # cbd + cdb
                Dbcf_yy += self.commut(kf, Dbc_yy)  # dbc + dcb

                # zz
                Dbcf_zz = self.commut(kz, Dbfz)  # bcd + bdc
                Dbcf_zz += self.commut(kz, Dbfz)  # cbd + cdb
                Dbcf_zz += self.commut(kf, Dbc_zz)  # dbc + dcb

                # xy
                Dbcf_xy = self.commut(kx, Dbfy)  # bcd + bdc
                Dbcf_xy += self.commut(ky, Dbfx)  # cbd + cdb
                Dbcf_xy += self.commut(kf, Dbc_xy)  # dbc + dcb

                # xz
                Dbcf_xz = self.commut(kx, Dbfz)  # bcd + bdc
                Dbcf_xz += self.commut(kz, Dbfx)  # cbd + cdb
                Dbcf_xz += self.commut(kf, Dbc_xz)  # dbc + dcb

                # yz
                Dbcf_yz = self.commut(ky, Dbfz)  # bcd + bdc
                Dbcf_yz += self.commut(kz, Dbfy)  # cbd + cdb
                Dbcf_yz += self.commut(kf, Dbc_yz)  # dbc + dcb

                # The factors, taken before the transformation to the
                # atomic orbitals and in the order the columns are laid out
                # below. The two orders are collected apart because the array of
                # each is cut with a stride of its own where there is a
                # functional, and laid end to end where there is not, which is
                # the order they are joined in at the call.
                if ri_jk_factors is not None:
                    for name, mat in (('second', Dbfx), ('second', Dbfy),
                                      ('second', Dbfz), ('second', Dbc_xx),
                                      ('second', Dbc_yy), ('second', Dbc_zz),
                                      ('second', Dbc_xy), ('second', Dbc_xz),
                                      ('second', Dbc_yz), ('third', Dbcf_xx),
                                      ('third', Dbcf_yy), ('third', Dbcf_zz),
                                      ('third', Dbcf_xy), ('third', Dbcf_xz),
                                      ('third', Dbcf_yz)):
                        ra, rb = ri_jk_general_factors(
                            mo, nocc, np.real(mat))
                        ri_jk_factors[name][0].append(ra)
                        ri_jk_factors[name][1].append(rb)

                # Density transformation from MO to AO basis

                # first-order one-index
                Dx = np.linalg.multi_dot([mo, Dx, mo.T])
                Dy = np.linalg.multi_dot([mo, Dy, mo.T])
                Dz = np.linalg.multi_dot([mo, Dz, mo.T])
                Df = np.linalg.multi_dot([mo, Df, mo.T])

                # first-order two-index
                Dbfx = np.linalg.multi_dot([mo, Dbfx, mo.T])
                Dbfy = np.linalg.multi_dot([mo, Dbfy, mo.T])
                Dbfz = np.linalg.multi_dot([mo, Dbfz, mo.T])
                Dbc_xx = np.linalg.multi_dot([mo, Dbc_xx, mo.T])
                Dbc_yy = np.linalg.multi_dot([mo, Dbc_yy, mo.T])
                Dbc_zz = np.linalg.multi_dot([mo, Dbc_zz, mo.T])
                Dbc_xy = np.linalg.multi_dot([mo, Dbc_xy, mo.T])
                Dbc_xz = np.linalg.multi_dot([mo, Dbc_xz, mo.T])
                Dbc_yz = np.linalg.multi_dot([mo, Dbc_yz, mo.T])

                # first-order three-index
                Dbcf_yz = np.linalg.multi_dot([mo, Dbcf_yz, mo.T])
                Dbcf_xz = np.linalg.multi_dot([mo, Dbcf_xz, mo.T])
                Dbcf_xy = np.linalg.multi_dot([mo, Dbcf_xy, mo.T])
                Dbcf_xx = np.linalg.multi_dot([mo, Dbcf_xx, mo.T])
                Dbcf_yy = np.linalg.multi_dot([mo, Dbcf_yy, mo.T])
                Dbcf_zz = np.linalg.multi_dot([mo, Dbcf_zz, mo.T])

                dist_den_1_freq = np.hstack((
                    Dx.real.reshape(-1, 1),
                    Dy.real.reshape(-1, 1),
                    Dz.real.reshape(-1, 1),
                    Df.real.reshape(-1, 1),
                ))

                dist_den_2_freq = np.hstack((
                    Dbfx.real.reshape(-1, 1),
                    Dbfy.real.reshape(-1, 1),
                    Dbfz.real.reshape(-1, 1),
                    Dbc_xx.real.reshape(-1, 1),
                    Dbc_yy.real.reshape(-1, 1),
                    Dbc_zz.real.reshape(-1, 1),
                    Dbc_xy.real.reshape(-1, 1),
                    Dbc_xz.real.reshape(-1, 1),
                    Dbc_yz.real.reshape(-1, 1),
                ))

                dist_den_3_freq = np.hstack((
                    Dbcf_xx.real.reshape(-1, 1),
                    Dbcf_yy.real.reshape(-1, 1),
                    Dbcf_zz.real.reshape(-1, 1),
                    Dbcf_xy.real.reshape(-1, 1),
                    Dbcf_xz.real.reshape(-1, 1),
                    Dbcf_yz.real.reshape(-1, 1),
                ))

            else:
                dist_den_1_freq = None
                dist_den_2_freq = None
                dist_den_3_freq = None

            dist_den_1_freq = DistributedArray(dist_den_1_freq, self.comm)
            dist_den_2_freq = DistributedArray(dist_den_2_freq, self.comm)
            dist_den_3_freq = DistributedArray(dist_den_3_freq, self.comm)

            if distributed_density_1 is None:
                distributed_density_1 = DistributedArray(dist_den_1_freq.data,
                                                         self.comm,
                                                         distribute=False)
            else:
                distributed_density_1.append(dist_den_1_freq, axis=1)

            if distributed_density_2 is None:
                distributed_density_2 = DistributedArray(dist_den_2_freq.data,
                                                         self.comm,
                                                         distribute=False)
            else:
                distributed_density_2.append(dist_den_2_freq, axis=1)

            if distributed_density_3 is None:
                distributed_density_3 = DistributedArray(dist_den_3_freq.data,
                                                         self.comm,
                                                         distribute=False)
            else:
                distributed_density_3.append(dist_den_3_freq, axis=1)

        return (distributed_density_1, distributed_density_2,
                distributed_density_3, ri_jk_factors)

    def get_fock_dict_II(self, wi, density_list1, density_list2, F0, mo,
                         molecule, ao_basis, eri_dict, dft_dict,
                         ri_jk_factors=None, profiler=None):
        """
        Computes the second nonlinear Fock matrices for the 3PA transition
        moments.

        :param wi:
            A list of the frequencies
        :param density_list1:
            The one-time transformed compounded densities
        :param density_list2:
            The two-time transformed compounded densities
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
        :param ri_jk_factors:
            The RI-JK factors from get_densities_II, or None.
        :param profiler:
            The profiler.

        :return:
            A dictionary of compounded first-order Fock matrices
        """

        if self.rank == mpi_master():
            self._print_fock_header()

        # generate key-frequency pairs

        key_freq_pairs = []

        for w in wi:
            for key in ['Ffxx', 'Ffyy', 'Ffzz', 'Ffxy', 'Ffxz', 'Ffyz']:
                key_freq_pairs.append((key, w))

        # examine checkpoint file for distributed Focks

        if self.checkpoint_file is not None:
            fpath = Path(self.checkpoint_file)
            fpath = fpath.with_name(fpath.stem)
            fock_file = str(fpath) + '_3patrans_fock_2.h5'
        else:
            fock_file = None

        if self.restart:
            if self.rank == mpi_master():
                self.restart = check_distributed_focks(fock_file,
                                                       key_freq_pairs)
            self.restart = self.comm.bcast(self.restart, mpi_master())

        # read or compute distributed Focks

        if self.restart:
            dist_focks = read_distributed_focks(fock_file, self.comm,
                                                self.ostream)
        else:
            time_start_fock = time.time()

            if self._dft:
                dist_focks = self._comp_nlr_fock(
                    mo, molecule, ao_basis, 'real', eri_dict, dft_dict,
                    density_list1, density_list2, None, '3pa_ii', profiler,
                    dens_factors=ri_jk_factors)
            else:
                dist_focks = self._comp_nlr_fock(
                    mo, molecule, ao_basis, 'real', eri_dict, None, None,
                    density_list2, None, '3pa_ii', profiler,
                    dens_factors=ri_jk_factors)

            self._print_fock_time(time.time() - time_start_fock)

            write_distributed_focks(fock_file, dist_focks, key_freq_pairs,
                                    self.comm, self.ostream)

        # assign distributed Focks to key-frequency pairs

        focks = {'F0': F0}

        for fock_index, (key, w) in enumerate(key_freq_pairs):
            if key not in focks:
                focks[key] = {}
            focks[key][w] = DistributedArray(dist_focks.data[:, fock_index],self.comm,distribute=False)

        return focks

    def get_fock_dict(self,
                      wi,
                      first_order_dens,
                      second_order_dens,
                      third_order_dens,
                      F0,
                      mo,
                      molecule,
                      ao_basis,
                      eri_dict,
                      dft_dict=None,
                      ri_jk_factors=None,
                      profiler=None):
        """
        Computes the first nonlinear Fock matrices for the 3PA transition
        moments.

        :param wi:
            A list of the frequencies
        :param first_order_dens:
            The first-order one-time transformed compounded densities
        :param second_order_dens:
            The first-order two-time transformed compounded densities
        :param third_order_dens:
            The first-order three-time transformed compounded densities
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
        :param ri_jk_factors:
            The RI-JK factors from get_densities, or None.
        :param profiler:
            The profiler.

        :return:
            A dictionary of compounded first-order Fock matrices
        """

        if self.rank == mpi_master():
            self._print_fock_header()

        # generate key-frequency pairs

        key_freq_pairs = []

        for wb in wi:
            for key in ['Fbfx',
                        'Fbfy',
                        'Fbfz',
                        'Fbc_xx',
                        'Fbc_yy',
                        'Fbc_zz',
                        'Fbc_xy',
                        'Fbc_xz',
                        'Fbc_yz',
                        ]:

                key_freq_pairs.append((key, wb))

        for wb in wi:
            for key in ['Fbcf_xx',
                        'Fbcf_yy',
                        'Fbcf_zz',
                        'Fbcf_xy',
                        'Fbcf_xz',
                        'Fbcf_yz',
                        ]:

                key_freq_pairs.append((key, wb))

        # examine checkpoint for distributed Focks

        if self.checkpoint_file is not None:
            fpath = Path(self.checkpoint_file)
            fpath = fpath.with_name(fpath.stem)
            fock_file = str(fpath) + '_3patrans_fock_1.h5'
        else:
            fock_file = None

        if self.restart:
            if self.rank == mpi_master():
                self.restart = check_distributed_focks(fock_file,
                                                       key_freq_pairs)
            self.restart = self.comm.bcast(self.restart, mpi_master())

        # read or compute distributed Focks

        if self.restart:
            dist_focks = read_distributed_focks(fock_file, self.comm,
                                                self.ostream)
        else:
            time_start_fock = time.time()

            if self._dft:
                # Two arrays, each cut with a stride of its own, so the
                # factors go as the two sets they were collected as.
                split = None

                if ri_jk_factors is not None:
                    split = {
                        'second': (ri_jk_factors['left_occ'],
                                   ri_jk_factors['second'][0],
                                   ri_jk_factors['left_vir'],
                                   ri_jk_factors['second'][1]),
                        'third': (ri_jk_factors['left_occ'],
                                  ri_jk_factors['third'][0],
                                  ri_jk_factors['left_vir'],
                                  ri_jk_factors['third'][1]),
                    }

                dist_focks = self._comp_nlr_fock(mo, molecule, ao_basis,
                                                 'real', eri_dict,
                                                 dft_dict, first_order_dens,
                                                 second_order_dens, third_order_dens,
                                                 '3pa', profiler,
                                                 dens_factors=split)
            else:
                density_list_23 = DistributedArray(second_order_dens.data,
                                                   self.comm,
                                                   distribute=False)

                density_list_23.append(third_order_dens, axis=1)

                # One array of the two orders laid end to end, cut with one
                # stride, so the factors are one set joined in the same order.
                joined = None

                if ri_jk_factors is not None:
                    joined = (ri_jk_factors['left_occ'],
                              ri_jk_factors['second'][0] +
                              ri_jk_factors['third'][0],
                              ri_jk_factors['left_vir'],
                              ri_jk_factors['second'][1] +
                              ri_jk_factors['third'][1])

                dist_focks = self._comp_nlr_fock(mo, molecule, ao_basis,
                                                 'real', eri_dict,
                                                 None, None, None,
                                                 density_list_23, '3pa', profiler,
                                                 dens_factors=joined)

            self._print_fock_time(time.time() - time_start_fock)

            write_distributed_focks(fock_file, dist_focks, key_freq_pairs,
                                    self.comm, self.ostream)

        focks = {'F0': F0}

        for fock_index, (key, wb) in enumerate(key_freq_pairs):
            if key not in focks:
                focks[key] = {}
            focks[key][wb] = DistributedArray(dist_focks.data[:, fock_index],
                                              self.comm,
                                              distribute=False)

        return focks

    def get_e3(self, wi, Nx, N_xy, fo, fo2, fo3, nocc, norb, Xf):
        """
        Contracts E[3]

        :param wi:
            A list of freqs
        :param Nx:
            A dict of the single index response vectors in distributed form
        :param N_xy:
            A dict of the two index response vectors in distributed form
        :param fo:
            A dictionary of transformed Fock matrices of the first-order
            response vectors, from the first complex response solver
        :param fo2:
            A dictionary of transformed Fock matrices from get_fock_dict_II
        :param fo3:
            A dictionary of transformed Fock matrices of the two index
            response vectors, from the second complex response solver
            (get_nxy)
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals
        :param Xf:
            The excitation vectors of the states from the linear response
            eigensolver, scaled by -1/sqrt(2), keyed by state index.

        :return:
            A dictionary of the E[3] contractions for the 3PA transition
            moments, on the master rank
        """

        e3vec = {}

        for w_ind, w in enumerate(wi):
            vec_pack = np.array([
                fo2['Ffxx'][w].data,
                fo2['Ffyy'][w].data,
                fo2['Ffzz'][w].data,
                fo2['Ffxy'][w].data,
                fo2['Ffxz'][w].data,
                fo2['Ffyz'][w].data,
                fo[('x', w)].data,
                fo[('y', w)].data,
                fo[('z', w)].data,
                fo3[('fx', - 2 * w)].data,
                fo3[('fy', - 2 * w)].data,
                fo3[('fz', - 2 * w)].data,
                fo3[('xx', 2 * w)].data,
                fo3[('yy', 2 * w)].data,
                fo3[('zz', 2 * w)].data,
                fo3[('xy', 2 * w)].data,
                fo3[('xz', 2 * w)].data,
                fo3[('yz', 2 * w)].data,
                fo[w_ind].data,
            ]).T.copy()

            vec_pack = self._collect_vectors_in_columns(vec_pack)

            # First-order response vectors
            Nbx = ComplexResponseSolver.get_full_solution_vector(Nx[('x', w)])
            Nby = ComplexResponseSolver.get_full_solution_vector(Nx[('y', w)])
            Nbz = ComplexResponseSolver.get_full_solution_vector(Nx[('z', w)])
            Nf = LinearResponseEigenSolver.get_full_solution_vector(Xf[w_ind])

            # Second-order response vectors
            Nfx = ComplexResponseSolver.get_full_solution_vector(N_xy[('fx', - 2 * w)])
            Nfy = ComplexResponseSolver.get_full_solution_vector(N_xy[('fy', - 2 * w)])
            Nfz = ComplexResponseSolver.get_full_solution_vector(N_xy[('fz', - 2 * w)])

            Nxx = ComplexResponseSolver.get_full_solution_vector(N_xy[('xx', 2 * w)])
            Nyy = ComplexResponseSolver.get_full_solution_vector(N_xy[('yy', 2 * w)])
            Nzz = ComplexResponseSolver.get_full_solution_vector(N_xy[('zz', 2 * w)])
            Nxy = ComplexResponseSolver.get_full_solution_vector(N_xy[('xy', 2 * w)])
            Nxz = ComplexResponseSolver.get_full_solution_vector(N_xy[('xz', 2 * w)])
            Nyz = ComplexResponseSolver.get_full_solution_vector(N_xy[('yz', 2 * w)])

            if self.rank != mpi_master():
                continue

            # Fock matrices
            vec_pack = vec_pack.T.copy().reshape(-1, norb, norb)

            (ffxx, ffyy, ffzz, ffxy, ffxz, ffyz, fx, fy, fz, ffx, ffy, ffz, fxx, fyy, fzz, fxy, fxz, fyz, ff) = vec_pack

            fx = np.conjugate(fx).T
            fy = np.conjugate(fy).T
            fz = np.conjugate(fz).T

            # check these terms for factor of -1 / np.sqrt(2)
            ffx = np.conjugate(ffx).T
            ffy = np.conjugate(ffy).T
            ffz = np.conjugate(ffz).T

            fxx = np.conjugate(fxx).T
            fyy = np.conjugate(fyy).T
            fzz = np.conjugate(fzz).T
            fxy = np.conjugate(fxy).T
            fxz = np.conjugate(fxz).T
            fyz = np.conjugate(fyz).T

            ff = np.conjugate(ff).T * -1 / np.sqrt(2)

            F0_a = fo2['F0']

            # Response matrices
            # First-order response matrices
            kx = (LinearSolver.lrvec2mat(Nbx, nocc, norb)).T
            ky = (LinearSolver.lrvec2mat(Nby, nocc, norb)).T
            kz = (LinearSolver.lrvec2mat(Nbz, nocc, norb)).T
            kf = (LinearSolver.lrvec2mat(Nf, nocc, norb)).T

            # Second-order response matrices
            kfx = (LinearSolver.lrvec2mat(Nfx, nocc, norb)).T
            kfy = (LinearSolver.lrvec2mat(Nfy, nocc, norb)).T
            kfz = (LinearSolver.lrvec2mat(Nfz, nocc, norb)).T

            kxx = (LinearSolver.lrvec2mat(Nxx, nocc, norb)).T
            kyy = (LinearSolver.lrvec2mat(Nyy, nocc, norb)).T
            kzz = (LinearSolver.lrvec2mat(Nzz, nocc, norb)).T
            kxy = (LinearSolver.lrvec2mat(Nxy, nocc, norb)).T
            kxz = (LinearSolver.lrvec2mat(Nxz, nocc, norb)).T
            kyz = (LinearSolver.lrvec2mat(Nyz, nocc, norb)).T

            # XF xi terms
            xi_xfx = self._xi(kx, kfx, fx, ffx, F0_a)
            xi_xfy = self._xi(kx, kfy, fx, ffy, F0_a)
            xi_xfz = self._xi(kx, kfz, fx, ffz, F0_a)
            xi_yfx = self._xi(ky, kfx, fy, ffx, F0_a)
            xi_yfy = self._xi(ky, kfy, fy, ffy, F0_a)
            xi_yfz = self._xi(ky, kfz, fy, ffz, F0_a)
            xi_zfx = self._xi(kz, kfx, fz, ffx, F0_a)
            xi_zfy = self._xi(kz, kfy, fz, ffy, F0_a)
            xi_zfz = self._xi(kz, kfz, fz, ffz, F0_a)

            # XX xi terms
            xi_fxx = self._xi(kf, kxx, ff, fxx, F0_a)
            xi_fyy = self._xi(kf, kyy, ff, fyy, F0_a)
            xi_fzz = self._xi(kf, kzz, ff, fzz, F0_a)
            xi_fxy = self._xi(kf, kxy, ff, fxy, F0_a)
            xi_fxz = self._xi(kf, kxz, ff, fxz, F0_a)
            xi_fyz = self._xi(kf, kyz, ff, fyz, F0_a)

            # xx
            e3fock = xi_xfx.T + xi_xfx.T + xi_fxx.T + 0.5 * ffxx.T
            e3vec[('xx', w)] = self.anti_sym(-2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))

            # yy
            e3fock = xi_yfy.T + xi_yfy.T + xi_fyy.T + 0.5 * ffyy.T
            e3vec[('yy', w)] = self.anti_sym(-2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))

            # zz
            e3fock = xi_zfz.T + xi_zfz.T + xi_fzz.T + 0.5 * ffzz.T
            e3vec[('zz', w)] = self.anti_sym(-2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))

            # xy
            e3fock = xi_xfy.T + xi_yfx.T + xi_fxy.T + 0.5 * ffxy.T
            e3vec[('xy', w)] = self.anti_sym(-2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))
            e3vec[('yx', w)] = self.anti_sym(-2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))

            # xz
            e3fock = xi_xfz.T + xi_zfx.T + xi_fxz.T + 0.5 * ffxz.T
            e3vec[('xz', w)] = self.anti_sym(-2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))
            e3vec[('zx', w)] = self.anti_sym(-2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))

            # yz
            e3fock = xi_yfz.T + xi_zfy.T + xi_fyz.T + 0.5 * ffyz.T
            e3vec[('yz', w)] = self.anti_sym(-2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))
            e3vec[('zy', w)] = self.anti_sym(-2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))

        return e3vec

    def _print_summary(self, rsp_results, max_states=None):
        """
        Prints a compact summary of 3PA transition results.

        :param rsp_results:
            A dictionary containing the results of response calculation.
        :param max_states:
            Optional maximum number of states to print.
        """

        width = 92
        freqs = rsp_results['photon_energies']
        linear_strengths = rsp_results['3pa_strengths']['linear']
        circular_strengths = rsp_results['3pa_strengths']['circular']
        oscillator_strengths = rsp_results['oscillator_strengths']

        num_states = len(freqs)
        if max_states is None:
            states_to_print = num_states
        else:
            assert_msg_critical(
                isinstance(max_states, int) and max_states > 0,
                f'{type(self).__name__}.print_results: max_states should be a positive integer.'
            )
            states_to_print = min(num_states, max_states)

        self.ostream.print_blank()
        title = '3PA Transition Summary'
        self.ostream.print_header(title)
        self.ostream.print_header('-' * width)

        header = '{:>7s} {:>16s} {:>22} {:>22} {:>18}'.format(
            'State', 'Photon Energy', '3PA Str. (Linear)', '3PA Str. (Circular)', 'OPA Osc. Str.')
        self.ostream.print_header(header.ljust(width))
        self.ostream.print_header('-' * width)

        for state_ind in range(states_to_print):
            line = '{:>7d} {:>13.6f} eV'.format(
                state_ind + 1, freqs[state_ind] * hartree_in_ev())
            line += format_float(linear_strengths[state_ind], 23, 6)
            line += format_float(circular_strengths[state_ind], 23, 6)
            line += ' {:>18.4f}'.format(oscillator_strengths[state_ind])
            self.ostream.print_header(line.ljust(width))

        if states_to_print < num_states:
            self.ostream.print_blank()
            line = f'... {num_states - states_to_print} additional state(s) omitted.'
            self.ostream.print_header(line.ljust(width))

        self.ostream.print_blank()
        self.ostream.flush()

    def _print_moments(self, rsp_results):
        """
        Prints Cartesian 3PA transition moments.

        :param rsp_results:
            A dictionary containing the results of response calculation.
        """

        width = 92

        freqs = rsp_results['photon_energies']
        T_tensors = rsp_results['transition_moments']

        self.ostream.print_blank()
        title = 'Components of 3PA Transition Moments (a.u.)'
        self.ostream.print_header(title)

        # The components with indices i <= j <= k, in two tables of five.
        labels = [a + b + c for a in 'xyz' for b in 'xyz' for c in 'xyz'
                  if a <= b <= c]

        for group in [labels[:5], labels[5:]]:
            self.ostream.print_header('-' * width)

            title = '  {:<9s}{:>13s}'.format('State', 'Photon Energy')
            for label in group:
                title += ' {:>11s}'.format(f'T{label}  ')
            self.ostream.print_header(title.ljust(width))
            self.ostream.print_header('-' * width)

            for w_ind, w in enumerate(freqs):
                exec_str = '{:7d}   '.format(w_ind + 1)
                exec_str += '{:11.6f} eV'.format(w * hartree_in_ev())
                for label in group:
                    i, j, k = ('xyz'.index(comp) for comp in label)
                    exec_str += format_float(T_tensors[w_ind][i, j, k], 12, 4)
                self.ostream.print_header(exec_str.ljust(width))
            self.ostream.print_blank()

        self.ostream.print_blank()
        self.ostream.flush()

    def print_results(self, rsp_results, section='all', max_states=None):
        """
        Prints the results of 3PA transition calculation.

        :param rsp_results:
            A dictionary containing the results of response calculation.
        :param section:
            Section label.
        :param max_states:
            Optional maximum number of states to print in summary mode.
        """

        section = section.lower()
        assert_msg_critical(
            section in ['summary', 'moments', 'all'],
            f'{type(self).__name__}.print_results: Invalid section label.')

        if section == 'all':
            self.ostream.print_blank()
            title = 'Summary of Three-photon Absorption'
            self.ostream.print_header(title)
            self.ostream.print_header('=' * (len(title) + 2))
            self.ostream.print_blank()

        if section in ['summary', 'all']:
            self._print_summary(rsp_results, max_states=max_states)
        if section in ['moments', 'all']:
            self._print_moments(rsp_results)

        self.ostream.flush()

    def plot_spectrum(self,
                      rsp_results,
                      x_data=None,
                      x_unit='ev',
                      broadening_value=(1000.0 / hartree_in_wavenumber() *
                                        hartree_in_ev()),
                      broadening_unit='ev',
                      polarization='linear',
                      ax=None,
                      show_sticks=True):
        """
        Plot the 3PA transition spectrum.

        Cross sections are reported in units of
        10^-80 cm^6 s^2 photon^-2. Stick strengths are in atomic units.

        :param rsp_results:
            A dictionary containing the results of the 3PA transition calculation.
        :param x_data:
            Optional incident photon-energy or wavelength grid. If None,
            a default grid is constructed.
        :param x_unit:
           The unit of the x-axis data. Either 'au', 'ev' or 'nm'.
        :param broadening_value:
            The half-width at half-maximum in total excitation energy.
        :param broadening_unit:
            The unit of the broadening parameter. Either 'au' or 'ev'.
        :param polarization:
            Polarization channel for the cross sections and stick strengths.
            Either 'linear' or 'circular'.
        :param ax:
            The matplotlib axis to plot on. If None, a new figure is created.
        :param show_sticks:
            If True, overlay 3PA strengths in atomic units on a secondary axis.

        :return:
            The matplotlib axis object when ``ax`` is provided, otherwise
            ``None``.
        """

        assert_msg_critical(
            x_unit.lower() in ['au', 'ev', 'nm'],
            f'{type(self).__name__}.plot_spectrum: x_unit should be au, ev, or nm')
        assert_msg_critical(
            broadening_unit.lower() in ['au', 'ev'],
            f'{type(self).__name__}.plot_spectrum: broadening_unit should be au or ev')

        if x_data is None:
            energies = np.asarray(rsp_results['photon_energies'], dtype=float)

            gamma = (broadening_value if broadening_unit.lower() == 'au'
                     else broadening_value / hartree_in_ev())
            # get_spectrum takes the broadening as the HWHM in 3w, so the HWHM
            # in photon energy is gamma / 3. At 10 HWHM from its center, a
            # Lorentzian is 1/101 of its peak.
            margin = 10.0 * gamma / 3.0
            # A positive lower limit keeps the wavelengths finite.
            xmin = max(0.01 * float(np.min(energies)),
                       float(np.min(energies)) - margin)
            xmax = float(np.max(energies)) + margin
            x_data = np.linspace(xmin, xmax, 1000)

            if x_unit.lower() == 'ev':
                x_data = x_data * hartree_in_ev()
            elif x_unit.lower() == 'nm':
                x_data = 1.0 / (hartree_in_inverse_nm() * x_data[::-1])

        spectrum = self.get_spectrum(rsp_results, x_data, x_unit,
                                     broadening_value, broadening_unit,
                                     polarization)
        plotted_ax = plot_threepa_transition_spectrum(
            rsp_results, spectrum, x_unit=x_unit, polarization=polarization,
            ax=ax, show_sticks=show_sticks)

        return plotted_ax if ax is not None else None

    @staticmethod
    def get_spectrum(rsp_results,
                     x_data,
                     x_unit,
                     b_value,
                     b_unit,
                     polarization='linear'):
        """
        Gets the Lorentzian-broadened three-photon absorption spectrum.

        The spectrum uses the single beam convention and a
        Lorentzian line shape normalized in total excitation energy.

        :param rsp_results:
            A dictionary containing the results of the 3PA transition
            calculation.
        :param x_data:
            The list or array of incident photon energies or wavelengths.
        :param x_unit:
            The unit of x values. Either 'au', 'ev', or 'nm'.
        :param b_value:
            The half-width at half-maximum in total excitation energy.
        :param b_unit:
            The unit of the broadening parameter. Either 'au' or 'ev'.
        :param polarization:
            Polarization channel for the 3PA strengths. Either 'linear' or
            'circular'.

        :return:
            A dictionary containing ``x_data``, ``y_data``, ``x_label``, and
            ``y_label``. The x and y values are returned as lists. Each y value
            is the numerical cross section in units of
            10^-80 cm^6 s^2 photon^-2; multiplying it by 10^-80 gives the
            physical cross section in cm^6 s^2 photon^-2.
        """

        x_unit = x_unit.lower()
        b_unit = b_unit.lower()
        polarization = polarization.lower()
        assert_msg_critical(
            x_unit in ['au', 'ev', 'nm'],
            'ThreePATransitionDriver.get_spectrum: x_unit should be au, ev or nm')
        assert_msg_critical(
            b_unit in ['au', 'ev'],
            'ThreePATransitionDriver.get_spectrum: broadening unit should be au or ev')
        assert_msg_critical(
            polarization in ['linear', 'circular'],
            'ThreePATransitionDriver.get_spectrum: polarization should be linear or circular')

        x_data = np.asarray(x_data, dtype=float)
        energies = np.asarray(rsp_results['photon_energies'], dtype=float)
        strengths = np.asarray(rsp_results['3pa_strengths'][polarization],
                               dtype=float)

        if x_unit == 'au':
            x_au = x_data
            x_label = 'Photon energy [a.u.]'
        elif x_unit == 'ev':
            x_au = x_data / hartree_in_ev()
            x_label = 'Photon energy [eV]'
        else:
            x_au = 1.0 / (hartree_in_inverse_nm() * x_data)
            x_label = 'Wavelength [nm]'

        gamma = b_value if b_unit == 'au' else b_value / hartree_in_ev()
        alpha = fine_structure_constant()
        a0_in_cm = bohr_in_angstrom() * 1.0e-8
        c_in_cm_per_s = speed_of_light_in_vacuum_in_SI() * 100.0
        # The molecular inputs are numerical atomic-unit values.
        # Unit conversion: alpha**3 * a0**6 * t0**2 = alpha * a0**8 / c**2.
        # Reporting unit: 10^-80 cm^6 s^2 photon^-2.
        prefactor = (4.0 * np.pi**4 * alpha * a0_in_cm**8
                     / (3.0 * c_in_cm_per_s**2) * 1.0e80)

        y_data = np.zeros_like(x_au)
        for energy, strength in zip(energies, strengths):
            # Normalized in total excitation energy, with HWHM gamma.
            line_shape = gamma / (
                np.pi * ((3.0 * energy - 3.0 * x_au)**2 + gamma**2))
            y_data += prefactor * x_au**3 * strength * line_shape

        return {
            'x_data': x_data.tolist(),
            'y_data': y_data.tolist(),
            'x_label': x_label,
            'y_label': (r'3PA cross-section [$10^{-80}$ cm$^6$ s$^2$ '
                        r'photon$^{-2}$]'),
        }
