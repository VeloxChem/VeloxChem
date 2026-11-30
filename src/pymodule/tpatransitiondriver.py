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
                           fine_structure_constant,
                           speed_of_light_in_vacuum_in_SI)
from .profiler import Profiler
from .outputstream import OutputStream
from .cppsolver import ComplexResponseSolver
from .linearsolver import LinearSolver
from .nonlinearsolver import NonlinearSolver
from .distributedarray import DistributedArray
from .sanitychecks import (molecule_sanity_check, scf_results_sanity_check,
                           dft_and_ri_sanity_check,
                           nonlinear_response_environment_sanity_check)
from .errorhandler import assert_msg_critical
from .checkpoint import (check_distributed_focks, read_distributed_focks,
                         write_distributed_focks)
from .lreigensolver import LinearResponseEigenSolver
from .firstorderprop import FirstOrderProperties
from .resultsio import write_results_to_hdf5
from .spectrumplot import plot_tpa_transition_spectrum


class TpaTransitionDriver(NonlinearSolver):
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
        Initializes the quadratic response driver.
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

        # tpa transition settings
        self.nstates = 3

        # input keywords
        self._input_keywords['response'].update({
            'nstates': ('int', 'number of excited states'),
        })

    def _write_final_hdf5(self, fname, results):
        """
        Writes TPA transition results to the specified HDF5 file.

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

        return ('tpa_quad',)

    def compute(self, molecule, ao_basis, scf_results):
        """
        Computes the TPA transition moments and strengths.

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.

        :return:
            A dictionary containing the TPA transition results on the master
            rank, and None on the other ranks.
        """

        if self.norm_thresh is None:
            self.norm_thresh = self.conv_thresh * 1.0e-6
        if self.lindep_thresh is None:
            self.lindep_thresh = self.conv_thresh * 1.0e-6

        # The transition moments are residues of the undamped response.
        assert_msg_critical(
            self.damping == 0.0,
            'TpaTransitionDriver: damping should be zero')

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
            self._print_header('TPA Transition Driver Setup')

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
        # formed by each. The integral setup in compute_quad_components uses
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
            rpa_drv.checkpoint_file = str(fpath) + '_tpatrans_rpa.h5'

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

        freqs = [-0.5 * a for a in rpa_results['eigenvalues']]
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
            N_drv.checkpoint_file = str(fpath) + '_tpatrans_cpp.h5'

        with lend_ri(self, N_drv):
            N_results = N_drv.compute(molecule, ao_basis, scf_results, B)

        self._is_converged = N_drv.is_converged

        Nx = N_results['solutions']
        Focks = N_results['focks']
        Focks.update(rpa_results['focks'])

        profiler.check_memory_usage('CPP')

        ret_dict = self.compute_quad_components(Focks, freqs, X, d_a_mo, Nx,
                                                scf_results, molecule, ao_basis,
                                                profiler, Xf)

        self.ostream.print_blank()
        valstr = '*** Time spent in quadratic response calculation: '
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
                'excitation_details': excitation_details
            })

            # add rsp type
            ret_dict.update({'rsp_type': 'tpa_transition'})

            self.print_results(ret_dict)

            if self.filename is not None:
                self._write_final_hdf5(self.filename, ret_dict)

        return ret_dict

    def compute_quad_components(self, Focks, freqs, X, d_a_mo, Nx, scf_results,
                                molecule, ao_basis, profiler, Xf):
        """
        Computes the TPA transition moments and strengths from the double
        residue of the quadratic response function.

        :param Focks:
            The Fock matrices of the first-order response vectors, from the
            complex response solver.
        :param freqs:
            The frequencies of the first-order response vectors, -w_f/2 for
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
            A dictionary of the photon energies, transition moments, TPA
            strengths and dipole moments on the master rank; None on the
            other ranks.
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
        first_order_dens, second_order_dens = self.get_densities(
            freqs, Nx, mo, nocc, norb, Xf)

        profiler.check_memory_usage('Densities')

        fock_profiler = Profiler({
            'timing': self.timing,
            'profiling': self.profiling,
            'memory_profiling': self.memory_profiling,
            'memory_tracing': self.memory_tracing,
        })

        # computing the compounded first-order Fock matrices
        fock_dict = self.get_fock_dict(freqs, first_order_dens,
                                       second_order_dens, F0, mo, molecule,
                                       ao_basis, eri_dict, dft_dict,
                                       fock_profiler)

        fock_profiler.end(self.ostream)

        profiler.check_memory_usage('Focks')

        e3_dict = self.get_e3(freqs, Nx, fock_dict, Focks, nocc, norb, Xf)

        profiler.check_memory_usage('E[3]')

        ret_dict = {}
        M_tensors = {}
        excited_state_dipole_moments = np.zeros((len(freqs), 3))

        # Compute dipole vector
        scf_prop = FirstOrderProperties(self.comm, self.ostream)
        scf_prop.compute_scf_prop(molecule, ao_basis, scf_results)

        for w_ind, w in enumerate(freqs):
            m = np.zeros((3, 3), dtype='complex128')

            N0_x = ComplexResponseSolver.get_full_solution_vector(Nx[('x', 0)])
            N0_y = ComplexResponseSolver.get_full_solution_vector(Nx[('y', 0)])
            N0_z = ComplexResponseSolver.get_full_solution_vector(Nx[('z', 0)])

            N_x = ComplexResponseSolver.get_full_solution_vector(Nx[('x', w)])
            N_y = ComplexResponseSolver.get_full_solution_vector(Nx[('y', w)])
            N_z = ComplexResponseSolver.get_full_solution_vector(Nx[('z', w)])

            Nc = LinearResponseEigenSolver.get_full_solution_vector(Xf[w_ind])

            if self.rank == mpi_master():

                Nax = self.flip_yz(N_x)
                Nay = self.flip_yz(N_y)
                Naz = self.flip_yz(N_z)

                Nax0 = self.flip_yz(N0_x)
                Nay0 = self.flip_yz(N0_y)
                Naz0 = self.flip_yz(N0_z)

                Nc_star = self.flip_yz(Nc)

                op_x = X['x']
                op_y = X['y']
                op_z = X['z']

                kx = LinearSolver.lrvec2mat(N_x, nocc, norb)
                ky = LinearSolver.lrvec2mat(N_y, nocc, norb)
                kz = LinearSolver.lrvec2mat(N_z, nocc, norb)
                kc = LinearSolver.lrvec2mat(Nc, nocc, norb)
                kc_ = LinearSolver.lrvec2mat(Nc_star, nocc, norb)

                # Double residue x-component

                ground_state_dipole_x = scf_prop.get_property(
                    'dipole moment')[0]

                A2Nc = self._a2_contract(kc, op_x, d_a_mo, nocc, norb)
                A2Nc_star = self._a2_contract(kc_, op_x, d_a_mo, nocc, norb)

                NaE3NbNc = np.dot(Nax0.T, e3_dict[('cc', w)].real)

                Nc_starA2Nc = np.dot(Nc_star.T, A2Nc)
                NcA2Nc_star = np.dot(Nc.T, A2Nc_star)

                val_A2 = -(Nc_starA2Nc + NcA2Nc_star)
                val_E3 = NaE3NbNc

                excited_state_dipole_moments[w_ind, 0] = (
                    -(val_E3 + val_A2) + ground_state_dipole_x).real

                # Double residue y-component

                ground_state_dipole_y = scf_prop.get_property(
                    'dipole moment')[1]

                A2Nc = self._a2_contract(kc, op_y, d_a_mo, nocc, norb)
                A2Nc_star = self._a2_contract(kc_, op_y, d_a_mo, nocc, norb)

                NaE3NbNc = np.dot(Nay0.T, e3_dict[('cc', w)].real)

                Nc_starA2Nc = np.dot(Nc_star.T, A2Nc)
                NcA2Nc_star = np.dot(Nc.T, A2Nc_star)

                val_A2 = -(Nc_starA2Nc + NcA2Nc_star)
                val_E3 = NaE3NbNc

                excited_state_dipole_moments[w_ind, 1] = (
                    -(val_E3 + val_A2) + ground_state_dipole_y).real

                # Double residue z-component

                ground_state_dipole_z = scf_prop.get_property(
                    'dipole moment')[2]

                A2Nc = self._a2_contract(kc, op_z, d_a_mo, nocc, norb)
                A2Nc_star = self._a2_contract(kc_, op_z, d_a_mo, nocc, norb)

                NaE3NbNc = np.dot(Naz0.T, e3_dict[('cc', w)].real)

                Nc_starA2Nc = np.dot(Nc_star.T, A2Nc)
                NcA2Nc_star = np.dot(Nc.T, A2Nc_star)

                val_A2 = -(Nc_starA2Nc + NcA2Nc_star)
                val_E3 = NaE3NbNc

                excited_state_dipole_moments[w_ind, 2] = (
                    -(val_E3 + val_A2) + ground_state_dipole_z).real

                # xx

                B2Nc = self._x2_contract(kc, op_x, d_a_mo, nocc, norb)
                A2Nc = self._a2_contract(kc, op_x, d_a_mo, nocc, norb)
                A2Nb = self._a2_contract(kx, op_x, d_a_mo, nocc, norb)

                NaE3NbNc = np.dot(Nax.T, e3_dict[('x', w)].real)
                NaB2Nc = np.dot(Nax.T, B2Nc)
                NbA2Nc = np.dot(N_x.T, A2Nc)
                NcA2Nb = np.dot(Nc.T, A2Nb)

                val_X2 = -(NaB2Nc)
                val_A2 = -(NbA2Nc + NcA2Nb)
                val_E3 = NaE3NbNc

                m[0, 0] = val_E3 + val_A2 + val_X2

                # yy

                B2Nc = self._x2_contract(kc, op_y, d_a_mo, nocc, norb)
                A2Nc = self._a2_contract(kc, op_y, d_a_mo, nocc, norb)
                A2Nb = self._a2_contract(ky, op_y, d_a_mo, nocc, norb)
                NaE3NbNc = np.dot(Nay.T, e3_dict[('y', w)].real)
                NaB2Nc = np.dot(Nay.T, B2Nc)
                NbA2Nc = np.dot(N_y.T, A2Nc)
                NcA2Nb = np.dot(Nc.T, A2Nb)

                val_X2 = -(NaB2Nc)
                val_A2 = -(NbA2Nc + NcA2Nb)
                val_E3 = NaE3NbNc

                m[1, 1] = val_E3 + val_A2 + val_X2

                # zz
                B2Nc = self._x2_contract(kc, op_z, d_a_mo, nocc, norb)
                A2Nc = self._a2_contract(kc, op_z, d_a_mo, nocc, norb)
                A2Nb = self._a2_contract(kz, op_z, d_a_mo, nocc, norb)
                NaE3NbNc = np.dot(Naz.T, e3_dict[('z', w)].real)
                NaB2Nc = np.dot(Naz.T, B2Nc)
                NbA2Nc = np.dot(N_z.T, A2Nc)
                NcA2Nb = np.dot(Nc.T, A2Nb)

                val_X2 = -(NaB2Nc)
                val_A2 = -(NbA2Nc + NcA2Nb)
                val_E3 = NaE3NbNc

                m[2, 2] = val_E3 + val_A2 + val_X2

                # A = x B = y
                B2Nc = self._x2_contract(kc, op_y, d_a_mo, nocc, norb)
                A2Nc = self._a2_contract(kc, op_x, d_a_mo, nocc, norb)
                A2Nb = self._a2_contract(ky, op_x, d_a_mo, nocc, norb)

                NaE3NbNc = np.dot(Nax.T, e3_dict[('y', w)].real)

                NaB2Nc = np.dot(Nax.T, B2Nc)
                NbA2Nc = np.dot(N_y.T, A2Nc)
                NcA2Nb = np.dot(Nc.T, A2Nb)

                val_X2 = -(NaB2Nc)
                val_A2 = -(NbA2Nc + NcA2Nb)
                val_E3 = NaE3NbNc

                m[0, 1] = val_E3 + val_A2 + val_X2
                m[1, 0] = val_E3 + val_A2 + val_X2

                # A = x B = z

                B2Nc = self._x2_contract(kc, op_z, d_a_mo, nocc, norb)
                A2Nc = self._a2_contract(kc, op_x, d_a_mo, nocc, norb)
                A2Nb = self._a2_contract(kz, op_x, d_a_mo, nocc, norb)

                NaE3NbNc = np.dot(Nax.T, e3_dict[('z', w)].real)

                NaB2Nc = np.dot(Nax.T, B2Nc)
                NbA2Nc = np.dot(N_z.T, A2Nc)
                NcA2Nb = np.dot(Nc.T, A2Nb)

                val_X2 = -(NaB2Nc)
                val_A2 = -(NbA2Nc + NcA2Nb)
                val_E3 = NaE3NbNc

                m[0, 2] = val_E3 + val_A2 + val_X2
                m[2, 0] = val_E3 + val_A2 + val_X2

                # yz

                B2Nc = self._x2_contract(kc, op_z, d_a_mo, nocc, norb)
                A2Nc = self._a2_contract(kc, op_y, d_a_mo, nocc, norb)
                A2Nb = self._a2_contract(kz, op_y, d_a_mo, nocc, norb)

                NaE3NbNc = np.dot(Nay.T, e3_dict[('z', w)].real)

                NaB2Nc = np.dot(Nay.T, B2Nc)
                NbA2Nc = np.dot(N_z.T, A2Nc)
                NcA2Nb = np.dot(Nc.T, A2Nb)

                val_X2 = -(NaB2Nc)
                val_A2 = -(NbA2Nc + NcA2Nb)
                val_E3 = NaE3NbNc

                m[1, 2] = val_E3 + val_A2 + val_X2
                m[2, 1] = val_E3 + val_A2 + val_X2

                abs_tol = 1.0e-10
                rel_tol = 1.0e-8
                real_norm = np.linalg.norm(m.real)
                imag_norm = np.linalg.norm(m.imag)
                assert_msg_critical(
                    imag_norm <= abs_tol + rel_tol * real_norm,
                    'TpaTransitionDriver: unexpected imaginary part in '
                    f'TPA transition tensor for excited state {w_ind} '
                    f'(||Im||_F = {imag_norm:.3e}, '
                    f'||Re||_F = {real_norm:.3e}, '
                    f'abs_tol = {abs_tol:.1e}, rel_tol = {rel_tol:.1e})')

                M_tensors.update({w_ind: m.real.copy()})

        # diagonalized_tensors = {}

        if self.rank == mpi_master():
            # for key, tensor in M_tensors.items():
            #     eigvals, eigvecs = np.linalg.eigh(tensor)
            #     diagonalized_tensors[key] = np.diag(eigvals)

            tpa_strengths_np = {'linear': [], 'circular': []}

            for state_ind in M_tensors.keys():
                Df = 0.0
                Dg = 0.0
                for i in range(3):
                    for j in range(3):
                        Mii = M_tensors[state_ind][(i, i)]
                        Mij = M_tensors[state_ind][(i, j)]
                        Mjj = M_tensors[state_ind][(j, j)]
                        Df += (Mii * Mjj).real
                        Dg += (Mij * Mij).real
                Df /= 30.0
                Dg /= 30.0

                D_linear = 2.0 * Df + 4.0 * Dg
                D_circular = -2.0 * Df + 6.0 * Dg

                tpa_strengths_np['linear'].append(D_linear)
                tpa_strengths_np['circular'].append(D_circular)

            tpa_strengths_np['linear'] = np.array(tpa_strengths_np['linear'])
            tpa_strengths_np['circular'] = np.array(tpa_strengths_np['circular'])

            profiler.check_memory_usage('End of QRF')

            M_tensors_np = []
            for state_ind in M_tensors.keys():
                M_tensors_np.append(M_tensors[state_ind].copy())
            M_tensors_np = np.array(M_tensors_np)

            ret_dict = {
                'photon_energies': np.array([float(-w) for w in freqs]),
                'transition_moments': M_tensors_np,
                'tpa_strengths': tpa_strengths_np,
                'excited_state_dipole_moments': excited_state_dipole_moments,
                'ground_state_dipole_moments': scf_prop.get_property('dipole moment'),
            }

            return ret_dict
        else:
            return None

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
            The first-order one-time and two-time transformed compounded
            densities as distributed arrays. The RI-JK factors of the
            two-time ones are kept in _ri_jk_factors for get_fock_dict.
        """

        distributed_density_1 = None
        distributed_density_2 = None

        # The factors of the densities which reach the Fock build. Only the
        # two-time perturbed ones are built from here, and they are real, so each
        # of them is one factor and not the two a complex one is carried by.
        self._ri_jk_factors = None

        if self.rank == mpi_master() and self._uses_ri_jk():
            self._ri_jk_factors = (mo[:, :nocc], [], mo[:, nocc:], [])

        for w_ind, w in enumerate(freqs):

            nx = ComplexResponseSolver.get_full_solution_vector(Nx[('x', w)])
            ny = ComplexResponseSolver.get_full_solution_vector(Nx[('y', w)])
            nz = ComplexResponseSolver.get_full_solution_vector(Nx[('z', w)])

            Nc = LinearResponseEigenSolver.get_full_solution_vector(Xf[w_ind])

            if self.rank == mpi_master():

                kbx = LinearSolver.lrvec2mat(nx, nocc, norb)
                kby = LinearSolver.lrvec2mat(ny, nocc, norb)
                kbz = LinearSolver.lrvec2mat(nz, nocc, norb)

                kc = LinearSolver.lrvec2mat(Nc, nocc, norb)
                kc_ = LinearSolver.lrvec2mat(self.flip_yz(Nc), nocc, norb)

                # create the first-order single-indexed densities

                Dbx = self.commut_mo_density(kbx, nocc)
                Dby = self.commut_mo_density(kby, nocc)
                Dbz = self.commut_mo_density(kbz, nocc)

                Dc = self.commut_mo_density(kc, nocc)
                Dc_ = self.commut_mo_density(kc_, nocc)

                # create the first-order two-indexed densities

                Dbcx = self.commut(kbx, Dc) + self.commut(kc, Dbx)
                Dbcy = self.commut(kby, Dc) + self.commut(kc, Dby)
                Dbcz = self.commut(kbz, Dc) + self.commut(kc, Dbz)
                Dcc_ = self.commut(kc_, Dc) + self.commut(kc, Dc_)

                # The factors, taken before the transformation to the
                # atomic orbitals and in the order the columns are laid out
                # below. The first-order densities beside them are there for the
                # quadrature alone and no Fock matrix is asked of them.
                if self._ri_jk_factors is not None:
                    for mat in (Dbcx, Dbcy, Dbcz, Dcc_):
                        ra, rb = ri_jk_general_factors(
                            mo, nocc, np.real(mat))
                        self._ri_jk_factors[1].append(ra)
                        self._ri_jk_factors[3].append(rb)

                # Density transformation from MO to AO basis

                Dbx = np.linalg.multi_dot([mo, Dbx, mo.T])
                Dby = np.linalg.multi_dot([mo, Dby, mo.T])
                Dbz = np.linalg.multi_dot([mo, Dbz, mo.T])
                Dc = np.linalg.multi_dot([mo, Dc, mo.T])
                Dc_ = np.linalg.multi_dot([mo, Dc_, mo.T])

                Dbcx = np.linalg.multi_dot([mo, Dbcx, mo.T])
                Dbcy = np.linalg.multi_dot([mo, Dbcy, mo.T])
                Dbcz = np.linalg.multi_dot([mo, Dbcz, mo.T])

                Dcc_ = np.linalg.multi_dot([mo, Dcc_, mo.T])

                distributed_density_1_freq = np.hstack((
                    Dbx.real.reshape(-1, 1),
                    Dby.real.reshape(-1, 1),
                    Dbz.real.reshape(-1, 1),
                    Dc.reshape(-1, 1),
                    Dc_.reshape(-1, 1),
                ))

                distributed_density_2_freq = np.hstack((
                    Dbcx.real.reshape(-1, 1),
                    Dbcy.real.reshape(-1, 1),
                    Dbcz.real.reshape(-1, 1),
                    Dcc_.real.reshape(-1, 1),
                ))

            else:
                distributed_density_1_freq = None
                distributed_density_2_freq = None

            distributed_density_1_freq = DistributedArray(
                distributed_density_1_freq, self.comm)
            distributed_density_2_freq = DistributedArray(
                distributed_density_2_freq, self.comm)

            if distributed_density_1 is None:
                distributed_density_1 = DistributedArray(
                    distributed_density_1_freq.data,
                    self.comm,
                    distribute=False)
            else:
                distributed_density_1.append(distributed_density_1_freq, axis=1)

            if distributed_density_2 is None:
                distributed_density_2 = DistributedArray(
                    distributed_density_2_freq.data,
                    self.comm,
                    distribute=False)
            else:
                distributed_density_2.append(distributed_density_2_freq, axis=1)

        return distributed_density_1, distributed_density_2

    def get_fock_dict(self,
                      wi,
                      first_order_dens,
                      second_order_dens,
                      F0,
                      mo,
                      molecule,
                      ao_basis,
                      eri_dict,
                      dft_dict=None,
                      profiler=None):
        """
        Computes the Fock matrices for a quadratic response function

        :param wi:
            A list of the frequencies
        :param first_order_dens:
            The first-order one-time transformed compounded densities
        :param second_order_dens:
            The first-order two-time transformed compounded densities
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

        if self.rank == mpi_master():
            self._print_fock_header()

        # generate key-frequency pairs

        key_freq_pairs = []

        for wb in wi:
            for key in ['F(bc)_x', 'F(bc)_y', 'F(bc)_z', 'F(cc)']:
                key_freq_pairs.append((key, wb))

        # examine checkpoint for distributed Focks

        if self.checkpoint_file is not None:
            fpath = Path(self.checkpoint_file)
            fpath = fpath.with_name(fpath.stem)
            fock_file = str(fpath) + '_tpatrans_fock.h5'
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

            dist_focks = self._comp_nlr_fock(mo, molecule, ao_basis, 'real',
                                             eri_dict, dft_dict,
                                             first_order_dens,
                                             second_order_dens, None,
                                             'tpa_quad', profiler,
                                             dens_factors=self._ri_jk_factors)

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

    def get_e3(self, wi, Nx, fo, fo2, nocc, norb, Xf):
        """
        Contracts E[3]

        :param wi:
            A list of freqs
        :param Nx:
            A dict of the single index response vectors in distributed form
        :param fo:
            A dictionary of transformed Fock matrices from get_fock_dict
        :param fo2:
            A dictionary of transformed Fock matrices of the first-order
            response vectors, from the complex response solver
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The total number of orbitals
        :param Xf:
            The excitation vectors of the states from the linear response
            eigensolver, scaled by -1/sqrt(2), keyed by state index.

        :return:
            A dictionary of the E[3] contractions for the TPA transition
            moments, on the master rank
        """

        e3vec = {}

        for w_ind, w in enumerate(wi):
            vec_pack = np.array([
                fo['F(bc)_x'][w].data,
                fo['F(bc)_y'][w].data,
                fo['F(bc)_z'][w].data,
                fo['F(cc)'][w].data,
                fo2[('x', w)].data,
                fo2[('y', w)].data,
                fo2[('z', w)].data,
                fo2[w_ind].data,
            ]).T.copy()

            vec_pack = self._collect_vectors_in_columns(vec_pack)

            Nbx = ComplexResponseSolver.get_full_solution_vector(Nx[('x', w)])
            Nby = ComplexResponseSolver.get_full_solution_vector(Nx[('y', w)])
            Nbz = ComplexResponseSolver.get_full_solution_vector(Nx[('z', w)])

            Nc = LinearResponseEigenSolver.get_full_solution_vector(Xf[w_ind])

            if self.rank != mpi_master():
                continue

            vec_pack = vec_pack.T.copy().reshape(-1, norb, norb)

            (fbc_x, fbc_y, fbc_z, fcc, fbx, fby, fbz, fc) = vec_pack

            fbx = np.conjugate(fbx).T
            fby = np.conjugate(fby).T
            fbz = np.conjugate(fbz).T

            fc = np.conjugate(fc).T * -1 / np.sqrt(2)
            fc_star = np.conjugate(fc).T

            F0_a = fo['F0']

            # Response

            kbx = (LinearSolver.lrvec2mat(Nbx, nocc, norb)).T
            kby = (LinearSolver.lrvec2mat(Nby, nocc, norb)).T
            kbz = (LinearSolver.lrvec2mat(Nbz, nocc, norb)).T
            kc = (LinearSolver.lrvec2mat(Nc, nocc, norb)).T
            kc_star = (LinearSolver.lrvec2mat(self.flip_yz(Nc), nocc, norb)).T

            # x
            xi = self._xi(kbx, kc, fbx, fc, F0_a)
            e3fock = xi.T + 0.5 * fbc_x.T
            e3vec[('x', w)] = self.anti_sym(
                -2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))

            # y
            xi = self._xi(kby, kc, fby, fc, F0_a)
            e3fock = xi.T + 0.5 * fbc_y.T
            e3vec[('y', w)] = self.anti_sym(
                -2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))

            # z
            xi = self._xi(kbz, kc, fbz, fc, F0_a)
            e3fock = xi.T + 0.5 * fbc_z.T
            e3vec[('z', w)] = self.anti_sym(
                -2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))

            # cc
            xi = self._xi(kc_star, kc, fc_star, fc, F0_a)
            e3fock = xi.T + 0.5 * fcc.T
            e3vec[('cc', w)] = self.anti_sym(
                -2 * LinearSolver.lrmat2vec(e3fock, nocc, norb))

        return e3vec

    def _print_summary(self, rsp_results, max_states=None):
        """
        Prints a compact summary of TPA transition results.

        :param rsp_results:
            A dictionary containing the results of response calculation.
        :param max_states:
            Optional maximum number of states to print.
        """

        width = 92
        freqs = rsp_results['photon_energies']
        linear_strengths = rsp_results['tpa_strengths']['linear']
        circular_strengths = rsp_results['tpa_strengths']['circular']
        oscillator_strengths = rsp_results['oscillator_strengths']

        num_states = len(freqs)
        if max_states is None:
            states_to_print = num_states
        else:
            assert_msg_critical(
                isinstance(max_states, int) and max_states > 0,
                'TpaTransitionDriver.print_results: max_states should be a positive integer.'
            )
            states_to_print = min(num_states, max_states)

        self.ostream.print_blank()
        title = 'TPA Transition Summary'
        self.ostream.print_header(title)
        self.ostream.print_header('-' * width)

        header = '{:>7s} {:>16s} {:>22} {:>22} {:>18}'.format(
            'State', 'Photon Energy', 'TPA Str. (Linear)', 'TPA Str. (Circular)', 'OPA Osc. Str.')
        self.ostream.print_header(header.ljust(width))
        self.ostream.print_header('-' * width)

        for state_ind in range(states_to_print):
            line = '{:>7d} {:>13.6f} eV {:>18.6f} {:>22.6f} {:>18.4f}'.format(
                state_ind + 1,
                freqs[state_ind] * hartree_in_ev(),
                linear_strengths[state_ind],
                circular_strengths[state_ind],
                oscillator_strengths[state_ind])
            self.ostream.print_header(line.ljust(width))

        if states_to_print < num_states:
            self.ostream.print_blank()
            line = f'... {num_states - states_to_print} additional state(s) omitted.'
            self.ostream.print_header(line.ljust(width))

        self.ostream.print_blank()
        self.ostream.flush()

    def _print_moments(self, rsp_results):
        """
        Prints Cartesian TPA transition moments.

        :param rsp_results:
            A dictionary containing the results of response calculation.
        """

        width = 92

        freqs = rsp_results['photon_energies']
        M_tensors = rsp_results['transition_moments']

        self.ostream.print_blank()
        title = 'Components of TPA Transition Moments (a.u.)'
        self.ostream.print_header(title)
        self.ostream.print_header('-' * width)

        title = '  {:<9s}{:>13s}{:>11s}{:>11s}{:>11s}{:>11s}{:>11s}{:>11s} '.format(
            'State', 'Photon Energy', 'Sxx  ', 'Syy  ', 'Szz  ', 'Sxy  ',
            'Sxz  ', 'Syz  ')
        self.ostream.print_header(title.ljust(width))
        self.ostream.print_header('-' * width)

        for w_ind, w in enumerate(freqs):
            exec_str = '{:7d}   '.format(w_ind + 1)
            exec_str += '{:11.6f} eV'.format(w * hartree_in_ev())
            exec_str += '{:11.4f}'.format(M_tensors[w_ind][0, 0].real)
            exec_str += '{:11.4f}'.format(M_tensors[w_ind][1, 1].real)
            exec_str += '{:11.4f}'.format(M_tensors[w_ind][2, 2].real)
            exec_str += '{:11.4f}'.format(M_tensors[w_ind][0, 1].real)
            exec_str += '{:11.4f}'.format(M_tensors[w_ind][0, 2].real)
            exec_str += '{:11.4f}'.format(M_tensors[w_ind][1, 2].real)
            self.ostream.print_header(exec_str.ljust(width))
        self.ostream.print_blank()
        self.ostream.print_blank()
        self.ostream.flush()

    def print_results(self, rsp_results, section='all', max_states=None):
        """
        Prints the results of TPA transition calculation.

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
            'TpaTransitionDriver.print_results: Invalid section label.')

        if section == 'all':
            self.ostream.print_blank()
            title = 'Summary of Two-photon Absorption'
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
        Plot the TPA transition spectrum.

        :param rsp_results:
            A dictionary containing the result of TPA transition calculation.
        :param x_data:
            Optional x-axis grid. If None, a default grid is constructed.
        :param x_unit:
            The unit of x-axis. Either 'au', 'ev', or 'nm'.
        :param broadening_value:
            The half-width at half-maximum in total excitation energy.
        :param broadening_unit:
            The unit of the broadening parameter. Either 'au' or 'ev'.
        :param polarization:
            Polarization channel for stick strengths. Either 'linear' or
            'circular'.
        :param ax:
            The matplotlib axis to plot on. If None, a new figure is created.
        :param show_sticks:
            If True, overlay stick/bar strengths on a secondary axis.

        :return:
            The matplotlib axis object when ``ax`` is provided, otherwise
            ``None``.
        """

        assert_msg_critical(
            x_unit.lower() in ['au', 'ev', 'nm'],
            'TpaTransitionDriver.plot_spectrum: x_unit should be au, ev or nm')

        assert_msg_critical(
            broadening_unit.lower() in ['au', 'ev'],
            'TpaTransitionDriver.plot_spectrum: broadening parameter should be au or ev'
        )

        if x_data is None:
            energies = np.asarray(rsp_results['photon_energies'], dtype=float)

            gamma = (broadening_value if broadening_unit.lower() == 'au'
                     else broadening_value / hartree_in_ev())
            # get_spectrum takes the broadening as the HWHM in 2w, so the HWHM
            # in photon energy is gamma / 2. At 10 HWHM from its center, a
            # Lorentzian is 1/101 of its peak.
            margin = 10.0 * gamma / 2.0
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

        plotted_ax = plot_tpa_transition_spectrum(rsp_results,
                                                  spectrum,
                                                  x_unit=x_unit,
                                                  polarization=polarization,
                                                  ax=ax,
                                                  show_sticks=show_sticks)

        return plotted_ax if ax is not None else None

    @staticmethod
    def get_spectrum(rsp_results,
                     x_data,
                     x_unit,
                     b_value,
                     b_unit,
                     polarization='linear'):
        """
        Gets two-photon absorption spectrum.

        :param rsp_results:
            A dictionary containing the result of TPA transition calculation.
        :param x_data:
            The list or array of x values.
        :param x_unit:
            The unit of x values.
        :param b_value:
            The half-width at half-maximum in total excitation energy.
        :param b_unit:
            The unit of the broadening parameter.
        :param polarization:
            Polarization channel for TPA strengths. Either 'linear' or
            'circular'.

        :return:
            A dictionary containing photon energies and TPA cross-sections.
        """

        assert_msg_critical(
            x_unit.lower() in ['au', 'ev', 'nm'],
            'TpaTransitionDriver.get_spectrum: x_data should be au, ev or nm')

        assert_msg_critical(
            b_unit.lower() in ['au', 'ev'],
            'TpaTransitionDriver.get_spectrum: broadening parameter should be au or ev'
        )

        assert_msg_critical(
            polarization.lower() in ['linear', 'circular'],
            'TpaTransitionDriver.get_spectrum: polarization should be linear or circular'
        )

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

        tpa_ene_au = []
        tpa_str = []

        for state_ind, s in enumerate(rsp_results['tpa_strengths'][polarization.lower()]):
            tpa_ene_au.append(rsp_results['photon_energies'][state_ind])
            tpa_str.append(s)

        spectrum = {}

        if x_unit.lower() == 'au':
            spectrum['x_label'] = 'Photon energy [a.u.]'
        elif x_unit.lower() == 'ev':
            spectrum['x_label'] = 'Photon energy [eV]'
        elif x_unit.lower() == 'nm':
            spectrum['x_label'] = 'Wavelength [nm]'

        spectrum['y_label'] = 'TPA cross-section [GM]'

        if x_unit.lower() == 'au':
            x_data_au = list(x_data)
        elif x_unit.lower() == 'ev':
            x_data_au = [x / au2ev for x in x_data]
        elif x_unit.lower() == 'nm':
            x_data_au = [auxnm / x for x in x_data]

        if b_unit.lower() == 'au':
            b_au = b_value
        elif b_unit.lower() == 'ev':
            b_au = b_value / au2ev

        y_data = []

        for x_au in x_data_au:
            y = 0.0
            for e, s in zip(tpa_ene_au, tpa_str):
                b_factor = b_au / ((e * 2 - x_au * 2)**2 + b_au**2)
                y += au2gm * b_factor * (s * x_au**2)
            y_data.append(y)

        spectrum['x_data'] = list(x_data)
        spectrum['y_data'] = y_data

        return spectrum
