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
from .veloxchemlib import mpi_master, hartree_in_wavenumber
from .profiler import Profiler
from .outputstream import OutputStream
from .cppsolver import ComplexResponseSolver
from .linearsolver import LinearSolver
from .nonlinearsolver import NonlinearSolver
from .distributedarray import DistributedArray
from .firstorderprop import FirstOrderProperties
from .sanitychecks import (molecule_sanity_check, scf_results_sanity_check,
                           dft_and_ri_sanity_check,
                           nonlinear_response_environment_sanity_check)
from .checkpoint import (check_distributed_focks, read_distributed_focks,
                         write_distributed_focks)


class ShgDriver(NonlinearSolver):
    """
    Implements a quadratic response driver for SHG calculations.

    # vlxtag: RHF, SHG, QR
    # vlxtag: RKS, SHG, QR

    :param comm:
        The MPI communicator.
    :param ostream:
        The output stream.

    Instance variables
        - is_converged: The flag for convergence.
        - frequencies: The frequencies.
        - comp: The list of all the gamma tensor components
        - damping: The damping parameter.
        - conv_thresh: The convergence threshold for the solver.
        - max_iter: The maximum number of solver iterations.
        - a_operator: The A operator.
        - b_operator: The B operator.
        - c_operator: The C operator.
        - a_components: Cartesian components of the A operator.
        - b_components: Cartesian components of the B operator.
        - shg_type: 'full' or 'reduced' SHG calculation.
    """

    def __init__(self, comm=None, ostream=None):
        """
        Initializes the isotropic quadratic response driver for second harmonic
        generation (SHG).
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
        self.frequencies = (0,)
        self.comp = None
        self.damping = 1000.0 / hartree_in_wavenumber()

        self.a_operator = 'dipole'
        self.b_operator = 'dipole'
        self.c_operator = 'dipole'
        self.a_components = 'xyz'
        self.b_components = 'xyz'

        self.shg_type = 'full'

        # input keywords
        self._input_keywords['response'].update({
            'frequencies': ('seq_range', 'frequencies'),
            'damping': ('float', 'damping parameter'),
            'a_operator': ('str_lower', 'A operator'),
            'b_operator': ('str_lower', 'B operator'),
            'c_operator': ('str_lower', 'C operator'),
            'shg_type': ('str_lower', 'full or reduced SHG calculation'),
        })

    def update_settings(self, rsp_dict, method_dict=None):
        """
        Updates response and method settings in SHG driver.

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
        Gets the modes of the nonlinear Fock builds this driver makes, which
        shg_type chooses.

        :return:
            A tuple of modes.
        """

        return ('shg_red',) if self.shg_type == 'reduced' else ('shg',)

    def compute(self, molecule, ao_basis, scf_results):
        """
        Computes the isotropic quadratic response function for second-harmonic
        generation.

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.

        :return:
            A dictionary of the dipole moment ('dipole'), the beta vector for
            each frequency ('beta') and its projection on the dipole moment
            ('beta_bar'), on the master rank; None on the other ranks.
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
            if self.shg_type == 'reduced':
                title = 'SHG Driver (Reduced) Setup'
            elif self.shg_type == 'full':
                title = 'SHG Driver Setup'
            self._print_header(title)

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

        linear_solver = LinearSolver(self.comm, self.ostream)
        a_grad = linear_solver.get_complex_prop_grad(self.a_operator,
                                                     self.a_components,
                                                     molecule, ao_basis,
                                                     scf_results)
        b_grad = linear_solver.get_complex_prop_grad(self.b_operator,
                                                     self.b_components,
                                                     molecule, ao_basis,
                                                     scf_results)

        if self.rank == mpi_master():
            inv_sqrt_2 = 1.0 / np.sqrt(2.0)

            a_grad = list(a_grad)
            for ind in range(len(a_grad)):
                a_grad[ind] *= inv_sqrt_2
                # Nonlinear response uses r instead of mu as the dipole operator
                if self.a_operator == 'dipole':
                    a_grad[ind] *= -1.0

            b_grad = list(b_grad)
            for ind in range(len(b_grad)):
                b_grad[ind] *= inv_sqrt_2
                # Nonlinear response uses r instead of mu as the dipole operator
                if self.b_operator == 'dipole':
                    b_grad[ind] *= -1.0

        # The A frequencies, 2w (plain addition instead of sum)
        wa = [x[0] + x[1] for x in zip(self.frequencies, self.frequencies)]

        freqpairs = [wl for wl in zip(self.frequencies, self.frequencies)]

        AB = {}

        if self.rank == mpi_master():
            A = {(op, w): v for op, v in zip('xyz', a_grad) for w in wa}
            B = {
                (op, w): v for op, v in zip('xyz', b_grad)
                for w in self.frequencies
            }

            AB.update(A)
            AB.update(B)

            # The dipole integral matrices in MO basis, used for the X[2] and
            # A[2] contractions
            X = {
                'x': 2 * self.ao2mo(mo, dipole_mats[0]),
                'y': 2 * self.ao2mo(mo, dipole_mats[1]),
                'z': 2 * self.ao2mo(mo, dipole_mats[2])
            }
        else:
            X = None
            self.comp = None

        # Computing the first-order response vectors (3 per frequency)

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

        N_drv = ComplexResponseSolver(self.comm, self.ostream)

        cpp_keywords = [
            'frequencies', 'damping', 'norm_thresh', 'lindep_thresh',
            'conv_thresh', 'max_iter', 'eri_thresh', 'timing',
            'memory_profiling', 'batch_size', 'restart', 'xcfun', 'grid_level',
            'potfile', 'electric_field', 'program_end_time', '_debug',
            '_block_size_factor',
            'ri_auxiliary_basis'
        ]

        for key in cpp_keywords:
            setattr(N_drv, key, getattr(self, key))

        if self.checkpoint_file is not None:
            fpath = Path(self.checkpoint_file)
            fpath = fpath.with_name(fpath.stem)
            N_drv.checkpoint_file = str(fpath) + '_shg.h5'

        with lend_ri(self, N_drv):
            N_results = N_drv.compute(molecule, ao_basis, scf_results, AB)

        self._is_converged = N_drv.is_converged

        Nx = N_results['solutions']
        Focks = N_results['focks']

        profiler.check_memory_usage('CPP')

        # Compute the isotropic parallel beta vector

        beta = self.compute_quad_components(Focks, freqpairs, X, d_a_mo, Nx,
                                            self.comp, scf_results, molecule,
                                            ao_basis, profiler)

        profiler.end(self.ostream)

        # The RI memory check of this driver's own Fock builds; the solvers
        # it drives print their own.
        self._print_ri_memory_check()

        self._release_freed_memory()

        # Compute dipole vector
        scf_prop = FirstOrderProperties(self.comm, self.ostream)
        scf_prop.compute_scf_prop(molecule, ao_basis, scf_results)

        if self.rank == mpi_master():

            dip = scf_prop.get_property('dipole moment')
            # Norm of dipole
            dip_norm = np.linalg.norm(dip)

            # Compute isotropic beta along molecular dipole

            self.ostream.print_blank()
            w_str = 'Electronic dipole moment'
            self.ostream.print_header(w_str)
            self.ostream.print_header('=' * (len(w_str) + 2))

            self.ostream.print_blank()
            title = '{:<12s}{:>12s}{:>19s}{:>20s}'.format(
                'Component', 'Frequency', 'Real', 'Imaginary')
            width = len(title)
            self.ostream.print_header(title.ljust(width))
            self.ostream.print_header(('-' * len(title)).ljust(width))
            self._print_component('mu_x', 0, dip[0], width)
            self._print_component('mu_y', 0, dip[1], width)
            self._print_component('mu_z', 0, dip[2], width)
            self._print_component('|mu|', 0, dip_norm, width)
            self.ostream.print_blank()
            self.ostream.print_blank()

            w_str = 'SHG hyperpolarizability'
            self.ostream.print_header(w_str)
            self.ostream.print_header('=' * (len(w_str) + 2))
            self.ostream.print_blank()
            w_str = 'Observable quantity corresponding to EFISHG experiments with '
            self.ostream.print_header(w_str.ljust(width))
            w_str = 'parallel external fields:'
            self.ostream.print_header(w_str.ljust(width))
            self.ostream.print_blank()

            w_str = 'beta(vec)_i = 1/5*sum_{j=x,y,z}(beta_ijj + beta_jij + beta_jji)'
            self.ostream.print_header(w_str.ljust(width))
            self.ostream.print_blank()
            w_str = 'beta = sum_{i=x,y,z}(beta(vec)_i * mu_i / |mu|)'
            self.ostream.print_header(w_str.ljust(width))
            self.ostream.print_blank()

            beta_bar = {}
            for freq in beta:
                beta_bar[freq] = 0.0
                for a in range(len(beta[freq])):
                    beta_bar[freq] += 1.0 / dip_norm * dip[a] * beta[freq][a]

                self.ostream.print_header(title.ljust(width))
                self.ostream.print_header(('-' * len(title)).ljust(width))
                self._print_component('beta(vec)_x', freq, beta[freq][0], width)
                self._print_component('beta(vec)_y', freq, beta[freq][1], width)
                self._print_component('beta(vec)_z', freq, beta[freq][2], width)
                self._print_component('beta', freq, beta_bar[freq], width)
                self.ostream.print_blank()

            title = 'Reference: '
            title += 'K. Ahmadzadeh, X. Li, Z. Rinkevicius, P. Norman,'
            self.ostream.print_header(title.ljust(width))
            title = '           Electron. Struct. 2022, 4, 044004.'
            self.ostream.print_header(title.ljust(width))
            title = '           (DOI: 10.1088/2516-1075/aca859)'
            self.ostream.print_header(title.ljust(width))
            self.ostream.print_blank()

            self.ostream.print_blank()
            valstr = '*** Time spent in SHG calculation: '
            valstr += '{:.2f} sec ***'.format(time.time() - start_time)
            self.ostream.print_header(valstr)
            self.ostream.print_blank()
            self.ostream.flush()

            return {
                'dipole': dip,
                'beta': beta,
                'beta_bar': beta_bar,
            }

        else:
            return None

    def compute_quad_components(self, Focks, freqpairs, X, d_a_mo, Nx, track,
                                scf_results, molecule, ao_basis, profiler):
        """
        Computes all the relevant terms to compute the isotropic quadratic
        response function used for SHG.

        :param Focks:
            The Fock matrices of the first-order response vectors, from the
            complex response solver.
        :param freqpairs:
            A list of all the frequency pairs
        :param X:
            A dictionary of matrices containing all the dipole integrals
        :param d_a_mo:
            The SCF density in MO basis
        :param Nx:
            A dictionary containing all the response vectors in distributed
            form.
        :param track:
            The tensor components (self.comp); not used.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis.
        :param profiler:
            The profiler.

        :return:
            A dictionary of the beta vector (x, y and z components) for each
            frequency, on the master rank.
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
            freqpairs, Nx, mo, nocc, norb)

        profiler.check_memory_usage('Densities')

        fock_profiler = Profiler({
            'timing': self.timing,
            'profiling': self.profiling,
            'memory_profiling': self.memory_profiling,
            'memory_tracing': self.memory_tracing,
        })

        # computing the compounded first-order Fock matrices
        fock_dict = self.get_fock_dict(freqpairs, first_order_dens,
                                       second_order_dens, F0, mo, molecule,
                                       ao_basis, eri_dict, dft_dict,
                                       fock_profiler)

        fock_profiler.end(self.ostream)

        profiler.check_memory_usage('Focks')

        e3_dict = self.get_e3(freqpairs, Nx, fock_dict, Focks, nocc, norb)

        profiler.check_memory_usage('E[3]')

        beta = {}

        for (wb, wc) in freqpairs:

            Na = {
                'x': ComplexResponseSolver.get_full_solution_vector(Nx[('x', (wb + wc))]),
                'y': ComplexResponseSolver.get_full_solution_vector(Nx[('y', (wb + wc))]),
                'z': ComplexResponseSolver.get_full_solution_vector(Nx[('z', (wb + wc))]),
            }

            Nb = {
                'x': ComplexResponseSolver.get_full_solution_vector(Nx[('x', wb)]),
                'y': ComplexResponseSolver.get_full_solution_vector(Nx[('y', wb)]),
                'z': ComplexResponseSolver.get_full_solution_vector(Nx[('z', wb)]),
            }

            if self.rank == mpi_master():

                kX = {
                    ('x', wb): self.complex_lrvec2mat(Nb['x'], nocc, norb),
                    ('y', wb): self.complex_lrvec2mat(Nb['y'], nocc, norb),
                    ('z', wb): self.complex_lrvec2mat(Nb['z'], nocc, norb),
                }

                NaE3NbNc = {'x': 0.0, 'y': 0.0, 'z': 0.0}

                NaE3NbNc['x'] += np.dot(Na['x'].T, e3_dict[('sig_x', wb)])
                NaE3NbNc['x'] += 2 * np.dot(Na['y'].T, e3_dict[('lam_xy', wb)])
                NaE3NbNc['x'] += 2 * np.dot(Na['z'].T, e3_dict[('lam_xz', wb)])

                NaE3NbNc['y'] += np.dot(Na['y'].T, e3_dict[('sig_y', wb)])
                NaE3NbNc['y'] += 2 * np.dot(Na['z'].T, e3_dict[('lam_yz', wb)])
                NaE3NbNc['y'] += 2 * np.dot(Na['x'].T, e3_dict[('lam_xy', wb)])

                NaE3NbNc['z'] += np.dot(Na['z'].T, e3_dict[('sig_z', wb)])
                NaE3NbNc['z'] += 2 * np.dot(Na['x'].T, e3_dict[('lam_xz', wb)])
                NaE3NbNc['z'] += 2 * np.dot(Na['y'].T, e3_dict[('lam_yz', wb)])

                A2 = {'x': 0.0, 'y': 0.0, 'z': 0.0}
                X2 = {'x': 0.0, 'y': 0.0, 'z': 0.0}

                # pre-compute terms for A2 and X2
                a2_kX_X = {}
                x2_kX_X = {}
                for cart_1 in 'xyz':
                    for cart_2 in 'xyz':
                        a2_kX_X[cart_1 + cart_2] = self._a2_contract(
                            kX[(cart_1, wb)], X[cart_2], d_a_mo, nocc, norb)
                        x2_kX_X[cart_1 + cart_2] = self._x2_contract(
                            kX[(cart_1, wb)], X[cart_2], d_a_mo, nocc, norb)

                for eta in 'xyz':
                    for cart in 'xyz':
                        # A2 contractions
                        A2[cart] -= 2 * np.dot(Nb[eta].T, a2_kX_X[eta + cart])
                        A2[cart] -= 2 * np.dot(Nb[cart].T, a2_kX_X[eta + eta])
                        A2[cart] -= 2 * np.dot(Nb[eta].T, a2_kX_X[cart + eta])
                        # X2 contractions
                        X2[cart] -= 2 * np.dot(Na[eta].T, x2_kX_X[eta + cart])
                        X2[cart] -= 2 * np.dot(Na[cart].T, x2_kX_X[eta + eta])
                        X2[cart] -= 2 * np.dot(Na[eta].T, x2_kX_X[cart + eta])

                # β_i(ω) = -1/5 * (<< i;j,j >> + << j;i,j >> + << j;j,i >>),
                # for j in {x,y,z}

                beta[wb] = (
                    -1 / 5 * (NaE3NbNc['x'] + A2['x'] + X2['x']),
                    -1 / 5 * (NaE3NbNc['y'] + A2['y'] + X2['y']),
                    -1 / 5 * (NaE3NbNc['z'] + A2['z'] + X2['z']),
                )

        profiler.check_memory_usage('End of SHG')

        return beta

    def get_densities(self, freqpairs, Nx, mo, nocc, norb):
        """
        Computes the densities needed for the perturbed Fock matrices.

        :param freqpairs:
            A list of the frequency pairs
        :param Nx:
            A dictionary with all the first-order response vectors in
            distributed form
        :param mo:
            A matrix containing the MO coefficients
        :param nocc:
            Number of occupied orbitals
        :param norb:
            Number of orbitals

        :return:
            The first-order one-time and two-time transformed compounded
            densities as distributed arrays. The RI-JK factors of the
            two-time ones are kept in _ri_jk_factors for get_fock_dict.
        """

        distributed_density_1 = None
        distributed_density_2 = None

        # The factors of the sigma and lambda densities, collected beside them
        # and carried on the driver. These densities are block diagonal in the
        # orbitals, each a sum of commutators of a first-order response matrix
        # with a first-order density, which is the four-factor shape of
        # rijkresponse (left_a, rights_a, left_b, rights_b).
        self._ri_jk_factors = None

        if self.rank == mpi_master() and self._uses_ri_jk():
            self._ri_jk_factors = (mo[:, :nocc], [], mo[:, nocc:], [])

        for (wb, wc) in freqpairs:

            nx = ComplexResponseSolver.get_full_solution_vector(Nx[('x', wb)])
            ny = ComplexResponseSolver.get_full_solution_vector(Nx[('y', wb)])
            nz = ComplexResponseSolver.get_full_solution_vector(Nx[('z', wb)])

            if self.rank == mpi_master():

                k_x = self.complex_lrvec2mat(nx, nocc, norb)
                k_y = self.complex_lrvec2mat(ny, nocc, norb)
                k_z = self.complex_lrvec2mat(nz, nocc, norb)

                # create the first-order single-indexed densities

                D_x = self.commut_mo_density(k_x, nocc)
                D_y = self.commut_mo_density(k_y, nocc)
                D_z = self.commut_mo_density(k_z, nocc)

                # create the first-order two-indexed densities

                D_sig_x = 4 * self.commut(k_x, D_x)
                D_sig_x += 2 * (self.commut(k_x, D_x) + self.commut(k_y, D_y) +
                                self.commut(k_z, D_z))

                D_sig_y = 4 * self.commut(k_y, D_y)
                D_sig_y += 2 * (self.commut(k_x, D_x) + self.commut(k_y, D_y) +
                                self.commut(k_z, D_z))

                D_sig_z = 4 * self.commut(k_z, D_z)
                D_sig_z += 2 * (self.commut(k_x, D_x) + self.commut(k_y, D_y) +
                                self.commut(k_z, D_z))

                D_lam_xy = self.commut(k_x, D_y) + self.commut(k_y, D_x)
                D_lam_xz = self.commut(k_x, D_z) + self.commut(k_z, D_x)
                D_lam_yz = self.commut(k_y, D_z) + self.commut(k_z, D_y)

                # The factors, before the transformation to the atomic orbitals
                # throws the block structure away. The columns below are the
                # real parts alone for the reduced way and the real and the
                # imaginary part of each for the full one; the factors follow
                # the same choice of shg_type, in the same order.
                if self._ri_jk_factors is not None:
                    mo_occ = mo[:, :nocc]
                    mo_vir = mo[:, nocc:]
                    parts = ((np.real,) if self.shg_type == 'reduced'
                             else (np.real, np.imag))
                    for dmat in (D_sig_x, D_sig_y, D_sig_z, D_lam_xy, D_lam_xz,
                                 D_lam_yz):
                        for part in parts:
                            self._ri_jk_factors[1].append(
                                np.matmul(mo_occ, part(dmat[:nocc, :nocc]).T))
                            self._ri_jk_factors[3].append(
                                np.matmul(mo_vir, part(dmat[nocc:, nocc:]).T))

                # density transformation from MO to AO basis

                D_x = np.linalg.multi_dot([mo, D_x, mo.T])
                D_y = np.linalg.multi_dot([mo, D_y, mo.T])
                D_z = np.linalg.multi_dot([mo, D_z, mo.T])

                D_sig_x = np.linalg.multi_dot([mo, D_sig_x, mo.T])
                D_sig_y = np.linalg.multi_dot([mo, D_sig_y, mo.T])
                D_sig_z = np.linalg.multi_dot([mo, D_sig_z, mo.T])

                D_lam_xy = np.linalg.multi_dot([mo, D_lam_xy, mo.T])
                D_lam_xz = np.linalg.multi_dot([mo, D_lam_xz, mo.T])
                D_lam_yz = np.linalg.multi_dot([mo, D_lam_yz, mo.T])

                dist_den_1_freq = np.hstack((
                    D_x.real.reshape(-1, 1),
                    D_x.imag.reshape(-1, 1),
                    D_y.real.reshape(-1, 1),
                    D_y.imag.reshape(-1, 1),
                    D_z.real.reshape(-1, 1),
                    D_z.imag.reshape(-1, 1),
                ))

                if self.shg_type == 'reduced':
                    dist_den_2_freq = np.hstack((
                        D_sig_x.real.reshape(-1, 1),
                        D_sig_y.real.reshape(-1, 1),
                        D_sig_z.real.reshape(-1, 1),
                        D_lam_xy.real.reshape(-1, 1),
                        D_lam_xz.real.reshape(-1, 1),
                        D_lam_yz.real.reshape(-1, 1),
                    ))

                elif self.shg_type == 'full':
                    dist_den_2_freq = np.hstack((
                        D_sig_x.real.reshape(-1, 1),
                        D_sig_x.imag.reshape(-1, 1),
                        D_sig_y.real.reshape(-1, 1),
                        D_sig_y.imag.reshape(-1, 1),
                        D_sig_z.real.reshape(-1, 1),
                        D_sig_z.imag.reshape(-1, 1),
                        D_lam_xy.real.reshape(-1, 1),
                        D_lam_xy.imag.reshape(-1, 1),
                        D_lam_xz.real.reshape(-1, 1),
                        D_lam_xz.imag.reshape(-1, 1),
                        D_lam_yz.real.reshape(-1, 1),
                        D_lam_yz.imag.reshape(-1, 1),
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
        Computes the compounded Fock matrices used for the
        isotropic quadratic response function used for SHG

        :param wi:
            A list of the frequency pairs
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
            A dictionary of compounded first-order two-time Fock matrices: six
            per frequency (sigma x, y, z and lambda xy, xz, yz), complex for
            the full SHG and real for the reduced one.
        """

        if self.rank == mpi_master():
            self._print_fock_header()

        # generate key-frequency pairs

        key_freq_pairs = []

        for (wb, wc) in wi:
            for key in [
                    'F_sig_x', 'F_sig_y', 'F_sig_z', 'F_lam_xy', 'F_lam_xz',
                    'F_lam_yz'
            ]:
                key_freq_pairs.append((key, wb))

        # examine checkpoint for distributed Focks

        if self.checkpoint_file is not None:
            if self.shg_type == 'reduced':
                fock_suffix = '_shg_fock_red.h5'
            elif self.shg_type == 'full':
                fock_suffix = '_shg_fock_full.h5'
            fpath = Path(self.checkpoint_file)
            fpath = fpath.with_name(fpath.stem)
            fock_file = str(fpath) + fock_suffix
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

            if self.shg_type == 'reduced':
                dist_focks = self._comp_nlr_fock(mo, molecule, ao_basis, 'real',
                                                 eri_dict, dft_dict,
                                                 first_order_dens,
                                                 second_order_dens, None,
                                                 'shg_red', profiler,
                                                 self._ri_jk_factors)
            elif self.shg_type == 'full':
                dist_focks = self._comp_nlr_fock(mo, molecule, ao_basis,
                                                 'real_and_imag', eri_dict,
                                                 dft_dict, first_order_dens,
                                                 second_order_dens, None, 'shg',
                                                 profiler, self._ri_jk_factors)

            self._print_fock_time(time.time() - time_start_fock)

            write_distributed_focks(fock_file, dist_focks, key_freq_pairs,
                                    self.comm, self.ostream)

        # assign distributed Focks to key-frequency pairs

        focks = {'F0': F0}

        for fock_index, (key, wb) in enumerate(key_freq_pairs):
            if key not in focks:
                focks[key] = {}
            focks[key][wb] = DistributedArray(dist_focks.data[:, fock_index],
                                              self.comm,
                                              distribute=False)

        return focks

    def get_e3(self, wi, Nx, fo, fo2, nocc, norb):
        """
        Contracts E[3]

        :param wi:
            A list of the frequency pairs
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

        :return:
            A dictionary of the E[3] contractions of the isotropic quadratic
            response function for SHG, on the master rank
        """

        e3vec = {}

        for (wb, wc) in wi:

            vec_pack = np.array([
                fo2[('x', wb)].data,
                fo2[('y', wb)].data,
                fo2[('z', wb)].data,
                fo['F_sig_x'][wb].data,
                fo['F_sig_y'][wb].data,
                fo['F_sig_z'][wb].data,
                fo['F_lam_xy'][wb].data,
                fo['F_lam_xz'][wb].data,
                fo['F_lam_yz'][wb].data,
            ]).T.copy()

            vec_pack = self._collect_vectors_in_columns(vec_pack)

            nx = ComplexResponseSolver.get_full_solution_vector(Nx[('x', wb)])
            ny = ComplexResponseSolver.get_full_solution_vector(Nx[('y', wb)])
            nz = ComplexResponseSolver.get_full_solution_vector(Nx[('z', wb)])

            if self.rank != mpi_master():
                continue

            vec_pack = vec_pack.T.copy().reshape(-1, norb, norb)

            (F_x, F_y, F_z, F_sig_x, F_sig_y, F_sig_z, F_lam_xy, F_lam_xz,
             F_lam_yz) = vec_pack

            F_x = np.conjugate(F_x).T
            F_y = np.conjugate(F_y).T
            F_z = np.conjugate(F_z).T

            F0_a = fo['F0']

            # Response

            k_x = (self.complex_lrvec2mat(nx, nocc, norb)).T
            k_y = (self.complex_lrvec2mat(ny, nocc, norb)).T
            k_z = (self.complex_lrvec2mat(nz, nocc, norb)).T

            # Make all Xi terms

            xi_sig_x = 3 * self._xi(k_x, k_x, F_x, F_x, F0_a)
            xi_sig_x += self._xi(k_y, k_y, F_y, F_y, F0_a)
            xi_sig_x += self._xi(k_z, k_z, F_z, F_z, F0_a)

            xi_sig_y = 3 * self._xi(k_y, k_y, F_y, F_y, F0_a)
            xi_sig_y += self._xi(k_z, k_z, F_z, F_z, F0_a)
            xi_sig_y += self._xi(k_x, k_x, F_x, F_x, F0_a)

            xi_sig_z = 3 * self._xi(k_z, k_z, F_z, F_z, F0_a)
            xi_sig_z += self._xi(k_x, k_x, F_x, F_x, F0_a)
            xi_sig_z += self._xi(k_y, k_y, F_y, F_y, F0_a)

            xi_lam_xy = self._xi(k_x, k_y, F_x, F_y, F0_a)
            xi_lam_xz = self._xi(k_x, k_z, F_x, F_z, F0_a)
            xi_lam_yz = self._xi(k_y, k_z, F_y, F_z, F0_a)

            # Store Transformed Fock Matrices

            e3fock_sig_x = xi_sig_x.T + (0.5 * F_sig_x).T
            e3fock_sig_y = xi_sig_y.T + (0.5 * F_sig_y).T
            e3fock_sig_z = xi_sig_z.T + (0.5 * F_sig_z).T

            e3fock_lam_xy = xi_lam_xy.T + (0.5 * F_lam_xy).T
            e3fock_lam_xz = xi_lam_xz.T + (0.5 * F_lam_xz).T
            e3fock_lam_yz = xi_lam_yz.T + (0.5 * F_lam_yz).T

            # Anti sym the Fock matrices and convert them to vectors

            e3vec[('sig_x', wb)] = self.anti_sym(
                -2 * LinearSolver.lrmat2vec(e3fock_sig_x, nocc, norb))
            e3vec[('sig_y', wb)] = self.anti_sym(
                -2 * LinearSolver.lrmat2vec(e3fock_sig_y, nocc, norb))
            e3vec[('sig_z', wb)] = self.anti_sym(
                -2 * LinearSolver.lrmat2vec(e3fock_sig_z, nocc, norb))

            e3vec[('lam_xy', wb)] = self.anti_sym(
                -2 * LinearSolver.lrmat2vec(e3fock_lam_xy, nocc, norb))
            e3vec[('lam_xz', wb)] = self.anti_sym(
                -2 * LinearSolver.lrmat2vec(e3fock_lam_xz, nocc, norb))
            e3vec[('lam_yz', wb)] = self.anti_sym(
                -2 * LinearSolver.lrmat2vec(e3fock_lam_yz, nocc, norb))

        return e3vec

    def _print_component(self, label, freq, value, width):
        """
        Prints SHG component.

        :param label:
            The label
        :param freq:
            The frequency
        :param value:
            The complex value
        :param width:
            The width for the output
        """

        w_str = '{:<12s}{:12.4f}{:19.8f}{:19.8f}j'.format(
            label, freq, value.real, value.imag)
        self.ostream.print_header(w_str.ljust(width))
