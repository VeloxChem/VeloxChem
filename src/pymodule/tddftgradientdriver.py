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
import psutil
import time
import math

from .veloxchemlib import (OverlapGeom100Driver, KineticEnergyGeom100Driver,
                           NuclearPotentialGeom100Driver,
                           NuclearPotentialGeom010Driver, FockGeom1000Driver)
from .veloxchemlib import SimdRIJGradientDriver
from .veloxchemlib import SimdRIJKGradientDriver
from .veloxchemlib import T4CScreener
from .veloxchemlib import XCMolecularGradient
from .veloxchemlib import mpi_master, mat_t, release_free_memory
from .veloxchemlib import make_matrix
from .veloxchemlib import PackedMatrix
from .matrices import Matrices
from .molecularbasis import MolecularBasis
from .tdaeigensolver import TdaEigenSolver
from .tddftorbitalresponse import TddftOrbitalResponse
from .gradientdriver import GradientDriver
from .scfgradientdriver import ScfGradientDriver
from .oneeints import compute_point_charge_gradient
from .firstorderprop import FirstOrderProperties
from .environment import get_ri_free_memory
from .errorhandler import assert_msg_critical
from .profiler import Profiler
from .inputparser import parse_input
from .sanitychecks import (molecule_sanity_check, scf_results_sanity_check,
                           get_ri_auxiliary_basis,
                           dft_and_ri_sanity_check,
                           excited_state_spin_sanity_check)


class TddftGradientDriver(GradientDriver):
    """
    Implements the analytic gradient driver for excited states at the
    Tamm-Dancoff approximation (TDA) and random phase approximation (RPA)
    level based on an SCF ground state (both HF and DFT).

    :param comm:
        The MPI communicator.
    :param ostream:
        The output stream.

    Instance variables
        - gradient: The gradient.
        - tamm_dancoff: Flag if Tamm-Dancoff approximation is employed.
        - state_deriv_index: The excited state of interest.
        - do_first_order_prop: Controls the printout of first-order properties.
        - delta_h: The displacement for finite difference.
        - do_four_point: Flag for four-point finite difference.
        - xc_screening_threshold: The value a basis function must reach over a
          grid box to be kept for it.
        - ri_gradient_memory_budget: The memory the RI term of the
          excited-state gradient may hold per rank, in GB, or None.
        - dipole_moment_origin: The origin of the dipole moments in bohr, or
          None for the center of nuclear charge.
    """

    # TODO: add response driver here?
    def __init__(self, scf_drv):
        """
        Initializes gradient driver.

        :param scf_drv:
            The Scf driver.
        """

        super().__init__(scf_drv.comm, scf_drv.ostream)
        self._debug = scf_drv._debug
        self._scf_drv = scf_drv

        # Only implemented for closed-shell.
        assert_msg_critical(
            scf_drv.scf_type == 'restricted',
            f'{type(self).__name__}: excited-state gradient not implemented for open-shell')

        self._rsp_results = None

        self._block_size_factor = 4

        self._xcfun_ldstaging = scf_drv._xcfun_ldstaging

        self.xc_screening_threshold = scf_drv.xc_screening_threshold

        self.timing = scf_drv.timing
        self.memory_profiling = scf_drv.memory_profiling

        # The memory the RI-J or RI-JK term of the excited-state gradient
        # may hold beside what the SCF's RI driver already holds, per rank, in
        # GB. None works it out from what is free when the term starts, less a
        # reserve for the node and one for each rank. A value is taken as it
        # is, with no reserves, as ScfGradientDriver.ri_gradient_memory_budget
        # is. The ground-state gradient is formed by a ScfGradientDriver of its
        # own, which takes its own budget and does not read this one.
        self.ri_gradient_memory_budget = None

        # What was predicted for the RI term where it was formed, for
        # memory profiling to hold the peak against.
        self._ri_memory_check = None
        self._peak_was_reset = False

        self.flag = 'RPA Gradient Driver'

        # flag on whether RPA or TDA is calculated
        self.tamm_dancoff = False

        # excited state information; if it is set to None,
        # all available states will be calculated.
        self.state_deriv_index = None

        self.do_first_order_prop = False
        self.relaxed_dipole_moment = None
        self.unrelaxed_dipole_moment = None
        # the origin of the dipole moments in bohr; None takes the center of
        # nuclear charge (see FirstOrderProperties)
        self.dipole_moment_origin = None

        # option dictionaries from input
        self.method_dict = {}
        self.orbrsp_dict = {}
        self.grad_dict = {}

        self._input_keywords['gradient'].update({
            'tamm_dancoff': ('bool', 'whether RPA or TDA is calculated'),
            'state_deriv_index': ('seq_fixed_int', 'excited state information'),
            'do_first_order_prop': ('bool', 'do first-order property'),
        })

    def update_settings(self,
                        grad_dict,
                        rsp_dict=None,
                        orbrsp_dict=None,
                        method_dict=None):
        """
        Updates settings in gradient driver.

        :param grad_dict:
            The input dictionary of gradient settings group.
        :param rsp_dict:
            The input dictionary of response settings group.
        :param orbrsp_dict:
            The input dictionary of orbital response settings group.
        :param method_dict:
            The input dictionary of method settings group.
        """

        if rsp_dict is None:
            rsp_dict = {}

        if method_dict is None:
            method_dict = {}

        if orbrsp_dict is None:
            orbrsp_dict = {}

        super().update_settings(grad_dict, method_dict)

        grad_keywords = {
            key: val[0] for key, val in self._input_keywords['gradient'].items()
        }

        if 'tamm_dancoff' in rsp_dict.keys():
            grad_dict['tamm_dancoff'] = rsp_dict['tamm_dancoff']
            orbrsp_dict['tamm_dancoff'] = rsp_dict['tamm_dancoff']

        if 'do_first_order_prop' in grad_dict.keys():
            orbrsp_dict['do_first_order_prop'] = grad_dict[
                'do_first_order_prop']

        parse_input(self, grad_keywords, grad_dict)

        if self.tamm_dancoff:
            self.flag = 'TDA Gradient Driver'

        self.grad_dict = dict(grad_dict)
        self.rsp_dict = dict(rsp_dict)
        self.method_dict = dict(method_dict)
        self.orbrsp_dict = dict(orbrsp_dict)

    def compute(self, molecule, basis, scf_drv, rsp_drv, rsp_results):
        """
        Performs calculation of analytical or numerical gradient.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_drv:
            The SCF driver (used by the numerical gradient, which runs the SCF
            again at each displacement).
        :param rsp_drv:
            The RPA or TDA driver.
        :param rsp_results:
            The results from the RPA or TDA calculation.
        """

        # sanity checks
        molecule_sanity_check(molecule)
        scf_results_sanity_check(self, self._scf_drv.scf_tensors)
        dft_and_ri_sanity_check(self, 'compute')
        excited_state_spin_sanity_check(self,
                                        rsp_results=rsp_results,
                                        rsp_drv=rsp_drv)

        # TODO: replace with a sanity check?
        if isinstance(rsp_drv, TdaEigenSolver):
            self.tamm_dancoff = True

        if self.rank == mpi_master():
            if self.tamm_dancoff:
                self.flag = 'TDA Gradient Driver'

            all_states = list(np.arange(1, len(rsp_results['eigenvalues']) + 1))
            if self.state_deriv_index is not None:

                # make self.state_deriv_index a tuple in case it is set as an integer
                # TODO: reconsider how state_deriv_index is used
                if isinstance(self.state_deriv_index, int):
                    self.state_deriv_index = (self.state_deriv_index,)

                error_message = f'{type(self).__name__}: some of the '
                error_message += 'selected states have not been calculated.'
                assert_msg_critical(
                    set(self.state_deriv_index).issubset(all_states),
                    error_message)
            else:
                self.state_deriv_index = all_states

            if self.numerical:
                self.print_header(self.state_deriv_index[:1])
            else:
                self.print_header(self.state_deriv_index)

        self.state_deriv_index = self.comm.bcast(self.state_deriv_index,
                                                 root=mpi_master())

        start_time = time.time()

        # The numerical gradient is calculated for the first state only.
        if self.numerical:
            self.compute_numerical(molecule, basis, scf_drv, rsp_drv,
                                   rsp_results)
        else:
            # The RI gradient reads the RI driver the SCF formed. A deep
            # copy of an SCF driver holds none until it runs the SCF itself
            # (__deepcopy__ of the SCF drivers), and an SCF driver holds none
            # after release_ri until it runs the SCF again.
            why = ('it was released after the SCF (release_ri)'
                   if self._scf_drv._ri_released else
                   'a copy of one which has not run the SCF')
            assert_msg_critical(
                not (self._scf_drv._uses_ri_jk() or
                     self._scf_drv._uses_ri_coulomb()) or
                self._scf_drv._ri_drv is not None,
                f'{type(self).__name__}: the SCF driver holds no RI driver ' +
                f'({why}); run the SCF with this driver before the gradient')

            self.compute_analytical(molecule, basis, rsp_results)

        if self.rank == mpi_master():
            self.print_geometry(molecule)
            if self.numerical:
                self.print_gradient(molecule, self.state_deriv_index[:1])
            else:
                self.print_gradient(molecule, self.state_deriv_index)

            valstr = '*** Time spent in gradient calculation: '
            valstr += '{:.2f} sec ***'.format(time.time() - start_time)
            self.ostream.print_header(valstr)
            self.ostream.print_blank()
            self.ostream.flush()

    def compute_excited_state_densities(self, molecule, basis, rsp_results):
        """
        Performs calculation of the one-particle density matrices.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param rsp_results:
            The results of the RPA or TDA calculation.
        """

        scf_tensors = self._scf_drv.scf_tensors
        if self._rsp_results is None:
            self._rsp_results = rsp_results

        assert_msg_critical(
            self._scf_drv.scf_type == 'restricted',
            f'{type(self).__name__}.compute_excited_state_densities: ' +
            'Not yet implemented for open-shell'
        )

        # compute orbital response
        orbrsp_drv = TddftOrbitalResponse(self.comm, self.ostream)
        orbrsp_drv.update_settings(self.orbrsp_dict, self.method_dict)

        # TODO: also check other attributes
        orbrsp_keywords = [
            'state_deriv_index', 'timing', 'filename', 'print_level'
        ]
        for key in orbrsp_keywords:
            if (key not in self.orbrsp_dict) and hasattr(self, key):
                setattr(orbrsp_drv, key, getattr(self, key))

        orbrsp_drv.compute(molecule, basis, scf_tensors, self._rsp_results)

        orbrsp_results = orbrsp_drv.cphf_results

        if self.rank == mpi_master():
            # only alpha part
            nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            mo = scf_tensors['C_alpha']
            mo_occ = mo[:, :nocc]
            mo_vir = mo[:, nocc:]
            nvir = mo_vir.shape[1]

        dist_cphf_ov = orbrsp_results['dist_cphf_ov']

        cphf_ao = []
        for x in range(len(dist_cphf_ov)):
            cphf_ov_x = dist_cphf_ov[x].get_full_vector(0)

            if self.rank == mpi_master():
                # CPHF/CPKS coefficients (lambda Lagrange multipliers)
                cphf_ao.append(
                    np.linalg.multi_dot(
                        [mo_occ,
                         cphf_ov_x.reshape(nocc, nvir), mo_vir.T]))

        if self.rank == mpi_master():
            cphf_ao = np.array(cphf_ao)
            unrelaxed_density_ao = orbrsp_results['unrelaxed_density_ao'].copy()
            relaxed_density_ao = (unrelaxed_density_ao + 2.0 * cphf_ao +
                                  2.0 * cphf_ao.transpose(0, 2, 1))
        else:
            unrelaxed_density_ao = None
            relaxed_density_ao = None

        return {
            'unrelaxed_density': unrelaxed_density_ao,
            'relaxed_density': relaxed_density_ao,
        }

    def compute_analytical(self, molecule, basis, rsp_results):
        """
        Performs calculation of analytical gradient.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param rsp_results:
            The results of the RPA or TDA calculation.
        """

        assert_msg_critical(
            not self._scf_drv._cpcm,
            f'{type(self).__name__}.compute_analytical: ' +
            'Analytical TDDFT gradient is not supported with CPCM solvation')
        assert_msg_critical(
            not self._scf_drv._gostshyp,
            f'{type(self).__name__}.compute_analytical: ' +
            'Analytical TDDFT gradient is not supported with GOSTSHYP ' +
            '(hydrostatic pressure)')
        assert_msg_critical(
            not self._scf_drv._pe,
            f'{type(self).__name__}.compute_analytical: ' +
            'Analytical TDDFT gradient is not supported with polarizable ' +
            'embedding')
        assert_msg_critical(
            self._scf_drv.electric_field is None,
            f'{type(self).__name__}.compute_analytical: ' +
            'Analytical TDDFT gradient is not supported with a static ' +
            'electric field')

        scf_tensors = self._scf_drv.scf_tensors
        if self._rsp_results is None:
            self._rsp_results = rsp_results

        self.ostream.print_info('Computing orbital response...')
        self.ostream.print_blank()
        self.ostream.flush()

        # compute orbital response
        orbrsp_drv = TddftOrbitalResponse(self.comm, self.ostream)
        orbrsp_drv.update_settings(self.orbrsp_dict, self.method_dict)

        # TODO: also check other attributes
        orbrsp_keywords = [
            'state_deriv_index', 'timing', 'filename', 'print_level'
        ]
        for key in orbrsp_keywords:
            if (key not in self.orbrsp_dict) and hasattr(self, key):
                setattr(orbrsp_drv, key, getattr(self, key))

        orbrsp_drv.compute(molecule, basis, scf_tensors, self._rsp_results)

        omega_ao = orbrsp_drv.compute_omega(molecule, basis, scf_tensors)

        grad_timing = {
            'Relaxed_density': 0.0,
            'Ground_state_grad': 0.0,
            'Kinetic_energy_grad': 0.0,
            'Nuclear_potential_grad': 0.0,
            'Point_charges_grad': 0.0,
            'Overlap_grad': 0.0,
            'Fock_prep': 0.0,
            'Fock_grad': 0.0,
            'Vxc_grad': 0.0,
            'Fxc_grad': 0.0,
            'Kxc_grad': 0.0,
        }

        t0 = time.time()

        orbrsp_results = orbrsp_drv.cphf_results

        # The orbital response and its omega are done and the rest of
        # the gradient reads only orbrsp_results and omega_ao; its RI set is
        # let go before the ground-state and excited-state gradient terms,
        # which choose RI or four-center from the free memory.
        orbrsp_drv.release_ri()

        natm = molecule.number_of_atoms()

        if self.rank == mpi_master():
            # only alpha part
            gs_dm = scf_tensors['D_alpha']
            nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            mo = scf_tensors['C_alpha']
            mo_occ = mo[:, :nocc]
            mo_vir = mo[:, nocc:]
            nocc = mo_occ.shape[1]
            nvir = mo_vir.shape[1]

            # TODO: check variable names and make sure they are consistent
            # with cphfsolver.
            # spin summation already included
            x_plus_y_ao = orbrsp_results['x_plus_y_ao']
            x_minus_y_ao = orbrsp_results['x_minus_y_ao']

            dof = x_plus_y_ao.shape[0]
        else:
            dof = None
        dof = self.comm.bcast(dof, root=mpi_master())

        dist_cphf_ov = orbrsp_results['dist_cphf_ov']

        cphf_ao = []
        for x in range(dof):
            cphf_ov_x = dist_cphf_ov[x].get_full_vector(0)

            if self.rank == mpi_master():
                # CPHF/CPKS coefficients (lambda Lagrange multipliers)
                cphf_ao.append(
                    np.linalg.multi_dot(
                        [mo_occ,
                         cphf_ov_x.reshape(nocc, nvir), mo_vir.T]))

        if self.rank == mpi_master():
            cphf_ao = np.array(cphf_ao)
            unrelaxed_density_ao = orbrsp_results['unrelaxed_density_ao']
            relaxed_density_ao = (unrelaxed_density_ao + 2.0 * cphf_ao +
                                  2.0 * cphf_ao.transpose(0, 2, 1))
        else:
            gs_dm = None
            relaxed_density_ao = None
            x_plus_y_ao = None
            x_minus_y_ao = None

        gs_dm = self.comm.bcast(gs_dm, root=mpi_master())
        relaxed_density_ao = self.comm.bcast(relaxed_density_ao,
                                             root=mpi_master())
        x_plus_y_ao = self.comm.bcast(x_plus_y_ao, root=mpi_master())
        x_minus_y_ao = self.comm.bcast(x_minus_y_ao, root=mpi_master())
        omega_ao = self.comm.bcast(omega_ao, root=mpi_master())

        grad_timing['Relaxed_density'] += time.time() - t0

        # ground state gradient

        self.ostream.print_info('Computing ground-state gradient...')
        self.ostream.print_blank()
        self.ostream.flush()

        t0 = time.time()

        gs_grad_drv = ScfGradientDriver(self._scf_drv)
        gs_grad_drv.update_settings(self.grad_dict, self.method_dict)

        gs_grad_drv.ostream.mute()
        gs_grad_drv.compute(molecule, basis, scf_tensors)
        gs_grad_drv.ostream.unmute()

        # The ground-state gradient runs muted, so the warning
        # ScfGradientDriver._choose_ri_gradient prints when its RI term does
        # not fit in memory is not shown. It is printed here instead.
        if gs_grad_drv._ri_fallback:
            gs_label = 'RI-JK' if self._scf_drv._uses_ri_jk() else 'RI-J'
            self.ostream.print_warning(
                'The ground-state gradient was formed from the four-center ' +
                f'integrals, as its {gs_label} gradient did not fit in the ' +
                'memory available.')
            self.ostream.print_blank()
            self.ostream.flush()

        gs_grad = gs_grad_drv.get_gradient()

        grad_timing['Ground_state_grad'] += time.time() - t0

        self.gradient = np.zeros((dof, natm, 3))

        self.ostream.print_info('Computing excited-state gradient...')
        self.ostream.print_blank()
        self.ostream.flush()

        local_atoms = molecule.partition_atoms(self.comm)

        # kinetic energy contribution to gradient

        t0 = time.time()

        kin_grad_drv = KineticEnergyGeom100Driver()

        for iatom in local_atoms:
            gmats = kin_grad_drv.compute(molecule, basis, iatom)

            for i, label in enumerate(['X', 'Y', 'Z']):
                gmat = gmats.matrix_to_numpy(label)
                for s in range(dof):
                    # Sum of alpha + beta already in relaxed_density_ao
                    self.gradient[s, iatom, i] += np.sum(
                        (gmat + gmat.T) * relaxed_density_ao[s])

            gmats = Matrices()

        grad_timing['Kinetic_energy_grad'] += time.time() - t0

        # nuclear potential contribution to gradient

        t0 = time.time()

        npot_grad_100_drv = NuclearPotentialGeom100Driver()
        npot_grad_010_drv = NuclearPotentialGeom010Driver()

        for iatom in local_atoms:
            gmats_100 = npot_grad_100_drv.compute(molecule, basis, iatom)
            gmats_010 = npot_grad_010_drv.compute(molecule, basis, iatom)

            for i, label in enumerate(['X', 'Y', 'Z']):
                gmat_100 = gmats_100.matrix_to_numpy(label)
                gmat_010 = gmats_010.matrix_to_numpy(label)

                # TODO: move minus sign into function call (such as in oneints)
                for s in range(dof):
                    # summation of alpha and beta already included
                    # in relaxed_density_ao
                    self.gradient[s, iatom, i] -= np.sum(
                        (gmat_100 + gmat_100.T) * relaxed_density_ao[s])
                    self.gradient[s, iatom,
                                  i] -= np.sum(gmat_010 * relaxed_density_ao[s])

            gmats_100 = Matrices()
            gmats_010 = Matrices()

        grad_timing['Nuclear_potential_grad'] += time.time() - t0

        # point-charge contribution to gradient

        t0 = time.time()

        if self._scf_drv.point_charges is not None:
            npoints = self._scf_drv.point_charges.shape[1]

            mm_coords = []
            mm_charges = []
            for p in range(npoints):
                xyz_p = self._scf_drv.point_charges[:3, p]
                chg_p = self._scf_drv.point_charges[3, p]
                mm_coords.append(xyz_p.copy())
                mm_charges.append(chg_p)

            for s in range(dof):
                # summation of alpha and beta already included
                # in relaxed_density_ao
                self.gradient[s] += compute_point_charge_gradient(
                    molecule, basis, relaxed_density_ao[s], mm_charges,
                    mm_coords, local_atoms)

        grad_timing['Point_charges_grad'] += time.time() - t0

        # orbital response contribution to gradient

        t0 = time.time()

        ovl_grad_drv = OverlapGeom100Driver()

        for iatom in local_atoms:
            gmats = ovl_grad_drv.compute(molecule, basis, iatom)

            for i, label in enumerate(['X', 'Y', 'Z']):
                gmat = gmats.matrix_to_numpy(label)
                for s in range(dof):
                    self.gradient[s, iatom, i] += 2.0 * np.sum(
                        (gmat + gmat.T) * omega_ao[s])
            gmats = Matrices()

        grad_timing['Overlap_grad'] += time.time() - t0

        # ERI contribution to gradient

        t0 = time.time()

        # determine the Fock type and exchange scaling factor
        if self._dft:
            if self.xcfun.is_hybrid():
                exchange_scaling_factor = self.xcfun.get_frac_exact_exchange()
                fock_type = '2jkx'
            else:
                exchange_scaling_factor = 0.0
                fock_type = 'j'
        else:
            exchange_scaling_factor = 1.0
            fock_type = '2jk'

        need_omega = (self._dft and self.xcfun.is_range_separated())
        if need_omega:
            exchange_scaling_factor = (self.xcfun.get_rs_alpha() +
                                       self.xcfun.get_rs_beta())
            erf_k_coef = -self.xcfun.get_rs_beta()
            omega = self.xcfun.get_rs_omega()
        else:
            erf_k_coef, omega = None, None

        fock_grad_drv = FockGeom1000Driver()
        fock_grad_drv._set_block_size_factor(self._block_size_factor)

        screener = T4CScreener()
        screener.partition(basis, molecule, 'eri')

        grad_timing['Fock_prep'] += time.time() - t0

        t0 = time.time()

        thresh_int = int(-math.log10(self._scf_drv.eri_thresh))

        den_mat_for_fock_gs = make_matrix(basis, mat_t.symmetric)
        den_mat_for_fock_gs.set_values(gs_dm)

        # The panel budget of the RI-JK term, which sets its batches and
        # panels and which its prediction is sized from.
        if (fock_type != 'j') and self._scf_drv._uses_ri_jk():
            ri_panel_budget = gs_grad_drv._get_ri_gradient_budget()
        else:
            ri_panel_budget = 0

        ri_label = self._choose_ri_gradient(molecule, basis, fock_type,
                                            need_omega, local_atoms,
                                            ri_panel_budget)

        if ri_label == 'RI-J':
            if self.rank == mpi_master():
                basis_ri_j = MolecularBasis.read(
                    molecule,
                    get_ri_auxiliary_basis(self._scf_drv.ri_auxiliary_basis,
                                           'RI-J'),
                    auxiliary_basis=True)
            else:
                basis_ri_j = None
            basis_ri_j = self.comm.bcast(basis_ri_j, root=mpi_master())

            # The SIMD driver forms one self term G(g, D). A cross term
            # between sides a and b is
            # [G(ga+gb, Da+Db) - G(ga-gb, Da-Db)]/8. The rel/gs sides
            # give (grad_plus - grad_minus)/4; the x - y sides are 2:1,
            # giving grad_xmy.
            ri_j_grad_drv = SimdRIJGradientDriver(
                self._scf_drv.eri_thresh)

            all_atoms = list(range(molecule.number_of_atoms()))

            ri_gvec_gs = self._compute_simd_ri_gamma(gs_dm)

            for idx in range(dof):

                den_mat_for_fock_rel = self.get_sym_mat(
                    relaxed_density_ao[idx])
                den_mat_for_fock_xmy = self.get_sym_mat(
                    x_minus_y_ao[idx])

                ri_gvec_rel = self._compute_simd_ri_gamma(
                    den_mat_for_fock_rel)
                ri_gvec_xmy = self._compute_simd_ri_gamma(
                    den_mat_for_fock_xmy)

                grad_plus = ri_j_grad_drv.compute(
                    molecule, basis, basis_ri_j,
                    ri_gvec_rel + ri_gvec_gs,
                    self._pack_symmetric_density(den_mat_for_fock_rel +
                                                 gs_dm), all_atoms,
                    list(local_atoms), self.rank == mpi_master())

                grad_minus = ri_j_grad_drv.compute(
                    molecule, basis, basis_ri_j,
                    ri_gvec_rel - ri_gvec_gs,
                    self._pack_symmetric_density(den_mat_for_fock_rel -
                                                 gs_dm), all_atoms,
                    list(local_atoms), self.rank == mpi_master())

                grad_xmy = ri_j_grad_drv.compute(
                    molecule, basis, basis_ri_j, ri_gvec_xmy,
                    self._pack_symmetric_density(den_mat_for_fock_xmy),
                    all_atoms, list(local_atoms),
                    self.rank == mpi_master())

                self.gradient[idx] += (
                    (grad_plus.to_numpy() - grad_minus.to_numpy()) / 4.0 +
                    grad_xmy.to_numpy())

        elif ri_label == 'RI-JK':

            assert_msg_critical(
                fock_type != 'j',
                f'{type(self).__name__}: RI-JK is not applicable to pure DFT')

            assert_msg_critical(
                'jkfit' in get_ri_auxiliary_basis(
                    self._scf_drv.ri_auxiliary_basis, 'RI-JK').lower(),
                f'{type(self).__name__}: RI-JK needs a jkfit auxiliary basis')

            ri_jk_drv = self._scf_drv._ri_drv

            assert_msg_critical(
                ri_jk_drv is not None and ri_jk_drv.is_prepared(),
                f'{type(self).__name__}: the RI-JK driver is not prepared')

            if self.rank == mpi_master():
                basis_ri_jk = MolecularBasis.read(
                    molecule,
                    get_ri_auxiliary_basis(self._scf_drv.ri_auxiliary_basis,
                                           'RI-JK'),
                    auxiliary_basis=True)
            else:
                basis_ri_jk = None
            basis_ri_jk = self.comm.bcast(basis_ri_jk, root=mpi_master())

            ri_jk_grad_drv = SimdRIJKGradientDriver(
                self._scf_drv.eri_thresh)

            all_atoms = list(range(molecule.number_of_atoms()))

            if self.nodes == 1:
                aux_atoms = all_atoms
            else:
                aux_atoms = list(self._scf_drv._ri_aux_atoms)

            budget = ri_panel_budget

            for idx in range(dof):

                relaxed = relaxed_density_ao[idx]

                rho_plus = gs_dm + relaxed
                rho_minus = gs_dm - relaxed

                x_plus = x_plus_y_ao[idx]
                x_minus = x_minus_y_ao[idx]

                x_anti = 0.5 * (x_plus - x_plus.T)
                x_sym = 0.5 * (x_minus + x_minus.T)

                grad_plus = self._compute_rijk_self_gradient(
                    molecule, basis, basis_ri_jk, ri_jk_grad_drv, rho_plus,
                    True, exchange_scaling_factor, need_omega, erf_k_coef,
                    omega, aux_atoms, budget, all_atoms)

                grad_minus = self._compute_rijk_self_gradient(
                    molecule, basis, basis_ri_jk, ri_jk_grad_drv, rho_minus,
                    True, exchange_scaling_factor, need_omega, erf_k_coef,
                    omega, aux_atoms, budget, all_atoms)

                # NOTE: the four-center 2jk exchange of a skew density is the
                # negative of the natural RI exchange contraction. The
                # antisymmetric part of X + Y (x_anti) is the only skew density
                # here, so its sign is restored here rather than in the general
                # driver, which also serves the symmetric densities.
                grad_xpy = -self._compute_rijk_self_gradient(
                    molecule, basis, basis_ri_jk, ri_jk_grad_drv, x_anti,
                    False, exchange_scaling_factor, need_omega, erf_k_coef,
                    omega, aux_atoms, budget, all_atoms)

                grad_xmy = self._compute_rijk_self_gradient(
                    molecule, basis, basis_ri_jk, ri_jk_grad_drv, x_sym,
                    True, exchange_scaling_factor, need_omega, erf_k_coef,
                    omega, aux_atoms, budget, all_atoms)

                self.gradient[idx] += (0.25 * (grad_plus - grad_minus) +
                                       grad_xpy + grad_xmy)

        else:
            den_mat_for_fock_rel = make_matrix(basis, mat_t.general)

            den_mat_for_fock_xpy = make_matrix(basis, mat_t.general)
            den_mat_for_fock_xpy_m_xpyT = make_matrix(basis, mat_t.general)

            den_mat_for_fock_xmy = make_matrix(basis, mat_t.general)
            den_mat_for_fock_xmy_p_xmyT = make_matrix(basis, mat_t.general)

            factor = 2.0 if fock_type == 'j' else 1.0

            for iatom in local_atoms:

                screener_atom = T4CScreener()
                screener_atom.partition_atom(basis, molecule, 'eri', iatom)

                for idx in range(dof):

                    den_mat_for_fock_rel.set_values(relaxed_density_ao[idx])

                    den_mat_for_fock_xpy.set_values(x_plus_y_ao[idx])
                    den_mat_for_fock_xpy_m_xpyT.set_values(x_plus_y_ao[idx] -
                                                           x_plus_y_ao[idx].T)

                    den_mat_for_fock_xmy.set_values(x_minus_y_ao[idx])
                    den_mat_for_fock_xmy_p_xmyT.set_values(x_minus_y_ao[idx] +
                                                           x_minus_y_ao[idx].T)

                    atomgrad_rel = fock_grad_drv.compute(
                        basis, screener_atom, screener, den_mat_for_fock_gs,
                        den_mat_for_fock_rel, iatom, fock_type,
                        exchange_scaling_factor, 0.0, thresh_int)

                    atomgrad_xpy = fock_grad_drv.compute(
                        basis, screener_atom, screener, den_mat_for_fock_xpy,
                        den_mat_for_fock_xpy_m_xpyT, iatom, fock_type,
                        exchange_scaling_factor, 0.0, thresh_int)

                    atomgrad_xmy = fock_grad_drv.compute(
                        basis, screener_atom, screener, den_mat_for_fock_xmy,
                        den_mat_for_fock_xmy_p_xmyT, iatom, fock_type,
                        exchange_scaling_factor, 0.0, thresh_int)

                    self.gradient[idx,
                                  iatom, :] += np.array(atomgrad_rel) * factor
                    self.gradient[
                        idx, iatom, :] += 0.5 * np.array(atomgrad_xpy) * factor
                    self.gradient[
                        idx, iatom, :] += 0.5 * np.array(atomgrad_xmy) * factor

                    if need_omega:
                        # for range-separated functional
                        atomgrad_rel_rs = fock_grad_drv.compute(
                            basis, screener_atom, screener, den_mat_for_fock_gs,
                            den_mat_for_fock_rel, iatom, 'kx_rs', erf_k_coef,
                            omega, thresh_int)

                        atomgrad_xpy_rs = fock_grad_drv.compute(
                            basis, screener_atom, screener,
                            den_mat_for_fock_xpy, den_mat_for_fock_xpy_m_xpyT,
                            iatom, 'kx_rs', erf_k_coef, omega, thresh_int)

                        atomgrad_xmy_rs = fock_grad_drv.compute(
                            basis, screener_atom, screener,
                            den_mat_for_fock_xmy, den_mat_for_fock_xmy_p_xmyT,
                            iatom, 'kx_rs', erf_k_coef, omega, thresh_int)

                        self.gradient[idx,
                                      iatom, :] -= np.array(atomgrad_rel_rs)
                        self.gradient[
                            idx, iatom, :] -= 0.5 * np.array(atomgrad_xpy_rs)
                        self.gradient[
                            idx, iatom, :] -= 0.5 * np.array(atomgrad_xmy_rs)

        self._mark_ri_memory_peak()
        self._print_ri_memory_check()

        # The two-electron term frees its per-thread buffers, and with RI
        # the derivative blocks of each auxiliary atom, the panels and the
        # fitted densities, in pieces the allocator keeps rather than returns.
        # Kept, they stay resident after the gradient, and in an optimization
        # the next SCF reads them as memory in use and takes a smaller RI
        # budget. They are returned here, after the RI and the four-center
        # term alike, as ScfGradientDriver does after its own.
        release_free_memory()

        grad_timing['Fock_grad'] += time.time() - t0

        # TODO: enable multiple DMs for DFT to avoid for-loops.
        if self._dft:
            xcfun_label = self._scf_drv.xcfun.get_func_label()

            xcgrad_drv = XCMolecularGradient()

            if self.xc_screening_threshold is not None:
                xcgrad_drv.set_screening_threshold(
                    self.xc_screening_threshold)

            mol_grid = self._scf_drv._mol_grid

            for s in range(dof):
                if self.rank == mpi_master():
                    rhow_dm = 0.5 * relaxed_density_ao[s]
                    rhow_dm_sym = 0.5 * (rhow_dm + rhow_dm.T)
                    xmy_sym = 0.5 * (x_minus_y_ao[s] + x_minus_y_ao[s].T)
                else:
                    rhow_dm_sym = None
                    xmy_sym = None

                rhow_dm_sym = self.comm.bcast(rhow_dm_sym, root=mpi_master())
                xmy_sym = self.comm.bcast(xmy_sym, root=mpi_master())

                xc_grad_t0 = time.time()

                tddft_xcgrad = xcgrad_drv.integrate_vxc_gradient(
                    molecule, basis, [rhow_dm_sym], [gs_dm], mol_grid,
                    xcfun_label)

                grad_timing['Vxc_grad'] += time.time() - xc_grad_t0
                xc_grad_t0 = time.time()

                tddft_xcgrad += xcgrad_drv.integrate_fxc_gradient(
                    molecule, basis, [rhow_dm_sym], [gs_dm], [gs_dm], mol_grid,
                    xcfun_label)

                tddft_xcgrad += xcgrad_drv.integrate_fxc_gradient(
                    molecule, basis, [xmy_sym], [xmy_sym], [gs_dm], mol_grid,
                    xcfun_label)

                grad_timing['Fxc_grad'] += time.time() - xc_grad_t0
                xc_grad_t0 = time.time()

                tddft_xcgrad += xcgrad_drv.integrate_kxc_gradient(
                    molecule, basis, [xmy_sym], [xmy_sym], [gs_dm], mol_grid,
                    xcfun_label)

                grad_timing['Kxc_grad'] += time.time() - xc_grad_t0

                self.gradient[s] += tddft_xcgrad

        if self.rank == mpi_master():
            for s in range(dof):
                self.gradient[s] += gs_grad

        if self.do_first_order_prop:
            if self.rank == mpi_master():
                unrelaxed_total_density = (scf_tensors['D_alpha'] +
                                           scf_tensors['D_beta'] +
                                           unrelaxed_density_ao)
                relaxed_total_density = (scf_tensors['D_alpha'] +
                                         scf_tensors['D_beta'] +
                                         relaxed_density_ao)
            else:
                unrelaxed_total_density = None
                relaxed_total_density = None

            self.unrelaxed_dipole_moment = self.compute_dipole_moment(
                molecule,
                basis,
                unrelaxed_total_density,
                dipole_moment_type='Unrelaxed')
            self.relaxed_dipole_moment = self.compute_dipole_moment(
                molecule,
                basis,
                relaxed_total_density,
                dipole_moment_type='Relaxed')

        self.gradient = self.comm.allreduce(self.gradient, op=MPI.SUM)

        if self.timing and self.rank == mpi_master():
            self.ostream.print_info('Gradient timing decomposition')
            for key, val in grad_timing.items():
                self.ostream.print_info(f'    {key:<25s}:  {val:.2f} sec')
            self.ostream.print_blank()

    def _get_ri_gradient_memory_budget(self, basis):
        """
        Gets the memory the RI-J or RI-JK term of the excited-state gradient of
        a rank may hold beside what the SCF's RI driver holds, in bytes. Every
        rank must call this.

        :param basis:
            The AO basis set.

        :return:
            The memory budget in bytes.
        """

        if self.ri_gradient_memory_budget is not None:
            return int(self.ri_gradient_memory_budget * 1.0e9)

        return get_ri_free_memory(self.comm,
                                  self._get_ri_gradient_rank_reserve(basis))

    def _get_ri_gradient_rank_reserve(self, basis):
        """
        Gets the memory a rank keeps back from the RI term of the excited-state
        gradient for what the caller of the RI driver holds beside it, in bytes.

        :param basis:
            The AO basis set.

        :return:
            The reserve in bytes, or zero where ri_gradient_memory_budget is set,
            which is then the budget as it stands.
        """

        if self.ri_gradient_memory_budget is not None:
            return 0

        # What the RI-JK term holds beside the RI driver goes as the
        # square of the basis. For each state it forms four densities, and the
        # master rank factorizes each of them (_factorize_rijk_density): for a
        # density of 3000 basis functions and full rank, the peak grew by 7.5
        # squares of the basis over the singular value decomposition of a skew
        # one and by 5 over the eigenvalue decomposition of a symmetric one.
        # Every rank then holds the two factors as arrays and packed, four
        # squares at full rank, and the symmetric part of the density with its
        # packed copy, one and a half. That is under thirteen squares at any
        # one time; sixteen are reserved, with the floor of half a gibibyte
        # the SCF gradient keeps. The RI-J term holds fewer: the densities of a
        # state and their packed copies. The exchange-correlation term runs
        # after the RI term has freed what it held, so it is not reserved for.
        nao = basis.get_dimensions_of_basis()

        return max(16 * nao * nao * 8, 512 * 1024**2)

    def _choose_ri_gradient(self, molecule, basis, fock_type, need_omega,
                            local_atoms, panel_budget):
        """
        Chooses how the two-electron term of the excited-state gradient is
        formed: with the SIMD RI-J or RI-JK gradient driver where the SCF used
        one and its peak fits in the budget, and from the four-center integrals
        otherwise. Every rank must call this.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param fock_type:
            The type of the Fock matrix, 'j' for a functional with no exact
            exchange.
        :param need_omega:
            Whether the functional is range separated.
        :param local_atoms:
            The atoms of the auxiliary basis this rank sweeps for RI-J.
        :param panel_budget:
            The budget the RI-JK term hands to the gradient driver for its
            batches and panels.

        :return:
            'RI-J', 'RI-JK', or None for the four-center integrals.
        """

        self._ri_memory_check = None

        if fock_type == 'j':
            label = 'RI-J'
            asked = self._scf_drv.ri_coulomb
            used = self._scf_drv._uses_ri_coulomb()
        else:
            label = 'RI-JK'
            asked = self._scf_drv.ri_jk
            used = self._scf_drv._uses_ri_jk()

        # The gradient follows the ground state, as the SCF gradient
        # does (ScfGradientDriver._choose_ri_gradient). An SCF which fell back
        # to the four-center integrals holds no RI driver to differentiate,
        # and the RI gradient of its energy would be the gradient of a
        # different one, so the term is formed from the four-center integrals.
        if asked and not used:
            self.ostream.print_info(
                f'The SCF formed its Fock matrices without {label}, so ' +
                'the gradient is formed from the four-center integrals.')
            self.ostream.print_blank()
            self.ostream.flush()

        if not used:
            return None

        aux_basis = MolecularBasis.read(
            molecule,
            get_ri_auxiliary_basis(self._scf_drv.ri_auxiliary_basis,
                                   label),
            ostream=None,
            auxiliary_basis=True)

        budget = min(
            self.comm.allgather(self._get_ri_gradient_memory_budget(basis)))

        # The peak of each rank, as the term will take it. A rank of RI-J
        # sweeps the atoms of local_atoms, and a rank of RI-JK those whose B
        # vectors it holds; only the master rank forms the two-center term.
        #
        # The RI-JK term factorizes each density as D = L R transposed
        # and holds a full fitted density of the rank of the factorization for
        # every auxiliary function a rank owns. What is predicted for is an
        # upper bound of that rank, from how the densities are built: the
        # columns of each lie in the occupied orbitals and in the virtual
        # orbitals reached from them by X + Y, X - Y (the unrelaxed density
        # of TddftOrbitalResponse) and the orbital response, nocc directions
        # each. For TDA, X + Y and X - Y are both X. The bound is then 4 nocc,
        # or 3 nocc for TDA, and at most the basis dimension.
        if label == 'RI-J':
            peak = SimdRIJGradientDriver(self._scf_drv.eri_thresh).peak_memory(
                molecule, basis, aux_basis, list(local_atoms),
                self.rank == mpi_master())
        else:
            if self.nodes == 1:
                aux_atoms = list(range(molecule.number_of_atoms()))
            else:
                aux_atoms = list(self._scf_drv._ri_aux_atoms)
            nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            norbs = min(basis.get_dimensions_of_basis(),
                        (3 if self.tamm_dancoff else 4) * nocc)
            peak = SimdRIJKGradientDriver(
                self._scf_drv.eri_thresh).peak_memory_general(
                    molecule, basis, aux_basis, aux_atoms, norbs, need_omega,
                    panel_budget, self.rank == mpi_master())

        # NOTE: the decision has to be the same on every rank, as the ranks add
        # shares of one gradient; it is taken from the largest peak against
        # the smallest budget.
        peaks = self.comm.allgather(peak)

        where = ('available' if self.nodes == 1 else 'on the largest rank')

        # An SCF asked for force_ri covers this gradient as well.
        force_ri = self._scf_drv.force_ri

        if (max(peaks) > budget) and force_ri:
            self.ostream.print_warning(
                f'{label} gradient would need roughly ' +
                f'{Profiler.memory_to_string(max(peaks))} of ' +
                f'{Profiler.memory_to_string(budget)} {where}; force_ri is ' +
                f'set on the SCF, so the {label} gradient is used.')
            self.ostream.print_blank()
            self.ostream.flush()

        elif max(peaks) > budget:
            self.ostream.print_warning(
                f'{label} gradient would need roughly ' +
                f'{Profiler.memory_to_string(max(peaks))} of ' +
                f'{Profiler.memory_to_string(budget)} {where}, so the ' +
                'gradient is formed from the four-center integrals.')
            self.ostream.print_blank()
            self.ostream.flush()
            return None

        self.ostream.print_info(
            f'Using the SIMD resolution of the identity ({label}) gradient.')
        self.ostream.print_blank()
        self.ostream.flush()

        if self.nodes == 1:
            needs = (f'{label} gradient needs roughly ' +
                     f'{Profiler.memory_to_string(max(peaks))} of ' +
                     f'{Profiler.memory_to_string(budget)} available.')
        else:
            needs = (f'{label} gradient needs roughly ' +
                     f'{Profiler.memory_to_string(sum(peaks))} over ' +
                     f'{self.nodes:d} ranks, ' +
                     f'{Profiler.memory_to_string(max(peaks))} of ' +
                     f'{Profiler.memory_to_string(budget)} on the largest ' +
                     'rank.')

        self.ostream.print_info(needs)
        self.ostream.print_blank()
        self.ostream.flush()

        # The peak is reset here, so that the profile reads the peak of
        # the RI term rather than that of the response or the ground-state
        # gradient before it. What this rank holds before the RI term is what
        # its peak is held against after it.
        if self.memory_profiling:
            self._peak_was_reset = Profiler.reset_peak_memory()
            self._ri_memory_check = [
                label,
                max(peaks),
                self._get_ri_gradient_rank_reserve(basis),
                psutil.Process().memory_info().rss,
                None,
            ]

        return label

    def _mark_ri_memory_peak(self):
        """
        Records, with memory profiling, what the peak of this rank grew by over
        the RI term of the gradient, which has just finished.
        """

        if self._ri_memory_check is not None:
            check = self._ri_memory_check
            # At least zero. The start is the resident memory read
            # before the RI term and the end the kernel's high-water mark, and
            # the two counters can differ by a few hundred kB, which turns a
            # growth near zero negative.
            check[4] = max(Profiler.get_peak_memory() - check[3], 0)

    def _print_ri_memory_check(self):
        """
        Prints, with memory profiling, the memory the RI term was predicted to
        need against what each rank's peak grew by over it. Every rank must
        call this.
        """

        if (not self.memory_profiling) or (self._ri_memory_check is None):
            return

        # A peak which could not be reset is that of everything before
        # the RI term as well, and what it grew by says nothing of the term.
        if not self._peak_was_reset:
            return

        label, predicted, reserve, rss_before, grown = self._ri_memory_check

        # The growth over the RI term and not the peak itself. What a rank
        # held before it was not free when the budget was taken, so it is not
        # what the prediction and the reserve were held against.
        grown_all = self.comm.allgather(grown)
        largest = max(grown_all)

        where = ('' if self.nodes == 1 else
                 f' on rank {grown_all.index(largest):d}, the largest of ' +
                 f'{self.nodes:d}')

        self.ostream.print_info(
            f'{label} gradient was predicted to need roughly ' +
            f'{Profiler.memory_to_string(predicted)}, with ' +
            f'{Profiler.memory_to_string(reserve)} reserved for the rest of ' +
            'the gradient.')
        self.ostream.print_info(
            'Peak memory grew by ' +
            f'{Profiler.memory_to_string(largest)} over the {label} ' +
            f'gradient{where}.')
        self.ostream.print_blank()
        self.ostream.flush()

    @staticmethod
    def _pack_symmetric_density(density):
        """
        Packs a symmetric density matrix into the form the SIMD driver holds.

        :param density:
            The symmetric density matrix as a numpy array.

        :return:
            The packed density matrix.
        """

        nao = density.shape[0]

        packed_density = PackedMatrix(nao, nao, mat_t.symmetric)
        packed_density.from_numpy(np.ascontiguousarray(density))

        return packed_density

    def _compute_simd_ri_gamma(self, density):
        """
        Computes the RI-J fitting coefficients of a density with the SIMD
        driver, which holds the integrals and the metric rather than a set of
        B vectors.

        :param density:
            The symmetric density matrix as a numpy array.

        :return:
            The fitting coefficients.
        """

        ri_drv = self._scf_drv._ri_drv

        mine = ri_drv.owned_parts()

        packed_density = self._pack_symmetric_density(density)

        local = np.array(ri_drv.compute_gamma(packed_density, mine),
                         dtype=np.float64)

        total = np.zeros_like(local)
        self.comm.Allreduce(local, total, op=MPI.SUM)

        return np.array(ri_drv.solve_fitting(total), dtype=np.float64)

    @staticmethod
    def _pack_general_density(density):
        """
        Packs a general matrix into the form used by the general RI-JK driver.

        :param density:
            The matrix as a numpy array.

        :return:
            The packed general matrix.
        """

        packed = PackedMatrix(density.shape[0], density.shape[1],
                              mat_t.general)
        packed.from_numpy(np.ascontiguousarray(density))

        return packed

    @staticmethod
    def _factorize_rijk_density(density):
        """
        Factorizes a density as D = L R transposed.

        A symmetric density is factored through its eigenvalues, with the sign
        of each eigenvalue carried by the right factor. Any other density is
        factored through its singular value decomposition. Small eigenvalues
        and singular values are dropped relative to the largest one, with an
        absolute floor for densities whose whole scale is numerical noise.

        :param density:
            The density as a numpy array.

        :return:
            The left and right factors.
        """

        nao = density.shape[0]

        absolute_tolerance = 1.0e-12
        relative_tolerance = 1.0e-12

        if np.allclose(density, density.T, rtol=0.0, atol=1.0e-12):

            values, vectors = np.linalg.eigh(0.5 * (density + density.T))

            scale = float(np.max(np.abs(values)))

            threshold = absolute_tolerance + relative_tolerance * scale

            keep = np.abs(values) > threshold

            if not np.any(keep):
                return np.zeros((nao, 0)), np.zeros((nao, 0))

            values = values[keep]
            vectors = vectors[:, keep]

            roots = np.sqrt(np.abs(values))
            signs = np.where(values < 0.0, -1.0, 1.0)

            return (vectors * roots[None, :],
                    vectors * (signs * roots)[None, :])

        left, singular, right_t = np.linalg.svd(density, full_matrices=False)

        scale = float(np.max(singular))

        threshold = absolute_tolerance + relative_tolerance * scale

        keep = singular > threshold

        if not np.any(keep):
            return np.zeros((nao, 0)), np.zeros((nao, 0))

        singular = singular[keep]
        left = left[:, keep]
        right = right_t[keep, :].T

        roots = np.sqrt(singular)

        return (left * roots[None, :], right * roots[None, :])

    def _compute_rijk_distributed_fit(self, molecule, basis, basis_ri_jk,
                                      ri_jk_grad_drv, bq_vectors, metric,
                                      density_for_coulomb, left, right,
                                      aux_atoms, budget, with_coulomb,
                                      exchange_scaling_factor):
        """
        Forms this rank's general RI-JK fitted densities and Omega.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param basis_ri_jk:
            The RI-JK auxiliary basis set.
        :param ri_jk_grad_drv:
            The SIMD RI-JK gradient driver.
        :param bq_vectors:
            The B vectors of the SCF's RI-JK driver (plain or attenuated).
        :param metric:
            The RI metric of those B vectors.
        :param density_for_coulomb:
            The symmetric part of the density, packed, for the Coulomb fitting.
        :param left:
            The packed left factor of the density (D = left right^T).
        :param right:
            The packed right factor of the density.
        :param aux_atoms:
            The auxiliary atoms whose B vectors this rank holds.
        :param budget:
            The panel budget in bytes.
        :param with_coulomb:
            Whether the Coulomb fitting is formed (False clears it).
        :param exchange_scaling_factor:
            The factor Omega is formed with: the fraction of exact exchange,
            or the coefficient of the attenuated exchange.

        :return:
            The distributed fit and Omega, the latter on the master rank only.
        """

        fit = ri_jk_grad_drv.mpi_local_densities_general(
            molecule, basis, basis_ri_jk, bq_vectors, density_for_coulomb,
            left, right, aux_atoms, budget, with_coulomb)

        if with_coulomb:
            local = np.array(fit.fitting(), dtype=np.float64)
            total = np.zeros_like(local)
            self.comm.Allreduce(local, total, op=MPI.SUM)
            ri_jk_grad_drv.mpi_set_fitting_general(fit, metric, total)
        else:
            ri_jk_grad_drv.mpi_clear_fitting_general(fit)

        for ipanel in range(fit.panels()):
            panel = np.ascontiguousarray(
                ri_jk_grad_drv.mpi_panel_partial_general(
                    fit, metric, ipanel))
            self.comm.Allreduce(MPI.IN_PLACE, panel, op=MPI.SUM)
            ri_jk_grad_drv.mpi_panel_absorb_general(fit, ipanel, panel)

            # Released before the next panel is formed, for the reason the
            # SCF gradient gives.
            del panel

        for ipanel in range(fit.panels()):
            panel = np.ascontiguousarray(
                ri_jk_grad_drv.mpi_gram_panel_partial_general(fit, ipanel))
            self.comm.Allreduce(MPI.IN_PLACE, panel, op=MPI.SUM)
            ri_jk_grad_drv.mpi_gram_panel_absorb_general(fit, ipanel, panel)

            # Released before the next panel is formed.
            del panel

        gram = np.zeros((fit.naux, fit.naux))

        functions = list(fit.functions())

        if functions:
            gram[np.array(functions), :] = fit.gram_rows()

        self.comm.Allreduce(MPI.IN_PLACE, gram, op=MPI.SUM)

        if self.rank == mpi_master():
            omega = ri_jk_grad_drv.mpi_omega_general(
                fit, np.ascontiguousarray(gram), exchange_scaling_factor)
        else:
            omega = PackedMatrix()

        return fit, omega

    def _compute_rijk_self_gradient(self, molecule, basis, basis_ri_jk,
                                    ri_jk_grad_drv, density, with_coulomb,
                                    exchange_scaling_factor, need_omega,
                                    erf_k_coef, omega, aux_atoms, budget,
                                    all_atoms):
        """
        Computes this rank's share of the RI-JK self gradient of a density.

        The density is factored as D = L R transposed on the master rank and
        the factors are broadcast. The returned gradient is a rank share; the
        caller's final reduction adds the shares.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param basis_ri_jk:
            The RI-JK auxiliary basis set.
        :param ri_jk_grad_drv:
            The SIMD RI-JK gradient driver.
        :param density:
            The density in the AO basis (on the master rank).
        :param with_coulomb:
            Whether the Coulomb term is included (False for a skew density).
        :param exchange_scaling_factor:
            The fraction of exact exchange.
        :param need_omega:
            Whether the functional is range separated.
        :param erf_k_coef:
            The coefficient of the attenuated exchange.
        :param omega:
            The range-separation parameter.
        :param aux_atoms:
            The auxiliary atoms whose B vectors this rank holds.
        :param budget:
            The panel budget in bytes.
        :param all_atoms:
            All atoms of the molecule.

        :return:
            This rank's share of the gradient, natoms by 3.
        """

        if self.rank == mpi_master():
            left_np, right_np = self._factorize_rijk_density(density)
        else:
            left_np, right_np = None, None

        left_np = self.comm.bcast(left_np, root=mpi_master())
        right_np = self.comm.bcast(right_np, root=mpi_master())

        if left_np.shape[1] == 0 and not with_coulomb:
            return np.zeros((molecule.number_of_atoms(), 3))

        left = self._pack_general_density(left_np)
        right = self._pack_general_density(right_np)

        nao = basis.get_dimensions_of_basis()

        density_for_coulomb = PackedMatrix(nao, nao, mat_t.symmetric)

        if with_coulomb:
            symmetric_density = 0.5 * (density + density.T)
            density_for_coulomb.from_numpy(
                np.ascontiguousarray(symmetric_density))

        if need_omega:
            fit, omega_plain = self._compute_rijk_distributed_fit(
                molecule, basis, basis_ri_jk, ri_jk_grad_drv,
                self._scf_drv._ri_drv.get_bq_vectors(),
                self._scf_drv._ri_drv.get_metric(), density_for_coulomb,
                left, right, aux_atoms, budget, with_coulomb,
                exchange_scaling_factor)

            fit_erf, omega_erf = self._compute_rijk_distributed_fit(
                molecule, basis, basis_ri_jk, ri_jk_grad_drv,
                self._scf_drv._ri_drv.get_bq_vectors_erf(),
                self._scf_drv._ri_drv.get_metric_erf(), density_for_coulomb,
                left, right, aux_atoms, budget, False, erf_k_coef)

            gradient = ri_jk_grad_drv.mpi_compute_share_rs_general(
                molecule, basis, basis_ri_jk, fit, fit_erf,
                density_for_coulomb, left, right, omega_plain, omega_erf,
                exchange_scaling_factor, erf_k_coef, omega, all_atoms,
                aux_atoms)

        else:
            fit, omega_plain = self._compute_rijk_distributed_fit(
                molecule, basis, basis_ri_jk, ri_jk_grad_drv,
                self._scf_drv._ri_drv.get_bq_vectors(),
                self._scf_drv._ri_drv.get_metric(), density_for_coulomb,
                left, right, aux_atoms, budget, with_coulomb,
                exchange_scaling_factor)

            gradient = ri_jk_grad_drv.mpi_compute_share_general(
                molecule, basis, basis_ri_jk, fit, density_for_coulomb,
                left, right, omega_plain, exchange_scaling_factor, all_atoms,
                aux_atoms)

        share = gradient.to_numpy()

        # The fitted densities of this density are freed here, and the
        # allocator keeps what they held rather than returning it. The next
        # density's fitted densities did not reuse all of it: for the TDA
        # gradient of noradrenaline (C8H11NO3) in def2-SVP with
        # def2-universal-jkfit, on one rank of twelve threads, the peak grew by
        # 709 MB over the first density and 873 MB over the first two. What is
        # kept is returned after each density, so the term peaks at the most
        # one density reaches.
        fit = None
        fit_erf = None
        release_free_memory()

        return share

    def compute_dipole_moment(self,
                              molecule,
                              basis,
                              density,
                              dipole_moment_type="Relaxed"):
        """ Computes the dipole moment based on the density.

        :param molecule:
            The molecule.
        :param basis:
            The basis set.
        :param density:
            The total density matrix (alpha + beta).
        :param dipole_moment_type:
            The type of dipole moment (Relaxed or Unrelaxed).

        """

        first_order_prop = FirstOrderProperties(
            self.comm, self.ostream, origin=self.dipole_moment_origin)
        first_order_prop.compute(molecule, basis, density)

        if self.rank == mpi_master():
            if self.tamm_dancoff:
                method = 'TDA'
            else:
                method = 'RPA'
            title = method + ' ' + dipole_moment_type + ' Dipole Moment(s) '
            first_order_prop.print_properties(molecule, title,
                                              self.state_deriv_index)
            self.ostream.print_blank()
            dipole_moment = first_order_prop.get_property('dipole moment')
            return dipole_moment
        else:
            return None

    def _get_displaced_scf_driver(self, basis, scf_drv, rsp_drv, rsp_results):
        """
        Gets the SCF driver which compute_energy runs at displaced geometries,
        which is the one handed to compute.

        :param basis:
            The basis set.
        :param scf_drv:
            The SCF driver.
        :param rsp_drv:
            The linear response driver.
        :param rsp_results:
            The dictionary containing response results.

        :return:
            The SCF driver.
        """

        return scf_drv

    def compute_energy(self, molecule, basis, scf_drv, rsp_drv, rsp_results):
        """
        Computes the energy at the current position.

        :param molecule:
            The molecule.
        :param basis:
            The basis set.
        :param scf_drv:
            The SCF driver.
        :param rsp_drv:
            The linear response driver.
        :param rsp_results:
            The dictionary containing response results.
        """

        if self.rank == mpi_master():
            if isinstance(self.state_deriv_index, int):
                state_deriv_index = self.state_deriv_index - 1
            else:
                state_deriv_index = self.state_deriv_index[0] - 1
        else:
            state_deriv_index = None
        state_deriv_index = self.comm.bcast(state_deriv_index,
                                            root=mpi_master())

        if self.numerical:
            # disable restarting scf for numerical gradient
            scf_drv.restart = False
        else:
            # always try restarting scf for analytical gradient
            scf_drv.restart = True

        scf_drv.ostream.mute()
        scf_results = scf_drv.compute(molecule, basis)
        scf_drv.ostream.unmute()

        assert_msg_critical(scf_drv.is_converged,
                            f'{type(self).__name__}: SCF did not converge')
        self._scf_drv = scf_drv

        # response should not be restarted
        rsp_drv.restart = False

        rsp_drv.ostream.mute()
        rsp_results = rsp_drv.compute(molecule, basis, scf_results)
        rsp_drv.ostream.unmute()

        assert_msg_critical(rsp_drv.is_converged,
                            f'{type(self).__name__}: response did not converge')
        self._rsp_results = rsp_results

        # The analytical gradient that follows (an optimization step)
        # reads the response's results and the type of its solver, and a
        # numerical gradient computes the response again, which sets up the
        # RI anew. The response's RI set is released so that the orbital
        # response (CPHF) decides RI or four-center with that memory free.
        rsp_drv.release_ri()

        if self.rank == mpi_master():
            scf_ene = scf_results['scf_energy']
            exc_ene = rsp_results['eigenvalues'][state_deriv_index]
            total_ene = scf_ene + exc_ene
        else:
            total_ene = None
        total_ene = self.comm.bcast(total_ene, root=mpi_master())

        return total_ene

    def compute_numerical_dipole(self,
                                 molecule,
                                 ao_basis,
                                 scf_drv,
                                 rsp_drv,
                                 field_strength=1e-5):
        """
        Performs calculation of numerical dipole moment at RPA or TDA level.

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis set.
        :param scf_drv:
            The SCF driver.
        :param rsp_drv:
            The RPA or TDA driver.
        :param field_strength:
            The strength of the external electric field.
        :return:
            The electric dipole moment vector.
        """

        # numerical dipole moment of the excited states
        assert_msg_critical(
            scf_drv.electric_field is None,
            f'{type(self).__name__}.compute_numerical_dipole: ' +
            'Numerical dipole is not supported with a static ' +
            'electric field')

        # disable restarting scf and response
        scf_drv.restart = False
        rsp_drv.restart = False

        n_states = len(self.state_deriv_index)
        dipole_moment = np.zeros((n_states, 3))
        field = [0.0, 0.0, 0.0]

        try:
            for s in range(n_states):

                self.ostream.print_info(
                    f'Processing excited state {s + 1}/{n_states}...')
                if s == n_states - 1:
                    self.ostream.print_blank()
                self.ostream.flush()

                scf_drv.ostream.mute()
                rsp_drv.ostream.mute()

                for i in range(3):
                    field[i] = field_strength
                    scf_drv.electric_field = field
                    scf_drv.compute(molecule, ao_basis)
                    scf_tensors = scf_drv.scf_tensors
                    rsp_results = rsp_drv.compute(molecule, ao_basis,
                                                  scf_tensors)
                    exc_en_plus = rsp_results['eigenvalues'][s]
                    e_plus = scf_drv.get_scf_energy() + exc_en_plus

                    field[i] = -field_strength
                    scf_drv.compute(molecule, ao_basis)
                    rsp_results = rsp_drv.compute(molecule, ao_basis,
                                                  scf_drv.scf_tensors)
                    exc_en_minus = rsp_results['eigenvalues'][s]
                    e_minus = scf_drv.get_scf_energy() + exc_en_minus

                    field[i] = 0.0
                    dipole_moment[s, i] = (-(e_plus - e_minus) /
                                           (2.0 * field_strength))

                scf_drv.ostream.unmute()
                rsp_drv.ostream.unmute()
        finally:
            # the scan leaves scf_drv.electric_field set; restore it
            scf_drv.electric_field = None

        # restore the reference (zero-field) state: the last SCF/response
        # run in the loop above was at a finite field, so scf_drv and rsp_drv
        # would otherwise keep finite-field results.
        scf_drv.ostream.mute()
        rsp_drv.ostream.mute()
        scf_drv.compute(molecule, ao_basis)
        rsp_drv.compute(molecule, ao_basis, scf_drv.scf_tensors)
        scf_drv.ostream.unmute()
        rsp_drv.ostream.unmute()

        return dipole_moment

    @staticmethod
    def get_sym_mat(array):
        """
        Gets the symmetric part of a matrix.

        :param array:
            The matrix.

        :return:
            (array + array^T) / 2.
        """

        return 0.5 * (array + array.T)
