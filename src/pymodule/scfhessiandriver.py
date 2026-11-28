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
import math
import copy

from .veloxchemlib import OverlapGeom200Driver
from .veloxchemlib import OverlapGeom101Driver
from .veloxchemlib import OverlapGeom100Driver
from .veloxchemlib import KineticEnergyGeom200Driver
from .veloxchemlib import KineticEnergyGeom101Driver
from .veloxchemlib import NuclearPotentialGeom200Driver
from .veloxchemlib import NuclearPotentialGeom020Driver
from .veloxchemlib import NuclearPotentialGeom110Driver
from .veloxchemlib import NuclearPotentialGeom101Driver
from .veloxchemlib import EcpHessianDriver
from .veloxchemlib import ElectricDipoleMomentGeom100Driver
from .veloxchemlib import FockGeom2000Driver
from .veloxchemlib import FockGeom1100Driver
from .veloxchemlib import FockGeom1010Driver
from .veloxchemlib import XCMolecularHessian
from .veloxchemlib import T4CScreener
from .veloxchemlib import make_matrix, mat_t
from .veloxchemlib import mpi_master, bohr_in_angstrom, hartree_in_kjpermol
from .griddriver import GridDriver
from .dispersionmodel import DispersionModel
from .scfgradientdriver import ScfGradientDriver
from .hessiandriver import HessianDriver
from .firstorderprop import FirstOrderProperties
from .hessianorbitalresponse import HessianOrbitalResponse
from .hessianorbitalresponseunrest import UnrestrictedHessianOrbitalResponse
from .profiler import Profiler
from .matrices import Matrices
from .dftutils import get_default_grid_level
from .errorhandler import assert_msg_critical
from .oneeints import compute_electric_dipole_integrals
from .sanitychecks import (molecule_sanity_check, scf_results_sanity_check,
                           dft_and_ri_sanity_check)


class ScfHessianDriver(HessianDriver):
    """
    Implements SCF Hessian driver.

    :param scf_drv:
        The SCF driver.

    Instance variables
        - scf_driver: The SCF driver.
        - hessian: The Hessian in Hartree per Bohr**2.
        - flag: The type of Hessian driver.
        - perturbed_density: Not set by this driver (always None).
        - do_print_hessian: The flag for printing the Hessian.
        - atom_pairs: The atom pairs to compute the Hessian for, or None for
          all atoms.
        - xc_screening_threshold: The value a basis function must reach over a
          grid box to be kept for it.
        - use_subcomms: The flag for using subcommunicators in the orbital
          response.
        - method_dict: The input dictionary of method settings.
        - cphf_dict: The input dictionary of CPHF (orbital response) settings.
    """

    def __init__(self, scf_drv):
        """
        Initializes SCF Hessian driver.
        """

        super().__init__(scf_drv.comm, scf_drv.ostream)

        self.flag = 'SCF Hessian Driver'
        self.scf_driver = scf_drv

        self.perturbed_density = None

        # flag for printing the Hessian
        self.do_print_hessian = False

        self.atom_pairs = None

        # TODO: determine _block_size_factor for SCF Hessian driver

        self._xcfun_ldstaging = scf_drv._xcfun_ldstaging

        self.xc_screening_threshold = scf_drv.xc_screening_threshold

        self.use_subcomms = False

        # option dictionaries from input, passed to the orbital response
        self.method_dict = {}
        self.cphf_dict = {}

        self._input_keywords['hessian'].update({
            'orbrsp_only':
                ('bool', 'whether to only run CPHF orbital response'),
            'use_subcomms':
                ('bool', 'whether to use subcommunicators in orbital response'),
        })

    def update_settings(self, method_dict, hess_dict=None, cphf_dict=None):
        """
        Updates settings in ScfHessianDriver.

        :param method_dict:
            The input dictionary of method settings group.
        :param hess_dict:
            The input dictionary of Hessian settings group.
        :param cphf_dict:
            The input dictionary of CPHF (orbital response) settings.
        """

        super().update_settings(method_dict, hess_dict)

        if cphf_dict is None:
            cphf_dict = {}

        self.cphf_dict = dict(cphf_dict)

    def compute(self, molecule, ao_basis, scf_results_not_used=None):
        """
        Computes the analytical or numerical nuclear Hessian.

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis set.
        :param scf_results_not_used:
            For backward compatibility.
        """

        assert_msg_critical(
            self.scf_driver.electric_field is None,
            f'{type(self).__name__}.compute: electric_field is not supported')

        # the analytical dipole gradient needs CPHF solutions for all atoms,
        # which are not available when the Hessian is restricted to atom_pairs
        if not self.numerical:
            assert_msg_critical(
                not (self.atom_pairs is not None and self.do_dipole_gradient),
                f'{type(self).__name__}.compute: do_dipole_gradient is not '
                'supported together with atom_pairs')

        scf_results = self.scf_driver.scf_results
        if scf_results is None:
            # run SCF if needed
            scf_energy_not_used = self.compute_energy(molecule, ao_basis)
            scf_results = self.scf_driver.scf_results

        # use the grid box size chosen by the SCF driver
        self._xcfun_ldstaging = self.scf_driver._xcfun_ldstaging

        # the SCF energy
        self.elec_energy = self.scf_driver.get_scf_energy()

        # sanity checks: inherit method settings from the SCF results so
        # that the DFT state is up to date before the setup header is printed
        molecule_sanity_check(molecule)
        scf_results_sanity_check(self, scf_results)
        dft_and_ri_sanity_check(self, 'compute')

        if self.rank == mpi_master():
            self.print_header()

        start_time = tm.time()

        profiler = Profiler({
            'timing': self.timing,
            'profiling': self.profiling,
            'memory_profiling': self.memory_profiling,
            'memory_tracing': self.memory_tracing,
        })

        if self.numerical:
            self.compute_numerical(molecule, ao_basis)
        else:
            if self.rank == mpi_master():
                scf_type = scf_results['scf_type']
            else:
                scf_type = None
            scf_type = self.comm.bcast(scf_type, root=mpi_master())

            if scf_type == "restricted":
                self.compute_analytical_restricted(molecule, ao_basis, profiler,
                                                   self.atom_pairs)
            else:
                self.compute_analytical_unrestricted(molecule, ao_basis,
                                                     profiler, self.atom_pairs)

        if self.rank == mpi_master():
            # print Hessian
            if self.do_print_hessian:
                self.print_geometry(molecule)
                self.ostream.print_blank()
                self.print_hessian(molecule)

            valstr = '*** Time spent in Hessian calculation: '
            valstr += '{:.2f} sec ***'.format(tm.time() - start_time)
            self.ostream.print_header(valstr)
            self.ostream.print_blank()
            self.ostream.print_blank()
            self.ostream.flush()

    def compute_analytical_restricted(self,
                                      molecule,
                                      ao_basis,
                                      profiler,
                                      atom_pairs=None):
        """
        Computes the analytical nuclear Hessian.

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis set.
        :param profiler:
            The profiler.
        :param atom_pairs:
            The atom pairs to compute the Hessian for.
        """

        assert_msg_critical(
            self.scf_driver.solvation_model is None,
            'ScfHessianDriver: Solvation model not implemented')

        assert_msg_critical(
            not self.scf_driver._gostshyp,
            'ScfHessianDriver: GOSTSHYP not implemented')

        # sanity checks
        molecule_sanity_check(molecule)
        scf_results_sanity_check(self, self.scf_driver.scf_results)
        dft_and_ri_sanity_check(self, 'compute')

        # use _determine_xc_hessian_grid_level here to ensure early exit for
        # unsupported cases
        if self._dft:
            self._determine_xc_hessian_grid_level(
                molecule, ao_basis,
                get_default_grid_level(self.scf_driver.xcfun))

        self.ostream.print_info('Computing analytical Hessian...')
        self.ostream.print_blank()
        hess_ref = 'P. Deglmann, F. Furche, R. Ahlrichs,'
        hess_ref += ' Chem. Phys. Lett. 2002, 362, 511-518.'
        self.ostream.print_reference('Reference: ' + hess_ref)
        self.ostream.print_blank()
        if (self.scf_driver._uses_ri_jk() or
                self.scf_driver._uses_ri_coulomb()):
            self.ostream.print_info('The derivative integrals are computed '
                                    'without the resolution of the identity.')
            self.ostream.print_blank()
        self.ostream.flush()

        # Preparation

        natm = molecule.number_of_atoms()
        scf_results = self.scf_driver.scf_results

        if self.rank == mpi_master():
            density = scf_results['D_alpha']
            mo = scf_results['C_alpha']
            nocc = molecule.number_of_alpha_occupied_orbitals(ao_basis)
            mo_occ = mo[:, :nocc]
            mo_energies = scf_results['E_alpha']
            eocc = mo_energies[:nocc]
            omega_ao = -np.linalg.multi_dot([mo_occ, np.diag(eocc), mo_occ.T])

        else:
            density = None
            omega_ao = None

        density = self.comm.bcast(density, root=mpi_master())
        omega_ao = self.comm.bcast(omega_ao, root=mpi_master())

        # CPHF equations

        cphf_solver = HessianOrbitalResponse(self.comm, self.ostream)
        cphf_solver.update_settings(self.cphf_dict, self.method_dict)

        assert_msg_critical(
            not self.scf_driver._pe,
            'ScfHessianDriver: Hessians with the fika embedding are ' +
            'not available yet')

        # TODO: double check propagation of cphf settings
        cphf_keywords = {
            'timing', 'profiling', 'memory_profiling', 'memory_tracing',
            'use_subcomms', 'filename', 'print_level'
        }
        for key in cphf_keywords:
            setattr(cphf_solver, key, getattr(self, key))

        cphf_solver.compute(molecule, ao_basis, scf_results, atom_pairs)

        cphf_solution_dict = cphf_solver.cphf_results

        # The rest of the Hessian reads only cphf_results, so the RI driver of
        # the orbital response is released before the second derivatives.
        cphf_solver.release_ri()
        dist_cphf_ov = cphf_solution_dict['dist_cphf_ov']
        dist_cphf_rhs = cphf_solution_dict['dist_cphf_rhs']

        hessian_first_integral_derivatives = cphf_solution_dict[
            'hessian_first_integral_derivatives']
        hessian_eri_overlap = cphf_solution_dict['hessian_eri_overlap']

        # First-order contributions

        t1 = tm.time()

        # RHS contracted with CPHF coefficients (ov)
        hessian_cphf_coeff_rhs = np.zeros((natm, 3, natm, 3))

        atoms = []
        if atom_pairs is not None:
            for i, j in atom_pairs:
                if i not in atoms:
                    atoms.append(i)
                if j not in atoms:
                    atoms.append(j)
            # NOTE: sorted, as in HessianOrbitalResponse. dist_cphf_ov and
            # dist_cphf_rhs hold the atoms in ascending order and are indexed
            # by the position in this list.
            atoms = sorted(atoms)
        else:
            atoms = list(range(natm))

        # the atoms of this rank for the second-derivative terms below
        local_atoms = atoms[self.rank::self.nodes]

        # With atom_pairs, dist_cphf_ov and dist_cphf_rhs hold vectors only for
        # the atoms in the pairs; idx_i and idx_j are the positions there.
        for idx_i, i in enumerate(atoms):
            for x in range(3):
                dist_cphf_ov_ix_data = dist_cphf_ov[idx_i * 3 + x].data

                for idx_j, j in enumerate(atoms):
                    if j < i:
                        continue
                    if atom_pairs is not None:
                        if i != j and (i, j) not in atom_pairs and (
                                j, i) not in atom_pairs:
                            continue
                    for y in range(3):
                        hess_ijxy = 4.0 * (np.dot(
                            dist_cphf_ov_ix_data,
                            dist_cphf_rhs[idx_j * 3 + y].data))

                        hessian_cphf_coeff_rhs[i, x, j, y] += hess_ijxy
                        if i != j:
                            hessian_cphf_coeff_rhs[j, y, i, x] += hess_ijxy

        hessian_cphf_coeff_rhs = self.comm.reduce(hessian_cphf_coeff_rhs,
                                                  root=mpi_master())

        if self.rank == mpi_master():
            hessian_first_order_derivatives = (
                hessian_cphf_coeff_rhs + hessian_first_integral_derivatives +
                hessian_eri_overlap)
        else:
            hessian_first_order_derivatives = None

        self.ostream.print_info('First order derivative contributions' +
                                ' to the Hessian computed in' +
                                ' {:.2f} sec.'.format(tm.time() - t1))
        self.ostream.print_blank()
        self.ostream.flush()

        # Second-order contributions

        t2 = tm.time()

        ovlp_hess_200_drv = OverlapGeom200Driver()
        ovlp_hess_101_drv = OverlapGeom101Driver()

        kin_hess_200_drv = KineticEnergyGeom200Driver()
        kin_hess_101_drv = KineticEnergyGeom101Driver()

        npot_hess_200_drv = NuclearPotentialGeom200Driver()
        npot_hess_020_drv = NuclearPotentialGeom020Driver()
        npot_hess_110_drv = NuclearPotentialGeom110Driver()
        npot_hess_101_drv = NuclearPotentialGeom101Driver()

        if ao_basis.has_ecp():
            ecp_hess_drv = EcpHessianDriver()
            core_electrons = ao_basis.get_number_of_ecp_core_electrons()
            ecp_atom_inds = [
                idx for idx, nelec in enumerate(core_electrons) if nelec > 0
            ]

        # The derivative integrals of the electron repulsion are four-center
        # also where the SCF and the orbital response use RI. The Hessian is
        # then the analytical Hessian of the four-center energy evaluated with
        # the RI density and response, and differs from a Hessian by finite
        # differences of RI gradients.
        fock_hess_2000_drv = FockGeom2000Driver()
        fock_hess_1100_drv = FockGeom1100Driver()
        fock_hess_1010_drv = FockGeom1010Driver()

        # determine fock_type and exchange_scaling_factor
        if self._dft:
            xcfun = self.scf_driver.xcfun
            if xcfun.is_hybrid():
                fock_type = '2jkx'
                exchange_scaling_factor = xcfun.get_frac_exact_exchange()
                fock_factor = 1.0
            else:
                fock_type = 'j'
                exchange_scaling_factor = 0.0
                fock_factor = 2.0
        else:
            fock_type = '2jk'
            exchange_scaling_factor = 1.0
            fock_factor = 1.0

        need_omega = (self._dft and self.xcfun.is_range_separated())
        if need_omega:
            exchange_scaling_factor = (self.xcfun.get_rs_alpha() +
                                       self.xcfun.get_rs_beta())
            erf_k_coef = -self.xcfun.get_rs_beta()
            omega = self.xcfun.get_rs_omega()
        else:
            erf_k_coef, omega = None, None

        den_mat_for_fock = make_matrix(ao_basis, mat_t.symmetric)
        den_mat_for_fock.set_values(density)

        den_mat_for_fock2 = make_matrix(ao_basis, mat_t.general)
        den_mat_for_fock2.set_values(density)

        screener = T4CScreener()
        screener.partition(ao_basis, molecule, 'eri')

        thresh_int = int(-math.log10(self.scf_driver.eri_thresh))

        if self.scf_driver.point_charges is not None:
            mm_coords = []
            mm_charges = []
            npoints = self.scf_driver.point_charges.shape[1]
            for p in range(npoints):
                xyz_p = self.scf_driver.point_charges[:3, p]
                chg_p = self.scf_driver.point_charges[3, p]
                mm_coords.append(xyz_p.copy())
                mm_charges.append(chg_p)
        else:
            mm_coords = None
            mm_charges = None

        # Parts related to second-order integral derivatives
        hessian_2nd_order_derivatives = np.zeros((natm, natm, 3, 3))

        mol_charges = molecule.get_effective_nuclear_charges(ao_basis)
        mol_coords = molecule.get_coordinates_in_bohr()

        for i in local_atoms:

            ovlp_hess_200_mats = ovlp_hess_200_drv.compute(
                molecule, ao_basis, i)

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    ovlp_label = label_x + label_y if x <= y else label_y + label_x
                    ovlp_iixy = ovlp_hess_200_mats.matrix_to_numpy(ovlp_label)
                    hessian_2nd_order_derivatives[i, i, x, y] += 2.0 * (np.sum(
                        omega_ao * (ovlp_iixy + ovlp_iixy.T)))

            ovlp_hess_200_mats = Matrices()

            kin_hess_200_mats = kin_hess_200_drv.compute(molecule, ao_basis, i)

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    kin_label = label_x + label_y if x <= y else label_y + label_x
                    kin_200_iixy = kin_hess_200_mats.matrix_to_numpy(kin_label)
                    hessian_2nd_order_derivatives[i, i, x, y] += 2.0 * (np.sum(
                        density * (kin_200_iixy + kin_200_iixy.T)))

            kin_hess_200_mats = Matrices()

            npot_hess_200_mats = npot_hess_200_drv.compute(
                molecule, ao_basis, i, mol_coords, mol_charges)
            npot_hess_020_mats = npot_hess_020_drv.compute(
                molecule, ao_basis, i, mol_charges[i])

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    npot_label = label_x + label_y if x <= y else label_y + label_x
                    npot_200_iixy = npot_hess_200_mats.matrix_to_numpy(
                        npot_label)
                    npot_020_iixy = npot_hess_020_mats.matrix_to_numpy(
                        npot_label)
                    # TODO: move minus sign into function call (such as in oneints)
                    hessian_2nd_order_derivatives[i, i, x, y] += -2.0 * (np.sum(
                        density *
                        (npot_200_iixy + npot_200_iixy.T + npot_020_iixy)))

            npot_hess_200_mats = Matrices()
            npot_hess_020_mats = Matrices()

            if self.scf_driver.point_charges is not None:
                hmats_200 = npot_hess_200_drv.compute(molecule, ao_basis, i,
                                                      mm_coords, mm_charges)

                for x, label_x in enumerate('XYZ'):
                    for y, label_y in enumerate('XYZ'):
                        npot_label = label_x + label_y if x <= y else label_y + label_x
                        npot_200_iixy = hmats_200.matrix_to_numpy(npot_label)
                        # TODO: move minus sign into function call (such as in oneints)
                        hessian_2nd_order_derivatives[i, i, x, y] += -2.0 * (
                            np.sum(density * (npot_200_iixy + npot_200_iixy.T)))

                hmats_200 = Matrices()

            # ECP Hessian contribution

            if ao_basis.has_ecp():

                ecp_hess_200_mats = ecp_hess_drv.compute_geom_200(
                    molecule, ao_basis, ecp_atom_inds, i)

                if i in ecp_atom_inds:
                    ecp_hess_020_mats = ecp_hess_drv.compute_geom_020(
                        molecule, ao_basis, i)

                for x, label_x in enumerate('XYZ'):
                    for y, label_y in enumerate('XYZ'):
                        ecp_label = label_x + label_y if x <= y else label_y + label_x

                        ecp_200_iixy = ecp_hess_200_mats.matrix_to_numpy(
                            ecp_label)

                        if i in ecp_atom_inds:
                            ecp_020_iixy = ecp_hess_020_mats.matrix_to_numpy(
                                ecp_label)

                        # TODO: move sign into function call (such as in oneints)
                        hessian_2nd_order_derivatives[i, i, x, y] += 2.0 * (
                            np.sum(density * (ecp_200_iixy + ecp_200_iixy.T)))

                        if i in ecp_atom_inds:
                            hessian_2nd_order_derivatives[
                                i, i, x,
                                y] += 2.0 * (np.sum(density * ecp_020_iixy))

            # ERI Hessian contribution

            screener_atom_i = T4CScreener()
            screener_atom_i.partition_atom(ao_basis, molecule, 'eri', i)

            fock_hess_2000 = fock_hess_2000_drv.compute(
                ao_basis, screener_atom_i, screener, den_mat_for_fock,
                den_mat_for_fock2, i, fock_type, exchange_scaling_factor, 0.0,
                thresh_int)

            # for range-separated functionals
            if need_omega:
                fock_hess_2000_rs = fock_hess_2000_drv.compute(
                    ao_basis, screener_atom_i, screener, den_mat_for_fock,
                    den_mat_for_fock2, i, 'kx_rs', erf_k_coef, omega,
                    thresh_int)

            # 'XX', 'XY', 'XZ', 'YY', 'YZ', 'ZZ'
            xy_pairs_upper_triang = [
                (x, y) for x in range(3) for y in range(x, 3)
            ]

            for idx, (x, y) in enumerate(xy_pairs_upper_triang):
                hess_val = fock_factor * fock_hess_2000[idx]
                if need_omega:
                    # range-separated functional contribution
                    hess_val -= fock_hess_2000_rs[idx]
                hessian_2nd_order_derivatives[i, i, x, y] += hess_val
                if x != y:
                    hessian_2nd_order_derivatives[i, i, y, x] += hess_val

        # do only upper triangular matrix

        # TODO: use alternative way to partition atom pairs
        if atom_pairs is None:
            all_atom_pairs = [
                (i, j) for i in range(natm) for j in range(i, natm)
            ]
        else:
            all_atom_pairs = copy.copy(atom_pairs)
            for i in atoms:
                all_atom_pairs.append((i, i))
        local_atom_pairs = all_atom_pairs[self.rank::self.nodes]

        for i, j in local_atom_pairs:

            ovlp_hess_101_mats = ovlp_hess_101_drv.compute(
                molecule, ao_basis, i, j)

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    ovlp_label = f'{label_x}_{label_y}'
                    ovlp_ijxy = ovlp_hess_101_mats.matrix_to_numpy(ovlp_label)
                    hessian_2nd_order_derivatives[i, j, x, y] += 2.0 * (np.sum(
                        omega_ao * (ovlp_ijxy + ovlp_ijxy.T)))

            ovlp_hess_101_mats = Matrices()

            kin_hess_101_mats = kin_hess_101_drv.compute(
                molecule, ao_basis, i, j)

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    kin_label = f'{label_x}_{label_y}'
                    kin_101_ijxy = kin_hess_101_mats.matrix_to_numpy(kin_label)
                    hessian_2nd_order_derivatives[i, j, x, y] += 2.0 * (np.sum(
                        density * (kin_101_ijxy + kin_101_ijxy.T)))

            kin_hess_101_mats = Matrices()

            npot_hess_110_mats_ij = npot_hess_110_drv.compute(
                molecule, ao_basis, i, j, mol_charges[j])
            npot_hess_110_mats_ji = npot_hess_110_drv.compute(
                molecule, ao_basis, j, i, mol_charges[i])
            npot_hess_101_mats = npot_hess_101_drv.compute(
                molecule, ao_basis, i, j, mol_coords, mol_charges)

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    npot_xy_label = f'{label_x}_{label_y}'
                    npot_yx_label = f'{label_y}_{label_x}'
                    npot_110_ijxy = (
                        npot_hess_110_mats_ij.matrix_to_numpy(npot_xy_label) +
                        npot_hess_110_mats_ji.matrix_to_numpy(npot_yx_label))
                    npot_101_ijxy = npot_hess_101_mats.matrix_to_numpy(
                        npot_xy_label)
                    # TODO: move minus sign into function call (such as in oneints)
                    hessian_2nd_order_derivatives[i, j, x, y] += -2.0 * (np.sum(
                        density * (npot_110_ijxy + npot_110_ijxy.T +
                                   npot_101_ijxy + npot_101_ijxy.T)))

            npot_hess_110_mats_ij = Matrices()
            npot_hess_110_mats_ji = Matrices()
            npot_hess_101_mats = Matrices()

            if self.scf_driver.point_charges is not None:
                hmats_101 = npot_hess_101_drv.compute(molecule, ao_basis, i, j,
                                                      mm_coords, mm_charges)

                for x, label_x in enumerate('XYZ'):
                    for y, label_y in enumerate('XYZ'):
                        npot_xy_label = f'{label_x}_{label_y}'
                        npot_101_ijxy = hmats_101.matrix_to_numpy(npot_xy_label)
                        # TODO: move minus sign into function call (such as in oneints)
                        hessian_2nd_order_derivatives[i, j, x, y] += -2.0 * (
                            np.sum(density * (npot_101_ijxy + npot_101_ijxy.T)))

                hmats_101 = Matrices()

            # ECP Hessian contribution

            if ao_basis.has_ecp():

                ecp_hess_101_mats = ecp_hess_drv.compute_geom_101(
                    molecule, ao_basis, ecp_atom_inds, i, j)

                if j in ecp_atom_inds:
                    ecp_hess_110_mats_ij = ecp_hess_drv.compute_geom_110(
                        molecule, ao_basis, i, j)

                if i in ecp_atom_inds:
                    ecp_hess_110_mats_ji = ecp_hess_drv.compute_geom_110(
                        molecule, ao_basis, j, i)

                for x, label_x in enumerate('XYZ'):
                    for y, label_y in enumerate('XYZ'):
                        ecp_xy_label = f'{label_x}_{label_y}'
                        ecp_yx_label = f'{label_y}_{label_x}'

                        ecp_101_ijxy = ecp_hess_101_mats.matrix_to_numpy(
                            ecp_xy_label)

                        ecp_110_ijxy = np.zeros(ecp_101_ijxy.shape)
                        if j in ecp_atom_inds:
                            ecp_110_ijxy += ecp_hess_110_mats_ij.matrix_to_numpy(
                                ecp_xy_label)
                        if i in ecp_atom_inds:
                            ecp_110_ijxy += ecp_hess_110_mats_ji.matrix_to_numpy(
                                ecp_yx_label)

                        # TODO: move sign into function call (such as in oneints)
                        hessian_2nd_order_derivatives[i, j, x, y] += 2.0 * (
                            np.sum(density * (-ecp_110_ijxy - ecp_110_ijxy.T +
                                              ecp_101_ijxy + ecp_101_ijxy.T)))

            # ERI Hessian contribution

            screener_atom_pair = T4CScreener()
            screener_atom_pair.partition_atom_pair(ao_basis, molecule, 'eri', i,
                                                   j)

            fock_hess_1100 = fock_hess_1100_drv.compute(
                ao_basis, screener_atom_pair, screener, den_mat_for_fock,
                den_mat_for_fock2, i, j, fock_type, exchange_scaling_factor,
                0.0, thresh_int)

            # range-separated functionals
            if need_omega:
                fock_hess_1100_rs = fock_hess_1100_drv.compute(
                    ao_basis, screener_atom_pair, screener, den_mat_for_fock,
                    den_mat_for_fock2, i, j, 'kx_rs', erf_k_coef, omega,
                    thresh_int)

            screener_atom_i = T4CScreener()
            screener_atom_i.partition_atom(ao_basis, molecule, 'eri', i)

            screener_atom_j = T4CScreener()
            screener_atom_j.partition_atom(ao_basis, molecule, 'eri', j)

            # general matrices for both densities
            fock_hess_1010 = fock_hess_1010_drv.compute(
                ao_basis, screener_atom_i, screener_atom_j, den_mat_for_fock2,
                den_mat_for_fock2, i, j, fock_type, exchange_scaling_factor,
                0.0, thresh_int)

            # for range-separated functionals
            if need_omega:
                fock_hess_1010_rs = fock_hess_1010_drv.compute(
                    ao_basis, screener_atom_i, screener_atom_j,
                    den_mat_for_fock2, den_mat_for_fock2, i, j, 'kx_rs',
                    erf_k_coef, omega, thresh_int)

            # 'X_X', 'X_Y', 'X_Z', 'Y_X', 'Y_Y', 'Y_Z', 'Z_X', 'Z_Y', 'Z_Z'
            xy_pairs = [(x, y) for x in range(3) for y in range(3)]

            for idx, (x, y) in enumerate(xy_pairs):
                hessian_2nd_order_derivatives[i, j, x, y] += fock_factor * (
                    fock_hess_1100[idx] + fock_hess_1010[idx])
                if need_omega:
                    # range-separated functional contribution
                    hessian_2nd_order_derivatives[i, j, x, y] -= (
                        fock_hess_1100_rs[idx] + fock_hess_1010_rs[idx])

            # lower triangle is transpose of the upper part
            if i != j:
                hessian_2nd_order_derivatives[j, i] += (
                    hessian_2nd_order_derivatives[i, j].T)

        hessian_2nd_order_derivatives = self.comm.reduce(
            hessian_2nd_order_derivatives, root=mpi_master())

        # DFT:
        if self._dft:
            grid_drv = GridDriver(self.comm)
            grid_level = (get_default_grid_level(self.scf_driver.xcfun)
                          if self.scf_driver.grid_level is None else
                          self.scf_driver.grid_level)

            # determine grid level for XC Hessian
            grid_level = self._determine_xc_hessian_grid_level(
                molecule, ao_basis, grid_level)

            grid_drv.set_level(grid_level)
            mol_grid = grid_drv.generate(molecule, self._xcfun_ldstaging)

            xc_mol_hess = XCMolecularHessian()

            if self.xc_screening_threshold is not None:
                xc_mol_hess.set_screening_threshold(
                    self.xc_screening_threshold)

            hessian_dft_xc = xc_mol_hess.integrate_exc_hessian(
                molecule, ao_basis, [density], mol_grid,
                self.scf_driver.xcfun.get_func_label())
            hessian_dft_xc = self.comm.reduce(hessian_dft_xc, root=mpi_master())

            # only the XC energy term is rebuilt: with point charges the full
            # Hessian has nonzero row sums. The rebuild reads every block of a
            # row, and the blocks outside atom_pairs are zeroed after it.
            if self.rank == mpi_master():
                hessian_dft_xc = self._rebuild_xc_hessian_same_atom_blocks(
                    hessian_dft_xc)

        # dft-d4 contribution
        if self.scf_driver.dispersion or (
                self.scf_driver._dft and
                'D4' in self.scf_driver.xcfun.get_func_label().upper()):
            disp = DispersionModel()
            if self.scf_driver._dft:
                xcfun_label = self.scf_driver.xcfun.get_func_label()
            else:
                xcfun_label = 'HF'
            dftd4_hessian = disp.compute_numerical_hessian(
                molecule, xcfun_label, local_atoms)
            dftd4_hessian = self.comm.reduce(dftd4_hessian, root=mpi_master())

        # nuclei-point charges contribution
        if self.scf_driver.point_charges is not None:

            hessian_point_charges = np.zeros((natm, natm, 3, 3))

            qm_coords = molecule.get_coordinates_in_bohr()
            nuclear_charges = molecule.get_effective_nuclear_charges(ao_basis)

            for i in range(self.rank, natm, self.nodes):
                if atom_pairs is not None:
                    if i not in atoms:
                        continue

                q_i = nuclear_charges[i]
                xyz_i = qm_coords[i]

                for j in range(len(mm_charges)):
                    q_j = mm_charges[j]
                    xyz_j = mm_coords[j]

                    vec_ij = xyz_j - xyz_i
                    rij = np.linalg.norm(vec_ij)

                    hess_ii = q_i * q_j * (3.0 * np.outer(vec_ij, vec_ij) /
                                           rij**5 - np.eye(3) / rij**3)

                    hessian_point_charges[i, i, :, :] += hess_ii

            if self.scf_driver.qm_vdw_params is not None:

                for i in range(self.rank, natm, self.nodes):
                    if atom_pairs is not None:
                        if i not in atoms:
                            continue

                    xyz_i = qm_coords[i]
                    sigma_i = self.scf_driver.qm_vdw_params[i, 0]
                    epsilon_i = self.scf_driver.qm_vdw_params[i, 1]

                    for j in range(len(mm_charges)):
                        xyz_j = self.scf_driver.point_charges[:3, j]
                        sigma_j = self.scf_driver.point_charges[4, j]
                        epsilon_j = self.scf_driver.point_charges[5, j]

                        vec_ij = xyz_j - xyz_i

                        # convert vector to nm
                        vec_ij *= bohr_in_angstrom() * 0.1

                        epsilon_ij = np.sqrt(epsilon_i * epsilon_j)
                        sigma_ij = 0.5 * (sigma_i + sigma_j)

                        if epsilon_ij == 0.0:
                            continue

                        rij = np.linalg.norm(vec_ij)
                        inv_r2 = 1.0 / rij**2
                        inv_r4 = inv_r2**2

                        sigma_r_6 = (sigma_ij / rij)**6
                        sigma_r_12 = sigma_r_6**2

                        coef_rr = (28.0 * sigma_r_12 - 8.0 * sigma_r_6) * inv_r4
                        coef_I = (2.0 * sigma_r_12 - sigma_r_6) * inv_r2

                        hess_ii = 24.0 * epsilon_ij * (
                            coef_rr * np.outer(vec_ij, vec_ij) -
                            coef_I * np.eye(3))

                        # convert hessian to atomic units
                        hess_ii /= (hartree_in_kjpermol() *
                                    (10.0 / bohr_in_angstrom())**2)

                        hessian_point_charges[i, i, :, :] += hess_ii

            hessian_point_charges = self.comm.reduce(hessian_point_charges,
                                                     root=mpi_master())

        if self.rank == mpi_master():

            # Nuclear-nuclear repulsion contribution
            hessian_nuclear_nuclear = self.hess_nuc_contrib(molecule, ao_basis)

            # With atom_pairs, the nuclear, XC and D4 terms are not restricted
            # to the pairs when computed; their blocks outside the pairs are
            # zeroed here.
            if atom_pairs is not None:
                for i in range(natm):
                    for j in range(natm):
                        if (i, j) not in all_atom_pairs and (
                                j, i) not in all_atom_pairs:
                            hessian_nuclear_nuclear[i, j, :, :] = 0.0
                            if self._dft:
                                hessian_dft_xc[i * 3:i * 3 + 3,
                                               j * 3:j * 3 + 3] = 0.0
                            if self.scf_driver.dispersion or (
                                    self.scf_driver._dft and 'D4' in self.
                                    scf_driver.xcfun.get_func_label().upper()):
                                dftd4_hessian[i, :, j, :] = 0.0

            self.hessian = (
                hessian_first_order_derivatives +
                hessian_2nd_order_derivatives.transpose(0, 2, 1, 3) +
                hessian_nuclear_nuclear.transpose(0, 2, 1, 3))

            if self.scf_driver.point_charges is not None:
                self.hessian += hessian_point_charges.transpose(0, 2, 1, 3)

            if self.scf_driver.dispersion or (
                    self.scf_driver._dft and
                    'D4' in self.scf_driver.xcfun.get_func_label().upper()):
                self.hessian += dftd4_hessian

            self.hessian = self.hessian.reshape(natm * 3, natm * 3)

            if self._dft:
                self.hessian += hessian_dft_xc

        self.ostream.print_info('Second order derivative contributions' +
                                ' to the Hessian computed in' +
                                ' {:.2f} sec.'.format(tm.time() - t2))
        self.ostream.print_blank()
        self.ostream.flush()

        # Calculate the gradient of the dipole moment for IR intensities
        if self.do_dipole_gradient:
            self.compute_dipole_gradient_restricted(molecule, ao_basis,
                                                    dist_cphf_ov)

    def _determine_xc_hessian_grid_level(self, molecule, basis, grid_level):
        """
        Determines XC Hessian grid level.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param grid_level:
            The input grid_level.

        :return:
            The recommended grid_level for XC Hessian.
        """

        # make sure to use high grid level for DFT Hessian
        # see J. Chem. Phys. 119, 12763-12768 (2003)

        # determine grid level for XC Hessian based on default_grid_level
        # and max_elem_id

        # max_elem_id does not count for ECP atoms since ECP atoms do not have
        # inner shells with high exponent

        default_grid_level = get_default_grid_level(self.scf_driver.xcfun)

        elem_ids = molecule.get_identifiers()
        core_electrons = basis.get_number_of_ecp_core_electrons()
        elem_ids_without_ecp = [
            z for z, ncore in zip(elem_ids, core_electrons) if ncore == 0
        ]
        # If all atoms have ECP, set max_elem_id to 0 and let the regular
        # grid-level logic below decide the outcome.
        max_elem_id = max(elem_ids_without_ecp) if elem_ids_without_ecp else 0

        errmsg = 'Hessian calculation with '
        errmsg += self.scf_driver.xcfun.get_func_label().upper()
        errmsg += ' functional '
        if max_elem_id > 0:
            errmsg += f'and max element id {max_elem_id} '
        errmsg += 'is not supported.'

        ecp_errmsg = 'Hessian calculation with '
        ecp_errmsg += self.scf_driver.xcfun.get_func_label().upper()
        ecp_errmsg += ' functional and effective core potential '
        ecp_errmsg += 'is not supported.'

        if default_grid_level <= 4:
            if max_elem_id <= 18:
                grid_level = max(6, grid_level)
            elif max_elem_id <= 36:
                grid_level = max(7, grid_level)
            else:
                assert_msg_critical(False, errmsg)

        elif default_grid_level in [5, 6]:
            # special case for the combination of default_grid_level 6 and ECP
            if default_grid_level == 6 and basis.has_ecp():
                assert_msg_critical(False, ecp_errmsg)

            if max_elem_id <= 10:
                grid_level = max(6, grid_level)
            elif max_elem_id <= 18:
                grid_level = max(7, grid_level)
            else:
                assert_msg_critical(False, errmsg)

        else:
            assert_msg_critical(False, errmsg)

        return grid_level

    @staticmethod
    def _rebuild_xc_hessian_same_atom_blocks(hessian_xc):
        """
        Rebuilds the same-atom blocks of the XC energy Hessian term from
        translational invariance.

        :param hessian_xc:
            The XC energy Hessian term, shape (3 * natoms, 3 * natoms).

        :return:
            The XC energy Hessian term with rebuilt same-atom blocks.
        """

        # integrate_exc_hessian differentiates the basis functions on a grid
        # that is held fixed. The grid of a calculation moves with the atoms,
        # and the derivatives of its points and weights are not included.
        # Without these terms the 3x3 blocks of a row of the computed matrix
        # do not sum to zero, and the deviation lies in the same-atom blocks.
        # The XC energy does not change under a rigid translation of the
        # molecule, so the exact blocks of each row sum to zero. Each
        # same-atom block H[A,A] is set to -sum_{B!=A} H[A,B], symmetrized;
        # the off-diagonal blocks are kept as computed.

        natoms = hessian_xc.shape[0] // 3
        hess = hessian_xc.reshape(natoms, 3, natoms, 3).copy()

        for a in range(natoms):
            block = -(hess[a].sum(axis=1) - hess[a, :, a, :])
            hess[a, :, a, :] = 0.5 * (block + block.T)

        return hess.reshape(natoms * 3, natoms * 3)

    def compute_analytical_unrestricted(self,
                                        molecule,
                                        ao_basis,
                                        profiler,
                                        atom_pairs=None):
        """
        Computes the analytical nuclear Hessian for the unrestricted case.

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis set.
        :param profiler:
            The profiler.
        :param atom_pairs:
            The atom pairs to compute the Hessian for.
        """

        assert_msg_critical(
            self.scf_driver.solvation_model is None,
            'ScfHessianDriver: Solvation model not implemented')

        # sanity checks
        molecule_sanity_check(molecule)
        scf_results_sanity_check(self, self.scf_driver.scf_results)
        dft_and_ri_sanity_check(self, 'compute')

        # use _determine_xc_hessian_grid_level here to ensure early exit for
        # unsupported cases
        if self._dft:
            self._determine_xc_hessian_grid_level(
                molecule, ao_basis,
                get_default_grid_level(self.scf_driver.xcfun))

        self.ostream.print_info('Computing analytical Hessian...')
        self.ostream.print_blank()
        hess_ref = 'P. Deglmann, F. Furche, R. Ahlrichs,'
        hess_ref += ' Chem. Phys. Lett. 2002, 362, 511-518.'
        self.ostream.print_reference('Reference: ' + hess_ref)
        self.ostream.print_blank()
        if (self.scf_driver._uses_ri_jk() or
                self.scf_driver._uses_ri_coulomb()):
            self.ostream.print_info('The derivative integrals are computed '
                                    'without the resolution of the identity.')
            self.ostream.print_blank()
        self.ostream.flush()

        # Preparation

        natm = molecule.number_of_atoms()
        scf_results = self.scf_driver.scf_results

        if self.rank == mpi_master():
            density_a = scf_results['D_alpha']
            density_b = scf_results['D_beta']
            mo_a = scf_results['C_alpha']
            mo_b = scf_results['C_beta']
            nocc_a = molecule.number_of_alpha_occupied_orbitals(ao_basis)
            nocc_b = molecule.number_of_beta_occupied_orbitals(ao_basis)
            mo_occ_a = mo_a[:, :nocc_a]
            mo_occ_b = mo_b[:, :nocc_b]
            orb_ene_a = scf_results['E_alpha']
            orb_ene_b = scf_results['E_beta']
            eocc_a = orb_ene_a[:nocc_a]
            eocc_b = orb_ene_b[:nocc_b]
            omega_ao_a = -np.linalg.multi_dot(
                [mo_occ_a, np.diag(eocc_a), mo_occ_a.T])
            omega_ao_b = -np.linalg.multi_dot(
                [mo_occ_b, np.diag(eocc_b), mo_occ_b.T])
            omega_ao = omega_ao_a + omega_ao_b
        else:
            density_a = None
            omega_ao = None
            density_b = None

        density_a = self.comm.bcast(density_a, root=mpi_master())
        omega_ao = self.comm.bcast(omega_ao, root=mpi_master())
        density_b = self.comm.bcast(density_b, root=mpi_master())

        # CPHF equations

        cphf_solver = UnrestrictedHessianOrbitalResponse(
            self.comm, self.ostream)
        cphf_solver.update_settings(self.cphf_dict, self.method_dict)

        assert_msg_critical(
            not self.scf_driver._pe,
            'ScfHessianDriver: Hessians with the fika embedding are ' +
            'not available yet')

        # TODO: double check propagation of cphf settings
        cphf_keywords = {
            'timing', 'profiling', 'memory_profiling', 'memory_tracing',
            'use_subcomms', 'filename', 'print_level'
        }
        for key in cphf_keywords:
            setattr(cphf_solver, key, getattr(self, key))

        cphf_solver.compute(molecule, ao_basis, scf_results, atom_pairs)

        cphf_solution_dict = cphf_solver.cphf_results

        # The rest of the Hessian reads only cphf_results, so the RI driver of
        # the orbital response is released before the second derivatives.
        cphf_solver.release_ri()
        dist_cphf_ov = cphf_solution_dict['dist_cphf_ov']
        dist_cphf_rhs = cphf_solution_dict['dist_cphf_rhs']

        hessian_first_integral_derivatives = cphf_solution_dict[
            'hessian_first_integral_derivatives']
        hessian_eri_overlap = cphf_solution_dict['hessian_eri_overlap']

        # First-order contributions

        t1 = tm.time()

        # RHS contracted with CPHF coefficients (ov)
        hessian_cphf_coeff_rhs = np.zeros((natm, 3, natm, 3))

        atoms = []
        if atom_pairs is not None:
            for i, j in atom_pairs:
                if i not in atoms:
                    atoms.append(i)
                if j not in atoms:
                    atoms.append(j)
            # sorted, as in UnrestrictedHessianOrbitalResponse (see
            # compute_analytical_restricted)
            atoms = sorted(atoms)
        else:
            atoms = list(range(natm))

        # the atoms of this rank for the second-derivative terms below
        local_atoms = atoms[self.rank::self.nodes]

        # With atom_pairs, dist_cphf_ov and dist_cphf_rhs hold vectors only for
        # the atoms in the pairs; idx_i and idx_j are the positions there.
        for idx_i, i in enumerate(atoms):
            for x in range(3):
                dist_cphf_ov_ix_data = dist_cphf_ov[idx_i * 3 + x].data

                for idx_j, j in enumerate(atoms):
                    if j < i:
                        continue
                    if atom_pairs is not None:
                        if i != j and (i, j) not in atom_pairs and (
                                j, i) not in atom_pairs:
                            continue
                    for y in range(3):
                        hess_ijxy = 2.0 * (np.dot(
                            dist_cphf_ov_ix_data,
                            dist_cphf_rhs[idx_j * 3 + y].data))

                        hessian_cphf_coeff_rhs[i, x, j, y] += hess_ijxy
                        if i != j:
                            hessian_cphf_coeff_rhs[j, y, i, x] += hess_ijxy

        hessian_cphf_coeff_rhs = self.comm.reduce(hessian_cphf_coeff_rhs,
                                                  root=mpi_master())

        if self.rank == mpi_master():
            hessian_first_order_derivatives = (
                hessian_cphf_coeff_rhs + hessian_first_integral_derivatives +
                hessian_eri_overlap)
        else:
            hessian_first_order_derivatives = None

        self.ostream.print_info('First order derivative contributions' +
                                ' to the Hessian computed in' +
                                ' {:.2f} sec.'.format(tm.time() - t1))
        self.ostream.print_blank()
        self.ostream.flush()

        # Second-order contributions

        t2 = tm.time()

        ovlp_hess_200_drv = OverlapGeom200Driver()
        ovlp_hess_101_drv = OverlapGeom101Driver()

        kin_hess_200_drv = KineticEnergyGeom200Driver()
        kin_hess_101_drv = KineticEnergyGeom101Driver()

        npot_hess_200_drv = NuclearPotentialGeom200Driver()
        npot_hess_020_drv = NuclearPotentialGeom020Driver()
        npot_hess_110_drv = NuclearPotentialGeom110Driver()
        npot_hess_101_drv = NuclearPotentialGeom101Driver()

        if ao_basis.has_ecp():
            ecp_hess_drv = EcpHessianDriver()
            core_electrons = ao_basis.get_number_of_ecp_core_electrons()
            ecp_atom_inds = [
                idx for idx, nelec in enumerate(core_electrons) if nelec > 0
            ]

        # The derivative integrals of the electron repulsion are four-center
        # also where the SCF and the orbital response use RI. The Hessian is
        # then the analytical Hessian of the four-center energy evaluated with
        # the RI density and response, and differs from a Hessian by finite
        # differences of RI gradients.
        fock_hess_2000_drv = FockGeom2000Driver()
        fock_hess_1100_drv = FockGeom1100Driver()
        fock_hess_1010_drv = FockGeom1010Driver()

        # determine fock_type and exchange_scaling_factor
        if self._dft:
            xcfun = self.scf_driver.xcfun
            if xcfun.is_hybrid():
                fock_type = '2jkx'
                exchange_scaling_factor = xcfun.get_frac_exact_exchange()
            else:
                fock_type = 'j'
                exchange_scaling_factor = 0.0
        else:
            fock_type = '2jk'
            exchange_scaling_factor = 1.0

        need_omega = (self._dft and self.xcfun.is_range_separated())
        if need_omega:
            exchange_scaling_factor = (self.xcfun.get_rs_alpha() +
                                       self.xcfun.get_rs_beta())
            erf_k_coef = -self.xcfun.get_rs_beta()
            omega = self.xcfun.get_rs_omega()
        else:
            erf_k_coef, omega = None, None

        Da_for_fock = make_matrix(ao_basis, mat_t.symmetric)
        Da_for_fock.set_values(density_a)

        Db_for_fock = make_matrix(ao_basis, mat_t.symmetric)
        Db_for_fock.set_values(density_b)

        Dab_for_fock = make_matrix(ao_basis, mat_t.symmetric)
        Dab_for_fock.set_values(density_a + density_b)

        Da_for_fock_2 = make_matrix(ao_basis, mat_t.general)
        Da_for_fock_2.set_values(density_a)

        Db_for_fock_2 = make_matrix(ao_basis, mat_t.general)
        Db_for_fock_2.set_values(density_b)

        Dab_for_fock_2 = make_matrix(ao_basis, mat_t.general)
        Dab_for_fock_2.set_values(density_a + density_b)

        screener = T4CScreener()
        screener.partition(ao_basis, molecule, 'eri')

        thresh_int = int(-math.log10(self.scf_driver.eri_thresh))

        if self.scf_driver.point_charges is not None:
            mm_coords = []
            mm_charges = []
            npoints = self.scf_driver.point_charges.shape[1]
            for p in range(npoints):
                xyz_p = self.scf_driver.point_charges[:3, p]
                chg_p = self.scf_driver.point_charges[3, p]
                mm_coords.append(xyz_p.copy())
                mm_charges.append(chg_p)
        else:
            mm_coords = None
            mm_charges = None

        # Parts related to second-order integral derivatives
        hessian_2nd_order_derivatives = np.zeros((natm, natm, 3, 3))

        mol_charges = molecule.get_effective_nuclear_charges(ao_basis)
        mol_coords = molecule.get_coordinates_in_bohr()

        for i in local_atoms:

            ovlp_hess_200_mats = ovlp_hess_200_drv.compute(
                molecule, ao_basis, i)

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    ovlp_label = label_x + label_y if x <= y else label_y + label_x
                    ovlp_iixy = ovlp_hess_200_mats.matrix_to_numpy(ovlp_label)
                    hessian_2nd_order_derivatives[i, i, x, y] += (np.sum(
                        omega_ao * (ovlp_iixy + ovlp_iixy.T)))

            ovlp_hess_200_mats = Matrices()

            kin_hess_200_mats = kin_hess_200_drv.compute(molecule, ao_basis, i)

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    kin_label = label_x + label_y if x <= y else label_y + label_x
                    kin_200_iixy = kin_hess_200_mats.matrix_to_numpy(kin_label)
                    hessian_2nd_order_derivatives[i, i, x, y] += (np.sum(
                        (density_a + density_b) *
                        (kin_200_iixy + kin_200_iixy.T)))

            kin_hess_200_mats = Matrices()

            npot_hess_200_mats = npot_hess_200_drv.compute(
                molecule, ao_basis, i, mol_coords, mol_charges)
            npot_hess_020_mats = npot_hess_020_drv.compute(
                molecule, ao_basis, i, mol_charges[i])

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    npot_label = label_x + label_y if x <= y else label_y + label_x
                    npot_200_iixy = npot_hess_200_mats.matrix_to_numpy(
                        npot_label)
                    npot_020_iixy = npot_hess_020_mats.matrix_to_numpy(
                        npot_label)
                    # TODO: move minus sign into function call (such as in oneints)
                    hessian_2nd_order_derivatives[i, i, x, y] += -1.0 * (np.sum(
                        (density_a + density_b) *
                        (npot_200_iixy + npot_200_iixy.T + npot_020_iixy)))

            npot_hess_200_mats = Matrices()
            npot_hess_020_mats = Matrices()

            if self.scf_driver.point_charges is not None:
                hmats_200 = npot_hess_200_drv.compute(molecule, ao_basis, i,
                                                      mm_coords, mm_charges)

                for x, label_x in enumerate('XYZ'):
                    for y, label_y in enumerate('XYZ'):
                        npot_label = label_x + label_y if x <= y else label_y + label_x
                        npot_200_iixy = hmats_200.matrix_to_numpy(npot_label)
                        # TODO: move minus sign into function call (such as in oneints)
                        hessian_2nd_order_derivatives[
                            i, i, x, y] += -1.0 * (np.sum(
                                (density_a + density_b) *
                                (npot_200_iixy + npot_200_iixy.T)))

                hmats_200 = Matrices()

            # ECP Hessian contribution

            if ao_basis.has_ecp():

                ecp_hess_200_mats = ecp_hess_drv.compute_geom_200(
                    molecule, ao_basis, ecp_atom_inds, i)

                if i in ecp_atom_inds:
                    ecp_hess_020_mats = ecp_hess_drv.compute_geom_020(
                        molecule, ao_basis, i)

                for x, label_x in enumerate('XYZ'):
                    for y, label_y in enumerate('XYZ'):
                        ecp_label = label_x + label_y if x <= y else label_y + label_x

                        ecp_200_iixy = ecp_hess_200_mats.matrix_to_numpy(
                            ecp_label)

                        if i in ecp_atom_inds:
                            ecp_020_iixy = ecp_hess_020_mats.matrix_to_numpy(
                                ecp_label)

                        # TODO: move sign into function call (such as in oneints)
                        hessian_2nd_order_derivatives[i, i, x, y] += np.sum(
                            (density_a + density_b) *
                            (ecp_200_iixy + ecp_200_iixy.T))

                        if i in ecp_atom_inds:
                            hessian_2nd_order_derivatives[i, i, x, y] += np.sum(
                                (density_a + density_b) * ecp_020_iixy)

            # ERI Hessian contribution

            screener_atom_i = T4CScreener()
            screener_atom_i.partition_atom(ao_basis, molecule, 'eri', i)

            hess_Jab_2000 = fock_hess_2000_drv.compute(ao_basis,
                                                       screener_atom_i,
                                                       screener, Dab_for_fock,
                                                       Dab_for_fock_2, i, 'j',
                                                       0.0, 0.0, thresh_int)
            if fock_type != 'j':
                hess_Ka_2000 = fock_hess_2000_drv.compute(
                    ao_basis, screener_atom_i, screener, Da_for_fock,
                    Da_for_fock_2, i, 'kx', exchange_scaling_factor, 0.0,
                    thresh_int)
                hess_Kb_2000 = fock_hess_2000_drv.compute(
                    ao_basis, screener_atom_i, screener, Db_for_fock,
                    Db_for_fock_2, i, 'kx', exchange_scaling_factor, 0.0,
                    thresh_int)

            # for range-separated functionals
            if need_omega:
                hess_Ka_2000_rs = fock_hess_2000_drv.compute(
                    ao_basis, screener_atom_i, screener, Da_for_fock,
                    Da_for_fock_2, i, 'kx_rs', erf_k_coef, omega, thresh_int)
                hess_Kb_2000_rs = fock_hess_2000_drv.compute(
                    ao_basis, screener_atom_i, screener, Db_for_fock,
                    Db_for_fock_2, i, 'kx_rs', erf_k_coef, omega, thresh_int)

            # 'XX', 'XY', 'XZ', 'YY', 'YZ', 'ZZ'
            xy_pairs_upper_triang = [
                (x, y) for x in range(3) for y in range(x, 3)
            ]

            for idx, (x, y) in enumerate(xy_pairs_upper_triang):
                hess_val = 0.5 * hess_Jab_2000[idx]
                if fock_type != 'j':
                    hess_val -= 0.5 * hess_Ka_2000[idx]
                    hess_val -= 0.5 * hess_Kb_2000[idx]
                if need_omega:
                    # range-separated functional contribution
                    hess_val -= 0.5 * hess_Ka_2000_rs[idx]
                    hess_val -= 0.5 * hess_Kb_2000_rs[idx]
                hessian_2nd_order_derivatives[i, i, x, y] += hess_val
                if x != y:
                    hessian_2nd_order_derivatives[i, i, y, x] += hess_val

        # do only upper triangular matrix

        # TODO: use alternative way to partition atom pairs
        if atom_pairs is None:
            all_atom_pairs = [
                (i, j) for i in range(natm) for j in range(i, natm)
            ]
        else:
            all_atom_pairs = copy.copy(atom_pairs)
            for i in atoms:
                all_atom_pairs.append((i, i))
        local_atom_pairs = all_atom_pairs[self.rank::self.nodes]

        for i, j in local_atom_pairs:

            ovlp_hess_101_mats = ovlp_hess_101_drv.compute(
                molecule, ao_basis, i, j)

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    ovlp_label = f'{label_x}_{label_y}'
                    ovlp_ijxy = ovlp_hess_101_mats.matrix_to_numpy(ovlp_label)
                    hessian_2nd_order_derivatives[i, j, x, y] += (np.sum(
                        omega_ao * (ovlp_ijxy + ovlp_ijxy.T)))

            ovlp_hess_101_mats = Matrices()

            kin_hess_101_mats = kin_hess_101_drv.compute(
                molecule, ao_basis, i, j)

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    kin_label = f'{label_x}_{label_y}'
                    kin_101_ijxy = kin_hess_101_mats.matrix_to_numpy(kin_label)
                    hessian_2nd_order_derivatives[i, j, x, y] += (np.sum(
                        (density_a + density_b) *
                        (kin_101_ijxy + kin_101_ijxy.T)))

            kin_hess_101_mats = Matrices()

            npot_hess_110_mats_ij = npot_hess_110_drv.compute(
                molecule, ao_basis, i, j, mol_charges[j])
            npot_hess_110_mats_ji = npot_hess_110_drv.compute(
                molecule, ao_basis, j, i, mol_charges[i])
            npot_hess_101_mats = npot_hess_101_drv.compute(
                molecule, ao_basis, i, j, mol_coords, mol_charges)

            for x, label_x in enumerate('XYZ'):
                for y, label_y in enumerate('XYZ'):
                    npot_xy_label = f'{label_x}_{label_y}'
                    npot_yx_label = f'{label_y}_{label_x}'
                    npot_110_ijxy = (
                        npot_hess_110_mats_ij.matrix_to_numpy(npot_xy_label) +
                        npot_hess_110_mats_ji.matrix_to_numpy(npot_yx_label))
                    npot_101_ijxy = npot_hess_101_mats.matrix_to_numpy(
                        npot_xy_label)
                    # TODO: move minus sign into function call (such as in oneints)
                    hessian_2nd_order_derivatives[i, j, x, y] += -1.0 * (np.sum(
                        (density_a + density_b) *
                        (npot_110_ijxy + npot_110_ijxy.T + npot_101_ijxy +
                         npot_101_ijxy.T)))

            npot_hess_110_mats_ij = Matrices()
            npot_hess_110_mats_ji = Matrices()
            npot_hess_101_mats = Matrices()

            if self.scf_driver.point_charges is not None:
                hmats_101 = npot_hess_101_drv.compute(molecule, ao_basis, i, j,
                                                      mm_coords, mm_charges)

                for x, label_x in enumerate('XYZ'):
                    for y, label_y in enumerate('XYZ'):
                        npot_xy_label = f'{label_x}_{label_y}'
                        npot_101_ijxy = hmats_101.matrix_to_numpy(npot_xy_label)
                        # TODO: move minus sign into function call (such as in oneints)
                        hessian_2nd_order_derivatives[
                            i, j, x, y] += -1.0 * (np.sum(
                                (density_a + density_b) *
                                (npot_101_ijxy + npot_101_ijxy.T)))

                hmats_101 = Matrices()

            # ECP Hessian contribution

            if ao_basis.has_ecp():

                ecp_hess_101_mats = ecp_hess_drv.compute_geom_101(
                    molecule, ao_basis, ecp_atom_inds, i, j)

                if j in ecp_atom_inds:
                    ecp_hess_110_mats_ij = ecp_hess_drv.compute_geom_110(
                        molecule, ao_basis, i, j)

                if i in ecp_atom_inds:
                    ecp_hess_110_mats_ji = ecp_hess_drv.compute_geom_110(
                        molecule, ao_basis, j, i)

                for x, label_x in enumerate('XYZ'):
                    for y, label_y in enumerate('XYZ'):
                        ecp_xy_label = f'{label_x}_{label_y}'
                        ecp_yx_label = f'{label_y}_{label_x}'

                        ecp_101_ijxy = ecp_hess_101_mats.matrix_to_numpy(
                            ecp_xy_label)

                        ecp_110_ijxy = np.zeros(ecp_101_ijxy.shape)
                        if j in ecp_atom_inds:
                            ecp_110_ijxy += ecp_hess_110_mats_ij.matrix_to_numpy(
                                ecp_xy_label)
                        if i in ecp_atom_inds:
                            ecp_110_ijxy += ecp_hess_110_mats_ji.matrix_to_numpy(
                                ecp_yx_label)

                        # TODO: move sign into function call (such as in oneints)
                        hessian_2nd_order_derivatives[i, j, x, y] += np.sum(
                            (density_a + density_b) *
                            (-ecp_110_ijxy - ecp_110_ijxy.T + ecp_101_ijxy +
                             ecp_101_ijxy.T))

            # ERI Hessian contribution

            screener_atom_pair = T4CScreener()
            screener_atom_pair.partition_atom_pair(ao_basis, molecule, 'eri', i,
                                                   j)

            hess_Jab_1100 = fock_hess_1100_drv.compute(
                ao_basis, screener_atom_pair, screener, Dab_for_fock,
                Dab_for_fock_2, i, j, 'j', 0.0, 0.0, thresh_int)

            if fock_type != 'j':
                hess_Ka_1100 = fock_hess_1100_drv.compute(
                    ao_basis, screener_atom_pair, screener, Da_for_fock,
                    Da_for_fock_2, i, j, 'kx', exchange_scaling_factor, 0.0,
                    thresh_int)
                hess_Kb_1100 = fock_hess_1100_drv.compute(
                    ao_basis, screener_atom_pair, screener, Db_for_fock,
                    Db_for_fock_2, i, j, 'kx', exchange_scaling_factor, 0.0,
                    thresh_int)

            # for range-separated functionals
            if need_omega:
                hess_Ka_1100_rs = fock_hess_1100_drv.compute(
                    ao_basis, screener_atom_pair, screener, Da_for_fock,
                    Da_for_fock_2, i, j, 'kx_rs', erf_k_coef, omega, thresh_int)
                hess_Kb_1100_rs = fock_hess_1100_drv.compute(
                    ao_basis, screener_atom_pair, screener, Db_for_fock,
                    Db_for_fock_2, i, j, 'kx_rs', erf_k_coef, omega, thresh_int)

            screener_atom_i = T4CScreener()
            screener_atom_i.partition_atom(ao_basis, molecule, 'eri', i)

            screener_atom_j = T4CScreener()
            screener_atom_j.partition_atom(ao_basis, molecule, 'eri', j)

            # general matrices for both densities
            hess_Jab_1010 = fock_hess_1010_drv.compute(
                ao_basis, screener_atom_i, screener_atom_j, Dab_for_fock_2,
                Dab_for_fock_2, i, j, 'j', 0.0, 0.0, thresh_int)

            if fock_type != 'j':
                # general matrices for both densities
                hess_Ka_1010 = fock_hess_1010_drv.compute(
                    ao_basis, screener_atom_i, screener_atom_j, Da_for_fock_2,
                    Da_for_fock_2, i, j, 'kx', exchange_scaling_factor, 0.0,
                    thresh_int)
                hess_Kb_1010 = fock_hess_1010_drv.compute(
                    ao_basis, screener_atom_i, screener_atom_j, Db_for_fock_2,
                    Db_for_fock_2, i, j, 'kx', exchange_scaling_factor, 0.0,
                    thresh_int)

            # for range-separated functionals
            if need_omega:
                # general matrices for both densities
                hess_Ka_1010_rs = fock_hess_1010_drv.compute(
                    ao_basis, screener_atom_i, screener_atom_j, Da_for_fock_2,
                    Da_for_fock_2, i, j, 'kx_rs', erf_k_coef, omega, thresh_int)
                hess_Kb_1010_rs = fock_hess_1010_drv.compute(
                    ao_basis, screener_atom_i, screener_atom_j, Db_for_fock_2,
                    Db_for_fock_2, i, j, 'kx_rs', erf_k_coef, omega, thresh_int)

            # 'X_X', 'X_Y', 'X_Z', 'Y_X', 'Y_Y', 'Y_Z', 'Z_X', 'Z_Y', 'Z_Z'
            xy_pairs = [(x, y) for x in range(3) for y in range(3)]

            for idx, (x, y) in enumerate(xy_pairs):
                hessian_2nd_order_derivatives[i, j, x,
                                              y] += 0.5 * (hess_Jab_1100[idx] +
                                                           hess_Jab_1010[idx])
                if fock_type != 'j':
                    hessian_2nd_order_derivatives[
                        i, j, x,
                        y] -= 0.5 * (hess_Ka_1100[idx] + hess_Ka_1010[idx] +
                                     hess_Kb_1100[idx] + hess_Kb_1010[idx])
                if need_omega:
                    # range-separated functional contribution
                    hessian_2nd_order_derivatives[i, j, x, y] -= 0.5 * (
                        hess_Ka_1100_rs[idx] + hess_Ka_1010_rs[idx] +
                        hess_Kb_1100_rs[idx] + hess_Kb_1010_rs[idx])

            # lower triangle is transpose of the upper part
            if i != j:
                hessian_2nd_order_derivatives[j, i] += (
                    hessian_2nd_order_derivatives[i, j].T)

        hessian_2nd_order_derivatives = self.comm.reduce(
            hessian_2nd_order_derivatives, root=mpi_master())

        # DFT:
        if self._dft:
            grid_drv = GridDriver(self.comm)
            grid_level = (get_default_grid_level(self.scf_driver.xcfun)
                          if self.scf_driver.grid_level is None else
                          self.scf_driver.grid_level)

            # determine grid level for XC Hessian
            grid_level = self._determine_xc_hessian_grid_level(
                molecule, ao_basis, grid_level)

            grid_drv.set_level(grid_level)
            mol_grid = grid_drv.generate(molecule, self._xcfun_ldstaging)

            xc_mol_hess = XCMolecularHessian()

            if self.xc_screening_threshold is not None:
                xc_mol_hess.set_screening_threshold(
                    self.xc_screening_threshold)

            hessian_dft_xc = xc_mol_hess.integrate_exc_hessian(
                molecule, ao_basis, [density_a, density_b], mol_grid,
                self.scf_driver.xcfun.get_func_label())
            hessian_dft_xc = self.comm.reduce(hessian_dft_xc, root=mpi_master())

            # only the XC energy term is rebuilt: with point charges the full
            # Hessian has nonzero row sums. The rebuild reads every block of a
            # row, and the blocks outside atom_pairs are zeroed after it.
            if self.rank == mpi_master():
                hessian_dft_xc = self._rebuild_xc_hessian_same_atom_blocks(
                    hessian_dft_xc)

        # dft-d4 contribution
        if self.scf_driver.dispersion or (
                self.scf_driver._dft and
                'D4' in self.scf_driver.xcfun.get_func_label().upper()):
            disp = DispersionModel()
            if self.scf_driver._dft:
                xcfun_label = self.scf_driver.xcfun.get_func_label()
            else:
                xcfun_label = 'HF'
            dftd4_hessian = disp.compute_numerical_hessian(
                molecule, xcfun_label, local_atoms)
            dftd4_hessian = self.comm.reduce(dftd4_hessian, root=mpi_master())

        # nuclei-point charges contribution
        if self.scf_driver.point_charges is not None:

            hessian_point_charges = np.zeros((natm, natm, 3, 3))

            qm_coords = molecule.get_coordinates_in_bohr()
            nuclear_charges = molecule.get_effective_nuclear_charges(ao_basis)

            for i in range(self.rank, natm, self.nodes):
                if atom_pairs is not None:
                    if i not in atoms:
                        continue

                q_i = nuclear_charges[i]
                xyz_i = qm_coords[i]

                for j in range(len(mm_charges)):
                    q_j = mm_charges[j]
                    xyz_j = mm_coords[j]

                    vec_ij = xyz_j - xyz_i
                    rij = np.linalg.norm(vec_ij)

                    hess_ii = q_i * q_j * (3.0 * np.outer(vec_ij, vec_ij) /
                                           rij**5 - np.eye(3) / rij**3)

                    hessian_point_charges[i, i, :, :] += hess_ii

            if self.scf_driver.qm_vdw_params is not None:

                for i in range(self.rank, natm, self.nodes):
                    if atom_pairs is not None:
                        if i not in atoms:
                            continue

                    xyz_i = qm_coords[i]
                    sigma_i = self.scf_driver.qm_vdw_params[i, 0]
                    epsilon_i = self.scf_driver.qm_vdw_params[i, 1]

                    for j in range(len(mm_charges)):
                        xyz_j = self.scf_driver.point_charges[:3, j]
                        sigma_j = self.scf_driver.point_charges[4, j]
                        epsilon_j = self.scf_driver.point_charges[5, j]

                        vec_ij = xyz_j - xyz_i

                        # convert vector to nm
                        vec_ij *= bohr_in_angstrom() * 0.1

                        epsilon_ij = np.sqrt(epsilon_i * epsilon_j)
                        sigma_ij = 0.5 * (sigma_i + sigma_j)

                        if epsilon_ij == 0.0:
                            continue

                        rij = np.linalg.norm(vec_ij)
                        inv_r2 = 1.0 / rij**2
                        inv_r4 = inv_r2**2

                        sigma_r_6 = (sigma_ij / rij)**6
                        sigma_r_12 = sigma_r_6**2

                        coef_rr = (28.0 * sigma_r_12 - 8.0 * sigma_r_6) * inv_r4
                        coef_I = (2.0 * sigma_r_12 - sigma_r_6) * inv_r2

                        hess_ii = 24.0 * epsilon_ij * (
                            coef_rr * np.outer(vec_ij, vec_ij) -
                            coef_I * np.eye(3))

                        # convert hessian to atomic units
                        hess_ii /= (hartree_in_kjpermol() *
                                    (10.0 / bohr_in_angstrom())**2)

                        hessian_point_charges[i, i, :, :] += hess_ii

            hessian_point_charges = self.comm.reduce(hessian_point_charges,
                                                     root=mpi_master())

        if self.rank == mpi_master():

            # Nuclear-nuclear repulsion contribution
            hessian_nuclear_nuclear = self.hess_nuc_contrib(molecule, ao_basis)

            # With atom_pairs, the nuclear, XC and D4 terms are not restricted
            # to the pairs when computed; their blocks outside the pairs are
            # zeroed here.
            if atom_pairs is not None:
                for i in range(natm):
                    for j in range(natm):
                        if (i, j) not in all_atom_pairs and (
                                j, i) not in all_atom_pairs:
                            hessian_nuclear_nuclear[i, j, :, :] = 0.0
                            if self._dft:
                                hessian_dft_xc[i * 3:i * 3 + 3,
                                               j * 3:j * 3 + 3] = 0.0
                            if self.scf_driver.dispersion or (
                                    self.scf_driver._dft and 'D4' in self.
                                    scf_driver.xcfun.get_func_label().upper()):
                                dftd4_hessian[i, :, j, :] = 0.0

            self.hessian = (
                hessian_first_order_derivatives +
                hessian_2nd_order_derivatives.transpose(0, 2, 1, 3) +
                hessian_nuclear_nuclear.transpose(0, 2, 1, 3))

            if self.scf_driver.point_charges is not None:
                self.hessian += hessian_point_charges.transpose(0, 2, 1, 3)

            if self.scf_driver.dispersion or (
                    self.scf_driver._dft and
                    'D4' in self.scf_driver.xcfun.get_func_label().upper()):
                self.hessian += dftd4_hessian

            self.hessian = self.hessian.reshape(natm * 3, natm * 3)

            if self._dft:
                self.hessian += hessian_dft_xc

        self.ostream.print_info('Second order derivative contributions' +
                                ' to the Hessian computed in' +
                                ' {:.2f} sec.'.format(tm.time() - t2))
        self.ostream.print_blank()
        self.ostream.flush()

        # Calculate the gradient of the dipole moment for IR intensities
        if self.do_dipole_gradient:
            self.compute_dipole_gradient_unrestricted(molecule, ao_basis,
                                                      dist_cphf_ov)

    def compute_dipole_gradient_restricted(self, molecule, ao_basis,
                                           dist_cphf_ov):
        """
        Computes the analytical gradient of the dipole moment.

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis set.
        :param dist_cphf_ov:
            The distributed CPHF solutions (occupied-virtual), three per atom.
        """

        # Number of atoms and atomic charges
        natm = molecule.number_of_atoms()
        nuclear_charges = molecule.get_effective_nuclear_charges(ao_basis)

        # Dipole integrals
        dipole_mats = compute_electric_dipole_integrals(molecule, ao_basis,
                                                        [0.0, 0.0, 0.0])
        # compute_electric_dipole_integrals gives the integrals of r; the
        # electronic dipole operator is -r
        dipole_ints = (
            -1.0 * dipole_mats[0],
            -1.0 * dipole_mats[1],
            -1.0 * dipole_mats[2],
        )

        if self.rank == mpi_master():
            # Initialize a local dipole gradient to zero
            dipole_gradient = np.zeros((3, natm, 3))

            # Put the nuclear contributions to the right place
            natm_zeros = np.zeros(natm)
            dipole_gradient[0, :, :] = np.vstack(
                (nuclear_charges, natm_zeros, natm_zeros)).T
            dipole_gradient[1, :, :] = np.vstack(
                (natm_zeros, nuclear_charges, natm_zeros)).T
            dipole_gradient[2, :, :] = np.vstack(
                (natm_zeros, natm_zeros, nuclear_charges)).T

            scf_results = self.scf_driver.scf_results
            density = scf_results['D_alpha']
            mo = scf_results['C_alpha']
            nocc = molecule.number_of_alpha_occupied_orbitals(ao_basis)
            mo_occ = mo[:, :nocc]
            mo_vir = mo[:, nocc:]
            nvir = mo_vir.shape[1]

        ovlp_grad_drv = OverlapGeom100Driver()
        dip_grad_drv = ElectricDipoleMomentGeom100Driver()

        for a in range(natm):

            # overlap gradient

            gmats = ovlp_grad_drv.compute(molecule, ao_basis, a)

            ovlp_deriv_ao_a = []
            for x, label in enumerate(['X', 'Y', 'Z']):
                gmat = gmats.matrix_to_numpy(label)
                ovlp_deriv_ao_a.append(gmat + gmat.T)

            gmats = Matrices()

            # perturbed density

            perturbed_density_a = []

            for x in range(3):

                cphf_ov_ax = dist_cphf_ov[a * 3 + x].get_full_vector(0)

                if self.rank == mpi_master():

                    cphf_ov_ax = cphf_ov_ax.reshape(nocc, nvir)

                    perturbed_density_a.append(
                        # mj,xyij,ni->xymn
                        -np.linalg.multi_dot(
                            [density, ovlp_deriv_ao_a[x], density])
                        # ma,xyia,ni->xymn
                        + np.linalg.multi_dot([mo_vir, cphf_ov_ax.T, mo_occ.T])
                        # mi,xyia,na->xymn
                        + np.linalg.multi_dot([mo_occ, cphf_ov_ax, mo_vir.T]))

            # dipole gradient

            gmats_dip = dip_grad_drv.compute(molecule, ao_basis,
                                             [0.0, 0.0, 0.0], a)

            gmats_dip_components = [
                'X_X', 'X_Y', 'X_Z', 'Y_X', 'Y_Y', 'Y_Z', 'Z_X', 'Z_Y', 'Z_Z'
            ]

            comp_to_idx = {'X': 0, 'Y': 1, 'Z': 2}

            for i, label in enumerate(gmats_dip_components):
                gmat_dip = gmats_dip.matrix_to_numpy(label)

                icoord = comp_to_idx[label[0]]  # atom coordinate component
                icomp = comp_to_idx[label[-1]]  # dipole operator component

                if self.rank == mpi_master():

                    c, x = icomp, icoord

                    dipole_gradient[c, a, x] += -2.0 * (
                        np.sum(density * (gmat_dip + gmat_dip.T)) +
                        np.sum(perturbed_density_a[x] * dipole_ints[c]))

        if self.rank == mpi_master():
            self.dipole_gradient = dipole_gradient.reshape(3, 3 * natm)

    def compute_dipole_gradient_unrestricted(self, molecule, ao_basis,
                                             dist_cphf_ov):
        """
        Computes the analytical gradient of the dipole moment for the unrestricted
        case.

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis set.
        :param dist_cphf_ov:
            The distributed CPHF solutions (occupied-virtual, alpha then beta),
            three per atom.
        """

        # Number of atoms and atomic charges
        natm = molecule.number_of_atoms()
        nuclear_charges = molecule.get_effective_nuclear_charges(ao_basis)

        # Dipole integrals
        dipole_mats = compute_electric_dipole_integrals(molecule, ao_basis,
                                                        [0.0, 0.0, 0.0])
        # compute_electric_dipole_integrals gives the integrals of r; the
        # electronic dipole operator is -r
        dipole_ints = (
            -1.0 * dipole_mats[0],
            -1.0 * dipole_mats[1],
            -1.0 * dipole_mats[2],
        )

        if self.rank == mpi_master():
            # Initialize a local dipole gradient to zero
            dipole_gradient = np.zeros((3, natm, 3))

            # Put the nuclear contributions to the right place
            natm_zeros = np.zeros(natm)
            dipole_gradient[0, :, :] = np.vstack(
                (nuclear_charges, natm_zeros, natm_zeros)).T
            dipole_gradient[1, :, :] = np.vstack(
                (natm_zeros, nuclear_charges, natm_zeros)).T
            dipole_gradient[2, :, :] = np.vstack(
                (natm_zeros, natm_zeros, nuclear_charges)).T

            scf_results = self.scf_driver.scf_results
            density_a = scf_results['D_alpha']
            density_b = scf_results['D_beta']
            density = density_a + density_b
            mo_a = scf_results['C_alpha']
            mo_b = scf_results['C_beta']
            nocc_a = molecule.number_of_alpha_occupied_orbitals(ao_basis)
            nocc_b = molecule.number_of_beta_occupied_orbitals(ao_basis)
            mo_occ_a = mo_a[:, :nocc_a]
            mo_vir_a = mo_a[:, nocc_a:]
            mo_occ_b = mo_b[:, :nocc_b]
            mo_vir_b = mo_b[:, nocc_b:]
            nvir_a = mo_vir_a.shape[1]
            nvir_b = mo_vir_b.shape[1]
            nov_a = nocc_a * nvir_a

        ovlp_grad_drv = OverlapGeom100Driver()
        dip_grad_drv = ElectricDipoleMomentGeom100Driver()

        for a in range(natm):

            # overlap gradient

            gmats = ovlp_grad_drv.compute(molecule, ao_basis, a)

            ovlp_deriv_ao = []
            for x, label in enumerate(['X', 'Y', 'Z']):
                gmat = gmats.matrix_to_numpy(label)
                ovlp_deriv_ao.append(gmat + gmat.T)

            gmats = Matrices()

            # perturbed density

            perturbed_density = []

            for x in range(3):

                cphf_ov_ax = dist_cphf_ov[a * 3 + x].get_full_vector(0)

                if self.rank == mpi_master():

                    cphf_ov_ax_a = cphf_ov_ax[:nov_a].reshape(nocc_a, nvir_a)
                    cphf_ov_ax_b = cphf_ov_ax[nov_a:].reshape(nocc_b, nvir_b)

                    perturbed_density.append(
                        # alpha mj,xyij,ni->xymn
                        -np.linalg.multi_dot(
                            [density_a, ovlp_deriv_ao[x], density_a])
                        # alpha ma,xyia,ni->xymn
                        + np.linalg.multi_dot(
                            [mo_vir_a, cphf_ov_ax_a.T, mo_occ_a.T])
                        # alpha mi,xyia,na->xymn
                        + np.linalg.multi_dot(
                            [mo_occ_a, cphf_ov_ax_a, mo_vir_a.T])
                        # beta mj,xyij,ni->xymn
                        - np.linalg.multi_dot(
                            [density_b, ovlp_deriv_ao[x], density_b])
                        # beta ma,xyia,ni->xymn
                        + np.linalg.multi_dot(
                            [mo_vir_b, cphf_ov_ax_b.T, mo_occ_b.T])
                        # beta mi,xyia,na->xymn
                        + np.linalg.multi_dot(
                            [mo_occ_b, cphf_ov_ax_b, mo_vir_b.T]))

            # dipole gradient

            gmats_dip = dip_grad_drv.compute(molecule, ao_basis,
                                             [0.0, 0.0, 0.0], a)

            gmats_dip_components = [
                'X_X', 'X_Y', 'X_Z', 'Y_X', 'Y_Y', 'Y_Z', 'Z_X', 'Z_Y', 'Z_Z'
            ]

            comp_to_idx = {'X': 0, 'Y': 1, 'Z': 2}

            for i, label in enumerate(gmats_dip_components):
                gmat_dip = gmats_dip.matrix_to_numpy(label)

                icoord = comp_to_idx[label[0]]  # atom coordinate component
                icomp = comp_to_idx[label[-1]]  # dipole operator component

                if self.rank == mpi_master():

                    c, x = icomp, icoord

                    dipole_gradient[c, a, x] += -1.0 * (
                        np.sum(density * (gmat_dip + gmat_dip.T)) +
                        np.sum(perturbed_density[x] * dipole_ints[c]))

        if self.rank == mpi_master():
            self.dipole_gradient = dipole_gradient.reshape(3, 3 * natm)

    def compute_energy(self, molecule, basis):
        """
        Computes the SCF energy.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.

        :return:
            The SCF energy.
        """

        if self.numerical:
            # disable restarting scf for numerical calculation
            self.scf_driver.restart = False
        else:
            # always try restarting scf for analytical calculation
            self.scf_driver.restart = True

        self.scf_driver.ostream.mute()
        scf_results_not_used = self.scf_driver.compute(molecule, basis)
        self.scf_driver.ostream.unmute()

        assert_msg_critical(self.scf_driver.is_converged,
                            f'{type(self).__name__}: SCF did not converge')

        return self.scf_driver.get_scf_energy()

    def compute_gradient(self, molecule, basis):
        """
        Computes the SCF gradient at the current molecular geometry.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.

        :return:
            The gradient.
        """

        scf_energy_not_used = self.compute_energy(molecule, basis)

        gradient_driver = ScfGradientDriver(self.scf_driver)

        gradient_driver.ostream.mute()
        gradient_driver.compute(molecule, basis)
        gradient_driver.ostream.unmute()

        return gradient_driver.gradient.copy()

    def _compute_electric_dipole_moment(self, molecule, basis):
        """
        Computes the electric dipole moment of the SCF density calculated in
        compute_gradient, about the fixed origin (0,0,0), for the dipole
        gradient of compute_numerical.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.

        :return:
            The dipole moment (master rank), None on other ranks.
        """

        # reads scf_results, so it is called after compute_energy or
        # compute_gradient
        scf_results = self.scf_driver.scf_results

        # NOTE: a fixed origin, as in the analytical dipole gradient
        # (compute_dipole_gradient_restricted and _unrestricted). The default
        # origin of FirstOrderProperties, the center of nuclear charge, moves
        # with the atoms; for a charged molecule the finite differences of
        # compute_numerical would then add -q Z_A / sum(Z) to the derivative
        # with respect to atom A.
        prop = FirstOrderProperties(self.comm,
                                    self.ostream,
                                    origin=[0.0, 0.0, 0.0])
        prop.compute_scf_prop(molecule, basis, scf_results)

        if self.rank == mpi_master():
            dipole_moment = prop.get_property('dipole moment')
            return dipole_moment
        else:
            return None
