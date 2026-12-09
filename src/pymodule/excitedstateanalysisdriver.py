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
import sys

from .veloxchemlib import bohr_in_angstrom
from .outputstream import OutputStream
from .visualizationdriver import VisualizationDriver
from .lreigensolver import LinearResponseEigenSolver
from .densityviewer import DensityViewer
from .errorhandler import assert_msg_critical
from .sanitychecks import excited_state_spin_sanity_check
from .mathutils import symmetric_matrix_function
from .resultsio import read_results


class ExcitedStateAnalysisDriver:
    """
    Implements excited state descriptors at TDDFT level of theory.

    :param ostream:
        The output stream.

    Instance variables
        - fragment_dict: dictionary of indices for atoms in each fragment.
        - analysis_type: type of analysis for the transition
                         density matrix (mulliken or lowdin)
    """

    def __init__(self, ostream=None):
        """
        Initialize excited state analysis driver to default setup.
        """

        if ostream is None:
            ostream = OutputStream(sys.stdout)

        self.fragment_dict = None

        self.analysis_type = "lowdin"

        # output stream
        self.ostream = ostream

    def compute(self,
                molecule,
                basis,
                scf_results,
                rsp_results,
                state_index=1,
                num_core_orbitals=None):
        """
        Computes dictionary containing excited state descriptors for
        excited state nstate.

        :param molecule:
            The molecule
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of results from converged SCF wavefunction.
        :param rsp_results:
            The dictionary containing the rsp results.
        :param state_index:
            The excited state for which the descriptors are
            computed (indexing starts at 1).
        :param num_core_orbitals:
            The number of core orbitals for X-ray absorption.

        :return:
            A dictionary containing the transition, hole and particle density matrices
            in MO and AO basis, the charge transfer matrix,
            the hole/particle/average participation ratios,
            the average hole/particle position and their difference vector,
            and the charge transfer length.
        """

        assert_msg_critical(self.fragment_dict is not None,
                            'fragment_dict not defined ')

        excited_state_spin_sanity_check(self, rsp_results=rsp_results)

        num_exc_states = len(rsp_results['eigenvalues'])

        assert_msg_critical(state_index <= num_exc_states,
                            'excited state not included in rsp calculation')

        ret_dict = {}

        self.print_header('Excited State Analysis.', state_index)

        start_time = tm.time()
        dens_dict = self.compute_density_matrices(molecule, basis, scf_results,
                                                  rsp_results, state_index,
                                                  num_core_orbitals)
        tdens_ao = dens_dict['transition_density_matrix_AO']
        ret_dict.update(dens_dict)
        self.ostream.print_info("Density matrices computed in " +
                                "{:.3f} sec.".format(tm.time() - start_time))

        self.ostream.print_blank()

        tmp_start_time = tm.time()

        self.ostream.print_info(
            "Charge transfer matrix computed using " +
            "{:s} analysis.".format(self.analysis_type.capitalize()))

        self.ostream.print_blank()

        ct_matrix = self.compute_ct_matrix(molecule, basis, scf_results,
                                           tdens_ao, self.fragment_dict)
        ret_dict['ct_matrix'] = ct_matrix
        self.ostream.print_info("Charge transfer matrix computed in " +
                                "{:.3f} sec.".format(tm.time() -
                                                     tmp_start_time))

        self.ostream.print_blank()

        tmp_start_time = tm.time()
        pr_dict = self.compute_participation_ratios(ct_matrix)
        ret_dict.update(pr_dict)
        self.ostream.print_info("Participation ratios computed in " +
                                "{:.3f} sec.".format(tm.time() -
                                                     tmp_start_time))

        self.ostream.print_blank()

        tmp_start_time = tm.time()
        avg_pos_dict = self.compute_avg_position(molecule, basis, scf_results,
                                                 tdens_ao)
        ret_dict.update(avg_pos_dict)
        self.ostream.print_info("Average positions and CT length computed in " +
                                "{:.3f} sec.".format(tm.time() -
                                                     tmp_start_time))

        self.ostream.print_blank()

        self.ostream.print_info(
            "Total time spent performing excited state analysis: " +
            "{:.3f} sec.".format(tm.time() - start_time))

        self.ostream.print_blank()
        self.ostream.print_blank()

        self.print_results(ret_dict)

        self.ostream.flush()

        return ret_dict

    def read_from_h5(self, filename):
        """
        Reads data from hdf5 checkpoint file and
        returns it as tuple containing the scf and rsp dictionaries.

        :param filename:
            The name of the checkpoint file.

        :return:
            A tuple containing the scf and rsp dictionaries.
        """

        scf_results = read_results(filename, 'scf')
        rsp_results = read_results(filename, 'rsp')

        return scf_results, rsp_results

    def format_rsp_results(self, rsp_results):
        """
        Reads the eigenvectors in rsp_results and adds them
        as numpy arrays with individual keys to the dictionary.

        :param rsp_results:
            The dictionary containing the results from a
            rsp calculation.

        :return:
            The rsp results dictionary in the format needed for
            the excited state analysis driver class.
        """

        if 'eigenvectors_distributed' in rsp_results:
            rsp_drv = LinearResponseEigenSolver()
            num_states = len(rsp_results['eigenvectors_distributed'])
            for i in range(num_states):
                name = 'S' + str(i + 1)
                rsp_results[name] = rsp_drv.get_full_solution_vector(
                    rsp_results['eigenvectors_distributed'][i])
        else:
            num_states = len(rsp_results['eigenvectors'][0, :])
            for i in range(num_states):
                name = 'S' + str(i + 1)
                rsp_results[name] = rsp_results['eigenvectors'][:, i]
        rsp_results['formatted'] = True

        return rsp_results

    def compute_density_matrices(self,
                                 molecule,
                                 basis,
                                 scf_results,
                                 rsp_results,
                                 state_index,
                                 num_core_orbitals=None):
        """
        Computes the transition density matrix (TDM) for state
        nstate in MO and AO basis.

        :param molecule:
            The Molecule object
        :param basis:
            The AO basis set object
        :param scf_results:
            The dictionary containing the scf results.
        :param rsp_results:
            The dictionary containing the rsp results.
        :param state_index:
            The excited state for which the TDM is computed.
        :param num_core_orbitals:
            The number of core orbitals (in case of X-ray absorption)

        :return:
            A tuple containing the transition, particle, and hole
            density matrices in MO and AO basis.
        """

        assert_msg_critical(
            scf_results['scf_type'] == 'restricted',
            f'{type(self).__name__}: open-shell is not yet supported')

        excited_state_spin_sanity_check(self, rsp_results=rsp_results)

        if (any(key.startswith('eigenvector') for key in rsp_results) and
                'formatted' not in rsp_results):
            rsp_results = self.format_rsp_results(rsp_results)

        mo = scf_results["C_alpha"]
        nocc = molecule.number_of_alpha_occupied_orbitals(basis)
        norb = mo.shape[1]
        nvirt = norb - nocc
        mo_occ = mo[:, :nocc].copy()
        mo_vir = mo[:, nocc:].copy()

        excstate = "S" + str(state_index)
        eigvec = rsp_results[excstate]

        # TODO: take care of restricted_subspace

        if num_core_orbitals is None:
            nexc = nocc * nvirt
        else:
            nocc = num_core_orbitals
            nexc = nocc * nvirt
            mo_occ = mo[:, :nocc].copy()

        # Check if the shape of the vector matches the number
        # of expected excitations
        eigvec_shape = eigvec.shape[0]
        error_text = 'eigenvectors not consistent with the expected number '
        error_text += 'of occupied and virtual orbitals. For calculations which use '
        error_text += 'the CVS approximation, please set num_core_orbitals.'
        assert_msg_critical(nexc == eigvec_shape or 2 * nexc == eigvec_shape,
                            error_text)

        z_mat = eigvec[:nexc]
        if eigvec.shape[0] == nexc:
            tdens_mo = np.reshape(z_mat, (nocc, nvirt))
            tdens_ao = np.linalg.multi_dot([mo_occ, tdens_mo, mo_vir.T])
            hole_dens_mo = -np.matmul(tdens_mo, tdens_mo.T)
            hole_dens_ao = np.linalg.multi_dot([mo_occ, hole_dens_mo, mo_occ.T])

            part_dens_mo = np.matmul(tdens_mo.T, tdens_mo)
            part_dens_ao = np.linalg.multi_dot([mo_vir, part_dens_mo, mo_vir.T])
        else:
            # Eqs. 2.129 - 2.133 of 'Computational Spectroscopy of D18 Photodegradation'
            # Carl Svennerstedt, master thesis 2025
            y_mat = eigvec[nexc:]
            tdens_mo = np.zeros((norb, norb))
            if num_core_orbitals is None:
                tdens_mo[:nocc, nocc:] = np.reshape(z_mat, (nocc, nvirt))
                tdens_mo[nocc:, :nocc] = -np.reshape(y_mat,
                                                     (nocc, nvirt)).transpose()
            else:
                start_virt = molecule.number_of_alpha_electrons()

                tdens_mo[:nocc, start_virt:] = np.reshape(z_mat, (nocc, nvirt))
                tdens_mo[start_virt:, :nocc] = -np.reshape(
                    y_mat, (nocc, nvirt)).transpose()
            tdens_ao = np.linalg.multi_dot([mo, tdens_mo, mo.T])
            hole_dens_mo = -np.matmul(tdens_mo, tdens_mo.T)
            hole_dens_ao = np.linalg.multi_dot([mo, hole_dens_mo, mo.T])

            part_dens_mo = np.matmul(tdens_mo.T, tdens_mo)
            part_dens_ao = np.linalg.multi_dot([mo, part_dens_mo, mo.T])

        return {
            'transition_density_matrix_MO': tdens_mo,
            'transition_density_matrix_AO': tdens_ao,
            'particle_density_matrix_MO': part_dens_mo,
            'particle_density_matrix_AO': part_dens_ao,
            'hole_density_matrix_MO': hole_dens_mo,
            'hole_density_matrix_AO': hole_dens_ao,
        }

    def map_fragments_to_atomic_orbitals(self, molecule, basis, fragment_dict):
        """
        Maps the atom indices in the fragment dictionary to indices of atomic
        orbitals centered on the corresponding atom.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param fragment_dict:
            The dictionary containing indices of atoms in each fragment.

        :return:
            The dictionary containing the indices of the atomic orbitals
            centered in each fragment.
        """

        vis_drv = VisualizationDriver()
        ao_list = vis_drv.map_atom_to_atomic_orbitals(molecule, basis)

        ao_map_fragments = {}
        for fragment in fragment_dict:
            ao_map_fragments[fragment] = []
            for i in fragment_dict[fragment]:
                # i is 1-based index
                ao_map_fragments[fragment] += ao_list[i - 1]
        return ao_map_fragments

    def compute_ct_matrix(self, molecule, basis, scf_results, T, fragment_dict):
        """
        Computes the charge transfer (CT) matrix from the
        transition density matrix (TDM)

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of results from converged SCF wavefunction.
        :param T:
            The transition density matrix in AO basis.
        :param fragment_dict:
            The dictionary containing the indices of atoms in each fragment.

        :return:
            The CT matrix.
        """

        if self.analysis_type in ["mulliken", "Mulliken"]:
            return self.compute_ct_matrix_mulliken(molecule, basis, scf_results,
                                                   T, fragment_dict)
        elif self.analysis_type in ["lowdin", "Lowdin"]:
            return self.compute_ct_matrix_lowdin(molecule, basis, scf_results,
                                                 T, fragment_dict)
        else:
            self.ostream.print_warning(
                "Unrecognized analysis type: {:s} analysis. ".format(
                    self.analysis_type.capitalize()) +
                "Reverting to Lowdin analysis.")
            self.ostream.print_blank()
            return self.compute_ct_matrix_lowdin(molecule, basis, scf_results,
                                                 T, fragment_dict)

    def compute_ct_matrix_mulliken(self, molecule, basis, scf_results, T,
                                   fragment_dict):
        """
        Computes the charge transfer (CT) matrix from the
        transition density matrix (TDM) using a Mulliken partitioning
        of the transition density.

        Eq. B4 in J. Chem. Phys. 141, 024106 (2014)

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of results from converged SCF wavefunction.
        :param T:
            The transition density matrix in AO basis.
        :param fragment_dict:
            The dictionary containing the indices of atoms in each fragment.

        :return:
            The CT matrix.
        """

        ao_map_fragments = self.map_fragments_to_atomic_orbitals(
            molecule, basis, fragment_dict)
        S = scf_results["S"]

        TS = np.matmul(T, S)
        ST = np.matmul(S, T)
        STS = np.matmul(S, TS)
        TS_ST = TS * ST  # element by element
        T_STS = T * STS

        n_fragments = len(fragment_dict.keys())
        ct_matrix = np.zeros((n_fragments, n_fragments))

        for a, A in enumerate(fragment_dict.keys()):
            for b, B in enumerate(fragment_dict.keys()):
                TSST_AB = TS_ST[ao_map_fragments[A]][:, ao_map_fragments[B]]
                T_STS_AB = T_STS[ao_map_fragments[A]][:, ao_map_fragments[B]]
                ct_matrix[a, b] = np.sum(TSST_AB + T_STS_AB)

        return 0.5 * ct_matrix

    def compute_ct_matrix_lowdin(self, molecule, basis, scf_results, T,
                                 fragment_dict):
        """
        Computes the charge transfer (CT) matrix from the
        transition density matrix (TDM) using a Lowdin partitioning
        of the transition density.

        Eqs. 15 and 16 Coord. Chem. Rev. 361 (2018) 74–97

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of results from converged SCF wavefunction.
        :param T:
            The transition density matrix in AO basis.
        :param fragment_dict:
            The dictionary containing the indices of atoms in each fragment.

        :return:
            The CT matrix.
        """

        ao_map_fragments = self.map_fragments_to_atomic_orbitals(
            molecule, basis, fragment_dict)

        S = scf_results["S"]

        # Calculate S^1/2 with threshold to avoid sqrt of negative eigenvalues
        sqrt_S = symmetric_matrix_function(S, np.sqrt, thresh=1.0e-12)

        # Calculate tilde_T as S^1/2 T S^1/2
        tilde_T = np.linalg.multi_dot([sqrt_S, T, sqrt_S])

        # Sum tilde_T**2 over the different fragments
        n_fragments = len(fragment_dict.keys())
        ct_matrix = np.zeros((n_fragments, n_fragments))
        for a, A in enumerate(fragment_dict.keys()):
            for b, B in enumerate(fragment_dict.keys()):
                tilde_T_AB = tilde_T[ao_map_fragments[A]][:,
                                                          ao_map_fragments[B]]
                tilde_T_AB2 = tilde_T_AB**2
                ct_matrix[a, b] = np.sum(tilde_T_AB2)

        return ct_matrix

    def compute_participation_ratios(self, ct_matrix):
        """
        Computes the particle, hole, and average participation ratios
        from the charge transfer matrix.

        :param ct_matrix:
            The charge transfer matrix.

        :return:
            A dictionary containing the hole, particle,
            and average participation ratios.
        """

        omega = np.sum(ct_matrix)
        hole_weight = np.sum(ct_matrix, axis=1) / omega
        particle_weight = np.sum(ct_matrix, axis=0) / omega
        hole_pr = 1.0 / np.sum(hole_weight**2)
        particle_pr = 1.0 / np.sum(particle_weight**2)
        avg_pr = (hole_pr + particle_pr) / 2.0

        return {
            'hole_participation_ratio': hole_pr,
            'particle_participation_ratio': particle_pr,
            'avg_participation_ratio': avg_pr,
        }

    def compute_fragment_coordinates(self, molecule, fragment_dict):
        """
        Computes average coordinates of fragments in fragment_dict.

        :param molecule:
            The molecule.
        :param fragment_dict:
            The dictionary containing the indices of atoms in each fragment.

        :return:
            A list containing the average coordinates of each fragment.
        """

        coordinates = molecule.get_coordinates_in_bohr()
        avg_coord_list = []
        for i, A in enumerate(fragment_dict):
            coord_array = coordinates[np.array(fragment_dict[A]) - 1, :]
            avg_coord_list.append(
                np.sum(coord_array, axis=0) / coord_array.shape[0])
        return avg_coord_list

    def compute_avg_position(self, molecule, basis, scf_results, T):
        """
        Computes the average particle position, average hole position, and the
        the difference vector between them based on the atom-wise CT matrix.

        :param molecule:
            The molecule.
        :param basis:
            The basis set.
        :param scf_results:
            The SCF results.
        :param T:
            The transition density matrix in AO basis.

        :return:
            A dictionary containing the average particle position,
            average hole position, the difference vector
            from average hole to average particle,
            and the charge transfer length.
        """

        fragment_dict = {}
        for i in range(molecule.number_of_atoms()):
            fragment_dict[i + 1] = [i + 1]

        coords = molecule.get_coordinates_in_bohr()

        ct_matrix = self.compute_ct_matrix(molecule, basis, scf_results, T,
                                           fragment_dict)

        omega = np.sum(ct_matrix)
        hole_weight = np.sum(ct_matrix, axis=1) / omega
        particle_weight = np.sum(ct_matrix, axis=0) / omega

        avg_hole_position = np.matmul(hole_weight, coords) * bohr_in_angstrom()
        avg_particle_position = np.matmul(particle_weight,
                                          coords) * bohr_in_angstrom()
        avg_diff_vec = avg_particle_position - avg_hole_position
        ct_length = np.linalg.norm(avg_diff_vec)

        return {
            'avg_hole_position': avg_hole_position,
            'avg_particle_position': avg_particle_position,
            'avg_difference_vector': avg_diff_vec,
            'ct_length': ct_length,
            'atom_wise_ct_matrix': ct_matrix,
        }

    def compute_avg_position_based_on_fragments(self, molecule, ct_matrix,
                                                fragment_dict):
        """
        Computes the average particle position, average hole position, and the
        the difference vector between them.

        :param molecule:
            The molecule.
        :param ct_matrix:
            The charge transfer matrix.
        :param fragment_dict:
            The dictionary containing the indices of atoms in each fragment.

        :return:
            A dictionary containing the average particle position,
            average hole position, the difference vector
            from average hole to average particle,
            and the charge transfer length.
        """

        avg_coord_list = np.array(
            self.compute_fragment_coordinates(molecule, fragment_dict))

        omega = np.sum(ct_matrix)
        hole_weight = np.sum(ct_matrix, axis=1) / omega
        particle_weight = np.sum(ct_matrix, axis=0) / omega

        avg_hole_position = np.matmul(hole_weight,
                                      avg_coord_list) * bohr_in_angstrom()
        avg_particle_position = np.matmul(particle_weight,
                                          avg_coord_list) * bohr_in_angstrom()
        avg_diff_vec = avg_particle_position - avg_hole_position
        ct_length = np.linalg.norm(avg_diff_vec)

        return {
            'avg_hole_position': avg_hole_position,
            'avg_particle_position': avg_particle_position,
            'avg_difference_vector': avg_diff_vec,
            'ct_length': ct_length,
        }

    def show_avg_ph_position(self,
                             molecule,
                             descriptor_dict,
                             width=400,
                             height=300):
        """
        Displays the molecule and the average positions of the particle and hole.

        :param molecule:
            The molecule.
        :param descriptor_dict:
            The dictionary containing the excited state descriptors.
        :param width:
            The width of the plot.
        :param height:
            The height of the plot.
        """

        try:
            import py3Dmol as p3d
        except ImportError:
            raise ImportError('Unable to import py3Dmol.')

        avg_hole_position = descriptor_dict['avg_hole_position']
        avg_particle_position = descriptor_dict['avg_particle_position']

        viewer = p3d.view(width=width, height=height)
        viewer.addModel(molecule.get_xyz_string(), "xyz")
        viewer.setStyle({"line": {}, "sphere": {"scale": 0.05}})
        viewer.addCylinder({
            'start': {
                'x': avg_hole_position[0],
                'y': avg_hole_position[1],
                'z': avg_hole_position[2]
            },
            'end': {
                'x': avg_particle_position[0],
                'y': avg_particle_position[1],
                'z': avg_particle_position[2]
            },
            'radius': 0.06,
            'color': 'darkcyan',
        })
        viewer.addSphere({
            'center': {
                'x': avg_hole_position[0],
                'y': avg_hole_position[1],
                'z': avg_hole_position[2]
            },
            'radius': 0.12,
            'color': 'red',
        })
        viewer.addSphere({
            'center': {
                'x': avg_particle_position[0],
                'y': avg_particle_position[1],
                'z': avg_particle_position[2]
            },
            'radius': 0.12,
            'color': 'blue',
        })
        viewer.zoomTo()
        viewer.show()

    def show_density(self,
                     molecule,
                     basis,
                     descriptors,
                     use_k3d=False,
                     interpolate=False):
        """Displays the particle and hole densities of molecule.

        :param molecule:
            The molecule object.
        :param basis:
            The basis object.
        :param descriptors:
            Either descriptor dictionary for one excited state or
            dictionary containing the descriptor dictionaries of
            multiple excited states.
        """

        dens_viewer = DensityViewer()
        dens_viewer.interpolate = interpolate
        dens_viewer_dict = {}
        if 'hole_density_matrix_AO' in descriptors:
            dens_viewer_dict['particle'] = descriptors[
                'particle_density_matrix_AO']
            dens_viewer_dict['hole'] = descriptors['hole_density_matrix_AO']
        else:
            for key in descriptors:
                dens_viewer_dict[key + ' particle'] = descriptors[key][
                    'particle_density_matrix_AO']
                dens_viewer_dict[
                    key + ' hole'] = descriptors[key]['hole_density_matrix_AO']

        if use_k3d:
            dens_viewer.plot_using_k3d(molecule, basis, dens_viewer_dict)
        else:
            dens_viewer.plot(molecule, basis, dens_viewer_dict)

    def print_header(self, title, state_index):
        """
        Print header in output stream.

        :param title:
            The name of the driver.
        :param state_index:
            The excited state index
        """

        self.ostream.print_blank()
        self.ostream.print_header('{:s}'.format(title))
        self.ostream.print_header('=' * (len(title) + 8))
        self.ostream.print_blank()

        str_width = 60

        cur_str = 'Excited state analysis based on : transition density matrix'
        self.ostream.print_header(cur_str.ljust(str_width))

        cur_str = 'Excited state index             : ' + str(state_index)
        self.ostream.print_header(cur_str.ljust(str_width))

        for key in self.fragment_dict:
            if len(self.fragment_dict[key]) >= 7:
                # Splice atomic index list if longer than 7 indices
                fragment_slice = [
                    self.fragment_dict[key][i:i + 7]
                    for i in range(0, len(self.fragment_dict[key]), 7)
                ]
                cur_str = f'Fragment {key:15s}        : ' + str(
                    fragment_slice[0])[1:-1]
                self.ostream.print_header(cur_str.ljust(str_width))
                for i in range(1, len(fragment_slice)):
                    cur_str = '                                  ' + str(
                        fragment_slice[i])[1:-1]
                    self.ostream.print_header(cur_str.ljust(str_width))
            else:
                cur_str = f'Fragment {key:15s}        : ' + str(
                    self.fragment_dict[key])[1:-1]
                self.ostream.print_header(cur_str.ljust(str_width))

        self.ostream.print_blank()

        self.ostream.print_reference('Reference: ' + self.get_reference())
        self.ostream.print_reference('Reference: ' +
                                     self.get_second_reference())
        self.ostream.print_reference('Reference: ' + self.get_third_reference())
        self.ostream.print_blank()

        self.ostream.flush()

    def print_avg_particle_hole_positions(self, descriptor_dict):
        """
        Prints average particle and hole positions.

        :param descriptor_dict:
            The dictionary of descriptors.
        """

        r_p = descriptor_dict['avg_particle_position']
        r_h = descriptor_dict['avg_hole_position']

        valstr = "Average Particle and Hole Positions (Angstrom)"
        self.ostream.print_header(valstr.ljust(92))
        self.ostream.print_header(('-' * len(valstr)).ljust(92))
        valstr = '                     '
        valstr += '{:>13s}{:>13s}{:>13s}'.format('X', 'Y', 'Z')
        self.ostream.print_header(valstr.ljust(92))

        valstr = 'Particle:            '
        valstr += '{:13.6f}{:13.6f}{:13.6f}'.format(r_p[0], r_p[1], r_p[2])
        self.ostream.print_header(valstr.ljust(92))

        valstr = 'Hole:                '
        valstr += '{:13.6f}{:13.6f}{:13.6f}'.format(r_h[0], r_h[1], r_h[2])
        self.ostream.print_header(valstr.ljust(92))

        self.ostream.print_blank()

        self.ostream.flush()

    def print_participation_ratios(self, descriptor_dict):
        """
        Prints participation ratios.

        :param descriptor_dict:
            The dictionary of descriptors.
        """

        pr = [None for x in range(3)]

        pr[0] = descriptor_dict['particle_participation_ratio']
        pr[1] = descriptor_dict['hole_participation_ratio']
        pr[2] = descriptor_dict['avg_participation_ratio']

        valstr = "Participation Ratios"
        self.ostream.print_header(valstr.ljust(92))
        self.ostream.print_header(('-' * len(valstr)).ljust(92))
        valstr = '                     '
        valstr += '{:>13s}{:>13s}{:>13s}'.format('Particle', 'Hole', 'Average')
        self.ostream.print_header(valstr.ljust(92))

        valstr = '                     '
        valstr += '{:13.6f}{:13.6f}{:13.6f}'.format(pr[0], pr[1], pr[2])
        self.ostream.print_header(valstr.ljust(92))

        self.ostream.print_blank()

        self.ostream.flush()

    def print_charge_transfer_length(self, descriptor_dict):
        """
        Prints charge transfer length.

        :param descriptor_dict:
            The dictionary of descriptors.
        """

        rel_ct_length = descriptor_dict['ct_length']

        valstr = "Charge Transfer Length (Angstrom)"
        self.ostream.print_header(valstr.ljust(92))
        self.ostream.print_header(('-' * len(valstr)).ljust(92))
        valstr = 'Distance:            '
        valstr += '{:13.6f}'.format(rel_ct_length)
        self.ostream.print_header(valstr.ljust(92))

        self.ostream.print_blank()

        self.ostream.flush()

    def print_results(self, descriptor_dict):
        """
        Prints results of analysis.

        :param descriptor_dict:
            The dictionary of descriptors.
        """

        self.print_avg_particle_hole_positions(descriptor_dict)
        self.print_participation_ratios(descriptor_dict)
        self.print_charge_transfer_length(descriptor_dict)

    def get_reference(self):
        """
        Gets reference string for excited state descriptors.
        """

        ref_str = "F. Plasser, M. Wormit, A. Dreuw, "
        ref_str += "J. Chem. Phys., 2014, 141, 024106"

        return ref_str

    def get_second_reference(self):
        """
        Gets reference string for the method to compute the avg.
        particle and hole positions based on the CT matrix.
        """

        ref_str = "F. Plasser, H. Lischka, "
        ref_str += "J. Chem. Theory Comput., 2012, 8, 2777"

        return ref_str

    def get_third_reference(self):
        """
        Gets reference string for the method to compute the
        CT matrix based on Lowdin analysis.
        """

        ref_str = "S. Mai, et al., "
        ref_str += "Coord. Chem. Rev., 2018, 361, 74–97"

        return ref_str
