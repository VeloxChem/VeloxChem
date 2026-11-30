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
from copy import deepcopy
import numpy as np
import sys

from .veloxchemlib import (mpi_master, rotatory_strength_in_cgs, hartree_in_ev,
                           hartree_in_inverse_nm, hartree_in_wavenumber,
                           fine_structure_constant,
                           extinction_coefficient_from_beta)
from .outputstream import OutputStream
from .distributedarray import DistributedArray
from .linearsolver import LinearSolver
from .errorhandler import assert_msg_critical
from .spectrumplot import (plot_uv_vis_spectrum, plot_xas_spectrum,
                           plot_ecd_spectrum, plot_xcd_spectrum)

try:
    import matplotlib.pyplot as plt
except ImportError:
    pass


class LinearResponseEigenSolverBase(LinearSolver):
    """
    Implements the parts of the linear response eigensolver shared by the
    restricted and unrestricted references.

    :param comm:
        The MPI communicator, None for MPI.COMM_WORLD.
    :param ostream:
        The output stream, None for stdout on the master rank.

    Instance variables
        - nstates: Number of excited states.
        - num_extra_roots: The number of roots refined above nstates.
        - extra_root_cluster_thresh: The largest gap (in Hartree) between
          neighbouring Ritz values that extends the refined roots.
        - max_extra_cluster_roots: The largest number of roots added by that
          extension.
        - initial_guess_multiplier: The number of initial guesses per state.
        - guess_scaling_threshold: The number of states above which the
          initial guesses grow by one per state.
        - max_subspace_dim: The reduced-space dimension above which the
          reduced space is collapsed, None for 40 times nstates.
        - collapse_nvec: The number of Ritz vectors kept in a collapse, at
          least the refined roots; None for twice nstates.
        - core_excitation: The flag for computing core-excited states.
        - num_core_orbitals: The number of core-orbitals involved in
          the core-excited states.
        - nto: The flag for natural transition orbital analysis.
        - nto_pairs: The number of NTO pairs in NTO analysis.
        - nto_cubes: The flag for writing NTO cube files.
        - detach_attach: The flag for detachment/attachment density analysis.
        - detach_attach_cubes: The flag for writing detachment/attachment
          density cube files.
        - cube_origin: The origin of cubic grid points.
        - cube_stepsize: The step size of cubic grid points in X, Y and Z
          directions.
        - cube_points: The number of cubic grid points in X, Y and Z directions.
        - esa: The flag for computing excited state absorption.
        - esa_from_state: The state to excite from (1 for S1), None for all.
        - collapsed_subspace: Whether the reduced space was collapsed in the
          current iteration, with collapsed_from_dim and collapsed_to_dim.
    """

    # The reference is reported as unstable when a projected E[2] block has an
    # eigenvalue below minus this value (in Hartree). Numerical errors in these
    # eigenvalues are far smaller. For H2, twisted ethylene and the triplet of
    # noradrenaline with B3LYP/def2-SVP, switching between RI-JK and
    # four-center integrals, between grid levels 2 and 6, or between SCF
    # thresholds 1e-4 and 1e-10 moved them by at most 5e-5. Modes that are zero
    # by symmetry (C, O and B atoms, OH radical) came out within 3e-6 of zero.
    _reference_instability_thresh = 1.0e-3

    def __init__(self, comm=None, ostream=None):
        """
        Initializes linear response eigensolver to default setup.
        """

        if comm is None:
            comm = MPI.COMM_WORLD

        if ostream is None:
            if comm.Get_rank() == mpi_master():
                ostream = OutputStream(sys.stdout)
            else:
                ostream = OutputStream(None)

        super().__init__(comm, ostream)

        self.nstates = 3

        # roots refined above nstates (see LinearSolver._get_num_refined_roots)
        self.num_extra_roots = 2
        self.extra_root_cluster_thresh = 1.0e-3
        self.max_extra_cluster_roots = 2

        self.initial_guess_multiplier = 3
        self.guess_scaling_threshold = 10
        self.max_subspace_dim = None
        self.collapse_nvec = None

        self.core_excitation = False
        self.num_core_orbitals = 0

        self.nto = False
        self.nto_pairs = None
        self.nto_cubes = False
        self.detach_attach = False
        self.detach_attach_cubes = False
        self.cube_origin = None
        self.cube_stepsize = None
        self.cube_points = [80, 80, 80]

        self.esa = False
        self.esa_from_state = None

        self.collapsed_subspace = False
        self.collapsed_from_dim = None
        self.collapsed_to_dim = None

        # the rotation types and lowest eigenvalues found by
        # _check_reference_stability, or None
        self._reference_instability = None

        self._input_keywords['response'].update({
            'nstates': ('int', 'number of excited states'),
            'initial_guess_multiplier':
                ('int', 'multiplier for initial guess size'),
            'guess_scaling_threshold':
                ('int', 'threshold for guess size to increase linearly'),
            'max_subspace_dim':
                ('int', 'maximum reduced-space dimension before collapse'),
            'collapse_nvec':
                ('int', 'number of Ritz states kept after collapse'),
            'core_excitation': ('bool', 'compute core-excited states'),
            'num_core_orbitals': ('int', 'number of involved core-orbitals'),
            'nto': ('bool', 'analyze natural transition orbitals'),
            'nto_pairs': ('int', 'number of NTO pairs in NTO analysis'),
            'nto_cubes': ('bool', 'write NTO cube files'),
            'detach_attach': ('bool', 'analyze detachment/attachment density'),
            'detach_attach_cubes':
                ('bool', 'write detachment/attachment density cube files'),
            'esa': ('bool', 'compute excited state absorption'),
            'esa_from_state':
                ('int', 'the state to excite from (e.g. 1 for S1)'),
            'cube_origin': ('seq_fixed', 'origin of cubic grid points'),
            'cube_stepsize': ('seq_fixed', 'step size of cubic grid points'),
            'cube_points': ('seq_fixed_int', 'number of cubic grid points'),
        })

    def update_settings(self, rsp_dict, method_dict=None):
        """
        Updates response and method settings in linear response eigensolver.

        :param rsp_dict:
            The dictionary of response input.
        :param method_dict:
            The dictionary of method settings.
        """

        if method_dict is None:
            method_dict = {}

        super().update_settings(rsp_dict, method_dict)

        if self.cube_origin is not None:
            assert_msg_critical(
                len(self.cube_origin) == 3,
                f'{type(self).__name__}: cube origin needs 3 numbers')

        if self.cube_stepsize is not None:
            assert_msg_critical(
                len(self.cube_stepsize) == 3,
                f'{type(self).__name__}: cube stepsize needs 3 numbers')

        if self.cube_points is not None:
            assert_msg_critical(
                len(self.cube_points) == 3,
                f'{type(self).__name__}: cube points needs 3 integers')

        if self.detach_attach_cubes:
            self.detach_attach = True

        if getattr(self, 'detach_attach_charges', False):
            self.detach_attach = True

    @staticmethod
    def get_full_solution_vector(solution):
        """
        Gets a full solution vector from the distributed solution.

        :param solution:
            The distributed solution, with the gerade and ungerade parts as
            its two columns.

        :return:
            The full solution vector.
        """

        x_ger = solution.get_full_vector(0)
        x_ung = solution.get_full_vector(1)

        if solution.rank == mpi_master():
            x_ger_full = np.hstack((x_ger, x_ger))
            x_ung_full = np.hstack((x_ung, -x_ung))
            return x_ger_full + x_ung_full
        return None

    def _reduced_space_size(self):
        """
        Gets the total reduced-space dimension across both parity sectors.
        """

        return self._dist_bger.shape(1) + self._dist_bung.shape(1)

    def _get_max_subspace_dim(self):
        """
        Gets the maximum allowed reduced-space dimension before collapse.
        """

        if self.max_subspace_dim is not None:
            return self.max_subspace_dim

        return 20 * self.nstates * 2

    def _get_max_num_refined_roots(self):
        """
        Gets the largest number of Ritz roots that can receive new trial
        vectors in one iteration.
        """

        return (self.nstates + self.num_extra_roots +
                self.max_extra_cluster_roots)

    def _get_num_refined_roots_for(self, ritz_values):
        """
        Gets the number of refined Ritz roots for the given Ritz values.

        :param ritz_values:
            The Ritz values in ascending order.

        :return:
            The number of refined roots.
        """

        return self._get_num_refined_roots(ritz_values, self.nstates,
                                           self.num_extra_roots,
                                           self.extra_root_cluster_thresh,
                                           self.max_extra_cluster_roots)

    def _get_collapse_nvec(self):
        """
        Gets the number of Ritz states retained during collapse. The collapsed
        space keeps at least every root that can be refined.
        """

        if self.collapse_nvec is not None:
            return max(self._get_max_num_refined_roots(), self.collapse_nvec)

        return max(self._get_max_num_refined_roots(), 2 * self.nstates)

    def _should_collapse_subspace(self):
        """
        Checks whether the reduced-space basis should be collapsed.
        """

        if self.nonlinear:
            return False

        return self._reduced_space_size() > self._get_max_subspace_dim()

    def _orthonormalize_collapsed_space(self, vectors):
        """
        Removes linear dependence and orthonormalizes a collapsed basis.

        :param vectors:
            The distributed half-sized basis vectors.

        :return:
            The orthonormalized basis.
        """

        if vectors.data.size == 0:
            return vectors

        vectors = self._remove_linear_dependence_half_size(
            vectors, self.lindep_thresh)
        vectors = self._orthogonalize_gram_schmidt_half_size(vectors)
        vectors = self._normalize_half_size(vectors)

        return vectors

    def _check_reference_stability(self, e2gg, e2uu, factor):
        """
        Warns, once per calculation, when the reduced-space E[2] shows that the
        SCF reference is not a minimum of the energy.

        A gerade trial vector gives an antisymmetric transition density and an
        ungerade one a symmetric density, so e2gg and e2uu are the electronic
        Hessian projected on imaginary and on real orbital rotations. With the
        trial vectors orthogonal, scaling by their norms gives the Rayleigh-Ritz
        values, and the lowest of them is an upper bound to the lowest
        eigenvalue of the Hessian. The reduced-space solution leaves negative
        directions out, so a root that has an imaginary excitation energy is
        missing from the results, and the other roots may not converge.

        :param e2gg:
            The projected E[2] of the gerade trial vectors (master rank).
        :param e2uu:
            The projected E[2] of the ungerade trial vectors (master rank).
        :param factor:
            The factor that e2gg and e2uu were formed with.
        """

        # collective, so computed on every rank
        n2_ger = factor * self._dist_bger.squared_norm(axis=0)
        n2_ung = factor * self._dist_bung.squared_norm(axis=0)

        if self.rank != mpi_master() or self._reference_instability is not None:
            return

        found = []

        for rotation, e2, n2 in (('real', e2uu, n2_ung),
                                 ('imaginary', e2gg, n2_ger)):
            scale = 1.0 / np.sqrt(n2)
            lowest = np.linalg.eigvalsh(e2 * np.outer(scale, scale))[0]
            if lowest < -self._reference_instability_thresh:
                found.append((rotation, lowest))

        if not found:
            return

        self._reference_instability = found

        for rotation, lowest in found:
            self.ostream.print_warning(
                'E[2] has an eigenvalue of at most '
                f'{lowest:.2e} a.u. for {rotation} orbital rotations.')
        self.ostream.print_warning(
            'Check whether the SCF solution is a true minimum.')
        self.ostream.print_blank()
        self.ostream.flush()

    def _print_iteration(self, relative_residual_norm, ws):
        """
        Prints information of the iteration.

        :param relative_residual_norm:
            Relative residual norms.
        :param ws:
            Excitation energies.
        """

        width = 92
        output_header = '*** Iteration:   {} '.format(self._cur_iter + 1)
        output_header += '* Residuals (Max,Min): '
        output_header += '{:.2e} and {:.2e}'.format(
            max(relative_residual_norm.values()),
            min(relative_residual_norm.values()))
        self.ostream.print_header(output_header.ljust(width))
        self.ostream.print_blank()

        if self.print_level > 1:
            for k, w in enumerate(ws):
                state_label = 'Excitation {}'.format(k + 1)
                rel_res = relative_residual_norm[k]
                output_iter = '{:<15s}: {:15.8f} '.format(state_label, w)
                output_iter += 'Residual Norm: {:.8f}'.format(rel_res)
                if relative_residual_norm[k] < self.conv_thresh:
                    output_iter += '   converged'
                self.ostream.print_header(output_iter.ljust(width))
            self.ostream.print_blank()

        self.ostream.flush()

    def _precond_trials(self, vectors, precond):
        """
        Applies preconditioner to distributed trial vectors.

        :param vectors:
            The vectors, keyed by root.
        :param precond:
            The preconditioners, keyed by root, or None for none.

        :return:
            The preconditioned gerade and ungerade trial vectors.
        """

        trials_ger = []
        trials_ung = []

        for k, X in vectors.items():
            if precond is not None:
                v = self._preconditioning(precond[k], X)
            else:
                v = X
            norms_2 = 2.0 * v.squared_norm(axis=0)
            vn = np.sqrt(np.sum(norms_2))

            if vn > self.norm_thresh:
                norms = np.sqrt(norms_2)
                if norms[0] > self.norm_thresh:
                    trials_ger.append(v.data[:, 0])
                if norms[1] > self.norm_thresh:
                    trials_ung.append(v.data[:, 1])

        new_ger = np.array(trials_ger).T
        new_ung = np.array(trials_ung).T

        dist_new_ger = DistributedArray(new_ger, self.comm, distribute=False)
        dist_new_ung = DistributedArray(new_ung, self.comm, distribute=False)

        return dist_new_ger, dist_new_ung

    def _preconditioning(self, precond, v_in):
        """
        Applies the preconditioner to a distributed vector with gerade and
        ungerade columns.

        :param precond:
            The preconditioner.
        :param v_in:
            The input vector, with gerade and ungerade columns.

        :return:
            The preconditioned vector, with gerade and ungerade columns.
        """

        pa = precond.data[:, 0]
        pb = precond.data[:, 1]

        v_in_rg = v_in.data[:, 0]
        v_in_ru = v_in.data[:, 1]

        v_out_rg = pa * v_in_rg + pb * v_in_ru
        v_out_ru = pb * v_in_rg + pa * v_in_ru

        v_mat = np.hstack((
            v_out_rg.reshape(-1, 1),
            v_out_ru.reshape(-1, 1),
        ))

        return DistributedArray(v_mat, self.comm, distribute=False)

    def _print_results(self, results):
        """
        Prints results to output stream.

        :param results:
            The dictionary containing response results.
        """

        self._print_transition_dipoles(
            'Electric Transition Dipole Moments (dipole length, a.u.)',
            results['electric_transition_dipoles'])

        self._print_transition_dipoles(
            'Electric Transition Dipole Moments (dipole velocity, a.u.)',
            results['velocity_transition_dipoles'])

        self._print_transition_dipoles(
            'Magnetic Transition Dipole Moments (a.u.)',
            results['magnetic_transition_dipoles'])

        self._print_absorption('One-Photon Absorption', results)
        self._print_ecd('Electronic Circular Dichroism', results)
        self._print_excitation_details('Character of excitations:', results)

        if self.esa:
            self._print_excited_state_absorption('Excited state absorption:',
                                                 results)

    def __deepcopy__(self, memo):
        """
        Implements deepcopy.

        :param memo:
            The memo dictionary for deepcopy.

        :return:
            A deepcopy of self.
        """

        new_rsp_drv = type(self)(self.comm, self.ostream)

        for key, val in vars(self).items():
            if isinstance(val, (MPI.Intracomm, OutputStream)):
                continue
            # The RI drivers and B vectors are not copied: the SIMD RI
            # drivers cannot be copied in Python, and every calculation forms
            # its own at its start (rijkresponse.initialize_ri_jk,
            # rijresponse.initialize_ri_j). The copy keeps them as
            # constructed, neither lent nor borrowing.
            if key in self._ri_not_copied:
                continue
            setattr(new_rsp_drv, key, deepcopy(val))

        return new_rsp_drv

    def get_absorption_spectrum(self, rsp_results, x_data, x_unit, b_value,
                                b_unit):
        """
        Gets absorption spectrum.

        :param rsp_results:
            The dictionary containing linear response results.
        :param x_data:
            The photon energies or wavelengths of the spectrum.
        :param x_unit:
            The unit of x_data ('au', 'ev' or 'nm').
        :param b_value:
            The Lorentzian broadening (half width at half maximum).
        :param b_unit:
            The unit of b_value ('au' or 'ev').

        :return:
            The spectrum as a dictionary of x_label, y_label, x_data and
            y_data.
        """

        assert_msg_critical(
            x_unit.lower() in ['au', 'ev', 'nm'],
            f'{type(self).__name__}.get_absorption_spectrum: ' +
            'x_data should be au, ev or nm')

        assert_msg_critical(
            b_unit.lower() in ['au', 'ev'],
            f'{type(self).__name__}.get_absorption_spectrum: ' +
            'broadening parameter should be au or ev')

        au2ev = hartree_in_ev()
        auxnm = 1.0 / hartree_in_inverse_nm()

        exc_ene_au = rsp_results['eigenvalues']
        osc_str = rsp_results['oscillator_strengths']

        spectrum = {}

        if x_unit.lower() == 'au':
            spectrum['x_label'] = 'Photon energy [a.u.]'
        elif x_unit.lower() == 'ev':
            spectrum['x_label'] = 'Photon energy [eV]'
        elif x_unit.lower() == 'nm':
            spectrum['x_label'] = 'Wavelength [nm]'

        spectrum['y_label'] = 'Absorption cross-section [a.u.]'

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

        sigma_factor = 2.0 * np.pi * fine_structure_constant()

        for x_au in x_data_au:
            y = 0.0
            for e, f in zip(exc_ene_au, osc_str):
                b_factor = b_au / ((e - x_au)**2 + b_au**2)
                # The absorption cross-section carries a factor of the
                # photon energy, while the oscillator strength already
                # contains the transition energy.
                y += sigma_factor * (x_au / e) * b_factor * f
            y_data.append(y)

        spectrum['x_data'] = list(x_data)
        spectrum['y_data'] = y_data

        return spectrum

    def get_ecd_spectrum(self, rsp_results, x_data, x_unit, b_value, b_unit):
        """
        Gets ECD spectrum.

        :param rsp_results:
            The dictionary containing linear response results.
        :param x_data:
            The photon energies or wavelengths of the spectrum.
        :param x_unit:
            The unit of x_data ('au', 'ev' or 'nm').
        :param b_value:
            The Lorentzian broadening (half width at half maximum).
        :param b_unit:
            The unit of b_value ('au' or 'ev').

        :return:
            The spectrum as a dictionary of x_label, y_label, x_data and
            y_data.
        """

        assert_msg_critical(
            x_unit.lower() in ['au', 'ev', 'nm'],
            f'{type(self).__name__}.get_ecd_spectrum: ' +
            'x_data should be au, ev or nm')

        assert_msg_critical(
            b_unit.lower() in ['au', 'ev'],
            f'{type(self).__name__}.get_ecd_spectrum: ' +
            'broadening parameter should be au or ev')

        au2ev = hartree_in_ev()
        auxnm = 1.0 / hartree_in_inverse_nm()

        exc_ene_au = rsp_results['eigenvalues']
        rot_str_au = rsp_results[
            'rotatory_strengths'] / rotatory_strength_in_cgs()

        spectrum = {}

        if x_unit.lower() == 'au':
            spectrum['x_label'] = 'Photon energy [a.u.]'
        elif x_unit.lower() == 'ev':
            spectrum['x_label'] = 'Photon energy [eV]'
        elif x_unit.lower() == 'nm':
            spectrum['x_label'] = 'Wavelength [nm]'

        spectrum['y_label'] = 'Molar circular dichroism '
        spectrum['y_label'] += '[L mol$^{-1}$ cm$^{-1}$]'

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

        delta_eps_factor = extinction_coefficient_from_beta() / 3.0

        for x_au in x_data_au:
            y = 0.0
            for e, r in zip(exc_ene_au, rot_str_au):
                b_factor = b_au / ((e - x_au)**2 + b_au**2)
                # The ECD intensity carries a factor of the photon energy.
                y += delta_eps_factor * b_factor * x_au * r
            y_data.append(y)

        spectrum['x_data'] = list(x_data)
        spectrum['y_data'] = y_data

        return spectrum

    def plot_xas(self,
                 rsp_results,
                 broadening_type="lorentzian",
                 broadening_value=(1000.0 / hartree_in_wavenumber() *
                                   hartree_in_ev()),
                 ax=None):
        """
        Plots the X-ray absorption spectrum from the response calculation.

        :param rsp_results:
            The dictionary containing the linear response results.
        :param broadening_type:
            The type of broadening to use. Either 'lorentzian' or 'gaussian'.
        :param broadening_value:
            The broadening value in eV.
        :param ax:
            The matplotlib axis to plot on.
        """

        assert_msg_critical(
            not getattr(self, 'restricted_subspace', False),
            'Plotting spectrum for restricted_subspace is not implemented.')

        assert_msg_critical(self.core_excitation,
                            'Please use plot_uv_vis for valence excitation.')

        plot_xas_spectrum(rsp_results,
                          broadening_type=broadening_type,
                          broadening_value=broadening_value,
                          ax=ax)

    def plot_uv_vis(self,
                    rsp_results,
                    broadening_type="lorentzian",
                    broadening_value=(1000.0 / hartree_in_wavenumber() *
                                      hartree_in_ev()),
                    ax=None,
                    x_unit="nm"):
        """
        Plots the UV-Vis absorption spectrum from the response calculation.

        :param rsp_results:
            The dictionary containing the linear response results.
        :param broadening_type:
            The type of broadening to use. Either 'lorentzian' or 'gaussian'.
        :param broadening_value:
            The broadening value in eV.
        :param ax:
            The matplotlib axis to plot on.
        :param x_unit:
            The unit of x-axis. Either 'nm' or 'ev'.
        """

        assert_msg_critical(
            not getattr(self, 'restricted_subspace', False),
            'Plotting spectrum for restricted_subspace is not implemented.')

        assert_msg_critical(not self.core_excitation,
                            'Please use plot_xas for core excitation.')

        plot_uv_vis_spectrum(rsp_results,
                             broadening_type=broadening_type,
                             broadening_value=broadening_value,
                             ax=ax,
                             x_unit=x_unit)

    def plot_xcd(self,
                 rsp_results,
                 broadening_type="lorentzian",
                 broadening_value=(1000.0 / hartree_in_wavenumber() *
                                   hartree_in_ev()),
                 ax=None):
        """
        Plots the X-ray CD spectrum from the response calculation.

        :param rsp_results:
            The dictionary containing linear response results.
        :param broadening_type:
            The type of broadening to use. Either 'lorentzian' or 'gaussian'.
        :param broadening_value:
            The broadening value in eV.
        :param ax:
            The matplotlib axis to plot on.
        """

        assert_msg_critical(
            not getattr(self, 'restricted_subspace', False),
            'Plotting spectrum for restricted_subspace is not implemented.')

        assert_msg_critical(self.core_excitation,
                            'Please use plot_ecd for valence excitation.')

        plot_xcd_spectrum(rsp_results,
                          broadening_type=broadening_type,
                          broadening_value=broadening_value,
                          ax=ax)

    def plot_ecd(self,
                 rsp_results,
                 broadening_type="lorentzian",
                 broadening_value=(1000.0 / hartree_in_wavenumber() *
                                   hartree_in_ev()),
                 ax=None):
        """
        Plots the CD spectrum from the response calculation.

        :param rsp_results:
            The dictionary containing linear response results.
        :param broadening_type:
            The type of broadening to use. Either 'lorentzian' or 'gaussian'.
        :param broadening_value:
            The broadening value in eV.
        :param ax:
            The matplotlib axis to plot on.
        """

        assert_msg_critical(
            not getattr(self, 'restricted_subspace', False),
            'Plotting spectrum for restricted_subspace is not implemented.')

        assert_msg_critical(not self.core_excitation,
                            'Please use plot_xcd for core excitation.')

        plot_ecd_spectrum(rsp_results,
                          broadening_type=broadening_type,
                          broadening_value=broadening_value,
                          ax=ax)

    def plot(self,
             rsp_results,
             broadening_type="lorentzian",
             broadening_value=(1000.0 / hartree_in_wavenumber() *
                               hartree_in_ev()),
             plot_type="electronic"):
        """
        Plots the absorption or ECD spectrum from the response calculation.

        :param rsp_results:
            The dictionary containing linear response results.
        :param broadening_type:
            The type of broadening to use. 'lorentzian' or 'gaussian'.
        :param broadening_value:
            The broadening value in eV.
        :param plot_type:
            The type of plot to generate: 'uv' (or 'uv-vis', 'uv_vis'),
            'xas', 'ecd', 'xcd', or 'electronic' (absorption and CD).
        """

        assert_msg_critical('matplotlib' in sys.modules,
                            'matplotlib is required.')

        assert_msg_critical(
            not getattr(self, 'restricted_subspace', False),
            'Plotting spectrum for restricted_subspace is not implemented.')

        if plot_type.lower() in ["uv", "uv-vis", "uv_vis"]:
            self.plot_uv_vis(rsp_results,
                             broadening_type=broadening_type,
                             broadening_value=broadening_value)
        elif plot_type.lower() == "xas":
            self.plot_xas(rsp_results,
                          broadening_type=broadening_type,
                          broadening_value=broadening_value)
        elif plot_type.lower() == "ecd":
            self.plot_ecd(rsp_results,
                          broadening_type=broadening_type,
                          broadening_value=broadening_value)
        elif plot_type.lower() == "xcd":
            self.plot_xcd(rsp_results,
                          broadening_type=broadening_type,
                          broadening_value=broadening_value)
        elif plot_type.lower() == "electronic":
            fig, axs = plt.subplots(2, 1, figsize=(8, 10))
            # Increase the height space between subplots
            fig.subplots_adjust(hspace=0.3)

            if self.core_excitation:
                self.plot_xas(rsp_results,
                              broadening_type=broadening_type,
                              broadening_value=broadening_value,
                              ax=axs[0])
                self.plot_xcd(rsp_results,
                              broadening_type=broadening_type,
                              broadening_value=broadening_value,
                              ax=axs[1])
            else:
                self.plot_uv_vis(rsp_results,
                                 broadening_type=broadening_type,
                                 broadening_value=broadening_value,
                                 ax=axs[0])
                self.plot_ecd(rsp_results,
                              broadening_type=broadening_type,
                              broadening_value=broadening_value,
                              ax=axs[1])
        else:
            assert_msg_critical(False, 'Invalid plot type')

        plt.show()
