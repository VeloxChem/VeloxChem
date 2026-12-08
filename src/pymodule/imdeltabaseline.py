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
from sys import stdout

import numpy as np
import h5py

from .veloxchemlib import mpi_master
from .imbaseline import MSIBaseline, BASELINE_ATTRIBUTE
from .interpolationdatapoint import InterpolationDatapoint
from .interpolationdriver import InterpolationDriver
from .molecule import Molecule
from .outputstream import OutputStream
from .xtbdriver import XtbDriver
from .xtbhessiandriver import XtbHessianDriver
from .errorhandler import assert_msg_critical


class XtbBaselineEngine:
    """
    Energy, gradient and Hessian of an XtbDriver (tblite) used as a
    baseline. The output of the drivers is muted during each call (balanced
    mute/unmute: OutputStream.mute counts). The Hessian driver is built once.

    Instance variables
        - driver: the XtbDriver; its method (set_method) gives the label.
        - hessian_driver: the XtbHessianDriver of driver.
    """

    def __init__(self, xtb_driver):
        """
        Initializes the engine.

        :param xtb_driver:
            The XtbDriver of the baseline.
        """

        assert_msg_critical(
            isinstance(xtb_driver, XtbDriver),
            f'XtbBaselineEngine: needs an XtbDriver (got {type(xtb_driver).__name__}).')
        self.driver = xtb_driver
        self.hessian_driver = XtbHessianDriver(xtb_driver)

    @property
    def label(self):
        """
        The label stored in a delta database, e.g. 'xtb:gfn2'.
        """

        return f'xtb:{self.driver.get_method()}'

    def energy_gradient(self, molecule):
        """
        Computes the xTB energy and gradient.

        :param molecule:
            The molecule.

        :return:
            The energy (Hartree) and the gradient (Hartree/bohr, (natoms, 3)).
        """

        self.driver.ostream.mute()
        try:
            self.driver.compute(molecule)
        finally:
            self.driver.ostream.unmute()
        energy = self.driver.get_energy()
        gradient = self.driver.get_gradient()
        assert_msg_critical(
            energy is not None and gradient is not None,
            'XtbBaselineEngine: the xTB driver gave no energy or gradient.')
        return float(energy), np.array(gradient, dtype=np.float64).reshape(-1, 3)

    def hessian(self, molecule):
        """
        Computes the xTB Hessian (numerical, XtbHessianDriver).

        :param molecule:
            The molecule.

        :return:
            The Hessian (Hartree/bohr**2, (3N, 3N)).
        """

        self.hessian_driver.ostream.mute()
        try:
            self.hessian_driver.compute(molecule)
        finally:
            self.hessian_driver.ostream.unmute()
        hessian = self.hessian_driver.hessian
        assert_msg_critical(hessian is not None,
                            'XtbBaselineEngine: the xTB Hessian driver gave no Hessian.')
        return np.array(hessian, dtype=np.float64)


class DeltaBaseline(MSIBaseline):
    """
    Delta MSI: the datapoints hold E_QM - E_b with its gradient and Hessian,
    and the model adds E_b and its gradient back,

        E(x) = E_b(x) + sum_i W_i(x) T_i(x).

    Weights, Taylor models, row description, permutations and mirrors are
    those of the direct MSI. Give it to IMForceFieldGenerator.baseline,
    OpenMMIMDynamics.baseline or InterpolationDriver.baseline.

    Limits: no seed stage (the generator needs an existing database that
    holds QM - baseline, written by convert_database) and no confidence-
    radius fit (use_opt_confidence_radius[0] = False).

    Instance variables
        - engine: an XtbDriver (wrapped in XtbBaselineEngine), or any object
          with label, energy_gradient(molecule) -> (E, (natoms, 3)) and
          hessian(molecule) -> (3N, 3N). Other cheap methods are new engines
          in this module; the shared code does not change.
        - last_energy, last_gradient: E_b and grad E_b of the last geometry.
    """

    # the seed stage writes QM data
    supports_seed_stage = False
    # the radius fit compares Taylor models with QM data
    supports_radius_fit = False

    def __init__(self, engine, ostream=None):
        """
        Initializes the delta baseline.

        :param engine:
            An XtbDriver or a baseline engine (see the class docstring).
        :param ostream:
            The output stream of convert_database.
        """

        if isinstance(engine, XtbDriver):
            engine = XtbBaselineEngine(engine)
        for name in ('label', 'energy_gradient', 'hessian'):
            assert_msg_critical(hasattr(engine, name),
                                f'DeltaBaseline: the engine has no {name}.')

        if ostream is None:
            if MPI.COMM_WORLD.Get_rank() == mpi_master():
                ostream = OutputStream(stdout)
            else:
                ostream = OutputStream(None)

        self.engine = engine
        self.ostream = ostream
        self.last_energy = None
        self.last_gradient = None
        self._last_coordinates = None

    @property
    def label(self):
        """
        The label of the baseline stored in a delta database.
        """

        return self.engine.label

    def energy_gradient(self, molecule):
        """
        Returns E_b and grad E_b at the geometry of molecule. The result is
        reused while the coordinates stay bitwise the same.

        :param molecule:
            The molecule.

        :return:
            The energy (Hartree) and the gradient (Hartree/bohr, (natoms, 3)).
        """

        coordinates = molecule.get_coordinates_in_bohr()
        if (self._last_coordinates is None
                or not np.array_equal(self._last_coordinates, coordinates)):
            self.last_energy, self.last_gradient = self.engine.energy_gradient(molecule)
            self._last_coordinates = coordinates.copy()
        return self.last_energy, self.last_gradient

    def add_to(self, molecule, energy, gradient):

        energy_b, gradient_b = self.energy_gradient(molecule)
        return energy + energy_b, gradient + gradient_b.reshape(np.shape(gradient))

    def remove_from(self, molecule, energy, gradient, hessian=None):

        energy_b, gradient_b = self.energy_gradient(molecule)
        if energy is not None:
            energy = energy - energy_b
        if gradient is not None:
            gradient = (np.asarray(gradient, dtype=np.float64) -
                        gradient_b.reshape(np.shape(gradient)))
        if hessian is not None:
            hessian = (np.asarray(hessian, dtype=np.float64) -
                       self.engine.hessian(molecule).reshape(np.shape(hessian)))
        return energy, gradient, hessian

    def convert_database(self, source_file, target_file, molecule):
        """
        Writes a copy of a direct (QM) database for this baseline: every
        datapoint gets E - E_b, g - g_b and H - H_b of the baseline at its
        geometry, in the metric in which the point stores its Cartesian
        gradient and Hessian (mass-weighted or not), and new internal gradient
        and Hessian. Geometry, z-matrix, important coordinates and confidence
        radius are copied, and so are the file attributes; the attribute
        'msi_delta_baseline' names the baseline. source_file is not changed,
        target_file must not exist. With IMForceFieldGenerator, call it before
        set_up_the_system, which then reads the z-matrix from target_file.

        :param source_file:
            The direct database.
        :param target_file:
            The new delta database.
        :param molecule:
            The molecule (atom labels, charge and multiplicity of the points).

        :return:
            The number of converted datapoints.
        """

        source = Path(source_file).resolve()
        target = Path(target_file).resolve()
        assert_msg_critical(source.is_file(), f'DeltaBaseline: database {source} not found.')
        assert_msg_critical(
            not target.exists(),
            f'DeltaBaseline: {target} exists; convert_database writes a new file.')

        # the bond mode of every datapoint: the attribute 'bond_mode' of its
        # Cartesian gradient (written by write_hdf5), or the label suffix in
        # databases written before that attribute
        known_modes = ('rinv', 'eq', 'r')
        modes = set()
        with h5py.File(source, 'r') as h5f:
            file_attrs = dict(h5f.attrs)
            for key in h5f.keys():
                if not key.endswith('_dihedral_energy'):
                    continue
                prefix = key[:-len('_energy')]
                mode = None
                if prefix + '_cartesian_gradient' in h5f:
                    mode = h5f[prefix + '_cartesian_gradient'].attrs.get('bond_mode', None)
                if isinstance(mode, bytes):
                    mode = mode.decode('utf-8')
                if mode is None:
                    mode = prefix[:-len('_dihedral')].rsplit('_', 1)[-1]
                if mode in known_modes:
                    modes.add(mode)
        assert_msg_critical(
            BASELINE_ATTRIBUTE not in file_attrs,
            f'DeltaBaseline: {source} holds QM - {file_attrs.get(BASELINE_ATTRIBUTE)} already.')
        assert_msg_critical(
            len(modes) == 1,
            f'DeltaBaseline: {source} needs datapoints of one bond mode (found {sorted(modes)}).')
        mode = modes.pop()
        settings = {'use_inverse_bond_length': mode == 'rinv', 'use_eq_bond_length': mode == 'eq',
                    'imforcefield_file': str(source)}

        reader = InterpolationDriver(ostream=self.ostream)
        reader.update_settings(settings)
        labels, _ = reader.read_labels()
        labels = sorted(labels, key=lambda x: int(x.split('_')[1]))

        atom_labels = molecule.get_labels()
        masses = molecule.get_masses().copy()
        inv_sqrt_masses = 1.0 / np.sqrt(np.repeat(masses, 3))

        self.ostream.print_info(
            f'Converting {len(labels)} datapoints of {source} to QM - {self.label} ({target})')
        self.ostream.flush()

        for label in labels:
            point = InterpolationDatapoint(ostream=self.ostream)
            point.update_settings(settings)
            point.read_hdf5(source, label)

            coordinates = np.asarray(point.cartesian_coordinates, dtype=np.float64).reshape(-1, 3)
            assert_msg_critical(
                coordinates.shape[0] == len(atom_labels),
                f'DeltaBaseline: {label} has {coordinates.shape[0]} atoms, the molecule '
                f'{len(atom_labels)}.')
            point_molecule = Molecule(atom_labels, coordinates, 'au')
            point_molecule.set_charge(molecule.get_charge())
            point_molecule.set_multiplicity(molecule.get_multiplicity())

            energy_b, gradient_b = self.engine.energy_gradient(point_molecule)
            gradient_b = np.asarray(gradient_b, dtype=np.float64).reshape(-1)
            hessian_b = np.asarray(self.engine.hessian(point_molecule), dtype=np.float64)

            # the metric of the stored Cartesian gradient and Hessian
            with h5py.File(source, 'r') as h5f:
                mass_weighted = bool(h5f[point.point_label + '_cartesian_gradient'].attrs.get(
                    'mass_weighted', False))
            weights = inv_sqrt_masses if mass_weighted else np.ones_like(inv_sqrt_masses)
            point.inv_sqrt_masses = inv_sqrt_masses if mass_weighted else None

            ndof = gradient_b.size
            gradient_shape = np.shape(point.gradient)
            hessian_shape = np.shape(point.hessian)
            point.energy = float(point.energy) - energy_b
            point.gradient = (np.asarray(point.gradient, dtype=np.float64).reshape(-1) -
                              weights * gradient_b).reshape(gradient_shape)
            point.hessian = (np.asarray(point.hessian, dtype=np.float64).reshape(ndof, ndof) -
                             (weights[:, None] * hessian_b.reshape(ndof, ndof)) *
                             weights[None, :]).reshape(hessian_shape)
            point.internal_coordinates = None
            point.transform_gradient_and_hessian()
            point.write_hdf5(target, label)

        with h5py.File(target, 'a') as h5f:
            for key, value in file_attrs.items():
                h5f.attrs[key] = value
            h5f.attrs[BASELINE_ATTRIBUTE] = self.label

        self.ostream.print_info(f'Wrote {len(labels)} datapoints (QM - {self.label}) to {target}')
        self.ostream.flush()

        return len(labels)
