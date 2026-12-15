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

"""
The MSI database of an electronic manifold (file format 2).

A database of the ground-state MSI code holds one surface: its datapoints are
datasets at the root of the HDF5 file ('point_3_rinv_dihedral_energy', ...).
This is format 1; such files carry no format attribute. A manifold database
holds several electronic states at the same geometries:

    / attributes            msi_format = 2
                            msi_manifold: the ElectronicManifold (JSON)
                            (msi_construction_history and msi_delta_baseline
                            as in format 1, written by their own code)
    /points/<label>         one group per geometry; attributes:
                            point_type ('state' | 'manifold'),
                            root_of_state (JSON {state: root}),
                            quality (JSON, the QualityRecord),
                            states_file and states_file_sha256,
                            complete (set when the point is written in full)
    /points/<label>/states/<S>/
                            the datapoint of the state S: the datasets of
                            InterpolationDatapoint.write_hdf5, unchanged
    /points/<label>/couplings/<Sa-Sb>/
                            h, tau (natoms, 3), gap; attribute sign_reference
    /points/<label>/diabatic/
                            reserved (diabatic patches); not written here
    /gauge/<i>--<j>         transformation between the states of the points
                            i and j: U, the raw overlap matrix, alignment

Point types: a 'state' point holds the states that were computed with
gradient and Hessian at its geometry (at least one); a 'manifold' point holds
all states of the manifold.

The geometry is stored with every state (each record is a complete
datapoint). write_point refuses states at different geometries and
read_point checks the stored ones.

check_database_manifold refuses, before any QM, a file whose states are not
those of the run; it stands beside check_database_baseline in
IMForceFieldGenerator, IMDatabasePointCollecter and OpenMMIMDynamics. Those
classes construct and read single-state databases only: they pass no manifold
and so refuse every format 2 file. InterpolationDriver.read_labels refuses
one as well, for scripts that read a database directly.

A format 1 file is read as the ground-state manifold ('S0',): its points
are 'state' points of S0 without a quality record.

Single-state databases of an excited state (the construction on one excited
state, imexcitedstate.py): a format 1 file whose one surface is not S0
carries the attribute msi_manifold with that one state and its method
(mark_single_state_database), and no msi_format. Its datasets are those of
format 1. check_database_manifold refuses it for every run without that
state, so that it is never read as a ground-state database. A format 1 file
without the attribute holds S0, as before; the ground state is never marked.
(An older VeloxChem does not read the attribute.)
"""

from pathlib import Path
import hashlib
import json
import os
import re

import numpy as np
import h5py

from .errorhandler import assert_msg_critical
from .immanifold import ElectronicManifold, QualityRecord, check_state_labels

FORMAT_ATTRIBUTE = 'msi_format'
MANIFOLD_ATTRIBUTE = 'msi_manifold'
SINGLE_STATE_FORMAT = 1
MANIFOLD_FORMAT = 2
POINT_TYPES = ('state', 'manifold')

# a point label becomes an HDF5 group name and a part of the gauge label '<i>--<j>'
_POINT_LABEL = re.compile(r'^[A-Za-z0-9_]+$')


def _format_of(h5f, fname):
    """
    Returns the format of an open database file: 1 without the format
    attribute, else the stored number; raises for a number this code does
    not know.
    """

    stored = h5f.attrs.get(FORMAT_ATTRIBUTE, None)
    if stored is None:
        return SINGLE_STATE_FORMAT
    stored = int(stored)
    assert_msg_critical(
        stored == MANIFOLD_FORMAT,
        f'The database {fname} has the format {stored}; this code reads the formats {SINGLE_STATE_FORMAT} '
        f'(single state, no attribute {FORMAT_ATTRIBUTE}) and {MANIFOLD_FORMAT} (manifold).')

    return stored


def _manifold_of(h5f, fname):
    """
    Returns the stored ElectronicManifold of an open format 2 file.
    """

    stored = h5f.attrs.get(MANIFOLD_ATTRIBUTE, None)
    assert_msg_critical(stored is not None,
                        f'The database {fname} has the format {MANIFOLD_FORMAT} but no attribute {MANIFOLD_ATTRIBUTE}.')

    return ElectronicManifold.from_json(stored)


def _single_state_manifold_of(h5f, fname):
    """
    Returns the one-state ElectronicManifold of an open format 1 file that
    holds an excited state (the attribute msi_manifold), or None for a file
    without it (the ground state S0).
    """

    stored = h5f.attrs.get(MANIFOLD_ATTRIBUTE, None)
    if stored is None:
        return None
    manifold = ElectronicManifold.from_json(stored)
    assert_msg_critical(
        manifold.number_of_states == 1,
        f'The single-state database {fname} names {manifold.number_of_states} states in {MANIFOLD_ATTRIBUTE}; a '
        f'database of several states has the format {MANIFOLD_FORMAT}.')

    return manifold


def stored_format(datafile):
    """
    Returns the format of a database file: 1 (single state) or 2 (manifold).

    :param datafile:
        The database file.
    """

    with h5py.File(os.fspath(datafile), 'r') as h5f:
        return _format_of(h5f, datafile)


def stored_manifold(datafile):
    """
    Returns the ElectronicManifold stored in a database file: for a
    single-state file (format 1) the one excited state it is marked with, or
    None for a file without the mark (the ground state, which stores none).

    :param datafile:
        The database file.
    """

    with h5py.File(os.fspath(datafile), 'r') as h5f:
        if _format_of(h5f, datafile) == SINGLE_STATE_FORMAT:
            return _single_state_manifold_of(h5f, datafile)
        return _manifold_of(h5f, datafile)


def mark_single_state_database(datafile, manifold, owner):
    """
    Marks a single-state database (format 1) as the database of one excited
    state: writes the attribute msi_manifold with the state and its method,
    unless the file carries it already, in which case it must be the same.
    The file must exist (written by the first datapoint).

    :param datafile:
        The database file.
    :param manifold:
        The one-state ElectronicManifold (not the ground state, which is
        never marked).
    :param owner:
        The name of the calling class (for the error message).
    """

    assert_msg_critical(
        isinstance(manifold, ElectronicManifold) and manifold.number_of_states == 1 and
        not manifold.is_ground_state_only(),
        f'{owner}: only a single-state database of an excited state is marked (got {manifold!r}).')
    assert_msg_critical(Path(datafile).is_file(), f'{owner}: the database {datafile} does not exist.')

    with h5py.File(os.fspath(datafile), 'a') as h5f:
        assert_msg_critical(
            _format_of(h5f, datafile) == SINGLE_STATE_FORMAT,
            f'{owner}: {datafile} is a manifold database; only a single-state database is marked.')
        stored = _single_state_manifold_of(h5f, datafile)
        if stored is None:
            h5f.attrs[MANIFOLD_ATTRIBUTE] = manifold.to_json()
            return
        assert_msg_critical(
            stored.same_data_as(manifold),
            f'{owner}: the database {datafile} holds {stored.describe()}, not {manifold.describe()}.')


def check_database_state(datafile, state, owner):
    """
    Refuses, before any dynamics, a database that is not the single-state
    database of a given state: for the readers without a QM driver
    (OpenMMIMDynamics), which know the state but not the method, so that the
    method is not compared. A file that does not exist passes.

    :param datafile:
        The database file.
    :param state:
        The state label of the run, or None for the ground state S0.
    :param owner:
        The name of the calling class (for the error message).
    """

    state = 'S0' if state is None else check_state_labels([state], owner)[0]
    if not Path(datafile).is_file():
        return

    with h5py.File(os.fspath(datafile), 'r') as h5f:
        if _format_of(h5f, datafile) != SINGLE_STATE_FORMAT:
            # the message names the stored states (read only for a manifold file)
            assert_msg_critical(
                False, f'{owner}: the database {datafile} is a manifold database '
                f'({_manifold_of(h5f, datafile).describe()}); {owner} reads single-state databases only.')
        stored = _single_state_manifold_of(h5f, datafile)

    stored_state = 'S0' if stored is None else stored.states[0]
    assert_msg_critical(
        stored_state == state,
        f'{owner}: the database {datafile} holds the state {stored_state}, but the run is for {state}'
        + ('' if state != 'S0' else f' (set electronic_state = {stored_state!r} for a database of that state)')
        + '.')


def refuse_manifold_file(h5f, fname, owner):
    """
    Raises if an open database file is a manifold database: for the readers
    of single-state databases, which would find no datapoint in one.

    :param h5f:
        The open file.
    :param fname:
        Its name (for the message).
    :param owner:
        The name of the reader (for the message).
    """

    if FORMAT_ATTRIBUTE not in h5f.attrs:
        return
    file_format = _format_of(h5f, fname)
    assert_msg_critical(
        file_format == SINGLE_STATE_FORMAT,
        f'{owner}: {fname} is a manifold database ({_manifold_of(h5f, fname).describe()}); this reader reads '
        'single-state databases. Read it with ManifoldDatabase (immanifolddatabase.py).')


def check_database_manifold(datafile, manifold, owner):
    """
    Refuses, before any QM, a database whose states are not those of the run.
    A file that does not exist passes (a new database).

    - manifold None (a class that handles single-state databases only):
      a single-state file passes, a manifold file is refused.
    - a manifold: a manifold file must hold the same states of the same
      method in the same representation (the active state is not compared);
      a single-state file passes only for the ground-state manifold
      ('S0',), because that is what such a file holds (it stores no method
      label, so none is compared).
    - A single-state file marked with an excited state
      (mark_single_state_database) passes only for the same one-state
      manifold (state, method and representation), and is refused for
      manifold None.

    :param datafile:
        The database file.
    :param manifold:
        The ElectronicManifold of the run, or None.
    :param owner:
        The name of the calling class (for the error message).
    """

    assert_msg_critical(
        manifold is None or isinstance(manifold, ElectronicManifold),
        f'{owner}: manifold must be an ElectronicManifold or None (got {type(manifold).__name__}).')
    if not Path(datafile).is_file():
        return

    with h5py.File(os.fspath(datafile), 'r') as h5f:
        file_format = _format_of(h5f, datafile)
        stored = None if file_format == SINGLE_STATE_FORMAT else _manifold_of(h5f, datafile)
        # a single-state file of an excited state (None: of the ground state)
        single = _single_state_manifold_of(h5f, datafile) if file_format == SINGLE_STATE_FORMAT else None

    if manifold is None:
        assert_msg_critical(
            stored is None,
            f'{owner}: the database {datafile} is a manifold database '
            f'({stored.describe() if stored is not None else ""}); {owner} reads and writes single-state '
            'databases only.')
        assert_msg_critical(
            single is None,
            f'{owner}: the database {datafile} is the single-state database of an excited state '
            f'({single.describe() if single is not None else ""}); without electronic_state {owner} reads and '
            'writes ground-state databases only.')
        return

    if stored is None and single is not None:
        assert_msg_critical(
            single.same_data_as(manifold),
            f'{owner}: the database {datafile} holds {single.describe()}, but the run is for '
            f'{manifold.describe()}. State, method and representation must be those of the database.')
        return

    if stored is None:
        assert_msg_critical(
            manifold.is_ground_state_only(),
            f'{owner}: the database {datafile} is a single-state database (the ground state S0), but the run '
            f'is for {manifold.describe()}. Use a manifold database for these states (a new file).')
        return

    assert_msg_critical(
        stored.same_data_as(manifold),
        f'{owner}: the database {datafile} holds {stored.describe()}, but the run is for '
        f'{manifold.describe()}. States, method and representation must be those of the database.')


class ManifoldPoint:
    """
    One point of a manifold database, as read_point returns it.

    Instance variables
        - label: The label of the point.
        - point_type: 'state' or 'manifold'.
        - datapoints: {state: InterpolationDatapoint} of the stored states.
        - root_of_state: {state: root of the QM calculation}.
        - quality: The QualityRecord, or None.
        - states_file: The file with the states of the QM calculation (for
          overlaps), or None; states_file_sha256 its hash when it was
          stored.
        - couplings: {(state a, state b): {'h': ..., 'tau': ..., 'gap': ...,
          'sign_reference': ...}}; entries that were not stored are None.
    """

    def __init__(self, label, point_type):

        self.label = label
        self.point_type = point_type
        self.datapoints = {}
        self.root_of_state = {}
        self.quality = None
        self.states_file = None
        self.states_file_sha256 = None
        self.couplings = {}

    @property
    def states(self):
        """
        The stored states, in the order of the manifold.
        """

        return tuple(self.datapoints)


class ManifoldDatabase:
    """
    Reads and writes the database of an electronic manifold (format 2, see
    the module), and reads a single-state database (format 1) as the
    ground-state manifold.

    The file is never truncated. A point is written in full or not at all:
    a failed write_point removes what it wrote, and a point whose writing
    was interrupted from outside lacks the attribute 'complete' and is
    listed by incomplete_points, not by point_labels.

    The database does not store the interpolation settings (bond mode, mass
    weighting, ...), as in format 1: read_point gets a function that makes
    an InterpolationDatapoint with the settings of the database.

    Instance variables
        - datafile: The HDF5 file.
        - manifold: The ElectronicManifold of the run.
    """

    def __init__(self, datafile, manifold):
        """
        Initializes the database object; touches no file.

        :param datafile:
            The HDF5 file (str or os.PathLike).
        :param manifold:
            The ElectronicManifold.
        """

        assert_msg_critical(
            isinstance(datafile, (str, os.PathLike)) and os.fspath(datafile) != '',
            f'ManifoldDatabase: the file name must be a non-empty str or os.PathLike (got {datafile!r}).')
        assert_msg_critical(
            isinstance(manifold, ElectronicManifold),
            f'ManifoldDatabase: manifold must be an ElectronicManifold (got {type(manifold).__name__}).')

        self.datafile = os.fspath(datafile)
        self.manifold = manifold

    # ------------------------------------------------------------------
    # the file
    # ------------------------------------------------------------------

    def exists(self):
        """
        Returns True if the file exists.
        """

        return Path(self.datafile).is_file()

    def create(self):
        """
        Creates the file with the manifold attributes and no points. An
        existing file is refused (nothing is ever overwritten).
        """

        assert_msg_critical(not Path(self.datafile).exists(),
                            f'ManifoldDatabase.create: {self.datafile} exists already.')

        # mode 'x': create, fail if the file exists (no window between the check above and the creation)
        with h5py.File(self.datafile, 'x') as h5f:
            h5f.attrs[FORMAT_ATTRIBUTE] = MANIFOLD_FORMAT
            h5f.attrs[MANIFOLD_ATTRIBUTE] = self.manifold.to_json()
            # track_order: the points are listed in the order of their insertion (HDF5's default is by name, which
            # puts point_10 before point_2)
            h5f.create_group('points', track_order=True)
            h5f.create_group('gauge', track_order=True)

    def check(self, owner='ManifoldDatabase'):
        """
        Checks that the file exists and holds the manifold of this object
        (check_database_manifold); returns its format (1 or 2).

        :param owner:
            The name of the caller (for the error message).
        """

        assert_msg_critical(self.exists(), f'{owner}: the database {self.datafile} does not exist.')
        check_database_manifold(self.datafile, self.manifold, owner)

        return stored_format(self.datafile)

    @staticmethod
    def _checked_label(label, caller):
        """
        Returns the point label; raises unless it is letters, digits and '_'.
        """

        assert_msg_critical(
            isinstance(label, str) and _POINT_LABEL.match(label) is not None,
            f'ManifoldDatabase.{caller}: {label!r} is not a point label (letters, digits and _, e.g. point_12).')

        return label

    # ------------------------------------------------------------------
    # points
    # ------------------------------------------------------------------

    def point_labels(self, new_datapoint=None):
        """
        Returns the labels of the complete points: in the order of insertion
        for a manifold database; for a single-state database in the order of
        InterpolationDriver.read_labels (by name).

        :param new_datapoint:
            A function that returns an InterpolationDatapoint with the
            settings of the database. Needed for a single-state database
            only (its labels carry the bond-coordinate mode).
        """

        file_format = self.check('ManifoldDatabase.point_labels')

        with h5py.File(self.datafile, 'r') as h5f:
            if file_format == MANIFOLD_FORMAT:
                points = h5f['points']
                return [label for label in points if bool(points[label].attrs.get('complete', False))]

            assert_msg_critical(
                new_datapoint is not None,
                'ManifoldDatabase.point_labels: a single-state database needs new_datapoint (its labels carry '
                'the bond-coordinate mode).')
            # '<label>_rinv_dihedral_energy' -> '<label>'
            tail = new_datapoint()._full_point_label('') + '_energy'
            return [key[:-len(tail)] for key in h5f.keys() if key.endswith(tail)]

    def incomplete_points(self):
        """
        Returns the labels of the points whose writing was interrupted (a
        manifold database; none in a single-state database).
        """

        if self.check('ManifoldDatabase.incomplete_points') == SINGLE_STATE_FORMAT:
            return []
        with h5py.File(self.datafile, 'r') as h5f:
            points = h5f['points']
            return [label for label in points if not bool(points[label].attrs.get('complete', False))]

    def write_point(self, label, datapoints, point_type, quality=None, root_of_state=None, states_file=None,
                    couplings=None):
        """
        Writes a point. Every input is checked before the file is changed,
        and a failed write removes the point again.

        :param label:
            The label of the point, e.g. 'point_12'.
        :param datapoints:
            {state: InterpolationDatapoint}: the datapoints of the states at
            one geometry (the same Cartesian coordinates, bit for bit). A
            'manifold' point needs every state of the manifold.
        :param point_type:
            'state' or 'manifold'.
        :param quality:
            The QualityRecord of the QM calculation, or None.
        :param root_of_state:
            {state: root of the QM calculation}. Default: the roots of the
            quality record (empty without one).
        :param states_file:
            The file with the states of the QM calculation (for overlaps
            with later calculations), or None. Its path and the sha256 of
            its content are stored; the file itself is not copied.
        :param couplings:
            {(state a, state b): {'h': array (natoms, 3), 'tau': array
            (natoms, 3), 'gap': float, 'sign_reference': str}} for pairs of
            stored states; 'h' is required, the others are optional.
        """

        label = self._checked_label(label, 'write_point')
        assert_msg_critical(
            self.check('ManifoldDatabase.write_point') == MANIFOLD_FORMAT,
            f'ManifoldDatabase.write_point: {self.datafile} is a single-state database; it is read, not written, '
            'by this class.')

        assert_msg_critical(point_type in POINT_TYPES,
                            f'ManifoldDatabase.write_point: point_type must be one of {list(POINT_TYPES)} '
                            f'(got {point_type!r}).')
        assert_msg_critical(isinstance(datapoints, dict) and len(datapoints) > 0,
                            'ManifoldDatabase.write_point: datapoints must be a non-empty {state: datapoint}.')
        unknown = [state for state in datapoints if state not in self.manifold.states]
        assert_msg_critical(
            not unknown,
            f'ManifoldDatabase.write_point: the state(s) {unknown} are not in the manifold '
            f'{list(self.manifold.states)}.')
        states = [state for state in self.manifold.states if state in datapoints]
        if point_type == 'manifold':
            missing = [state for state in self.manifold.states if state not in datapoints]
            assert_msg_critical(
                not missing, f'ManifoldDatabase.write_point: a manifold point needs every state; {missing} missing.')

        # one geometry for all states (the datapoints of the states share the weights)
        coordinates = datapoints[states[0]].cartesian_coordinates
        assert_msg_critical(coordinates is not None,
                            'ManifoldDatabase.write_point: the datapoints have no Cartesian coordinates.')
        for state in states[1:]:
            other = datapoints[state].cartesian_coordinates
            assert_msg_critical(
                other is not None and np.array_equal(np.asarray(coordinates), np.asarray(other)),
                f'ManifoldDatabase.write_point: the datapoints of {states[0]} and {state} are not at the same '
                'geometry.')
        natoms = np.asarray(coordinates).shape[0]

        assert_msg_critical(quality is None or isinstance(quality, QualityRecord),
                            'ManifoldDatabase.write_point: quality must be a QualityRecord or None.')
        if root_of_state is None:
            root_of_state = {} if quality is None else dict(quality.roots)
        unknown = [state for state in root_of_state if state not in self.manifold.states]
        assert_msg_critical(not unknown,
                            f'ManifoldDatabase.write_point: root_of_state has the unknown state(s) {unknown}.')
        root_of_state = {state: (None if root is None else int(root)) for state, root in root_of_state.items()}

        states_file_hash = None
        if states_file is not None:
            states_file = os.fspath(states_file)
            assert_msg_critical(Path(states_file).is_file(),
                                f'ManifoldDatabase.write_point: the states file {states_file} does not exist.')
            states_file_hash = hashlib.sha256(Path(states_file).read_bytes()).hexdigest()

        coupling_data = []
        for pair, entry in (couplings or {}).items():
            assert_msg_critical(
                isinstance(pair, tuple) and len(pair) == 2 and all(state in datapoints for state in pair),
                f'ManifoldDatabase.write_point: the coupling {pair!r} is not a pair of stored states {states}.')
            pair_label = self.manifold.pair_label(*pair)
            assert_msg_critical(
                isinstance(entry, dict) and entry.get('h') is not None,
                f'ManifoldDatabase.write_point: the coupling {pair_label} needs the coupling vector h.')
            unknown = sorted(set(entry) - {'h', 'tau', 'gap', 'sign_reference'})
            assert_msg_critical(not unknown,
                                f'ManifoldDatabase.write_point: unknown entries {unknown} in the coupling '
                                f'{pair_label}.')
            arrays = {}
            for name in ('h', 'tau'):
                if entry.get(name) is not None:
                    arrays[name] = np.array(entry[name], dtype=float)
                    assert_msg_critical(
                        arrays[name].shape == (natoms, 3),
                        f'ManifoldDatabase.write_point: {name} of the coupling {pair_label} has the shape '
                        f'{arrays[name].shape}, not ({natoms}, 3).')
            # the pair is stored in the order of the manifold; a pair given as (b, a) has the opposite sign of the
            # antisymmetric tau, so it is refused instead of being reordered silently
            assert_msg_critical(
                self.manifold.index(pair[0]) < self.manifold.index(pair[1]),
                f'ManifoldDatabase.write_point: give the coupling {pair_label} as the pair '
                f'({pair[1]!r}, {pair[0]!r}), in the order of the manifold.')
            coupling_data.append((pair_label, arrays, entry.get('gap'), entry.get('sign_reference')))

        point_group = f'points/{label}'

        with h5py.File(self.datafile, 'a') as h5f:
            assert_msg_critical(point_group not in h5f,
                                f'ManifoldDatabase.write_point: the point {label} exists already in {self.datafile}.')
            group = h5f.create_group(point_group)
            group.attrs['point_type'] = point_type
            group.attrs['root_of_state'] = json.dumps(root_of_state, sort_keys=True)
            if quality is not None:
                group.attrs['quality'] = quality.to_json()
            if states_file is not None:
                group.attrs['states_file'] = states_file
                group.attrs['states_file_sha256'] = states_file_hash
            group.create_group('states')

        try:
            # the datapoints, by their own writer (it opens the file itself)
            for state in states:
                datapoints[state].write_hdf5(self.datafile, label, group=f'{point_group}/states/{state}')

            with h5py.File(self.datafile, 'a') as h5f:
                group = h5f[point_group]
                if coupling_data:
                    couplings_group = group.create_group('couplings')
                    for pair_label, arrays, gap, sign_reference in coupling_data:
                        pair_group = couplings_group.create_group(pair_label)
                        for name, array in arrays.items():
                            pair_group.create_dataset(name, data=array)
                        if gap is not None:
                            pair_group.create_dataset('gap', data=np.float64(gap))
                        if sign_reference is not None:
                            pair_group.attrs['sign_reference'] = str(sign_reference)
                group.attrs['complete'] = True

        except BaseException:
            # remove what was written of this point, so that the database stays readable, then re-raise
            with h5py.File(self.datafile, 'a') as h5f:
                if point_group in h5f:
                    del h5f[point_group]
            raise

    def read_point(self, label, new_datapoint):
        """
        Reads a point.

        :param label:
            The label of the point.
        :param new_datapoint:
            A function that returns a new InterpolationDatapoint with the
            settings of the database (z-matrix, bond-coordinate mode, ...);
            it is called once per stored state.

        :return:
            The ManifoldPoint. A point of a single-state database is a
            'state' point of S0.
        """

        label = self._checked_label(label, 'read_point')
        file_format = self.check('ManifoldDatabase.read_point')

        if file_format == SINGLE_STATE_FORMAT:
            point = ManifoldPoint(label, 'state')
            datapoint = new_datapoint()
            datapoint.read_hdf5(self.datafile, label)
            point.datapoints[self.manifold.states[0]] = datapoint
            return point

        point_group = f'points/{label}'
        with h5py.File(self.datafile, 'r') as h5f:
            assert_msg_critical(point_group in h5f,
                                f'ManifoldDatabase.read_point: the point {label} is not in {self.datafile}.')
            group = h5f[point_group]
            assert_msg_critical(
                bool(group.attrs.get('complete', False)),
                f'ManifoldDatabase.read_point: the point {label} of {self.datafile} is incomplete (its writing '
                'was interrupted). Remove it with remove_point.')

            point = ManifoldPoint(label, _text(group.attrs['point_type']))
            point.root_of_state = json.loads(_text(group.attrs['root_of_state']))
            if 'quality' in group.attrs:
                point.quality = QualityRecord.from_json(group.attrs['quality'])
            if 'states_file' in group.attrs:
                point.states_file = _text(group.attrs['states_file'])
                point.states_file_sha256 = _text(group.attrs['states_file_sha256'])

            stored_states = list(group['states'])
            unknown = [state for state in stored_states if state not in self.manifold.states]
            assert_msg_critical(
                not unknown,
                f'ManifoldDatabase.read_point: the point {label} holds the state(s) {unknown}, which are not in '
                f'the manifold {list(self.manifold.states)}.')
            states = [state for state in self.manifold.states if state in stored_states]

            if 'couplings' in group:
                for pair_label, pair_group in group['couplings'].items():
                    state_a, state_b = pair_label.split('-')
                    point.couplings[(state_a, state_b)] = {
                        'h': np.array(pair_group['h']) if 'h' in pair_group else None,
                        'tau': np.array(pair_group['tau']) if 'tau' in pair_group else None,
                        'gap': float(np.array(pair_group['gap'])) if 'gap' in pair_group else None,
                        'sign_reference': (_text(pair_group.attrs['sign_reference'])
                                           if 'sign_reference' in pair_group.attrs else None),
                    }

        for state in states:
            datapoint = new_datapoint()
            datapoint.read_hdf5(self.datafile, label, group=f'{point_group}/states/{state}')
            point.datapoints[state] = datapoint

        # the states of a point share one geometry
        coordinates = np.asarray(point.datapoints[states[0]].cartesian_coordinates)
        for state in states[1:]:
            assert_msg_critical(
                np.array_equal(coordinates, np.asarray(point.datapoints[state].cartesian_coordinates)),
                f'ManifoldDatabase.read_point: the states {states[0]} and {state} of the point {label} are stored '
                'at different geometries.')

        return point

    def remove_point(self, label):
        """
        Removes a point (complete or not) and the gauge entries that name
        it, from a manifold database.

        :param label:
            The label of the point.
        """

        label = self._checked_label(label, 'remove_point')
        assert_msg_critical(
            self.check('ManifoldDatabase.remove_point') == MANIFOLD_FORMAT,
            f'ManifoldDatabase.remove_point: {self.datafile} is a single-state database; use '
            'InterpolationDatapoint.remove_point_from_hdf5.')

        with h5py.File(self.datafile, 'a') as h5f:
            assert_msg_critical(f'points/{label}' in h5f,
                                f'ManifoldDatabase.remove_point: the point {label} is not in {self.datafile}.')
            del h5f[f'points/{label}']
            for name in list(h5f['gauge']):
                if label in name.split('--'):
                    del h5f['gauge'][name]

    # ------------------------------------------------------------------
    # gauge: the transformations between the states of two points
    # ------------------------------------------------------------------

    def write_gauge(self, label_i, label_j, transformation, overlap, alignment=None):
        """
        Stores the transformation between the states of the points i and j.
        An entry for the pair (in either order) is refused: one pair has one
        transformation.

        :param label_i:
            The label of the point i (the rows).
        :param label_j:
            The label of the point j (the columns).
        :param transformation:
            U_ij, (K, K) for the K states of the manifold: the orthogonal
            matrix nearest to the overlap matrix.
        :param overlap:
            The raw overlap matrix O[a, b] = <state a at i|state b at j>,
            (K, K).
        :param alignment:
            How the two geometries were aligned for the overlap (a
            dictionary of JSON types, as the QM program reports it), or
            None.
        """

        label_i = self._checked_label(label_i, 'write_gauge')
        label_j = self._checked_label(label_j, 'write_gauge')
        assert_msg_critical(label_i != label_j, 'ManifoldDatabase.write_gauge: a gauge entry needs two points.')
        assert_msg_critical(
            self.check('ManifoldDatabase.write_gauge') == MANIFOLD_FORMAT,
            f'ManifoldDatabase.write_gauge: {self.datafile} is a single-state database.')

        nstates = self.manifold.number_of_states
        transformation = np.array(transformation, dtype=float)
        overlap = np.array(overlap, dtype=float)
        for name, matrix in (('transformation', transformation), ('overlap', overlap)):
            assert_msg_critical(
                matrix.shape == (nstates, nstates),
                f'ManifoldDatabase.write_gauge: {name} has the shape {matrix.shape}, not ({nstates}, {nstates}).')

        with h5py.File(self.datafile, 'a') as h5f:
            for label in (label_i, label_j):
                assert_msg_critical(f'points/{label}' in h5f,
                                    f'ManifoldDatabase.write_gauge: the point {label} is not in {self.datafile}.')
            gauge = h5f['gauge']
            assert_msg_critical(
                f'{label_i}--{label_j}' not in gauge and f'{label_j}--{label_i}' not in gauge,
                f'ManifoldDatabase.write_gauge: the points {label_i} and {label_j} have a gauge entry already.')
            group = gauge.create_group(f'{label_i}--{label_j}')
            group.create_dataset('U', data=transformation)
            group.create_dataset('overlap', data=overlap)
            if alignment is not None:
                group.attrs['alignment'] = json.dumps(alignment, sort_keys=True)

    def gauge_pairs(self):
        """
        Returns the stored pairs (label i, label j), in the order of their
        insertion.
        """

        if self.check('ManifoldDatabase.gauge_pairs') == SINGLE_STATE_FORMAT:
            return []
        with h5py.File(self.datafile, 'r') as h5f:
            return [tuple(name.split('--')) for name in h5f['gauge']]

    def read_gauge(self, label_i, label_j):
        """
        Returns the gauge entry of the points i and j as a dictionary with
        'U', 'overlap' and 'alignment', or None if there is none. An entry
        that was stored as (j, i) is returned transposed: U_ij is the
        transpose of U_ji, and so is the overlap matrix of real states.

        :param label_i:
            The label of the point i (the rows).
        :param label_j:
            The label of the point j (the columns).
        """

        label_i = self._checked_label(label_i, 'read_gauge')
        label_j = self._checked_label(label_j, 'read_gauge')
        if self.check('ManifoldDatabase.read_gauge') == SINGLE_STATE_FORMAT:
            return None

        with h5py.File(self.datafile, 'r') as h5f:
            gauge = h5f['gauge']
            for name, transposed in ((f'{label_i}--{label_j}', False), (f'{label_j}--{label_i}', True)):
                if name not in gauge:
                    continue
                group = gauge[name]
                transformation = np.array(group['U'])
                overlap = np.array(group['overlap'])
                alignment = json.loads(_text(group.attrs['alignment'])) if 'alignment' in group.attrs else None
                return {
                    'U': transformation.T.copy() if transposed else transformation,
                    'overlap': overlap.T.copy() if transposed else overlap,
                    'alignment': alignment,
                    'stored_as': tuple(name.split('--')),
                }

        return None


def _text(value):
    """
    Returns an HDF5 string attribute as str.
    """

    return value.decode('utf-8') if isinstance(value, bytes) else str(value)
