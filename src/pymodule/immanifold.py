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
Electronic manifolds of the MSI code.

A ground-state MSI database describes one potential-energy surface. An
excited-state database describes several electronic states of one method at
the same geometries: an electronic manifold. This module holds what the MSI
code needs to talk about one, independent of the QM program:

- ElectronicManifold: which states, of which method, in which representation.
- ManifoldResult: what one QM calculation returned for the states (energies,
  gradients, Hessians, couplings, overlaps with a reference, quality record).
- ManifoldDriver: the interface of a QM driver that computes a manifold.
  (SingleStateManifoldDriver in imqmengine.py gives today's driver triples
  of xTB, SCF and cusp that interface for their one state.)
- QualityRecord: the diagnostics of a QM calculation that are stored with a
  datapoint.
- StateTracker: assigns the roots of a calculation to the physical states of
  a reference from their overlap matrix.
- QualityGate: applies the user's rules to a quality record before a point
  is inserted.

Nothing in this module is used by a ground-state run of
IMForceFieldGenerator, IMDatabasePointCollecter or OpenMMIMDynamics.

No limit has a default. Every limit of the tracker (when an overlap is
'low') and every rule of the gate is given by the user; without limits the
tracker only reports numbers, and the gate refuses to stand in front of an
excited-state construction without rules (QualityGate.require_rules).

Units: energies in Hartree, gradients in Hartree/bohr, Hessians in
Hartree/bohr^2, as everywhere in the MSI code. Rules of the gate that are
given in another unit carry it in their name (min_gap_21_ev).
"""

import json
import re

import numpy as np

from .veloxchemlib import hartree_in_ev
from .errorhandler import assert_msg_critical

# the two representations of a manifold: 'adiabatic' states are the eigenstates of the electronic Hamiltonian at
# every geometry (what a QM program returns); 'diabatic' states are smooth combinations of them (phase 3)
REPRESENTATIONS = ('adiabatic', 'diabatic')

# a state label is a letter for the spin and a number in the energy order of that spin: S0, S1, T1, ...; it becomes
# an HDF5 group name and a part of the pair label 'S0-S1', so it holds neither '/' nor '-'
_STATE_LABEL = re.compile(r'^[A-Za-z][A-Za-z0-9]*$')

# <S^2> of a pure spin state, by the first letter of the state label (QualityGate rule max_s_squared_deviation)
_PURE_S_SQUARED = {'S': 0.0, 'D': 0.75, 'T': 2.0, 'Q': 3.75}


def check_state_labels(states, owner):
    """
    Returns states as a tuple of str; raises unless it is a non-empty list of
    different valid state labels.
    """

    assert_msg_critical(
        isinstance(states, (list, tuple)) and len(states) > 0,
        f'{owner}: states must be a non-empty list of state labels such as [\'S0\', \'S1\'] (got {states!r}).')
    for state in states:
        assert_msg_critical(
            isinstance(state, str) and _STATE_LABEL.match(state) is not None,
            f'{owner}: {state!r} is not a state label (a letter, then letters or digits, such as S0, S1, T1).')
    assert_msg_critical(len(set(states)) == len(states), f'{owner}: the state labels {list(states)} are not unique.')

    return tuple(states)


class ElectronicManifold:
    """
    The electronic states that a database, a QM calculation or a run
    describes.

    Instance variables
        - states: The physical state labels, e.g. ('S0', 'S1'). Their order
          is the order of every state axis (energies, payloads, the rows and
          columns of a diabatic matrix).
        - method_label: The label of the electronic-structure method (as the
          driver gives it, without the target state), or None if it is not
          known (a legacy database).
        - representation: 'adiabatic' (default) or 'diabatic'.
        - active_state: The state the dynamics follows, or None. It is a
          property of a run, not of the data: same_data_as ignores it.
    """

    def __init__(self, states, method_label=None, representation='adiabatic', active_state=None):
        """
        Initializes the manifold and checks its entries.
        """

        self.states = check_state_labels(states, 'ElectronicManifold')

        assert_msg_critical(
            method_label is None or (isinstance(method_label, str) and method_label != ''),
            f'ElectronicManifold: method_label must be a non-empty str or None (got {method_label!r}).')
        self.method_label = method_label

        assert_msg_critical(
            representation in REPRESENTATIONS,
            f'ElectronicManifold: representation must be one of {list(REPRESENTATIONS)} (got {representation!r}).')
        self.representation = representation

        assert_msg_critical(
            active_state is None or active_state in self.states,
            f'ElectronicManifold: the active state {active_state!r} is not one of the states {list(self.states)}.')
        self.active_state = active_state

    @classmethod
    def ground_state(cls, method_label=None):
        """
        Returns the one-state manifold ('S0',) of a ground-state database:
        what every database written before the manifold layout holds.

        :param method_label:
            The label of the method, or None.
        """

        return cls(('S0', ), method_label=method_label)

    @property
    def number_of_states(self):
        """
        The number of states.
        """

        return len(self.states)

    def is_ground_state_only(self):
        """
        Returns True for the manifold of a ground-state database: the single
        adiabatic state 'S0'.
        """

        return self.states == ('S0', ) and self.representation == 'adiabatic'

    def index(self, state):
        """
        Returns the position of a state on the state axis.

        :param state:
            The state label.
        """

        assert_msg_critical(state in self.states,
                            f'ElectronicManifold: {state!r} is not one of the states {list(self.states)}.')

        return self.states.index(state)

    def pairs(self):
        """
        Returns all pairs of states (a, b) with a before b on the state axis.
        """

        return [(a, b) for i, a in enumerate(self.states) for b in self.states[i + 1:]]

    def pair_label(self, state_a, state_b):
        """
        Returns the label of a pair of states, 'S0-S1', with the states in
        the order of the state axis (so that (a, b) and (b, a) give the same
        label).

        :param state_a:
            A state label.
        :param state_b:
            Another state label.
        """

        index_a, index_b = self.index(state_a), self.index(state_b)
        assert_msg_critical(index_a != index_b, f'ElectronicManifold: a pair needs two states (got {state_a} twice).')
        first, second = (state_a, state_b) if index_a < index_b else (state_b, state_a)

        return f'{first}-{second}'

    def same_data_as(self, other):
        """
        Returns True if other describes the same data: the same states in the
        same order, the same method and the same representation. The active
        state is not compared.

        :param other:
            Another ElectronicManifold.
        """

        return (isinstance(other, ElectronicManifold) and self.states == other.states and
                self.method_label == other.method_label and self.representation == other.representation)

    def __eq__(self, other):

        return self.same_data_as(other) and self.active_state == other.active_state

    def __hash__(self):

        return hash((self.states, self.method_label, self.representation, self.active_state))

    def __repr__(self):

        return (f'ElectronicManifold(states={list(self.states)}, method_label={self.method_label!r}, '
                f'representation={self.representation!r}, active_state={self.active_state!r})')

    def describe(self):
        """
        Returns a one-line description for messages.
        """

        text = f"the {self.representation} states {', '.join(self.states)}"
        text += ' of an unnamed method' if self.method_label is None else f' of {self.method_label}'

        return text

    def to_dict(self):
        """
        Returns the manifold as a dictionary of JSON types.
        """

        return {
            'states': list(self.states),
            'method_label': self.method_label,
            'representation': self.representation,
            'active_state': self.active_state,
        }

    @classmethod
    def from_dict(cls, data):
        """
        Builds a manifold from the dictionary of to_dict. Unknown keys are
        refused: they would be lost silently.

        :param data:
            The dictionary.
        """

        assert_msg_critical(isinstance(data, dict), 'ElectronicManifold: the stored manifold is not a dictionary.')
        known = ('states', 'method_label', 'representation', 'active_state')
        unknown = sorted(set(data) - set(known))
        assert_msg_critical(not unknown, f'ElectronicManifold: unknown entries {unknown} in the stored manifold.')
        assert_msg_critical('states' in data, 'ElectronicManifold: the stored manifold has no states.')

        return cls(data['states'],
                   method_label=data.get('method_label'),
                   representation=data.get('representation', 'adiabatic'),
                   active_state=data.get('active_state'))

    def to_json(self):
        """
        Returns the manifold as a JSON string (sorted keys: equal manifolds
        give equal strings).
        """

        return json.dumps(self.to_dict(), sort_keys=True)

    @classmethod
    def from_json(cls, text):
        """
        Builds a manifold from the string of to_json.

        :param text:
            The JSON string (str or bytes).
        """

        if isinstance(text, bytes):
            text = text.decode('utf-8')

        return cls.from_dict(json.loads(text))


class QualityRecord:
    """
    The diagnostics of one QM calculation of a manifold, stored with the
    datapoint that was built from it. The record is engine neutral: a value
    that the calculation did not give stays None (or empty).

    The list of fields is fixed (FIELDS) because the records are stored in
    databases; a reader refuses fields it does not know. Add a field only
    with a new VERSION.

    Fields
        - states: The states of the record.
        - roots: {state: root}, the root of the calculation assigned to each
          state, counted from 0 in the energy order of the state's spin.
        - root_energies: {spin: [energies]}, all roots the calculation
          solved (Hartree), by spin ('singlet', 'triplet').
        - gap_10, gap_21: The energy differences of the singlet roots 1 - 0
          and 2 - 1 (Hartree), or None if they were not solved.
        - s_squared: {state: <S^2>}.
        - triplet_gap_12: The energy difference of the triplet roots T2 - T1
          (Hartree), or None if no two triplets were solved.
        - stability_eigenvalue: The lowest eigenvalue of the orbital Hessian
          of the reference (Hartree), or None if no stability analysis ran.
        - guess_source: Where the SCF started ('guess': the program's own
          guess; 'orbitals': stored orbitals), or None.
        - orbital_displacement: The largest atomic displacement between this
          geometry and the geometry of the stored orbitals after alignment
          (bohr), or None.
        - retries: How many times the calculation was repeated.
        - converged: {'scf': ..., 'response': ..., 'z_vector': ...}, each
          True, False or None (not run or not reported).
        - assignment_overlaps: {state: overlap}, the signed overlap of the
          assigned root with the state of the reference.
        - runner_up_overlaps: {state: |overlap|}, the largest overlap of the
          reference state with another root.
        - captured_norms: {state: sum over roots of overlap^2}, how much of
          the reference state lies in the space of the solved roots.
        - reference_identity: Overlap of the reference determinants of the
          two calculations: {'open_shell_singular': [...],
          'doubly_occupied_min_singular': ..., 'reference_determinant': ...}
          (cusp, state_overlaps.orbitals), or {}.
        - reference_point: The label of the reference of the assignment (a
          datapoint label or a states file), or None.
        - flags: The flags of the StateTracker.
    """

    VERSION = 1

    FIELDS = ('states', 'roots', 'root_energies', 'gap_10', 'gap_21', 's_squared', 'triplet_gap_12',
              'stability_eigenvalue', 'guess_source', 'orbital_displacement', 'retries', 'converged',
              'assignment_overlaps', 'runner_up_overlaps', 'captured_norms', 'reference_identity', 'reference_point',
              'flags')

    CONVERGENCE_KEYS = ('scf', 'response', 'z_vector')

    def __init__(self, states=()):
        """
        Initializes an empty record.

        :param states:
            The states of the record.
        """

        self.states = list(states)
        self.roots = {}
        self.root_energies = {}
        self.gap_10 = None
        self.gap_21 = None
        self.s_squared = {}
        self.triplet_gap_12 = None
        self.stability_eigenvalue = None
        self.guess_source = None
        self.orbital_displacement = None
        self.retries = 0
        self.converged = {key: None for key in self.CONVERGENCE_KEYS}
        self.assignment_overlaps = {}
        self.runner_up_overlaps = {}
        self.captured_norms = {}
        self.reference_identity = {}
        self.reference_point = None
        self.flags = []

    def set_root_energies(self, root_energies):
        """
        Sets the energies of all solved roots and the gaps that follow from
        them (gap_10, gap_21 from the singlets, triplet_gap_12 from the
        triplets), so that the stored gaps always belong to the stored
        energies.

        :param root_energies:
            {spin: energies in Hartree, in the energy order of the spin}.
        """

        self.root_energies = {str(spin): [float(x) for x in energies] for spin, energies in root_energies.items()}
        singlets = self.root_energies.get('singlet', [])
        triplets = self.root_energies.get('triplet', [])
        self.gap_10 = singlets[1] - singlets[0] if len(singlets) > 1 else None
        self.gap_21 = singlets[2] - singlets[1] if len(singlets) > 2 else None
        self.triplet_gap_12 = triplets[1] - triplets[0] if len(triplets) > 1 else None

    def to_dict(self):
        """
        Returns the record as a dictionary of JSON types, with its version.
        """

        data = {'version': self.VERSION}
        for field in self.FIELDS:
            data[field] = _json_value(getattr(self, field))

        return data

    @classmethod
    def from_dict(cls, data):
        """
        Builds a record from the dictionary of to_dict; refuses another
        version, unknown fields and missing fields.

        :param data:
            The dictionary.
        """

        assert_msg_critical(isinstance(data, dict), 'QualityRecord: the stored record is not a dictionary.')
        assert_msg_critical(
            data.get('version') == cls.VERSION,
            f'QualityRecord: the stored record has version {data.get("version")!r}; this code reads version '
            f'{cls.VERSION}.')
        unknown = sorted(set(data) - set(cls.FIELDS) - {'version'})
        missing = [field for field in cls.FIELDS if field not in data]
        assert_msg_critical(not unknown and not missing,
                            f'QualityRecord: the stored record has unknown fields {unknown} and misses {missing}.')

        record = cls()
        for field in cls.FIELDS:
            setattr(record, field, data[field])

        return record

    def to_json(self):
        """
        Returns the record as a JSON string.
        """

        return json.dumps(self.to_dict(), sort_keys=True)

    @classmethod
    def from_json(cls, text):
        """
        Builds a record from the string of to_json.

        :param text:
            The JSON string (str or bytes).
        """

        if isinstance(text, bytes):
            text = text.decode('utf-8')

        return cls.from_dict(json.loads(text))

    def __eq__(self, other):

        return isinstance(other, QualityRecord) and self.to_dict() == other.to_dict()

    def __repr__(self):

        return f'QualityRecord({self.to_dict()})'


def _json_value(value):
    """
    Returns value with numpy scalars and arrays, tuples and non-str keys
    replaced by JSON types (float, int, bool, str, list, dict, None).
    """

    if isinstance(value, dict):
        return {str(key): _json_value(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_value(item) for item in value]
    if isinstance(value, np.ndarray):
        return _json_value(value.tolist())
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    assert_msg_critical(value is None or isinstance(value, (bool, int, float, str)),
                        f'QualityRecord: a value of type {type(value).__name__} cannot be stored.')

    return value


class ManifoldResult:
    """
    What one QM calculation returned for the states of a manifold.

    Instance variables
        - states: The states the calculation was asked for.
        - energies: {state: energy} (Hartree).
        - gradients: {state: array (natoms, 3)} (Hartree/bohr) for the states
          with a gradient.
        - hessians: {state: array (3 natoms, 3 natoms)} (Hartree/bohr^2) for
          the states with a Hessian.
        - couplings: {(state a, state b): {'h': array (natoms, 3), 'tau':
          array (natoms, 3), 'gap': float}} for the pairs with a coupling: h
          is the interstate coupling vector (Hartree/bohr), tau = h / gap the
          derivative coupling (1/bohr), gap = E_b - E_a (Hartree). Their sign
          is that of the calculation's own state phases; signs gives the
          phases relative to the reference.
        - overlaps: The StateOverlaps with the reference, or None.
        - tracking: The TrackingResult of the assignment, or None.
        - quality: The QualityRecord, or None.
        - states_file: The file with the states of this calculation (for
          later overlaps), or None.
        - raw: Results of the QM program that belong to no state (e.g. the
          SCF results of VeloxChem's SCF driver). Not stored.
    """

    def __init__(self, states):
        """
        Initializes an empty result for the given states.
        """

        self.states = check_state_labels(states, 'ManifoldResult')
        self.energies = {}
        self.gradients = {}
        self.hessians = {}
        self.couplings = {}
        self.overlaps = None
        self.tracking = None
        self.quality = None
        self.states_file = None
        self.raw = {}

    def _stacked(self, values, states, what):
        """
        Returns the values of the states stacked along a leading state axis.
        """

        states = self.states if states is None else tuple(states)
        missing = [state for state in states if state not in values]
        assert_msg_critical(not missing, f'ManifoldResult: no {what} for the state(s) {missing}.')

        return np.array([values[state] for state in states])

    def stacked_energies(self, states=None):
        """
        Returns the energies with the state axis of the MSI code, shape (K,).

        :param states:
            The states, in the order of the axis (default: all).
        """

        return self._stacked(self.energies, states, 'energy')

    def stacked_gradients(self, states=None):
        """
        Returns the gradients with a leading state axis, (K, natoms, 3).

        :param states:
            The states, in the order of the axis (default: all).
        """

        return self._stacked(self.gradients, states, 'gradient')

    def stacked_hessians(self, states=None):
        """
        Returns the Hessians with a leading state axis,
        (K, 3 natoms, 3 natoms).

        :param states:
            The states, in the order of the axis (default: all).
        """

        return self._stacked(self.hessians, states, 'Hessian')


class StateOverlaps:
    """
    The overlaps of the roots of a calculation with the states of a
    reference calculation at another geometry, for one spin.

    Instance variables
        - reference: The label of the reference (a datapoint label or a
          states file).
        - reference_states: The labels of the rows: the physical states of
          the reference.
        - roots: The labels of the columns: the roots of this calculation in
          its own energy order (as the QM program names them).
        - matrix: O[i, j] = <reference state i | root j>, signed.
        - reference_identity: The overlap of the two reference determinants
          (see QualityRecord), or {}.
    """

    def __init__(self, reference, reference_states, roots, matrix, reference_identity=None):
        """
        Initializes the overlaps and checks the shape of the matrix.
        """

        self.reference = reference
        self.reference_states = check_state_labels(reference_states, 'StateOverlaps')
        self.roots = tuple(roots)
        self.matrix = np.array(matrix, dtype=float)
        assert_msg_critical(
            self.matrix.ndim == 2 and self.matrix.shape == (len(self.reference_states), len(self.roots)),
            f'StateOverlaps: the matrix has the shape {self.matrix.shape}, not '
            f'({len(self.reference_states)} reference states, {len(self.roots)} roots).')
        self.reference_identity = dict(reference_identity or {})


class StateAssignment:
    """
    The root assigned to one physical state by the StateTracker.

    Instance variables
        - state: The physical state (a row of the overlap matrix).
        - root: The assigned root (a column), or None if no root was left.
        - overlap: The signed overlap of the root with the reference state
          (None without a root).
        - sign: +1.0 or -1.0, the phase of the root relative to the reference
          state (the sign of overlap; +1.0 for an overlap of exactly zero).
        - runner_up: The largest |overlap| of the reference state with
          another root (0.0 if there is none).
        - runner_up_root: That root, or None.
        - captured_norm: The sum of overlap^2 over all roots.
        - flags: The flags of this state (see StateTracker).
    """

    def __init__(self, state):

        self.state = state
        self.root = None
        self.overlap = None
        self.sign = 1.0
        self.runner_up = 0.0
        self.runner_up_root = None
        self.captured_norm = 0.0
        self.flags = []

    @property
    def abs_overlap(self):
        """
        |overlap| of the assigned root, or None without a root.
        """

        return None if self.overlap is None else abs(self.overlap)


class TrackingResult:
    """
    The assignment of the roots of a calculation to physical states.

    Instance variables
        - states: The physical states, in the order of the rows.
        - assignments: {state: StateAssignment}.
        - total: The sum of overlap^2 over the assigned pairs (what the
          assignment maximises).
        - run_flags: Flags of the calculation as a whole ('reference_jump').
    """

    def __init__(self, states):

        self.states = tuple(states)
        self.assignments = {state: StateAssignment(state) for state in self.states}
        self.total = 0.0
        self.run_flags = []

    def roots(self):
        """
        Returns {state: assigned root} (None where no root was left).
        """

        return {state: self.assignments[state].root for state in self.states}

    def signs(self):
        """
        Returns {state: +1.0 or -1.0}, the phases of the assigned roots
        relative to the reference states.
        """

        return {state: self.assignments[state].sign for state in self.states}

    def coupling_sign(self, state_a, state_b):
        """
        Returns the factor that brings a coupling vector between the roots of
        two states to the phases of the reference: sign(a) * sign(b).

        :param state_a:
            A state.
        :param state_b:
            Another state.
        """

        return self.assignments[state_a].sign * self.assignments[state_b].sign

    def flags(self):
        """
        Returns all flags as a list of str: 'S1: root_flip' for the flag of a
        state, 'reference_jump' for a flag of the calculation.
        """

        flags = [f'{state}: {flag}' for state in self.states for flag in self.assignments[state].flags]

        return flags + list(self.run_flags)

    def is_flagged(self):
        """
        Returns True if any flag was raised.
        """

        return len(self.flags()) > 0

    def fill(self, record, reference_point=None):
        """
        Writes the assignment into a quality record (roots, overlaps,
        runner-up overlaps, captured norms, flags, reference point).

        :param record:
            The QualityRecord.
        :param reference_point:
            The label of the reference of the assignment.
        """

        record.states = list(self.states)
        record.roots = self.roots()
        record.assignment_overlaps = {state: self.assignments[state].overlap for state in self.states}
        record.runner_up_overlaps = {state: self.assignments[state].runner_up for state in self.states}
        record.captured_norms = {state: self.assignments[state].captured_norm for state in self.states}
        record.flags = self.flags()
        record.reference_point = reference_point


class StateTracker:
    """
    Assigns the roots of a calculation to the physical states of a reference
    calculation from the overlap matrix O[i, j] = <reference state i|root j>.

    The assignment is the one-to-one choice of a root for every state that
    maximises the sum of O^2 over the chosen pairs (the linear assignment
    problem, scipy.optimize.linear_sum_assignment). It is not the largest
    element of each row: two states can not get the same root.

    Flags of a state
        - 'missing': no root was left for the state (fewer roots than
          states). Needs no limit.
        - 'root_flip': the assigned root is not the expected one (by default
          the root with the state's position in the reference: the energy
          order changed). Needs no limit; a flip is information, not an
          error.
        - 'low_overlap': |O| of the assigned root is below min_overlap.
        - 'low_norm': the captured norm (sum over roots of O^2) is below
          min_captured_norm: the state has left the space of the solved
          roots.
        - 'ambiguous': |O|^2 of the assigned root exceeds the runner-up's
          |O|^2 by less than min_margin: two roots share the state (a
          near-degenerate pair).
    Flag of the calculation
        - 'reference_jump': the smallest singular value of the open-shell
          block of the overlap of the two reference determinants is below
          min_open_shell_overlap: the reference of the calculation is not
          the reference of the reference point.

    The four limits have no default value. A limit that is None raises no
    flag; the numbers are reported in any case.

    Instance variables
        - min_overlap, min_captured_norm, min_margin, min_open_shell_overlap:
          The user's limits, or None.
    """

    def __init__(self, min_overlap=None, min_captured_norm=None, min_margin=None, min_open_shell_overlap=None):
        """
        Initializes the tracker with the user's limits.
        """

        for name, value in (('min_overlap', min_overlap), ('min_captured_norm', min_captured_norm),
                            ('min_margin', min_margin), ('min_open_shell_overlap', min_open_shell_overlap)):
            assert_msg_critical(
                value is None or (isinstance(value, (int, float)) and not isinstance(value, bool) and value >= 0.0),
                f'StateTracker: {name} must be a non-negative number or None (got {value!r}).')

        self.min_overlap = min_overlap
        self.min_captured_norm = min_captured_norm
        self.min_margin = min_margin
        self.min_open_shell_overlap = min_open_shell_overlap

    def assign(self, overlap, states, expected_roots=None, reference_identity=None):
        """
        Assigns roots to states.

        :param overlap:
            The overlap matrix, shape (states, roots), or a StateOverlaps
            (then states defaults to its reference states and
            reference_identity to its own).
        :param states:
            The physical states of the rows (None with a StateOverlaps).
        :param expected_roots:
            {state: root} that each state is expected at (the roots of the
            reference point). Default: the position of the state among the
            rows.
        :param reference_identity:
            The overlap of the reference determinants (see QualityRecord),
            for the 'reference_jump' flag.

        :return:
            The TrackingResult.
        """

        if isinstance(overlap, StateOverlaps):
            states = overlap.reference_states if states is None else states
            reference_identity = overlap.reference_identity if reference_identity is None else reference_identity
            overlap = overlap.matrix

        states = check_state_labels(states, 'StateTracker')
        matrix = np.array(overlap, dtype=float)
        assert_msg_critical(
            matrix.ndim == 2 and matrix.shape[0] == len(states),
            f'StateTracker: the overlap matrix has the shape {matrix.shape}; it needs one row per state '
            f'({len(states)}) and one column per root.')
        assert_msg_critical(bool(np.all(np.isfinite(matrix))), 'StateTracker: the overlap matrix is not finite.')

        if expected_roots is None:
            expected_roots = {state: index for index, state in enumerate(states)}
        missing = [state for state in states if state not in expected_roots]
        assert_msg_critical(not missing, f'StateTracker: expected_roots has no entry for the state(s) {missing}.')

        result = TrackingResult(states)
        squares = matrix**2

        # the one-to-one assignment with the largest sum of O^2; with fewer roots than states the states that are left
        # over get no root
        assigned = {}
        if matrix.shape[1] > 0:
            # imported here, as elsewhere in the MSI code: scipy is needed only where it is used
            from scipy.optimize import linear_sum_assignment
            rows, columns = linear_sum_assignment(squares, maximize=True)
            assigned = {int(row): int(column) for row, column in zip(rows, columns)}
            result.total = float(squares[rows, columns].sum())

        for row, state in enumerate(states):
            assignment = result.assignments[state]
            assignment.captured_norm = float(squares[row].sum())
            root = assigned.get(row)

            if root is None:
                assignment.flags.append('missing')
                # the runner-up of a state without a root is its largest overlap with any root
                if matrix.shape[1] > 0:
                    other = int(np.argmax(squares[row]))
                    assignment.runner_up = float(abs(matrix[row, other]))
                    assignment.runner_up_root = other
                continue

            assignment.root = root
            assignment.overlap = float(matrix[row, root])
            assignment.sign = -1.0 if assignment.overlap < 0.0 else 1.0

            others = [column for column in range(matrix.shape[1]) if column != root]
            if others:
                other = others[int(np.argmax(squares[row, others]))]
                assignment.runner_up = float(abs(matrix[row, other]))
                assignment.runner_up_root = other

            if root != expected_roots[state]:
                assignment.flags.append('root_flip')
            if self.min_overlap is not None and abs(assignment.overlap) < self.min_overlap:
                assignment.flags.append('low_overlap')
            if self.min_captured_norm is not None and assignment.captured_norm < self.min_captured_norm:
                assignment.flags.append('low_norm')
            if self.min_margin is not None and assignment.overlap**2 - assignment.runner_up**2 < self.min_margin:
                assignment.flags.append('ambiguous')

        if self.min_open_shell_overlap is not None and reference_identity:
            singular = reference_identity.get('open_shell_singular')
            if singular is not None and len(singular) > 0 and min(singular) < self.min_open_shell_overlap:
                result.run_flags.append('reference_jump')

        return result


class GateDecision:
    """
    The result of QualityGate.check.

    Instance variables
        - passed: True if every rule holds.
        - failures: One entry per broken rule: (rule, limit, value, text);
          value is None where the record does not hold the quantity.
        - checked: The names of the rules that were applied.
    """

    def __init__(self, checked, failures):

        self.checked = list(checked)
        self.failures = list(failures)
        self.passed = len(self.failures) == 0

    def __bool__(self):

        return self.passed

    def message(self):
        """
        Returns the broken rules as one text ('' if the gate passed).
        """

        return '; '.join(text for _, _, _, text in self.failures)


class QualityGate:
    """
    Applies the user's rules to the quality record of a QM calculation
    before its point is inserted into a database.

    The rules are a dictionary {rule: limit}. There are no default limits:
    a rule that is not in the dictionary (or is None) is not applied. A rule
    whose quantity the record does not hold is broken ('not available'): the
    user asked for a check that this calculation can not show.

    Rules
        - 'min_overlap': the smallest |overlap| of an assigned root with its
          reference state is at least the limit.
        - 'min_captured_norm': the smallest captured norm of a state is at
          least the limit.
        - 'max_s_squared_deviation': |<S^2> - S(S+1)| of every state is at
          most the limit; S(S+1) follows from the first letter of the state
          label (S: 0, D: 0.75, T: 2, Q: 3.75).
        - 'min_triplet_gap_12_ev': the gap of the triplets T2 - T1 is at
          least the limit (eV).
        - 'min_stability_eigenvalue': the lowest eigenvalue of the orbital
          Hessian of the reference is at least the limit (Hartree).
        - 'min_open_shell_overlap': the smallest singular value of the
          open-shell block of the overlap of the reference determinants is
          at least the limit.
        - 'min_gap_21_ev': the gap of the singlet roots 2 - 1 is at least
          the limit (eV).
        - 'require_converged': a list of 'scf', 'response', 'z_vector'; each
          named part must be reported as converged.
        - 'refuse_flags': a list of tracker flags ('missing', 'root_flip',
          'low_overlap', 'low_norm', 'ambiguous', 'reference_jump'); a
          record that carries one of them (for any of its states) is
          refused. The flags that need a limit are raised only with the
          StateTracker's limit.

    Instance variables
        - rules: The rules that are set.
    """

    RULES = ('min_overlap', 'min_captured_norm', 'max_s_squared_deviation', 'min_triplet_gap_12_ev',
             'min_stability_eigenvalue', 'min_open_shell_overlap', 'min_gap_21_ev', 'require_converged',
             'refuse_flags')

    # the flags of StateTracker (of a state, and 'reference_jump' of the calculation)
    TRACKER_FLAGS = ('missing', 'root_flip', 'low_overlap', 'low_norm', 'ambiguous', 'reference_jump')

    def __init__(self, rules=None):
        """
        Initializes the gate; refuses unknown rules and limits that are not
        numbers.

        :param rules:
            The dictionary {rule: limit}, or None (no rules).
        """

        rules = {} if rules is None else rules
        assert_msg_critical(isinstance(rules, dict),
                            f'QualityGate: the rules must be a dictionary {{rule: limit}} (got {rules!r}).')
        unknown = sorted(set(rules) - set(self.RULES))
        assert_msg_critical(not unknown,
                            f'QualityGate: unknown rule(s) {unknown}; the rules are {list(self.RULES)}.')

        self.rules = {}
        for rule in self.RULES:
            limit = rules.get(rule)
            if limit is None:
                continue
            if rule == 'require_converged':
                assert_msg_critical(
                    isinstance(limit, (list, tuple)) and len(limit) > 0 and
                    all(key in QualityRecord.CONVERGENCE_KEYS for key in limit),
                    'QualityGate: require_converged must be a non-empty list out of '
                    f'{list(QualityRecord.CONVERGENCE_KEYS)} (got {limit!r}).')
                self.rules[rule] = tuple(limit)
            elif rule == 'refuse_flags':
                assert_msg_critical(
                    isinstance(limit, (list, tuple)) and len(limit) > 0 and
                    all(flag in self.TRACKER_FLAGS for flag in limit),
                    f'QualityGate: refuse_flags must be a non-empty list out of {list(self.TRACKER_FLAGS)} (got '
                    f'{limit!r}).')
                self.rules[rule] = tuple(limit)
            else:
                assert_msg_critical(
                    isinstance(limit, (int, float)) and not isinstance(limit, bool) and np.isfinite(limit),
                    f'QualityGate: the limit of {rule} must be a number (got {limit!r}).')
                self.rules[rule] = float(limit)

    def has_rules(self):
        """
        Returns True if at least one rule is set.
        """

        return len(self.rules) > 0

    def require_rules(self, manifold, owner):
        """
        Refuses a construction of anything but a ground-state database
        without rules: no quality limit is assumed for excited states.

        :param manifold:
            The ElectronicManifold of the construction.
        :param owner:
            The name of the calling class (for the error message).
        """

        assert_msg_critical(
            manifold.is_ground_state_only() or self.has_rules(),
            f'{owner}: the construction of {manifold.describe()} needs quality rules, and none are set. '
            f'Set at least one of {list(self.RULES)}.')

    def check(self, record):
        """
        Applies the rules to a quality record.

        :param record:
            The QualityRecord.

        :return:
            The GateDecision.
        """

        assert_msg_critical(isinstance(record, QualityRecord),
                            f'QualityGate: check needs a QualityRecord (got {type(record).__name__}).')

        failures = []

        def at_least(rule, value, what):
            limit = self.rules[rule]
            if value is None:
                failures.append((rule, limit, None, f'{rule}: {what} is not available in the quality record'))
            elif not value >= limit:
                failures.append((rule, limit, value, f'{rule}: {what} is {value:.6g}, below the limit {limit:.6g}'))

        def at_most(rule, value, what):
            limit = self.rules[rule]
            if value is None:
                failures.append((rule, limit, None, f'{rule}: {what} is not available in the quality record'))
            elif not value <= limit:
                failures.append((rule, limit, value, f'{rule}: {what} is {value:.6g}, above the limit {limit:.6g}'))

        def smallest(values, absolute=False):
            # the smallest value over the states of the record; None if a state has none
            numbers = [values.get(state) for state in record.states]
            if not numbers or any(number is None for number in numbers):
                return None
            return min(abs(number) if absolute else number for number in numbers)

        if 'min_overlap' in self.rules:
            at_least('min_overlap', smallest(record.assignment_overlaps, absolute=True),
                     'the smallest |overlap| of an assigned root')

        if 'min_captured_norm' in self.rules:
            at_least('min_captured_norm', smallest(record.captured_norms), 'the smallest captured norm')

        if 'max_s_squared_deviation' in self.rules:
            deviations = []
            for state in record.states:
                value = record.s_squared.get(state)
                pure = _PURE_S_SQUARED.get(state[:1].upper())
                assert_msg_critical(
                    pure is not None,
                    f'QualityGate: max_s_squared_deviation does not know the spin of the state {state} (labels '
                    f'start with one of {sorted(_PURE_S_SQUARED)}).')
                deviations.append(None if value is None else abs(value - pure))
            largest = None if (not deviations or any(d is None for d in deviations)) else max(deviations)
            at_most('max_s_squared_deviation', largest, 'the largest |<S^2> - S(S+1)|')

        if 'min_triplet_gap_12_ev' in self.rules:
            gap = record.triplet_gap_12
            at_least('min_triplet_gap_12_ev', None if gap is None else gap * hartree_in_ev(),
                     'the triplet gap T2 - T1 (eV)')

        if 'min_stability_eigenvalue' in self.rules:
            at_least('min_stability_eigenvalue', record.stability_eigenvalue,
                     'the lowest orbital Hessian eigenvalue of the reference (Hartree)')

        if 'min_open_shell_overlap' in self.rules:
            singular = (record.reference_identity or {}).get('open_shell_singular')
            at_least('min_open_shell_overlap', min(singular) if singular else None,
                     'the smallest singular value of the open-shell overlap of the references')

        if 'min_gap_21_ev' in self.rules:
            gap = record.gap_21
            at_least('min_gap_21_ev', None if gap is None else gap * hartree_in_ev(),
                     'the gap of the singlet roots 2 - 1 (eV)')

        if 'require_converged' in self.rules:
            names = self.rules['require_converged']
            for name in names:
                value = record.converged.get(name)
                if value is not True:
                    state = 'not reported' if value is None else 'not converged'
                    failures.append(('require_converged', names, value, f'require_converged: {name} is {state}'))

        if 'refuse_flags' in self.rules:
            names = self.rules['refuse_flags']
            # a flag of a state is 'S1: root_flip', a flag of the calculation 'reference_jump'
            raised = [flag for flag in record.flags if str(flag).split(': ')[-1] in names]
            if raised:
                failures.append(('refuse_flags', names, raised,
                                 f"refuse_flags: the record carries {', '.join(raised)}"))

        return GateDecision(list(self.rules), failures)


class ManifoldDriver:
    """
    The interface of a QM driver that computes the states of an electronic
    manifold at one geometry. A driver for a QM program subclasses it.

    Instance variables
        - method_label: The label of the method, without a target state.
        - supported_states: The state labels the driver can compute, or None
          if it does not know them before a run.
        - max_derivative: The highest derivative order (0 energy, 1 gradient,
          2 Hessian).
        - supports_couplings: True if the driver computes interstate
          couplings.
        - supports_overlaps: True if the driver computes overlaps with the
          states of a reference calculation.
    """

    method_label = None
    supported_states = None
    max_derivative = 2
    supports_couplings = False
    supports_overlaps = False

    def compute(self, molecule, states, derivative=0, couplings=(), reference=None):
        """
        Computes the states at the geometry of the molecule.

        :param molecule:
            The molecule.
        :param states:
            The physical state labels wanted, e.g. ('S0', 'S1').
        :param derivative:
            The derivative order for all states (0, 1 or 2), or a dictionary
            {state: order}; states without an entry get the energy only.
        :param couplings:
            The pairs of states ((a, b), ...) whose coupling vectors are
            wanted.
        :param reference:
            The reference of the state assignment (the states file of a
            calculation at a geometry nearby), or None: the states are the
            roots of this calculation in energy order.

        :return:
            The ManifoldResult.
        """

        raise NotImplementedError

    @staticmethod
    def derivative_orders(states, derivative):
        """
        Returns {state: derivative order} from the derivative argument of
        compute.

        :param states:
            The states.
        :param derivative:
            An order for all states, or a dictionary {state: order}.
        """

        if isinstance(derivative, dict):
            unknown = sorted(set(derivative) - set(states))
            assert_msg_critical(not unknown,
                                f'ManifoldDriver: derivative has the state(s) {unknown}, which are not computed.')
            orders = {state: derivative.get(state, 0) for state in states}
        else:
            orders = {state: derivative for state in states}
        for state, order in orders.items():
            assert_msg_critical(
                isinstance(order, int) and not isinstance(order, bool) and order in (0, 1, 2),
                f'ManifoldDriver: the derivative order of {state} must be 0, 1 or 2 (got {order!r}).')

        return orders
