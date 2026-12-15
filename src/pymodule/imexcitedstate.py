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
The construction of the MSI of one excited state (phase 1 of the
excited-state MSI).

IMForceFieldGenerator(qm_driver, electronic_state='S1') builds the database
of one adiabatic MRSF state: the CuspMrsfDriver targets that state, and the
construction (seed stage, collector dynamics, QM checks, insertion) is the
one of the ground state. What this module adds, and only with
electronic_state (without it nothing here is used):

- Identity. The database is a single-state database marked with its state
  and level (immanifolddatabase.mark_single_state_database); every run
  without that state refuses it, and the run refuses a database of another
  state or level.
- Tracking. The QM run of every datapoint and of every QM check writes its
  MRSF states to a states file (<database stem>_states/) and computes the
  overlaps of its roots with the states of the nearest datapoint (aligned
  RMSD of all atoms) and of the previous QM check of the trajectory (cusp
  tddft_states_out and tddft_states_reference). The StateTracker assigns the
  roots to the reference's states for the target state and its neighbours
  below and above. The surface stays the adiabatic root of the target state
  (energy order); the assignment only reports.
- Quality record. Every such run gets a QualityRecord
  (CuspMrsfDriver.get_quality_record): root energies and gaps, <S^2>, the
  assignment, overlaps, captured norms, flags, the reference determinants'
  overlap, stability eigenvalue, SCF start.
- Gap window (optional, the user's values). A run whose gap to the state
  below or above is smaller than the window is inside it: such a QM check
  is not used (no datapoint, no reference), and such a new datapoint is not
  inserted.
- Quality gate. quality_rules 'record_only' admits every run and records
  everything (for collecting the evidence on which the limits are set); a
  dict of QualityGate rules refuses QM checks and datapoints whose record
  breaks a rule. There is no default: a run without quality_rules is refused.
  Seeds (the structures the user starts from) are never refused; their
  record is logged.
- Failures. The QM runs of the collector raise instead of stopping the run
  (CuspDriver.failure_mode 'raise'): a check, relaxation or datapoint whose
  cusp run fails (near a crossing cusp refuses the analytic Hessian of a
  root within 1e-6 Eh of another) is logged, and the trajectory returns to
  its start.
- Log. One JSON line per QM run (seed, datapoint, check, failure) in
  <database stem>_excited_state_log.jsonl, with the geometry, the energies
  of all roots, the gaps, the overlap matrices, the assignment, the record,
  the window and gate decisions and, for a QM check, the QM and MSI energies.
  The quality record of every datapoint is also written to
  <database stem>_states/<label>.json.

No limit has a default: the window, the tracker limits and the gate rules
are the user's. Units: energies in Hartree, gaps and the window in eV,
distances in Angstrom.
"""

from contextlib import contextmanager
from pathlib import Path
import json
import math
import time

import numpy as np

from .veloxchemlib import hartree_in_ev, bohr_in_angstrom
from .errorhandler import assert_msg_critical
from .immanifold import ElectronicManifold, QualityGate, StateOverlaps, StateTracker, check_state_labels
from .immanifolddatabase import mark_single_state_database
from .cuspdriver import CuspMrsfDriver

# quality_rules value that admits every run and records everything
RECORD_ONLY = 'record_only'

# the settings of a construction on an excited state (IMForceFieldGenerator.excited_state_settings) and their defaults
EXCITED_STATE_SETTINGS_DEFAULTS = {
    # None (refused) | 'record_only' | {QualityGate rule: limit}
    'quality_rules': None,
    # None (no window) | {'below': eV or None, 'above': eV or None}
    'gap_window_ev': None,
    # what the collector does after a QM check inside the window or refused by the gate: 'reset' | 'continue'
    'failure_action': None,
    # the reference whose assignment fills the quality record: 'nearest_datapoint' | 'previous_check'
    'tracking_reference': None,
    # the limits of the StateTracker (min_overlap, min_captured_norm, min_margin, min_open_shell_overlap)
    'tracker_limits': None,
    # keep the states file of every QM check (False: only the last, the reference of the next check)
    'keep_check_states': False,
}

FAILURE_ACTIONS = ('reset', 'continue')
TRACKING_REFERENCES = ('nearest_datapoint', 'previous_check')
TRACKER_LIMITS = ('min_overlap', 'min_captured_norm', 'min_margin', 'min_open_shell_overlap')
WINDOW_SIDES = ('below', 'above')

# the extension of the states files cusp writes (cusp's own name in the work directory is states_next.cuspsta)
STATES_EXTENSION = '.cuspsta'


def _is_number(value):
    """
    Returns True for an int or float that is not a bool and is finite.
    """

    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def validate_excited_state_settings(settings, owner='IMForceFieldGenerator'):
    """
    Checks the settings of a construction on an excited state and returns a
    copy. The dict must hold exactly the keys of
    EXCITED_STATE_SETTINGS_DEFAULTS (as seed_network_settings: change single
    entries; a replaced dict with missing or unknown keys is refused).

    :param settings:
        The settings dict.
    :param owner:
        The name of the caller (for the messages).

    :return:
        The checked copy.
    """

    assert_msg_critical(isinstance(settings, dict),
                        f'{owner}: excited_state_settings must be a dict (got {type(settings).__name__}).')
    unknown = sorted(set(settings) - set(EXCITED_STATE_SETTINGS_DEFAULTS))
    missing = sorted(set(EXCITED_STATE_SETTINGS_DEFAULTS) - set(settings))
    assert_msg_critical(not unknown, f'{owner}: unknown excited_state_settings key(s) {unknown}; the keys are '
                        f'{list(EXCITED_STATE_SETTINGS_DEFAULTS)}.')
    assert_msg_critical(not missing, f'{owner}: excited_state_settings misses the key(s) {missing}; change single '
                        'entries of the dict instead of replacing it.')
    settings = dict(settings)

    rules = settings['quality_rules']
    assert_msg_critical(
        rules is not None,
        f"{owner}: a construction on an excited state needs excited_state_settings['quality_rules']: "
        f"'{RECORD_ONLY}' (admit every point and record its quality) or a dict of QualityGate rules "
        f'{list(QualityGate.RULES)} with your limits. No limit is assumed for excited states.')
    assert_msg_critical(
        rules == RECORD_ONLY or isinstance(rules, dict),
        f"{owner}: excited_state_settings['quality_rules'] must be '{RECORD_ONLY}' or a dict of QualityGate rules "
        f'(got {rules!r}).')
    if isinstance(rules, dict):
        # refuses unknown rules and limits that are not numbers
        QualityGate(rules)
        assert_msg_critical(len(rules) > 0 and any(value is not None for value in rules.values()),
                            f"{owner}: excited_state_settings['quality_rules'] is an empty dict; give rules or "
                            f"'{RECORD_ONLY}'.")
        settings['quality_rules'] = dict(rules)

    window = settings['gap_window_ev']
    if window is not None:
        assert_msg_critical(
            isinstance(window, dict) and set(window) <= set(WINDOW_SIDES) and
            all(value is None or (_is_number(value) and value > 0.0) for value in window.values()) and
            any(value is not None for value in window.values()),
            f"{owner}: excited_state_settings['gap_window_ev'] must be None or a dict {{'below': eV, 'above': eV}} "
            f'with at least one positive number (the other may be None or left out; got {window!r}).')
        settings['gap_window_ev'] = {side: window.get(side) for side in WINDOW_SIDES}

    action = settings['failure_action']
    assert_msg_critical(action is None or action in FAILURE_ACTIONS,
                        f"{owner}: excited_state_settings['failure_action'] must be None or one of "
                        f'{list(FAILURE_ACTIONS)} (got {action!r}).')
    assert_msg_critical(
        action is not None or (window is None and not isinstance(rules, dict)),
        f"{owner}: with a gap window or quality rules, excited_state_settings['failure_action'] must say what the "
        f"collector does after a QM check that is inside the window or refused: 'reset' (the trajectory returns to "
        f"its start) or 'continue' (it goes on).")

    reference = settings['tracking_reference']
    assert_msg_critical(reference is None or reference in TRACKING_REFERENCES,
                        f"{owner}: excited_state_settings['tracking_reference'] must be None or one of "
                        f'{list(TRACKING_REFERENCES)} (got {reference!r}).')
    assert_msg_critical(
        reference is not None or not isinstance(rules, dict),
        f"{owner}: with quality rules, excited_state_settings['tracking_reference'] must say which reference's "
        f'assignment fills the quality record: one of {list(TRACKING_REFERENCES)}.')

    limits = settings['tracker_limits']
    if limits is not None:
        assert_msg_critical(isinstance(limits, dict) and set(limits) <= set(TRACKER_LIMITS),
                            f"{owner}: excited_state_settings['tracker_limits'] must be None or a dict with keys out "
                            f'of {list(TRACKER_LIMITS)} (got {limits!r}).')
        # refuses limits that are not non-negative numbers
        StateTracker(**limits)
        settings['tracker_limits'] = dict(limits)

    assert_msg_critical(isinstance(settings['keep_check_states'], bool),
                        f"{owner}: excited_state_settings['keep_check_states'] must be True or False.")

    return settings


def _coordinates(molecule):
    """
    Returns the Cartesian coordinates of a molecule in bohr, (natoms, 3).
    """

    return np.array(molecule.get_coordinates_in_bohr(), dtype=float).reshape(-1, 3)


def aligned_rmsd(coords_a, coords_b):
    """
    Returns the RMSD of two geometries (bohr, (natoms, 3)) after the best
    rotation and translation of all atoms (Kabsch, no reflection), in
    Angstrom.

    :param coords_a:
        The first geometry.
    :param coords_b:
        The second geometry.
    """

    a = np.asarray(coords_a, dtype=float).reshape(-1, 3)
    b = np.asarray(coords_b, dtype=float).reshape(-1, 3)
    assert_msg_critical(a.shape == b.shape, 'aligned_rmsd: the two geometries have different numbers of atoms.')
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    rotation = vt.T @ np.diag([1.0, 1.0, sign if sign != 0.0 else 1.0]) @ u.T
    difference = (rotation @ a.T).T - b

    return float(np.sqrt(np.mean(np.sum(difference**2, axis=1)))) * bohr_in_angstrom()


def _jsonable(value):
    """
    Returns a value with numpy types turned into JSON types.
    """

    if isinstance(value, dict):
        return {str(key): _jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(item) for item in value]
    if isinstance(value, np.ndarray):
        return _jsonable(value.tolist())
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, Path):
        return str(value)
    return value


class Assessment:
    """
    What the monitor found for one QM run.

    Instance variables
        - kind: 'seed', 'datapoint' or 'check'.
        - label: The datapoint label, or the name of the check.
        - record: The QualityRecord.
        - gaps: {'below_ev': ..., 'above_ev': ...} (None where not solved).
        - window: None (no window), 'outside' or 'inside'.
        - gate: The GateDecision, or None (record only, or a seed).
        - admitted: True if the run may be used (a seed always is).
        - reasons: Why it was not admitted (empty if it was).
        - references: One dict per reference file of the run.
    """

    def __init__(self, kind, label, record, gaps, window, gate, admitted, reasons, references):

        self.kind = kind
        self.label = label
        self.record = record
        self.gaps = gaps
        self.window = window
        self.gate = gate
        self.admitted = admitted
        self.reasons = list(reasons)
        self.references = references


class ExcitedStateMonitor:
    """
    The tracking, quality record, gap window, quality gate and log of a
    construction on one excited state (see the module documentation). Made
    by IMForceFieldGenerator.compute with electronic_state and handed to the
    collector.

    Instance variables
        - state: The target state ('S1', ...).
        - manifold: The one-state ElectronicManifold (state and level).
        - driver: The CuspMrsfDriver.
        - settings: The checked excited_state_settings.
        - states_dir: The directory of the states files.
        - log_file: The JSON-lines log.
        - tracked_states: The states assigned in every run: the target
          state and its neighbours below and above.
        - counts: Numbers of seeds, datapoints, checks, refusals, runs
          inside the window and failures.
    """

    def __init__(self, state, settings, qm_driver, database_file, ostream=None):
        """
        Checks the state, the driver and the settings (before any QM).

        :param state:
            The target state, a singlet MRSF state above S0 ('S1', 'S2', ...).
        :param settings:
            The excited_state_settings dict.
        :param qm_driver:
            The CuspMrsfDriver of the construction.
        :param database_file:
            The database file of the construction.
        :param ostream:
            The output stream, or None.
        """

        owner = 'IMForceFieldGenerator'
        self.state = check_state_labels([state], owner)[0]
        assert_msg_critical(
            self.state[0] == 'S' and self.state[1:].isdigit() and int(self.state[1:]) >= 1,
            f"{owner}: electronic_state must be a singlet excited state of MRSF, 'S1', 'S2', ... (got {state!r}).")
        self.root = int(self.state[1:])

        assert_msg_critical(
            isinstance(qm_driver, CuspMrsfDriver),
            f'{owner}: a construction on an excited state needs a CuspMrsfDriver (got {type(qm_driver).__name__}).')
        assert_msg_critical(qm_driver.spin == 'singlet',
                            f"{owner}: electronic_state {self.state} needs the driver's spin 'singlet' "
                            f'(got {qm_driver.spin!r}).')
        assert_msg_critical(
            qm_driver.state_label() == self.state,
            f'{owner}: the driver computes {qm_driver.state_label()}, but electronic_state is {self.state}; set the '
            f'driver state to {self.root}.')

        self.settings = validate_excited_state_settings(settings, owner)
        window = self.settings['gap_window_ev']
        needed = self.root + (2 if window is not None and window['above'] is not None else 1)
        assert_msg_critical(
            int(qm_driver.nstates) >= needed,
            f'{owner}: the driver solves {qm_driver.nstates} singlet roots; {self.state} needs at least {needed}'
            + (' (the gap window above needs the state above)' if needed == self.root + 2 else '') + '.')

        self.driver = qm_driver
        self.ostream = ostream
        self.manifold = ElectronicManifold((self.state, ), method_label=qm_driver.get_level_label())

        database = Path(database_file)
        self.database_file = database
        self.states_dir = database.with_name(database.stem + '_states')
        self.log_file = database.with_name(database.stem + '_excited_state_log.jsonl')

        rules = self.settings['quality_rules']
        self.record_only = rules == RECORD_ONLY
        self.gate = QualityGate(rules) if isinstance(rules, dict) else None
        self.tracker = StateTracker(**(self.settings['tracker_limits'] or {}))

        # the target state and its neighbours (the rows of the assignment)
        self.tracked_states = tuple(f'S{k}' for k in range(self.root - 1, self.root + 2))

        # label -> coordinates (bohr) of the datapoints whose states files exist
        self._datapoints = {}
        # the states file and geometry of the previous QM check of the trajectory
        self._previous_check = None
        # the references and the states file of the run in progress (tracked_run)
        self._pending = None
        self._check_number = self._first_free_check_number()

        self.counts = {'seeds': 0, 'datapoints': 0, 'checks': 0, 'refused': 0, 'inside_window': 0, 'failures': 0}

    # ------------------------------------------------------------------
    # files
    # ------------------------------------------------------------------

    def datapoint_states_file(self, label):
        """
        Returns the states file of a datapoint.

        :param label:
            The datapoint label (point_<n>).
        """

        return self.states_dir / f'{label}{STATES_EXTENSION}'

    def _checks_dir(self):

        return self.states_dir / 'checks'

    def _first_free_check_number(self):
        """
        Returns the number of the next check's states file (after those an
        earlier run kept).
        """

        numbers = []
        if self._checks_dir().is_dir():
            for path in self._checks_dir().glob(f'check_*{STATES_EXTENSION}'):
                stem = path.stem.split('_')[-1]
                if stem.isdigit():
                    numbers.append(int(stem))

        return max(numbers) + 1 if numbers else 1

    def next_check_states_file(self):
        """
        Returns the states file of the next QM check (and counts it).
        """

        path = self._checks_dir() / f'check_{self._check_number:06d}{STATES_EXTENSION}'
        self._check_number += 1

        return path

    def mark_database(self, datafile, owner='IMForceFieldGenerator'):
        """
        Marks a database file (and the generator's _org copy) with the state
        and level of the run.

        :param datafile:
            The database file.
        :param owner:
            The name of the caller (for the messages).
        """

        mark_single_state_database(datafile, self.manifold, owner)

    # ------------------------------------------------------------------
    # datapoints and references
    # ------------------------------------------------------------------

    def register_datapoint(self, label, molecule_or_coordinates):
        """
        Registers a datapoint as a reference of later runs (if its states
        file exists).

        :param label:
            The datapoint label.
        :param molecule_or_coordinates:
            The molecule, or its coordinates in bohr.
        """

        if hasattr(molecule_or_coordinates, 'get_coordinates_in_bohr'):
            coords = _coordinates(molecule_or_coordinates)
        else:
            coords = np.array(molecule_or_coordinates, dtype=float).reshape(-1, 3)
        self._datapoints[str(label)] = coords

    def nearest_datapoint(self, molecule):
        """
        Returns (label, aligned RMSD in Angstrom) of the registered datapoint
        closest to a geometry whose states file exists, or (None, None).

        :param molecule:
            The molecule.
        """

        coords = _coordinates(molecule)
        best = (None, None)
        for label, point_coords in self._datapoints.items():
            if point_coords.shape != coords.shape or not self.datapoint_states_file(label).is_file():
                continue
            rmsd = aligned_rmsd(coords, point_coords)
            if best[1] is None or rmsd < best[1]:
                best = (label, rmsd)

        return best

    def after_reset(self):
        """
        Forgets the previous QM check: the trajectory has returned to its
        start (or restarted at a datapoint), so the last check is not its
        predecessor.
        """

        self._drop_previous_check_file()
        self._previous_check = None

    def _drop_previous_check_file(self):

        if self._previous_check is not None and not self.settings['keep_check_states']:
            path = Path(self._previous_check['file'])
            if path.is_file():
                path.unlink()

    @contextmanager
    def tracked_run(self, molecule, states_file):
        """
        Sets the driver up for one tracked QM run: the run writes its states
        to states_file and overlaps its roots with the states of the nearest
        datapoint and of the previous QM check; a failure raises
        CuspRunFailure. The driver's settings are restored afterwards; the
        results of the run stay readable for assess.

        :param molecule:
            The molecule of the run.
        :param states_file:
            The states file the run writes.
        """

        references = []
        label, rmsd = self.nearest_datapoint(molecule)
        if label is not None:
            references.append({'reference': 'nearest_datapoint', 'label': label,
                               'file': str(self.datapoint_states_file(label)), 'rmsd_angstrom': rmsd})
        previous = self._previous_check
        if previous is not None and Path(previous['file']).is_file():
            references.append({'reference': 'previous_check', 'label': previous['label'], 'file': previous['file'],
                               'rmsd_angstrom': aligned_rmsd(_coordinates(molecule), previous['coords'])})

        states_file = Path(states_file)
        states_file.parent.mkdir(parents=True, exist_ok=True)

        driver = self.driver
        saved = (driver.states_file, driver.states_reference, driver.failure_mode)
        driver.states_file = str(states_file)
        driver.states_reference = [entry['file'] for entry in references] or None
        driver.failure_mode = 'raise'
        self._pending = {'references': references, 'states_file': str(states_file),
                         'coords': _coordinates(molecule)}
        try:
            yield references
        finally:
            driver.states_file, driver.states_reference, driver.failure_mode = saved

    # ------------------------------------------------------------------
    # the assessment of a run
    # ------------------------------------------------------------------

    def _tracking(self, position):
        """
        Returns (log entry, TrackingResult or None) of the reference at a
        position of the run in progress.
        """

        results = self.driver.get_results()
        entry = results['state_overlaps'][position]
        item = dict(self._pending['references'][position])
        item.update({'used': bool(entry['used']), 'reason': entry['reason'], 'orbitals': entry['orbitals'],
                     'alignment': entry['alignment'], 'reference_energy': entry['reference_energy']})
        if not entry['used'] or 'singlet' not in entry['spins']:
            return item, None

        block = entry['spins']['singlet']
        item['overlap'] = {'rows': list(block['reference_labels']), 'columns': list(block['labels']),
                           'matrix': np.asarray(block['overlap']).tolist(),
                           'reference_norms': np.asarray(block['reference_norms']).tolist(),
                           'norms': np.asarray(block['norms']).tolist()}

        overlaps = self.driver.get_state_overlaps(position)
        rows = [state for state in self.tracked_states if state in overlaps.reference_states]
        if not rows:
            return item, None
        index = [overlaps.reference_states.index(state) for state in rows]
        tracked = StateOverlaps(overlaps.reference, rows, overlaps.roots, overlaps.matrix[index, :],
                                reference_identity=overlaps.reference_identity)
        # the expected root of S<k> is root k (the energy order of the reference)
        tracking = self.tracker.assign(tracked, None, expected_roots={state: int(state[1:]) for state in rows})
        item['tracking'] = {
            state: {'root': assignment.root, 'overlap': assignment.overlap, 'runner_up': assignment.runner_up,
                    'runner_up_root': assignment.runner_up_root, 'captured_norm': assignment.captured_norm,
                    'flags': list(assignment.flags)}
            for state, assignment in tracking.assignments.items()
        }
        item['tracking_flags'] = tracking.flags()

        return item, tracking

    def _primary(self, references, trackings):
        """
        Returns the position of the reference whose assignment fills the
        quality record: tracking_reference if it has one, else (record only)
        the nearest datapoint, else the previous check; None if no reference
        was assigned.
        """

        order = ([self.settings['tracking_reference']] if self.settings['tracking_reference'] is not None else
                 list(TRACKING_REFERENCES))
        for kind in order:
            for position, item in enumerate(references):
                if item['reference'] == kind and trackings[position] is not None:
                    return position

        return None

    def _gaps(self, record):
        """
        Returns the gaps of the target state to the singlet roots below and
        above, in eV (None where the root was not solved).
        """

        singlets = record.root_energies.get('singlet', [])
        k = self.root
        below = (singlets[k] - singlets[k - 1]) * hartree_in_ev() if len(singlets) > k else None
        above = (singlets[k + 1] - singlets[k]) * hartree_in_ev() if len(singlets) > k + 1 else None

        return {'below_ev': below, 'above_ev': above}

    def _window(self, gaps):
        """
        Returns None without a gap window, else 'inside' if a gap is smaller
        than its side of the window, 'outside' otherwise.
        """

        window = self.settings['gap_window_ev']
        if window is None:
            return None
        for side in WINDOW_SIDES:
            limit = window[side]
            gap = gaps[f'{side}_ev']
            if limit is not None and (gap is None or gap < limit):
                return 'inside'

        return 'outside'

    def assess(self, kind, molecule, label, step=None, numbers=None):
        """
        Assesses the QM run just made inside tracked_run: assigns the roots,
        fills the quality record, applies the gap window and the gate, writes
        the log line (and the record of a datapoint) and prints a summary.

        :param kind:
            'seed' (generator), 'datapoint' (collector) or 'check'.
        :param molecule:
            The molecule of the run.
        :param label:
            The datapoint label, or the name of the check.
        :param step:
            The MD step, or None.
        :param numbers:
            Further numbers for the log (QM and MSI energies, errors), or
            None.

        :return:
            The Assessment.
        """

        assert_msg_critical(kind in ('seed', 'datapoint', 'check'), f'ExcitedStateMonitor: unknown kind {kind!r}.')
        assert_msg_critical(self._pending is not None, 'ExcitedStateMonitor.assess: no tracked run.')

        references = []
        trackings = []
        results = self.driver.get_results()
        n_overlaps = len(results.get('state_overlaps') or [])
        for position in range(min(n_overlaps, len(self._pending['references']))):
            item, tracking = self._tracking(position)
            references.append(item)
            trackings.append(tracking)

        primary = self._primary(references, trackings)
        record = self.driver.get_quality_record(None if primary is None else trackings[primary],
                                                reference=0 if primary is None else primary)
        if primary is None:
            # no assignment (the first datapoint, or no usable reference): the roots are the states of their labels
            record.states = list(self.tracked_states)

        gaps = self._gaps(record)
        window = self._window(gaps)
        gate = None if (self.gate is None or kind == 'seed') else self.gate.check(record)

        reasons = []
        if window == 'inside':
            reasons.append('inside the gap window')
        if gate is not None and not gate.passed:
            reasons.append(gate.message())
        # the user's seeds are never refused (their record is logged)
        admitted = kind == 'seed' or not reasons

        action = None
        if not admitted:
            action = 'not inserted' if kind == 'datapoint' else self.settings['failure_action']

        assessment = Assessment(kind, label, record, gaps, window, gate, admitted, reasons, references)

        line = {
            'event': kind,
            'label': label,
            'time': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
            'step': step,
            'state': self.state,
            'states_file': self._pending['states_file'],
            'energy': results.get('energy'),
            'root_energies': record.root_energies,
            'gaps_ev': gaps,
            'window': window,
            'gate': None if gate is None else {'passed': gate.passed, 'failures': [
                {'rule': rule, 'limit': limit, 'value': value, 'text': text}
                for rule, limit, value, text in gate.failures]},
            'record_only': self.record_only,
            'admitted': admitted,
            'reasons': reasons,
            'action': action,
            'primary_reference': None if primary is None else references[primary]['reference'],
            'references': references,
            'record': record.to_dict(),
            'numbers': numbers or {},
            'geometry_xyz': molecule.get_xyz_string(),
        }
        self._write_log(line)

        if kind == 'check':
            self.counts['checks'] += 1
            # this check is the reference of the next one
            self._drop_previous_check_file()
            self._previous_check = {'file': self._pending['states_file'], 'label': label,
                                    'coords': self._pending['coords']}
        elif admitted:
            self.counts['seeds' if kind == 'seed' else 'datapoints'] += 1
            self._write_point_record(label, line)
        elif kind == 'datapoint':
            # a datapoint that is not inserted keeps no states file (its label is given to the next point)
            path = Path(self._pending['states_file'])
            if path.is_file():
                path.unlink()
        if not admitted:
            self.counts['refused'] += 1
        if window == 'inside':
            self.counts['inside_window'] += 1

        self._print_assessment(assessment, primary)
        self._pending = None

        return assessment

    def log_failure(self, kind, molecule, message, label=None, step=None):
        """
        Logs a QM run that failed (CuspRunFailure) and forgets the run in
        progress.

        :param kind:
            What the run was for ('check', 'datapoint', 'relaxation').
        :param molecule:
            The molecule of the failed run (or the structure the step
            started from), or None.
        :param message:
            The error message.
        :param label:
            The label, or None.
        :param step:
            The MD step, or None.
        """

        self.counts['failures'] += 1
        self._write_log({'event': 'failure', 'kind': kind, 'label': label, 'time': time.strftime('%Y-%m-%dT%H:%M:%S%z'),
                         'step': step, 'state': self.state, 'message': str(message),
                         'geometry_xyz': None if molecule is None else molecule.get_xyz_string()})
        if self._pending is not None:
            path = Path(self._pending['states_file'])
            if kind == 'datapoint' and path.is_file():
                path.unlink()
        self._pending = None
        if self.ostream is not None:
            first_line = str(message).splitlines()[0] if str(message) else ''
            consequence = ('the construction stops' if kind == 'seed' else
                           'no point; the trajectory returns to its start')
            self.ostream.print_warning(f'Excited state {self.state}: the QM run of the {kind} failed ({first_line}); '
                                       f'logged, {consequence}.')
            self.ostream.flush()

    def _write_log(self, line):

        self.log_file.parent.mkdir(parents=True, exist_ok=True)
        with open(self.log_file, 'a', encoding='utf-8') as handle:
            handle.write(json.dumps(_jsonable(line), sort_keys=True) + '\n')

    def _write_point_record(self, label, line):

        self.states_dir.mkdir(parents=True, exist_ok=True)
        path = self.states_dir / f'{label}.json'
        with open(path, 'w', encoding='utf-8') as handle:
            json.dump(_jsonable(line), handle, sort_keys=True, indent=1)

    def _print_assessment(self, assessment, primary):

        if self.ostream is None:
            return
        gaps = assessment.gaps
        text = f'Excited state {self.state}, {assessment.kind} {assessment.label}:'
        below = gaps['below_ev']
        above = gaps['above_ev']
        k = self.root
        text += f' gap S{k}-S{k - 1} {below:.3f} eV' if below is not None else ''
        text += f', S{k + 1}-S{k} {above:.3f} eV' if above is not None else ''
        if primary is not None:
            item = assessment.references[primary]
            entry = item.get('tracking', {}).get(self.state)
            if entry is not None and entry['overlap'] is not None:
                text += (f'; {self.state} at root {entry["root"]}, |O| {abs(entry["overlap"]):.4f} with '
                         f'{item["label"]} ({item["reference"]}, {item["rmsd_angstrom"]:.3f} A)')
        else:
            text += '; no reference'
        flags = assessment.record.flags
        if flags:
            text += f'; flags {", ".join(flags)}'
        if assessment.admitted:
            text += '; admitted' + (' (record only)' if self.record_only else '')
        else:
            text += f'; NOT admitted ({"; ".join(assessment.reasons)})'
        self.ostream.print_info(text)
        self.ostream.flush()

    # ------------------------------------------------------------------
    # description
    # ------------------------------------------------------------------

    def history_entry(self):
        """
        Returns the entries of the construction history
        (msi_construction_history) that describe the excited-state run.
        """

        return {
            'electronic_state': self.state,
            'electronic_level': self.manifold.method_label,
            'excited_state_settings': _jsonable(self.settings),
            'nstates': int(self.driver.nstates),
            'both_spins': bool(self.driver.both_spins),
            'states_directory': self.states_dir.name,
            'excited_state_log': self.log_file.name,
        }

    def describe(self):
        """
        Returns the lines printed at the start of the construction.
        """

        settings = self.settings
        rules = settings['quality_rules']
        lines = [
            f'Construction on the excited state {self.state} ({self.manifold.method_label}); '
            f'{self.driver.nstates} singlet roots' + (' and the triplets' if self.driver.both_spins else '') + '.',
            f'Tracking: the roots are assigned to {", ".join(self.tracked_states)} of the nearest datapoint and of '
            'the previous QM check; the surface is the adiabatic root of ' + self.state + '.',
            ('Quality rules: record only (every point is admitted, its quality is recorded).'
             if rules == RECORD_ONLY else f'Quality rules: {rules}; reference for the record: '
             f'{settings["tracking_reference"]}.'),
            ('Gap window: none (the gaps are recorded).' if settings['gap_window_ev'] is None else
             f'Gap window (eV): {settings["gap_window_ev"]}.'),
            ('Nothing is refused (no window, record only).' if settings['failure_action'] is None else
             f'After a QM check inside the window or refused: {settings["failure_action"]}.'),
            f'States files: {self.states_dir}; log: {self.log_file}.',
        ]
        if settings['tracker_limits']:
            lines.insert(2, f'Tracker limits: {settings["tracker_limits"]}.')

        return lines
