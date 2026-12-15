"""
Tests of the construction on one excited state (phase 1 of the excited-state
MSI): imexcitedstate.py and its wiring into cuspdriver, immanifold,
immanifolddatabase, IMForceFieldGenerator, IMDatabasePointCollecter and
OpenMMIMDynamics.

No test runs cusp or any other QM: the results of a cusp run are stand-ins
written into the driver (driver._results), as in test_im_manifold.py, and the
states files are small files with the bytes of the geometry.
"""

from pathlib import Path
import json

import h5py
import numpy as np
import pytest

from veloxchem.molecule import Molecule
from veloxchem.outputstream import OutputStream
from veloxchem.errorhandler import VeloxChemError
from veloxchem.cuspdriver import CuspMrsfDriver, CuspRunFailure
from veloxchem.immanifold import ElectronicManifold, QualityGate, QualityRecord
from veloxchem.immanifolddatabase import (MANIFOLD_ATTRIBUTE, check_database_manifold, check_database_state,
                                          mark_single_state_database, stored_manifold)
from veloxchem.imexcitedstate import (EXCITED_STATE_SETTINGS_DEFAULTS, ExcitedStateMonitor, aligned_rmsd,
                                      validate_excited_state_settings)
from veloxchem.imforcefieldgenerator import IMForceFieldGenerator
from veloxchem.imdatabasepointcollecter import IMDatabasePointCollecter
import veloxchem.imdatabasepointcollecter as collecter_module
from veloxchem.imbaseline import NO_BASELINE
from veloxchem.interpolationdriver import InterpolationDriver

import test_im_math as fx

METHANIMINIUM_XYZ = """C 0.0000000000 0.0000000000 -0.6050000000
N 0.0000000000 0.0000000000 0.6700000000
H 0.0000000000 0.9300000000 -1.1700000000
H 0.0000000000 -0.9300000000 -1.1700000000
H 0.0000000000 0.8700000000 1.2000000000
H 0.0000000000 -0.8700000000 1.2000000000"""

LEVEL = 'cusp mrsf roks/bhhlyp/def2-svp grid 4'


def silent():

    return OutputStream(None)


def methaniminium(shift=None):
    """
    The methaniminium cation; shift (natoms, 3) in angstrom is added.
    """

    lines = []
    for index, line in enumerate(METHANIMINIUM_XYZ.splitlines()):
        label, x, y, z = line.split()
        xyz = np.array([float(x), float(y), float(z)])
        if shift is not None:
            xyz = xyz + np.array(shift)[index]
        lines.append(f'{label} {xyz[0]:.10f} {xyz[1]:.10f} {xyz[2]:.10f}')
    molecule = Molecule.read_str('\n'.join(lines))
    molecule.set_charge(1)

    return molecule


def moved(dx):
    """Methaniminium with the C atom moved by dx angstrom along x."""

    shift = np.zeros((6, 3))
    shift[0, 0] = dx
    return methaniminium(shift)


def s1_driver(nstates=4):
    """A cusp MRSF driver of S1 with nstates singlet roots (never run)."""

    driver = CuspMrsfDriver(ostream=silent())
    driver.state = 1
    driver.nstates = nstates
    driver.both_spins = True
    return driver


def settings(**changes):
    """excited_state_settings: record only, with the changes."""

    result = dict(EXCITED_STATE_SETTINGS_DEFAULTS)
    result['quality_rules'] = 'record_only'
    result.update(changes)
    return result


def overlap_entry(reference, matrix, used=True):
    """
    An entry of results['state_overlaps'] as CuspMrsfDriver._collect_states
    leaves it: rows the states of the file, columns the roots of the run.
    """

    matrix = np.array(matrix, dtype=float)
    entry = {'reference': str(reference), 'reference_sha256': 'x', 'used': used, 'reason': None if used else 'no',
             'reference_method': 'roks bhhlyp', 'reference_energy': -94.6, 'seconds': 1.0e-3,
             'alignment': {'mode': 'fit', 'angle': 0.0}, 'spins': {},
             'orbitals': {'open_shell_singular': [0.999, 0.998], 'doubly_occupied_min_singular': 0.997,
                          'reference_determinant': 0.99}}
    if used:
        entry['spins'] = {'singlet': {'spin': 'singlet',
                                      'reference_labels': [f'S{i}' for i in range(matrix.shape[0])],
                                      'labels': [f'S{j}' for j in range(matrix.shape[1])],
                                      'overlap': matrix,
                                      'reference_norms': np.sum(matrix**2, axis=1),
                                      'norms': np.sum(matrix**2, axis=0)}}
    return entry


def fake_run(driver, molecule, singlets=(-94.50, -94.30, -94.20, -94.10), matrices=None):
    """
    What a cusp run inside ExcitedStateMonitor.tracked_run leaves: the states
    file the driver was told to write, and the results (root energies in
    Hartree, one overlap matrix per reference file of the run, identity by
    default).
    """

    if driver.states_file is not None:
        path = Path(driver.states_file)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(np.array(molecule.get_coordinates_in_bohr()).tobytes())
    references = driver.states_reference or []
    if matrices is None:
        matrices = [np.eye(len(singlets)) for _ in references]
    energies = {f'S{k}': value for k, value in enumerate(singlets)}
    energies.update({'T1': singlets[0] + 0.05, 'T2': singlets[0] + 0.15})
    driver._results = {
        'energy': singlets[int(driver.state)], 'gradient': np.zeros((6, 3)), 'hessian': None,
        'state_energies': energies, 'state_spin_squares': {label: 0.0 for label in energies},
        'scf_start': 'guess', 'scf_stability': {'eigenvalues': [0.02], 'unstable': False},
    }
    if references:
        driver._results['state_overlaps'] = [overlap_entry(reference, matrix)
                                             for reference, matrix in zip(references, matrices)]
    return driver._results


def log_lines(monitor):

    return [json.loads(line) for line in monitor.log_file.read_text().splitlines()]


def single_state_file(path):
    """A format 1 database file (one dataset, no attributes)."""

    with h5py.File(path, 'w') as h5f:
        h5f.create_dataset('point_1_rinv_dihedral_energy', data=np.array([-94.3]))
    return path


SWAP_12 = [[1.0, 0.0, 0.0, 0.0],
           [0.0, 0.05, 0.99, 0.0],
           [0.0, 0.99, 0.05, 0.0],
           [0.0, 0.0, 0.0, 1.0]]


class TestSettings:

    def test_no_default_rules(self):

        with pytest.raises(VeloxChemError, match="needs excited_state_settings\\['quality_rules'\\]"):
            validate_excited_state_settings(dict(EXCITED_STATE_SETTINGS_DEFAULTS))

    def test_record_only(self):

        checked = validate_excited_state_settings(settings())
        assert checked['quality_rules'] == 'record_only' and checked['gap_window_ev'] is None
        assert checked['failure_action'] is None and checked['keep_check_states'] is False

    def test_keys_are_checked(self):

        with pytest.raises(VeloxChemError, match='unknown excited_state_settings key'):
            validate_excited_state_settings(settings(gap_window=0.1))
        missing = settings()
        del missing['tracker_limits']
        with pytest.raises(VeloxChemError, match='misses the key'):
            validate_excited_state_settings(missing)

    @pytest.mark.parametrize('window', [0.1, {'below': -0.1}, {'below': None}, {'side': 0.1}, {'above': 'x'}])
    def test_wrong_windows(self, window):

        with pytest.raises(VeloxChemError, match='gap_window_ev'):
            validate_excited_state_settings(settings(gap_window_ev=window, failure_action='reset'))

    def test_window_needs_an_action(self):

        with pytest.raises(VeloxChemError, match="failure_action'\\] must say"):
            validate_excited_state_settings(settings(gap_window_ev={'below': 0.2}))
        checked = validate_excited_state_settings(settings(gap_window_ev={'below': 0.2}, failure_action='continue'))
        assert checked['gap_window_ev'] == {'below': 0.2, 'above': None}

    def test_rules_need_an_action_and_a_reference(self):

        rules = {'min_overlap': 0.5}
        with pytest.raises(VeloxChemError, match="failure_action'\\] must say"):
            validate_excited_state_settings(settings(quality_rules=rules))
        with pytest.raises(VeloxChemError, match="tracking_reference'\\] must say"):
            validate_excited_state_settings(settings(quality_rules=rules, failure_action='reset'))
        checked = validate_excited_state_settings(settings(quality_rules=rules, failure_action='reset',
                                                           tracking_reference='nearest_datapoint'))
        assert checked['quality_rules'] == rules and checked['quality_rules'] is not rules

    @pytest.mark.parametrize('rules', ['all', {}, {'no_such_rule': 1.0}])
    def test_wrong_rules(self, rules):

        with pytest.raises(VeloxChemError):
            validate_excited_state_settings(settings(quality_rules=rules, failure_action='reset',
                                                     tracking_reference='previous_check'))

    def test_other_entries(self):

        for key, value in (('failure_action', 'stop'), ('tracking_reference', 'nearest'),
                           ('tracker_limits', {'overlap': 0.5}), ('tracker_limits', {'min_overlap': -1.0}),
                           ('keep_check_states', 1)):
            with pytest.raises(VeloxChemError):
                validate_excited_state_settings(settings(**{key: value}))
        checked = validate_excited_state_settings(settings(tracker_limits={'min_overlap': 0.5}))
        assert checked['tracker_limits'] == {'min_overlap': 0.5}

    def test_aligned_rmsd(self):

        molecule = methaniminium()
        coords = np.array(molecule.get_coordinates_in_bohr())
        angle = 0.7
        rotation = np.array([[np.cos(angle), -np.sin(angle), 0.0], [np.sin(angle), np.cos(angle), 0.0],
                             [0.0, 0.0, 1.0]])
        assert aligned_rmsd(coords, coords @ rotation.T + 3.0) == pytest.approx(0.0, abs=1.0e-10)
        shifted = np.array(moved(0.06).get_coordinates_in_bohr())
        assert 0.0 < aligned_rmsd(coords, shifted) < 0.06 / np.sqrt(6) + 1.0e-12


class TestDatabaseMark:

    def manifold(self, state='S1', level=LEVEL):

        return ElectronicManifold((state, ), method_label=level)

    def test_mark_and_read(self, tmp_path):

        path = single_state_file(tmp_path / 'db.h5')
        assert stored_manifold(path) is None
        mark_single_state_database(path, self.manifold(), 'Test')
        assert stored_manifold(path).same_data_as(self.manifold())
        # the same mark again changes nothing; another one is refused
        mark_single_state_database(path, self.manifold(), 'Test')
        with pytest.raises(VeloxChemError, match='holds'):
            mark_single_state_database(path, self.manifold('S2'), 'Test')
        with pytest.raises(VeloxChemError, match='holds'):
            mark_single_state_database(path, self.manifold(level='cusp mrsf roks/bhhlyp/def2-tzvp grid 4'), 'Test')

    def test_what_is_never_marked(self, tmp_path):

        path = single_state_file(tmp_path / 'db.h5')
        with pytest.raises(VeloxChemError, match='only a single-state database of an excited state'):
            mark_single_state_database(path, self.manifold('S0'), 'Test')
        with pytest.raises(VeloxChemError, match='only a single-state database of an excited state'):
            mark_single_state_database(path, ElectronicManifold(('S0', 'S1'), method_label=LEVEL), 'Test')
        with pytest.raises(VeloxChemError, match='does not exist'):
            mark_single_state_database(tmp_path / 'none.h5', self.manifold(), 'Test')
        manifold_file = tmp_path / 'manifold.h5'
        with h5py.File(manifold_file, 'w') as h5f:
            h5f.attrs['msi_format'] = 2
            h5f.attrs[MANIFOLD_ATTRIBUTE] = ElectronicManifold(('S0', 'S1'), method_label=LEVEL).to_json()
        with pytest.raises(VeloxChemError, match='is a manifold database'):
            mark_single_state_database(manifold_file, self.manifold(), 'Test')

    def test_runs_of_another_state_refuse_the_file(self, tmp_path):

        ground = single_state_file(tmp_path / 'ground.h5')
        excited = single_state_file(tmp_path / 'excited.h5')
        mark_single_state_database(excited, self.manifold(), 'Test')

        # the ground-state classes (manifold None) as before, and they refuse the marked file
        check_database_manifold(ground, None, 'Test')
        with pytest.raises(VeloxChemError, match='single-state database of an excited state'):
            check_database_manifold(excited, None, 'Test')
        # the run on S1 of the same level reads it, another state or level and the ground-state file are refused
        check_database_manifold(excited, self.manifold(), 'Test')
        with pytest.raises(VeloxChemError, match='State, method and representation'):
            check_database_manifold(excited, self.manifold('S2'), 'Test')
        with pytest.raises(VeloxChemError, match='State, method and representation'):
            check_database_manifold(excited, self.manifold(level='cusp mrsf rohf/def2-svp'), 'Test')
        with pytest.raises(VeloxChemError, match='single-state database \\(the ground state S0\\)'):
            check_database_manifold(ground, self.manifold(), 'Test')
        # a new file passes
        check_database_manifold(tmp_path / 'new.h5', self.manifold(), 'Test')

    def test_dynamics_compare_the_state(self, tmp_path):

        ground = single_state_file(tmp_path / 'ground.h5')
        excited = single_state_file(tmp_path / 'excited.h5')
        mark_single_state_database(excited, self.manifold(), 'Test')

        check_database_state(ground, None, 'Test')
        check_database_state(ground, 'S0', 'Test')
        check_database_state(excited, 'S1', 'Test')
        with pytest.raises(VeloxChemError, match="holds the state S1, but the run is for S0 \\(set electronic_state"):
            check_database_state(excited, None, 'Test')
        with pytest.raises(VeloxChemError, match='holds the state S1, but the run is for S2'):
            check_database_state(excited, 'S2', 'Test')
        manifold_file = tmp_path / 'manifold.h5'
        with h5py.File(manifold_file, 'w') as h5f:
            h5f.attrs['msi_format'] = 2
            h5f.attrs[MANIFOLD_ATTRIBUTE] = ElectronicManifold(('S0', 'S1'), method_label=LEVEL).to_json()
        for state in (None, 'S1'):
            with pytest.raises(VeloxChemError, match='is a manifold database \\(.*S0, S1'):
                check_database_state(manifold_file, state, 'Test')
        with pytest.raises(VeloxChemError, match='holds the state S0, but the run is for S1'):
            check_database_state(ground, 'S1', 'Test')
        check_database_state(tmp_path / 'new.h5', 'S1', 'Test')

    def test_reference_file_of_a_state(self, tmp_path):

        collector = IMDatabasePointCollecter(ostream=silent())
        labels = methaniminium().get_labels()
        ground = tmp_path / 'ref.h5'
        excited = tmp_path / 'ref_S1.h5'
        collector._write_reference_file_metadata(ground, labels, 1, 1)
        collector._write_reference_file_metadata(excited, labels, 1, 1, electronic_state='S1')
        with h5py.File(ground, 'r') as h5f:
            assert 'electronic_state' not in h5f.attrs
        with h5py.File(excited, 'r') as h5f:
            assert h5f.attrs['electronic_state'] == 'S1'

        assert collector.extract_reference_structures_h5(ground, [0], labels, 1, 1) == {
            0: {'molecules': [], 'qm_energies': [], 'qm_gradients': [], 'im_energies': []}}
        collector.extract_reference_structures_h5(excited, [0], labels, 1, 1, expected_state='S1')
        with pytest.raises(VeloxChemError, match='S1'):
            collector.extract_reference_structures_h5(excited, [0], labels, 1, 1)
        with pytest.raises(VeloxChemError, match='S1'):
            collector.extract_reference_structures_h5(ground, [0], labels, 1, 1, expected_state='S1')


class TestDriver:

    def test_level_and_method_labels(self):

        driver = s1_driver()
        assert driver.get_level_label() == LEVEL
        assert driver.get_method_label() == LEVEL + ', S1'
        driver.state = 0
        assert driver.get_method_label() == LEVEL + ', S0'

    @pytest.mark.parametrize('retry', [False, True])
    def test_failure_mode(self, tmp_path, retry):

        driver = s1_driver()
        driver.work_dir = str(tmp_path)
        driver.retry = retry
        calls = []

        def failing(molecule, derivative, guess):
            calls.append(guess)
            raise CuspRunFailure('cusp refused the analytic Hessian')

        driver._run_once = failing
        # a stored-orbitals start, so that the retry applies
        driver._orbital_guess = lambda molecule: (0, None)
        molecule = methaniminium()

        assert driver.failure_mode == 'stop'
        with pytest.raises(VeloxChemError, match='refused the analytic Hessian'):
            driver._run(molecule, 2)
        assert len(calls) == (2 if retry else 1)

        calls.clear()
        driver.failure_mode = 'raise'
        with pytest.raises(CuspRunFailure, match='refused the analytic Hessian') as caught:
            driver._run(molecule, 2)
        # the failure itself, not the VeloxChemError of assert_msg_critical
        assert not isinstance(caught.value, VeloxChemError)
        assert len(calls) == (2 if retry else 1)
        if retry:
            assert 'the run from stored orbitals before it failed as well' in str(caught.value)

        driver.failure_mode = 'continue'
        with pytest.raises(VeloxChemError, match="failure_mode must be 'stop' or 'raise'"):
            driver._run(molecule, 2)


class TestGateRule:

    def record(self, flags):

        record = QualityRecord(('S0', 'S1', 'S2'))
        record.flags = list(flags)
        return record

    def test_refuse_flags(self):

        gate = QualityGate({'refuse_flags': ['root_flip', 'reference_jump']})
        assert gate.check(self.record([])).passed
        assert gate.check(self.record(['S2: low_overlap'])).passed
        decision = gate.check(self.record(['S1: root_flip', 'S2: root_flip', 'reference_jump']))
        assert not decision.passed
        assert decision.failures[0][2] == ['S1: root_flip', 'S2: root_flip', 'reference_jump']
        assert 'refuse_flags' in decision.message()

    @pytest.mark.parametrize('names', [[], ['flip'], 'root_flip', [1]])
    def test_wrong_flags(self, names):

        with pytest.raises(VeloxChemError, match='refuse_flags'):
            QualityGate({'refuse_flags': names})


class TestGeneratorScope:

    def test_constructor(self):

        generator = IMForceFieldGenerator(s1_driver(), ostream=silent(), electronic_state='S1')
        assert generator.electronic_state == 'S1'
        assert generator.excited_state_settings == EXCITED_STATE_SETTINGS_DEFAULTS
        assert generator._database_name_key(0) == 'S1'
        # without electronic_state the default database name is that of the root
        assert IMForceFieldGenerator(CuspMrsfDriver(ostream=silent()), ostream=silent())._database_name_key(0) == 0

    def test_driver_must_compute_the_state(self):

        with pytest.raises(VeloxChemError, match='the cusp driver must target the ground state'):
            IMForceFieldGenerator(s1_driver(), ostream=silent())
        with pytest.raises(VeloxChemError, match='the driver computes S1'):
            IMForceFieldGenerator(s1_driver(), ostream=silent(), electronic_state='S2')
        with pytest.raises(VeloxChemError, match='a singlet state'):
            IMForceFieldGenerator(CuspMrsfDriver(ostream=silent()), ostream=silent(), electronic_state='S0')
        triplet = s1_driver()
        triplet.spin = 'triplet'
        with pytest.raises(VeloxChemError, match='the driver computes T2'):
            IMForceFieldGenerator(triplet, ostream=silent(), electronic_state='S1')

    def test_a_driver_changed_after_the_constructor(self):

        # the ground-state generator whose cusp driver was set to S1 afterwards (the check was only in the
        # constructor before)
        driver = CuspMrsfDriver(ostream=silent())
        generator = IMForceFieldGenerator(driver, ostream=silent())
        generator._check_electronic_state_scope()
        driver.state = 1
        with pytest.raises(VeloxChemError, match='it was changed after the constructor'):
            generator._check_electronic_state_scope()

        driver = s1_driver()
        generator = IMForceFieldGenerator(driver, ostream=silent(), electronic_state='S1')
        generator.add_conformal_structures = False
        generator._check_electronic_state_scope()
        driver.state = 2
        with pytest.raises(VeloxChemError, match='the driver computes S2'):
            generator._check_electronic_state_scope()

    def test_ground_state_parts_are_refused(self):

        generator = IMForceFieldGenerator(s1_driver(), ostream=silent(), electronic_state='S1')
        # the default of add_conformal_structures is True: it must be switched off
        with pytest.raises(VeloxChemError, match='add_conformal_structures = False'):
            generator._check_electronic_state_scope()
        generator.add_conformal_structures = False
        generator._check_electronic_state_scope()

        for name, value, message in (('seed_conformer_network', True, 'network seed stage'),
                                     ('roots_to_follow', [0, 1], 'roots_to_follow must be \\[0\\]')):
            saved = getattr(generator, name)
            setattr(generator, name, value)
            with pytest.raises(VeloxChemError, match=message):
                generator._check_electronic_state_scope()
            setattr(generator, name, saved)

        generator.sampling_settings = dict(generator.sampling_settings, enabled=True)
        with pytest.raises(VeloxChemError, match='xTB pre-screen'):
            generator._check_electronic_state_scope()


class TestMonitor:

    def monitor(self, tmp_path, nstates=4, **changes):

        driver = s1_driver(nstates)
        driver.work_dir = str(tmp_path / 'run')
        monitor = ExcitedStateMonitor('S1', settings(**changes), driver, tmp_path / 'im_database_S1.h5',
                                      ostream=silent())
        return monitor, driver

    def test_checks_before_any_qm(self, tmp_path):

        with pytest.raises(VeloxChemError, match='needs at least 3'):
            self.monitor(tmp_path, nstates=2, gap_window_ev={'above': 0.1}, failure_action='reset')
        self.monitor(tmp_path, nstates=2)
        with pytest.raises(VeloxChemError, match='a singlet excited state'):
            ExcitedStateMonitor('S0', settings(), CuspMrsfDriver(ostream=silent()), tmp_path / 'db.h5')
        with pytest.raises(VeloxChemError, match='the driver computes S1'):
            ExcitedStateMonitor('S2', settings(), s1_driver(), tmp_path / 'db.h5')
        with pytest.raises(VeloxChemError, match="needs excited_state_settings\\['quality_rules'\\]"):
            ExcitedStateMonitor('S1', dict(EXCITED_STATE_SETTINGS_DEFAULTS), s1_driver(), tmp_path / 'db.h5')

        monitor, driver = self.monitor(tmp_path)
        assert monitor.tracked_states == ('S0', 'S1', 'S2')
        assert monitor.manifold.same_data_as(ElectronicManifold(('S1', ), method_label=LEVEL))
        assert monitor.states_dir == tmp_path / 'im_database_S1_states'
        assert monitor.log_file == tmp_path / 'im_database_S1_excited_state_log.jsonl'
        entry = monitor.history_entry()
        assert entry['electronic_state'] == 'S1' and entry['electronic_level'] == LEVEL
        assert entry['nstates'] == 4 and entry['both_spins'] is True
        assert entry['excited_state_settings']['quality_rules'] == 'record_only'
        assert any('record only' in line for line in monitor.describe())

    def test_tracked_run_sets_and_restores_the_driver(self, tmp_path):

        monitor, driver = self.monitor(tmp_path)
        molecule = methaniminium()
        with monitor.tracked_run(molecule, monitor.datapoint_states_file('point_1')) as references:
            assert references == []
            assert driver.states_file == str(monitor.states_dir / 'point_1.cuspsta')
            assert driver.states_reference is None and driver.failure_mode == 'raise'
            assert monitor.states_dir.is_dir()
        assert driver.states_file is None and driver.states_reference is None and driver.failure_mode == 'stop'

        # also when the run fails
        with pytest.raises(CuspRunFailure):
            with monitor.tracked_run(molecule, monitor.datapoint_states_file('point_1')):
                raise CuspRunFailure('failed')
        assert driver.states_file is None and driver.failure_mode == 'stop'

    def test_seed_datapoints_and_checks(self, tmp_path):

        monitor, driver = self.monitor(tmp_path)
        seed = methaniminium()

        # the first seed: no reference, its roots are the states of their labels
        with monitor.tracked_run(seed, monitor.datapoint_states_file('point_1')):
            fake_run(driver, seed)
        assessment = monitor.assess('seed', seed, 'point_1')
        assert assessment.admitted and assessment.window is None and assessment.gate is None
        assert assessment.record.states == ['S0', 'S1', 'S2']
        assert assessment.gaps['below_ev'] == pytest.approx(0.20 * 27.211386, rel=1.0e-5)
        assert assessment.gaps['above_ev'] == pytest.approx(0.10 * 27.211386, rel=1.0e-5)
        assert (monitor.states_dir / 'point_1.json').is_file()
        monitor.register_datapoint('point_1', seed)
        assert monitor.nearest_datapoint(moved(0.02))[0] == 'point_1'

        # the first check: one reference (the datapoint), S1 and S2 swapped
        first = moved(0.02)
        check_file = monitor.next_check_states_file()
        assert check_file.name == 'check_000001.cuspsta'
        with monitor.tracked_run(first, check_file) as references:
            assert [item['reference'] for item in references] == ['nearest_datapoint']
            assert driver.states_reference == [str(monitor.datapoint_states_file('point_1'))]
            fake_run(driver, first, matrices=[SWAP_12])
        assessment = monitor.assess('check', first, check_file.stem, step=10, numbers={'qm_energy': -94.3})
        # record only: admitted, with the flags
        assert assessment.admitted and assessment.reasons == []
        assert assessment.record.roots == {'S0': 0, 'S1': 2, 'S2': 1}
        assert assessment.record.flags == ['S1: root_flip', 'S2: root_flip']
        assert assessment.record.reference_point == str(monitor.datapoint_states_file('point_1'))

        # the second check: two references, the datapoint and the first check
        second = moved(0.04)
        with monitor.tracked_run(second, monitor.next_check_states_file()) as references:
            assert [item['reference'] for item in references] == ['nearest_datapoint', 'previous_check']
            assert references[1]['label'] == 'check_000001'
            fake_run(driver, second, matrices=[SWAP_12, np.eye(4)])
        assessment = monitor.assess('check', second, 'check_000002', step=20)
        # the record is filled from the nearest datapoint (record only: the first reference that was assigned)
        assert assessment.record.flags == ['S1: root_flip', 'S2: root_flip']
        assert assessment.references[1]['tracking_flags'] == []
        # only the last check's states file is kept
        assert not check_file.exists() and (monitor.states_dir / 'checks' / 'check_000002.cuspsta').is_file()

        lines = log_lines(monitor)
        assert [line['event'] for line in lines] == ['seed', 'check', 'check']
        assert lines[1]['step'] == 10 and lines[1]['numbers'] == {'qm_energy': -94.3}
        assert lines[1]['references'][0]['overlap']['matrix'] == SWAP_12
        assert lines[1]['references'][0]['tracking']['S1']['root'] == 2
        assert lines[2]['primary_reference'] == 'nearest_datapoint'
        assert lines[0]['geometry_xyz'].startswith('6')
        assert QualityRecord.from_dict(lines[1]['record']).flags == ['S1: root_flip', 'S2: root_flip']
        assert monitor.counts == {'seeds': 1, 'datapoints': 0, 'checks': 2, 'refused': 0, 'inside_window': 0,
                                  'failures': 0}

        # after a reset the last check is no reference
        monitor.after_reset()
        assert not (monitor.states_dir / 'checks' / 'check_000002.cuspsta').exists()
        with monitor.tracked_run(second, monitor.next_check_states_file()) as references:
            assert [item['reference'] for item in references] == ['nearest_datapoint']

    def test_gap_window(self, tmp_path):

        monitor, driver = self.monitor(tmp_path, gap_window_ev={'below': 1.0, 'above': 1.0},
                                       failure_action='reset')
        seed = methaniminium()
        # a seed inside the window is admitted (and logged)
        close = (-94.50, -94.48, -94.20, -94.10)
        with monitor.tracked_run(seed, monitor.datapoint_states_file('point_1')):
            fake_run(driver, seed, singlets=close)
        assessment = monitor.assess('seed', seed, 'point_1')
        assert assessment.admitted and assessment.window == 'inside'
        monitor.register_datapoint('point_1', seed)

        # a check inside the window: not admitted, the action of the settings
        with monitor.tracked_run(moved(0.02), monitor.next_check_states_file()):
            fake_run(driver, moved(0.02), singlets=close)
        assessment = monitor.assess('check', moved(0.02), 'check_000001')
        assert not assessment.admitted and assessment.reasons == ['inside the gap window']
        assert log_lines(monitor)[-1]['action'] == 'reset'

        # a datapoint inside the window: not inserted, its states file removed
        path = monitor.datapoint_states_file('point_2')
        with monitor.tracked_run(moved(0.03), path):
            fake_run(driver, moved(0.03), singlets=(-94.50, -94.30, -94.29, -94.10))
        assessment = monitor.assess('datapoint', moved(0.03), 'point_2')
        assert not assessment.admitted and not path.exists()
        assert not (monitor.states_dir / 'point_2.json').exists()
        assert log_lines(monitor)[-1]['action'] == 'not inserted'

        # outside the window
        with monitor.tracked_run(moved(0.03), path):
            fake_run(driver, moved(0.03))
        assessment = monitor.assess('datapoint', moved(0.03), 'point_2')
        assert assessment.admitted and assessment.window == 'outside' and path.is_file()
        assert monitor.counts['refused'] == 2 and monitor.counts['inside_window'] == 3

    def test_each_side_of_the_window(self, tmp_path):

        # only the gap to the state above is limited (0.5 eV); 0.27 eV below, 2.7 eV above: outside
        monitor, driver = self.monitor(tmp_path, gap_window_ev={'above': 0.5}, failure_action='continue')
        seed = methaniminium()
        with monitor.tracked_run(seed, monitor.datapoint_states_file('point_1')):
            fake_run(driver, seed, singlets=(-94.50, -94.49, -94.39, -94.10))
        assert monitor.assess('seed', seed, 'point_1').window == 'outside'
        # 2.7 eV below, 0.27 eV above: inside
        with monitor.tracked_run(moved(0.02), monitor.next_check_states_file()):
            fake_run(driver, moved(0.02), singlets=(-94.50, -94.40, -94.39, -94.10))
        assessment = monitor.assess('check', moved(0.02), 'check_000001')
        assert assessment.window == 'inside' and not assessment.admitted

    def test_gate(self, tmp_path):

        monitor, driver = self.monitor(tmp_path, quality_rules={'refuse_flags': ['root_flip']},
                                       failure_action='continue', tracking_reference='nearest_datapoint')
        seed = methaniminium()
        with monitor.tracked_run(seed, monitor.datapoint_states_file('point_1')):
            fake_run(driver, seed)
        assert monitor.assess('seed', seed, 'point_1').admitted
        monitor.register_datapoint('point_1', seed)

        with monitor.tracked_run(moved(0.02), monitor.next_check_states_file()):
            fake_run(driver, moved(0.02), matrices=[SWAP_12])
        assessment = monitor.assess('check', moved(0.02), 'check_000001')
        assert not assessment.admitted and 'refuse_flags' in assessment.reasons[0]
        assert log_lines(monitor)[-1]['gate']['passed'] is False
        assert log_lines(monitor)[-1]['action'] == 'continue'

        with monitor.tracked_run(moved(0.03), monitor.next_check_states_file()):
            fake_run(driver, moved(0.03), matrices=[np.eye(4), np.eye(4)])
        assert monitor.assess('check', moved(0.03), 'check_000002').admitted

    def test_a_datapoint_without_states_is_no_reference(self, tmp_path):

        monitor, driver = self.monitor(tmp_path)
        monitor.register_datapoint('point_1', methaniminium())
        assert monitor.nearest_datapoint(moved(0.02)) == (None, None)
        monitor.datapoint_states_file('point_1').parent.mkdir(parents=True)
        monitor.datapoint_states_file('point_1').write_bytes(b'x')
        assert monitor.nearest_datapoint(moved(0.02))[0] == 'point_1'

    def test_higher_state(self, tmp_path):

        # S2: the rows are S1, S2, S3, each expected at its own root (not at its position among the rows)
        driver = s1_driver(4)
        driver.state = 2
        monitor = ExcitedStateMonitor('S2', settings(), driver, tmp_path / 'db.h5', ostream=silent())
        assert monitor.tracked_states == ('S1', 'S2', 'S3')
        seed = methaniminium()
        with monitor.tracked_run(seed, monitor.datapoint_states_file('point_1')):
            fake_run(driver, seed)
        monitor.assess('seed', seed, 'point_1')
        monitor.register_datapoint('point_1', seed)
        with monitor.tracked_run(moved(0.02), monitor.next_check_states_file()):
            fake_run(driver, moved(0.02))
        assessment = monitor.assess('check', moved(0.02), 'check_000001')
        assert assessment.record.roots == {'S1': 1, 'S2': 2, 'S3': 3} and assessment.record.flags == []
        assert assessment.gaps['below_ev'] == pytest.approx(0.10 * 27.211386, rel=1.0e-5)

    def test_failure_is_logged(self, tmp_path):

        monitor, driver = self.monitor(tmp_path)
        path = monitor.datapoint_states_file('point_3')
        with pytest.raises(CuspRunFailure):
            with monitor.tracked_run(methaniminium(), path):
                path.write_bytes(b'half')
                raise CuspRunFailure('no convergence')
        monitor.log_failure('datapoint', methaniminium(), CuspRunFailure('no convergence'), label='point_3', step=7)
        assert not path.exists()
        line = log_lines(monitor)[-1]
        assert line['event'] == 'failure' and line['kind'] == 'datapoint' and line['step'] == 7
        assert 'no convergence' in line['message'] and monitor.counts['failures'] == 1


class StubImpes:
    """The interpolation result the collector compares with QM."""

    class Coordinate:
        energy = -94.25
        gradient = np.zeros((6, 3))

    impes_coordinate = Coordinate()


class StubSimulation:

    def __init__(self):
        self.saved = []

    def saveState(self, name):
        self.saved.append(name)


class TestCollector:

    def collector(self, tmp_path, **changes):

        driver = s1_driver()
        driver.work_dir = str(tmp_path / 'run')
        monitor = ExcitedStateMonitor('S1', settings(**changes), driver, tmp_path / 'im_database_S1.h5',
                                      ostream=silent())
        collector = IMDatabasePointCollecter(ostream=silent())
        collector.excited_state_monitor = monitor
        collector.drivers = {'gs': (driver, None, None), 'es': None}
        collector.basis_set_label = {'gs': 'def2-svp'}
        collector.roots_to_follow = [0]
        collector.current_state = 0
        collector.impes_drivers = {0: StubImpes()}
        collector.energy_threshold = 1.0e-6
        collector.gradient_rmsd_thrsh = 1.0e-6
        collector.step = 42
        collector.point_checker = 5
        collector.last_point_added = 0
        collector.simulation = StubSimulation()
        collector.qm_data_point_dict = {0: [object()]}
        collector.sampling_enabled = False
        collector.confidence_radius_optimized = True
        collector._compute_energy = lambda drv, molecule, basis: (np.array([fake_run(drv, molecule)['energy']]),
                                                                  None, None)
        collector._compute_gradient = lambda drv, molecule, basis, scf, rsp: [np.zeros((6, 3))]
        collector._compute_hessian = lambda drv, molecule, basis: [np.zeros((18, 18))]
        return collector, monitor, driver

    def test_a_check_inside_the_window_resets(self, tmp_path):

        collector, monitor, driver = self.collector(tmp_path, gap_window_ev={'below': 10.0},
                                                    failure_action='reset')
        collector.add_a_point = True
        collector.point_correlation_check(moved(0.02))

        assert collector.add_a_point is False and collector._force_reset_to_start is True
        assert collector.point_checker == 0 and collector.last_point_added == 4
        line = log_lines(monitor)[-1]
        assert line['event'] == 'check' and line['step'] == 42 and line['admitted'] is False
        assert line['numbers']['qm_energy'] == pytest.approx(-94.30)
        assert line['numbers']['msi_energy'] == pytest.approx(-94.25)
        # the driver's settings are those of before the check
        assert driver.states_file is None and driver.failure_mode == 'stop'

    def test_a_check_inside_the_window_continues(self, tmp_path):

        collector, monitor, driver = self.collector(tmp_path, gap_window_ev={'below': 10.0},
                                                    failure_action='continue')
        collector.add_a_point = True
        collector.point_correlation_check(moved(0.02))
        assert collector.add_a_point is False and collector._force_reset_to_start is False
        assert collector.point_checker == 5

    def test_a_failed_check_resets(self, tmp_path):

        collector, monitor, driver = self.collector(tmp_path)

        def failing(drv, molecule, basis):
            assert drv.failure_mode == 'raise'
            raise CuspRunFailure('cusp: SCF not converged')

        collector._compute_energy = failing
        collector.add_a_point = True
        collector._excited_state_point_correlation_check(moved(0.02))

        assert collector.add_a_point is False and collector._force_reset_to_start is True
        assert collector.point_checker == 0 and collector._added_point_restart is None
        assert collector.confidence_radius_optimized is True
        line = log_lines(monitor)[-1]
        assert line['event'] == 'failure' and line['kind'] == 'check' and line['step'] == 42
        assert driver.failure_mode == 'stop' and driver.states_file is None

    def test_a_refused_datapoint_is_not_inserted(self, tmp_path, monkeypatch):

        collector, monitor, driver = self.collector(tmp_path, gap_window_ev={'below': 10.0},
                                                    failure_action='reset')
        prepared = []
        monkeypatch.setattr(collecter_module, 'prepare_qm_data',
                            lambda drivers, molecule, with_hessian: prepared.append(with_hessian))
        collector._added_point_restart = ('molecule', 2)
        molecule = moved(0.02)
        collector.add_point([(molecule, None, [0], {'bonds': [], 'angles': [], 'dihedrals': [],
                                                    'impropers': []})])

        assert prepared == [True]
        assert collector.qm_data_point_dict[0] != [] and len(collector.qm_data_point_dict[0]) == 1
        assert collector._excited_point_refused is True and collector._force_reset_to_start is True
        assert collector._added_point_restart is None
        assert not monitor.datapoint_states_file('point_2').exists()
        line = log_lines(monitor)[-1]
        assert line['event'] == 'datapoint' and line['label'] == 'point_2' and line['action'] == 'not inserted'
        assert collector.simulation.saved == ['checkpoint.xml']

    def test_a_failed_datapoint_is_logged_with_its_structure(self, tmp_path, monkeypatch):

        collector, monitor, driver = self.collector(tmp_path)

        def check(molecule):
            # every QM run of the check raises instead of stopping, the relaxation's as well
            assert driver.failure_mode == 'raise'
            collector._excited_qm_stage = 'relaxation'
            relaxed = moved(0.05)
            collector._excited_qm_stage = 'datapoint'
            collector._excited_added_molecule = relaxed
            collector.confidence_radius_optimized = False
            raise CuspRunFailure('cusp refused the analytic Hessian')

        collector.point_correlation_check = check
        collector.confidence_radius_optimized = True
        collector._excited_state_point_correlation_check(moved(0.02))
        line = log_lines(monitor)[-1]
        assert line['kind'] == 'datapoint' and line['geometry_xyz'] == moved(0.05).get_xyz_string()
        assert collector.confidence_radius_optimized is True


class TestCollectorRadii:

    def test_radii_stay_fitted_after_a_refused_datapoint(self, tmp_path):

        collector, monitor, driver = TestCollector().collector(tmp_path)

        def check(molecule):
            # what point_correlation_check does before a datapoint that add_point does not insert
            collector.confidence_radius_optimized = False
            collector._excited_point_refused = True

        collector.point_correlation_check = check
        collector._excited_state_point_correlation_check(moved(0.02))
        assert collector.confidence_radius_optimized is True

        def added(molecule):
            collector.confidence_radius_optimized = False

        collector.point_correlation_check = added
        collector._excited_state_point_correlation_check(moved(0.02))
        assert collector.confidence_radius_optimized is False


class StopAfterCheck(Exception):
    """Raised where OpenMMIMDynamics.run_immm would read the datapoints."""


class TestDynamics:

    def dynamics(self, settings, state):
        """
        OpenMMIMDynamics up to the database check of run_immm (the reading of
        the datapoints raises StopAfterCheck).
        """

        pytest.importorskip('openmm')
        from veloxchem.openmmimdynamics import OpenMMIMDynamics

        dynamics = object.__new__(OpenMMIMDynamics)
        dynamics.system = object()
        dynamics.molecule = Molecule.read_xyz_string(fx.ETHANOL_XYZ)
        dynamics.interpolation_settings = [settings]
        dynamics.roots_z_matrix = {0: fx.ETHANOL_Z_MATRIX}
        dynamics.baseline = NO_BASELINE
        dynamics.symmetry_information = {'gs': [], 'es': ()}
        dynamics.electronic_state = state

        def stop(root, inv_sqrt_masses):
            raise StopAfterCheck()

        dynamics._reload_interpolation_root_from_hdf5 = stop
        return dynamics

    def test_state_of_the_database(self, tmp_path):

        _, _, _, datapoints, _ = fx.reference_database(fx.ETHANOL_XYZ, fx.ETHANOL_Z_MATRIX,
                                                       ('inverse', True, 2, 2, False), n_points=1)
        filename = tmp_path / 'im_database_S1.h5'
        datapoints[0].write_hdf5(str(filename), 'point_1')
        settings = dict(fx.im_settings('inverse', 2, 2, False), use_mass_weight=True, imforcefield_file=str(filename))

        # an unmarked database: the ground state as before, refused for S1
        with pytest.raises(StopAfterCheck):
            self.dynamics(settings, None).run_immm(nsteps=1)
        with pytest.raises(VeloxChemError, match='holds the state S0, but the run is for S1'):
            self.dynamics(settings, 'S1').run_immm(nsteps=1)

        mark_single_state_database(filename, ElectronicManifold(('S1', ), method_label=LEVEL), 'Test')
        # the datapoints read as before (the mark is a file attribute)
        driver = InterpolationDriver(fx.ETHANOL_Z_MATRIX)
        driver.update_settings(settings)
        assert driver.read_labels()[0] == ['point_1']
        with pytest.raises(StopAfterCheck):
            self.dynamics(settings, 'S1').run_immm(nsteps=1)
        with pytest.raises(VeloxChemError, match='single-state database of an excited state'):
            self.dynamics(settings, None).run_immm(nsteps=1)
        with pytest.raises(VeloxChemError, match='holds the state S1, but the run is for S2'):
            self.dynamics(settings, 'S2').run_immm(nsteps=1)
