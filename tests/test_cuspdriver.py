"""
The cusp drivers (cuspdriver.py) and their use as the QM driver of the MSI
construction.

Sections, one test class each:
    1  TestCuspInput      the input of every driver kind and derivative order
                          (geometry in bohr at full precision, 'symmetry no',
                          the grid always written, the state keywords); no
                          cusp run
    2  TestCuspGenerator  IMForceFieldGenerator takes a cusp driver of the
                          ground state (with the cusp gradient and Hessian
                          drivers and the xTB sampling triple) and refuses
                          an excited target state and the energy-only
                          coupled-cluster models; no QM run
    3  TestCuspStart      the SCF start of a run (no cusp run): the orbital
                          files and the stability analysis in the input, the
                          cache key without them, the orbital store (nearest
                          geometry, displacement limit, separation, size),
                          which runs get the stability analysis, the result
                          store, and the retry of a failed run from stored
                          orbitals
    4  TestCuspRuns       water/def2-SVP with the cusp program (skipped
                          without one: the attribute program, the environment
                          variable CUSP or 'cusp' on the PATH; a cusp with
                          scf_guess_file and scf_orbitals_out): the analytic
                          gradient against central differences of energies,
                          one cusp run for E, G and H at a geometry, a
                          constrained geomeTRIC optimisation, the RI-CC2
                          gradient against differences of energies, and the
                          start from the previous orbitals of a turned and
                          deformed molecule
"""

import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from veloxchem.molecule import Molecule
from veloxchem.cuspdriver import (CuspDriver, CuspTddftDriver, CuspMrsfDriver, CuspCasscfDriver, CuspCcDriver,
                                  CuspGradientDriver, CuspHessianDriver, CuspRunFailure)
from veloxchem.optimizationdriver import OptimizationDriver
from veloxchem.imforcefieldgenerator import IMForceFieldGenerator
from veloxchem.xtbdriver import XtbDriver
from veloxchem.errorhandler import VeloxChemError


def _water():

    return Molecule.read_str("""O 0.0 0.0 0.117
H 0.0 0.757 -0.469
H 0.05 -0.760 -0.475""")


def _cusp_program():

    program = os.environ.get('CUSP') or shutil.which('cusp')
    if program is None or not Path(program).is_file():
        return None
    return program


class TestCuspInput:

    def test_ground_state_input(self):

        drv = CuspTddftDriver()
        mol = _water()
        text = drv._input_text(mol, 2)
        lines = [line.split() for line in text.splitlines()]

        assert ['symmetry', 'no'] in lines
        assert ['units', 'bohr'] in lines
        assert ['grid', '4'] in lines
        assert ['method', 'rks'] in lines
        assert ['functional', 'pbe0'] in lines
        assert ['molecular_gradient', 'yes'] in lines
        assert ['molecular_hessian', 'yes'] in lines
        assert not any(line and line[0].startswith('tddft') for line in lines)

        # the geometry block reproduces the coordinates bitwise
        start = text.splitlines().index('geometry') + 1
        coords = np.array([[float(x) for x in line.split()[1:]] for line in text.splitlines()[start:start + 3]])
        assert np.array_equal(coords, mol.get_coordinates_in_bohr())

        # derivative 0: no derivative keywords; the cache key ignores the order
        text0 = drv._input_text(mol, 0)
        assert 'molecular_gradient' not in text0 and 'molecular_hessian' not in text0

    def test_hartree_fock_has_no_grid(self):

        drv = CuspTddftDriver()
        drv.method = 'rhf'
        text = drv._input_text(_water(), 1)
        assert 'grid' not in text and 'functional' not in text

    def test_excited_state_input(self):

        drv = CuspTddftDriver()
        drv.state = 2
        drv.nstates = 1
        lines = [line.split() for line in drv._input_text(_water(), 2).splitlines()]

        assert ['tddft', 'singlet'] in lines
        assert ['tddft_tda', 'yes'] in lines
        assert ['tddft_states', '2'] in lines
        assert ['tddft_gradient', '2'] in lines
        assert ['tddft_hessian', 'analytic'] in lines
        assert not drv.is_ground_state()

    def test_mrsf_input(self):

        drv = CuspMrsfDriver()
        lines = [line.split() for line in drv._input_text(_water(), 1).splitlines()]

        assert ['multiplicity', '3'] in lines
        assert ['method', 'roks'] in lines
        assert ['tddft', 'mrsf'] in lines
        assert ['tddft_gradient', 'S0'] in lines
        assert drv.is_ground_state()

        drv.spin = 'triplet'
        assert drv.state_label() == 'T1' and not drv.is_ground_state()

        mol = _water()
        mol.set_multiplicity(3)
        with pytest.raises(VeloxChemError):
            drv._input_text(mol, 0)

    def test_casscf_input(self):

        drv = CuspCasscfDriver()
        with pytest.raises(VeloxChemError):
            drv._input_text(_water(), 0)

        drv.active = (4, 4)
        drv.nstates = 3
        drv.state = 1
        lines = [line.split() for line in drv._input_text(_water(), 2).splitlines()]

        assert ['mcscf', 'casscf'] in lines
        assert ['mcscf_active', '4', '4'] in lines
        assert ['mcscf_states', '3'] in lines
        assert ['mcscf_gradient_state', '2'] in lines
        assert ['mcscf_hessian', 'analytic'] in lines

        drv.state = 3
        with pytest.raises(VeloxChemError):
            drv._input_text(_water(), 0)

    def test_coupled_cluster_input(self):

        drv = CuspCcDriver()
        lines = [line.split() for line in drv._input_text(_water(), 2).splitlines()]

        assert ['method', 'rhf'] in lines
        assert ['cc2', 'ri'] in lines
        assert ['frozen_core', 'yes'] in lines
        assert ['molecular_gradient', 'yes'] in lines
        assert ['molecular_hessian', 'yes'] in lines
        assert ['cc2_hessian', 'analytic'] in lines
        assert drv.max_derivative() == 2

        drv.model = 'cc3'
        lines = [line.split() for line in drv._input_text(_water(), 0).splitlines()]
        assert ['cc', 'ri'] in lines and ['cc_model', 'cc3'] in lines
        assert drv.max_derivative() == 0
        # no SCF gradient in place of a CC3 one
        with pytest.raises(VeloxChemError):
            drv.compute(_water(), derivative=1)

        drv.model = 'cc2'
        drv.method = 'rks'
        with pytest.raises(VeloxChemError):
            drv._input_text(_water(), 0)

    def test_extra_keywords_and_scf_block(self):

        drv = CuspTddftDriver()
        drv.extra_keywords = {'grid_prune': 'treutler'}
        drv.scf_settings = {'max_iterations': 200}
        text = drv._input_text(_water(), 0)

        assert 'grid_prune treutler' in text
        assert 'scf\n  max_iterations 200\nend' in text


class TestCuspGenerator:

    def test_ground_state_driver(self):

        drv = CuspTddftDriver()
        gen = IMForceFieldGenerator(drv)

        energy_drv, grad_drv, hess_drv = gen.drivers['gs']
        assert energy_drv is drv
        assert isinstance(grad_drv, CuspGradientDriver) and grad_drv.cusp_driver is drv
        assert isinstance(hess_drv, CuspHessianDriver) and hess_drv.cusp_driver is drv
        assert isinstance(gen.sampling_driver['gs'][0], XtbDriver)

    def test_excited_state_refused(self):

        drv = CuspTddftDriver()
        drv.state = 1
        with pytest.raises(VeloxChemError):
            IMForceFieldGenerator(drv)

    def test_energy_only_model_refused(self):

        IMForceFieldGenerator(CuspCcDriver())
        for model in ('ccsd', 'ccsd(t)', 'cc3'):
            drv = CuspCcDriver()
            drv.model = model
            with pytest.raises(VeloxChemError):
                IMForceFieldGenerator(drv)

    def test_optimization_driver_picks_cusp_gradient(self):

        drv = CuspTddftDriver()
        assert isinstance(OptimizationDriver(drv).grad_drv, CuspGradientDriver)


def _rotation(axis, angle):

    axis = np.array(axis, dtype=float) / np.linalg.norm(axis)
    k = np.array([[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]])
    return np.eye(3) + np.sin(angle) * k + (1.0 - np.cos(angle)) * k @ k


class TestCuspStart:

    def test_run_lines_and_cache_key(self):

        drv = CuspMrsfDriver()
        mol = _water()
        key = drv._input_text(mol, 0)
        text = drv._input_text(mol, 1, ['scf_orbitals_out  orbitals_next.cuspor', 'scf_guess_file    orbitals.cuspor'],
                               {'stability': 'follow'})
        lines = [line.split() for line in text.splitlines()]

        assert ['scf_orbitals_out', 'orbitals_next.cuspor'] in lines
        assert ['scf_guess_file', 'orbitals.cuspor'] in lines
        assert 'scf\n  stability follow\nend' in text
        # the start of the run is not part of the cache key
        assert 'scf_' not in key and 'stability' not in key

        # scf_settings come first; a 'stability' there takes precedence
        drv.scf_settings = {'max_iterations': 150, 'stability': 'check'}
        text = drv._input_text(mol, 0, [], {'stability': 'follow'})
        assert 'scf\n  max_iterations 150\n  stability check\nend' in text
        assert drv._stability_note() == ''

    def test_stability_references(self):

        assert CuspMrsfDriver()._stability_note() == ' with stability follow'
        assert CuspTddftDriver()._stability_note() == ''
        drv = CuspTddftDriver()
        drv.method = 'uks'
        assert drv._stability_note() == ' with stability follow'
        drv.stability = None
        assert drv._stability_note() == ''
        drv = CuspCcDriver()
        drv.method = 'uhf'
        assert drv._stability_note() == ' with stability follow'
        # the SCF of a CASSCF is only its start
        drv = CuspCasscfDriver()
        drv.method = 'rohf'
        assert drv._stability_note() == ''

    def test_aligned_displacement(self):

        coords = _water().get_coordinates_in_bohr()
        turned = coords @ _rotation([0.3, -1.0, 0.5], 2.0).T + np.array([1.0, -2.0, 0.5])
        assert CuspDriver._aligned_max_displacement(coords, turned) < 1e-10

        deformed = turned.copy()
        deformed[1] += 0.2 * (deformed[1] - deformed[0]) / np.linalg.norm(deformed[1] - deformed[0])
        shift = CuspDriver._aligned_max_displacement(coords, deformed)
        assert 0.05 < shift < 0.2

        # a mirror image is no rotation
        mirrored = coords * np.array([1.0, 1.0, -1.0])
        assert CuspDriver._aligned_max_displacement(coords, mirrored) >= 0.0

    @staticmethod
    def _store(drv, molecule, content=b'x'):
        """Stores a dummy orbital file for the molecule's geometry (as a run would)."""

        path = drv._get_run_dir() / drv._orbitals_out_name
        path.write_bytes(content)
        drv._store_orbitals(molecule, path)

    @staticmethod
    def _moved(molecule, atom, shift):
        """The molecule with its bond from atom 0 to atom stretched by shift (bohr)."""

        coords = molecule.get_coordinates_in_bohr().copy()
        bond = coords[atom] - coords[0]
        coords[atom] += shift * bond / np.linalg.norm(bond)
        return Molecule(molecule.get_labels(), coords, 'au')

    def test_orbital_store(self, tmp_path):

        drv = CuspMrsfDriver()
        drv.work_dir = tmp_path
        mol = _water()
        assert drv._orbital_guess(mol) == (None, 'no stored orbitals')

        # three geometries; every run starts from the nearest one, not the last one
        a, b, c = mol, self._moved(mol, 1, 0.6), self._moved(mol, 1, 1.2)
        for m, content in ((a, b'a'), (b, b'b'), (c, b'c')):
            self._store(drv, m, content)
        assert len(drv._orbital_store) == 3
        number, reason = drv._orbital_guess(self._moved(mol, 1, 0.1))
        assert reason is None and (tmp_path / drv._orbital_store[number]['file']).read_bytes() == b'a'
        # turned and moved as a whole: still the same geometry
        turned = Molecule(mol.get_labels(), mol.get_coordinates_in_bohr() @ _rotation([1.0, 0.2, 0.3], 1.1).T + 3.0,
                          'au')
        assert drv._nearest_stored_orbitals(turned)[1] < 1e-10

        # beyond the displacement limit from every stored geometry: cusp's own guess
        far = self._moved(mol, 1, 3.0)
        reason = drv._orbital_guess(far)[1]
        assert reason.startswith('nearest stored geometry') and reason.endswith('(limit 1.000)')
        assert drv._nearest_stored_orbitals(far)[1] > 1.0
        drv.orbital_guess_max_displacement = None
        assert drv._orbital_guess(far)[1] is None
        drv.orbital_guess_max_displacement = 1.0

        # within orbital_store_separation of a stored geometry: replaces it
        self._store(drv, self._moved(mol, 1, 0.02), b'a2')
        assert len(drv._orbital_store) == 3
        number, _ = drv._orbital_guess(mol)
        assert (tmp_path / drv._orbital_store[number]['file']).read_bytes() == b'a2'

        # beyond orbital_store_size the least recently used entry goes (here b: a was just replaced, c is newer)
        drv.orbital_store_size = 3
        self._store(drv, self._moved(mol, 1, 2.0), b'd')
        contents = sorted((tmp_path / e['file']).read_bytes() for e in drv._orbital_store.values())
        assert contents == [b'a2', b'c', b'd']
        assert len(list(tmp_path.glob('orbitals_*.cuspor'))) == 3

        # another system or method
        drv.basis = 'def2-tzvp'
        assert drv._orbital_guess(mol) == (None, 'no stored orbitals of this system or method')
        drv.basis = 'def2-svp'

        drv.reset_orbitals()
        assert not list(tmp_path.glob('orbitals_*.cuspor'))
        assert drv._orbital_guess(mol) == (None, 'no stored orbitals')

        drv.orbital_guess = False
        assert drv._orbital_guess(mol) == (None, 'orbital_guess off')

    def test_stability_scope(self):

        # 'needed': every run from cusp's own guess; from stored orbitals only
        # runs without a Z-vector that fails at a saddle point
        mrsf = CuspMrsfDriver()
        assert mrsf._stability_wanted(1, False) and mrsf._stability_wanted(2, False)
        assert not mrsf._stability_wanted(1, True) and not mrsf._stability_wanted(2, True)
        assert mrsf._stability_wanted(0, True)
        # the subspace solver of cphf_precision mixed can converge at a saddle point
        mrsf.extra_keywords = {'cphf_precision': 'mixed'}
        assert mrsf._stability_wanted(1, True)
        mrsf.extra_keywords = {}
        mrsf.stability_scope = 'always'
        assert mrsf._stability_wanted(1, True)
        mrsf.stability_scope = 'sometimes'
        with pytest.raises(VeloxChemError):
            mrsf._stability_wanted(1, True)

        uks = CuspTddftDriver()
        uks.method = 'uks'
        # the ground-state SCF gradient solves no Z-vector
        assert uks._stability_wanted(1, True) and uks._stability_wanted(2, True)
        uks.state = 1
        assert not uks._stability_wanted(1, True) and uks._stability_wanted(0, True)

        # the driver does not see the CC2 Z-vector
        cc2 = CuspCcDriver()
        cc2.method = 'uhf'
        assert cc2._stability_wanted(1, True)

        # closed shells, the start SCF of a CASSCF, no stability or one of scf_settings: never added
        assert not CuspTddftDriver()._stability_wanted(0, False)
        casscf = CuspCasscfDriver()
        casscf.method = 'rohf'
        assert not casscf._stability_wanted(0, False)
        mrsf = CuspMrsfDriver()
        mrsf.stability = None
        assert not mrsf._stability_wanted(0, False)
        mrsf.stability = 'follow'
        mrsf.scf_settings = {'stability': 'check'}
        assert not mrsf._stability_wanted(0, False)

    def test_result_store(self, tmp_path):

        drv = CuspMrsfDriver()
        drv.work_dir = tmp_path
        runs = []

        def run(molecule, derivative):
            runs.append(derivative)
            return {'energy': float(len(runs)), 'derivative': derivative}

        drv._run = run
        mol = _water()
        moved = [self._moved(mol, 1, 0.1 * k) for k in range(4)]
        for m in moved:
            drv.compute(m, 1)
        assert len(runs) == 4

        # an earlier geometry is served from the store, also a lower order; a higher one runs and replaces it
        assert drv.compute(moved[0], 0)['energy'] == 1.0 and drv.get_energy() == 1.0
        assert drv.compute(moved[1], 1)['energy'] == 2.0
        assert len(runs) == 4 and drv.n_reused == 2
        assert drv.compute(moved[0], 2)['energy'] == 5.0 and len(runs) == 5
        assert drv.compute(moved[0], 1)['energy'] == 5.0 and len(runs) == 5
        assert len(drv._result_store) == 4

        # coordinates that passed through text (1e-12 bohr off) are the same geometry; 1e-8 bohr off is not
        labels = mol.get_labels()
        near = Molecule(labels, moved[1].get_coordinates_in_bohr() + 1e-12, 'au')
        assert drv.compute(near, 1)['energy'] == 2.0 and len(runs) == 5
        off = Molecule(labels, moved[1].get_coordinates_in_bohr() + 1e-8, 'au')
        assert drv.compute(off, 1)['energy'] == 6.0 and len(runs) == 6

        # another setting is another surface
        drv.grid = 5
        assert drv.compute(moved[2], 1)['energy'] == 7.0
        drv.grid = 4
        assert drv.compute(moved[2], 1)['energy'] == 3.0 and len(runs) == 7

        # beyond result_store_size the least recently used geometries go when a new result is stored
        drv.result_store_size = 2
        drv.compute(self._moved(mol, 1, 0.5), 1)
        assert len(runs) == 8 and len(drv._result_store) == 2
        assert drv.compute(moved[2], 1)['energy'] == 3.0 and len(runs) == 8
        drv.compute(moved[3], 1)
        assert len(runs) == 9

        drv.clear_cache()
        drv.compute(moved[3], 1)
        assert len(runs) == 10

    def test_unstable_run_from_orbitals_is_repeated(self, tmp_path, monkeypatch):

        # a report whose SCF from stored orbitals stayed unstable is a failure
        # of that run (retried); from cusp's own guess only a warning, and its
        # orbitals are not stored
        drv = CuspMrsfDriver()
        drv.work_dir = tmp_path
        drv.ostream.mute()
        monkeypatch.setattr(CuspDriver, '_program_path', lambda self: 'cusp')
        report = {'run': {'status': 'success'},
                  'scf': {'converged': True, 'energy': -1.0, 'iterations': [{}] * 5,
                          'guess_file': {'used': True, 'rotation_angle': 0.0},
                          'stability': {'hessian': 'rohf_A', 'eigenvalues': [-0.06], 'unstable': True}},
                  'mrsf': {'reference_energy': -1.0, 'spins': [{'spin': 'singlet', 'converged': True,
                                                                 'states': [{'label': 'S0', 'total_energy': -1.5}]}]}}
        inputs = []

        class Done:
            returncode = 0
            stderr = ''

        def fake_run(cmd, cwd=None, **kwargs):
            import json
            inputs.append((Path(cwd) / 'cusp.inp').read_text())
            (Path(cwd) / 'cusp.json').write_text(json.dumps(report))
            (Path(cwd) / drv._orbitals_out_name).write_bytes(b'new')
            return Done()

        monkeypatch.setattr('veloxchem.cuspdriver.subprocess.run', fake_run)
        mol = _water()
        self._store(drv, mol)
        number, _ = drv._orbital_guess(mol)
        with pytest.raises(CuspRunFailure):
            drv._run_once(mol, 0, number)
        # the energy-only run from stored orbitals had the stability analysis
        assert f'scf_guess_file    {drv._orbital_store[number]["file"]}' in inputs[-1]
        assert 'stability follow' in inputs[-1]

        report['scf'].pop('guess_file')
        drv.reset_orbitals()
        res = drv._run_once(mol, 0, None)
        assert res['energy'] == -1.5 and res['scf_start'] == 'guess'
        assert not drv._orbital_store and not (tmp_path / drv._orbitals_out_name).exists()
        assert drv.n_stability == 2

        # stable: stored
        report['scf']['stability'] = {'hessian': 'rohf_A', 'eigenvalues': [0.06], 'unstable': False}
        drv._run_once(mol, 0, None)
        assert len(drv._orbital_store) == 1

    def test_retry_from_own_guess(self, tmp_path):

        drv = CuspMrsfDriver()
        drv.work_dir = tmp_path
        drv.ostream.mute()
        mol = _water()
        self._store(drv, mol)

        starts = []

        def run_once(molecule, derivative, guess=None):
            starts.append(guess is not None)
            if guess is not None:
                raise CuspRunFailure('CuspMrsfDriver: the Z-vector did not converge.')
            return {'energy': -1.0, 'derivative': derivative}

        drv._run_once = run_once
        assert drv._run(mol, 1)['energy'] == -1.0
        assert starts == [True, False] and drv.n_retries == 1

        # a failure from cusp's own guess is not repeated
        starts.clear()
        drv.reset_orbitals()

        def fail_once(molecule, derivative, guess=None):
            starts.append(guess is not None)
            raise CuspRunFailure('CuspMrsfDriver: the SCF did not converge.')

        drv._run_once = fail_once
        with pytest.raises(VeloxChemError):
            drv._run(mol, 1)
        assert starts == [False]

        # without retry the failure from stored orbitals stops
        self._store(drv, mol)
        drv.retry = False
        starts.clear()
        drv._run_once = run_once
        with pytest.raises(VeloxChemError):
            drv._run(mol, 1)
        assert starts == [True]


@pytest.mark.skipif(_cusp_program() is None, reason='cusp program not found (CUSP or PATH)')
class TestCuspRuns:

    @staticmethod
    def _driver(cls=CuspTddftDriver, tmp_path=None):

        drv = cls()
        drv.program = _cusp_program()
        drv.threads = 4
        drv.work_dir = tmp_path
        drv.ostream.mute()
        return drv

    def test_gradient_finite_differences_and_cache(self, tmp_path):

        drv = self._driver(tmp_path=tmp_path)
        mol = _water()

        res = drv.compute(mol, derivative=2)
        n_runs = drv.n_runs
        # energy and gradient at the same geometry come from the Hessian run
        assert drv.compute(mol, derivative=0)['energy'] == res['energy']
        assert np.array_equal(drv.compute(mol, derivative=1)['gradient'], res['gradient'])
        assert drv.n_runs == n_runs
        assert res['hessian'].shape == (9, 9)
        assert np.max(np.abs(res['hessian'] - res['hessian'].T)) < 1e-8

        labels = mol.get_labels()
        coords = mol.get_coordinates_in_bohr()
        h = 1e-3
        for (i, k) in [(0, 2), (1, 1), (2, 0)]:
            energies = []
            for s in (1, -1):
                xyz = coords.copy()
                xyz[i, k] += s * h
                energies.append(drv.compute(Molecule(labels, xyz, 'au'), derivative=0)['energy'])
            fd = (energies[0] - energies[1]) / (2 * h)
            assert abs(fd - res['gradient'][i, k]) < 1e-6

    def test_constrained_optimization(self, tmp_path):

        drv = self._driver(tmp_path=tmp_path)
        mol = _water()
        opt = OptimizationDriver(drv)
        opt.ostream.mute()
        opt.hessian = 'first'
        opt.constraints = ['freeze angle 2 1 3']
        res = opt.compute(mol)

        angle_0 = mol.get_angle_in_degrees([2, 1, 3])
        angle_1 = res['final_molecule'].get_angle_in_degrees([2, 1, 3])
        assert abs(angle_0 - angle_1) < 1e-2
        assert res['opt_energies'][-1] <= res['opt_energies'][0]

    def test_cc2_gradient_finite_differences(self, tmp_path):

        drv = self._driver(CuspCcDriver, tmp_path=tmp_path)
        mol = _water()

        res = drv.compute(mol, derivative=2)
        assert res['hessian'].shape == (9, 9)
        assert drv.compute(mol, derivative=0)['energy'] == res['energy']

        labels = mol.get_labels()
        coords = mol.get_coordinates_in_bohr()
        h = 1e-3
        for (i, k) in [(0, 2), (2, 0)]:
            energies = []
            for s in (1, -1):
                xyz = coords.copy()
                xyz[i, k] += s * h
                energies.append(drv.compute(Molecule(labels, xyz, 'au'), derivative=0)['energy'])
            fd = (energies[0] - energies[1]) / (2 * h)
            assert abs(fd - res['gradient'][i, k]) < 1e-6

    def test_orbital_guess_of_turned_molecule(self, tmp_path):

        # an MRSF S0 gradient from the ROKS triplet of the previous geometry,
        # the molecule turned by 70 degrees and deformed: the same energy and
        # gradient as from cusp's own guess, the orbitals turned, fewer SCF
        # iterations
        drv = self._driver(CuspMrsfDriver, tmp_path=tmp_path / 'sequence')
        mol = _water()
        first = drv.compute(mol, derivative=1)
        assert first['scf_start'] == 'guess'
        # from cusp's own guess with the stability analysis
        assert first['scf_stability'] is not None and first['scf_stability']['hessian'] == 'rohf_A'
        assert len(drv._orbital_store) == 1

        rot = _rotation([1.0, 2.0, -0.5], np.radians(70.0))
        coords = mol.get_coordinates_in_bohr() @ rot.T + np.array([0.3, 0.1, -0.2])
        coords[2] += np.array([0.05, -0.03, 0.04])
        moved = Molecule(mol.get_labels(), coords, 'au')
        second = drv.compute(moved, derivative=1)
        assert second['scf_start'] == 'orbitals'
        assert abs(second['orbital_rotation_angle'] - 70.0) < 2.0
        assert 0.0 < second['orbital_displacement'] < 0.1
        # an MRSF gradient from stored orbitals: no stability analysis (its Z-vector fails at a saddle point)
        assert second['scf_stability'] is None

        fresh = self._driver(CuspMrsfDriver, tmp_path=tmp_path / 'fresh')
        fresh.orbital_guess = False
        reference = fresh.compute(moved, derivative=1)
        assert reference['scf_start'] == 'guess'
        assert abs(second['energy'] - reference['energy']) < 1e-8
        assert np.max(np.abs(second['gradient'] - reference['gradient'])) < 1e-6
        assert second['scf_iterations'] < reference['scf_iterations']

        # an energy from stored orbitals has no Z-vector: with the stability analysis
        energy = drv.compute(self._shifted(moved, 0.02), derivative=0)
        assert energy['scf_start'] == 'orbitals' and energy['scf_stability']['hessian'] == 'rohf_A'

    @staticmethod
    def _shifted(molecule, shift):
        """The molecule with its first O-H bond stretched by shift (bohr)."""

        coords = molecule.get_coordinates_in_bohr().copy()
        bond = coords[1] - coords[0]
        coords[1] += shift * bond / np.linalg.norm(bond)
        return Molecule(molecule.get_labels(), coords, 'au')

    def test_nearest_stored_orbitals(self, tmp_path):

        # after a jump away, the run back starts from the stored orbitals of
        # the first geometry (not the last ones, which are beyond the limit)
        drv = self._driver(CuspMrsfDriver, tmp_path=tmp_path)
        mol = _water()
        drv.compute(mol, derivative=1)
        stretched = self._shifted(mol, 2.0)  # 1.28 bohr after the best rotation
        jump = drv.compute(stretched, derivative=1)
        assert jump['scf_start'] == 'guess'
        assert len(drv._orbital_store) == 2

        back = drv.compute(self._shifted(mol, 0.03), derivative=1)
        assert back['scf_start'] == 'orbitals' and back['orbital_displacement'] < 0.03
        assert back['scf_stability'] is None
        # the first geometry again: from the result store, no run
        n_runs = drv.n_runs
        assert drv.compute(mol, derivative=1)['energy'] == drv.compute(mol, derivative=0)['energy']
        assert drv.n_runs == n_runs and drv.n_reused == 2

    def test_openmm_dynamics(self, tmp_path, monkeypatch):

        # OpenMMDynamics.run_qmmm with a cusp driver: one cusp run per step (energy and gradient), the QM data
        # of the snapshots are the driver's results at the exact coordinates, and a restart continues the run
        pytest.importorskip('openmm')
        from veloxchem.openmmdynamics import OpenMMDynamics
        from veloxchem.mmforcefieldgenerator import MMForceFieldGenerator

        monkeypatch.chdir(tmp_path)              # create_system_from_molecule writes its files here
        # methanol: MMForceFieldGenerator wants an explicit water model for water
        mol = Molecule.read_str("""C -0.9220 0.4150 1.1590
O -1.2580 1.7830 1.2460
H -1.1130 -0.1240 2.1080
H -1.6010 0.0190 0.4100
H 0.1320 0.2130 0.8750
H -0.7840 2.2030 1.9570""")
        ff_gen = MMForceFieldGenerator()
        ff_gen.ostream.mute()
        ff_gen.partial_charges = mol.get_partial_charges(mol.get_charge())
        ff_gen.create_topology(mol)
        dyn = OpenMMDynamics()
        dyn.ostream.mute()
        dyn.openmm_platform = 'CPU'
        dyn.create_system_from_molecule(mol, ff_gen, solvent='gas', qm_atoms='all')

        drv = self._driver(tmp_path=tmp_path / 'cusp')
        drv.orbital_guess = False                # each step from cusp's own guess: comparable to a fresh run
        dyn.run_qmmm(drv, None, ensemble='NVT', temperature=300.0, nsteps=6, snapshots=2,
                     traj_file='traj.pdb', state_file='state.xml', output_file='md')
        assert dyn.driver_flag == 'CUSP Driver'
        assert drv.n_runs == 6
        assert dyn.snapshot_steps == [0, 3]
        assert len(dyn.qm_potentials) == 6

        fresh = self._driver(tmp_path=tmp_path / 'fresh')
        fresh.orbital_guess = False
        for coords, energy, gradient in zip(dyn.snapshot_qm_coordinates, dyn.snapshot_qm_energies,
                                            dyn.snapshot_qm_gradients):
            ref = fresh.compute(Molecule(mol.get_labels(), coords, 'au'), derivative=1)
            assert abs(energy - ref['energy']) < 1e-9
            assert np.max(np.abs(gradient - ref['gradient'])) < 1e-6

        # the continuation starts where the first run stopped (one step after its last QM evaluation)
        last = dyn.dynamic_molecules[-1].get_coordinates_in_bohr()
        dyn.run_qmmm(drv, None, ensemble='NVT', temperature=300.0, nsteps=2, snapshots=1, restart_file='state.xml',
                     traj_file='traj2.pdb', state_file='state2.xml', output_file='md2')
        first = dyn.snapshot_qm_coordinates[0]
        assert 0.0 < np.max(np.abs(first - last)) < 0.1

        # a cusp driver has its own basis
        with pytest.raises(VeloxChemError):
            dyn.run_qmmm(drv, None, basis='def2-svp', ensemble='NVT', nsteps=2, snapshots=1,
                         traj_file='traj3.pdb', state_file='state3.xml', output_file='md3')
