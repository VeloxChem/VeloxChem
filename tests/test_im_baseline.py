"""
The baseline boundary of the MSI code (imbaseline.py) and the delta MSI
(imdeltabaseline.py).

The shared MSI code (InterpolationDriver, IMDatabasePointCollecter,
IMForceFieldGenerator, OpenMMIMDynamics) meets a baseline only through an
imbaseline.MSIBaseline:
    (1) model space = baseline.add_to(interpolation space):
        E = E_b + sum_i W_i T_i and grad E = grad E_b + grad sum_i W_i T_i.
    (2) interpolation space = baseline.remove_from(QM space):
        E - E_b, G - G_b and H - H_b. Every datapoint written from QM data,
        and every comparison of QM data with Taylor models, uses it.
    (3) a database names its baseline in the file attribute
        'msi_delta_baseline' (absent: QM data); check_database_baseline
        refuses a database of another baseline.
The direct MSI (NoBaseline, the default) returns the arguments of (1) and
(2), the same objects, so it computes what VeloxChem computed before. The
delta MSI (DeltaBaseline) evaluates a baseline engine; its datapoints come
from a direct database by DeltaBaseline.convert_database.

Sections, one test class each:
    1  TestNoBaseline     the direct MSI: (1) and (2) return the same objects;
                          every MSI class starts with it
    2  TestDeltaBaseline  (1) and (2): round trip, one baseline evaluation per
                          geometry; on a converted database (each bond mode,
                          with and without mass weighting) the delta model is
                          E_b + the interpolation, reproduces QM at every
                          datapoint, and its gradient is the derivative of its
                          energy
    3  TestConversion     convert_database: the stored metric, the copied data,
                          the refusals; the xTB engine and its label
    4  TestDatabaseCheck  (3): the combinations of database and baseline
    5  TestHooks          the contract: the shared code reaches the hooks
                          (generator loader, compute, diagnosis, frozen
                          dynamics); a refactor that drops one fails here

'QM' is an analytic pair potential with exact gradient and Hessian, and the
baseline engine another one (ToyEngine), as DeltaBaseline allows any engine
with label, energy_gradient and hessian. No SCF or xTB calculation runs.

Tolerances, as in test_im_math.py: 1e-10 for exact identities, 1e-8 for a
Richardson-extrapolated central difference; bitwise equality where the code
adds the same numbers.
"""

from contextlib import contextmanager
import itertools
import os

import h5py
import numpy as np
import pytest

from veloxchem.veloxchemlib import hartree_in_kjpermol
from veloxchem.molecule import Molecule
from veloxchem.outputstream import OutputStream
from veloxchem.errorhandler import VeloxChemError
from veloxchem.xtbdriver import XtbDriver
from veloxchem.scfrestdriver import ScfRestrictedDriver
from veloxchem.interpolationdatapoint import InterpolationDatapoint
from veloxchem.interpolationdriver import InterpolationDriver
from veloxchem.imdatabasepointcollecter import IMDatabasePointCollecter
from veloxchem.imforcefieldgenerator import IMForceFieldGenerator
from veloxchem.openmmimdynamics import OpenMMIMDynamics
from veloxchem.mmforcefieldgenerator import MMForceFieldGenerator
from veloxchem.imbaseline import (MSIBaseline, NoBaseline, NO_BASELINE, BASELINE_ATTRIBUTE,
                                  check_database_baseline)
from veloxchem.imdeltabaseline import DeltaBaseline, XtbBaselineEngine

H2O2_XYZ = """4

O    0.000000   0.000000   0.000000
O    0.000000   0.000000   1.455237
H    0.952886   0.000000  -0.172612
H   -0.402707   0.863608   1.627850
"""

# the z-matrix IMForceFieldGenerator builds for H2O2 (3N - 6 = 6 coordinates)
H2O2_Z_MATRIX = {
    'bonds': [(0, 1), (0, 2), (1, 3)],
    'angles': [(1, 0, 2), (0, 1, 3)],
    'dihedrals': [(2, 0, 1, 3)],
    'impropers': [],
}

NO_IMPORTANT = {'bonds': [], 'angles': [], 'dihedrals': [], 'impropers': []}

DATABASE = 'im_database_0.h5'

# (bond mode, mass-weighted): the datapoint layouts of a database
CASES = [('inverse', False), ('inverse', True), ('plain', False), ('plain', True),
         ('eq', False), ('eq', True)]
CASE_IDS = ['-'.join(str(v) for v in case) for case in CASES]


# ---------------------------------------------------------------------------
# The potentials: 'QM' and the baseline engine
# ---------------------------------------------------------------------------


class PairPotential:
    """
    V = sum_{i<j} u(r_ij), with u(r) = 1/2 k (r - r0)^2 ('harmonic', the
    'QM' of these tests) or a exp(-r/s) ('exponential', the baseline). It is
    invariant under rotations and translations, and its energy, gradient and
    Hessian are exact (Hartree, bohr).
    """

    def __init__(self, coords, form, seed):

        rng = np.random.default_rng(seed)
        x = np.asarray(coords, dtype=float).reshape(-1, 3)
        self.pairs = list(itertools.combinations(range(x.shape[0]), 2))
        self.form = form
        npairs = len(self.pairs)
        if form == 'harmonic':
            self.p1 = rng.uniform(0.1, 0.4, npairs)
            self.p2 = (np.array([np.linalg.norm(x[i] - x[j]) for i, j in self.pairs]) *
                       rng.uniform(0.97, 1.03, npairs))
        else:
            self.p1 = rng.uniform(0.02, 0.08, npairs)
            self.p2 = rng.uniform(1.5, 2.5, npairs)

    def u(self, k, r):
        """u, du/dr and d2u/dr2 of pair k."""

        if self.form == 'harmonic':
            return 0.5 * self.p1[k] * (r - self.p2[k])**2, self.p1[k] * (r - self.p2[k]), self.p1[k]
        value = self.p1[k] * np.exp(-r / self.p2[k])
        return value, -value / self.p2[k], value / self.p2[k]**2

    def compute(self, coords):
        """E, G ((natoms, 3)) and H ((3N, 3N))."""

        x = np.asarray(coords, dtype=float).reshape(-1, 3)
        n = x.shape[0]
        energy, gradient, hessian = 0.0, np.zeros((n, 3)), np.zeros((n, 3, n, 3))
        for k, (i, j) in enumerate(self.pairs):
            d = x[i] - x[j]
            r = np.linalg.norm(d)
            e = d / r
            value, du, d2u = self.u(k, r)
            energy += value
            gradient[i] += du * e
            gradient[j] -= du * e
            block = d2u * np.outer(e, e) + (du / r) * (np.eye(3) - np.outer(e, e))
            hessian[i, :, i, :] += block
            hessian[j, :, j, :] += block
            hessian[i, :, j, :] -= block
            hessian[j, :, i, :] -= block
        return energy, gradient, hessian.reshape(3 * n, 3 * n)


class ToyEngine:
    """A baseline engine of DeltaBaseline: an exponential pair potential. Counts its calls."""

    def __init__(self, label='toy:pairs', seed=2):

        self.potential = PairPotential(h2o2().get_coordinates_in_bohr(), 'exponential', seed)
        self.label = label
        self.calls = 0

    def energy_gradient(self, molecule):

        self.calls += 1
        energy, gradient, _ = self.potential.compute(molecule.get_coordinates_in_bohr())
        return energy, gradient

    def hessian(self, molecule):

        self.calls += 1
        return self.potential.compute(molecule.get_coordinates_in_bohr())[2]


class RecordingBaseline(MSIBaseline):
    """
    A baseline that records every call and shifts the data by a constant:
    add_to adds (0.25, SHIFT), remove_from subtracts them (and 0.5 from a
    Hessian). The label is None, so a direct database accepts it.
    """

    SHIFT = np.array([[0.01, -0.02, 0.03], [-0.04, 0.05, -0.06], [0.07, -0.08, 0.09],
                      [-0.10, 0.11, -0.12]])

    def __init__(self):

        self.calls = []

    def add_to(self, molecule, energy, gradient):

        self.calls.append(('add_to', molecule.get_coordinates_in_bohr().copy()))
        return energy + 0.25, gradient + self.SHIFT

    def remove_from(self, molecule, energy, gradient, hessian=None):

        self.calls.append(('remove_from', molecule.get_coordinates_in_bohr().copy()))
        return (None if energy is None else energy - 0.25,
                None if gradient is None else gradient - self.SHIFT,
                None if hessian is None else hessian - 0.5)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def silent():
    """An output stream without output (it never closes pytest's stdout)."""

    return OutputStream(None)


@contextmanager
def working_directory(path):
    """Runs the block in path and returns to the previous directory."""

    previous = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(previous)


def h2o2():

    return Molecule.read_xyz_string(H2O2_XYZ)


def at(coords):
    """H2O2 at coords (bohr)."""

    return Molecule(h2o2().get_labels(), coords, 'bohr')


def qm_potential():
    """The 'QM' of these tests."""

    return PairPotential(h2o2().get_coordinates_in_bohr(), 'harmonic', 1)


def inverse_sqrt_masses():

    return 1.0 / np.sqrt(np.repeat(h2o2().get_masses(), 3))


def im_settings(case, filename):

    bond_mode, mass_weighted = case
    return {
        'interpolation_type': 'shepard',
        'weightfunction_type': 'cartesian',
        'exponent_p': 2,
        'exponent_q': 2,
        'use_inverse_bond_length': bond_mode == 'inverse',
        'use_eq_bond_length': bond_mode == 'eq',
        'use_tc_weights': False,
        'use_mass_weight': mass_weighted,
        'imforcefield_file': str(filename),
    }


def write_direct_database(filename, case, n_points=3, seed=7):
    """
    A direct database of n_points datapoints of the 'QM' near the H2O2
    geometry, written as the collector writes them (Cartesian gradient and
    Hessian mass-weighted with m^-1/2 if case is mass-weighted).

    :return:
        The interpolation settings and the datapoint geometries (bohr).
    """

    _, mass_weighted = case
    settings = im_settings(case, filename)
    potential = qm_potential()
    x0 = h2o2().get_coordinates_in_bohr()
    inv = inverse_sqrt_masses() if mass_weighted else None
    eq_lengths = np.array([h2o2().get_distance([a + 1, b + 1], 'bohr') for a, b in H2O2_Z_MATRIX['bonds']])
    rng = np.random.default_rng(seed)

    geometries = []
    for k in range(n_points):
        x = x0 + rng.normal(scale=0.08, size=x0.shape)
        energy, gradient, hessian = potential.compute(x)
        if inv is not None:
            gradient = (inv * gradient.reshape(-1)).reshape(-1, 3)
            hessian = inv[:, None] * hessian * inv[None, :]
        point = InterpolationDatapoint(H2O2_Z_MATRIX, ostream=silent())
        point.update_settings(settings)
        point.eq_bond_lengths = eq_lengths if case[0] == 'eq' else None
        point.inv_sqrt_masses = inv
        point.cartesian_coordinates = x
        point.energy = energy
        point.gradient = gradient
        point.hessian = hessian
        point.confidence_radius = 1.0
        point.imp_int_coordinates = NO_IMPORTANT
        point.transform_gradient_and_hessian()
        point.write_hdf5(filename, f'point_{k + 1}')
        geometries.append(x)
    return settings, geometries


def delta_database(path, case, engine=None):
    """
    A direct database and its conversion with the toy baseline.

    :return:
        (settings of the delta database, geometries, DeltaBaseline).
    """

    direct = path / 'direct.h5'
    delta = path / 'delta.h5'
    settings, geometries = write_direct_database(direct, case)
    baseline = DeltaBaseline(engine or ToyEngine(), ostream=silent())
    baseline.convert_database(direct, delta, h2o2())
    return dict(settings, imforcefield_file=str(delta)), geometries, baseline


def database_driver(settings, baseline=None):
    """An InterpolationDriver with the datapoints of a database, as the collector loads them."""

    reader = InterpolationDriver(ostream=silent())
    reader.update_settings(settings)
    labels, z_matrix = reader.read_labels()
    labels = sorted(labels, key=lambda x: int(x.split('_')[1]))
    inv = inverse_sqrt_masses() if settings['use_mass_weight'] else None
    datapoints = []
    for label in labels:
        point = InterpolationDatapoint(z_matrix, ostream=silent())
        point.update_settings(settings)
        point.read_hdf5(settings['imforcefield_file'], label)
        point.inv_sqrt_masses = inv
        datapoints.append(point)

    driver = InterpolationDriver(z_matrix, ostream=silent())
    driver.update_settings(settings)
    atoms = list(range(h2o2().number_of_atoms()))
    driver.symmetry_information = [atoms, [], [], atoms, [], [], [], {}, {}, []]
    driver.impes_coordinate.inv_sqrt_masses = inv
    driver.impes_coordinate.eq_bond_lengths = datapoints[0].eq_bond_lengths
    driver.qm_data_points = datapoints
    driver.labels = labels
    if baseline is not None:
        driver.baseline = baseline
    return driver


def interpolate(driver, coords):
    """E (Hartree) and grad E ((natoms, 3), Hartree/bohr) of the driver's model."""

    driver.compute(at(coords))
    return driver.get_energy(), np.array(driver.get_gradient(), dtype=float)


def derivative(func, coords, h=1.0e-3):
    """
    d func / d coords by Richardson-extrapolated central differences,
    (4 D(h/2) - D(h)) / 3, with error O(h^4).
    """

    x = np.array(coords, dtype=float)

    def central(step):
        columns = []
        for k in range(x.size):
            xp, xm = x.copy().reshape(-1), x.copy().reshape(-1)
            xp[k] += step
            xm[k] -= step
            columns.append((np.asarray(func(xp.reshape(x.shape))) -
                            np.asarray(func(xm.reshape(x.shape)))) / (2.0 * step))
        return np.stack(columns, axis=-1)

    return (4.0 * central(0.5 * h) - central(h)) / 3.0


def file_contents(filename):
    """Every dataset (value and attributes) and the file attributes of an HDF5 file."""

    with h5py.File(filename, 'r') as h5f:
        datasets = {key: (np.array(h5f[key]), dict(h5f[key].attrs)) for key in h5f.keys()}
        return datasets, dict(h5f.attrs)


def write_marked_file(filename, label):
    """An HDF5 file whose only content is the baseline attribute (absent for label None)."""

    with h5py.File(filename, 'w') as h5f:
        if label is not None:
            h5f.attrs[BASELINE_ATTRIBUTE] = label


# ---------------------------------------------------------------------------
# 1. The direct MSI
# ---------------------------------------------------------------------------


class TestNoBaseline:
    """NoBaseline keeps the shared code bitwise as it was without a baseline."""

    def test_conversions_return_the_same_objects(self):

        molecule = h2o2()
        energy, gradient, hessian = np.float64(-151.2), np.ones((4, 3)), np.ones((12, 12))

        added = NO_BASELINE.add_to(molecule, energy, gradient)
        removed = NoBaseline().remove_from(molecule, energy, gradient, hessian)

        assert added[0] is energy and added[1] is gradient
        assert removed[0] is energy and removed[1] is gradient and removed[2] is hessian
        assert NO_BASELINE.remove_from(molecule, None, gradient) == (None, gradient, None)
        assert NO_BASELINE.label is None
        assert NO_BASELINE.supports_seed_stage and NO_BASELINE.supports_radius_fit

    def test_every_msi_class_starts_with_the_direct_msi(self):

        generator = IMForceFieldGenerator(ScfRestrictedDriver(ostream=silent()), ostream=silent())

        assert isinstance(InterpolationDriver(ostream=silent()).baseline, NoBaseline)
        assert isinstance(IMDatabasePointCollecter(ostream=silent()).baseline, NoBaseline)
        assert isinstance(OpenMMIMDynamics(ostream=silent()).baseline, NoBaseline)
        assert isinstance(generator.baseline, NoBaseline)


# ---------------------------------------------------------------------------
# 2. The delta MSI
# ---------------------------------------------------------------------------


class TestDeltaBaseline:
    """Equations (1) and (2) with DeltaBaseline."""

    def test_round_trip(self):
        """
        remove_from gives E - E_b, G - G_b and H - H_b of the engine at the
        geometry; add_to of that gives E and G back.
        """

        engine = ToyEngine()
        baseline = DeltaBaseline(engine, ostream=silent())
        x = h2o2().get_coordinates_in_bohr() + np.random.default_rng(3).normal(scale=0.05, size=(4, 3))
        energy, gradient, hessian = qm_potential().compute(x)
        energy_b, gradient_b, hessian_b = engine.potential.compute(x)

        removed = baseline.remove_from(at(x), energy, gradient, hessian)
        energy_back, gradient_back = baseline.add_to(at(x), removed[0], removed[1])

        assert removed[0] == energy - energy_b
        assert np.array_equal(removed[1], gradient - gradient_b)
        assert np.array_equal(removed[2], hessian - hessian_b)
        assert abs(energy_back - energy) < 1.0e-12
        assert np.max(np.abs(gradient_back - gradient)) < 1.0e-12
        assert baseline.remove_from(at(x), None, gradient)[::2] == (None, None)

    def test_one_baseline_evaluation_per_geometry(self):
        """
        The compute of the model and the diagnosis at the same geometry share
        one evaluation of E_b and grad E_b; a new geometry evaluates again,
        and the Hessian is evaluated only when one is converted.
        """

        engine = ToyEngine()
        baseline = DeltaBaseline(engine, ostream=silent())
        x = h2o2().get_coordinates_in_bohr()
        energy, gradient = 0.1, np.zeros((4, 3))

        baseline.add_to(at(x), energy, gradient)
        baseline.remove_from(at(x.copy()), None, gradient)
        assert engine.calls == 1
        assert baseline.last_energy == engine.potential.compute(x)[0]

        baseline.add_to(at(x + 1.0e-6), energy, gradient)
        assert engine.calls == 2
        baseline.remove_from(at(x + 1.0e-6), energy, gradient, np.zeros((12, 12)))
        assert engine.calls == 3

    @pytest.mark.parametrize('case', CASES, ids=CASE_IDS)
    def test_model_is_baseline_plus_interpolation(self, tmp_path, case):
        """
        Equation (1): the delta driver adds E_b and grad E_b to exactly what
        the direct driver interpolates from the same database.
        """

        settings, geometries, baseline = delta_database(tmp_path, case)
        delta_driver = database_driver(settings, baseline)
        plain_driver = database_driver(settings)
        x = geometries[0] + np.random.default_rng(4).normal(scale=0.05, size=(4, 3))

        energy, gradient = interpolate(delta_driver, x)
        interpolated_energy, interpolated_gradient = interpolate(plain_driver, x)
        energy_b, gradient_b, _ = baseline.engine.potential.compute(x)

        assert energy == interpolated_energy + energy_b
        assert np.array_equal(gradient, interpolated_gradient + gradient_b)

    @pytest.mark.parametrize('case', CASES, ids=CASE_IDS)
    def test_reproduces_qm_at_every_datapoint(self, tmp_path, case):
        """
        The converted datapoints hold QM - baseline in the metric of the
        database, so the delta model gives E_QM and grad E_QM at every
        datapoint, as the direct model of the direct database does.
        """

        settings, geometries, baseline = delta_database(tmp_path, case)
        delta_driver = database_driver(settings, baseline)

        for x in geometries:
            energy, gradient = interpolate(delta_driver, x)
            qm_energy, qm_gradient, _ = qm_potential().compute(x)
            assert abs(energy - qm_energy) < 1.0e-10
            assert np.max(np.abs(gradient - qm_gradient)) < 1.0e-10

    @pytest.mark.parametrize('case', CASES, ids=CASE_IDS)
    def test_gradient_is_derivative_of_energy(self, tmp_path, case):

        settings, geometries, baseline = delta_database(tmp_path, case)
        delta_driver = database_driver(settings, baseline)
        x = geometries[1] + np.random.default_rng(5).normal(scale=0.05, size=(4, 3))

        _, gradient = interpolate(delta_driver, x)
        fd_gradient = derivative(lambda y: interpolate(delta_driver, y)[0], x)

        assert np.max(np.abs(gradient.reshape(-1) - fd_gradient)) < 1.0e-8


# ---------------------------------------------------------------------------
# 3. The conversion of a direct database
# ---------------------------------------------------------------------------


class TestConversion:
    """DeltaBaseline.convert_database writes a new database of QM - baseline."""

    @pytest.mark.parametrize('mass_weighted', [False, True])
    def test_keeps_the_stored_metric(self, tmp_path, mass_weighted):
        """
        Every datapoint stores E - E_b and the Cartesian G - G_b and H - H_b in
        the metric of the source (m^-1/2 G and m^-1/2 H m^-1/2 if
        mass-weighted), with the internal gradient and Hessian of a datapoint
        built from QM - baseline. Geometry, z-matrix, radius and the
        attributes are copied; the file names its baseline; the source is
        not changed.
        """

        case = ('inverse', mass_weighted)
        direct = tmp_path / 'direct.h5'
        delta = tmp_path / 'delta.h5'
        settings, geometries = write_direct_database(direct, case)
        with h5py.File(direct, 'a') as h5f:
            h5f.attrs['msi_construction_history'] = '[]'
        before = file_contents(direct)
        engine = ToyEngine()

        assert DeltaBaseline(engine, ostream=silent()).convert_database(direct, delta, h2o2()) == 3

        source, _ = file_contents(direct)
        converted, attributes = file_contents(delta)
        weights = inverse_sqrt_masses() if mass_weighted else np.ones(12)
        assert set(converted) == set(source)
        assert attributes == {'msi_construction_history': '[]', BASELINE_ATTRIBUTE: 'toy:pairs'}
        for k, x in enumerate(geometries):
            key = f'point_{k + 1}_rinv_dihedral'
            energy_b, gradient_b, hessian_b = engine.potential.compute(x)
            qm_energy, qm_gradient, qm_hessian = qm_potential().compute(x)

            assert abs(converted[f'{key}_energy'][0] - (qm_energy - energy_b)) < 1.0e-12
            assert np.max(np.abs(converted[f'{key}_cartesian_gradient'][0].reshape(-1) -
                                 weights * (qm_gradient - gradient_b).reshape(-1))) < 1.0e-12
            assert np.max(np.abs(converted[f'{key}_cartesian_hessian'][0] -
                                 np.outer(weights, weights) * (qm_hessian - hessian_b))) < 1.0e-12
            for name in ('_cartesian_gradient', '_cartesian_hessian'):
                assert converted[key + name][1] == source[key + name][1]
            for name in ('_cartesian_coordinates', '_confidence_radius', '_bonds', '_angles', '_dihedrals'):
                assert np.array_equal(converted[key + name][0], source[key + name][0])

            # the internal gradient and Hessian of a datapoint built from QM - baseline
            expected = InterpolationDatapoint(H2O2_Z_MATRIX, ostream=silent())
            expected.update_settings(settings)
            expected.inv_sqrt_masses = inverse_sqrt_masses() if mass_weighted else None
            expected.cartesian_coordinates = x
            expected.energy = qm_energy - energy_b
            expected.gradient = (weights * (qm_gradient - gradient_b).reshape(-1)).reshape(4, 3)
            expected.hessian = np.outer(weights, weights) * (qm_hessian - hessian_b)
            expected.transform_gradient_and_hessian()
            assert np.max(np.abs(converted[f'{key}_gradient'][0] - expected.internal_gradient)) < 1.0e-10
            assert np.max(np.abs(converted[f'{key}_hessian'][0] - expected.internal_hessian)) < 1.0e-10

        after = file_contents(direct)
        assert after[1] == before[1]
        for key, (value, attrs) in before[0].items():
            assert np.array_equal(after[0][key][0], value) and after[0][key][1] == attrs

    def test_refusals(self, tmp_path):
        """
        An existing target, a source that holds QM - baseline already, and a
        source with datapoints of two bond modes are refused before the
        baseline is evaluated; an existing target is not changed.
        """

        engine = ToyEngine()
        baseline = DeltaBaseline(engine, ostream=silent())
        direct = tmp_path / 'direct.h5'
        write_direct_database(direct, ('inverse', True))
        baseline.convert_database(direct, tmp_path / 'delta.h5', h2o2())
        calls = engine.calls
        existing = file_contents(tmp_path / 'delta.h5')

        with pytest.raises(VeloxChemError, match='exists'):
            baseline.convert_database(direct, tmp_path / 'delta.h5', h2o2())
        with pytest.raises(VeloxChemError, match='already'):
            baseline.convert_database(tmp_path / 'delta.h5', tmp_path / 'twice.h5', h2o2())

        mixed = tmp_path / 'mixed.h5'
        write_direct_database(mixed, ('inverse', True), n_points=1)
        write_direct_database(tmp_path / 'plain.h5', ('plain', True), n_points=1)
        with h5py.File(tmp_path / 'plain.h5', 'r') as source, h5py.File(mixed, 'a') as target:
            for key in source.keys():
                source.copy(key, target, name=key.replace('point_1_', 'point_2_'))
        with pytest.raises(VeloxChemError, match='one bond mode'):
            baseline.convert_database(mixed, tmp_path / 'mixed_delta.h5', h2o2())

        assert engine.calls == calls
        assert not (tmp_path / 'twice.h5').exists() and not (tmp_path / 'mixed_delta.h5').exists()
        after = file_contents(tmp_path / 'delta.h5')
        assert after[1] == existing[1] and set(after[0]) == set(existing[0])

    def test_xtb_engine(self):
        """
        An XtbDriver becomes an XtbBaselineEngine; the label follows its
        method, as written to the delta databases since 2026-12-07
        ('xtb:gfn2'). An engine without the members of the interface is
        refused. (No xTB calculation runs.)
        """

        xtb = XtbDriver(ostream=silent())
        baseline = DeltaBaseline(xtb, ostream=silent())

        assert isinstance(baseline.engine, XtbBaselineEngine)
        assert baseline.label == 'xtb:gfn2'
        xtb.set_method('gfn1')
        assert baseline.label == 'xtb:gfn1'
        assert not baseline.supports_seed_stage and not baseline.supports_radius_fit
        with pytest.raises(VeloxChemError, match='label'):
            DeltaBaseline(object(), ostream=silent())


# ---------------------------------------------------------------------------
# 4. The database check
# ---------------------------------------------------------------------------


class TestDatabaseCheck:
    """A database is used only with the baseline whose data it holds."""

    @pytest.mark.parametrize('stored, label, accepted', [
        (None, None, True),
        (None, 'toy:pairs', False),
        ('toy:pairs', None, False),
        ('toy:pairs', 'toy:pairs', True),
        ('toy:pairs', 'toy:other', False),
    ], ids=['direct-direct', 'direct-delta', 'delta-direct', 'delta-delta', 'delta-other'])
    def test_combinations(self, tmp_path, stored, label, accepted):

        write_marked_file(tmp_path / DATABASE, stored)
        baseline = NO_BASELINE if label is None else DeltaBaseline(ToyEngine(label), ostream=silent())

        if accepted:
            check_database_baseline(tmp_path / DATABASE, baseline, 'Test')
        else:
            with pytest.raises(VeloxChemError, match='baseline'):
                check_database_baseline(tmp_path / DATABASE, baseline, 'Test')

    def test_new_database_and_wrong_types(self, tmp_path):
        """A file that does not exist passes (a new database); a baseline that is not an MSIBaseline is refused."""

        check_database_baseline(tmp_path / 'new.h5', DeltaBaseline(ToyEngine(), ostream=silent()), 'Test')
        for wrong in (None, XtbDriver(ostream=silent())):
            with pytest.raises(VeloxChemError, match='MSIBaseline'):
                check_database_baseline(tmp_path / 'new.h5', wrong, 'Test')


# ---------------------------------------------------------------------------
# 5. The hooks of the shared code (the contract)
# ---------------------------------------------------------------------------


class TestHooks:
    """
    The shared code reaches every hook of the baseline. A refactor of the
    shared classes that drops one changes these results.
    """

    def test_generator_loader_and_compute(self, tmp_path):
        """
        The driver of the generator's final check and network stage
        (_load_interpolation_driver) gets the generator's baseline, and its
        compute returns add_to of the interpolation.
        """

        settings, geometries = write_direct_database(tmp_path / DATABASE, ('inverse', True))
        recording = RecordingBaseline()
        with working_directory(tmp_path):
            generator = IMForceFieldGenerator(ScfRestrictedDriver(ostream=silent()), ostream=silent())
            generator.add_conformal_structures = False
            generator.use_minimized_structures = [False, [], []]
            generator.set_up_the_system(h2o2())
            generator.baseline = recording
            driver = generator._load_interpolation_driver(
                h2o2(), 0, generator.states_interpolation_settings, DATABASE)
            generator.baseline = NO_BASELINE
            plain = generator._load_interpolation_driver(
                h2o2(), 0, generator.states_interpolation_settings, DATABASE)

        x = geometries[0] + 0.03
        energy, gradient = interpolate(driver, x)
        plain_energy, plain_gradient = interpolate(plain, x)

        assert driver.baseline is recording
        assert [name for name, _ in recording.calls] == ['add_to']
        assert np.array_equal(recording.calls[0][1], x)
        assert energy == plain_energy + 0.25
        assert np.array_equal(gradient, plain_gradient + RecordingBaseline.SHIFT)

    def test_diagnosis_compares_with_the_converted_gradient(self, tmp_path):
        """
        determine_important_internal_coordinates (the choice of the
        constraints of a new datapoint) converts the QM gradient with
        remove_from: with the recording baseline it selects what the direct
        driver selects for the QM gradient minus the shift.
        """

        settings, geometries = write_direct_database(tmp_path / DATABASE, ('inverse', True))
        recording = RecordingBaseline()
        driver = database_driver(settings, recording)
        plain = database_driver(settings)
        x = geometries[0] + np.random.default_rng(6).normal(scale=0.1, size=(4, 3))
        _, qm_gradient, _ = qm_potential().compute(x)

        selections = []
        for drv, gradient in ((driver, qm_gradient), (plain, qm_gradient - RecordingBaseline.SHIFT)):
            drv.compute(at(x))
            terms = [(drv.qm_data_points[k], w, p) for k, w, p in drv.heaviest_terms(0.8)]
            selections.append(drv.determine_important_internal_coordinates(gradient, at(x), H2O2_Z_MATRIX, terms))

        assert [name for name, _ in recording.calls] == ['add_to', 'remove_from']
        assert selections[0] == selections[1]

    def test_frozen_dynamics(self, tmp_path):
        """
        OpenMMIMDynamics gives its drivers the baseline: with DeltaBaseline on
        a converted database the dynamics' energy at a datapoint is E_QM.
        """

        pytest.importorskip('openmm')
        settings, geometries, baseline = delta_database(tmp_path, ('inverse', True))

        with working_directory(tmp_path):
            molecule = h2o2()
            ff_gen = MMForceFieldGenerator(ostream=silent())
            ff_gen.partial_charges = molecule.get_partial_charges(molecule.get_charge())
            ff_gen.create_topology(molecule)
            dynamics = OpenMMIMDynamics(ostream=silent())
            dynamics.platform = 'Reference'
            dynamics.use_symmetry = False
            dynamics.baseline = baseline
            dynamics.create_system_from_molecule(molecule, {0: settings}, ff_gen, solvent='gas', qm_atoms='all')
            dynamics.run_immm(ensemble='NVE', timestep=0.5, nsteps=2, snapshots=1, traj_file='frozen.pdb',
                              state_file='frozen.xml', output_file='frozen')

        assert dynamics.im_drivers[0].baseline is baseline
        x = geometries[0]
        energy = dynamics.update_potential_energy(x * 0.0529177210903)
        assert abs(energy - qm_potential().compute(x)[0] * hartree_in_kjpermol()) < 1.0e-6
