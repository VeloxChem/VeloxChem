"""
Pre-merge test phase, step 2: state and persistence integrity, as a user
meets it.

A user builds a database with IMForceFieldGenerator (set_up_the_system,
compute) and restarts it the same way. What the user gets back are files: the
HDF5 database with its construction history. The tests go through these
entry points and check those files.

Sections, one test class each:
    1  TestEntryChecks     settings that cannot work are refused by
                           set_up_the_system or compute, before any QM;
                           also a database of another baseline (delta MSI)
                           in the generator and in OpenMMIMDynamics, and the
                           seed stage and radius fit with a delta baseline
    2  TestDatapointFile   a datapoint is read back from the database as it
                           was written
    3  TestFrozenSettings  settings changed after set_up_the_system are
                           reported and not used
    4  TestRestart         a second compute on the database continues it
    5  TestLabelOrder      with 12 points (point_10 sorts before point_2) the
                           collector keeps every datapoint and radius with its
                           label; the one test that looks inside the collector

The QM checks of the collector, the radius fit and the reference file are
checked in step 3, on the outputs of an active construction.

QM is PBE/def2-SVP: a ScfRestrictedDriver that counts its SCF calculations
(_CountingScfDriver); IMForceFieldGenerator builds the gradient and Hessian
drivers from it. The xTB pre-screen of the QM checks (sampling_settings) is
off, so no xTB runs and no xTB mirror of the database is written. By default
compute writes the input structure as point_1 and stops there
(desired_point_density = 1), so no dynamics runs. Every test works in its own
tmp_path, because the generator also writes into the working directory.
About 1 min with OMP_NUM_THREADS=4, most of it the 12 Hessians of
TestLabelOrder.
"""

from contextlib import contextmanager
import json
import os

import h5py
import numpy as np
import pytest

from veloxchem.errorhandler import VeloxChemError
from veloxchem.molecule import Molecule
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.outputstream import OutputStream
from veloxchem.scfrestdriver import ScfRestrictedDriver
from veloxchem.scfgradientdriver import ScfGradientDriver
from veloxchem.scfhessiandriver import ScfHessianDriver
from veloxchem.mmforcefieldgenerator import MMForceFieldGenerator
from veloxchem.interpolationdatapoint import InterpolationDatapoint
from veloxchem.imforcefieldgenerator import IMForceFieldGenerator
from veloxchem.imdatabasepointcollecter import IMDatabasePointCollecter
from veloxchem.openmmimdynamics import OpenMMIMDynamics
from veloxchem.imbaseline import BASELINE_ATTRIBUTE
from veloxchem.imdeltabaseline import DeltaBaseline

H2O2_XYZ = """4

O    0.000000   0.000000   0.000000
O    0.000000   0.000000   1.455237
H    0.952886   0.000000  -0.172612
H   -0.402707   0.863608   1.627850
"""

# the z-matrix IMForceFieldGenerator builds for H2O2
H2O2_Z_MATRIX = {
    'bonds': [(0, 1), (0, 2), (1, 3)],
    'angles': [(1, 0, 2), (0, 1, 3)],
    'dihedrals': [(2, 0, 1, 3)],
    'impropers': [],
}

DATABASE = 'im_database_0.h5'

# bromochlorofluoromethane: a stereocentre, whose mirror image is the other
# enantiomer (mirror_symmetry is refused)
CHFCLBR_XYZ = """5

C    0.000000   0.000000   0.000000
H    0.629312   0.629312   0.629312
F   -0.779423  -0.779423   0.779423
Cl  -1.021910   1.021910  -1.021910
Br   1.120069  -1.120069  -1.120069
"""

# ---------------------------------------------------------------------------
# QM: PBE/def2-SVP
# ---------------------------------------------------------------------------

BASIS = 'def2-svp'


class _CountingScfDriver(ScfRestrictedDriver):
    """ScfRestrictedDriver for PBE that counts its SCF calculations."""

    def __init__(self):
        super().__init__(ostream=silent())
        self.xcfun = 'pbe'
        self.calls = 0

    def compute(self, molecule, basis, *args, **kwargs):
        self.calls += 1
        return super().compute(molecule, basis, *args, **kwargs)


def pbe_data(molecule):
    """E (Hartree), G ((natoms, 3), Hartree/bohr) and H ((3N, 3N)) of molecule, PBE/def2-SVP."""

    basis = MolecularBasis.read(molecule, BASIS, ostream=None)
    scf_driver = _CountingScfDriver()
    scf_results = scf_driver.compute(molecule, basis)
    gradient_driver = ScfGradientDriver(scf_driver)
    gradient_driver.compute(molecule, basis, scf_results)
    hessian_driver = ScfHessianDriver(scf_driver)
    hessian_driver.compute(molecule, basis)
    return scf_driver.get_scf_energy(), gradient_driver.get_gradient(), hessian_driver.hessian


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


def pbe_generator(ostream=None, **settings):
    """
    An IMForceFieldGenerator for H2O2 with PBE/def2-SVP (_CountingScfDriver)
    and without the xTB pre-screen. The defaults make compute write the input
    structure as the only seed point (no conformers, no optimisation) and stop
    there. Settings are assigned as attributes.
    """

    generator = IMForceFieldGenerator(_CountingScfDriver(), ostream=ostream or silent())
    settings = {'gs_basis_set_label': BASIS, 'open_mm_platform': 'Reference',
                'sampling_settings': {'enabled': False, 'e_thrsh_kcal_per_atom': 0.1},
                'add_conformal_structures': False, 'use_minimized_structures': [False, [], []],
                'desired_point_density': 1, **settings}
    for name, value in settings.items():
        setattr(generator, name, value)
    return generator


def construct(**settings):
    """A construction as a user runs it: set_up_the_system, then compute."""

    generator = pbe_generator(**settings)
    generator.set_up_the_system(h2o2())
    generator.compute(h2o2())
    return generator


def file_contents(filename):

    with h5py.File(filename, 'r') as h5f:
        return {key: np.array(h5f[key]) for key in h5f.keys()}


def history(filename):
    """The construction history of a database (a list of dicts)."""

    with h5py.File(filename, 'r') as h5f:
        return json.loads(h5f.attrs.get('msi_construction_history', '[]'))


class _CountingBaselineEngine:
    """
    A baseline engine of DeltaBaseline that counts its calls. The entry
    checks must refuse before any of them.
    """

    def __init__(self, label):
        self.label = label
        self.calls = 0

    def energy_gradient(self, molecule):
        self.calls += 1
        return 0.0, np.zeros((molecule.number_of_atoms(), 3))

    def hessian(self, molecule):
        self.calls += 1
        return np.zeros((3 * molecule.number_of_atoms(),) * 2)


def write_marked_database(filename, baseline_label):
    """
    A database of one datapoint at the input structure, written without QM
    (E = 0, G = 0, H = 0.5 I, mass-weighted, inverse bonds), that names
    baseline_label as its baseline in the file attribute (None: a direct
    database). The entry checks read nothing else of it.
    """

    molecule = h2o2()
    datapoint = InterpolationDatapoint(H2O2_Z_MATRIX, ostream=silent())
    datapoint.update_settings({'use_inverse_bond_length': True, 'use_eq_bond_length': False})
    datapoint.inv_sqrt_masses = 1.0 / np.sqrt(np.repeat(molecule.get_masses(), 3))
    datapoint.cartesian_coordinates = molecule.get_coordinates_in_bohr()
    datapoint.energy, datapoint.gradient, datapoint.hessian = 0.0, np.zeros((4, 3)), 0.5 * np.eye(12)
    datapoint.confidence_radius = 0.5
    datapoint.imp_int_coordinates = {'bonds': [], 'angles': [], 'dihedrals': [], 'impropers': []}
    datapoint.transform_gradient_and_hessian()
    datapoint.write_hdf5(filename, 'point_1')
    if baseline_label is not None:
        with h5py.File(filename, 'a') as h5f:
            h5f.attrs[BASELINE_ATTRIBUTE] = baseline_label


# ---------------------------------------------------------------------------
# 1. Entry checks
# ---------------------------------------------------------------------------


class TestEntryChecks:
    """
    set_up_the_system and compute refuse settings that cannot work, before
    any QM runs. The error then names the wrong setting, instead of a failure
    later in a long construction.
    """

    def test_two_bond_modes_are_refused(self, tmp_path):

        with working_directory(tmp_path):
            generator = pbe_generator(use_eq_bond_length=True)
            with pytest.raises(VeloxChemError):
                generator.set_up_the_system(h2o2())

        assert generator.drivers['gs'][0].calls == 0
        assert not (tmp_path / DATABASE).exists()

    def test_restart_in_another_bond_mode_is_refused(self, tmp_path):
        """
        The database holds points of the inverse bond mode (the default). A
        restart in the eq mode finds none of them; it must stop instead of
        continuing with an empty database.
        """

        with working_directory(tmp_path):
            construct()
            restart = pbe_generator(use_inverse_bond_length=False, use_eq_bond_length=True)
            with pytest.raises(VeloxChemError):
                restart.set_up_the_system(h2o2())

        assert restart.drivers['gs'][0].calls == 0
        assert [entry['event'] for entry in history(tmp_path / DATABASE)] == ['seed stage finished']

    @pytest.mark.parametrize('settings', [
        {'use_inverse_bond_length': False, 'use_eq_bond_length': True, 'bond_rule': True},
        {'use_inverse_bond_length': False, 'use_eq_bond_length': True, 'rotor_form': 'c5'},
        {'use_inverse_bond_length': False, 'use_eq_bond_length': True, 'ring_sat_lever': True},
        {'rotor_form': 'b2'},
        {'bond_scale': 0.0},
        {'permutation_symmetry': 'yes'},
        {'permutation_symmetry': 'methyl', 'exclude_non_core': True},
        {'mirror_symmetry': 'yes'},
        {'mirror_symmetry': True, 'exclude_non_core': True},
    ], ids=['eq-bond_rule', 'eq-rotor_form', 'eq-ring_sat_lever', 'rotor_form', 'bond_scale',
            'permutation_symmetry', 'permutation-exclude_non_core', 'mirror_symmetry',
            'mirror-exclude_non_core'])
    def test_invalid_row_description_is_refused(self, tmp_path, settings):
        """
        The row description needs inverse or plain bonds and valid switch
        values; the permutation symmetry a valid kind and the permuted atoms
        in the weights; the mirror symmetry True or False (the string 'yes'
        is refused) and the swapped atoms in the weights. set_up_the_system
        refuses the settings before any QM.
        """

        with working_directory(tmp_path):
            generator = pbe_generator(**settings)
            with pytest.raises(VeloxChemError):
                generator.set_up_the_system(h2o2())

        assert generator.drivers['gs'][0].calls == 0
        assert not (tmp_path / DATABASE).exists()

    def test_row_description_reaches_the_interpolation_settings(self, tmp_path):
        """
        The switches of the row description are frozen with the other
        interpolation settings in set_up_the_system; every interpolation
        driver of the construction (collector, radius fit, seed stage, xTB
        mirror) gets them from this dictionary, and the history of the
        database records it. The permutation and mirror symmetries are
        accepted together with the radius fit (H2O2 has no tetrahedral
        centre: its mirror images need no relabelling).
        """

        switches = {'bond_scale': 100.0, 'bond_rule': True, 'angle_rule': True,
                    'exo_sat_lever': True, 'ring_sat_lever': True, 'rotor_form': 'c5',
                    'c5_window_deg': 160.0, 'permutation_symmetry': 'all',
                    'mirror_symmetry': True}

        with working_directory(tmp_path):
            generator = pbe_generator(use_opt_confidence_radius=[True, 'multi_grad', 0.5, 0.3], **switches)
            generator.set_up_the_system(h2o2())

        frozen = generator.states_interpolation_settings[0]
        for name, value in switches.items():
            assert frozen[name] == value
        assert generator.sampling_states_interpolation_settings[0]['rotor_form'] == 'c5'
        assert generator.drivers['gs'][0].calls == 0

    def test_mirror_symmetry_is_refused_for_a_stereocentre(self, tmp_path):
        """
        A molecule with a stereocentre has no mirror image that the dynamics
        can reach (it is the other enantiomer): set_up_the_system refuses
        mirror_symmetry before any QM. Without it the same set-up passes.
        """

        chiral = Molecule.read_xyz_string(CHFCLBR_XYZ)
        with working_directory(tmp_path):
            generator = pbe_generator(mirror_symmetry=True)
            with pytest.raises(VeloxChemError, match='mirror_symmetry'):
                generator.set_up_the_system(chiral)
            plain = pbe_generator()
            plain.set_up_the_system(chiral)

        assert generator.drivers['gs'][0].calls == 0
        assert plain.states_interpolation_settings[0]['mirror_symmetry'] is False
        assert not (tmp_path / DATABASE).exists()

    @pytest.mark.parametrize('setting', ['ring_pucker_constraints', 'reset_to_added_point'])
    def test_insertion_switches_must_be_true_or_false(self, tmp_path, setting):
        """
        ring_pucker_constraints and reset_to_added_point decide how a new
        datapoint is re-optimised and where the dynamics continues after it. A
        value other than True or False, e.g. the string 'False' (which is
        true), is refused by compute before any QM.
        """

        with working_directory(tmp_path):
            generator = pbe_generator(**{setting: 'False'})
            generator.set_up_the_system(h2o2())
            with pytest.raises(VeloxChemError):
                generator.compute(h2o2())

        assert generator.drivers['gs'][0].calls == 0
        assert not (tmp_path / DATABASE).exists()

    def test_delta_baseline_has_no_seed_stage(self, tmp_path):
        """
        The seed stage writes QM data, so a delta baseline (DeltaBaseline)
        needs an existing database converted with its convert_database:
        compute refuses a new database before any QM or baseline call.
        """

        engine = _CountingBaselineEngine('toy')
        with working_directory(tmp_path):
            generator = pbe_generator(baseline=DeltaBaseline(engine, ostream=silent()))
            generator.set_up_the_system(h2o2())
            with pytest.raises(VeloxChemError, match='no seed stage'):
                generator.compute(h2o2())

        assert generator.drivers['gs'][0].calls == 0
        assert engine.calls == 0
        assert not (tmp_path / DATABASE).exists()

    @pytest.mark.parametrize('stored, label', [(None, 'toy'), ('toy', None), ('toy', 'other')],
                             ids=['direct-database-delta-run', 'delta-database-direct-run',
                                  'delta-database-other-baseline'])
    def test_database_of_another_baseline_is_refused(self, tmp_path, stored, label):
        """
        A database holds QM data (direct MSI) or QM - baseline (file
        attribute 'msi_delta_baseline'). compute refuses it with another
        baseline before any QM: the run would interpolate data of another
        surface without an error. The history gets no restart entry.
        """

        engine = _CountingBaselineEngine(label)
        settings = {} if label is None else {'baseline': DeltaBaseline(engine, ostream=silent())}
        with working_directory(tmp_path):
            write_marked_database(DATABASE, stored)
            generator = pbe_generator(**settings)
            generator.set_up_the_system(h2o2())
            with pytest.raises(VeloxChemError, match='baseline'):
                generator.compute(h2o2())

        assert generator.drivers['gs'][0].calls == 0
        assert engine.calls == 0
        assert history(tmp_path / DATABASE) == []

    def test_delta_baseline_refuses_the_radius_fit(self, tmp_path):
        """
        The radius fit compares Taylor models with QM data and does not yet
        convert them: compute refuses it with a delta baseline, before any
        QM, on a database of that baseline.
        """

        engine = _CountingBaselineEngine('toy')
        with working_directory(tmp_path):
            write_marked_database(DATABASE, 'toy')
            generator = pbe_generator(baseline=DeltaBaseline(engine, ostream=silent()),
                                      use_opt_confidence_radius=[True, 'multi_grad', 0.5, 0.3])
            generator.set_up_the_system(h2o2())
            with pytest.raises(VeloxChemError, match='radius'):
                generator.compute(h2o2())

        assert generator.drivers['gs'][0].calls == 0
        assert engine.calls == 0
        assert history(tmp_path / DATABASE) == []

    @pytest.mark.parametrize('stored, label', [(None, 'toy'), ('toy', None), ('toy', 'other')],
                             ids=['direct-database-delta-run', 'delta-database-direct-run',
                                  'delta-database-other-baseline'])
    def test_frozen_dynamics_refuses_a_database_of_another_baseline(self, tmp_path, stored, label):
        """
        OpenMMIMDynamics.run_immm refuses a database of another baseline
        before the first step (an MM-only set-up).
        """

        engine = _CountingBaselineEngine(label)
        settings = {'interpolation_type': 'shepard', 'weightfunction_type': 'cartesian',
                    'exponent_p': 2, 'exponent_q': 2, 'use_inverse_bond_length': True,
                    'use_eq_bond_length': False, 'use_tc_weights': False, 'use_mass_weight': True,
                    'imforcefield_file': DATABASE}
        with working_directory(tmp_path):
            write_marked_database(DATABASE, stored)
            molecule = h2o2()
            ff_gen = MMForceFieldGenerator(ostream=silent())
            ff_gen.partial_charges = molecule.get_partial_charges(molecule.get_charge())
            ff_gen.create_topology(molecule)
            dynamics = OpenMMIMDynamics(ostream=silent())
            dynamics.platform = 'Reference'
            dynamics.use_symmetry = False
            if label is not None:
                dynamics.baseline = DeltaBaseline(engine, ostream=silent())
            dynamics.create_system_from_molecule(molecule, {0: settings}, ff_gen, solvent='gas', qm_atoms='all')
            with pytest.raises(VeloxChemError, match='baseline'):
                dynamics.run_immm(ensemble='NVE', nsteps=2, snapshots=1, traj_file='frozen.pdb',
                                  state_file='frozen.xml', output_file='frozen')

        assert engine.calls == 0
        assert not (tmp_path / 'frozen.xml').exists()


# ---------------------------------------------------------------------------
# 2. The datapoint file
# ---------------------------------------------------------------------------


class TestDatapointFile:
    """
    InterpolationDatapoint.write_hdf5 and read_hdf5: the database format, with
    the PBE/def2-SVP data of the input structure.
    """

    @classmethod
    def setup_class(cls):

        # one calculation for all cases
        cls.qm_data = pbe_data(h2o2())

    def datapoint(self, molecule, bond_mode, mass_weighted):

        settings = {'use_inverse_bond_length': bond_mode == 'inverse',
                    'use_eq_bond_length': bond_mode == 'eq'}
        energy, gradient, hessian = self.qm_data[0], self.qm_data[1].copy(), self.qm_data[2].copy()

        datapoint = InterpolationDatapoint(H2O2_Z_MATRIX, ostream=silent())
        datapoint.update_settings(settings)
        if bond_mode == 'eq':
            datapoint.eq_bond_lengths = np.array(
                [molecule.get_distance([i + 1, j + 1], 'bohr') for i, j in H2O2_Z_MATRIX['bonds']])
        if mass_weighted:
            inv_sqrt_masses = 1.0 / np.sqrt(np.repeat(molecule.get_masses(), 3))
            datapoint.inv_sqrt_masses = inv_sqrt_masses
            gradient = (inv_sqrt_masses * gradient.reshape(-1)).reshape(-1, 3)
            hessian = inv_sqrt_masses[:, None] * hessian * inv_sqrt_masses[None, :]
        datapoint.cartesian_coordinates = molecule.get_coordinates_in_bohr()
        datapoint.energy, datapoint.gradient, datapoint.hessian = energy, gradient, hessian
        datapoint.confidence_radius = 0.7
        datapoint.imp_int_coordinates = {'bonds': [(0, 1)], 'angles': [],
                                         'dihedrals': [(2, 0, 1, 3)], 'impropers': []}
        datapoint.transform_gradient_and_hessian()
        return datapoint, settings

    @pytest.mark.parametrize('bond_mode', ['inverse', 'plain', 'eq'])
    @pytest.mark.parametrize('mass_weighted', [False, True])
    def test_write_and_read_back(self, tmp_path, bond_mode, mass_weighted):

        written, settings = self.datapoint(h2o2(), bond_mode, mass_weighted)
        written.write_hdf5(tmp_path / DATABASE, 'point_1')

        read = InterpolationDatapoint(H2O2_Z_MATRIX, ostream=silent())
        read.update_settings(settings)
        read.read_hdf5(tmp_path / DATABASE, 'point_1')

        for name in ('energy', 'internal_gradient', 'internal_hessian', 'gradient', 'hessian',
                     'internal_coordinates_values', 'cartesian_coordinates', 'confidence_radius',
                     'eq_bond_lengths'):
            assert np.array_equal(np.asarray(getattr(read, name)), np.asarray(getattr(written, name))), name
        assert read.z_matrix_dict == written.z_matrix_dict
        assert read.imp_int_coordinates == written.imp_int_coordinates

        # the metric and the bond mode of the stored Cartesian data
        suffix = {'inverse': 'rinv', 'plain': 'r', 'eq': 'eq'}[bond_mode]
        with h5py.File(tmp_path / DATABASE, 'r') as h5f:
            attrs = h5f[f'point_1_{suffix}_dihedral_cartesian_hessian'].attrs
            assert bool(attrs['mass_weighted']) == mass_weighted
            assert attrs['bond_mode'] == suffix

    def test_final_check_reads_the_database_in_its_metric(self, tmp_path):
        """
        The final quality check and the error-driven growth of the network
        seed stage evaluate the database with the driver of
        IMForceFieldGenerator._load_interpolation_driver. With the row
        description on, every datapoint rebuilds its Taylor model from the
        stored Cartesian gradient and Hessian, which are mass-weighted (the
        default). The loader must give the datapoints that metric, as the
        collector does (known issue K56). At the datapoint the switches of
        the row description do not change the model, so the energy and
        gradient equal those without the row description (both differ from
        the PBE gradient only by its translation and rotation part, 2e-5
        Eh/bohr). Without the metric the gradient was off by 6e-3 Eh/bohr
        and the final check reported the errors of another PES. The test
        looks inside the generator because the effect shows only in the
        energies of the final check.
        """

        molecule = h2o2()
        results = {}
        for name, switches in (('native', {}), ('row description', {'bond_rule': True, 'angle_rule': True})):
            directory = tmp_path / name.replace(' ', '_')
            directory.mkdir()
            written, _ = self.datapoint(molecule, 'inverse', mass_weighted=True)
            written.write_hdf5(directory / DATABASE, 'point_1')

            with working_directory(directory):
                generator = pbe_generator(**switches)
                generator.set_up_the_system(molecule)
                driver = generator._load_interpolation_driver(
                    molecule, 0, generator.states_interpolation_settings, DATABASE)
            driver.compute(molecule)
            results[name] = (driver.get_energy(), np.array(driver.get_gradient()))
            assert generator.drivers['gs'][0].calls == 0

        assert abs(results['row description'][0] - self.qm_data[0]) < 1.0e-10
        assert np.max(np.abs(results['row description'][1] - results['native'][1])) < 1.0e-10


# ---------------------------------------------------------------------------
# 3. Frozen settings
# ---------------------------------------------------------------------------


class TestFrozenSettings:
    """
    set_up_the_system freezes the interpolation settings. Attributes changed
    afterwards are not used (known issue K24, fixed), and compute warns about
    each of them.
    """

    changes = {'use_mass_weight': False, 'exponent_p': 4, 'use_tc_weights': False,
               'use_inverse_bond_length': False}

    def test_changes_after_set_up_are_reported_and_not_used(self, tmp_path):

        with working_directory(tmp_path):
            ostream = OutputStream(tmp_path / 'construction.out')
            generator = pbe_generator(ostream=ostream)
            generator.set_up_the_system(h2o2())
            frozen = dict(generator.states_interpolation_settings[0])

            for name, value in self.changes.items():
                setattr(generator, name, value)
            generator.compute(h2o2())
            ostream.close()

        output = (tmp_path / 'construction.out').read_text()
        for name in self.changes:
            assert f'"{name}" was changed after set_up_the_system' in output

        # the seed point has the bond mode and the metric of the set-up
        with h5py.File(tmp_path / DATABASE, 'r') as h5f:
            attrs = h5f['point_1_rinv_dihedral_cartesian_hessian'].attrs
            assert attrs['bond_mode'] == 'rinv'
            assert bool(attrs['mass_weighted'])
        frozen.pop('imforcefield_file')
        assert history(tmp_path / DATABASE)[-1]['interpolation_settings'] == frozen


# ---------------------------------------------------------------------------
# 4. Restart
# ---------------------------------------------------------------------------


class TestRestart:
    """A second construction on the same database continues it."""

    def test_restart_continues_the_database(self, tmp_path):
        """
        With desired_point_density reached, the restart records itself in the
        history and stops: no QM, and the database keeps its points.
        """

        with working_directory(tmp_path):
            construct()
            before = file_contents(DATABASE)
            restart = construct()

        assert restart.drivers['gs'][0].calls == 0
        assert restart.im_results['n_datapoints'] == {0: 1}
        assert ([entry['event'] for entry in history(tmp_path / DATABASE)] ==
                ['seed stage finished', 'construction restarted'])
        after = file_contents(tmp_path / DATABASE)
        assert sorted(after) == sorted(before)
        for key, value in before.items():
            assert np.array_equal(after[key], value), key


# ---------------------------------------------------------------------------
# 5. Label order with 10 or more points
# ---------------------------------------------------------------------------


def loaded_collector(generator, molecule):
    """
    The collector of generator.compute after it has loaded the database and
    the mirror: set up as compute sets it up, with the dynamics settings of
    the last compute, then one MD step of run_qmmm with the QM checks held
    off (start_collect).
    """

    ff_gen = MMForceFieldGenerator(ostream=silent())
    ff_gen.partial_charges = molecule.get_partial_charges(molecule.get_charge())
    ff_gen.create_topology(molecule)

    collector = IMDatabasePointCollecter(ostream=silent())
    collector.non_core_symmetry_groups = generator.symmetry_information
    collector.platform = generator.open_mm_platform
    collector.consider_locality = generator.consider_locality
    collector.identify_relevant_int_coordinates = (generator.identify_relevant_int_coordinates,
                                                   generator.use_minimized_structures[1])
    collector.use_opt_confidence_radius = generator.use_opt_confidence_radius
    collector.system_from_molecule(molecule, generator.roots_z_matrix, ff_gen,
                                   solvent=generator.solvent, qm_atoms='all')
    collector.density_around_data_point = generator.determine_datapoint_density(
        generator.states_interpolation_settings)

    settings = dict(generator.dynamics_settings, nsteps=1, snapshots=1, start_collect=10**9)
    collector.update_settings(settings, generator.states_interpolation_settings,
                              generator.sampling_states_interpolation_settings)
    collector.run_qmmm()
    return collector


class TestLabelOrder:
    """
    HDF5 lists the keys in byte order, so point_10 comes before point_2. The
    radius fit gives radius k to datapoint k, so the collector must load the
    database in number order (known issue K11, fixed). In the files this
    shows only after a fit, deep in a long construction; this test therefore
    looks at the collector's datapoints directly.
    """

    def test_collector_keeps_data_and_radius_with_the_label(self, tmp_path):

        labels = [f'point_{k}' for k in range(1, 13)]
        # distinct radii and geometries, so that data under another label is detected
        radii = {label: 0.30 + 0.03 * k for k, label in enumerate(labels, start=1)}
        geometries = {}

        with working_directory(tmp_path):
            molecule = h2o2()
            generator = pbe_generator(desired_point_density=12)
            generator.set_up_the_system(molecule)

            # a database of 12 points at displaced geometries
            basis = MolecularBasis.read(molecule, generator.gs_basis_set_label, ostream=None)
            rng = np.random.default_rng(1)
            for label in labels:
                geometries[label] = molecule.get_coordinates_in_bohr() + rng.normal(scale=0.05, size=(4, 3))
                point = Molecule(molecule.get_labels(), geometries[label], 'bohr')
                generator.add_point([(point, basis, [0], [])], generator.states_interpolation_settings)
                InterpolationDatapoint(H2O2_Z_MATRIX, ostream=silent()).update_confidence_radius(
                    DATABASE, label, radii[label])

            # the restart stops (12 points reached) and leaves the dynamics settings for the collector
            generator.compute(molecule)
            collector = loaded_collector(generator, molecule)

        assert collector.sorted_state_spec_im_labels[0] == labels
        for label, datapoint in zip(labels, collector.qm_data_point_dict[0], strict=True):
            assert float(datapoint.confidence_radius) == radii[label]
            assert np.array_equal(datapoint.cartesian_coordinates, geometries[label])
