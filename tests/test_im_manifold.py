"""
Tests of the phase-0 groundwork of the excited-state MSI (electronic
manifolds). No QM calculation runs: the "QM" is the analytic
ReferencePotential of test_im_math.py, and the QM drivers of the dispatch
tests are stubs.

Sections, one test class each:

1. TestShepardTerms       InterpolationDriver.compute_terms: the terms of the
                          Shepard sum for one or several payloads (the E, g, H
                          of several states at the geometries of one
                          database), and the normalisation over a subset of
                          the terms.
2. TestQmDispatch         imqmengine: the one QM dispatch of the generator and
                          the collector (xTB, cusp, SCF), the shapes with the
                          leading state axis, the order of the driver calls.
3. TestGroundStateGuards  the guards that keep the classes on the ground state
                          are still there after the removal of the dead
                          multi-state code, with their messages; the removed
                          settings are reported; the rotor classes of the
                          rotatable bonds are no longer keyed like electronic
                          states.
4. TestManifoldClasses    immanifold: ElectronicManifold, QualityRecord,
                          ManifoldResult, and SingleStateManifoldDriver (the
                          driver triples of today behind the interface of a
                          manifold driver).
5. TestStateTracker       immanifold.StateTracker on constructed overlap
                          matrices: swaps, phases, a near-degenerate pair, a
                          missing state, a state outside the solved roots, a
                          changed reference (test T-U5 of the plan).
6. TestQualityGate        immanifold.QualityGate: only the user's rules, no
                          default limits; no rules, no excited-state
                          construction.
7. TestManifoldDatabase   immanifolddatabase: the file of several states
                          (round trip, failed and interrupted writes, gauge
                          entries), a single-state file read as the
                          ground-state manifold, and the refusal of a file
                          that does not hold the states of the run (test T-U4
                          of the plan).
8. TestCuspStates         cuspdriver: the states file of an MRSF run and the
                          overlaps of its states with those of other runs
                          (settings, input, key of the result store, the
                          report read into StateOverlaps and QualityRecord);
                          no cusp run.
9. TestCuspStatesRuns     the same with the cusp program on methaniminium
                          (MRSF BH&HLYP/def2-SVP, about a second per run;
                          skipped without a cusp that knows tddft_states_out:
                          the environment variable CUSP or 'cusp' on the
                          PATH).

Every limit that appears in sections 5 and 6 is an input of that test, chosen
to separate the constructed cases. None is a default of the code or a
recommendation.

The rule behind every test of the default path: compute (the ground-state MSI)
is unchanged, and what compute_terms returns for the one payload of compute is
bitwise what compute returns.
"""

from contextlib import contextmanager
from pathlib import Path
import hashlib
import json
import os
import shutil

import h5py
import numpy as np
import pytest

from veloxchem.molecule import Molecule
from veloxchem.outputstream import OutputStream
from veloxchem.errorhandler import VeloxChemError
from veloxchem.imbaseline import MSIBaseline, NO_BASELINE
from veloxchem.interpolationdriver import InterpolationDriver, ShepardTerms, ShepardWeights
from veloxchem.xtbdriver import XtbDriver
from veloxchem.xtbgradientdriver import XtbGradientDriver
from veloxchem.xtbhessiandriver import XtbHessianDriver
from veloxchem.cuspdriver import (CuspDriver, CuspGradientDriver, CuspHessianDriver, CuspMrsfDriver, CuspTddftDriver,
                                  CuspRunFailure)
from veloxchem.scfrestdriver import ScfRestrictedDriver
from veloxchem.scfgradientdriver import ScfGradientDriver
from veloxchem.scfhessiandriver import ScfHessianDriver
from veloxchem.imforcefieldgenerator import IMForceFieldGenerator
from veloxchem.imdatabasepointcollecter import IMDatabasePointCollecter
from veloxchem.openmmimdynamics import OpenMMIMDynamics
from veloxchem.mmforcefieldgenerator import MMForceFieldGenerator
from veloxchem import imqmengine
from veloxchem.imqmengine import (XtbEngine, CuspEngine, ScfEngine, qm_engine, prepare_qm_data,
                                  compute_qm_energy, compute_qm_gradient, compute_qm_hessian,
                                  SingleStateManifoldDriver)
from veloxchem.interpolationdatapoint import InterpolationDatapoint
from veloxchem.immanifold import (ElectronicManifold, QualityRecord, ManifoldResult, ManifoldDriver, StateOverlaps,
                                  StateTracker, QualityGate)
from veloxchem.immanifolddatabase import (ManifoldDatabase, check_database_manifold, stored_format,
                                          stored_manifold, FORMAT_ATTRIBUTE, MANIFOLD_ATTRIBUTE)
from veloxchem.veloxchemlib import hartree_in_ev

# the fixtures of the MSI math tests (pytest puts the tests directory on sys.path)
import test_im_math as fx


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

# the databases of the tests: (name, builder); every builder returns
# (labels, x0, potential, datapoints, driver, ...)
DATABASES = {
    'water-native': lambda: fx.reference_database(fx.WATER_XYZ, fx.WATER_Z_MATRIX, fx.SETTINGS_CASES[0], n_points=4),
    'ethanol-native': lambda: fx.reference_database(fx.ETHANOL_XYZ, fx.ETHANOL_Z_MATRIX, fx.SETTINGS_CASES[0],
                                                    n_points=4),
    'ethanol-production': lambda: fx.reference_database(fx.ETHANOL_XYZ, fx.ETHANOL_Z_MATRIX, fx.SETTINGS_CASES[1],
                                                        n_points=4),
    'ethanol-eq': lambda: fx.reference_database(fx.ETHANOL_XYZ, fx.ETHANOL_Z_MATRIX, fx.SETTINGS_CASES[4], n_points=4),
    'ethanol-rows': lambda: fx.switched_database('ethanol', fx.ALL_SWITCHES),
    'ethanol-permutations': lambda: fx.symmetric_database({'rotor_form': 'c5'}, kind='all'),
    'ethanol-mirror': lambda: fx.mirror_database(fx.ALL_SWITCHES, kind='all'),
}
# the databases whose weights do not depend on the important coordinates of the tests
PLAIN_WEIGHTS = ['water-native', 'ethanol-native', 'ethanol-rows']


def geometries(x0, datapoints, seed=31):
    """Displaced geometries near the database, and one datapoint itself."""

    rng = np.random.default_rng(seed)
    return [x0 + rng.normal(scale=0.03, size=x0.shape), x0 + rng.normal(scale=0.10, size=x0.shape),
            np.array(datapoints[0].cartesian_coordinates)]


def z_matrix_of(name):

    return fx.WATER_Z_MATRIX if name.startswith('water') else fx.ETHANOL_Z_MATRIX


def second_state(name, driver, datapoints, x0, seed=5, shift=0.25):
    """
    A payload for the datapoints: the same geometries with the energy
    (shifted by shift Hartree), gradient and Hessian of another reference
    potential, as another electronic state at the same geometries would give.

    :return:
        (payload, potential): the datapoints and the potential of the state.
    """

    z_matrix = z_matrix_of(name)
    potential = fx.ReferencePotential(z_matrix, x0, bond_function='1/r', torsions=bool(z_matrix['dihedrals']),
                                      seed=seed)
    settings = {key: getattr(driver, key) for key in
                ('interpolation_type', 'weightfunction_type', 'exponent_p', 'exponent_q', 'use_inverse_bond_length',
                 'use_eq_bond_length', 'use_tc_weights')}
    payload = []
    for datapoint in datapoints:
        x = datapoint.cartesian_coordinates
        energy, gradient, hessian = potential.compute(x)
        payload.append(fx.make_datapoint(
            z_matrix, settings, x, energy + shift, gradient, hessian, radius=datapoint.confidence_radius,
            inv_sqrt_masses=datapoint.inv_sqrt_masses, eq_bond_lengths=datapoint.eq_bond_lengths,
            important=datapoint.imp_int_coordinates))
    return payload, potential


def driver_like(name, driver, datapoints):
    """A second driver with the settings and the metric of driver over other datapoints."""

    settings = {key: getattr(driver, key) for key in
                ('interpolation_type', 'weightfunction_type', 'exponent_p', 'exponent_q', 'use_inverse_bond_length',
                 'use_eq_bond_length', 'use_tc_weights', 'bond_scale', 'bond_rule', 'angle_rule', 'exo_sat_lever',
                 'ring_sat_lever', 'rotor_form', 'permutation_symmetry', 'mirror_symmetry')}
    natoms = datapoints[0].cartesian_coordinates.shape[0]
    return fx.make_driver(z_matrix_of(name), settings, datapoints, natoms,
                          inv_sqrt_masses=driver.impes_coordinate.inv_sqrt_masses,
                          eq_bond_lengths=driver.impes_coordinate.eq_bond_lengths)


class ShiftBaseline(MSIBaseline):
    """A baseline that is not NoBaseline (it adds a constant)."""

    label = 'shift'

    def add_to(self, molecule, energy, gradient):

        return energy + 1.0, gradient

    def remove_from(self, molecule, energy, gradient, hessian=None):

        return (None if energy is None else energy - 1.0), gradient, hessian


# ---------------------------------------------------------------------------
# 1. The terms of the Shepard sum
# ---------------------------------------------------------------------------


class TestShepardTerms:
    """
    compute_terms returns, per payload k, the Taylor models T_i^k of all
    terms and the sums E^k = sum_i W_i T_i^k with one set of weights. With the
    one payload of compute it is compute, bit for bit.
    """

    @pytest.mark.parametrize('name', list(DATABASES))
    def test_one_payload_is_compute(self, name):

        labels, x0, _, datapoints, driver = DATABASES[name]()[:5]

        for x in geometries(x0, datapoints):
            molecule = Molecule(labels, x, 'bohr')

            driver.compute(molecule)
            energy = driver.get_energy()
            gradient = np.array(driver.get_gradient())
            reference = {
                'weights': np.array(driver.normalized_weights_array),
                'raw': np.array(driver.raw_weights_array),
                'potentials': np.array(driver.potentials),
                'gradients': np.array(driver.gradients),
                'indices': list(driver.term_datapoint_indices),
                'datapoint_weights': dict(driver.weights),
                'bond_rmsd': list(driver.bond_rmsd),
                'dihedral_rmsd': list(driver.dihedral_rmsd),
                'sum': driver.sum_of_weights,
            }

            terms = driver.compute_terms(molecule)

            assert isinstance(terms, ShepardTerms)
            assert len(terms.energies) == 1
            # bitwise: the same operations in the same order
            assert terms.energies[0] == energy
            assert np.array_equal(terms.energy_gradients[0], gradient)
            assert np.array_equal(terms.weights, reference['weights'])
            assert np.array_equal(np.array(terms.raw_weights), reference['raw'])
            assert np.array_equal(np.array(terms.potentials[0]), reference['potentials'])
            assert np.array_equal(np.array(terms.gradients[0]), reference['gradients'])
            assert list(terms.datapoint_indices) == reference['indices']
            # the per-term attributes of the driver are those of compute
            assert np.array_equal(driver.normalized_weights_array, reference['weights'])
            assert np.array_equal(np.array(driver.potentials), reference['potentials'])
            assert dict(driver.weights) == reference['datapoint_weights']
            assert list(driver.bond_rmsd) == reference['bond_rmsd']
            assert list(driver.dihedral_rmsd) == reference['dihedral_rmsd']
            assert driver.sum_of_weights == reference['sum']
            # no single energy of several payloads: the one of the earlier compute is gone
            assert driver.get_energy() is None
            assert driver.get_gradient() is None

            # compute is not disturbed by a compute_terms before it
            driver.compute(molecule)
            assert driver.get_energy() == energy
            assert np.array_equal(np.array(driver.get_gradient()), gradient)

    @pytest.mark.parametrize('name', list(DATABASES))
    def test_payloads_share_the_weights_and_keep_their_models(self, name):

        labels, x0, _, datapoints, driver = DATABASES[name]()[:5]
        payload, _ = second_state(name, driver, datapoints, x0)
        other = driver_like(name, driver, payload)

        for x in geometries(x0, datapoints):
            molecule = Molecule(labels, x, 'bohr')

            terms = driver.compute_terms(molecule, [datapoints, payload])

            driver.compute(molecule)
            other.compute(molecule)

            # the first payload is the database of compute
            assert terms.energies[0] == driver.get_energy()
            assert np.array_equal(terms.energy_gradients[0], np.array(driver.get_gradient()))
            # the Taylor models of the second payload are those of a driver over it
            assert np.array_equal(np.array(terms.potentials[1]), np.array(other.potentials))
            assert np.array_equal(np.array(terms.gradients[1]), np.array(other.gradients))
            # ... blended with the weights of the first
            assert np.array_equal(terms.weights, driver.normalized_weights_array)
            energy, gradient = InterpolationDriver._blend(
                terms.weights, terms.weight_gradients, other.potentials, other.gradients)
            assert terms.energies[1] == energy
            assert np.array_equal(terms.energy_gradients[1], gradient)

            if name in PLAIN_WEIGHTS:
                # weights from the geometry and the radius only: the driver over the
                # second payload has the same weights, hence the same sums
                assert np.array_equal(terms.weights, other.normalized_weights_array)
                assert terms.energies[1] == other.get_energy()
                assert np.array_equal(terms.energy_gradients[1], np.array(other.get_gradient()))

    def test_states_differ(self):
        """The second payload is a different surface (the test above is not vacuous)."""

        name = 'ethanol-production'
        labels, x0, _, datapoints, driver = DATABASES[name]()[:5]
        payload, _ = second_state(name, driver, datapoints, x0)
        terms = driver.compute_terms(Molecule(labels, geometries(x0, datapoints)[0], 'bohr'), [datapoints, payload])

        assert abs(terms.energies[1] - terms.energies[0]) > 0.1
        assert np.max(np.abs(terms.energy_gradients[1] - terms.energy_gradients[0])) > 1.0e-3

    @pytest.mark.parametrize('name', ['ethanol-production', 'ethanol-permutations', 'ethanol-mirror'])
    def test_diagnostics_are_those_of_the_geometry(self, name):
        """bond_rmsd etc. have one entry per datapoint, whatever the number of payloads and operations."""

        labels, x0, _, datapoints, driver = DATABASES[name]()[:5]
        payload, _ = second_state(name, driver, datapoints, x0)
        molecule = Molecule(labels, geometries(x0, datapoints)[1], 'bohr')

        driver.compute(molecule)
        reference = (list(driver.bond_rmsd), list(driver.angle_rmsd), list(driver.dihedral_rmsd))
        assert len(reference[0]) == len(datapoints)

        driver.compute_terms(molecule, [datapoints, payload, payload])
        assert (list(driver.bond_rmsd), list(driver.angle_rmsd), list(driver.dihedral_rmsd)) == reference

    @pytest.mark.parametrize('name', ['ethanol-production', 'ethanol-permutations', 'ethanol-mirror'])
    def test_gradient_is_derivative_of_energy(self, name):

        labels, x0, _, datapoints, driver = DATABASES[name]()[:5]
        payload, _ = second_state(name, driver, datapoints, x0)
        x = geometries(x0, datapoints)[0]

        def energies(coords):
            return np.array(driver.compute_terms(Molecule(labels, coords, 'bohr'), [datapoints, payload]).energies)

        numerical = fx.derivative(energies, x)
        terms = driver.compute_terms(Molecule(labels, x, 'bohr'), [datapoints, payload])
        for k in range(2):
            analytic = np.array(terms.energy_gradients[k]).reshape(-1)
            assert np.max(np.abs(numerical[k] - analytic)) < 1.0e-7

    def test_reproduces_the_states_at_the_datapoints(self):
        """At a datapoint every payload returns its stored energy and gradient (Shepard interpolates)."""

        name = 'ethanol-native'
        labels, x0, _, datapoints, driver = DATABASES[name]()[:5]
        payload, potential = second_state(name, driver, datapoints, x0, shift=0.25)

        for datapoint in datapoints:
            x = np.array(datapoint.cartesian_coordinates)
            terms = driver.compute_terms(Molecule(labels, x, 'bohr'), [datapoints, payload])
            energy, gradient, _ = potential.compute(x)
            assert abs(terms.energies[1] - (energy + 0.25)) < 1.0e-10
            assert np.max(np.abs(terms.energy_gradients[1] - gradient)) < 1.0e-6

    @pytest.mark.parametrize('name', ['ethanol-native', 'ethanol-production', 'ethanol-permutations'])
    def test_masked_normalisation_is_the_database_of_the_selected_points(self, name):
        """
        _normalised_weights with a mask is the normalisation of a driver
        that holds only the selected datapoints: the datapoints without the
        wanted quantity leave the sum.
        """

        labels, x0, _, datapoints, driver = DATABASES[name]()[:5]
        # the permutation database has three datapoints, the others four
        keep = [0, 2]
        subset = driver_like(name, driver, [datapoints[i] for i in keep])

        for x in geometries(x0, datapoints)[:2]:
            molecule = Molecule(labels, x, 'bohr')
            terms = driver.compute_terms(molecule)
            mask = np.isin(terms.datapoint_indices, keep)

            masked = driver._normalised_weights(terms.raw_weights, terms.raw_weight_gradients,
                                                terms.fallback_metrics, mask=mask)
            assert isinstance(masked, ShepardWeights)
            subset.compute(molecule)

            # the terms of a driver are ordered operation by operation, datapoint by datapoint: so are the selected
            assert np.array_equal(masked.weights[mask], subset.normalized_weights_array)
            assert np.all(masked.weights[~mask] == 0.0)
            assert np.all(masked.weight_gradients[~mask] == 0.0)
            assert masked.raw_sum == subset.sum_of_weights
            assert abs(np.sum(masked.weights) - 1.0) < 1.0e-13

            # the sum with the masked weights is the interpolation over the selected datapoints
            # (zeros in the sum change the order of the floating-point additions, not the terms)
            energy, gradient = InterpolationDriver._blend(masked.weights, masked.weight_gradients,
                                                          terms.potentials[0], terms.gradients[0])
            assert abs(energy - subset.get_energy()) < 1.0e-13 * max(1.0, abs(energy))
            assert np.max(np.abs(gradient - np.array(subset.get_gradient()))) < 1.0e-13

    def test_mask_is_checked(self):

        labels, x0, _, datapoints, driver = DATABASES['water-native']()[:5]
        terms = driver.compute_terms(Molecule(labels, x0, 'bohr'))
        arguments = (terms.raw_weights, terms.raw_weight_gradients, terms.fallback_metrics)

        with pytest.raises(VeloxChemError, match='selects no term'):
            driver._normalised_weights(*arguments, mask=np.zeros(len(terms.raw_weights), dtype=bool))
        with pytest.raises(VeloxChemError, match='one entry per term'):
            driver._normalised_weights(*arguments, mask=np.ones(len(terms.raw_weights) + 1, dtype=bool))

    def test_wrong_payloads_are_refused(self):

        name = 'ethanol-native'
        labels, x0, _, datapoints, driver = DATABASES[name]()[:5]
        payload, _ = second_state(name, driver, datapoints, x0)
        molecule = Molecule(labels, x0, 'bohr')

        with pytest.raises(VeloxChemError, match='no payload'):
            driver.compute_terms(molecule, [])
        with pytest.raises(VeloxChemError, match='payload 1 has 3 datapoints'):
            driver.compute_terms(molecule, [datapoints, payload[:3]])

        # a payload datapoint at another geometry would be evaluated at the wrong place
        moved = list(payload)
        moved[1], moved[2] = moved[2], moved[1]
        with pytest.raises(VeloxChemError, match='datapoint 1 of payload 1 is not at the geometry'):
            driver.compute_terms(molecule, [datapoints, moved])

    def test_a_baseline_is_refused(self):

        labels, x0, _, datapoints, driver = DATABASES['water-native']()[:5]
        driver.baseline = ShiftBaseline()

        with pytest.raises(VeloxChemError, match='baseline other than NoBaseline'):
            driver.compute_terms(Molecule(labels, x0, 'bohr'))


# ---------------------------------------------------------------------------
# 2. The QM dispatch
# ---------------------------------------------------------------------------


class RecordingStream:
    """An output stream that logs its muting."""

    def __init__(self, log, name):

        self.log, self.name = log, name

    def mute(self):

        self.log.append(self.name + '.mute')

    def unmute(self):

        self.log.append(self.name + '.unmute')


STUB_GRADIENT = np.arange(27, dtype=float).reshape(9, 3) / 100.0
STUB_HESSIAN = np.arange(27 * 27, dtype=float).reshape(27, 27) / 1000.0


def stub_drivers(log):
    """
    Driver triples (energy, gradient, Hessian) of the three programs:
    subclasses of the real driver classes, so that the dispatch finds them,
    that run nothing, log every call and return fixed data. The class
    attributes shadow read-only properties of the real classes.

    :return:
        {'xtb': triple, 'cusp': triple, 'scf': triple}.
    """

    class Xtb(XtbDriver):
        ostream = None

        def __init__(self):
            self.ostream = RecordingStream(log, 'xtb')

        def compute(self, molecule):
            log.append('xtb.compute')

        def get_energy(self):
            return -1.25

    class XtbGradient(XtbGradientDriver):
        ostream = gradient = None

        def __init__(self):
            self.ostream = RecordingStream(log, 'xtbgrad')
            self.gradient = STUB_GRADIENT + 1.0

        def compute(self, molecule):
            log.append('xtbgrad.compute')

    class XtbHessian(XtbHessianDriver):
        ostream = hessian = None

        def __init__(self):
            self.ostream = RecordingStream(log, 'xtbhess')
            self.hessian = STUB_HESSIAN + 1.0

        def compute(self, molecule):
            log.append('xtbhess.compute')

    class Cusp(CuspDriver):
        ostream = None

        def __init__(self):
            self.ostream = RecordingStream(log, 'cusp')

        def compute(self, molecule, derivative=0):
            log.append(f'cusp.compute(derivative={derivative})')
            return {'energy': -2.5}

    class CuspGradient(CuspGradientDriver):
        ostream = gradient = None

        def __init__(self):
            self.ostream = RecordingStream(log, 'cuspgrad')
            self.gradient = STUB_GRADIENT + 2.0

        def compute(self, molecule):
            log.append('cuspgrad.compute')

    class CuspHessian(CuspHessianDriver):
        ostream = hessian = None

        def __init__(self):
            self.ostream = RecordingStream(log, 'cusphess')
            self.hessian = STUB_HESSIAN + 2.0

        def compute(self, molecule):
            log.append('cusphess.compute')

    class Scf(ScfRestrictedDriver):
        ostream = scf_energy = filename = checkpoint_file = None

        def __init__(self):
            self.ostream = RecordingStream(log, 'scf')
            self.scf_energy = -3.75
            self.filename = 'kept'
            self.checkpoint_file = 'kept.h5'

        def compute(self, molecule, basis):
            log.append(f'scf.compute({basis})')
            return {'tag': 'scf results'}

    class ScfGradient(ScfGradientDriver):
        ostream = gradient = None

        def __init__(self):
            self.ostream = RecordingStream(log, 'scfgrad')
            self.gradient = STUB_GRADIENT + 3.0

        def compute(self, molecule, basis, scf_results):
            log.append(f'scfgrad.compute({basis}, {scf_results})')

    class ScfHessian(ScfHessianDriver):
        ostream = hessian = None

        def __init__(self):
            self.ostream = RecordingStream(log, 'scfhess')
            self.hessian = STUB_HESSIAN + 3.0

        def compute(self, molecule, basis):
            log.append(f'scfhess.compute({basis})')

    return {'xtb': (Xtb(), XtbGradient(), XtbHessian()), 'cusp': (Cusp(), CuspGradient(), CuspHessian()),
            'scf': (Scf(), ScfGradient(), ScfHessian())}


# per program: its engine, the stub energy, the shift of the stub gradient and
# Hessian, and the calls of the energy, gradient and Hessian in this order
DISPATCH = {
    'xtb': (XtbEngine, -1.25, 1.0, [
        'xtb.mute', 'xtb.compute', 'xtb.unmute',
        'xtbgrad.mute', 'xtbgrad.compute', 'xtbgrad.unmute',
        'xtbhess.mute', 'xtbhess.compute', 'xtbhess.unmute']),
    'cusp': (CuspEngine, -2.5, 2.0, [
        'cusp.mute', 'cusp.compute(derivative=1)', 'cusp.unmute',
        'cuspgrad.mute', 'cuspgrad.compute', 'cuspgrad.unmute',
        'cusphess.mute', 'cusphess.compute', 'cusphess.unmute']),
    'scf': (ScfEngine, -3.75, 3.0, [
        'scf.mute', 'scf.compute(BASIS)', 'scf.unmute',
        "scfgrad.mute", "scfgrad.compute(BASIS, {'tag': 'scf results'})", 'scfgrad.unmute',
        'scfhess.mute', 'scfhess.compute(BASIS)', 'scfhess.unmute']),
}


def silent():
    """An output stream without output (see test_im_math.silent)."""

    return OutputStream(None)


def ethanol():

    return Molecule.read_xyz_string(fx.ETHANOL_XYZ)


class TestQmDispatch:
    """
    imqmengine holds the calls of the xTB, cusp and SCF drivers once; the
    generator and the collector delegate to it. The results carry a leading
    state axis of length 1.
    """

    @pytest.mark.parametrize('program', list(DISPATCH))
    def test_engine_of_a_driver(self, program):

        engine = DISPATCH[program][0]
        energy_driver, gradient_driver, hessian_driver = stub_drivers([])[program]

        assert qm_engine(energy_driver, 'energy') is engine
        assert qm_engine(gradient_driver, 'gradient') is engine
        assert qm_engine(hessian_driver, 'hessian') is engine
        # a driver is found only in its own place of the triple
        assert qm_engine(energy_driver, 'gradient') is None
        assert qm_engine(gradient_driver, 'hessian') is None
        assert qm_engine(hessian_driver, 'energy') is None

    @pytest.mark.parametrize('program', list(DISPATCH))
    def test_results_shapes_and_calls(self, program):

        _, energy, shift, calls = DISPATCH[program]
        log = []
        drivers = stub_drivers(log)[program]
        molecule = ethanol()

        energies, scf_results, rsp_results = compute_qm_energy(drivers[0], molecule, 'BASIS')
        gradients = compute_qm_gradient(drivers[1], molecule, 'BASIS', scf_results, rsp_results)
        hessians = compute_qm_hessian(drivers[2], molecule, 'BASIS')

        # the leading axis is the state axis: one state
        assert energies.shape == (1,) and energies[0] == energy
        assert gradients.shape == (1, 9, 3) and np.array_equal(gradients[0], STUB_GRADIENT + shift)
        assert hessians.shape == (1, 27, 27) and np.array_equal(hessians[0], STUB_HESSIAN + shift)
        assert rsp_results is None
        assert scf_results == ({'tag': 'scf results'} if program == 'scf' else None)
        assert log == calls

        if program == 'scf':
            # the SCF driver must not write its checkpoint files into the run directory
            assert drivers[0].filename is None and drivers[0].checkpoint_file is None

    @pytest.mark.parametrize('program', list(DISPATCH))
    def test_generator_and_collector_delegate(self, program):
        """Both classes return what the module returns, with the same calls."""

        generator = IMForceFieldGenerator(XtbDriver(ostream=silent()), ostream=silent())
        collector = object.__new__(IMDatabasePointCollecter)
        molecule = ethanol()

        reference_log = []
        drivers = stub_drivers(reference_log)[program]
        reference = [compute_qm_energy(drivers[0], molecule, 'BASIS')]
        reference.append(compute_qm_gradient(drivers[1], molecule, 'BASIS', reference[0][1], None))
        reference.append(compute_qm_hessian(drivers[2], molecule, 'BASIS'))

        for owner in (generator, collector):
            log = []
            drivers = stub_drivers(log)[program]
            energies, scf_results, rsp_results = owner._compute_energy(drivers[0], molecule, 'BASIS')
            gradients = owner._compute_gradient(drivers[1], molecule, 'BASIS', scf_results, rsp_results)
            hessians = owner._compute_hessian(drivers[2], molecule, 'BASIS')

            assert np.array_equal(energies, reference[0][0]) and scf_results == reference[0][1]
            assert np.array_equal(gradients, reference[1])
            assert np.array_equal(hessians, reference[2])
            assert log == reference_log

    @pytest.mark.parametrize('program', list(DISPATCH))
    @pytest.mark.parametrize('with_hessian', [True, False])
    def test_generator_qm_data(self, program, with_hessian):
        """
        _compute_qm_data: energy, gradient and (optionally) Hessian of one
        geometry. cusp gives all three in one run, done first and read by the
        three calls; the other programs have no such run.
        """

        _, energy, shift, calls = DISPATCH[program]
        generator = IMForceFieldGenerator(XtbDriver(ostream=silent()), ostream=silent())
        log = []
        drivers = stub_drivers(log)[program]

        energies, gradients, hessians = generator._compute_qm_data(drivers, ethanol(), 'BASIS', states=[0],
                                                                   with_hessian=with_hessian)

        assert energies.shape == (1,) and energies[0] == energy
        assert gradients.shape == (1, 9, 3)
        expected = list(calls) if with_hessian else list(calls[:6])
        if program == 'cusp' and with_hessian:
            expected = ['cusp.mute', 'cusp.compute(derivative=2)', 'cusp.unmute'] + expected
        assert log == expected
        if with_hessian:
            assert hessians.shape == (1, 27, 27) and np.array_equal(hessians[0], STUB_HESSIAN + shift)
        else:
            assert hessians is None

    def test_combined_run_only_where_the_program_has_one(self):

        for program, expected in (('xtb', []), ('scf', []),
                                  ('cusp', ['cusp.mute', 'cusp.compute(derivative=2)', 'cusp.unmute'])):
            log = []
            prepare_qm_data(stub_drivers(log)[program], ethanol(), with_hessian=True)
            assert log == expected
            log.clear()
            prepare_qm_data(stub_drivers(log)[program], ethanol(), with_hessian=False)
            assert log == []

    def test_missing_results_of_xtb_are_errors(self):
        """Off the master rank the xTB getters return None: an error, not an array of None."""

        log = []
        energy_driver, _, hessian_driver = stub_drivers(log)['xtb']
        energy_driver.get_energy = lambda: None
        hessian_driver.hessian = None

        with pytest.raises(RuntimeError, match='XTB energy is None'):
            compute_qm_energy(energy_driver, ethanol())
        with pytest.raises(RuntimeError, match='XTB Hessian is None'):
            compute_qm_hessian(hessian_driver, ethanol())

    def test_unknown_drivers_are_refused(self):

        generator = IMForceFieldGenerator(XtbDriver(ostream=silent()), ostream=silent())
        collector = object.__new__(IMDatabasePointCollecter)

        for owner in (imqmengine, generator, collector):
            energy, gradient, hessian = ((compute_qm_energy, compute_qm_gradient, compute_qm_hessian)
                                         if owner is imqmengine else
                                         (owner._compute_energy, owner._compute_gradient, owner._compute_hessian))
            with pytest.raises(ValueError, match='Could not compute the QM energy. Please define a QM driver.'):
                energy(object(), ethanol())
            with pytest.raises(ValueError, match='Could not compute the QM gradient. Please define a QM gradient'):
                gradient(object(), ethanol())
            with pytest.raises(ValueError, match='Could not compute the QM Hessian. Please define a QM Hessian'):
                hessian(object(), ethanol())


# ---------------------------------------------------------------------------
# 3. The ground-state guards and the removed multi-state code
# ---------------------------------------------------------------------------


@contextmanager
def working_directory(path):
    """Runs the block in path (the classes write their files into the working directory)."""

    start = os.getcwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(start)


def write_ethanol_database(filename, n_points=2):
    """
    A database of ethanol with the datapoints of the reference potential,
    written as the collector writes them (inverse bonds, mass-weighted).

    :return:
        The interpolation settings of the database.
    """

    case = ('inverse', True, 2, 2, False)
    _, _, _, datapoints, _ = fx.reference_database(fx.ETHANOL_XYZ, fx.ETHANOL_Z_MATRIX, case, n_points=n_points)
    for k, datapoint in enumerate(datapoints):
        datapoint.write_hdf5(str(filename), f'point_{k + 1}')
    return dict(fx.im_settings('inverse', 2, 2, False), use_mass_weight=True, imforcefield_file=str(filename))


class StopBeforeQm(Exception):
    """Raised by the stubs that stand where the first QM or set-up step would start."""


GROUND_STATE_ONLY = 'Only ground-state potential construction is currently supported.'


class TestGroundStateGuards:
    """
    The multi-state code that could never run was removed (the random change
    of state and excitation_pulse of OpenMMIMDynamics, the branches for
    roots above 0 that read a missing attribute, the response-solver slice
    and the 'es' basis branches of IMForceFieldGenerator). The guards stay
    until each is replaced by an implementation, and these tests hold their
    messages.
    """

    @pytest.mark.parametrize('roots', [[1], [0, 1], [2]])
    def test_generator_refuses_other_roots(self, roots):

        with pytest.raises(VeloxChemError, match=GROUND_STATE_ONLY):
            IMForceFieldGenerator(XtbDriver(ostream=silent()), roots_to_follow=roots, ostream=silent())

    @pytest.mark.parametrize('roots', [[1], [0, 1]])
    def test_generator_refuses_roots_assigned_after_the_constructor(self, roots):
        """compute repeats the guard before the set-up and before any QM."""

        generator = IMForceFieldGenerator(XtbDriver(ostream=silent()), ostream=silent())
        generator.roots_to_follow = roots

        def stop(*args, **kwargs):
            raise StopBeforeQm()

        generator.set_up_the_system = stop
        generator.drivers['gs'][0].compute = stop

        with pytest.raises(VeloxChemError, match=GROUND_STATE_ONLY):
            generator.compute(ethanol())

    def test_generator_refuses_an_excited_state_of_cusp(self):

        class ExcitedState(CuspDriver):
            ostream = None

            def __init__(self):
                self.ostream = silent()

            def is_ground_state(self):
                return False

            def get_method_label(self):
                return 'stub S1'

        with pytest.raises(VeloxChemError, match='the cusp driver must target the ground state'):
            IMForceFieldGenerator(ExcitedState(), ostream=silent())

    def test_generator_reports_the_removed_settings(self):

        generator = IMForceFieldGenerator(XtbDriver(ostream=silent()), ostream=silent())
        assert not hasattr(generator, 'es_basis_set_label')
        assert generator._check_user_settings() == []

        generator.es_basis_set_label = '6-31g*'
        generator.excitation_pulse = (10, 1)
        messages = generator._check_user_settings()

        assert len(messages) == 2
        for name, message in zip(('es_basis_set_label', 'excitation_pulse'), messages):
            assert f'setting "{name}" is not used and has no effect' in message
            assert 'Only ground-state database construction is supported.' in message

    def test_generator_reports_unread_basis_keys(self):
        """states_basis has the key 'gs'; another key is reported and changes nothing."""

        generator = IMForceFieldGenerator(XtbDriver(ostream=silent()), ostream=silent())
        warnings = []
        generator.ostream.print_warning = warnings.append

        def stop(*args, **kwargs):
            raise StopBeforeQm()

        generator.set_up_the_system = stop

        with pytest.raises(StopBeforeQm):
            generator.compute(ethanol(), states_basis={'gs': 'def2-svp', 'es': '6-31g*'})
        assert any("states_basis keys ['es'] are not used" in message for message in warnings)

        warnings.clear()
        with pytest.raises(StopBeforeQm):
            generator.compute(ethanol(), states_basis={'gs': 'def2-svp'})
        assert not any('states_basis' in message for message in warnings)

    def test_collector_refuses_other_roots(self):

        collector = object.__new__(IMDatabasePointCollecter)
        collector.nodes = 1
        for roots in ([1], [0, 1], [0, 0]):
            collector.roots_to_follow = roots
            with pytest.raises(VeloxChemError, match='only the ground state is supported; roots_to_follow must be'):
                collector._check_run_qmmm_scope()

    @pytest.mark.parametrize('roots', [[1], [0, 1]])
    def test_dynamics_refuses_other_roots(self, roots):

        pytest.importorskip('openmm')
        dynamics = OpenMMIMDynamics(ostream=silent())
        dynamics.system = object()

        with pytest.raises(RuntimeError, match='Currently Interpolation is restricted to ground state dynamics!'):
            dynamics.run_immm(roots_to_follow=roots)

    @pytest.mark.parametrize('root', [1, 2])
    def test_dynamics_refuses_the_settings_of_other_roots(self, root):
        """
        Before, these roots reached branches that read self.drivers, which
        the class does not have (AttributeError). Now they are refused before
        the database is opened.
        """

        pytest.importorskip('openmm')
        dynamics = OpenMMIMDynamics(ostream=silent())

        with pytest.raises(VeloxChemError, match=f'only the ground state .root 0. is supported; '
                                                  f'interpolation_settings has the root {root}'):
            dynamics.set_up_the_system(ethanol(), {root: {'imforcefield_file': 'not_opened.h5'}})

    def test_dynamics_has_no_change_of_state(self, tmp_path):
        """
        The state of the dynamics is the root it was started with. The
        removed code changed it at random when two roots came within
        20 kJ/mol, and at the step of excitation_pulse.
        """

        pytest.importorskip('openmm')
        import veloxchem.openmmimdynamics as module

        assert not hasattr(OpenMMIMDynamics(ostream=silent()), 'excitation_pulse')
        assert not hasattr(module, 'random')

        settings = write_ethanol_database(tmp_path / 'ethanol.h5')
        with working_directory(tmp_path):
            molecule = ethanol()
            force_field = MMForceFieldGenerator(ostream=silent())
            force_field.partial_charges = molecule.get_partial_charges(molecule.get_charge())
            force_field.create_topology(molecule)
            dynamics = OpenMMIMDynamics(ostream=silent())
            dynamics.platform = 'Reference'
            dynamics.use_symmetry = False
            dynamics.create_system_from_molecule(molecule, {0: settings}, force_field, solvent='gas',
                                                 qm_atoms='all')
            dynamics.run_immm(ensemble='NVE', timestep=0.5, nsteps=3, snapshots=1, traj_file='run.pdb',
                              state_file='run.xml', output_file='run')

        assert dynamics.current_state == 0
        assert len(dynamics.qm_potentials) == 3

    @pytest.mark.parametrize('use_symmetry', [False, True])
    def test_rotor_classes_are_not_electronic_states(self, tmp_path, use_symmetry):
        """
        The symmetry information of the ground state (key 'gs') is built from
        the rotor class 'single' of the rotatable bonds (keyed 'gs' before, like
        an electronic state). With use_symmetry the methyl hydrogens of ethanol
        are that class: its rotor group, and the atoms left out of the weights.
        """

        pytest.importorskip('openmm')
        settings = write_ethanol_database(tmp_path / 'ethanol.h5')
        dynamics = OpenMMIMDynamics(ostream=silent())
        dynamics.use_symmetry = use_symmetry
        with working_directory(tmp_path):
            dynamics.set_up_the_system(ethanol(), {0: settings})

        information = dynamics.symmetry_information
        assert sorted(information) == ['es', 'gs'] and len(information['es']) == 0
        methyl = [3, 4, 5]
        assert information['gs'][0] == list(range(9))
        assert information['gs'][1] == ([methyl] if use_symmetry else [])
        assert information['gs'][2] == ([methyl] if use_symmetry else [])
        assert information['gs'][4] == (methyl if use_symmetry else [])
        assert information['gs'][3] == [a for a in range(9) if a not in information['gs'][4]]

    def test_generator_symmetry_information_of_the_ground_state(self, tmp_path):
        """The generator passes no symmetry groups: no rotor groups, every atom in the weights."""

        generator = IMForceFieldGenerator(XtbDriver(ostream=silent()), ostream=silent())
        generator.add_conformal_structures = False
        with working_directory(tmp_path):
            generator.set_up_the_system(ethanol())

        information = generator.symmetry_information
        assert sorted(information) == ['es', 'gs'] and len(information['es']) == 0
        assert information['gs'][1] == [] and information['gs'][2] == [] and information['gs'][4] == []
        assert information['gs'][3] == list(range(9))
        assert sorted(generator.drivers) == ['es', 'gs'] and generator.drivers['es'] is None


# ---------------------------------------------------------------------------
# 4. The manifold, the quality record, the result and the single-state driver
# ---------------------------------------------------------------------------


class TestManifoldClasses:

    def test_manifold(self):

        manifold = ElectronicManifold(['S0', 'S1', 'S2'], method_label='mrsf bhhlyp/def2-svp', active_state='S1')

        assert manifold.states == ('S0', 'S1', 'S2') and manifold.number_of_states == 3
        assert manifold.representation == 'adiabatic'
        assert manifold.index('S2') == 2
        assert manifold.pairs() == [('S0', 'S1'), ('S0', 'S2'), ('S1', 'S2')]
        # a pair has one label, in the order of the state axis
        assert manifold.pair_label('S0', 'S2') == manifold.pair_label('S2', 'S0') == 'S0-S2'
        assert 'S0, S1, S2' in manifold.describe() and 'mrsf bhhlyp/def2-svp' in manifold.describe()

    def test_manifold_of_a_ground_state_database(self):

        assert ElectronicManifold.ground_state().is_ground_state_only()
        assert ElectronicManifold.ground_state('xtb').states == ('S0',)
        assert not ElectronicManifold(['S1']).is_ground_state_only()
        assert not ElectronicManifold(['S0', 'S1']).is_ground_state_only()
        assert not ElectronicManifold(['S0'], representation='diabatic').is_ground_state_only()

    @pytest.mark.parametrize('arguments, message', [
        (dict(states=[]), 'non-empty list of state labels'),
        (dict(states='S0'), 'non-empty list of state labels'),
        (dict(states=['S0', 'S0']), 'not unique'),
        (dict(states=['S0', 'S-1']), 'is not a state label'),
        (dict(states=['S0/x']), 'is not a state label'),
        (dict(states=['0S']), 'is not a state label'),
        (dict(states=[0, 1]), 'is not a state label'),
        (dict(states=['S0'], representation='mixed'), 'representation must be one of'),
        (dict(states=['S0', 'S1'], active_state='S2'), 'is not one of the states'),
        (dict(states=['S0'], method_label=''), 'method_label must be'),
    ])
    def test_manifold_refuses(self, arguments, message):

        with pytest.raises(VeloxChemError, match=message):
            ElectronicManifold(**arguments)

    def test_manifold_is_stored_as_json(self):

        manifold = ElectronicManifold(['S0', 'S1'], method_label='m', representation='diabatic', active_state='S1')
        copy = ElectronicManifold.from_json(manifold.to_json())

        assert copy == manifold and copy.to_json() == manifold.to_json()
        assert ElectronicManifold.from_json(manifold.to_json().encode()) == manifold

        data = manifold.to_dict()
        data['charge'] = 1
        with pytest.raises(VeloxChemError, match="unknown entries .'charge'."):
            ElectronicManifold.from_dict(data)
        with pytest.raises(VeloxChemError, match='has no states'):
            ElectronicManifold.from_dict({'method_label': 'm'})

    def test_same_data_ignores_the_active_state(self):
        """The active state belongs to a run; states, method and representation belong to the data."""

        manifold = ElectronicManifold(['S0', 'S1'], method_label='m', active_state='S1')

        assert manifold.same_data_as(ElectronicManifold(['S0', 'S1'], method_label='m', active_state='S0'))
        assert manifold != ElectronicManifold(['S0', 'S1'], method_label='m', active_state='S0')
        assert not manifold.same_data_as(ElectronicManifold(['S1', 'S0'], method_label='m'))
        assert not manifold.same_data_as(ElectronicManifold(['S0', 'S1'], method_label='other'))
        assert not manifold.same_data_as(ElectronicManifold(['S0', 'S1'], method_label='m',
                                                            representation='diabatic'))
        assert not manifold.same_data_as(ElectronicManifold(['S0', 'S1', 'S2'], method_label='m'))
        assert not manifold.same_data_as('S0, S1')

    def test_quality_record_round_trip(self):

        record = QualityRecord(['S0', 'S1'])
        assert set(vars(record)) == set(QualityRecord.FIELDS)

        record.set_root_energies({'singlet': np.array([-1.0, -0.9, -0.75]), 'triplet': [-0.95, -0.80]})
        record.roots = {'S0': np.int64(0), 'S1': 1}
        record.s_squared = {'S0': np.float64(0.01), 'S1': 0.05}
        record.stability_eigenvalue = 0.031
        record.guess_source = 'orbitals'
        record.orbital_displacement = 0.12
        record.retries = 1
        record.converged = {'scf': True, 'response': np.bool_(True), 'z_vector': None}
        record.reference_identity = {'open_shell_singular': np.array([0.99, 0.98]),
                                     'doubly_occupied_min_singular': 0.97, 'reference_determinant': 0.9}
        record.flags = ('S1: root_flip',)

        # the gaps belong to the stored energies
        assert record.gap_10 == -0.9 - -1.0 and record.gap_21 == -0.75 - -0.9
        assert record.triplet_gap_12 == -0.80 - -0.95

        copy = QualityRecord.from_json(record.to_json())
        assert copy == record
        assert copy.to_dict() == json.loads(record.to_json())
        assert copy.roots == {'S0': 0, 'S1': 1} and copy.converged['z_vector'] is None
        assert copy.reference_identity['open_shell_singular'] == [0.99, 0.98]

    def test_quality_record_gaps_need_the_roots(self):

        record = QualityRecord(['S0'])
        record.set_root_energies({'singlet': [-1.0, -0.9]})
        assert record.gap_10 is not None and record.gap_21 is None and record.triplet_gap_12 is None

    def test_quality_record_refuses_what_it_does_not_know(self):

        data = QualityRecord(['S0']).to_dict()

        with pytest.raises(VeloxChemError, match='has version 2'):
            QualityRecord.from_dict(dict(data, version=2))
        with pytest.raises(VeloxChemError, match="unknown fields .'new_field'."):
            QualityRecord.from_dict(dict(data, new_field=1))
        del data['flags']
        with pytest.raises(VeloxChemError, match="misses .'flags'."):
            QualityRecord.from_dict(data)

        record = QualityRecord(['S0'])
        record.roots = {'S0': object()}
        with pytest.raises(VeloxChemError, match='cannot be stored'):
            record.to_dict()

    def test_result_stacks_the_states(self):

        result = ManifoldResult(['S0', 'S1'])
        result.energies = {'S0': -1.0, 'S1': -0.9}
        result.gradients = {'S1': np.ones((9, 3))}

        assert np.array_equal(result.stacked_energies(), [-1.0, -0.9])
        assert np.array_equal(result.stacked_energies(['S1']), [-0.9])
        assert result.stacked_gradients(['S1']).shape == (1, 9, 3)
        with pytest.raises(VeloxChemError, match="no gradient for the state.s. .'S0'."):
            result.stacked_gradients()
        with pytest.raises(VeloxChemError, match='no Hessian'):
            result.stacked_hessians()

    def test_derivative_orders(self):

        orders = ManifoldDriver.derivative_orders
        assert orders(('S0', 'S1'), 2) == {'S0': 2, 'S1': 2}
        # a state without an entry gets the energy only
        assert orders(('S0', 'S1'), {'S1': 2}) == {'S0': 0, 'S1': 2}
        with pytest.raises(VeloxChemError, match="state.s. .'S2'., which are not computed"):
            orders(('S0', 'S1'), {'S2': 1})
        for wrong in (3, -1, 1.0, True):
            with pytest.raises(VeloxChemError, match='must be 0, 1 or 2'):
                orders(('S0',), wrong)
        with pytest.raises(NotImplementedError):
            ManifoldDriver().compute(ethanol(), ('S0',))

    @pytest.mark.parametrize('program', list(DISPATCH))
    @pytest.mark.parametrize('with_hessian', [True, False])
    def test_single_state_driver_is_the_generator_qm_data(self, program, with_hessian):
        """The same numbers and the same driver calls in the same order as IMForceFieldGenerator._compute_qm_data."""

        generator = IMForceFieldGenerator(XtbDriver(ostream=silent()), ostream=silent())
        reference_log = []
        energies, gradients, hessians = generator._compute_qm_data(
            stub_drivers(reference_log)[program], ethanol(), 'BASIS', with_hessian=with_hessian)

        log = []
        driver = SingleStateManifoldDriver(stub_drivers(log)[program], basis='BASIS', method_label=program)
        result = driver.compute(ethanol(), derivative=2 if with_hessian else 1)

        assert log == reference_log
        assert result.states == ('S0',) and driver.supported_states == ('S0',)
        assert np.array_equal(result.stacked_energies(), energies)
        assert np.array_equal(result.stacked_gradients(), gradients)
        if with_hessian:
            assert np.array_equal(result.stacked_hessians(), hessians)
        else:
            assert result.hessians == {}
        assert result.raw['scf_results'] == ({'tag': 'scf results'} if program == 'scf' else None)
        assert result.couplings == {} and result.overlaps is None and result.quality is None

    @pytest.mark.parametrize('program', list(DISPATCH))
    def test_single_state_driver_energy_only(self, program):

        _, energy, _, calls = DISPATCH[program]
        log = []
        driver = SingleStateManifoldDriver(stub_drivers(log)[program], basis='BASIS', method_label=program)
        result = driver.compute(ethanol(), ('S0',), derivative=0)

        # the calls of the energy alone, as the engine of the program makes them
        assert log == list(calls[:3])
        assert result.energies == {'S0': energy} and result.gradients == {} and result.hessians == {}

    def test_single_state_driver_refuses_what_it_can_not_give(self):

        driver = SingleStateManifoldDriver(stub_drivers([])['xtb'])
        assert driver.max_derivative == 2 and not driver.supports_couplings and not driver.supports_overlaps

        with pytest.raises(VeloxChemError, match='the drivers compute only S0'):
            driver.compute(ethanol(), ('S0', 'S1'))
        with pytest.raises(VeloxChemError, match='the drivers compute only S0'):
            driver.compute(ethanol(), ('S1',))
        with pytest.raises(VeloxChemError, match='has no couplings'):
            driver.compute(ethanol(), ('S0',), couplings=[('S0', 'S1')])
        with pytest.raises(VeloxChemError, match='computes no overlaps with a reference'):
            driver.compute(ethanol(), ('S0',), reference='states.bin')
        with pytest.raises(VeloxChemError, match='must be 0, 1 or 2'):
            driver.compute(ethanol(), ('S0',), derivative=3)

        energy_only = SingleStateManifoldDriver((stub_drivers([])['xtb'][0], None, None))
        assert energy_only.max_derivative == 0
        with pytest.raises(VeloxChemError, match='derivative 1 needs a driver that was not given'):
            energy_only.compute(ethanol(), derivative=1)
        with pytest.raises(VeloxChemError, match='drivers must be the .energy, gradient, Hessian. drivers'):
            SingleStateManifoldDriver((None, None, None))

    def test_single_state_driver_and_the_state_of_its_driver(self):
        """A driver that names its target state must target the state of the adapter."""

        class TargetsS1:

            def state_label(self):
                return 'S1'

            def get_method_label(self):
                return 'stub method, S1'

        driver = SingleStateManifoldDriver((TargetsS1(), None, None), state='S1')
        assert driver.state == 'S1' and driver.method_label == 'stub method, S1'
        assert SingleStateManifoldDriver((TargetsS1(), None, None), state='S1', method_label='m').method_label == 'm'
        with pytest.raises(VeloxChemError, match='the driver computes S1, not S0'):
            SingleStateManifoldDriver((TargetsS1(), None, None))


# ---------------------------------------------------------------------------
# 5. The state tracker (T-U5)
# ---------------------------------------------------------------------------


def rotation_of_two(angle_deg, n=3, first=1, second=2):
    """The identity of n states with the states first and second rotated into each other by the angle."""

    angle = np.radians(angle_deg)
    matrix = np.eye(n)
    matrix[first, first] = matrix[second, second] = np.cos(angle)
    matrix[first, second] = np.sin(angle)
    matrix[second, first] = -np.sin(angle)
    return matrix


class TestStateTracker:

    STATES = ('S0', 'S1', 'S2')

    def test_same_order(self):

        result = StateTracker().assign(np.eye(3), self.STATES)

        assert result.roots() == {'S0': 0, 'S1': 1, 'S2': 2}
        assert result.signs() == {'S0': 1.0, 'S1': 1.0, 'S2': 1.0}
        assert result.flags() == [] and not result.is_flagged()
        assert result.total == 3.0
        for state in self.STATES:
            assignment = result.assignments[state]
            assert assignment.overlap == 1.0 and assignment.abs_overlap == 1.0
            assert assignment.runner_up == 0.0 and assignment.captured_norm == 1.0

    def test_swap_with_phases(self):
        """S1 and S2 have changed their energy order, and S1 its phase."""

        overlap = np.array([[0.99, 0.01, 0.00],
                            [0.00, 0.05, -0.98],
                            [0.02, 0.97, 0.03]])
        result = StateTracker().assign(overlap, self.STATES)

        assert result.roots() == {'S0': 0, 'S1': 2, 'S2': 1}
        assert result.signs() == {'S0': 1.0, 'S1': -1.0, 'S2': 1.0}
        assert result.flags() == ['S1: root_flip', 'S2: root_flip']
        assert result.assignments['S1'].overlap == -0.98 and result.assignments['S1'].abs_overlap == 0.98
        assert result.assignments['S1'].runner_up == 0.05 and result.assignments['S1'].runner_up_root == 1
        assert result.assignments['S2'].captured_norm == pytest.approx(0.02**2 + 0.97**2 + 0.03**2)
        # the sign of a coupling vector between two roots, in the phases of the reference
        assert result.coupling_sign('S0', 'S1') == -1.0 and result.coupling_sign('S1', 'S2') == -1.0
        assert result.coupling_sign('S0', 'S2') == 1.0

    def test_expected_roots_of_the_reference(self):
        """No flip if the reference point had the states at these roots already."""

        overlap = np.array([[0.99, 0.01, 0.00],
                            [0.00, 0.05, -0.98],
                            [0.02, 0.97, 0.03]])
        result = StateTracker().assign(overlap, self.STATES, expected_roots={'S0': 0, 'S1': 2, 'S2': 1})
        assert result.flags() == []

        with pytest.raises(VeloxChemError, match="expected_roots has no entry for the state.s. .'S2'."):
            StateTracker().assign(overlap, self.STATES, expected_roots={'S0': 0, 'S1': 2})

    def test_one_root_per_state(self):
        """
        The largest element of each row would give both states the root 0.
        The assignment is one to one and maximises the sum of the squares:
        0.6^2 + 0.9^2 = 1.17 against 0.8^2 + 0.1^2 = 0.65.
        """

        result = StateTracker().assign([[0.8, 0.6], [0.9, 0.1]], ('S0', 'S1'))

        assert result.roots() == {'S0': 1, 'S1': 0}
        assert result.total == pytest.approx(1.17)
        assert result.assignments['S0'].runner_up == 0.8 and result.assignments['S0'].runner_up_root == 0

    def test_random_permutations_and_phases(self):

        rng = np.random.default_rng(11)
        for _ in range(25):
            n = int(rng.integers(2, 7))
            permutation = rng.permutation(n)
            phases = rng.choice([-1.0, 1.0], size=n)
            overlap = rng.normal(scale=0.03, size=(n, n))
            for state, root in enumerate(permutation):
                overlap[state, root] = phases[state] * rng.uniform(0.85, 1.0)
            states = [f'S{k}' for k in range(n)]

            result = StateTracker().assign(overlap, states)

            assert [result.roots()[state] for state in states] == list(permutation)
            assert [result.signs()[state] for state in states] == list(phases)
            flipped = [f'{state}: root_flip' for k, state in enumerate(states) if permutation[k] != k]
            assert result.flags() == flipped

    def test_near_degenerate_pair(self):
        """
        Two roots that share two states: rotated by 40 degrees, the margin
        cos^2 - sin^2 = cos(80 deg) = 0.174 separates the pair from S0
        (margin 1). The numbers are always reported; the flag needs the
        user's limit.
        """

        overlap = rotation_of_two(40.0)
        margin = np.cos(np.radians(80.0))

        result = StateTracker().assign(overlap, self.STATES)
        assert result.roots() == {'S0': 0, 'S1': 1, 'S2': 2} and result.flags() == []
        for state in ('S1', 'S2'):
            assignment = result.assignments[state]
            assert assignment.overlap**2 - assignment.runner_up**2 == pytest.approx(margin)
            assert assignment.captured_norm == pytest.approx(1.0)
        assert result.signs()['S1'] == 1.0 and result.assignments['S1'].runner_up_root == 2

        assert StateTracker(min_margin=0.3).assign(overlap, self.STATES).flags() == ['S1: ambiguous',
                                                                                    'S2: ambiguous']
        assert StateTracker(min_margin=0.1).assign(overlap, self.STATES).flags() == []

        # past 45 degrees the roots are the other way round: a flip, which needs no limit
        result = StateTracker().assign(rotation_of_two(50.0), self.STATES)
        assert result.roots() == {'S0': 0, 'S1': 2, 'S2': 1}
        assert result.signs() == {'S0': 1.0, 'S1': 1.0, 'S2': -1.0}
        assert result.flags() == ['S1: root_flip', 'S2: root_flip']

    def test_missing_state(self):
        """Fewer roots than states: the state that is left over gets no root."""

        overlap = np.array([[0.99, 0.02],
                            [0.01, -0.98],
                            [0.05, 0.02]])
        result = StateTracker().assign(overlap, self.STATES)

        assert result.roots() == {'S0': 0, 'S1': 1, 'S2': None}
        assert result.flags() == ['S2: missing']
        missing = result.assignments['S2']
        assert missing.overlap is None and missing.abs_overlap is None and missing.sign == 1.0
        assert missing.runner_up == 0.05 and missing.runner_up_root == 0
        assert missing.captured_norm == pytest.approx(0.05**2 + 0.02**2)

        # no roots at all
        result = StateTracker().assign(np.zeros((3, 0)), self.STATES)
        assert result.roots() == {'S0': None, 'S1': None, 'S2': None}
        assert result.flags() == ['S0: missing', 'S1: missing', 'S2: missing']

    def test_state_outside_the_solved_roots(self):
        """
        S2 of the reference is none of the three roots (its row is almost
        empty): it still gets the root that is left, and only the user's
        limits tell.
        """

        overlap = np.array([[0.99, 0.02, 0.01],
                            [0.01, 0.98, 0.04],
                            [0.02, 0.03, 0.10]])

        result = StateTracker().assign(overlap, self.STATES)
        assert result.roots() == {'S0': 0, 'S1': 1, 'S2': 2} and result.flags() == []
        assert result.assignments['S2'].captured_norm == pytest.approx(0.02**2 + 0.03**2 + 0.10**2)

        assert StateTracker(min_overlap=0.5).assign(overlap, self.STATES).flags() == ['S2: low_overlap']
        assert StateTracker(min_captured_norm=0.5).assign(overlap, self.STATES).flags() == ['S2: low_norm']
        assert StateTracker(min_overlap=0.5, min_captured_norm=0.5, min_margin=0.5).assign(
            overlap, self.STATES).flags() == ['S2: low_overlap', 'S2: low_norm', 'S2: ambiguous']
        # limits below every value of the matrix raise nothing
        assert StateTracker(min_overlap=0.05, min_captured_norm=0.005).assign(overlap, self.STATES).flags() == []

    def test_changed_reference(self):
        """The open-shell orbitals of the two reference determinants do not match: a flag of the calculation."""

        same = {'open_shell_singular': [0.99, 0.97], 'doubly_occupied_min_singular': 0.98}
        other = {'open_shell_singular': [0.99, 0.31], 'doubly_occupied_min_singular': 0.98}

        tracker = StateTracker(min_open_shell_overlap=0.5)
        assert tracker.assign(np.eye(3), self.STATES, reference_identity=same).flags() == []
        result = tracker.assign(np.eye(3), self.STATES, reference_identity=other)
        assert result.run_flags == ['reference_jump'] and result.flags() == ['reference_jump']
        assert result.is_flagged()

        # without the limit, and without the values, no flag
        assert StateTracker().assign(np.eye(3), self.STATES, reference_identity=other).flags() == []
        assert tracker.assign(np.eye(3), self.STATES).flags() == []

    def test_overlaps_object_and_the_record(self):

        overlaps = StateOverlaps('point_3', ('S0', 'S1'), ('S0', 'S1', 'S2'),
                                 [[0.99, 0.0, 0.01], [0.02, 0.10, -0.97]],
                                 reference_identity={'open_shell_singular': [0.9, 0.2]})
        result = StateTracker(min_open_shell_overlap=0.5).assign(overlaps, None)

        assert result.roots() == {'S0': 0, 'S1': 2}
        assert result.flags() == ['S1: root_flip', 'reference_jump']

        record = QualityRecord()
        result.fill(record, reference_point=overlaps.reference)
        assert record.states == ['S0', 'S1'] and record.roots == {'S0': 0, 'S1': 2}
        assert record.assignment_overlaps == {'S0': 0.99, 'S1': -0.97}
        assert record.runner_up_overlaps == {'S0': 0.01, 'S1': 0.10}
        assert record.captured_norms['S1'] == pytest.approx(0.02**2 + 0.10**2 + 0.97**2)
        assert record.flags == ['S1: root_flip', 'reference_jump'] and record.reference_point == 'point_3'
        assert QualityRecord.from_json(record.to_json()) == record

        with pytest.raises(VeloxChemError, match='the matrix has the shape'):
            StateOverlaps('point_3', ('S0', 'S1'), ('S0', 'S1'), np.eye(3))

    def test_wrong_input_is_refused(self):

        with pytest.raises(VeloxChemError, match='needs one row per state'):
            StateTracker().assign(np.eye(2), self.STATES)
        with pytest.raises(VeloxChemError, match='needs one row per state'):
            StateTracker().assign(np.ones(3), self.STATES)
        with pytest.raises(VeloxChemError, match='is not finite'):
            StateTracker().assign(np.full((3, 3), np.nan), self.STATES)
        for name in ('min_overlap', 'min_captured_norm', 'min_margin', 'min_open_shell_overlap'):
            for wrong in (-0.1, 'high', True):
                with pytest.raises(VeloxChemError, match=f'{name} must be a non-negative number or None'):
                    StateTracker(**{name: wrong})

    def test_no_limit_has_a_default(self):

        tracker = StateTracker()
        assert (tracker.min_overlap, tracker.min_captured_norm, tracker.min_margin,
                tracker.min_open_shell_overlap) == (None, None, None, None)


# ---------------------------------------------------------------------------
# 6. The quality gate
# ---------------------------------------------------------------------------


def good_record():
    """A record of S0 and S1 in which every quantity of the gate is present."""

    record = QualityRecord(['S0', 'S1'])
    # singlets 0.10 and 0.02 Hartree apart, triplets 0.03 Hartree
    record.set_root_energies({'singlet': [-1.00, -0.90, -0.88], 'triplet': [-0.95, -0.92]})
    record.s_squared = {'S0': 0.02, 'S1': 0.08}
    record.stability_eigenvalue = 0.04
    record.converged = {'scf': True, 'response': True, 'z_vector': True}
    record.assignment_overlaps = {'S0': 0.99, 'S1': -0.93}
    record.captured_norms = {'S0': 0.99, 'S1': 0.91}
    record.reference_identity = {'open_shell_singular': [0.98, 0.95]}
    return record


class TestQualityGate:

    def test_no_default_rules(self):

        gate = QualityGate()
        assert gate.rules == {} and not gate.has_rules()
        assert not QualityGate({'min_overlap': None}).has_rules()

        # a gate without rules checks nothing, also on an empty record
        decision = gate.check(QualityRecord(['S0', 'S1']))
        assert decision.passed and bool(decision) and decision.failures == [] and decision.checked == []
        assert decision.message() == ''

    def test_no_rules_no_excited_state_construction(self):

        gate = QualityGate()
        gate.require_rules(ElectronicManifold.ground_state(), 'Owner')
        for states in (['S0', 'S1'], ['S1']):
            with pytest.raises(VeloxChemError, match='Owner: the construction of .* needs quality rules'):
                gate.require_rules(ElectronicManifold(states), 'Owner')
        with pytest.raises(VeloxChemError, match='needs quality rules'):
            gate.require_rules(ElectronicManifold(['S0'], representation='diabatic'), 'Owner')

        QualityGate({'min_overlap': 0.5}).require_rules(ElectronicManifold(['S0', 'S1']), 'Owner')

    def test_wrong_rules_are_refused(self):

        with pytest.raises(VeloxChemError, match="unknown rule.s. .'min_overlaps'."):
            QualityGate({'min_overlaps': 0.5})
        with pytest.raises(VeloxChemError, match='the rules must be a dictionary'):
            QualityGate(['min_overlap'])
        for wrong in ('0.5', True, float('nan'), [0.5]):
            with pytest.raises(VeloxChemError, match='the limit of min_overlap must be a number'):
                QualityGate({'min_overlap': wrong})
        for wrong in ('scf', [], ['scf', 'davidson']):
            with pytest.raises(VeloxChemError, match='require_converged must be a non-empty list'):
                QualityGate({'require_converged': wrong})

    # per rule: a limit that the good record meets, one that it breaks, and the value of the record
    LIMITS = {
        'min_overlap': (0.93, 0.94, 0.93),
        'min_captured_norm': (0.91, 0.92, 0.91),
        'max_s_squared_deviation': (0.08, 0.07, 0.08),
        'min_triplet_gap_12_ev': (0.8, 0.9, 0.03 * hartree_in_ev()),
        'min_stability_eigenvalue': (0.04, 0.05, 0.04),
        'min_open_shell_overlap': (0.95, 0.96, 0.95),
        'min_gap_21_ev': (0.5, 0.6, 0.02 * hartree_in_ev()),
    }

    @pytest.mark.parametrize('rule', list(LIMITS))
    def test_each_rule(self, rule):

        met, broken, value = self.LIMITS[rule]

        decision = QualityGate({rule: met}).check(good_record())
        assert decision.passed and decision.checked == [rule]

        decision = QualityGate({rule: broken}).check(good_record())
        assert not decision.passed and not bool(decision)
        (failed_rule, limit, failed_value, text), = decision.failures
        assert failed_rule == rule and limit == broken
        assert failed_value == pytest.approx(value, rel=1e-12)
        assert text.startswith(rule + ':') and ('below the limit' in text or 'above the limit' in text)
        assert decision.message() == text

    @pytest.mark.parametrize('rule', list(LIMITS))
    def test_a_rule_without_its_quantity_is_broken(self, rule):
        """The user asked for a check that the calculation can not show."""

        decision = QualityGate({rule: self.LIMITS[rule][0]}).check(QualityRecord(['S0', 'S1']))

        (failed_rule, _, value, text), = decision.failures
        assert failed_rule == rule and value is None and 'is not available in the quality record' in text

    def test_a_quantity_must_be_there_for_every_state(self):

        record = good_record()
        del record.assignment_overlaps['S1']
        del record.s_squared['S0']
        decision = QualityGate({'min_overlap': 0.5, 'max_s_squared_deviation': 0.5}).check(record)

        assert [failure[0] for failure in decision.failures] == ['min_overlap', 'max_s_squared_deviation']
        assert all(failure[2] is None for failure in decision.failures)

    def test_spin_of_a_state_label(self):
        """<S^2> is compared with S(S+1) of the label's letter: a triplet with 2.05 deviates by 0.05."""

        record = QualityRecord(['T1'])
        record.s_squared = {'T1': 2.05}
        assert QualityGate({'max_s_squared_deviation': 0.06}).check(record).passed
        assert not QualityGate({'max_s_squared_deviation': 0.04}).check(record).passed

        record = QualityRecord(['X1'])
        record.s_squared = {'X1': 0.0}
        with pytest.raises(VeloxChemError, match='does not know the spin of the state X1'):
            QualityGate({'max_s_squared_deviation': 0.1}).check(record)

    def test_convergence(self):

        record = good_record()
        gate = QualityGate({'require_converged': ['scf', 'response', 'z_vector']})
        assert gate.check(record).passed

        record.converged = {'scf': True, 'response': False, 'z_vector': None}
        decision = gate.check(record)
        assert [failure[3] for failure in decision.failures] == [
            'require_converged: response is not converged', 'require_converged: z_vector is not reported']
        # only the named parts are required
        assert QualityGate({'require_converged': ['scf']}).check(record).passed

    def test_several_rules(self):

        rules = {rule: limits[0] for rule, limits in self.LIMITS.items()}
        rules['require_converged'] = ('scf', 'z_vector')
        # phase 1: the tracker flags a record may not carry (good_record carries none)
        rules['refuse_flags'] = ['root_flip', 'reference_jump']
        gate = QualityGate(rules)

        decision = gate.check(good_record())
        assert decision.passed and decision.checked == list(QualityGate.RULES)

        record = good_record()
        record.assignment_overlaps['S1'] = 0.4
        record.stability_eigenvalue = -0.032
        decision = gate.check(record)
        assert [failure[0] for failure in decision.failures] == ['min_overlap', 'min_stability_eigenvalue']
        assert decision.message().count(';') == 1

        with pytest.raises(VeloxChemError, match='check needs a QualityRecord'):
            gate.check(record.to_dict())


# ---------------------------------------------------------------------------
# 7. The database of a manifold (T-U4)
# ---------------------------------------------------------------------------

MANIFOLD = ElectronicManifold(['S0', 'S1'], method_label='reference potentials')

# the arrays of a datapoint that are stored
DATAPOINT_ARRAYS = ('energy', 'internal_gradient', 'internal_hessian', 'gradient', 'hessian',
                    'internal_coordinates_values', 'cartesian_coordinates', 'confidence_radius', 'eq_bond_lengths')


def two_state_database(name='ethanol-production'):
    """
    The datapoints of two states at the geometries of one database.

    :return:
        (driver, {state: datapoints}, new_datapoint): the driver of the
        database, the payload of each state, and the function that makes an
        empty datapoint with the settings of the database.
    """

    _, x0, _, datapoints, driver = DATABASES[name]()
    upper, _ = second_state(name, driver, datapoints, x0)
    z_matrix = z_matrix_of(name)
    settings = {key: getattr(driver, key) for key in
                ('interpolation_type', 'weightfunction_type', 'exponent_p', 'exponent_q', 'use_inverse_bond_length',
                 'use_eq_bond_length', 'use_tc_weights')}

    def new_datapoint():
        datapoint = InterpolationDatapoint(z_matrix, ostream=silent())
        datapoint.update_settings(settings)
        return datapoint

    return driver, {'S0': datapoints, 'S1': upper}, new_datapoint


def same_datapoint(first, second):
    """True if the stored arrays of two datapoints are equal bit for bit, and so are their z-matrices."""

    for name in DATAPOINT_ARRAYS:
        a, b = getattr(first, name), getattr(second, name)
        if (a is None) != (b is None) or (a is not None and not np.array_equal(np.asarray(a), np.asarray(b))):
            return False
    return (first.z_matrix_dict == second.z_matrix_dict and
            {key: list(value) for key, value in first.imp_int_coordinates.items()} ==
            {key: list(value) for key, value in second.imp_int_coordinates.items()})


def file_content(filename):
    """Every dataset and attribute of an HDF5 file, as {path: value}."""

    content = {}

    def visit(name, item):
        for key, value in item.attrs.items():
            content[f'{name}@{key}'] = np.array(value).tolist()
        if isinstance(item, h5py.Dataset):
            content[name] = np.array(item).tolist()
        else:
            content[name] = 'group'

    with h5py.File(filename, 'r') as h5f:
        for key, value in h5f.attrs.items():
            content[f'@{key}'] = np.array(value).tolist()
        h5f.visititems(visit)
    return content


def example_quality(roots=None):

    record = QualityRecord(['S0', 'S1'])
    record.set_root_energies({'singlet': [-1.0, -0.9, -0.8]})
    record.roots = roots or {'S0': 0, 'S1': 1}
    record.assignment_overlaps = {'S0': 0.99, 'S1': -0.95}
    record.converged = {'scf': True, 'response': True, 'z_vector': True}
    return record


class TestManifoldDatabase:

    def test_create(self, tmp_path):

        filename = tmp_path / 'manifold.h5'
        database = ManifoldDatabase(filename, MANIFOLD)
        assert not database.exists()
        database.create()

        assert database.exists() and database.check() == 2
        assert stored_format(filename) == 2 and stored_manifold(filename) == MANIFOLD
        assert database.point_labels() == [] and database.incomplete_points() == [] and database.gauge_pairs() == []
        with h5py.File(filename, 'r') as h5f:
            assert int(h5f.attrs[FORMAT_ATTRIBUTE]) == 2
            assert json.loads(h5f.attrs[MANIFOLD_ATTRIBUTE]) == MANIFOLD.to_dict()
            assert sorted(h5f) == ['gauge', 'points']

        # nothing is overwritten
        before = file_content(filename)
        with pytest.raises(VeloxChemError, match='exists already'):
            database.create()
        assert file_content(filename) == before

    def test_group_argument_of_the_datapoint_writer(self, tmp_path):
        """
        write_hdf5 with a group writes the datasets of the default call, with
        the same names, values and attributes, into the group; read_hdf5
        with the group reads them back. Without a group the file has the
        datasets at its root, as before.
        """

        _, payloads, new_datapoint = two_state_database()
        datapoint = payloads['S0'][0]

        datapoint.write_hdf5(tmp_path / 'root.h5', 'point_1')
        datapoint.write_hdf5(tmp_path / 'group.h5', 'point_1', group='points/point_1/states/S0')

        at_root = file_content(tmp_path / 'root.h5')
        in_group = file_content(tmp_path / 'group.h5')
        prefix = 'points/point_1/states/S0/'
        assert all('/' not in name for name in at_root)
        assert at_root == {name[len(prefix):]: value for name, value in in_group.items()
                           if name.startswith(prefix)}
        assert sorted(name for name in in_group if not name.startswith(prefix)) == [
            'points', 'points/point_1', 'points/point_1/states', 'points/point_1/states/S0']

        from_root, from_group = new_datapoint(), new_datapoint()
        from_root.read_hdf5(tmp_path / 'root.h5', 'point_1')
        from_group.read_hdf5(tmp_path / 'group.h5', 'point_1', group=prefix.rstrip('/'))
        assert same_datapoint(from_root, datapoint) and same_datapoint(from_group, datapoint)

        # a second write of the label into the group is refused, as at the root
        with pytest.raises(VeloxChemError, match='already exists'):
            datapoint.write_hdf5(tmp_path / 'group.h5', 'point_1', group='points/point_1/states/S0')
        with pytest.raises(VeloxChemError, match='has no group points/point_2'):
            new_datapoint().read_hdf5(tmp_path / 'group.h5', 'point_1', group='points/point_2')
        for wrong in ('', '/', 3):
            with pytest.raises(VeloxChemError, match='group must be None or the name of an HDF5 group'):
                datapoint.write_hdf5(tmp_path / 'group.h5', 'point_9', group=wrong)

    def test_failed_datapoint_write_leaves_no_group(self, tmp_path):

        _, payloads, new_datapoint = two_state_database()
        datapoint = payloads['S0'][0]
        filename = tmp_path / 'group.h5'
        datapoint.write_hdf5(filename, 'point_1', group='a/b')
        before = file_content(filename)

        original = datapoint._write_optional_array

        def fails_at_the_hessian(h5f, name, value):
            if name.endswith('_cartesian_hessian'):
                raise OSError('disk full')
            return original(h5f, name, value)

        datapoint._write_optional_array = fails_at_the_hessian
        with pytest.raises(OSError, match='disk full'):
            datapoint.write_hdf5(filename, 'point_2', group='a/c')
        with pytest.raises(OSError, match='disk full'):
            datapoint.write_hdf5(filename, 'point_2', group='a/b')

        # neither the new group nor a dataset in the existing group is left
        assert file_content(filename) == before

    def test_round_trip(self, tmp_path):
        """
        Manifold points with both states, quality record, coupling and
        states file, and a state point of S1 alone: everything that was
        written is read back bit for bit, in the order of insertion.
        """

        _, payloads, new_datapoint = two_state_database()
        natoms = payloads['S0'][0].cartesian_coordinates.shape[0]
        rng = np.random.default_rng(3)
        states_file = tmp_path / 'point.states'
        states_file.write_bytes(b'CUSPSTA1 stand-in content')

        database = ManifoldDatabase(tmp_path / 'manifold.h5', MANIFOLD)
        database.create()

        coupling = {'h': rng.normal(size=(natoms, 3)), 'tau': rng.normal(size=(natoms, 3)), 'gap': 0.1,
                    'sign_reference': 'point_10'}
        # labels whose order by name (point_10 before point_2) is not the order of insertion
        database.write_point('point_10', {'S1': payloads['S1'][0], 'S0': payloads['S0'][0]}, 'manifold',
                             quality=example_quality(), states_file=states_file,
                             couplings={('S0', 'S1'): coupling})
        database.write_point('point_2', {'S0': payloads['S0'][1], 'S1': payloads['S1'][1]}, 'manifold',
                             quality=example_quality({'S0': 0, 'S1': 2}), root_of_state={'S0': 0, 'S1': 1},
                             couplings={('S0', 'S1'): {'h': coupling['h']}})
        database.write_point('point_3', {'S1': payloads['S1'][2]}, 'state')

        assert database.point_labels() == ['point_10', 'point_2', 'point_3']
        assert database.incomplete_points() == []

        point = database.read_point('point_10', new_datapoint)
        assert point.label == 'point_10' and point.point_type == 'manifold' and point.states == ('S0', 'S1')
        assert same_datapoint(point.datapoints['S0'], payloads['S0'][0])
        assert same_datapoint(point.datapoints['S1'], payloads['S1'][0])
        assert point.quality == example_quality() and point.root_of_state == {'S0': 0, 'S1': 1}
        assert point.states_file == str(states_file)
        assert point.states_file_sha256 == hashlib.sha256(b'CUSPSTA1 stand-in content').hexdigest()
        stored = point.couplings[('S0', 'S1')]
        assert np.array_equal(stored['h'], coupling['h']) and np.array_equal(stored['tau'], coupling['tau'])
        assert stored['gap'] == 0.1 and stored['sign_reference'] == 'point_10'

        point = database.read_point('point_2', new_datapoint)
        # root_of_state as given, not the roots of the quality record
        assert point.root_of_state == {'S0': 0, 'S1': 1} and point.quality.roots == {'S0': 0, 'S1': 2}
        assert point.states_file is None and point.states_file_sha256 is None
        assert point.couplings[('S0', 'S1')]['tau'] is None and point.couplings[('S0', 'S1')]['gap'] is None
        assert point.couplings[('S0', 'S1')]['sign_reference'] is None

        point = database.read_point('point_3', new_datapoint)
        assert point.point_type == 'state' and point.states == ('S1',)
        assert same_datapoint(point.datapoints['S1'], payloads['S1'][2])
        assert point.quality is None and point.root_of_state == {} and point.couplings == {}

    @pytest.mark.parametrize('name', ['ethanol-production', 'ethanol-rows', 'water-native'])
    def test_stored_states_interpolate_as_the_originals(self, tmp_path, name):
        """The terms of the Shepard sum from the payloads read back are bitwise those of the payloads written."""

        driver, payloads, new_datapoint = two_state_database(name)
        manifold = ElectronicManifold(['S0', 'S1'])
        database = ManifoldDatabase(tmp_path / 'manifold.h5', manifold)
        database.create()
        for k in range(len(payloads['S0'])):
            database.write_point(f'point_{k + 1}', {state: payloads[state][k] for state in manifold.states},
                                 'manifold')

        points = [database.read_point(label, new_datapoint) for label in database.point_labels()]
        read_back = {state: [point.datapoints[state] for point in points] for state in manifold.states}
        for state in manifold.states:
            for original, stored in zip(payloads[state], read_back[state]):
                assert same_datapoint(original, stored)
                # what the reader does not store is taken from the database's settings
                stored.inv_sqrt_masses = original.inv_sqrt_masses

        # a geometry near the first datapoint
        x0 = np.array(payloads['S0'][0].cartesian_coordinates) + 0.05
        molecule = Molecule(ethanol().get_labels() if 'ethanol' in name else ['O', 'H', 'H'], x0, 'bohr')

        written = driver.compute_terms(molecule, [driver.qm_data_points, payloads['S1']])
        stored_driver = driver_like(name, driver, read_back['S0'])
        stored = stored_driver.compute_terms(molecule, [read_back['S0'], read_back['S1']])

        assert np.array_equal(written.energies, stored.energies)
        assert np.array_equal(written.energy_gradients, stored.energy_gradients)
        assert np.array_equal(written.weights, stored.weights)

    def test_wrong_points_are_refused_and_change_nothing(self, tmp_path):

        _, payloads, new_datapoint = two_state_database()
        database = ManifoldDatabase(tmp_path / 'manifold.h5', MANIFOLD)
        database.create()
        both = {'S0': payloads['S0'][0], 'S1': payloads['S1'][0]}
        database.write_point('point_1', both, 'manifold')
        before = file_content(database.datafile)
        natoms = payloads['S0'][0].cartesian_coordinates.shape[0]
        h = np.zeros((natoms, 3))

        cases = [
            (dict(label='point_1', datapoints=both, point_type='manifold'), 'the point point_1 exists already'),
            (dict(label='point 2', datapoints=both, point_type='manifold'), 'is not a point label'),
            (dict(label='point-2', datapoints=both, point_type='manifold'), 'is not a point label'),
            (dict(label='point_2', datapoints=both, point_type='diabatic'), 'point_type must be one of'),
            (dict(label='point_2', datapoints={}, point_type='state'), 'must be a non-empty'),
            (dict(label='point_2', datapoints={'S2': payloads['S1'][0]}, point_type='state'),
             "state.s. .'S2'. are not in the manifold"),
            (dict(label='point_2', datapoints={'S0': payloads['S0'][0]}, point_type='manifold'),
             "a manifold point needs every state; .'S1'. missing"),
            # the states of one point at two geometries
            (dict(label='point_2', datapoints={'S0': payloads['S0'][0], 'S1': payloads['S1'][1]},
                  point_type='manifold'), 'are not at the same geometry'),
            (dict(label='point_2', datapoints=both, point_type='manifold', quality={'roots': {}}),
             'quality must be a QualityRecord or None'),
            (dict(label='point_2', datapoints=both, point_type='manifold', root_of_state={'S2': 2}),
             "root_of_state has the unknown state.s. .'S2'."),
            (dict(label='point_2', datapoints=both, point_type='manifold', states_file=tmp_path / 'missing.states'),
             'the states file .* does not exist'),
            (dict(label='point_2', datapoints=both, point_type='manifold', couplings={('S0', 'S1'): {'tau': h}}),
             'the coupling S0-S1 needs the coupling vector h'),
            (dict(label='point_2', datapoints=both, point_type='manifold', couplings={('S1', 'S0'): {'h': h}}),
             "give the coupling S0-S1 as the pair .'S0', 'S1'."),
            (dict(label='point_2', datapoints=both, point_type='manifold', couplings={('S0', 'S2'): {'h': h}}),
             'is not a pair of stored states'),
            (dict(label='point_2', datapoints=both, point_type='manifold',
                  couplings={('S0', 'S1'): {'h': np.zeros(3 * natoms)}}), 'h of the coupling S0-S1 has the shape'),
            (dict(label='point_2', datapoints=both, point_type='manifold',
                  couplings={('S0', 'S1'): {'h': h, 'nac': h}}), "unknown entries .'nac'. in the coupling S0-S1"),
        ]
        for arguments, message in cases:
            with pytest.raises(VeloxChemError, match=message):
                database.write_point(**arguments)
            assert file_content(database.datafile) == before, message

        # a state point may not carry a coupling to a state it does not hold
        with pytest.raises(VeloxChemError, match='is not a pair of stored states'):
            database.write_point('point_2', {'S1': payloads['S1'][0]}, 'state', couplings={('S0', 'S1'): {'h': h}})
        assert file_content(database.datafile) == before

    def test_failed_write_removes_the_point(self, tmp_path):
        """The datapoint of S1 can not be written (no energy): the S0 that was written before it is removed again."""

        _, payloads, new_datapoint = two_state_database()
        database = ManifoldDatabase(tmp_path / 'manifold.h5', MANIFOLD)
        database.create()
        database.write_point('point_1', {'S0': payloads['S0'][0], 'S1': payloads['S1'][0]}, 'manifold')
        before = file_content(database.datafile)

        broken = payloads['S1'][1]
        broken.energy = None
        with pytest.raises(VeloxChemError, match='No energy is defined'):
            database.write_point('point_2', {'S0': payloads['S0'][1], 'S1': broken}, 'manifold')

        assert file_content(database.datafile) == before
        assert database.point_labels() == ['point_1'] and database.incomplete_points() == []

    def test_interrupted_write(self, tmp_path):
        """A point without the attribute 'complete' (its writing was killed) is not a point of the database."""

        _, payloads, new_datapoint = two_state_database()
        database = ManifoldDatabase(tmp_path / 'manifold.h5', MANIFOLD)
        database.create()
        for k in (0, 1):
            database.write_point(f'point_{k + 1}', {'S0': payloads['S0'][k], 'S1': payloads['S1'][k]}, 'manifold')
        database.write_gauge('point_1', 'point_2', np.eye(2), np.eye(2))
        with h5py.File(database.datafile, 'a') as h5f:
            del h5f['points/point_2'].attrs['complete']

        assert database.point_labels() == ['point_1'] and database.incomplete_points() == ['point_2']
        with pytest.raises(VeloxChemError, match='the point point_2 of .* is incomplete'):
            database.read_point('point_2', new_datapoint)

        # removed together with the gauge entries that name it
        database.remove_point('point_2')
        assert database.incomplete_points() == [] and database.gauge_pairs() == []
        with pytest.raises(VeloxChemError, match='the point point_2 is not in'):
            database.remove_point('point_2')
        with pytest.raises(VeloxChemError, match='the point point_2 is not in'):
            database.read_point('point_2', new_datapoint)
        # the label is free again
        database.write_point('point_2', {'S0': payloads['S0'][1], 'S1': payloads['S1'][1]}, 'manifold')
        assert database.point_labels() == ['point_1', 'point_2']

    def test_geometries_are_checked_on_read(self, tmp_path):

        _, payloads, new_datapoint = two_state_database()
        database = ManifoldDatabase(tmp_path / 'manifold.h5', MANIFOLD)
        database.create()
        database.write_point('point_1', {'S0': payloads['S0'][0], 'S1': payloads['S1'][0]}, 'manifold')

        with h5py.File(database.datafile, 'a') as h5f:
            group = h5f['points/point_1/states/S1']
            name, = [key for key in group if key.endswith('_cartesian_coordinates')]
            group[name][0, 0] += 1.0e-12

        with pytest.raises(VeloxChemError, match='are stored at different geometries'):
            database.read_point('point_1', new_datapoint)

    def test_gauge(self, tmp_path):

        _, payloads, _ = two_state_database()
        database = ManifoldDatabase(tmp_path / 'manifold.h5', MANIFOLD)
        database.create()
        for k in (0, 1, 2):
            database.write_point(f'point_{k + 1}', {'S0': payloads['S0'][k], 'S1': payloads['S1'][k]}, 'manifold')

        angle = 0.3
        transformation = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
        overlap = 0.97 * transformation + np.array([[0.0, 0.01], [0.0, 0.0]])
        alignment = {'mode': 'fit', 'rms': 0.02}
        database.write_gauge('point_3', 'point_1', transformation, overlap, alignment)
        database.write_gauge('point_1', 'point_2', np.eye(2), np.eye(2))

        assert database.gauge_pairs() == [('point_3', 'point_1'), ('point_1', 'point_2')]
        entry = database.read_gauge('point_3', 'point_1')
        assert np.array_equal(entry['U'], transformation) and np.array_equal(entry['overlap'], overlap)
        assert entry['alignment'] == alignment and entry['stored_as'] == ('point_3', 'point_1')
        # the other direction is the transpose
        entry = database.read_gauge('point_1', 'point_3')
        assert np.array_equal(entry['U'], transformation.T) and np.array_equal(entry['overlap'], overlap.T)
        assert entry['stored_as'] == ('point_3', 'point_1')
        assert database.read_gauge('point_1', 'point_2')['alignment'] is None
        assert database.read_gauge('point_2', 'point_3') is None

        before = file_content(database.datafile)
        for arguments, message in [
                (('point_1', 'point_3', np.eye(2), np.eye(2)), 'have a gauge entry already'),
                (('point_3', 'point_1', np.eye(2), np.eye(2)), 'have a gauge entry already'),
                (('point_2', 'point_2', np.eye(2), np.eye(2)), 'needs two points'),
                (('point_2', 'point_4', np.eye(2), np.eye(2)), 'the point point_4 is not in'),
                (('point_2', 'point_3', np.eye(3), np.eye(2)), 'transformation has the shape'),
                (('point_2', 'point_3', np.eye(2), np.eye(3)), 'overlap has the shape')]:
            with pytest.raises(VeloxChemError, match=message):
                database.write_gauge(*arguments)
            assert file_content(database.datafile) == before

    def test_single_state_file_is_the_ground_state_manifold(self, tmp_path):
        """
        A database of today is read as the manifold ('S0',): the labels of
        InterpolationDriver.read_labels, the datapoints of read_hdf5, and no
        change of the file.
        """

        filename = tmp_path / 'ethanol.h5'
        settings = write_ethanol_database(filename, n_points=3)
        before = file_content(filename)

        def new_datapoint():
            datapoint = InterpolationDatapoint(fx.ETHANOL_Z_MATRIX, ostream=silent())
            datapoint.update_settings(settings)
            return datapoint

        driver = InterpolationDriver(fx.ETHANOL_Z_MATRIX)
        driver.update_settings(settings)
        labels, _ = driver.read_labels()

        database = ManifoldDatabase(filename, ElectronicManifold.ground_state())
        assert stored_format(filename) == 1 and stored_manifold(filename) is None and database.check() == 1
        assert database.point_labels(new_datapoint) == labels == ['point_1', 'point_2', 'point_3']
        assert database.incomplete_points() == [] and database.gauge_pairs() == []
        assert database.read_gauge('point_1', 'point_2') is None
        with pytest.raises(VeloxChemError, match='a single-state database needs new_datapoint'):
            database.point_labels()

        for label in labels:
            point = database.read_point(label, new_datapoint)
            direct = new_datapoint()
            direct.read_hdf5(filename, label)
            assert point.point_type == 'state' and point.states == ('S0',) and point.quality is None
            assert same_datapoint(point.datapoints['S0'], direct)

        # read, not written
        _, payloads, _ = two_state_database()
        with pytest.raises(VeloxChemError, match='is a single-state database; it is read, not written'):
            database.write_point('point_4', {'S0': payloads['S0'][0]}, 'state')
        with pytest.raises(VeloxChemError, match='is a single-state database'):
            database.remove_point('point_1')
        with pytest.raises(VeloxChemError, match='is a single-state database'):
            database.write_gauge('point_1', 'point_2', np.eye(1), np.eye(1))
        with pytest.raises(VeloxChemError, match='exists already'):
            database.create()
        assert file_content(filename) == before

        # and it is the ground state only
        for manifold in (ElectronicManifold(['S0', 'S1']), ElectronicManifold(['S1'])):
            with pytest.raises(VeloxChemError, match='is a single-state database .the ground state S0., but the run'):
                ManifoldDatabase(filename, manifold).point_labels(new_datapoint)

    def test_file_must_hold_the_states_of_the_run(self, tmp_path):

        filename = tmp_path / 'manifold.h5'
        ManifoldDatabase(filename, MANIFOLD).create()
        legacy = tmp_path / 'ethanol.h5'
        write_ethanol_database(legacy, n_points=1)

        # a new database
        check_database_manifold(tmp_path / 'new.h5', None, 'Owner')
        check_database_manifold(tmp_path / 'new.h5', MANIFOLD, 'Owner')

        # the same data; the active state belongs to the run
        check_database_manifold(filename, MANIFOLD, 'Owner')
        check_database_manifold(filename, ElectronicManifold(['S0', 'S1'], method_label='reference potentials',
                                                             active_state='S1'), 'Owner')
        # a single-state file: for a class of single-state databases, and as the ground-state manifold (of any
        # method label: the file stores none)
        check_database_manifold(legacy, None, 'Owner')
        check_database_manifold(legacy, ElectronicManifold.ground_state(), 'Owner')
        check_database_manifold(legacy, ElectronicManifold.ground_state('xtb'), 'Owner')

        refused = [
            (filename, None, 'Owner: the database .* is a manifold database .* Owner reads and writes single-state'),
            (filename, ElectronicManifold(['S0', 'S1'], method_label='another method'), 'Owner: the database .* '
             'holds the adiabatic states S0, S1 of reference potentials, but the run is for'),
            (filename, ElectronicManifold(['S0', 'S1']), 'but the run is for'),
            (filename, ElectronicManifold(['S0', 'S1', 'S2'], method_label='reference potentials'),
             'but the run is for'),
            (filename, ElectronicManifold(['S1', 'S0'], method_label='reference potentials'), 'but the run is for'),
            (filename, ElectronicManifold(['S0', 'S1'], method_label='reference potentials',
                                          representation='diabatic'), 'but the run is for'),
            (filename, ElectronicManifold.ground_state('reference potentials'), 'but the run is for'),
            (legacy, ElectronicManifold(['S0', 'S1']), 'is a single-state database .the ground state S0.'),
            (legacy, ElectronicManifold(['S1']), 'is a single-state database .the ground state S0.'),
            (legacy, ElectronicManifold(['S0'], representation='diabatic'), 'is a single-state database'),
            (legacy, 'S0', 'manifold must be an ElectronicManifold or None'),
        ]
        for datafile, manifold, message in refused:
            with pytest.raises(VeloxChemError, match=message):
                check_database_manifold(datafile, manifold, 'Owner')

        # a format this code does not know
        with h5py.File(filename, 'a') as h5f:
            h5f.attrs[FORMAT_ATTRIBUTE] = 3
        with pytest.raises(VeloxChemError, match='has the format 3; this code reads the formats 1 .* and 2'):
            check_database_manifold(filename, MANIFOLD, 'Owner')
        with h5py.File(filename, 'a') as h5f:
            h5f.attrs[FORMAT_ATTRIBUTE] = 2
            del h5f.attrs[MANIFOLD_ATTRIBUTE]
        with pytest.raises(VeloxChemError, match='has the format 2 but no attribute msi_manifold'):
            check_database_manifold(filename, MANIFOLD, 'Owner')

    def test_ground_state_classes_refuse_a_manifold_database(self, tmp_path):
        """
        The generator, the collector, the dynamics and the label reader
        handle single-state databases: a manifold database is refused, before
        any QM. (Before, it would have been read as an empty database.)
        """

        filename = tmp_path / 'manifold.h5'
        _, payloads, _ = two_state_database()
        database = ManifoldDatabase(filename, MANIFOLD)
        database.create()
        database.write_point('point_1', {'S0': payloads['S0'][0], 'S1': payloads['S1'][0]}, 'manifold')
        settings = dict(fx.im_settings('inverse', 2, 2, False), use_mass_weight=True, imforcefield_file=str(filename))
        before = file_content(filename)

        # the label reader
        driver = InterpolationDriver(fx.ETHANOL_Z_MATRIX)
        driver.update_settings(settings)
        with pytest.raises(VeloxChemError, match='InterpolationDriver.read_labels: .* is a manifold database '
                                                 '.the adiabatic states S0, S1 of reference potentials.'):
            driver.read_labels()

        # the collector's scope check (the first step of run_qmmm), with every setting it asks for
        collector = object.__new__(IMDatabasePointCollecter)
        collector.nodes = 1
        collector.roots_to_follow = [0]
        # phase 1: no construction on an excited state
        collector.excited_state_monitor = None
        collector.drivers = {'gs': stub_drivers([])['xtb']}
        collector.use_opt_confidence_radius = [False, 'multi_grad', 0.5]
        collector.baseline = NO_BASELINE
        collector.non_core_symmetry_groups = {'gs': []}
        collector.basis_set_label = {'gs': 'def2-svp'}
        collector.ensemble = 'NVE'
        for name in ('duration', 'desired_datpoint_density', 'unadded_cycles', 'nsteps', 'timestep',
                     'energy_threshold', 'gradient_rmsd_thrsh'):
            setattr(collector, name, 1.0)
        collector.density_around_data_point = {0: 1}
        collector.root_z_matrix = {0: fx.ETHANOL_Z_MATRIX}
        collector.interpolation_settings = {0: settings}
        with pytest.raises(VeloxChemError, match='IMDatabasePointCollecter: the database .* is a manifold '
                                                 'database'):
            collector._check_run_qmmm_scope()
        # with a single-state database the same collector passes
        legacy_settings = write_ethanol_database(tmp_path / 'ethanol.h5', n_points=1)
        collector.interpolation_settings = {0: legacy_settings}
        collector._check_run_qmmm_scope()

        # the generator: refused in compute, with drivers that would raise at their first call
        calls = []
        generator = IMForceFieldGenerator(XtbDriver(ostream=silent()), ostream=silent())
        generator.add_conformal_structures = False

        def stop(*args, **kwargs):
            calls.append('qm')
            raise StopBeforeQm()

        for qm_driver in generator.drivers['gs']:
            qm_driver.compute = stop
        with working_directory(tmp_path):
            with pytest.raises(VeloxChemError, match='is a manifold database'):
                generator.set_up_the_system(ethanol(), imforcefieldfiles={0: str(filename)})
                generator.compute(ethanol())
        assert calls == []

        # the dynamics
        pytest.importorskip('openmm')
        dynamics = OpenMMIMDynamics(ostream=silent())
        dynamics.use_symmetry = False
        with working_directory(tmp_path):
            with pytest.raises(VeloxChemError, match='is a manifold database'):
                dynamics.set_up_the_system(ethanol(), {0: settings})

        assert file_content(filename) == before


# ---------------------------------------------------------------------------
# 8. The states file and the state overlaps of the cusp driver (no cusp run)
# ---------------------------------------------------------------------------

# CH2NH2+, twisted and distorted, without symmetry: a test geometry written by hand, not an optimised structure
METHANIMINIUM_XYZ = """C   0.000   0.000   0.000
N   1.300   0.000   0.000
H  -0.560   0.930   0.050
H  -0.540  -0.940  -0.030
H   1.850   0.700   0.520
H   1.830  -0.640  -0.560"""


def methaniminium(shift=None):
    """
    The methaniminium cation of the tests; shift (natoms, 3) in angstrom is
    added to its coordinates.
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


def mrsf_driver(work_dir=None):
    """
    A cusp MRSF driver of the singlets (three roots), silent.
    """

    driver = CuspMrsfDriver(ostream=silent())
    if work_dir is not None:
        driver.work_dir = str(work_dir)

    return driver


def overlap_report(matrices, used=True, reason=None):
    """
    The 'state_overlaps' section of a cusp report for the singlets, one entry
    per matrix (rows S0, S1, ... of the file, columns the roots of the run).
    """

    entries = []
    for position, matrix in enumerate(matrices):
        matrix = np.array(matrix, dtype=float)
        entry = {'reference': f'states_reference_{position}.cuspsta', 'used': used, 'reason': reason,
                 'reference_method': 'roks bhhlyp', 'reference_energy': -94.6, 'seconds': 1.0e-3,
                 'alignment': None, 'orbitals': None, 'spins': []}
        if used:
            entry['alignment'] = {'mode': 'fit', 'angle': 0.0, 'max': 0.0, 'rms': 0.0, 'aligned_max': 0.0,
                                  'aligned_rms': 0.0, 'rotation': np.eye(3).tolist(), 'orbitals_turned': False}
            entry['orbitals'] = {'open_shell_singular': [0.999, 0.998], 'doubly_occupied_min_singular': 0.997,
                                 'reference_determinant': -0.99}
            entry['spins'] = [{'spin': 'singlet',
                               'reference_labels': [f'S{i}' for i in range(matrix.shape[0])],
                               'labels': [f'S{j}' for j in range(matrix.shape[1])],
                               'overlap': matrix.tolist(),
                               'reference_norms': np.sum(matrix**2, axis=1).tolist(),
                               'norms': np.sum(matrix**2, axis=0).tolist()}]
        entries.append(entry)

    return entries


class TestCuspStates:

    def test_default_driver_writes_no_states_keyword(self, tmp_path):

        driver = mrsf_driver(tmp_path)
        molecule = methaniminium()

        assert driver.states_file is None and driver.states_reference is None
        assert driver.states_alignment == 'fit'
        assert driver._states_settings() == (None, [], None)
        # the key of the result store is the input text alone, as before the states settings existed
        assert driver._states_key() == ''
        assert driver._states_file_kept({})
        assert driver._states_run_lines(tmp_path) == []
        assert list(tmp_path.iterdir()) == []
        assert 'states' not in driver._input_text(molecule, 1).replace('tddft_states  3', '')

        # nothing is read from a report without the sections, and nothing is required of it
        results = {'energy': -1.0}
        driver._collect_states({}, results, tmp_path)
        assert results == {'energy': -1.0}

    def test_states_keywords_and_copies_of_the_references(self, tmp_path):

        run_dir = tmp_path / 'run'
        run_dir.mkdir()
        store = tmp_path / 'a store with blanks'
        store.mkdir()
        first = store / 'point 1.cuspsta'
        second = store / 'point 2.cuspsta'
        first.write_bytes(b'first')
        second.write_bytes(b'second')
        # leftovers of an earlier run are removed
        (run_dir / 'states_next.cuspsta').write_bytes(b'old')
        (run_dir / 'states_reference_7.cuspsta').write_bytes(b'old')

        driver = mrsf_driver(run_dir)
        driver.states_file = store / 'new.cuspsta'
        driver.states_reference = [first, str(second)]
        driver.states_alignment = 'none'

        lines = driver._states_run_lines(run_dir)
        assert lines == ['tddft_states_out  states_next.cuspsta',
                         'tddft_states_reference  states_reference_0.cuspsta states_reference_1.cuspsta',
                         'tddft_states_alignment  none']
        # cusp reads copies in its work directory: its list of files is separated by blanks
        assert (run_dir / 'states_reference_0.cuspsta').read_bytes() == b'first'
        assert (run_dir / 'states_reference_1.cuspsta').read_bytes() == b'second'
        assert not (run_dir / 'states_next.cuspsta').exists()
        assert not (run_dir / 'states_reference_7.cuspsta').exists()

        # one file given as a path, the default alignment; no states file to write
        driver.states_file = None
        driver.states_reference = first
        driver.states_alignment = 'fit'
        assert driver._states_run_lines(run_dir) == ['tddft_states_reference  states_reference_0.cuspsta',
                                                     'tddft_states_alignment  fit']
        assert not (run_dir / 'states_reference_1.cuspsta').exists()

        # only a states file to write: no alignment keyword (cusp refuses it without a reference)
        driver.states_file = store / 'new.cuspsta'
        driver.states_reference = None
        assert driver._states_run_lines(run_dir) == ['tddft_states_out  states_next.cuspsta']

    def test_the_key_of_the_result_store(self, tmp_path):

        reference = tmp_path / 'a.cuspsta'
        reference.write_bytes(b'12345')
        driver = mrsf_driver(tmp_path / 'run')
        molecule = methaniminium()
        plain = driver._input_text(molecule, 0, coordinates=False)

        driver.states_reference = reference
        key = driver._states_key()
        assert str(reference) in key and 'states_alignment fit' in key
        # the settings are not in the input text that is the rest of the key
        assert driver._input_text(molecule, 0, coordinates=False) == plain

        driver.states_alignment = 'none'
        assert driver._states_key() != key
        driver.states_alignment = 'fit'
        assert driver._states_key() == key

        # another content of the same file, of the same size and with the same time of modification: another
        # key (stored overlaps are not reused); the first content again: the first key
        stat = reference.stat()
        reference.write_bytes(b'54321')
        os.utime(reference, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        assert reference.stat().st_mtime_ns == stat.st_mtime_ns and reference.stat().st_size == stat.st_size
        assert driver._states_key() != key
        reference.write_bytes(b'12345')
        assert driver._states_key() == key

        # a states file to write: stored results are enough only while the file is the one they wrote
        driver.states_reference = None
        driver.states_file = tmp_path / 'out.cuspsta'
        assert f'states_file {tmp_path / "out.cuspsta"}' in driver._states_key()
        stored = {'states_file_sha256': hashlib.sha256(b'x').hexdigest()}
        assert not driver._states_file_kept(stored)
        (tmp_path / 'out.cuspsta').write_bytes(b'x')
        assert driver._states_file_kept(stored)
        (tmp_path / 'out.cuspsta').write_bytes(b'y')
        assert not driver._states_file_kept(stored)
        # results that wrote no states file (stored before states_file was set) are never enough
        assert not driver._states_file_kept({})
        driver.states_file = None
        assert driver._states_file_kept({})

    def test_stored_results_and_an_overwritten_states_file(self, tmp_path):

        run_dir = tmp_path / 'run'
        run_dir.mkdir()
        driver = mrsf_driver(run_dir)
        driver.states_file = tmp_path / 'current.cuspsta'
        runs = []

        def run(molecule, derivative):
            # what a cusp run leaves: its states file in the work directory, named in the report
            content = np.array(molecule.get_coordinates_in_bohr()).tobytes()
            (run_dir / 'states_next.cuspsta').write_bytes(content)
            results = {'energy': float(len(runs)), 'derivative': derivative}
            driver._collect_states({'states_file': {'path': 'states_next.cuspsta'}}, results, run_dir)
            runs.append(content)
            return results

        driver._run = run
        here = methaniminium()
        shift = np.zeros((6, 3))
        shift[1, 0] = 0.03
        there = methaniminium(shift)

        first = driver.compute(here, 0)
        assert first['states_file_sha256'] == hashlib.sha256(runs[0]).hexdigest()
        assert driver.compute(here, 0) is first and len(runs) == 1 and driver.n_reused == 1

        # another geometry with the same states_file overwrites the file
        driver.compute(there, 0)
        assert len(runs) == 2 and (tmp_path / 'current.cuspsta').read_bytes() == runs[1] != runs[0]
        # back at the first geometry: its results are stored, but the file holds the states of the other
        # geometry. The run is repeated, and the file holds the states of this geometry again.
        again = driver.compute(here, 0)
        assert len(runs) == 3 and again is not first and driver.n_reused == 1
        assert (tmp_path / 'current.cuspsta').read_bytes() == runs[2] == runs[0]
        assert driver.compute(here, 0) is again and len(runs) == 3 and driver.n_reused == 2
        # and the stored results of the other geometry are not served for the file of this one
        driver.compute(there, 0)
        assert len(runs) == 4

        # one file per geometry: both are served from the stored results
        driver.states_file = tmp_path / 'here.cuspsta'
        at_here = driver.compute(here, 0)
        driver.states_file = tmp_path / 'there.cuspsta'
        at_there = driver.compute(there, 0)
        assert len(runs) == 6
        driver.states_file = tmp_path / 'here.cuspsta'
        assert driver.compute(here, 0) is at_here
        driver.states_file = tmp_path / 'there.cuspsta'
        assert driver.compute(there, 0) is at_there
        assert len(runs) == 6 and driver.n_reused == 4
        assert (tmp_path / 'here.cuspsta').read_bytes() == runs[4]
        assert (tmp_path / 'there.cuspsta').read_bytes() == runs[5]

    def test_settings_are_checked(self, tmp_path):

        reference = tmp_path / 'a.cuspsta'
        reference.write_bytes(b'x')
        molecule = methaniminium()

        # MRSF only: another driver refuses the settings instead of ignoring them
        other = CuspTddftDriver(ostream=silent())
        other.states_file = tmp_path / 'b.cuspsta'
        with pytest.raises(VeloxChemError, match='CuspMrsfDriver only'):
            other.compute(molecule, 0)

        driver = mrsf_driver(tmp_path / 'run')
        driver.states_reference = reference
        for alignment in (None, 'turn', 0):
            driver.states_alignment = alignment
            with pytest.raises(VeloxChemError, match="states_alignment must be the string 'fit' or 'none'"):
                driver._states_settings()
        driver.states_alignment = 'FIT'
        assert driver._states_settings() == (None, [reference.resolve()], 'fit')

        driver.states_reference = [reference, tmp_path / 'missing.cuspsta']
        with pytest.raises(VeloxChemError, match='does not exist'):
            driver.compute(molecule, 0)
        assert driver.n_runs == 0

        driver.states_reference = reference
        driver.states_file = reference
        with pytest.raises(VeloxChemError, match='also one of the files of states_reference'):
            driver._states_settings()

        # the alignment alone asks for nothing
        driver.states_reference = None
        driver.states_file = None
        driver.states_alignment = 'none'
        assert driver._states_key() == ''

    def test_report_is_read_and_the_states_file_moved(self, tmp_path):

        run_dir = tmp_path / 'run'
        run_dir.mkdir()
        references = [tmp_path / 'a.cuspsta', tmp_path / 'b.cuspsta']
        for reference in references:
            reference.write_bytes(reference.name.encode())
        driver = mrsf_driver(run_dir)
        driver.states_reference = references
        driver.states_file = tmp_path / 'store' / 'c.cuspsta'
        driver._states_run_lines(run_dir)
        (run_dir / 'states_next.cuspsta').write_bytes(b'the states of the run')

        swapped = [[0.1, -0.98, 0.02], [0.97, 0.12, -0.03], [0.01, 0.02, 0.99]]
        report = {'states_file': {'path': 'states_next.cuspsta', 'bytes': 21, 'spins': ['singlet'], 'states': 3},
                  'state_overlaps': overlap_report([np.eye(3), swapped])}
        results = {}
        driver._collect_states(report, results, run_dir)

        # the entries belong to the files in the order given, under the paths given (not the copies' names)
        assert [entry['reference'] for entry in results['state_overlaps']] == [str(r) for r in references]
        assert [entry['reference_sha256'] for entry in results['state_overlaps']] == [
            hashlib.sha256(b'a.cuspsta').hexdigest(), hashlib.sha256(b'b.cuspsta').hexdigest()]
        block = results['state_overlaps'][1]['spins']['singlet']
        assert block['reference_labels'] == ['S0', 'S1', 'S2'] and block['labels'] == ['S0', 'S1', 'S2']
        assert isinstance(block['overlap'], np.ndarray) and np.array_equal(block['overlap'], np.array(swapped))
        assert results['state_overlaps'][0]['orbitals']['open_shell_singular'] == [0.999, 0.998]
        # the states file is where the user asked for it, the work directory is clean
        assert results['states_file'] == str(tmp_path / 'store' / 'c.cuspsta')
        assert results['states_file_sha256'] == hashlib.sha256(b'the states of the run').hexdigest()
        assert (tmp_path / 'store' / 'c.cuspsta').read_bytes() == b'the states of the run'
        assert sorted(path.name for path in run_dir.iterdir()) == []

    def test_incomplete_report_is_a_failed_run(self, tmp_path):

        run_dir = tmp_path / 'run'
        run_dir.mkdir()
        reference = tmp_path / 'a.cuspsta'
        reference.write_bytes(b'x')

        driver = mrsf_driver(run_dir)
        driver.states_reference = [reference, reference]
        with pytest.raises(CuspRunFailure, match='no state_overlaps for the 2 file'):
            driver._collect_states({}, {}, run_dir)
        with pytest.raises(CuspRunFailure, match='no state_overlaps for the 2 file'):
            driver._collect_states({'state_overlaps': overlap_report([np.eye(3)])}, {}, run_dir)

        driver.states_reference = None
        driver.states_file = tmp_path / 'c.cuspsta'
        with pytest.raises(CuspRunFailure, match='wrote no states file'):
            driver._collect_states({'states_file': {'path': 'states_next.cuspsta'}}, {}, run_dir)
        (run_dir / 'states_next.cuspsta').write_bytes(b'x')
        with pytest.raises(CuspRunFailure, match='wrote no states file'):
            driver._collect_states({}, {}, run_dir)
        assert not (tmp_path / 'c.cuspsta').exists()

    def test_overlaps_go_to_the_tracker(self, tmp_path):

        swapped = [[0.1, -0.98, 0.02], [0.97, 0.12, -0.03], [0.01, 0.02, 0.99]]
        driver = mrsf_driver(tmp_path)
        entries = overlap_report([np.eye(3), swapped])
        for entry, name in zip(entries, ('a.cuspsta', 'b.cuspsta')):
            entry['reference'] = str(tmp_path / name)
            entry['spins'] = {block['spin']: dict(block, overlap=np.array(block['overlap']))
                              for block in entry['spins']}
        driver._results = {'state_overlaps': entries}

        overlaps = driver.get_state_overlaps(1)
        assert isinstance(overlaps, StateOverlaps)
        assert overlaps.reference == str(tmp_path / 'b.cuspsta')
        assert overlaps.reference_states == ('S0', 'S1', 'S2') and overlaps.roots == ('S0', 'S1', 'S2')
        assert np.array_equal(overlaps.matrix, np.array(swapped))
        assert overlaps.reference_identity['reference_determinant'] == -0.99

        # rows the states of the file, columns the roots of the run: S0 of the file is root 1 of the run, with
        # the opposite sign
        tracking = StateTracker().assign(overlaps, None)
        assert tracking.roots() == {'S0': 1, 'S1': 0, 'S2': 2}
        assert tracking.signs() == {'S0': -1.0, 'S1': 1.0, 'S2': 1.0}
        assert tracking.flags() == ['S0: root_flip', 'S1: root_flip']

        assert StateTracker().assign(driver.get_state_overlaps(), None).flags() == []

        with pytest.raises(VeloxChemError, match='has 2 reference file'):
            driver.get_state_overlaps(2)
        driver.spin = 'triplet'
        with pytest.raises(VeloxChemError, match='has no triplet states'):
            driver.get_state_overlaps(0)

    def test_unused_reference_is_reported_not_assigned(self, tmp_path):

        driver = mrsf_driver(tmp_path)
        reference = tmp_path / 'a.cuspsta'
        reference.write_bytes(b'x')
        driver.states_reference = reference
        results = {}
        report = {'state_overlaps': overlap_report([np.eye(3)], used=False,
                                                   reason='states_reference_0.cuspsta: the basis sets differ')}
        driver._collect_states(report, results, tmp_path)
        driver._results = results

        entry = results['state_overlaps'][0]
        # cusp names the copy in its work directory; the driver puts the user's path in its place
        assert entry['used'] is False and entry['reason'] == f'{reference}: the basis sets differ'
        assert entry['spins'] == {}
        with pytest.raises(VeloxChemError, match='cusp did not use the states of .*a.cuspsta: .*basis sets differ'):
            driver.get_state_overlaps()

        driver._results = {'energy': -1.0}
        with pytest.raises(VeloxChemError, match='the last run has no state overlaps'):
            driver.get_state_overlaps()

    def test_quality_record_of_a_run(self, tmp_path):

        driver = mrsf_driver(tmp_path)
        with pytest.raises(VeloxChemError, match='no run yet'):
            driver.get_quality_record()

        swapped = [[0.1, -0.98, 0.02], [0.97, 0.12, -0.03], [0.01, 0.02, 0.99]]
        entries = overlap_report([swapped])
        entries[0]['reference'] = str(tmp_path / 'a.cuspsta')
        entries[0]['spins'] = {block['spin']: dict(block, overlap=np.array(block['overlap']))
                               for block in entries[0]['spins']}
        driver._results = {
            'energy': -94.50, 'gradient': np.zeros((6, 3)), 'hessian': None,
            # the labels in another order than the roots, two triplets
            'state_energies': {'S2': -94.20, 'S0': -94.50, 'T1': -94.40, 'S1': -94.35, 'T2': -94.30},
            'state_spin_squares': {'S2': 0.02, 'S0': 0.001, 'T1': 2.0, 'S1': 0.004, 'T2': 2.0},
            'scf_start': 'orbitals', 'orbital_displacement': 0.12, 'retries': 1,
            'scf_stability': {'eigenvalues': [0.031, 0.012, 0.2], 'unstable': False},
            'state_overlaps': entries,
        }

        record = driver.get_quality_record()
        assert record.root_energies == {'singlet': [-94.50, -94.35, -94.20], 'triplet': [-94.40, -94.30]}
        assert record.gap_10 == pytest.approx(0.15) and record.gap_21 == pytest.approx(0.15)
        assert record.triplet_gap_12 == pytest.approx(0.10)
        assert record.guess_source == 'orbitals' and record.orbital_displacement == 0.12 and record.retries == 1
        assert record.stability_eigenvalue == 0.012
        assert record.converged == {'scf': True, 'response': True, 'z_vector': True}
        assert record.reference_identity['open_shell_singular'] == [0.999, 0.998]
        assert record.reference_point == str(tmp_path / 'a.cuspsta')
        # without a tracking the record has no assignment: <S^2> of every root under its own label
        assert record.roots == {} and record.flags == []
        assert record.s_squared == {'S0': 0.001, 'S1': 0.004, 'S2': 0.02, 'T1': 2.0, 'T2': 2.0}

        tracking = StateTracker().assign(driver.get_state_overlaps(), None)
        record = driver.get_quality_record(tracking)
        assert record.roots == {'S0': 1, 'S1': 0, 'S2': 2}
        assert record.assignment_overlaps == {'S0': -0.98, 'S1': 0.97, 'S2': 0.99}
        assert record.flags == ['S0: root_flip', 'S1: root_flip']
        # <S^2> of the root assigned to each state: the state S0 is root 1 (the run's S1), S1 is root 0
        assert record.s_squared == {'S0': 0.004, 'S1': 0.001, 'S2': 0.02}
        assert record.reference_point == str(tmp_path / 'a.cuspsta')
        assert QualityRecord.from_json(record.to_json()) == record

        # an energy-only run from cusp's own guess without the analysis and without a reference
        driver._results = {'energy': -94.5, 'gradient': None, 'state_energies': {'S0': -94.5}, 'scf_start': 'guess',
                           'scf_stability': None}
        record = driver.get_quality_record()
        assert record.gap_10 is None and record.stability_eigenvalue is None and record.retries == 0
        assert record.converged == {'scf': True, 'response': True, 'z_vector': None}
        assert record.reference_identity == {} and record.reference_point is None
        assert record.s_squared == {}

    def test_spin_squares_are_read_from_the_report(self, tmp_path):

        driver = mrsf_driver(tmp_path)
        report = {'mrsf': {'reference_energy': -94.6, 'spins': [
            {'spin': 'singlet', 'converged': True, 'states': [
                {'label': 'S0', 'total_energy': -94.5, 'spin_square': 0.001},
                {'label': 'S1', 'total_energy': -94.3, 'spin_square': 0.004},
                # a report without the entry (an older cusp): the state has no <S^2>, the run is good
                {'label': 'S2', 'total_energy': -94.2}]}]}}
        results = driver._extract(report, 0)
        assert results['state_energies'] == {'S0': -94.5, 'S1': -94.3, 'S2': -94.2}
        assert results['state_spin_squares'] == {'S0': 0.001, 'S1': 0.004}
        assert results['energy'] == -94.5

        driver._results = results
        assert driver.get_quality_record().s_squared == {'S0': 0.001, 'S1': 0.004}


def mrsf_report(labels, gradients=None, several=False):
    """
    A cusp MRSF report of the states (labels, singlets 'S..' and triplets
    'T..', energies in label order) with the gradients of some of them:
    gradients {label: (natoms, 3) array}; several: in the list
    'tddft_gradients' of cusp C2 (with 'tddft_gradient' null), else one in
    'tddft_gradient'.
    """

    spins = []
    for spin, letter in (('singlet', 'S'), ('triplet', 'T')):
        states = [{'label': label, 'total_energy': -94.6 + 0.1 * int(label[1:]) + (0.05 if letter == 'T' else 0.0),
                   'spin_square': 0.0 if letter == 'S' else 2.0}
                  for label in labels if label[0] == letter]
        if states:
            spins.append({'spin': spin, 'converged': True, 'states': states})
    report = {'mrsf': {'reference_energy': -94.7, 'spins': spins}}
    energies = {state['label']: state['total_energy'] for spin in spins for state in spin['states']}

    def entry(label, gradient):
        return {'label': label, 'total_energy': energies[label], 'total': np.array(gradient).tolist(),
                'z_vector_converged': True}

    gradients = gradients or {}
    if several:
        report['tddft_gradient'] = None
        report['tddft_gradients'] = [entry(label, gradient) for label, gradient in gradients.items()]
    elif gradients:
        (label, gradient), = gradients.items()
        report['tddft_gradient'] = entry(label, gradient)

    return report


class TestCuspGradientStatesAndSpins:

    def test_default_driver_asks_for_one_gradient_of_one_spin(self, tmp_path):

        driver = mrsf_driver(tmp_path)
        molecule = methaniminium()

        assert driver.gradient_states is None and driver.both_spins is False
        assert driver._gradient_labels(1) is None and driver._gradient_labels(2) is None
        assert driver._stored_results_complete({}, 1) and driver._stored_results_complete({}, 2)
        text = driver._input_text(molecule, 1)
        assert 'tddft_spin    singlet' in text and 'tddft_gradient  S0\n' in text and 'tddft_states  3' in text
        # a report of one gradient gives no 'state_gradients'
        results = driver._extract(mrsf_report(['S0', 'S1', 'S2'], {'S0': np.zeros((6, 3))}), 1)
        assert 'state_gradients' not in results

    def test_gradient_states_and_both_spins_in_the_input(self, tmp_path):

        driver = mrsf_driver(tmp_path)
        molecule = methaniminium()
        driver.state = 1
        driver.gradient_states = [2, 0]

        # a gradient run: every state once, in energy order; an energy: no gradient; a Hessian: the state's only
        assert driver._gradient_labels(1) == ['S0', 'S1', 'S2']
        assert 'tddft_gradient  S0 S1 S2\n' in driver._input_text(molecule, 1)
        assert 'tddft_gradient' not in driver._input_text(molecule, 0)
        hessian = driver._input_text(molecule, 2)
        assert driver._gradient_labels(2) == ['S1']
        assert 'tddft_gradient  S1\n' in hessian and 'tddft_hessian   analytic' in hessian

        # the target state alone: one gradient, as without the setting (the results still get 'state_gradients')
        driver.gradient_states = [1]
        assert driver._gradient_labels(1) == ['S1'] and 'tddft_gradient  S1\n' in driver._input_text(molecule, 1)
        # one index, and one beyond nstates: the roots solved reach it
        driver.gradient_states = 4
        assert driver._gradient_labels(1) == ['S1', 'S4'] and 'tddft_states  5' in driver._input_text(molecule, 1)

        driver.spin = 'triplet'
        driver.state = 0
        driver.gradient_states = [1]
        text = driver._input_text(molecule, 1)
        assert 'tddft_spin    triplet' in text and 'tddft_gradient  T1 T2\n' in text

        driver.both_spins = True
        assert 'tddft_spin    both' in driver._input_text(molecule, 1)

        for wrong in ([-1], ['S1'], [1.0]):
            driver.gradient_states = wrong
            with pytest.raises(VeloxChemError, match='gradient_states must be state indices'):
                driver._input_text(molecule, 1)

    def test_report_of_several_gradients_is_read(self, tmp_path):

        driver = mrsf_driver(tmp_path)
        driver.state = 1
        driver.gradient_states = [0, 2]
        gradients = {label: np.full((6, 3), float(k + 1)) for k, label in enumerate(('S0', 'S1', 'S2'))}

        results = driver._extract(mrsf_report(['S0', 'S1', 'S2'], gradients, several=True), 1)
        # the target state's energy and gradient as before, and every gradient by its label
        assert results['energy'] == pytest.approx(-94.5)
        assert np.array_equal(np.array(results['gradient']), gradients['S1'])
        assert sorted(results['state_gradients']) == ['S0', 'S1', 'S2']
        for label in ('S0', 'S2'):
            assert np.array_equal(np.array(results['state_gradients'][label]), gradients[label])

        # the list in another order: read by label
        report = mrsf_report(['S0', 'S1', 'S2'], {k: gradients[k] for k in ('S2', 'S0', 'S1')}, several=True)
        assert np.array_equal(np.array(driver._extract(report, 1)['state_gradients']['S2']), gradients['S2'])

        # a missing state or a Z-vector that did not converge: a failed run (repeated from cusp's own guess)
        report = mrsf_report(['S0', 'S1', 'S2'], {k: gradients[k] for k in ('S0', 'S1')}, several=True)
        with pytest.raises(CuspRunFailure, match='no gradient of S2'):
            driver._extract(report, 1)
        report = mrsf_report(['S0', 'S1', 'S2'], gradients, several=True)
        report['tddft_gradients'][0]['z_vector_converged'] = False
        with pytest.raises(CuspRunFailure, match='the Z-vector of S0 did not converge'):
            driver._extract(report, 1)
        # a cusp without the list (one gradient in 'tddft_gradient'): a failed run
        with pytest.raises(CuspRunFailure, match="no section 'tddft_gradients'"):
            driver._extract(mrsf_report(['S0', 'S1', 'S2'], {'S1': gradients['S1']}), 1)

        # a Hessian run: the target state's gradient only
        report = mrsf_report(['S0', 'S1', 'S2'], {'S1': gradients['S1']})
        report['tddft_hessian'] = {'total': np.zeros((18, 18)).tolist()}
        results = driver._extract(report, 2)
        assert sorted(results['state_gradients']) == ['S1']

    def test_both_spins_fill_the_triplet_gap(self, tmp_path):

        driver = mrsf_driver(tmp_path)
        driver.both_spins = True
        driver._results = driver._extract(mrsf_report(['S0', 'S1', 'S2', 'T1', 'T2', 'T3']), 0)
        record = driver.get_quality_record()
        assert record.triplet_gap_12 == pytest.approx(0.1)
        assert record.gap_10 == pytest.approx(0.1)
        assert len(record.root_energies['triplet']) == 3
        assert record.s_squared['T1'] == 2.0
        # a singlet run leaves it empty, as before
        driver._results = driver._extract(mrsf_report(['S0', 'S1', 'S2']), 0)
        assert driver.get_quality_record().triplet_gap_12 is None

    def test_stored_results_and_gradient_states(self, tmp_path):

        driver = mrsf_driver(tmp_path / 'run')
        driver.state = 1
        runs = []

        def run(molecule, derivative):
            # what the driver's run gives: the gradients of the labels its input asked for
            results = {'energy': -94.5, 'derivative': derivative, 'gradient': np.zeros((6, 3))}
            labels = driver._gradient_labels(derivative)
            if labels is not None:
                results['state_gradients'] = {label: np.zeros((6, 3)) for label in labels}
            runs.append((derivative, labels))
            return results

        driver._run = run
        here = methaniminium()

        driver.compute(here, 1)
        assert runs == [(1, None)]
        # the same input with gradient_states: the stored gradient run lacks S0 and S2, it is repeated
        driver.gradient_states = [0, 2]
        several = driver.compute(here, 1)
        assert runs[-1] == (1, ['S0', 'S1', 'S2']) and len(runs) == 2
        assert driver.compute(here, 1) is several and driver.compute(here, 0) is several and len(runs) == 2
        # a Hessian run holds the target state's gradient only: enough for a Hessian request, not for a gradient
        # request with gradient_states
        hessian = driver.compute(here, 2)
        assert runs[-1] == (2, ['S1']) and driver.compute(here, 2) is hessian and len(runs) == 3
        driver.compute(here, 1)
        assert runs[-1] == (1, ['S0', 'S1', 'S2']) and len(runs) == 4
        # without gradient_states every stored gradient run serves
        driver.gradient_states = None
        driver.compute(here, 1)
        assert len(runs) == 4


# ---------------------------------------------------------------------------
# 9. The same with the cusp program
# ---------------------------------------------------------------------------


def cusp_with_states():
    """
    Returns the path of a cusp program that knows the states keywords (the
    environment variable CUSP, else 'cusp' on the PATH), or None.
    """

    program = os.environ.get('CUSP') or shutil.which('cusp')
    if program is None or not Path(program).is_file():
        return None
    with open(program, 'rb') as handle:
        if b'tddft_states_out' not in handle.read():
            return None

    return program


def turned(molecule, seed=3):
    """
    The molecule turned by a rotation about a general axis and moved.
    """

    rng = np.random.default_rng(seed)
    rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(rotation) < 0.0:
        rotation[:, 0] *= -1.0
    coordinates = molecule.get_coordinates_in_angstrom() @ rotation.T + np.array([0.7, -1.1, 0.4])
    lines = [f'{label} {xyz[0]:.12f} {xyz[1]:.12f} {xyz[2]:.12f}'
             for label, xyz in zip(molecule.get_labels(), coordinates)]
    other = Molecule.read_str('\n'.join(lines))
    other.set_charge(molecule.get_charge())

    return other


@pytest.mark.skipif(cusp_with_states() is None,
                    reason='no cusp program with tddft_states_out (environment variable CUSP or PATH)')
class TestCuspStatesRuns:

    @staticmethod
    def driver(work_dir):

        driver = mrsf_driver(work_dir)
        driver.program = cusp_with_states()
        driver.threads = 4
        # several cusp processes of other tests may run beside this one
        driver.environment = {'OMP_PROC_BIND': 'false'}

        return driver

    def test_states_file_overlaps_and_tracker(self, tmp_path):

        store = tmp_path / 'states'
        molecule = methaniminium()

        # run 1 writes its states
        first = self.driver(tmp_path / 'run_1')
        first.states_file = store / 'point_0.cuspsta'
        results = first.compute(molecule, 1)
        assert results['states_file'] == str(store / 'point_0.cuspsta')
        assert (store / 'point_0.cuspsta').read_bytes()[:8] == b'CUSPSTA1'
        assert 'state_overlaps' not in results
        assert not (tmp_path / 'run_1' / 'states_next.cuspsta').exists()
        # the same request again: served from the stored results, the file is there
        assert first.compute(molecule, 1) is results and first.n_reused == 1 and first.n_runs == 1
        # the file is gone: the run is repeated and writes it again
        (store / 'point_0.cuspsta').unlink()
        again = first.compute(molecule, 1)
        assert first.n_runs == 2 and (store / 'point_0.cuspsta').is_file()
        assert again['energy'] == pytest.approx(results['energy'], abs=1.0e-9)
        point_0_hash = hashlib.sha256((store / 'point_0.cuspsta').read_bytes()).hexdigest()
        assert again['states_file_sha256'] == point_0_hash

        # run 2, another driver at the same geometry: the same states, each up to its sign
        second = self.driver(tmp_path / 'run_2')
        second.states_reference = store / 'point_0.cuspsta'
        same = second.compute(molecule, 0)
        entry = same['state_overlaps'][0]
        assert entry['used'] and entry['reference'] == str(store / 'point_0.cuspsta')
        assert entry['reference_sha256'] == point_0_hash
        overlaps = second.get_state_overlaps()
        assert overlaps.reference_states == ('S0', 'S1', 'S2') and overlaps.roots == ('S0', 'S1', 'S2')
        assert np.max(np.abs(np.abs(overlaps.matrix) - np.eye(3))) < 1.0e-6
        assert abs(abs(overlaps.reference_identity['reference_determinant']) - 1.0) < 1.0e-6
        assert min(overlaps.reference_identity['open_shell_singular']) > 1.0 - 1.0e-6
        assert not list((tmp_path / 'run_2').glob('states_reference_*'))

        # run 3 at a displaced geometry (C-N stretched by 0.03 angstrom), with a gradient and its own states file
        shift = np.zeros((6, 3))
        shift[1, 0] = 0.03
        shift[4:, 0] = 0.03
        moved = methaniminium(shift)
        second.states_file = store / 'point_1.cuspsta'
        displaced = second.compute(moved, 1)
        assert displaced['states_file'] == str(store / 'point_1.cuspsta')
        overlaps = second.get_state_overlaps()
        tracking = StateTracker().assign(overlaps, None)
        # near the reference every state is its own root; the overlaps are below 1 (the orbitals changed)
        assert tracking.roots() == {'S0': 0, 'S1': 1, 'S2': 2}
        assert tracking.flags() == []
        for state in ('S0', 'S1', 'S2'):
            assignment = tracking.assignments[state]
            assert 0.9 < assignment.abs_overlap < 1.0
            assert assignment.runner_up < 0.2
            assert 0.9 < assignment.captured_norm <= 1.0 + 1.0e-10

        record = second.get_quality_record(tracking)
        assert record.states == ['S0', 'S1', 'S2'] and record.roots == {'S0': 0, 'S1': 1, 'S2': 2}
        assert len(record.root_energies['singlet']) == 3
        assert record.gap_10 == pytest.approx(displaced['state_energies']['S1'] - displaced['state_energies']['S0'])
        assert record.guess_source == 'orbitals' and record.converged['z_vector'] is True
        assert record.reference_point == str(store / 'point_0.cuspsta')
        # <S^2> of the three singlets as cusp reports them: singlets (the triplets have 2)
        assert sorted(record.s_squared) == ['S0', 'S1', 'S2']
        assert all(0.0 <= value < 0.5 for value in record.s_squared.values())
        assert record.s_squared == {state: displaced['state_spin_squares'][state] for state in ('S0', 'S1', 'S2')}
        assert QualityRecord.from_json(record.to_json()) == record

        # the two stored files overlap as the run and its reference did: the transposed matrix (rows and
        # columns interchanged), from a run at the first geometry with the second file as reference
        third = self.driver(tmp_path / 'run_3')
        third.states_reference = [store / 'point_1.cuspsta', store / 'point_0.cuspsta']
        back = third.compute(molecule, 0)
        assert [entry['reference'] for entry in back['state_overlaps']] == [str(store / 'point_1.cuspsta'),
                                                                           str(store / 'point_0.cuspsta')]
        reverse = third.get_state_overlaps(0).matrix
        own = third.get_state_overlaps(1).matrix
        # the signs of the states of this run are its own: remove them with its overlap with its own geometry
        signs = np.sign(np.diag(own))
        assert np.max(np.abs(np.abs(own) - np.eye(3))) < 1.0e-6
        assert np.max(np.abs(reverse * signs[None, :] - overlaps.matrix.T)) < 1.0e-6

    def test_turned_molecule_and_alignment(self, tmp_path):

        molecule = methaniminium()
        first = self.driver(tmp_path / 'run_1')
        first.states_file = tmp_path / 'a.cuspsta'
        first.compute(molecule, 0)

        other = turned(molecule)
        fit = self.driver(tmp_path / 'run_2')
        fit.states_reference = tmp_path / 'a.cuspsta'
        results = fit.compute(other, 0)
        alignment = results['state_overlaps'][0]['alignment']
        assert alignment['mode'] == 'fit' and alignment['aligned_max'] < 1.0e-8 and alignment['angle'] > 1.0
        # the same molecule elsewhere in space: the same states (a Kohn-Sham energy changes by ~1e-7 Eh on turning)
        assert np.max(np.abs(np.abs(fit.get_state_overlaps().matrix) - np.eye(3))) < 1.0e-4

        fixed = self.driver(tmp_path / 'run_3')
        fixed.states_reference = tmp_path / 'a.cuspsta'
        fixed.states_alignment = 'none'
        results = fixed.compute(other, 0)
        assert results['state_overlaps'][0]['alignment']['mode'] == 'none'
        # in the fixed frame the turned molecule's states have little to do with the stored ones
        assert np.max(np.abs(fixed.get_state_overlaps().matrix)) < 0.5

    def test_reference_that_does_not_fit(self, tmp_path):

        molecule = methaniminium()
        garbage = tmp_path / 'garbage.cuspsta'
        garbage.write_bytes(b'this is not a states file')

        driver = self.driver(tmp_path / 'run')
        driver.states_reference = garbage
        results = driver.compute(molecule, 0)

        # the run is good, the reference is reported as not used, and nothing is assigned from it
        assert results['energy'] < 0.0
        entry = results['state_overlaps'][0]
        assert entry['used'] is False and entry['spins'] == {}
        # the reason names the file as the user gave it, not the copy in the work directory
        assert str(garbage) in entry['reason'] and 'states_reference_0' not in entry['reason']
        with pytest.raises(VeloxChemError, match='cusp did not use the states of'):
            driver.get_state_overlaps()
        record = driver.get_quality_record()
        assert record.reference_identity == {} and record.reference_point == str(garbage)


def cusp_with_gradient_states():
    """
    Returns the path of a cusp program that computes the gradients of several
    MRSF states in one run (cusp C2; the environment variable CUSP, else
    'cusp' on the PATH), or None.
    """

    program = cusp_with_states()
    if program is None:
        return None
    with open(program, 'rb') as handle:
        if b'MRSF-TDDFT gradients of several states' not in handle.read():
            return None

    return program


@pytest.mark.skipif(cusp_with_gradient_states() is None,
                    reason='no cusp program with several states in tddft_gradient (environment variable CUSP or PATH)')
class TestCuspGradientStatesRuns:

    def test_several_gradients_and_both_spins_in_one_run(self, tmp_path):

        def driver(work_dir, state):
            drv = mrsf_driver(work_dir)
            drv.program = cusp_with_gradient_states()
            drv.threads = 4
            drv.environment = {'OMP_PROC_BIND': 'false'}
            drv.state = state
            return drv

        molecule = methaniminium()
        together = driver(tmp_path / 'together', 1)
        together.gradient_states = [0, 2]
        together.both_spins = True
        results = together.compute(molecule, 1)
        assert together.n_runs == 1
        assert 'tddft_gradient  S0 S1 S2' in (tmp_path / 'together' / 'cusp.inp').read_text()
        assert sorted(results['state_gradients']) == ['S0', 'S1', 'S2']
        assert all(g.shape == (6, 3) for g in results['state_gradients'].values())
        assert np.array_equal(results['gradient'], results['state_gradients']['S1'])
        assert results['energy'] == pytest.approx(results['state_energies']['S1'], abs=1.0e-12)

        # each state's gradient is the one of a run of that state alone (to the Z-vectors' convergence; cusp's
        # own test: 1e-14 Eh/bohr on water)
        for state, label in enumerate(('S0', 'S1', 'S2')):
            alone = driver(tmp_path / f'alone_{label}', state).compute(molecule, 1)
            assert 'state_gradients' not in alone
            assert np.max(np.abs(alone['gradient'] - results['state_gradients'][label])) < 1.0e-7
            assert alone['energy'] == pytest.approx(results['state_energies'][label], abs=1.0e-9)

        # both spins: the triplet roots too, and their gap in the quality record; the target state is a singlet
        assert sorted(results['state_energies']) == ['S0', 'S1', 'S2', 'T1', 'T2', 'T3']
        record = together.get_quality_record()
        assert record.triplet_gap_12 == pytest.approx(results['state_energies']['T2'] -
                                                      results['state_energies']['T1'])
        assert record.triplet_gap_12 > 0.0
        assert all(1.5 < record.s_squared[t] < 2.5 for t in ('T1', 'T2', 'T3'))
        # served from the stored results
        assert together.compute(molecule, 1) is results and together.n_runs == 1
