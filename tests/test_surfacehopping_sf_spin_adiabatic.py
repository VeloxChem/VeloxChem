"""
Tests of the ``spin_adiabatic`` singlet policy of SF-TDDFT surface hopping.

No quantum chemistry is run.  The Serenity calls are replaced by a small model
Hamiltonian, written in a basis of pure singlets and triplets, whose energies,
``<S^2>`` values, state overlaps and gradients are exact and consistent.  The
adapter, the provider, the tracker, the Landau-Zener detector and the dynamics
controller are the production code.
"""

import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from veloxchem import Molecule
from veloxchem.errorhandler import VeloxChemError
from veloxchem.singletladder import (SingletLadderError, SingletLadderOptions,
                                     build_singlet_ladder)
from veloxchem.surfacehoppingbackends import SerenitySFAdapter
from veloxchem.surfacehoppingdynamics import (LandauZenerSurfaceHoppingDynamics,
                                              SurfaceHoppingError)
from veloxchem.surfacehoppingprovider import (BackendStateProvider,
                                              ElectronicStateResult)
from veloxchem.surfacehoppingsettings import (AU_IN_FS, NM_IN_BOHR,
                                              SurfaceHoppingSettings)
from veloxchem.veloxchemlib import (bohr_in_angstrom, hartree_in_ev,
                                    hartree_in_kjpermol)

unit = pytest.importorskip('openmm.unit')

HARTREE_IN_EV = 27.211386245988
TIMESTEP = 0.25
MASSES = np.array([14.0, 14.0])
BOND = 2.5

# ----------------------------------------------------------------------
# model electronic structure
# ----------------------------------------------------------------------


class Model:
    """
    Linear diabats ``e0 + slope x`` with constant couplings.

    :param diabats: list of (e0, slope, <S^2>) in Hartree and bohr.
    :param couplings: dictionary {(i, j): coupling in Hartree}.
    """

    def __init__(self, diabats, couplings):
        self.e0, self.slope, self.s2 = np.array(diabats, dtype=float).T
        self.coupling = np.zeros((self.e0.size, self.e0.size))
        for (i, j), value in couplings.items():
            self.coupling[i, j] = self.coupling[j, i] = value

    def window(self, x):
        energies, vectors = np.linalg.eigh(
            np.diag(self.e0 + self.slope * x) + self.coupling)
        return SimpleNamespace(energies=energies, vectors=vectors,
                               s2=vectors.T**2 @ self.s2,
                               slopes=vectors.T**2 @ self.slope)


# Spectator singlets far above, as in a real SF window.
UPPER = [(0.30, 0.0, 0.0), (0.35, 0.0, 0.0), (0.40, 0.0, 2.0)]


class Controller:
    """Stand-in for Serenity's LRSCF controller."""

    def __init__(self, window):
        self.window = window

    def getExcitationEnergies(self, kind):
        return self.window.energies * HARTREE_IN_EV_NATIVE

    def getCoefficients(self):
        return None

    def getExcitationVectors(self, kind):
        return None


class ModelAdapter(SerenitySFAdapter):
    """The production adapter on top of :class:`Model`."""

    write_native_provenance = None

    def __init__(self, model, policy='spin_adiabatic', **options):
        geometry = SimpleNamespace(gradient=None)
        geometry.getGradients = lambda: geometry.gradient
        geometry.copy = lambda: geometry
        self.model, self.native_geometry = model, geometry
        response = SimpleNamespace(
            nstates=model.e0.size, spinflip=True, conv_thresh=None,
            max_cycles=1, get_spinflip_metadata=self.spin_metadata)
        scf = SimpleNamespace(
            basis='model', dft_functional='model', method='dft',
            scf_mode='unrestricted', max_cycles=1, densfit_j='none',
            grid_accuracy=1, small_grid_accuracy=1, rohf_type='CUHF',
            get_energy=lambda: 0.0, scratch_dir='.', _system_name='model',
            _current_scf_mode='unrestricted',
            _system=SimpleNamespace(getGeometry=lambda: geometry))
        driver = SimpleNamespace(
            rsp_driver=response, serenity_driver=scf, exc_method='tda',
            s2_tolerance=0.5, spin_ambiguity_margin=0.25,
            spin_contamination_threshold=0.3, near_crossing_threshold_ev=0.15)
        template = Molecule(['N', 'N'], np.array([[BOND, 0., 0.], [0., 0., 0.]]),
                            units='au')
        template.set_multiplicity(3)
        super().__init__(template, driver, 2, target_multiplicity=1,
                         manifold_tracking=policy,
                         scf_guess_transport='cold', **options)

    @staticmethod
    def spin_metadata(controller):
        s2 = controller.window.s2
        mult = np.where(s2 < 1.0, 1, 3)
        return {
            'reference_s2': 2.0,
            'state_s2': s2,
            'state_multiplicities': mult,
            's2_deviation': np.abs(s2 - np.where(mult == 1, 0.0, 2.0)),
        }

    def validate_startup(self):
        return {'number_of_states': self.number_of_states}

    def _scf_summary(self):
        return {}

    def _run_gradient_task(self, molecule, selector, log, **kwargs):
        x = float(np.subtract(*molecule.get_coordinates_in_bohr()[:, 0])) - BOND
        window = self.model.window(x)
        slope = window.slopes[int(selector) - 1]
        self.native_geometry.gradient = np.array([[slope, 0., 0.],
                                                  [-slope, 0., 0.]])
        return SimpleNamespace(getLRSCFController=lambda: Controller(window))

    def _transition_density_overlap(self, previous_snapshot, controller,
                                    current_roots=None, return_full=False):
        payload = self._native_payload(previous_snapshot)
        full = np.abs(payload['controller'].window.vectors.T
                      @ controller.window.vectors)
        rows = np.asarray(previous_snapshot.derivative_selectors) - 1
        cols = (np.arange(full.shape[1]) if current_roots is None else
                np.asarray(current_roots))
        selected = full[np.ix_(rows, cols)]
        return (selected, full) if return_full else selected

    def reference_restart_payload(self, snapshot):
        return {
            'source_geometry_fingerprint': snapshot.geometry_fingerprint,
            'derivative_selectors': list(snapshot.derivative_selectors),
        }


def _ev():
    from veloxchem.veloxchemlib import hartree_in_ev
    return hartree_in_ev()


HARTREE_IN_EV_NATIVE = _ev()

# ----------------------------------------------------------------------
# nuclear dynamics stand-in: leapfrog, as OpenMM's VerletIntegrator
# ----------------------------------------------------------------------


class Quantity:
    __array_ufunc__ = None

    def __init__(self, value):
        self.value = value

    def value_in_unit(self, target):
        return self.value


class NuclearDynamics:
    """Two nitrogen atoms moving along x under the installed force."""

    def __init__(self, x, velocity):
        """``x`` in bohr, relative ``velocity`` in bohr per time step."""

        self.ensemble, self.qm_atoms, self.qm_force_index = 'NVE', [0, 1], 0
        self.system = self.context = self.simulation = self
        self.x = np.array([[BOND + x, 0., 0.], [0., 0., 0.]]) / NM_IN_BOHR
        v = 0.5 * velocity / NM_IN_BOHR / (TIMESTEP * 1e-3)
        self.v = np.array([[v, 0., 0.], [-v, 0., 0.]])
        self.force, self.time = np.zeros((2, 3)), 0.0

    def getParticleMass(self, index):
        return Quantity(float(MASSES[index]))

    def getForce(self, index):
        return self

    def setParticleParameters(self, index, atom, force):
        self.force[index] = force

    def updateParametersInContext(self, context):
        pass

    def getState(self, **kwargs):
        return self

    def getPositions(self, asNumpy=False):
        return Quantity(self.x.copy())

    def getVelocities(self, asNumpy=False):
        return Quantity(self.v.copy())

    def getTime(self):
        return Quantity(self.time)

    def getPeriodicBoxVectors(self, asNumpy=False):
        raise RuntimeError('non-periodic')

    def setPositions(self, value):
        self.x = np.array(value.value_in_unit(unit.nanometer))

    def setVelocities(self, value):
        self.v = np.array(
            value.value_in_unit(unit.nanometer / unit.picosecond))

    def setTime(self, value):
        self.time = float(value.value_in_unit(unit.femtosecond))

    def step(self, n):
        for _ in range(n):
            dt = TIMESTEP * 1e-3
            self.v = self.v + dt * self.force / MASSES[:, None]
            self.x = self.x + dt * self.v
            self.time += TIMESTEP


class FixedRandom:
    """Random stream with one constant value."""

    def __init__(self, value):
        self.value = value
        self.bit_generator = SimpleNamespace(state={'draws': 0})

    def random(self):
        self.bit_generator.state = {
            'draws': self.bit_generator.state['draws'] + 1}
        return self.value


def build(model, x, velocity, active=1, random=None, policy='spin_adiabatic',
          ladder=None, **settings):
    """A controller on ``model``; returns (dynamics, adapter)."""

    options = {} if ladder is None else {'singlet_ladder': ladder}
    adapter = ModelAdapter(model, policy, **options)
    values = dict(
        surface_hopping_method='landau_zener',
        electronic_backend='serenity_sf', number_of_states=2,
        initial_active_state=active, allowed_transitions='adjacent',
        electronic_timestep=TIMESTEP, gap_fit_points=3,
        gap_screening_threshold=0.15, state_tracking_method='backend_overlap',
        minimum_tracking_overlap=0.5, maximum_tracking_ambiguity=0.8,
        momentum_rescaling='global_qm', rescaling_atoms='qm',
        remove_translation=True, remove_rotation=False,
        frustrated_hop_policy='reject', random_seed=7,
        checkpoint_interval=0, diagnostics_file='', checkpoint_file='')
    values.update(settings)
    dynamics = LandauZenerSurfaceHoppingDynamics(
        NuclearDynamics(x, velocity), BackendStateProvider(adapter),
        SurfaceHoppingSettings(**values))
    dynamics.ostream.mute()
    if random is not None:
        dynamics.rng = FixedRandom(random)
    return dynamics, adapter


def run(dynamics, n):
    return dynamics.run(n, print_freq=0)


def ladder_of(record):
    return record['spin_metadata']['singlet_ladder']


def has_event(record):
    """A constant gap may have minima within rounding, with P < 1e-300."""

    return (record['landau_zener_probability'] or 0.0) > 1.0e-100


def three_point_probability(a, b, c):
    """Landau-Zener probability of a minimum at the central gap."""

    h = TIMESTEP / AU_IN_FS
    second = a - 2.0 * b + c
    minimum = b - (c - a)**2 / (8.0 * second)
    return np.exp(-0.5 * np.pi * np.sqrt(minimum**3 / (second / h**2)))


# ----------------------------------------------------------------------
# T1: the Ms = 0 triplet descends through S0
# ----------------------------------------------------------------------


def test_t1_triplet_crossing_s0_leaves_the_singlet_ladder_unaffected():
    model = Model([(0.0, 0.0, 0.0), (0.08, 0.0, 0.0), (0.0, -0.01, 2.0)] +
                  UPPER, {})
    dynamics, _ = build(model, x=-1.0, velocity=0.05)
    records = run(dynamics, 40)

    roots = [ladder_of(r)['carrier_roots'] for r in records]
    assert roots[0] == [1, 3] and roots[-1] == [2, 3]
    # The root number changes, the state does not: that is no handover.
    assert all(not r['carrier_switches'] for r in records)
    for r in records:
        ladder = ladder_of(r)
        np.testing.assert_allclose(ladder['carrier_energies'], [0.0, 0.08],
                                   atol=1e-12)
        np.testing.assert_allclose(ladder['carrier_s2'], 0.0, atol=1e-12)
        np.testing.assert_allclose(r['landau_zener_window'][0]['gaps'], 0.08,
                                   atol=1e-12)
        assert not has_event(r)
        assert r['endpoint_active_state'] == 1


# ----------------------------------------------------------------------
# T2: S1/S0 avoided crossing
# ----------------------------------------------------------------------

AVOIDED = Model([(0.0, 0.02, 0.0), (0.0, -0.02, 0.0), (-0.03, 0.0, 2.0)] +
                UPPER, {(0, 1): 1.5e-3})


@pytest.mark.parametrize('random, hopped', [(0.0, True), (1.0, False)])
def test_t2_avoided_crossing_event_and_probability(random, hopped):
    dynamics, _ = build(AVOIDED, x=-0.52, velocity=0.05, random=random)
    path = []
    original = dynamics._push_gap_history

    def push(result):
        path.append((dynamics.current_step, *result.adiabatic_state_energies()))
        original(result)

    dynamics._push_gap_history = push
    records = run(dynamics, 20)
    events = [r for r in records if r['landau_zener_probability'] is not None]

    gaps = {}
    for step, lower, upper in path:
        gaps.setdefault(step, upper - lower)      # the trial endpoint first
    n = events[0]['central_step']
    assert gaps[n] < gaps[n - 1] and gaps[n] < gaps[n + 1]
    assert events[0]['landau_zener_probability'] == pytest.approx(
        three_point_probability(gaps[n - 1], gaps[n], gaps[n + 1]), rel=1e-9)
    assert events[0]['hop_accepted'] is hopped

    if hopped:
        assert records[-1]['endpoint_active_state'] == 0
        assert events[0]['hop_energy_residual'] == pytest.approx(0.0, abs=1e-6)
    else:
        # R2: passing without a hop keeps the rank although the character of
        # the active root is exchanged completely.
        assert len(events) == 1
        assert all(r['endpoint_active_state'] == 1 for r in records)
        assert all(ladder_of(r)['carrier_roots'] == [2, 3] for r in records)
        assert all(np.diff(ladder_of(r)['carrier_energies'])[0] > 0
                   for r in records)


# ----------------------------------------------------------------------
# T3: recorded windows with inverted transported labels
# ----------------------------------------------------------------------


@pytest.fixture(scope='module')
def recorded():
    path = Path(__file__).parent / 'data' / (
        'surfacehopping_sf_label_inversion.json')
    data = json.loads(path.read_text())
    return {k: (np.array(v) if isinstance(v, list) else v)
            for k, v in data.items()}


def select(adapter, data, k, previous_roots):
    """Roots chosen by one policy for recorded window ``k``."""

    controller = SimpleNamespace(
        window=SimpleNamespace(s2=data['state_s2'][k],
                               energies=data['energies'][k]),
        getExcitationEnergies=lambda kind: (data['energies'][k] *
                                            HARTREE_IN_EV_NATIVE))
    previous = SimpleNamespace(derivative_selectors=tuple(previous_roots))
    if adapter.manifold_tracking == 'spin_adiabatic':
        ladder, _ = adapter._select_singlet_ladder(
            controller, data['energies'][k], previous,
            data['window_overlap'][k])
        return [root + 1 for root in ladder.carriers]
    roots, _ = adapter._select_target_roots(
        controller, previous_snapshot=previous,
        window_overlap=data['window_overlap'][k])
    return [int(root) + 1 for root in roots]


def test_t3_label_inversion_gives_energy_ordered_singlets(recorded):
    energies, spins = recorded['energies'], recorded['state_s2']
    labels = recorded['transported_roots']
    inverted = [k for k, (s0, s1) in enumerate(labels)
                if energies[k][s1 - 1] < energies[k][s0 - 1]]
    assert len(inverted) > 30                  # the defect is in the data

    adapter = ModelAdapter(AVOIDED)
    previous, continued = labels[0], []
    for k in range(1, len(energies)):
        roots = select(adapter, recorded, k, previous)
        # The two lowest clean singlets of this recorded stretch.
        expected = (np.flatnonzero(spins[k] < 0.5)[:2] + 1).tolist()
        assert roots == expected
        assert energies[k][roots[0] - 1] < energies[k][roots[1] - 1]
        continued.append(roots)
        previous = roots
    assert continued[-1] == sorted(labels[-1])

    # Starting from the inverted labels of the old policy is repaired at once.
    k = inverted[5]
    assert select(adapter, recorded, k, labels[k - 1]) == sorted(labels[k])


# ----------------------------------------------------------------------
# T4: S0/T mixing
# ----------------------------------------------------------------------

MIXED = Model([(0.0, 0.004, 0.0), (0.06, 0.004, 0.0), (0.0, -0.004, 2.0)] +
              UPPER, {(0, 2): 1.5e-3})


def mixing_series(records):
    ladder = [ladder_of(r) for r in records]
    return (np.array([l['ladder_energies'] for l in ladder]),
            np.array([l['carrier_energies'] for l in ladder]),
            [s for r in records for s in r['carrier_switches']])


def test_t4_mixing_has_one_logged_handover_and_no_event_on_s1():
    dynamics, _ = build(MIXED, x=-2.0, velocity=0.03, active=1)
    records = run(dynamics, 140)
    ladder, carrier, switches = mixing_series(records)

    assert len(switches) == 1
    assert switches[0]['singlet'] == 0
    assert (switches[0]['from_root'], switches[0]['to_root']) == (1, 2)
    assert not any(r['active_carrier_switched'] for r in records)
    # The spin-weighted ladder is continuous, the carrier steps once.
    assert np.max(np.abs(np.diff(ladder, axis=0))) < 2.5e-4
    steps = np.abs(np.diff(carrier[:, 0]))
    assert np.sum(steps > 1.0e-3) == 1
    assert steps.max() == pytest.approx(abs(switches[0]['energy_step']),
                                        abs=2.5e-4)

    # The unguarded carrier gap does have a spurious minimum at the step ...
    gap = carrier[:, 1] - carrier[:, 0]
    n = int(np.argmax(steps))
    spurious = [three_point_probability(*gap[k - 1:k + 2])
                for k in (n, n + 1) if gap[k] < gap[k - 1] and gap[k] < gap[
                    k + 1]]
    assert spurious and max(spurious) > 0.01
    # ... which never reaches the hop logic.
    assert not any(has_event(r) for r in records)


@pytest.mark.parametrize('lz_energy', ['carrier', 'ladder'])
def test_t4_handover_of_the_active_singlet_conserves_the_total_energy(
        lz_energy):
    dynamics, _ = build(MIXED, x=-2.0, velocity=0.03, active=0,
                        ladder={'lz_energy': lz_energy})
    records = run(dynamics, 140)
    switched = [r for r in records if r['active_carrier_switched']]

    assert len(switched) == 1
    r = switched[0]
    step = r['carrier_switch_energy_step']
    assert abs(step) > 1.0e-3
    assert (r['carrier_switch_kinetic_after'] -
            r['carrier_switch_kinetic_before']) == pytest.approx(-step,
                                                                 abs=1e-9)
    assert not any(has_event(r) for r in records)
    total = np.array([r['total_energy'] for r in records])
    # Leapfrog ripple only; without compensation the step would remain.
    assert np.ptp(total) < 0.1 * abs(step)


def test_t4_a_carrier_that_turns_into_a_triplet_in_one_step_is_handed_over():
    # Production trajectory 036, frames 2029 and 2030: the S0 carrier goes
    # from <S^2> = 1.02 to 1.90 in one step and is no longer eligible.
    ev = 1.0 / hartree_in_ev()
    energies = np.array([0.0, 0.02203, 0.61055, 1.40064, 3.03533, 3.15017])
    s2 = np.array([1.9038, 0.1178, 0.0545, 0.0665, 1.2322, 1.1890])
    overlap = np.eye(6)
    overlap[:2, :2] = [[0.8314, 0.5555], [0.5555, 0.8314]]
    ladder = build_singlet_ladder(energies * ev, s2, 2, (0, 2), overlap)

    assert ladder.carriers == (1, 2)
    assert len(ladder.switches) == 1
    switch = ladder.switches[0]
    assert (switch['singlet'], switch['from_root'], switch['to_root']) == (
        0, 0, 1)
    assert switch['energy_step'] == pytest.approx(0.02203 * ev)
    # Both components of the mixing count for the tracking confidence.
    assert ladder.unit_overlap[0, 0] == pytest.approx(1.0, abs=1e-3)

    # A singlet that is lost without mixing must still stop the tracker.
    overlap[:2, :2] = [[0.99, 0.10], [0.10, 0.99]]
    ladder = build_singlet_ladder(energies * ev, s2, 2, (0, 2), overlap)
    assert ladder.unit_overlap[0, 0] == pytest.approx(0.10)

    # A plain crossing is no handover: the overlap follows the singlet.
    overlap[:2, :2] = [[0.10, 0.99], [0.99, 0.10]]
    ladder = build_singlet_ladder(energies * ev, s2, 2, (0, 2), overlap)
    assert ladder.carriers == (1, 2) and not ladder.switches

    # A triplet-like root outside the partner window is no mixing partner.
    overlap[:2, :2] = [[0.8314, 0.5555], [0.5555, 0.8314]]
    energies[0] = -0.5
    ladder = build_singlet_ladder(energies * ev, s2, 2, (0, 2), overlap)
    assert ladder.carriers == (1, 2) and not ladder.switches


def test_t4_hysteresis_prevents_repeated_handovers():
    def handovers(hysteresis):
        options = SingletLadderOptions(hysteresis=hysteresis)
        carriers, previous, count = None, None, 0
        # Share differences up to 0.08 around the point of equal mixing.
        for x in 0.03 * np.sin(np.arange(200)):
            window = MIXED.window(x)
            overlap = (None if previous is None else
                       previous.vectors.T @ window.vectors)
            ladder = build_singlet_ladder(window.energies, window.s2, 2,
                                          carriers, overlap, options)
            count += len(ladder.switches)
            carriers, previous = ladder.carriers, window
        return count

    assert handovers(0.1) <= 1
    assert handovers(0.0) > 50


# ----------------------------------------------------------------------
# T5: spin-safe hop targets
# ----------------------------------------------------------------------


def hop_attempt(target_s2):
    dynamics, _ = build(AVOIDED, x=0.0, velocity=0.05)
    result, tracking = dynamics.evaluate_electronic_state(0)
    frame = dynamics.save_frame(0, result)
    ladder_of({'spin_metadata': result.snapshot.spin_metadata})[
        'carrier_s2'][0] = target_s2
    event = SimpleNamespace(source_state=1, target_state=0)
    return dynamics, lambda: dynamics.attempt_hop(event, frame)


def test_t5_triplet_hop_target_raises_with_diagnostics():
    _, attempt = hop_attempt(1.6)
    with pytest.raises(SurfaceHoppingError) as error:
        attempt()
    for text in ('hop target', '1.600000', 'triplet', 'Window energies',
                 'shares'):
        assert text in str(error.value)


def test_t5_mixed_hop_target_is_rejected_and_clean_target_accepted():
    _, attempt = hop_attempt(1.2)
    outcome = attempt()
    assert outcome['spin_rejected'] is True and outcome['accepted'] is False
    assert outcome['kinetic_after'] == outcome['kinetic_before']

    _, attempt = hop_attempt(0.05)
    assert attempt()['accepted'] is True


def test_t5_a_triplet_never_becomes_a_singlet():
    energies = np.array([-0.05, 0.0, 0.01, 0.08, 0.2])
    ladder = build_singlet_ladder(energies, [2.0, 1.98, 0.03, 0.05, 1.0], 2)
    assert ladder.carriers == (2, 3)
    # Even overlapping completely with the previous carrier.
    overlap = np.zeros((5, 5))
    overlap[2, 1] = overlap[3, 3] = 1.0
    ladder = build_singlet_ladder(energies, [2.0, 1.98, 0.03, 0.05, 1.0], 2,
                                  (2, 3), overlap)
    assert ladder.carriers == (2, 3)
    with pytest.raises(SingletLadderError, match='enlarge the response'):
        build_singlet_ladder(energies[:3], [2.0, 2.0, 0.0], 2)


# ----------------------------------------------------------------------
# T6: other backends do not see the policy
# ----------------------------------------------------------------------


def test_t6_results_without_a_ladder_are_untouched():
    energies = np.array([-1.0, -0.9])
    result = ElectronicStateResult(
        geometry=np.zeros((2, 3)), ground_energy=-1.0,
        excitation_energies=energies + 1.0, state_energies=energies,
        active_state=1, active_gradient=np.zeros((2, 3)),
        state_descriptors=None, state_permutation=np.arange(2),
        tracking_scores=np.ones(2))
    assert result.landau_zener_energies is None
    np.testing.assert_array_equal(result.landau_zener_state_energies(),
                                  result.adiabatic_state_energies())

    dynamics, _ = build(AVOIDED, x=0.0, velocity=0.05)
    record = {}
    dynamics._compensate_carrier_switch(record, result)
    assert record == {}
    dynamics._push_gap_history(result)
    history = dynamics.detector.get_history_snapshot()
    assert len(history) > 0


def test_t6_new_settings_do_not_change_the_fingerprint():
    old = SurfaceHoppingSettings()
    new = SurfaceHoppingSettings(checkpoint_archive_interval=100,
                                 record_phase_space=True)
    assert old.fingerprint() == new.fingerprint()


# ----------------------------------------------------------------------
# T7: checkpoint round trip
# ----------------------------------------------------------------------


@pytest.mark.parametrize('model, x, velocity, active, stop', [
    (MIXED, -2.0, 0.03, 0, 60), (AVOIDED, -0.52, 0.05, 1, 9)])
def test_t7_restart_continues_the_same_trajectory(tmp_path, model, x, velocity,
                                                  active, stop):
    files = dict(checkpoint_file=str(tmp_path / 'chk.pkl'),
                 checkpoint_interval=stop, checkpoint_archive_interval=stop,
                 record_phase_space=True)
    through, _ = build(model, x, velocity, active)
    reference = run(through, stop + 60)

    first, _ = build(model, x, velocity, active, **files)
    run(first, stop)
    archived = tmp_path / f'chk.pkl.step_{stop:08d}'
    assert archived.is_file()

    second, _ = build(model, x, velocity, active, **files)
    second.restart_from_checkpoint(str(archived))
    resumed = run(second, 60)

    assert len(resumed) == 60
    np.testing.assert_allclose(second.md.x, through.md.x, atol=1e-13)
    np.testing.assert_allclose(second.md.v, through.md.v, atol=1e-12)
    assert second.rng.bit_generator.state == through.rng.bit_generator.state
    for old, new in zip(reference[stop:], resumed):
        assert old['endpoint_active_state'] == new['endpoint_active_state']
        assert old['landau_zener_probability'] == pytest.approx(
            new['landau_zener_probability'], rel=1e-8)
        assert old['carrier_switches'] == new['carrier_switches'] or (
            np.isclose(old['carrier_switches'][0]['energy_step'],
                       new['carrier_switches'][0]['energy_step']))
        assert (ladder_of(old)['carrier_roots'] ==
                ladder_of(new)['carrier_roots'])
        assert old['total_energy'] == pytest.approx(new['total_energy'],
                                                    abs=1e-10)
        assert 'positions_nm' in new and 'velocities_nm_ps' in new
    assert any(r['carrier_switches'] or r['landau_zener_probability']
               for r in resumed)


def test_t7_a_checkpoint_of_another_policy_is_refused(tmp_path):
    file = str(tmp_path / 'chk.pkl')
    old, _ = build(AVOIDED, -0.5, 0.05, policy='overlap_transport',
                   checkpoint_file=file, checkpoint_interval=2)
    run(old, 2)
    new, _ = build(AVOIDED, -0.5, 0.05)
    with pytest.raises(VeloxChemError, match='different electronic settings'):
        new.restart_from_checkpoint(file)

    ladder, _ = build(AVOIDED, -0.5, 0.05, ladder={'hysteresis': 0.2},
                      checkpoint_file=file, checkpoint_interval=2)
    run(ladder, 2)
    with pytest.raises(VeloxChemError, match='different electronic settings'):
        new.restart_from_checkpoint(file)


# ----------------------------------------------------------------------
# T8: the old policies
# ----------------------------------------------------------------------


def test_t8_overlap_transport_reproduces_the_recorded_labels(recorded):
    adapter = ModelAdapter(AVOIDED, 'overlap_transport')
    labels = recorded['transported_roots'].tolist()
    for k in range(1, len(labels)):
        assert select(adapter, recorded, k, labels[k - 1]) == labels[k]


def test_t8_instantaneous_keeps_nearest_spin_and_energy_order(recorded):
    adapter = ModelAdapter(AVOIDED, 'instantaneous')
    for k in range(1, len(recorded['energies'])):
        singlets = np.flatnonzero(recorded['state_s2'][k] < 1.0) + 1
        assert select(adapter, recorded, k, (1, 2)) == singlets[:2].tolist()


def test_t8_fingerprints_of_the_old_policies_have_no_new_keys():
    payload = {p: ModelAdapter(AVOIDED, p).describe_settings()
               for p in ('instantaneous', 'overlap_transport',
                         'spin_adiabatic')}
    assert 'manifold_tracking' not in payload['instantaneous']
    assert payload['overlap_transport']['manifold_tracking'] == (
        'overlap_transport')
    assert 'singlet_ladder' not in payload['overlap_transport']
    assert payload['spin_adiabatic']['singlet_ladder'] == (
        SingletLadderOptions().as_dict())
    with pytest.raises(VeloxChemError, match='spin_adiabatic'):
        ModelAdapter(AVOIDED, 'overlap_transport',
                     singlet_ladder={'hysteresis': 0.2})
