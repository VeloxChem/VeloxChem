"""[WP-E7abc copy] Replica exchange along the EVB lambda ladder (validation project WP-E7a,
stage S1).

Dev-only (test_claude_*): must not reach master. The code lives outside
VeloxChem, in <validation project>/work/WP-E7a (evb_hremd/, toy_evb.py,
gas_evb.py, run_hremd_evb.py, s1_checks.py), found through
evb_validation_dir in test_claude_evb_reference.

Covered:
- S1-1: the lambda systems of the gas build differ only in the reaction
  forces and the reacting atoms' nonbonded terms; a ladder outside the build
  and a system changed outside the reaction are refused;
- S1-3: state moves carry positions, velocities and box bit for bit; the
  u-row leaves every occupied context as it was (D12), and a run without the
  restore does not; rows equal single points in fresh contexts (toy and
  gas);
- Eq. 95 on every attempt of a short toy run, with acceptances near the
  exact ones; the always-accept control accepts every pair;
- S1-4: a deterministic toy run split by a restart is bit-identical to the
  unsplit run, and the generator replays;
- S1-5: the demultiplexed EVB layout loads with EvbDriver, rows grouped by
  lambda, U at the own lambda equal to E_m;
- S1-6: the efficiency record closes on the wall time within 1 %.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import openmm as mm
import openmm.unit as unit
import pytest

from test_claude_evb_reference import evb_validation_dir

WP = evb_validation_dir() / 'work' / 'WP-E7a'
# WP-E7abc copy (plan WP-E6b-E7abc-3day P4): the package evb_hremd resolves
# to work/WP-E7abc/evb_hremd; E7a's scripts (gas_evb, s1_checks, toy_evb)
# are imported from WP-E7a. The subprocess test runs E7a's runner script.
WP_COPY = evb_validation_dir() / 'work' / 'WP-E7abc'
for p in (WP, WP_COPY):
    if str(p) in sys.path:
        sys.path.remove(str(p))
sys.path.insert(0, str(WP))
sys.path.insert(0, str(WP_COPY))
import evb_hremd  # noqa: E402,F401  (the copy, before E7a's scripts)

import gas_evb  # noqa: E402
import s1_checks  # noqa: E402
import toy_evb  # noqa: E402
from evb_hremd import exchange as ex  # noqa: E402
from evb_hremd.driver import HremdDriver  # noqa: E402
from evb_hremd.efficiency import summarize  # noqa: E402
from evb_hremd.evb_ladder import (EvbBuild, EvbLadder,  # noqa: E402
                                  check_systems)
from evb_hremd.evb_output import demultiplex, load_u  # noqa: E402

pytestmark = pytest.mark.dev  # Claude test; deselect with -m "not dev"

PYTHON = sys.executable


@pytest.fixture(scope='module')
def gas_build():
    return EvbBuild(gas_evb.build_folder())


@pytest.fixture(scope='module')
def toy_params():
    return toy_evb.load_params()


def verlet_ladder(lams, systems, pes=None, temperature=300.0):
    return EvbLadder(lams, systems, temperature, 'Reference',
                     lambda k: mm.VerletIntegrator(0.001), pes_systems=pes)


def distinct_configs(ladder, positions, seed=5):
    """A different configuration (positions, velocities, box) in every
    state context; returns them as Configs."""

    rng = np.random.default_rng(seed)
    pos0 = np.array(positions.value_in_unit(unit.nanometer))
    confs = []
    for k, ctx in enumerate(ladder.contexts):
        pos = pos0 + rng.normal(0.0, 0.01, pos0.shape)
        vel = rng.normal(0.0, 0.5, pos0.shape)
        ctx.setPositions(pos * unit.nanometer)
        ctx.setVelocities(vel * unit.nanometer / unit.picosecond)
        confs.append(ladder.fetch(k))
    return confs


def same_config(a, b):
    same = np.array_equal(np.asarray(a.positions._value),
                          np.asarray(b.positions._value))
    if a.velocities is not None and b.velocities is not None:
        same &= np.array_equal(np.asarray(a.velocities._value),
                               np.asarray(b.velocities._value))
    if a.box is not None or b.box is not None:
        same &= str(a.box) == str(b.box)
    return bool(same)


def single_point(system, conf):
    ctx = mm.Context(system, mm.VerletIntegrator(0.001),
                     mm.Platform.getPlatformByName('Reference'))
    if conf.box is not None:
        ctx.setPeriodicBoxVectors(*conf.box)
    ctx.setPositions(conf.positions)
    return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole)


# --- S1-1 ----------------------------------------------------------------

def test_gas_build_structure(gas_build):

    lams = gas_build.ladder()
    assert len(lams) == 31 and lams[0] == 0.0 and lams[-1] == 1.0
    rep = check_systems(gas_build.systems(lams), gas_build.pes_systems(),
                        labels=[f'{x:.3f}' for x in lams])
    assert rep['n_systems'] == 31
    assert rep['n_particles'] == 6
    assert rep['varying_forces']
    assert rep['n_reacting_atoms'] > 0
    assert not rep['periodic']


def test_gas_build_refusals(gas_build):

    with pytest.raises(ValueError, match='subset of the build'):
        gas_build.ladder([0.0, 0.0005, 1.0])
    with pytest.raises(ValueError, match='run from 0 to 1'):
        gas_build.ladder([0.0, 0.5])
    with pytest.raises(ValueError, match='not increasing'):
        gas_build.ladder([0.0, 0.5, 0.3, 1.0])

    lams = gas_build.ladder([0.0, 0.5, 1.0])
    systems = gas_build.systems(lams)
    bad = mm.XmlSerializer.clone(systems[1])
    bad.setParticleMass(0, bad.getParticleMass(0) * 2)
    with pytest.raises(ValueError, match='masses differ'):
        check_systems([systems[0], bad, systems[2]])

    bad = mm.XmlSerializer.clone(systems[1])
    bad.addForce(mm.CMMotionRemover())
    with pytest.raises(ValueError, match='force list differs'):
        check_systems([systems[0], bad, systems[2]])

    bad = mm.XmlSerializer.clone(systems[1])
    for f in bad.getForces():
        if isinstance(f, mm.NonbondedForce):
            f.setCutoffDistance(f.getCutoffDistance() * 0.5)
    with pytest.raises(ValueError, match='settings differ'):
        check_systems([systems[0], bad, systems[2]])


# --- S1-3 ----------------------------------------------------------------

def test_moves_are_exact(toy_params):

    p = toy_params
    lams = p['lambdas']
    ladder = verlet_ladder(lams, [toy_evb.build_system(p, x) for x in lams])
    confs = distinct_configs(
        ladder, [mm.Vec3(p['x0_nm'], 0.0, 0.0)] * unit.nanometer)
    drv = HremdDriver(ladder)
    old = drv.state_of.copy()
    new = old.copy()
    new[[0, 1]] = new[[1, 0]]
    new[[4, 5]] = new[[5, 4]]
    drv.move(old, new)
    for r in range(len(lams)):
        assert same_config(ladder.fetch(int(new[r])), confs[int(old[r])])


@pytest.mark.parametrize('restore', [True, False])
def test_rows_keep_and_restore(toy_params, restore):

    p = toy_params
    lams = p['lambdas']
    systems = [toy_evb.build_system(p, x) for x in lams]
    ladder = verlet_ladder(lams, systems)
    ladder.keep_and_restore = restore
    confs = distinct_configs(
        ladder, [mm.Vec3(p['x0_nm'], 0.0, 0.0)] * unit.nanometer)
    held = {r: r for r in range(len(lams))}
    rows, got = ladder.rows(held)
    for r in held:
        for k, s in enumerate(systems):
            assert rows[r][k] == pytest.approx(single_point(s, confs[r]),
                                               abs=1e-9)
        assert same_config(got[r], confs[r])
    kept = [same_config(ladder.fetch(k), confs[k])
            for k in range(len(lams))]
    if restore:
        assert all(kept)
    else:
        assert not any(kept)


def test_gas_rows_against_single_points(gas_build):

    lams = gas_build.ladder([0.0, 0.1, 0.5, 0.9, 1.0])
    systems = gas_build.systems(lams)
    pes = gas_build.pes_systems()
    ladder = verlet_ladder(lams, systems, pes)
    top, positions, box = gas_build.topology()
    confs = distinct_configs(ladder, positions)
    held = {0: 3, 1: 0, 2: 4}
    rows, got = ladder.rows(held)
    for r, k in held.items():
        for j, s in enumerate(systems):
            assert rows[r][j] == pytest.approx(single_point(s, confs[k]),
                                               rel=1e-12, abs=1e-9)
        for name, val in ladder.pes(got[r]).items():
            assert val == pytest.approx(single_point(pes[name], confs[k]),
                                        rel=1e-12, abs=1e-9)
    # occupied contexts get their occupant back; free ones (1, 2) are
    # scratch space
    for k in held.values():
        assert same_config(ladder.fetch(k), confs[k])


# --- Eq. 95 on a short toy run --------------------------------------------

def test_toy_short_eq95_and_control(toy_params):

    p = dict(toy_params)
    n, skip = 1500, 300
    data = toy_evb.run_hremd(p, n, seed=11)
    beta = 1.0 / p['kt']
    k = len(p['lambdas'])
    for a in range(n):
        u = beta * data['E'][a]
        s = data['state_of'][a]
        rep = {int(st): r for r, st in enumerate(s)}
        for i in range(data['parity'][a], k - 1, 2):
            d = ex.exchange_exponent(u, rep[i], rep[i + 1], i, i + 1)
            assert data['prob'][a][i] == pytest.approx(ex.metropolis(d),
                                                       rel=1e-12, abs=1e-15)
    # mean acceptance probability per pair against the exact value
    exact = toy_evb.exact(p)['acc']
    prob = data['prob'][skip:]
    mean = np.nanmean(prob[:, :k - 1], axis=0)
    assert np.all(np.abs(mean - exact) < 0.1), (mean, exact)

    ctrl = toy_evb.run_hremd(p, 50, seed=11,
                             accept_prob=toy_evb.always_accept)
    tried = ~np.isnan(ctrl['prob'])
    assert np.all(ctrl['accepted'][tried])


# --- S1-4, S1-5, S1-6 on runs of run_hremd_evb.py -------------------------

def run_toy(out, attempts, restart=False):
    cmd = [PYTHON, str(WP / 'run_hremd_evb.py'), 'toy', '--out', str(out),
           '--attempts', str(attempts), '--deterministic',
           '--checkpoint-every', '20', '--steps-per-attempt', '20']
    if restart:
        cmd.append('--restart')
    env = dict(os.environ, OMP_NUM_THREADS='1')
    res = subprocess.run(cmd, cwd=WP, env=env, capture_output=True,
                         text=True, timeout=240)
    assert res.returncode == 0, res.stderr[-2000:]


@pytest.fixture(scope='module')
def toy_runs(tmp_path_factory):
    root = tmp_path_factory.mktemp('hremd_lambda')
    run_toy(root / 'whole', 40)
    run_toy(root / 'split', 20)
    run_toy(root / 'split', 40, restart=True)
    return root


def test_restart_is_bit_identical(toy_runs, capsys):

    assert s1_checks.compare(toy_runs / 'whole', toy_runs / 'split')
    assert s1_checks.replay(toy_runs / 'whole')
    assert len(list((toy_runs / 'split').glob('seg*_info.json'))) == 2


def test_efficiency_closes(toy_runs):

    paths = sorted((toy_runs / 'split').glob('seg*_efficiency.json'))
    assert len(paths) == 2
    for path in paths:
        s = summarize(path)
        assert max(abs(c['relative']) for c in s['closure']) <= 0.01
        assert 0.0 <= s['wait'] <= 1.0


def test_demultiplex_loads(toy_runs, toy_params, tmp_path, monkeypatch):

    from veloxchem import EvbDriver

    p = toy_params
    out = tmp_path / 'evb'
    first = 5
    demultiplex([toy_runs / 'split'], out, toy_evb.toy_options(p),
                first_attempt=first)
    n_kept = 40 - first
    lams = p['lambdas']

    lam_col, u = load_u(out)
    assert u.shape == (n_kept * len(lams), len(lams))
    assert np.all(np.diff(lam_col) >= 0)  # grouped by lambda
    header = (out / 'Energies.csv').read_text().splitlines()[0]
    cols = [c.strip() for c in header.split(',')]
    en = np.loadtxt(out / 'Energies.csv', skiprows=1, delimiter=',',
                    ndmin=2)
    lam = en[:, cols.index('Lambda')]
    assert np.array_equal(lam, lam_col)
    em = en[:, cols.index('Em')]
    own = u[np.arange(len(lam)), np.searchsorted(lams, lam)]
    np.testing.assert_allclose(own, em, rtol=1e-9, atol=1e-6)
    e1 = en[:, cols.index('reactant PES')]
    e2 = en[:, cols.index('product PES')]
    np.testing.assert_allclose((1 - lam) * e1 + lam * e2, em, rtol=1e-9,
                               atol=1e-6)
    opts = json.loads((out / 'options.json').read_text())
    assert opts['Lambda'] == lams and 'hremd' in opts

    monkeypatch.chdir(tmp_path)
    evb = EvbDriver()
    evb.ostream.mute()
    evb.load_initialisation(str(out))
    res = evb._load_output_from_folders(1, False, 1)
    conf = res['configuration_results']['toy']
    assert len(conf['E1_pes']) == len(lams) * n_kept
    assert conf['integration_energies']['n_rows'] == len(lams) * n_kept
    with pytest.raises(FileExistsError):
        demultiplex([toy_runs / 'split'], out, toy_evb.toy_options(p))


def test_package_is_the_copy():
    import evb_hremd
    assert Path(evb_hremd.__file__).parent == WP_COPY / 'evb_hremd'
