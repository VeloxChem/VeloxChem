"""Dev tests of the torsion-relaxation ladder model (WP-E6b,
<validation project>/work/WP-E6b/analysis/relax_ladder.py).

The synthetic replica exchange below uses symmetric two-state torsions,
whose indicator decays exactly as exp(-r t), so the model's assumptions hold
by construction and its predictions must match the simulation.
"""

import sys

import numpy as np
import pytest

from test_claude_evb_reference import evb_validation_dir

pytestmark = pytest.mark.dev  # Claude test; deselect with -m "not dev"


def _module():
    folder = str(evb_validation_dir() / 'work' / 'WP-E6b' / 'analysis')
    if folder not in sys.path:
        sys.path.insert(0, folder)
    import relax_ladder
    return relax_ladder


rl = _module()


def simulate(scales, acc, r0, b, n_att, dt=1.0, seed=0):
    """K replicas, SEO swaps with fixed acceptances, one symmetric two-well
    torsion per replica with rate r0 exp(-b s). Returns (angles, state_of)
    with angles in degrees (wells at 60 and 180)."""

    rng = np.random.default_rng(seed)
    k_states = len(scales)
    rates = r0 * np.exp(-b * np.asarray(scales))
    p_flip = 0.5 * (1.0 - np.exp(-rates * dt))
    pos = np.arange(k_states)
    spin = rng.integers(2, size=k_states)
    ang = np.empty((n_att, k_states))
    st = np.empty((n_att, k_states), dtype=int)
    for a in range(n_att):
        st[a] = pos
        flip = rng.random(k_states) < p_flip[pos]
        spin = np.where(flip, 1 - spin, spin)
        ang[a] = np.where(spin == 0, 60.0, 180.0) + rng.normal(
            0.0, 8.0, k_states)
        occ = np.argsort(pos)
        for k in range(rng.integers(2), k_states - 1, 2):
            if rng.random() < acc[k]:
                i, j = occ[k], occ[k + 1]
                pos[i], pos[j] = pos[j], pos[i]
    return ang, st


@pytest.fixture(scope='module')
def toy_run():
    scales = np.linspace(0.0, 1.0, 6)
    acc = np.array([0.5, 0.4, 0.3, 0.4, 0.5])
    ang, st = simulate(scales, acc, r0=0.05, b=4.0, n_att=40000, seed=3)
    return scales, acc, ang, st


def test_walk_matrices_stochastic_and_symmetric():
    p_even, p_odd = rl.walk_matrices([0.3, 0.6, 0.2, 0.5])
    for p in (p_even, p_odd, rl.walk_matrix([0.3, 0.6, 0.2, 0.5])):
        assert np.allclose(p.sum(axis=1), 1.0)
        assert np.allclose(p, p.T)
        assert (p >= 0).all()
    assert p_even[0, 1] == 0.3 and p_even[1, 2] == 0.0
    assert p_odd[1, 2] == 0.6 and p_odd[0, 1] == 0.0


def test_no_exchange_limit():
    # P = I: g = (1 + d) / (1 - d), d = exp(-r dt)
    r, dt = 0.01, 1.0
    d = np.exp(-r * dt)
    for scheme in ('seo', 'deo'):
        g = rl.inefficiency(np.zeros(3), np.full(4, r), dt, scheme)
        assert g == pytest.approx((1 + d) / (1 - d), rel=1e-10)


def test_g_equals_acf_sum():
    acc = np.array([0.2, 0.5, 0.35])
    rates = np.array([0.5, 0.1, 0.02, 0.005])
    for scheme in ('seo', 'deo'):
        rho = rl.acf_model(acc, rates, 1.0, 20000, scheme)
        g_sum = 2.0 * rho.sum() - 1.0
        g = rl.inefficiency(acc, rates, 1.0, scheme)
        assert g == pytest.approx(g_sum, rel=1e-8)


def test_inefficiency_batched():
    acc = np.array([0.3, 0.3, 0.3])
    rates = np.array([[0.2, 0.1, 0.05, 0.01], [0.01, 0.01, 0.01, 0.01]])
    g = rl.inefficiency(acc, rates, 1.0)
    assert g.shape == (2, )
    assert g[0] == pytest.approx(rl.inefficiency(acc, rates[0], 1.0))
    assert g[1] == pytest.approx(rl.inefficiency(acc, rates[1], 1.0))


def test_same_top_converges_to_one_over_k():
    rho = rl.same_top_model([0.4, 0.4, 0.4], 5000)
    assert rho[0] == 1.0
    assert rho[-1] == pytest.approx(0.25, abs=1e-6)


def test_wells_three_rotamers():
    rng = np.random.default_rng(1)
    th = np.concatenate([rng.normal(60, 10, 5000), rng.normal(180, 10, 3000),
                         rng.normal(300, 10, 2000)])
    w = rl.define_wells(th)
    assert len(w['bounds']) == 3
    lab = rl.core_labels(np.array([60.0, 180.0, 300.0, 120.0]), w)
    assert len(set(lab[:3].tolist())) == 3
    assert lab[3] == -1


def test_wells_single_and_merged():
    rng = np.random.default_rng(2)
    assert rl.define_wells(rng.normal(180, 15, 5000))['bounds'] == []
    # a small shoulder below min_pop merges away
    th = np.concatenate([rng.normal(60, 10, 9950), rng.normal(200, 5, 50)])
    assert rl.define_wells(th, min_pop=0.01)['bounds'] == []


def test_committed_labels():
    lab = np.array([[-1, 0], [0, -1], [-1, -1], [1, 1], [-1, -1]])
    out = rl.committed_labels(lab)
    assert out[:, 0].tolist() == [0, 0, 0, 1, 1]
    assert out[:, 1].tolist() == [0, 0, 0, 1, 1]


def test_rate_fit_recovers_toy(toy_run):
    scales, acc, ang, st = toy_run
    w = rl.define_wells(ang.ravel())
    assert len(w['bounds']) == 2
    lab = rl.committed_labels(rl.core_labels(ang, w))
    well = int(lab[0, 0])
    chg, frm, ins = rl.count_changes(lab, st, well, len(scales))
    assert frm.sum() == (ang.shape[0] - 1) * ang.shape[1]
    c, b, n_used = rl.fit_rate_line(scales, chg, frm, ins, 1.0)
    assert n_used == len(scales)
    assert b == pytest.approx(4.0, abs=0.3)
    assert np.exp(c) == pytest.approx(0.05, rel=0.1)
    r_k = rl.rate_per_state(chg, frm, ins, 1.0)
    # per state only where the counts are large (>= ~80 expected changes)
    assert np.allclose(r_k[:4], 0.05 * np.exp(-4.0 * scales[:4]), rtol=0.2)


def test_model_matches_toy_top_trace(toy_run):
    scales, acc, ang, st = toy_run
    w = rl.define_wells(ang.ravel())
    lab = rl.committed_labels(rl.core_labels(ang, w))
    ind = lab == lab[0, 0]
    rho = rl.top_trace_acf(ind, st, 200)
    rho_m = rl.acf_model(acc, 0.05 * np.exp(-4.0 * scales), 1.0, 200)
    for lag in (1, 10, 50, 100):
        assert rho[lag] == pytest.approx(rho_m[lag], abs=0.04)
    same = rl.same_top_measured(st, 100)
    same_m = rl.same_top_model(acc, 100)
    assert np.max(np.abs(same - same_m)) < 0.03


def test_optimiser_reaches_down_for_high_barrier():
    def acc_fn(x, y):  # length proportional to the step
        from scipy.special import erfc
        return float(erfc(6.0 * (y - x) / 2.0))

    starts = [np.linspace(0.0, 1.0, 6), np.linspace(0.5, 1.0, 6)]
    hi = rl.optimise_ladder(6, acc_fn, [np.log(0.05)], [12.0], [0.5], 1.0,
                            starts)
    lo = rl.optimise_ladder(6, acc_fn, [np.log(0.05)], [1.0], [0.5], 1.0,
                            starts)
    assert hi['scales'][-1] == pytest.approx(1.0)
    assert hi['scales'][0] < 0.15
    assert lo['scales'][0] > hi['scales'][0]
    s_eq = np.linspace(0.0, 1.0, 6)
    cost_eq = rl.ladder_cost(s_eq, acc_fn, [np.log(0.05)], [12.0], [0.5],
                             1.0)[0]
    assert hi['cost'] <= cost_eq * (1 + 1e-9)
    fixed = rl.optimise_ladder(6, acc_fn, [np.log(0.05)], [1.0], [0.5], 1.0,
                               starts[:1], s_min_free=False)
    assert fixed['scales'][0] == 0.0


def test_g_from_walk_matches_analytic_on_model_walk():
    scales = np.linspace(0.0, 1.0, 5)
    acc = np.array([0.5, 0.35, 0.35, 0.5])
    _, st = simulate(scales, acc, r0=0.05, b=4.0, n_att=120000, seed=5)
    rates = np.array([0.05 * np.exp(-4.0 * scales),
                      np.full(5, 0.01)])
    g_walk = rl.g_from_walk(st, rates, 1.0)
    g_ana = rl.inefficiency(acc, rates, 1.0)
    assert np.allclose(g_walk, g_ana, rtol=0.1)


def test_ou_walk_white_noise_acceptance_is_gaussian_model():
    from scipy.stats import norm
    scales = np.array([0.0, 0.5, 1.0])
    mu = np.array([400.0, 300.0, 250.0])
    sd = np.array([20.0, 18.0, 15.0])
    beta = 1.0 / (0.0083144626 * 300.0)
    _, _, acc = rl.simulate_ou_walk(scales, mu, sd, 0.0, beta, 60000,
                                    np.random.default_rng(4))
    for p in range(2):
        m = beta * (scales[p + 1] - scales[p]) * (mu[p] - mu[p + 1])
        s = beta * (scales[p + 1] - scales[p]) * np.hypot(sd[p], sd[p + 1])
        exact = norm.cdf(-m / s) + np.exp(-m + s * s / 2) * norm.cdf(
            (m - s * s) / s)
        assert acc[p] == pytest.approx(exact, abs=0.01)


def test_ou_walk_slow_energy_makes_the_top_sticky():
    scales = np.linspace(0.0, 1.0, 5)
    mu = np.linspace(500.0, 250.0, 5)
    sd = np.full(5, 25.0)
    beta = 1.0 / (0.0083144626 * 300.0)
    rng = np.random.default_rng(6)
    fast, _, _ = rl.simulate_ou_walk(scales, mu, sd, 0.0, beta, 30000, rng)
    slow, _, _ = rl.simulate_ou_walk(scales, mu, sd, 50.0, beta, 30000, rng)
    assert rl.same_top_measured(slow, 50)[50] > \
        rl.same_top_measured(fast, 50)[50] + 0.05
