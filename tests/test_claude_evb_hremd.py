"""Hamiltonian replica exchange tools of the EVB validation project (WP-E6b).

Dev-only (test_claude_*): must not reach master. The code lives outside
VeloxChem, in <validation project>/evb_wp_tools/hremd, and the toy system in
<validation project>/work/WP-E6b/toy.py; both are found through
evb_validation_dir in test_claude_evb_reference.

Covered:
- exchange: pair sets, Eq. 95 exponent and acceptance, generator use
  independent of the energies, and the stationary distribution of the
  exchange move alone on fixed configurations (exact by enumeration of
  permutations);
- scaling: the u-row of a scaled force group; torsion moving on alanine
  dipeptide against k x s written in (S1-2), with a mis-moved control;
- driver + toy (S1-1, short): exact densities and acceptances; a broken
  acceptance is rejected.
"""

import itertools
import sys

import numpy as np
import pytest

from test_claude_evb_reference import (add_evb_tools_to_path,
                                       evb_validation_dir)

add_evb_tools_to_path()

from hremd import analysis as an  # noqa: E402
from hremd import exchange as ex  # noqa: E402
from hremd.scaling import ScaledGroupLadder, beta_of  # noqa: E402

pytestmark = pytest.mark.dev  # Claude test; deselect with -m "not dev"


def toy_module():
    folder = str(evb_validation_dir() / 'work' / 'WP-E6b')
    if folder not in sys.path:
        sys.path.insert(0, folder)
    import toy
    return toy


def test_pair_sets():

    assert ex.pair_sets(8) == ([(0, 1), (2, 3), (4, 5), (6, 7)],
                               [(1, 2), (3, 4), (5, 6)])
    assert ex.pair_sets(3) == ([(0, 1)], [(1, 2)])
    assert ex.pair_sets(2) == ([(0, 1)], [])


def test_exponent_and_metropolis():

    u = np.array([[1.0, 4.0], [2.0, 2.5]])
    # replica 0 in state 0, replica 1 in state 1:
    # u_1(x0) + u_0(x1) - u_0(x0) - u_1(x1) = 4 + 2 - 1 - 2.5
    assert ex.exchange_exponent(u, 0, 1, 0, 1) == pytest.approx(2.5)
    assert ex.metropolis(-1.0) == 1.0
    assert ex.metropolis(0.0) == 1.0
    assert ex.metropolis(2.5) == pytest.approx(np.exp(-2.5))


def test_attempt_bookkeeping():

    rng = ex.make_rng(7)
    n = 6
    state_of = np.array([3, 0, 5, 1, 2, 4])
    u = np.zeros((n, n))  # every swap accepted
    for _ in range(20):
        new, parity, acc, prob = ex.attempt(u, state_of, rng)
        ex.check_permutation(new)
        tried = ~np.isnan(prob)
        assert np.array_equal(np.flatnonzero(tried),
                              np.arange(parity, n - 1, 2))
        assert np.all(acc[tried])
        # replicas in an attempted pair moved by one state along it; the
        # others (ladder ends outside the set) stayed
        for r in range(n):
            k = state_of[r]
            in_pair = (k - parity) % 2 == 0 and k + 1 < n and k >= parity
            in_pair |= (k - 1 - parity) % 2 == 0 and k - 1 >= parity
            if in_pair:
                assert abs(new[r] - k) == 1
                assert min(k, new[r]) % 2 == parity
            else:
                assert new[r] == k
        state_of = new
    with pytest.raises(ValueError):
        ex.attempt(np.full((n, n), np.nan), state_of, rng)
    with pytest.raises(ValueError):
        ex.attempt(u, np.array([0, 0, 1, 2, 3, 4]), rng)


def test_rng_use_independent_of_energies():

    a, b = ex.make_rng(3), ex.make_rng(3)
    state_of = np.arange(5)
    rows = np.random.default_rng(0).normal(size=(5, 5)) * 5
    for _ in range(50):
        ex.attempt(rows, state_of, a)
        ex.attempt(np.zeros((5, 5)), state_of, b)
    assert ex.rng_state(a) == ex.rng_state(b)


def test_exchange_stationary_distribution():
    """Exchange move alone on fixed configurations: the permutation
    frequencies follow exp(-sum_r u[r, state_of[r]]) (K = 4, 24
    permutations)."""

    n = 4
    rng_u = np.random.default_rng(11)
    u = rng_u.normal(scale=0.8, size=(n, n))
    perms = list(itertools.permutations(range(n)))
    w = np.array([np.exp(-sum(u[r, p[r]] for r in range(n))) for p in perms])
    w /= w.sum()

    rng = ex.make_rng(5)
    state_of = np.arange(n)
    index = {p: i for i, p in enumerate(perms)}
    n_att = 60000
    seq = np.empty(n_att, dtype=int)
    for t in range(n_att):
        state_of = ex.attempt(u, state_of, rng)[0]
        seq[t] = index[tuple(state_of)]
    # successive permutations are correlated: block errors
    freq, err = an.block_mean_err(np.eye(len(perms))[seq], 20)
    z = (freq - w) / err
    # 24 permutations: |z| <= 4 (Bonferroni at ~0.2 % family-wise)
    assert np.max(np.abs(z)) <= 4.0, np.round(z, 2)


def test_always_accept_breaks_stationarity():
    """Negative control of the test above."""

    n = 4
    u = np.random.default_rng(11).normal(scale=0.8, size=(n, n))
    perms = list(itertools.permutations(range(n)))
    w = np.array([np.exp(-sum(u[r, p[r]] for r in range(n))) for p in perms])
    w /= w.sum()
    rng = ex.make_rng(5)
    state_of = np.arange(n)
    index = {p: i for i, p in enumerate(perms)}
    counts = np.zeros(len(perms))
    for _ in range(20000):
        state_of = ex.attempt(u, state_of, rng, lambda d: 1.0)[0]
        counts[index[tuple(state_of)]] += 1
    assert np.max(np.abs(counts / 20000 - w)) > 0.02


def test_scaled_group_ladder_rows():

    toy = toy_module()
    p = toy.load_params()
    ctx, _ = toy.make_replica(p, 1)
    import openmm.unit as unit
    ctx.setPositions([[0.03, 0.01, -0.02]] * unit.nanometer)
    ladder = ScaledGroupLadder(p['scales'], 1, 's_hot', p['temperature_K'])
    t_exact = toy.t_of(p, 0.03)
    for k in range(ladder.n_states):
        ladder.set_state(ctx, k)
        ladder.check_state(ctx, k)
        row, t = ladder.u_row(ctx)
        assert t == pytest.approx(t_exact, rel=1e-12)
        assert np.allclose(row, beta_of(300.0) * np.array(p['scales']) * t,
                           rtol=1e-12)
    with pytest.raises(ValueError):
        ScaledGroupLadder([-0.1, 1.0], 1, 's_hot', 300.0)

    # s = 0 (group switched off): T from the group at scale 1, and the
    # context's parameter is back at 0 afterwards (WP-E6b ladder from 0)
    zero = ScaledGroupLadder([0.0] + list(p['scales']), 1, 's_hot',
                             p['temperature_K'])
    zero.set_state(ctx, 0)
    row, t = zero.u_row(ctx)
    assert t == pytest.approx(t_exact, rel=1e-12)
    assert row[0] == 0.0
    zero.check_state(ctx, 0)
    st = ctx.getState(getEnergy=True, groups={1})
    assert st.getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole) == 0.0


def test_toy_short_run():
    """S1-1 in short: 3000 attempts (0.3 ns per replica), fixed seed."""

    toy = toy_module()
    p = toy.load_params()
    exact = toy.exact(p)
    data = toy.run_hremd(p, 3000, 4242)
    res = toy.check(p, exact, data, 300)
    assert res['pass'], res
    bad = toy.run_hremd(p, 3000, 4242, accept_prob=toy.always_accept)
    assert not toy.check(p, exact, bad, 300)['pass']
    # bookkeeping helpers on the run
    counts, _ = an.transition_matrix(data['state_of'], data['new_state_of'])
    assert counts.sum() == 3000 * len(p['scales'])


def ala2_module():
    folder = str(evb_validation_dir() / 'work' / 'WP-E6b')
    if folder not in sys.path:
        sys.path.insert(0, folder)
    import ala2
    return ala2


def test_ala2_torsion_identities():
    """S1-2 on alanine dipeptide: moved terms with s_hot = s equal k x s
    written in (Reference), and a mis-moved system is caught."""

    from hremd.scaling import identity_report, move_torsions

    ala2 = ala2_module()
    base, scaled, terms, ladder, top, pos = ala2.build()
    assert len(terms) == 13
    box = top.getPeriodicBoxVectors()
    rep = identity_report(base, scaled, terms, ladder, pos, box, 'Reference')
    assert max(s['rel_energy'] for s in rep['states']) < 1e-12
    assert max(s['rel_force'] for s in rep['states']) < 1e-12
    assert rep['T'] == pytest.approx(rep['T_direct'], rel=1e-12)
    assert rep['max_abs_dU_error'] < 1e-8
    # negative control: one term (n = 1, k = 8.4 kJ/mol) left out of the
    # move. (Term 0, n = 3, sits at its minimum in the PDB geometry, where
    # energy and force of the term vanish.)
    wrong = ala2.base_system(top)
    move_torsions(wrong, terms[:2] + terms[3:], ala2.HOT_NAME,
                  ala2.HOT_GROUP, ala2.PARAMETER)
    bad = identity_report(base, wrong, terms, ladder, pos, box, 'Reference')
    assert max(s['abs_energy'] for s in bad['states'][:-1]) > 1e-2
    assert max(s['rel_force'] for s in bad['states'][:-1]) > 1e-6


def test_move_torsions_refuses():

    from hremd.scaling import move_torsions

    ala2 = ala2_module()
    top, _ = ala2.load()
    system = ala2.base_system(top)
    terms = ala2.hot_terms(system, top)
    with pytest.raises(ValueError):
        move_torsions(system, terms + terms[:1], 'x', 25, 's_hot')
    with pytest.raises(ValueError):
        move_torsions(ala2.base_system(top), terms, 'x', 0, 's_hot')


def test_replay_and_restart_on_toy(tmp_path):
    """Exchange replay from the seed matches a run, a tampered log fails,
    and a run stopped, checkpointed (contexts and bookkeeping) and resumed
    in new contexts is identical to the continuous run (Reference)."""

    from hremd.driver import ExchangeLog, HremdDriver

    toy = toy_module()
    p = toy.load_params()
    k = len(p['scales'])
    seed = 99

    def fresh():
        reps = [toy.make_replica(p, seed + 1 + r) for r in range(k)]
        ladder = ScaledGroupLadder(p['scales'], 1, 's_hot',
                                   p['temperature_K'])
        return HremdDriver(ladder, {r: c for r, (c, _) in enumerate(reps)},
                           {r: i for r, (_, i) in enumerate(reps)},
                           seed=seed)

    full = fresh()
    log_full = ExchangeLog()
    full.run(200, 20, log_full)
    a = log_full.arrays()
    n, bad = an.replay(a, seed)
    assert (n, bad) == (200, None)
    tampered = dict(a)
    tampered['accepted'] = a['accepted'].copy()
    t, i = np.argwhere(~np.isnan(a['prob']))[50]
    tampered['accepted'][t, i] = not tampered['accepted'][t, i]
    assert an.replay(tampered, seed)[1] is not None

    first = fresh()
    log1 = ExchangeLog()
    first.run(100, 20, log1)
    chk = {r: c.createCheckpoint() for r, c in first.contexts.items()}
    book = first.bookkeeping()
    second = fresh()
    for r, c in second.contexts.items():
        c.loadCheckpoint(chk[r])
    second.restore_bookkeeping(book)
    log2 = ExchangeLog()
    second.run(100, 20, log2)
    b1, b2 = log1.arrays(), log2.arrays()
    for key in ('state_of', 'new_state_of', 'accepted', 'value'):
        joined = np.concatenate([b1[key], b2[key]])
        assert np.array_equal(joined, a[key]), key
    assert np.array_equal(np.concatenate([b1['attempt'], b2['attempt']]),
                          np.arange(200))
