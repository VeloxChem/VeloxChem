"""Dev tests: lambda-parametric integration systems (ReactionSystemBuilder
keyword lambda_parametric).

Dev-only (test_claude_*): never to master. The parametric path builds one
System per step with lambda as the global parameter EVB_LAMBDA; the
per-lambda path builds one System per lambda. Both are built here from one and
the same base system (same water box), and every force group must give the
same energy, and the system the same forces, at every lambda: in a fresh
Context of the per-lambda copy, and in one reused Context moved with
set_evb_lambda (which also has to move the dispersion correction).
"""

import copy
import re

import numpy as np
import pytest

from veloxchem.molecule import Molecule
from veloxchem.mmforcefieldgenerator import MMForceFieldGenerator
from veloxchem.outputstream import OutputStream
from veloxchem.reactionsystembuilder import (ReactionSystemBuilder,
                                             EVB_LAMBDA, set_evb_lambda,
                                             fixed_lambda_system)
from veloxchem.evbfepdriver import EvbFepDriver

from test_evb_helper import EvbTestHelper

mm = pytest.importorskip('openmm')
import openmm.unit as mmunit  # noqa: E402

pytestmark = pytest.mark.dev  # Claude test; deselect with -m "not dev"

LAMBDAS = [0.0, 0.13, 0.5, 0.71, 1.0]
DATA = EvbTestHelper.evb_data_dir()

# ethanol: C0 C1 O2, H3-5 on C0, H6-7 on C1, H8 on O2
ETHANOL_CONSTRAINTS = [
    {(0, 1): {'type': 'harmonic', 'equilibrium': 0.16,
              'force_constant': 5000.0, 'lambda_couple': 1}},
    {(1, 2): {'type': 'linear', 'force_constant': 30.0,
              'lambda_couple': -1}},
    {(0, 1, 2): {'type': 'harmonic', 'equilibrium': 100.0,
                 'force_constant': 200.0}},
    {(3, 0, 1, 2): {'type': 'harmonic', 'equilibrium': 50.0,
                    'force_constant': 40.0, 'lambda_couple': 1}},
]


# --------------------------------------------------------------------------
# builds
# --------------------------------------------------------------------------
def _both_paths(states, conf, constraints=None):
    """Build the base system once and both kinds of integration systems for
    each step. Returns the builder, [(per-lambda, parametric)] per step, the
    PES systems and the positions (nm)."""

    builder = ReactionSystemBuilder(ostream=OutputStream(None))
    builder.water_model = 'cspce'
    # the step loop calls the per-lambda path, which the hook below extends
    builder.lambda_parametric = False
    steps = []
    per_lambda = builder._interpolate_system

    def both(system, lambda_vec, nb_force, E_field):
        old = per_lambda(system, lambda_vec, nb_force, E_field)
        new = builder._parametric_system(system, lambda_vec, nb_force,
                                         E_field)
        steps.append((old, new))
        return old

    builder._interpolate_system = both
    with EvbTestHelper.evb_chdir_tmp():
        _, pes, _, positions = builder.build_multi_step_systems(
            states, list(LAMBDAS), conf, constraints)
    return builder, steps, pes, np.array(positions) * 0.1


def _ethanol(conf, constraints=None):
    pair = EvbTestHelper.evb_ff_pair()
    return _both_paths([pair.reactant, pair.product], conf, constraints)


def _petase_whole():
    def load(n):
        f = MMForceFieldGenerator.load_forcefield_from_json_file(
            str(DATA / f'evb_petase_{n}_ff_data.json'),
            ostream=OutputStream(None))
        f.molecule = Molecule.read_xyz_file(str(DATA / f'evb_petase_{n}.xyz'))
        return f

    from test_claude_evb_residue_cut import CIF, PETASE_RES
    conf = {"name": "petase", "temperature": 300.0, "pdb": str(CIF),
            "pdb_active_res": PETASE_RES}
    return _both_paths([load('reactant'), load('product')], conf)


def _petase_cut():
    from test_claude_evb_residue_cut import _cut_fragments, _cut_config
    rea, pro, _ = _cut_fragments()
    return _both_paths([rea, pro], _cut_config())


CASES = {
    'ethanol_vacuum': lambda: _ethanol({"name": "vacuum",
                                        "temperature": 300.0}),
    'ethanol_extras': lambda: _ethanol(
        {"name": "extras", "temperature": 300.0,
         "E_field": [1.0e9, 0.0, 5.0e8], "frozen_atoms": [0],
         "torsion_lambda_switch": 0.1, "dynamic_bond_tightening": 2.0,
         "soft_core_coulomb_int": True, "soft_core_lj_int": True,
         "conformer_active_torsion": (4, 0, 1, 2),
         "conformer_phi_reactant": 60.0, "conformer_phi_product": -170.0},
        ETHANOL_CONSTRAINTS),
    'ethanol_water': lambda: _ethanol({"name": "water", "temperature": 300.0,
                                       "solvent": "cspce", "padding": 1.0}),
    'petase_whole': _petase_whole,
    'petase_cut': _petase_cut,
    'petase_path': lambda: _both_paths(EvbTestHelper.evb_petase_ms_states(),
                                       {"name": "ms", "temperature": 300.0}),
}

_built = {}


def _case(name):
    if name not in _built:
        _built[name] = CASES[name]()
    return _built[name]


# --------------------------------------------------------------------------
# evaluation
# --------------------------------------------------------------------------
def _context(system):
    context = mm.Context(system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName('Reference'))
    return context


def _evaluate(context, positions):
    """Energy per force group (kJ/mol) and forces (kJ/mol/nm)."""
    context.setPositions(positions)
    system = context.getSystem()
    groups = sorted({f.getForceGroup() for f in system.getForces()})
    energies = {
        g: context.getState(getEnergy=True, groups={g}).getPotentialEnergy()
        .value_in_unit(mmunit.kilojoule_per_mole)
        for g in groups
    }
    forces = context.getState(getForces=True).getForces(asNumpy=True)
    return energies, forces.value_in_unit(mmunit.kilojoule_per_mole /
                                          mmunit.nanometer)


def _assert_same(reference, other, label):
    e_ref, f_ref = reference
    e_new, f_new = other
    assert set(e_ref) == set(e_new), label
    for group, value in e_ref.items():
        assert abs(e_new[group] - value) <= 1e-6 + 1e-9 * abs(value), (
            f"{label} group {group}: {value} vs {e_new[group]}")
    scale = np.max(np.abs(f_ref))
    assert np.max(np.abs(f_new - f_ref)) <= 1e-6 * (1 + scale), label


def _test_positions(steps, positions):
    """Positions with a relaxed solvent and a slightly perturbed solute: the
    built solvated start has overlapping waters."""
    rng = np.random.default_rng(7)
    positions = positions + rng.normal(0, 0.003, positions.shape)
    system = steps[0][0][LAMBDAS[0]]
    if system.usesPeriodicBoundaryConditions():
        context = mm.Context(copy.deepcopy(system), mm.VerletIntegrator(0.001),
                             mm.Platform.getPlatformByName('CPU'))
        context.setPositions(positions)
        mm.LocalEnergyMinimizer.minimize(context, 10.0, 300)
        positions = context.getState(getPositions=True).getPositions(
            asNumpy=True).value_in_unit(mmunit.nanometer)
    return positions


# --------------------------------------------------------------------------
# tests
# --------------------------------------------------------------------------
@pytest.mark.parametrize('name', list(CASES))
def test_parametric_equals_per_lambda(name):
    """Every force group and the forces agree at every lambda, in a fresh
    Context and in one Context moved with set_evb_lambda."""
    builder, steps, _, positions = _case(name)
    positions = _test_positions(steps, positions)
    for step, (old, new) in enumerate(steps):
        assert list(old) == list(new) == LAMBDAS
        reused = _context(copy.deepcopy(new[LAMBDAS[-1]]))
        for lam in LAMBDAS:
            label = f"{name} step {step} lambda {lam}"
            reference = _evaluate(_context(old[lam]), positions)
            _assert_same(reference, _evaluate(_context(new[lam]), positions),
                         label + " (fresh)")
            set_evb_lambda(reused, lam)
            _assert_same(reference, _evaluate(reused, positions),
                         label + " (set_evb_lambda)")


def test_parametric_system_structure():
    """One λ-independent System per step: copies differ only in the
    parameter defaults, the NonbondedForce carries offsets, and the moved
    1-4 exceptions are zero in the NonbondedForce."""
    _, steps, _, _ = _case('petase_whole')
    old, new = steps[0]
    xml = {
        lam: re.sub(r'<Parameter default="[^"]*" name="evb_lambda"/>', '',
                    mm.XmlSerializer.serialize(system))
        for lam, system in new.items()
    }
    assert len(set(xml.values())) == 1
    system = new[0.5]
    for force in system.getForces():
        if hasattr(force, 'getNumGlobalParameters'):
            for i in range(force.getNumGlobalParameters()):
                if force.getGlobalParameterName(i) == EVB_LAMBDA:
                    assert force.getGlobalParameterDefaultValue(i) == 0.5
    nb = [f for f in system.getForces() if isinstance(f, mm.NonbondedForce)][0]
    assert nb.getNumParticleParameterOffsets() > 0
    moved = [f for f in system.getForces()
             if f.getName() == "Reaction 1-4 exceptions"]
    assert len(moved) == 1 and moved[0].getNumBonds() > 0
    pairs = {tuple(sorted(moved[0].getBondParameters(i)[:2]))
             for i in range(moved[0].getNumBonds())}
    for i in range(nb.getNumExceptions()):
        p1, p2, qq, _, eps = nb.getExceptionParameters(i)
        if tuple(sorted((p1, p2))) in pairs:
            assert qq.value_in_unit(mmunit.elementary_charge**2) == 0.0
            assert eps.value_in_unit(mmunit.kilojoule_per_mole) == 0.0
    # the same number of exceptions (exclusions kept) as the per-lambda path
    nb_old = [f for f in old[0.5].getForces()
              if isinstance(f, mm.NonbondedForce)][0]
    assert nb.getNumExceptions() == nb_old.getNumExceptions()


def test_set_evb_lambda_keeps_defaults_consistent():
    """After set_evb_lambda a new Context can be made from the Context's
    System (OpenMM refuses forces with different defaults of one name), and
    it is at the new lambda."""
    _, steps, _, positions = _case('ethanol_water')
    positions = _test_positions(steps, positions)
    old, new = steps[0]
    context = _context(copy.deepcopy(new[0.0]))
    set_evb_lambda(context, 0.71)
    clone = _context(copy.deepcopy(context.getSystem()))
    assert clone.getParameter(EVB_LAMBDA) == 0.71
    _assert_same(_evaluate(_context(old[0.71]), positions),
                 _evaluate(clone, positions), "clone")


def test_constrain_H_same_constraints():
    """EvbFepDriver._constrain_H_bonds constrains the same pairs at the same
    lengths in both kinds of system (parametric bonds are CustomBondForces)."""
    _, steps, _, _ = _case('ethanol_extras')
    old, new = steps[0]
    fep = EvbFepDriver(ostream=OutputStream(None))

    def constraints(system):
        system = fep._constrain_H_bonds(copy.deepcopy(system))
        result = {}
        for i in range(system.getNumConstraints()):
            p1, p2, length = system.getConstraintParameters(i)
            result[tuple(sorted((p1, p2)))] = length.value_in_unit(
                mmunit.nanometer)
        return result

    for lam in LAMBDAS:
        a, b = constraints(old[lam]), constraints(new[lam])
        assert a.keys() == b.keys() and len(a) > 0
        for pair in a:
            assert b[pair] == pytest.approx(a[pair], abs=1e-12), (lam, pair)


def test_keyword_build_matches():
    """build_systems with lambda_parametric: parametric λ systems and PES
    systems identical to those of a per-lambda build (the parametric step
    leaves the shared NonbondedForce fit for the PES build)."""
    built = {}
    for flag in (False, True):
        pair = EvbTestHelper.evb_ff_pair()
        builder = ReactionSystemBuilder(ostream=OutputStream(None))
        builder.water_model = 'cspce'
        with EvbTestHelper.evb_chdir_tmp():
            systems, _, positions = builder.build_systems(
                pair.reactant, pair.product, list(LAMBDAS),
                {"name": "vacuum", "temperature": 300.0,
                 "lambda_parametric": flag})
        built[flag] = systems
    positions = np.array(positions) * 0.1
    assert list(built[False]) == list(built[True])
    for key, system in built[False].items():
        parametric = any(
            f.getGlobalParameterName(i) == EVB_LAMBDA
            for f in built[True][key].getForces()
            if hasattr(f, 'getNumGlobalParameters')
            for i in range(f.getNumGlobalParameters()))
        assert parametric == (key not in ('reactant', 'product')), key
        _assert_same(_evaluate(_context(system), positions),
                     _evaluate(_context(built[True][key]), positions),
                     f"keyword build {key}")


def test_implicit_solvent_falls_back():
    """With an implicit solvent model the default lambda_parametric builds
    per-lambda systems, with a warning; _parametric_system itself refuses."""
    pair = EvbTestHelper.evb_ff_pair()
    builder = ReactionSystemBuilder(ostream=OutputStream(None))
    with EvbTestHelper.evb_chdir_tmp():
        systems, _, _ = builder.build_systems(
            pair.reactant, pair.product, list(LAMBDAS),
            {"name": "gb", "temperature": 300.0,
             "implicit_solvent_model": "obc2"})
    assert builder.lambda_parametric
    for lam in LAMBDAS:
        assert not any(
            f.getGlobalParameterName(i) == EVB_LAMBDA
            for f in systems[lam].getForces()
            if hasattr(f, 'getNumGlobalParameters')
            for i in range(f.getNumGlobalParameters()))
    with pytest.raises(Exception, match="implicit solvent"):
        builder._parametric_system(None, LAMBDAS, None, None)


@pytest.mark.parametrize('name', ['petase_whole', 'petase_cut',
                                  'ethanol_water'])
def test_fixed_lambda_system(name):
    """fixed_lambda_system gives the per-lambda NonbondedForce (particles and
    exceptions) and the same energies, without offsets or the moved 1-4
    force."""
    _, steps, _, positions = _case(name)
    positions = _test_positions(steps, positions)
    old, new = steps[0]
    for lam in (0.13, 0.71):
        fixed = fixed_lambda_system(new[lam])
        assert not [f for f in fixed.getForces()
                    if f.getName() == "Reaction 1-4 exceptions"]
        nb_new, nb_old = (
            [f for f in s.getForces() if isinstance(f, mm.NonbondedForce)][0]
            for s in (fixed, old[lam]))
        for i in range(nb_new.getNumParticleParameterOffsets()):
            assert nb_new.getParticleParameterOffset(i)[2:] == [0.0] * 3
        for get, count in (('getParticleParameters', nb_old.getNumParticles()),
                           ('getExceptionParameters',
                            nb_old.getNumExceptions())):
            for i in range(count):
                a = [v._value if hasattr(v, '_value') else v
                     for v in getattr(nb_old, get)(i)]
                b = [v._value if hasattr(v, '_value') else v
                     for v in getattr(nb_new, get)(i)]
                assert np.allclose(a, b, rtol=1e-12, atol=1e-12), (get, i)
        _assert_same(_evaluate(_context(old[lam]), positions),
                     _evaluate(_context(fixed), positions),
                     f"{name} fixed {lam}")
