"""
Tests of imhopping: the momenta after a surface hop, the reflection after a
frustrated hop, the translation-rotation projector, the effective
nonadiabatic coupling and the curvature-driven time-derivative coupling
(test T-U7 of the plan of the excited-state MSI). Pure arithmetic: no QM, no
database, no dynamics.

The rules are those of SHARC 4.1. The reference of several tests is a
transliteration of the Fortran of SHARC (github.com/sharc-md/sharc4, tag
v4.1, commit 8f11e3f5), written here with the loops and the order of
operations of the source (the functions sharc_... below, each with its
routine). SHARC itself is not installed and was not run: these tests compare
with the text of its source, not with its output.

Sections, one test class each:

1. TestProjector          the projector 1 - Q of the 'p' options.
2. TestHop                adjust_momentum: energy conservation, the frustration
                          thresholds, the momenta of the projected options,
                          the atom mask.
3. TestReflection         reflect_frustrated: the conditions k1, k2, k3 case by
                          case, the kinetic energy, the per-atom rule.
4. TestCouplings          effective_nac and the curvature-driven couplings.

Units of the constructed systems: atomic units (masses in electron masses,
velocities of thermal size, energies in Hartree). The tolerances are bounds
on rounding errors (a small multiple of the machine epsilon times the size of
the compared quantity); none is an acceptance threshold of a physical
quantity.
"""

import itertools
import math

import numpy as np
import pytest

from veloxchem.errorhandler import VeloxChemError
from veloxchem.imhopping import (EKINCORRECT_OPTIONS, REFLECT_FRUSTRATED_OPTIONS, adjust_momentum,
                                 reflect_frustrated, kinetic_energy, project_out_translation_rotation,
                                 translation_rotation_projector, effective_nac, curvature_tdc_from_energies,
                                 curvature_tdc_from_gradients)

EPS = np.finfo(float).eps
AMU = 1822.888486209

DIRECTIONAL = ('parallel_pvel', 'parallel_nac', 'parallel_diff', 'parallel_pnac', 'parallel_pdiff',
               'parallel_enac', 'parallel_penac')
PROJECTED = ('parallel_pvel', 'parallel_pnac', 'parallel_pdiff', 'parallel_penac')
UNPROJECTED_WITH_K = ('parallel_nac', 'parallel_diff', 'parallel_enac')


def system(seed, natoms=6):
    """
    A constructed system: masses of H, C, N and O atoms, coordinates of
    molecular size, velocities of thermal size and a vector K, all random.
    """

    rng = np.random.default_rng(seed)
    masses = rng.choice(np.array([1.00782503, 12.0, 14.0030740, 15.9949146]) * AMU, size=natoms)
    coordinates = rng.normal(scale=2.5, size=(natoms, 3)) + np.array([3.0, -1.0, 7.0])
    velocities = rng.normal(size=(natoms, 3)) * np.sqrt(1.0e-3 / masses)[:, None]
    direction = rng.normal(scale=0.05, size=(natoms, 3))

    return velocities, masses, coordinates, direction


def momenta(velocities, masses, coordinates):
    """
    The total linear and angular momentum.
    """

    p = masses[:, None] * velocities

    return p.sum(axis=0), np.cross(coordinates, p).sum(axis=0)


# ---------------------------------------------------------------------------------------------------------------------
# transliterations of the SHARC 4.1 source
# ---------------------------------------------------------------------------------------------------------------------


def sharc_available_ekin(veloc, nac, mass):
    """
    nuclear.F90, subroutine available_ekin.
    """

    sum_kk = 0.0
    sum_vk = 0.0
    for idir in range(3):
        sum_kk = sum_kk + 0.5 * sum(nac[iat, idir] * nac[iat, idir] / mass[iat] for iat in range(len(mass)))
        sum_vk = sum_vk + sum(nac[iat, idir] * veloc[iat, idir] for iat in range(len(mass)))

    return sum_kk, sum_vk


def sharc_hop_along(veloc, mass, hopping_direction, e_alpha, e_beta):
    """
    electronic.f90, the frustration test of ekincorrect 2-8, and nuclear.F90,
    Rescale_velocities, cases 2-8 of a hop. Etot - Ekin of the source is the
    potential energy of the current state, e_alpha. Returns (None, deltaE)
    for a frustrated hop.
    """

    sum_kk, sum_vk = sharc_available_ekin(veloc, hopping_direction, mass)
    delta_e = 4.0 * sum_kk * (e_alpha - e_beta) + sum_vk**2
    if delta_e < 0.0:
        return None, delta_e
    if sum_vk < 0.0:
        factor = (sum_vk + math.sqrt(delta_e)) / 2.0 / sum_kk
    else:
        factor = (sum_vk - math.sqrt(delta_e)) / 2.0 / sum_kk
    new = veloc.copy()
    for i in range(3):
        new[:, i] = veloc[:, i] - factor * hopping_direction[:, i] / mass[:]

    return new, delta_e


def sharc_hop_parallel_vel(veloc, mass, mask, e_alpha, e_beta):
    """
    electronic.f90, the frustration test of ekincorrect 1, and nuclear.F90,
    Rescale_velocities, case 1 of a hop. Returns None for a frustrated hop.
    """

    ekin_masked = 0.0
    for i in range(len(mass)):
        if mask[i]:
            ekin_masked = ekin_masked + 0.5 * mass[i] * sum(veloc[i, :]**2)
    emax = e_alpha + ekin_masked
    if e_beta > emax:
        return None
    ekin_new = e_alpha + ekin_masked - e_beta
    factor = math.sqrt(ekin_new / ekin_masked)
    new = veloc.copy()
    for i in range(len(mass)):
        if mask[i]:
            new[i, :] = veloc[i, :] * factor

    return new


def sharc_reflect(veloc, mass, nac, g_diag, g_frust, delta_v):
    """
    nuclear.F90, subroutines reflect_nac (delta_v False) and reflect_deltaV
    (delta_v True). Returns the velocities and whether they were reflected.
    """

    mass_ad = np.repeat(mass[:, None], 3, axis=1)
    sum_fdiagk = np.sum(-g_diag * nac)
    sum_ffrustk = np.sum(-g_frust * nac)
    sum_pk = np.sum(mass_ad * veloc * nac)
    if delta_v:
        fulfilled = sum_ffrustk * sum_pk < 0
    else:
        fulfilled = (sum_fdiagk * sum_ffrustk < 0) and (sum_ffrustk * sum_pk < 0)
    new = veloc.copy()
    if fulfilled:
        for iat in range(len(mass)):
            factor = 2 * sum(veloc[iat, :] * nac[iat, :]) / sum(nac[iat, :] * nac[iat, :])
            new[iat, :] = veloc[iat, :] - factor * nac[iat, :]

    return new, bool(fulfilled)


def sharc_projector(geom):
    """
    qm.f90, subroutine compute_projection, for an inertia tensor that can be
    inverted, without its last step (elements below 1e-8 set to zero).
    """

    n = len(geom)
    sym = np.zeros((3, 3, 3))
    sym[0, 1, 2] = 1.0
    sym[0, 2, 1] = -1.0
    sym[1, 0, 2] = -1.0
    sym[1, 2, 0] = 1.0
    sym[2, 0, 1] = 1.0
    sym[2, 1, 0] = -1.0

    centroid = np.zeros(3)
    for iatom in range(n):
        for idir in range(3):
            centroid[idir] = centroid[idir] + geom[iatom, idir]
    centroid = centroid / n
    mgeom = geom - centroid

    momi = np.zeros((3, 3))
    for iatom in range(n):
        x, y, z = mgeom[iatom]
        momi[0, 0] += y * y + z * z
        momi[1, 1] += x * x + z * z
        momi[2, 2] += x * x + y * y
        momi[0, 1] -= x * y
        momi[0, 2] -= x * z
        momi[1, 2] -= y * z
    momi[1, 0] = momi[0, 1]
    momi[2, 0] = momi[0, 2]
    momi[2, 1] = momi[1, 2]
    invmomi = np.linalg.inv(momi)

    p = np.zeros((3 * n, 3 * n))
    for iatom in range(n):
        for jatom in range(n):
            for ic in range(3):
                for jc in range(3):
                    sumall = 0.0
                    for ia, ib, ja, jb in itertools.product(range(3), repeat=4):
                        if sym[ia, ib, ic] != 0 and sym[ja, jb, jc] != 0:
                            sumall = sumall + (sym[ia, ib, ic] * sym[ja, jb, jc] * invmomi[ia, ja] * mgeom[iatom, ib] *
                                               mgeom[jatom, jb])
                    p[3 * iatom + ic, 3 * jatom + jc] = sumall + (1.0 / n if ic == jc else 0.0)

    return np.eye(3 * n) - p


def rotation_matrix(seed):
    """
    A proper rotation.
    """

    q, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    if np.linalg.det(q) < 0.0:
        q[:, 0] *= -1.0

    return q


# ---------------------------------------------------------------------------------------------------------------------
# 1. the projector
# ---------------------------------------------------------------------------------------------------------------------


class TestProjector:

    @pytest.mark.parametrize('seed, natoms', [(1, 3), (2, 5), (3, 8)])
    def test_matches_the_formula_of_sharc(self, seed, natoms):

        _, _, coordinates, _ = system(seed, natoms)
        projector = translation_rotation_projector(coordinates)
        reference = sharc_projector(coordinates)

        assert projector.shape == (3 * natoms, 3 * natoms)
        assert np.max(np.abs(projector - reference)) < 1.0e-13

    @pytest.mark.parametrize('seed, natoms', [(1, 3), (2, 5), (3, 8)])
    def test_is_a_symmetric_projector_of_rank_3n_minus_6(self, seed, natoms):

        _, _, coordinates, _ = system(seed, natoms)
        projector = translation_rotation_projector(coordinates)

        assert np.max(np.abs(projector - projector.T)) < 1.0e-14
        assert np.max(np.abs(projector @ projector - projector)) < 1.0e-13
        assert abs(np.trace(projector) - (3 * natoms - 6)) < 1.0e-12

    @pytest.mark.parametrize('seed', [4, 5, 6])
    def test_matrix_and_function_agree(self, seed):

        _, _, coordinates, direction = system(seed)
        projector = translation_rotation_projector(coordinates)
        projected = project_out_translation_rotation(direction, coordinates)

        assert projected.shape == direction.shape
        assert np.max(np.abs(projector @ direction.reshape(-1) - projected.reshape(-1))) < 1.0e-15

    @pytest.mark.parametrize('seed', [7, 8, 9])
    def test_the_projected_vector_has_no_translation_and_no_rotation(self, seed):

        _, _, coordinates, direction = system(seed)
        projected = project_out_translation_rotation(direction, coordinates)
        scale = np.sum(np.abs(direction))
        radius = np.max(np.abs(coordinates))

        assert np.max(np.abs(projected.sum(axis=0))) < 20 * EPS * scale
        # about the origin of the coordinates, and so about any point (the sum of the vectors is zero)
        assert np.max(np.abs(np.cross(coordinates, projected).sum(axis=0))) < 50 * EPS * scale * radius

    def test_rigid_motions_are_removed_and_internal_vectors_kept(self):

        _, _, coordinates, direction = system(10)
        rng = np.random.default_rng(11)
        shift = rng.normal(size=3)
        omega = rng.normal(size=3)
        rigid = shift + np.cross(omega, coordinates)
        scale = np.max(np.abs(rigid))

        assert np.max(np.abs(project_out_translation_rotation(rigid, coordinates))) < 100 * EPS * scale

        internal = project_out_translation_rotation(direction, coordinates)
        again = project_out_translation_rotation(internal, coordinates)
        assert np.max(np.abs(again - internal)) < 20 * EPS * np.max(np.abs(direction))
        mixed = project_out_translation_rotation(internal + rigid, coordinates)
        assert np.max(np.abs(mixed - internal)) < 100 * EPS * scale

    def test_does_not_depend_on_the_origin(self):

        _, _, coordinates, direction = system(12)
        projected = project_out_translation_rotation(direction, coordinates)
        shifted = project_out_translation_rotation(direction, coordinates + np.array([40.0, -25.0, 13.0]))

        assert np.max(np.abs(shifted - projected)) < 1.0e-13 * np.max(np.abs(direction))

    def test_turns_with_the_molecule(self):

        _, _, coordinates, direction = system(13)
        rotation = rotation_matrix(14)
        projected = project_out_translation_rotation(direction, coordinates)
        turned = project_out_translation_rotation(direction @ rotation.T, coordinates @ rotation.T)

        assert np.max(np.abs(turned - projected @ rotation.T)) < 1.0e-13 * np.max(np.abs(direction))

    def test_linear_arrangement_along_a_general_axis(self):

        # SHARC treats a vanishing moment of inertia only along a Cartesian axis; the pseudo-inverse covers any axis
        axis = np.array([1.0, -2.0, 0.5]) / np.linalg.norm([1.0, -2.0, 0.5])
        coordinates = np.outer([-1.3, 0.2, 1.9, 3.4], axis) + np.array([0.3, 0.1, -0.7])
        direction = np.random.default_rng(15).normal(size=(4, 3))
        projected = project_out_translation_rotation(direction, coordinates)
        projector = translation_rotation_projector(coordinates)

        assert np.all(np.isfinite(projected))
        assert np.max(np.abs(projected.sum(axis=0))) < 1.0e-14
        assert np.max(np.abs(np.cross(coordinates, projected).sum(axis=0))) < 1.0e-13
        # a linear molecule has two rotations: rank 3N - 5
        assert abs(np.trace(projector) - (3 * 4 - 5)) < 1.0e-12
        assert np.max(np.abs(projector @ projector - projector)) < 1.0e-13

    def test_linear_arrangements_in_any_orientation(self):

        rng = np.random.default_rng(17)
        for _ in range(200):
            natoms = int(rng.integers(2, 6))
            axis = rng.normal(size=3)
            axis /= np.linalg.norm(axis)
            coordinates = np.outer(rng.normal(scale=3.0, size=natoms), axis) + rng.normal(scale=5.0, size=3)
            direction = rng.normal(size=(natoms, 3))
            projected = project_out_translation_rotation(direction, coordinates)
            centred = coordinates - coordinates.mean(axis=0)

            assert np.max(np.abs(projected.sum(axis=0))) < 1.0e-13
            assert np.max(np.abs(np.cross(centred, projected).sum(axis=0))) < 1.0e-12
            # the rotation about the line is not removed (there is none): 3N - 5 directions are left
            assert abs(np.trace(translation_rotation_projector(coordinates)) - (3 * natoms - 5)) < 1.0e-11
            again = project_out_translation_rotation(projected, coordinates)
            assert np.max(np.abs(again - projected)) < 1.0e-12

    def test_a_slightly_bent_molecule_has_three_rotations(self):

        coordinates = np.array([[0.0, 0.0, -2.2], [0.0, 0.0, 0.0], [0.0, 2.0e-3, 2.2]])
        assert abs(np.trace(translation_rotation_projector(coordinates)) - 3) < 1.0e-9
        coordinates[2, 1] = 0.0
        assert abs(np.trace(translation_rotation_projector(coordinates)) - 4) < 1.0e-12

    def test_atoms_at_one_point_have_no_rotation(self):

        direction = np.array([[0.3, -0.1, 0.7]])
        projected = project_out_translation_rotation(direction, np.array([[1.0, 2.0, 3.0]]))
        assert np.array_equal(projected, np.zeros((1, 3)))

    def test_refuses_wrong_shapes(self):

        _, _, coordinates, direction = system(16)
        with pytest.raises(VeloxChemError, match='shape'):
            project_out_translation_rotation(direction[:-1], coordinates)
        with pytest.raises(VeloxChemError, match='shape'):
            translation_rotation_projector(coordinates.reshape(-1))


# ---------------------------------------------------------------------------------------------------------------------
# 2. the hop
# ---------------------------------------------------------------------------------------------------------------------


class TestHop:

    def test_the_options_are_those_of_sharc(self):

        # input.F90 of SHARC 4.1, keyword 'ekincorrect' (codes 0-8)
        assert EKINCORRECT_OPTIONS == ('none', 'parallel_vel', 'parallel_pvel', 'parallel_nac', 'parallel_diff',
                                       'parallel_pnac', 'parallel_pdiff', 'parallel_enac', 'parallel_penac')

    def test_none_changes_nothing_and_frustrates_nothing(self):

        velocities, masses, coordinates, direction = system(20)
        result = adjust_momentum(velocities, masses, coordinates, 0.0, 1.0e3, direction, 'none')

        assert result.accepted
        assert np.array_equal(result.velocities, velocities)
        assert result.factor is None and result.direction is None

    @pytest.mark.parametrize('seed', [21, 22, 23])
    @pytest.mark.parametrize('gap_in_ekin', [-3.0, -0.4, 0.0, 0.3, 0.999])
    def test_parallel_vel_conserves_the_total_energy(self, seed, gap_in_ekin):

        velocities, masses, coordinates, _ = system(seed)
        ekin = kinetic_energy(velocities, masses)
        e_alpha = -94.61
        e_beta = e_alpha + gap_in_ekin * ekin
        result = adjust_momentum(velocities, masses, None, e_alpha, e_beta, None, 'parallel_vel')

        assert result.accepted
        total_before = ekin + e_alpha
        total_after = kinetic_energy(result.velocities, masses) + e_beta
        # the rounding of the energies of size |E_alpha| limits the comparison
        assert abs(total_after - total_before) <= 4 * EPS * abs(e_alpha)
        # the velocities keep their direction
        assert np.allclose(result.velocities, result.factor * velocities, rtol=0.0, atol=0.0)
        assert result.factor == pytest.approx(math.sqrt(1.0 - gap_in_ekin), rel=1.0e-9)
        reference = sharc_hop_parallel_vel(velocities, masses, np.ones(len(masses), dtype=bool), e_alpha, e_beta)
        assert np.max(np.abs(result.velocities - reference)) <= 4 * EPS * np.max(np.abs(reference))

    @pytest.mark.parametrize('seed', [24, 25])
    def test_parallel_vel_is_frustrated_exactly_above_the_total_energy(self, seed):

        velocities, masses, _, _ = system(seed)
        ekin = kinetic_energy(velocities, masses)

        # E_alpha = 0: the total energy is the kinetic energy, without rounding
        below = adjust_momentum(velocities, masses, None, 0.0, ekin * (1.0 - 1.0e-12), None, 'parallel_vel')
        equal = adjust_momentum(velocities, masses, None, 0.0, ekin, None, 'parallel_vel')
        above = adjust_momentum(velocities, masses, None, 0.0, ekin * (1.0 + 1.0e-12), None, 'parallel_vel')

        assert below.accepted and below.factor > 0.0
        # E_beta = E_tot is not frustrated (SHARC: frustrated if E_beta > E_tot): the atoms stop
        assert equal.accepted and equal.factor == 0.0
        assert np.array_equal(equal.velocities, np.zeros_like(velocities))
        assert not above.accepted
        assert above.factor is None
        assert np.array_equal(above.velocities, velocities)

    def test_parallel_vel_with_an_atom_mask(self):

        velocities, masses, _, _ = system(26)
        mask = np.array([True, False, True, True, False, True])
        ekin = kinetic_energy(velocities, masses)
        ekin_masked = kinetic_energy(velocities, masses, mask)
        assert 0.0 < ekin_masked < ekin

        result = adjust_momentum(velocities, masses, None, 0.0, 0.5 * ekin_masked, None, 'parallel_vel',
                                 atom_mask=mask)
        assert result.accepted
        assert np.array_equal(result.velocities[~mask], velocities[~mask])
        assert np.allclose(result.velocities[mask], result.factor * velocities[mask], rtol=0.0, atol=0.0)
        total_after = kinetic_energy(result.velocities, masses) + 0.5 * ekin_masked
        assert abs(total_after - ekin) <= 8 * EPS * ekin
        reference = sharc_hop_parallel_vel(velocities, masses, mask, 0.0, 0.5 * ekin_masked)
        assert np.max(np.abs(result.velocities - reference)) <= 4 * EPS * np.max(np.abs(reference))

        # only the kinetic energy of the masked atoms is available
        gap = 0.5 * (ekin_masked + ekin)
        assert not adjust_momentum(velocities, masses, None, 0.0, gap, None, 'parallel_vel', atom_mask=mask).accepted
        assert adjust_momentum(velocities, masses, None, 0.0, gap, None, 'parallel_vel').accepted

    def test_parallel_vel_with_atoms_at_rest(self):

        velocities, masses, _, _ = system(27)
        at_rest = np.zeros_like(velocities)

        assert not adjust_momentum(at_rest, masses, None, 0.0, 1.0e-6, None, 'parallel_vel').accepted
        same = adjust_momentum(at_rest, masses, None, 0.25, 0.25, None, 'parallel_vel')
        assert same.accepted and np.array_equal(same.velocities, at_rest)
        with pytest.raises(VeloxChemError, match='at rest'):
            adjust_momentum(at_rest, masses, None, 0.0, -1.0e-6, None, 'parallel_vel')

    @pytest.mark.parametrize('option', DIRECTIONAL)
    @pytest.mark.parametrize('seed', [30, 31, 32, 33])
    @pytest.mark.parametrize('gap_in_threshold', [-25.0, -1.0, -1.0e-6, 0.0, 1.0e-6, 0.5, 0.999999])
    def test_directional_hops_conserve_the_total_energy(self, option, seed, gap_in_threshold):

        velocities, masses, coordinates, direction = system(seed)
        probe = adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, direction, option)
        # the largest gap E_beta - E_alpha of an allowed hop along this vector: b^2 / (4 a)
        threshold = probe.b**2 / (4.0 * probe.a)
        e_alpha = -94.61
        e_beta = e_alpha + gap_in_threshold * threshold
        result = adjust_momentum(velocities, masses, coordinates, e_alpha, e_beta, direction, option)

        assert result.accepted
        ekin = kinetic_energy(velocities, masses)
        total_before = ekin + e_alpha
        total_after = kinetic_energy(result.velocities, masses) + e_beta
        assert abs(total_after - total_before) <= 4 * EPS * abs(e_alpha)
        # without the large E_alpha: the change of the kinetic energy is the gap, to the rounding of the kinetic energy
        gap = e_beta - e_alpha
        change = kinetic_energy(result.velocities, masses) - ekin
        assert abs(change + gap) <= 32 * EPS * max(ekin, abs(gap))
        # the momentum of every atom changes along K: dp_i = -f K_i
        dp = masses[:, None] * (result.velocities - velocities)
        assert np.max(np.abs(dp + result.factor * result.direction)) <= 8 * EPS * np.max(np.abs(masses[:, None] *
                                                                                              velocities))

    @pytest.mark.parametrize('option', DIRECTIONAL)
    @pytest.mark.parametrize('seed', [34, 35, 36])
    def test_directional_hops_are_frustrated_exactly_when_delta_is_negative(self, option, seed):

        velocities, masses, coordinates, direction = system(seed)
        probe = adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, direction, option)
        threshold = probe.b**2 / (4.0 * probe.a)
        assert threshold > 0.0
        assert threshold < kinetic_energy(velocities, masses)

        below = adjust_momentum(velocities, masses, coordinates, 0.0, threshold * (1.0 - 1.0e-12), direction, option)
        above = adjust_momentum(velocities, masses, coordinates, 0.0, threshold * (1.0 + 1.0e-12), direction, option)

        assert below.accepted and below.delta > 0.0
        assert not above.accepted and above.delta < 0.0
        assert above.factor is None
        assert np.array_equal(above.velocities, velocities)
        assert below.delta == pytest.approx(1.0e-12 * probe.b**2, rel=1.0e-3)
        assert above.delta == pytest.approx(-1.0e-12 * probe.b**2, rel=1.0e-3)

    def test_without_motion_along_k(self):

        # velocities along x, K along y and z: b = 0 exactly, no kinetic energy is available along K
        velocities, masses, _, direction = system(39)
        velocities[:, 1:] = 0.0
        direction[:, 0] = 0.0

        same = adjust_momentum(velocities, masses, None, 0.5, 0.5, direction, 'parallel_nac')
        assert same.b == 0.0 and same.delta == 0.0
        # delta = 0 is not frustrated (SHARC: frustrated if deltaE < 0)
        assert same.accepted and same.factor == 0.0
        assert np.array_equal(same.velocities, velocities)

        up = adjust_momentum(velocities, masses, None, 0.5, 0.5 + 1.0e-12, direction, 'parallel_nac')
        assert not up.accepted and up.delta < 0.0

        e_beta = 0.5 - 1.0e-4
        down = adjust_momentum(velocities, masses, None, 0.5, e_beta, direction, 'parallel_nac')
        assert down.accepted
        ekin = kinetic_energy(velocities, masses)
        assert abs(kinetic_energy(down.velocities, masses) - ekin - (0.5 - e_beta)) <= 16 * EPS * ekin
        # the released energy goes into the motion along K only
        assert np.array_equal(down.velocities[:, 0], velocities[:, 0])

    @pytest.mark.parametrize('option', DIRECTIONAL)
    def test_directional_hops_follow_the_source_of_sharc(self, option):

        rng = np.random.default_rng(37)
        accepted = 0
        frustrated = 0
        negative_b = 0
        for seed in range(40, 100):
            velocities, masses, coordinates, direction = system(seed, natoms=int(rng.integers(2, 9)))
            # the vector SHARC hands to its routine
            if option == 'parallel_pvel':
                vector = project_out_translation_rotation(velocities, coordinates)
            elif option in PROJECTED:
                vector = project_out_translation_rotation(direction, coordinates)
            else:
                vector = direction
            if seed % 2:
                # the directional rule does not depend on the sign of K; b < 0 takes the other branch of the source
                direction = -direction
                vector = -vector if option != 'parallel_pvel' else vector
            ekin = kinetic_energy(velocities, masses)
            e_alpha = float(rng.normal())
            e_beta = e_alpha + float(rng.uniform(-0.5, 0.5)) * ekin
            result = adjust_momentum(velocities, masses, coordinates, e_alpha, e_beta, direction, option)
            reference, delta = sharc_hop_along(velocities, masses, vector, e_alpha, e_beta)

            assert result.delta == pytest.approx(delta, rel=1.0e-12, abs=1.0e-30)
            assert result.accepted == (delta >= 0.0)
            assert result.accepted == (reference is not None)
            if reference is None:
                frustrated += 1
                assert np.array_equal(result.velocities, velocities)
            else:
                accepted += 1
                negative_b += int(result.b < 0.0)
                assert np.max(np.abs(result.velocities - reference)) <= 64 * EPS * np.max(np.abs(velocities))

        # the constructed cases cover both outcomes and, where the option allows it, both signs of b
        assert accepted > 10 and frustrated > 3
        if option != 'parallel_pvel':
            assert 3 < negative_b < accepted - 3

    @pytest.mark.parametrize('option', DIRECTIONAL)
    @pytest.mark.parametrize('sign', [1.0, -1.0])
    def test_the_root_of_the_smaller_change_is_taken(self, option, sign):

        velocities, masses, coordinates, direction = system(38)
        direction = sign * direction

        # no gap: nothing changes (the other root would reverse the motion along K)
        same = adjust_momentum(velocities, masses, coordinates, -3.0, -3.0, direction, option)
        assert same.accepted and same.factor == 0.0
        assert np.array_equal(same.velocities, velocities)

        probe = adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, direction, option)
        result = adjust_momentum(velocities, masses, coordinates, 0.0, 0.3 * probe.b**2 / (4.0 * probe.a), direction,
                                 option)
        other = result.b / result.a - result.factor
        assert abs(result.factor) < abs(other)
        # the motion along K keeps its sense
        after = float(np.sum(result.velocities * result.direction))
        assert after * result.b > 0.0

    @pytest.mark.parametrize('option', PROJECTED)
    @pytest.mark.parametrize('seed', [50, 51, 52, 53])
    @pytest.mark.parametrize('gap_in_threshold', [-8.0, 0.6])
    def test_projected_options_keep_the_linear_and_the_angular_momentum(self, option, seed, gap_in_threshold):

        velocities, masses, coordinates, direction = system(seed)
        probe = adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, direction, option)
        gap = gap_in_threshold * probe.b**2 / (4.0 * probe.a)
        result = adjust_momentum(velocities, masses, coordinates, 0.0, gap, direction, option)
        assert result.accepted and result.factor != 0.0

        dp = masses[:, None] * (result.velocities - velocities)
        size = np.sum(np.abs(dp))
        assert size > 0.0
        radius = np.max(np.abs(coordinates))
        assert np.max(np.abs(dp.sum(axis=0))) <= 32 * EPS * np.sum(np.abs(masses[:, None] * velocities))
        assert np.max(np.abs(np.cross(coordinates, dp).sum(axis=0))) <= 64 * EPS * radius * np.sum(
            np.abs(masses[:, None] * velocities))
        # the same with the momenta themselves
        linear_before, angular_before = momenta(velocities, masses, coordinates)
        linear_after, angular_after = momenta(result.velocities, masses, coordinates)
        assert np.max(np.abs(linear_after - linear_before)) <= 1.0e-12 * size
        assert np.max(np.abs(angular_after - angular_before)) <= 1.0e-12 * size * radius

    @pytest.mark.parametrize('option', UNPROJECTED_WITH_K)
    def test_unprojected_vectors_change_the_total_momenta(self, option):

        # the counterpart of the test above: a general K without projection moves the centre of mass and turns
        # the molecule (the reason the manual recommends the projected vectors)
        velocities, masses, coordinates, direction = system(54)
        probe = adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, direction, option)
        result = adjust_momentum(velocities, masses, coordinates, 0.0, 0.6 * probe.b**2 / (4.0 * probe.a), direction,
                                 option)
        dp = masses[:, None] * (result.velocities - velocities)
        size = np.sum(np.abs(dp))

        assert np.max(np.abs(dp.sum(axis=0))) > 1.0e-3 * size
        assert np.max(np.abs(np.cross(coordinates - coordinates.mean(axis=0), dp).sum(axis=0))) > 1.0e-3 * size

    def test_parallel_pvel_uses_the_projected_velocity(self):

        velocities, masses, coordinates, direction = system(55)
        expected = project_out_translation_rotation(velocities, coordinates)
        probe = adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, None, 'parallel_pvel')
        gap = 0.4 * probe.b**2 / (4.0 * probe.a)
        result = adjust_momentum(velocities, masses, coordinates, 0.0, gap, None, 'parallel_pvel')
        with_direction = adjust_momentum(velocities, masses, coordinates, 0.0, gap, direction, 'parallel_pvel')

        assert np.array_equal(result.direction, expected)
        assert np.array_equal(with_direction.velocities, result.velocities)
        # it is not a scaling of the velocities: parallel_vel gives other velocities for the same gap
        scaled = adjust_momentum(velocities, masses, coordinates, 0.0, gap, None, 'parallel_vel')
        assert np.max(np.abs(scaled.velocities - result.velocities)) > 1.0e-3 * np.max(np.abs(velocities))
        # the kinetic energy along the projected velocity is less than the kinetic energy
        assert probe.b**2 / (4.0 * probe.a) < kinetic_energy(velocities, masses)

    @pytest.mark.parametrize('option', DIRECTIONAL)
    def test_projected_options_need_and_use_the_coordinates(self, option):

        velocities, masses, coordinates, direction = system(56)
        if option in PROJECTED:
            with pytest.raises(VeloxChemError, match='coordinates'):
                adjust_momentum(velocities, masses, None, 0.0, 0.0, direction, option)
            vector = velocities if option == 'parallel_pvel' else direction
            result = adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, direction, option)
            assert np.array_equal(result.direction, project_out_translation_rotation(vector, coordinates))
        else:
            result = adjust_momentum(velocities, masses, None, 0.0, 0.0, direction, option)
            assert np.array_equal(result.direction, direction)

    @pytest.mark.parametrize('option', [o for o in DIRECTIONAL if o != 'parallel_pvel'])
    def test_the_length_and_the_sign_of_k_do_not_matter(self, option):

        velocities, masses, coordinates, direction = system(57)
        probe = adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, direction, option)
        gap = -2.0 * probe.b**2 / (4.0 * probe.a)
        result = adjust_momentum(velocities, masses, coordinates, 0.0, gap, direction, option)
        scale = np.max(np.abs(velocities))
        for factor in (7.3, 1.0e-4, -1.0, -250.0):
            other = adjust_momentum(velocities, masses, coordinates, 0.0, gap, factor * direction, option)
            assert other.accepted
            assert np.max(np.abs(other.velocities - result.velocities)) <= 64 * EPS * scale

    def test_the_arguments_are_checked_and_not_changed(self):

        velocities, masses, coordinates, direction = system(58)
        copies = [array.copy() for array in (velocities, masses, coordinates, direction)]
        result = adjust_momentum(velocities, masses, coordinates, 0.0, -1.0e-4, direction, 'parallel_pnac')
        assert result.accepted and result.velocities is not velocities
        for array, copy in zip((velocities, masses, coordinates, direction), copies):
            assert np.array_equal(array, copy)

        with pytest.raises(VeloxChemError, match='unknown option'):
            adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, direction, 'parallel_gradient')
        with pytest.raises(VeloxChemError, match='unknown option'):
            adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, direction, 'delV_nac')
        with pytest.raises(VeloxChemError, match='needs the vector K'):
            adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, None, 'parallel_nac')
        with pytest.raises(VeloxChemError, match='K must have the shape'):
            adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, direction[:-1], 'parallel_diff')
        with pytest.raises(VeloxChemError, match='K is zero'):
            adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, np.zeros_like(direction), 'parallel_enac')
        with pytest.raises(VeloxChemError, match='velocities'):
            adjust_momentum(velocities.reshape(-1), masses, coordinates, 0.0, 0.0, direction, 'parallel_nac')
        with pytest.raises(VeloxChemError, match='masses'):
            adjust_momentum(velocities, masses[:-1], coordinates, 0.0, 0.0, direction, 'parallel_nac')
        with pytest.raises(VeloxChemError, match='masses'):
            adjust_momentum(velocities, -masses, coordinates, 0.0, 0.0, direction, 'parallel_nac')
        with pytest.raises(VeloxChemError, match='coordinates'):
            adjust_momentum(velocities, masses, coordinates[:-1], 0.0, 0.0, direction, 'parallel_nac')
        with pytest.raises(VeloxChemError, match='atom_mask'):
            adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, None, 'parallel_vel', atom_mask=[True, False])


# ---------------------------------------------------------------------------------------------------------------------
# 3. the reflection after a frustrated hop
# ---------------------------------------------------------------------------------------------------------------------

REFLECT_WITH_K = [option for option in REFLECT_FRUSTRATED_OPTIONS if option not in ('none', 'parallel_vel')]
REFLECT_GIVEN_K = [option for option in REFLECT_WITH_K if not option.endswith('vel')]


def reflection_case(option, seed, sign1, sign2, sign3):
    """
    Velocities, masses, coordinates, the vector K and the two gradients of a
    constructed frustrated hop with the given signs of k1 = F_alpha . K,
    k2 = F_target . K and k3 = sum M v . K (0 gives exactly zero), where K is
    the vector the option acts along. Options along the velocity: k3 > 0
    always, sign3 is not used.
    """

    velocities, masses, coordinates, direction = system(seed)
    vector_name = option.split('_', 1)[1]
    if vector_name.endswith('vel'):
        vector = velocities.copy()
    else:
        vector = direction
    if vector_name.startswith('p'):
        vector = project_out_translation_rotation(vector, coordinates)

    if not vector_name.endswith('vel'):
        # velocities with the wanted momentum along the vector: remove the part along it, then add the wanted one
        along = vector / masses[:, None]
        norm = float(np.sum(masses[:, None] * along * vector))
        velocities = velocities - float(np.sum(masses[:, None] * velocities * vector)) / norm * along
        if sign3 == 0:
            # the rest is zero to rounding only: exact zero needs a vector of one atom and a velocity normal to it
            vector = np.zeros_like(vector)
            vector[0] = [0.0, 0.0, 0.3]
            velocities[0, 2] = 0.0
            direction = vector
            assert not vector_name.startswith('p')
        else:
            velocities = velocities + sign3 * 0.7 * np.sqrt(1.0e-3 / norm) * along

    rng = np.random.default_rng(seed + 1000)
    normal = rng.normal(size=vector.shape)
    normal = normal - float(np.sum(normal * vector)) / float(np.sum(vector * vector)) * vector
    # gradients: force = -gradient; the part along the vector fixes the sign, the part normal to it is free
    gradient_alpha = -sign1 * 0.02 * vector / np.sqrt(np.sum(vector**2)) + (0.01 * normal if sign1 != 0 else 0.0)
    gradient_target = -sign2 * 0.03 * vector / np.sqrt(np.sum(vector**2)) + (0.01 * normal if sign2 != 0 else 0.0)
    if sign1 == 0:
        gradient_alpha = np.zeros_like(vector)
    if sign2 == 0:
        gradient_target = np.zeros_like(vector)

    return velocities, masses, coordinates, direction, gradient_alpha, gradient_target, vector


class TestReflection:

    def test_the_options_are_those_of_sharc(self):

        # input.F90 of SHARC 4.1, keyword 'reflect_frustrated' (codes 0-8 and 91-98)
        assert REFLECT_FRUSTRATED_OPTIONS == (
            'none', 'parallel_vel', 'parallel_pvel', 'parallel_nac', 'parallel_diff', 'parallel_pnac',
            'parallel_pdiff', 'parallel_enac', 'parallel_penac', 'delV_vel', 'delV_pvel', 'delV_nac', 'delV_diff',
            'delV_pnac', 'delV_pdiff', 'delV_enac', 'delV_penac')

    def test_none_changes_nothing(self):

        velocities, masses, coordinates, direction = system(60)
        result = reflect_frustrated(velocities, masses, coordinates, None, None, direction, 'none')

        assert not result.reflected
        assert np.array_equal(result.velocities, velocities)

    def test_parallel_vel_reverses_the_velocities_without_a_condition(self):

        velocities, masses, coordinates, direction = system(61)
        result = reflect_frustrated(velocities, masses, None, None, None, None, 'parallel_vel')
        assert result.reflected
        assert np.array_equal(result.velocities, -velocities)
        assert result.k1 is None and result.k2 is None and result.k3 is None

        # whatever the gradients are
        for sign in (1.0, -1.0):
            other = reflect_frustrated(velocities, masses, coordinates, sign * direction, -sign * direction, None,
                                       'parallel_vel')
            assert np.array_equal(other.velocities, -velocities)

        mask = np.array([False, True, True, False, False, True])
        masked = reflect_frustrated(velocities, masses, None, None, None, None, 'parallel_vel', atom_mask=mask)
        assert np.array_equal(masked.velocities[mask], -velocities[mask])
        assert np.array_equal(masked.velocities[~mask], velocities[~mask])

    @pytest.mark.parametrize('option', REFLECT_GIVEN_K)
    @pytest.mark.parametrize('sign1, sign2, sign3', list(itertools.product((1, -1), repeat=3)))
    def test_the_conditions_case_by_case(self, option, sign1, sign2, sign3):

        velocities, masses, coordinates, direction, gradient_alpha, gradient_target, vector = reflection_case(
            option, 62, sign1, sign2, sign3)
        result = reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, direction,
                                    option)

        # the three scalar products have the constructed signs
        assert np.sign(result.k1) == sign1
        assert np.sign(result.k2) == sign2
        assert np.sign(result.k3) == sign3
        assert result.k1 == pytest.approx(float(np.sum(-gradient_alpha * vector)), rel=1.0e-12)
        assert result.k2 == pytest.approx(float(np.sum(-gradient_target * vector)), rel=1.0e-12)
        assert result.k3 == pytest.approx(float(np.sum(masses[:, None] * velocities * vector)), rel=1.0e-12)

        if option.startswith('parallel'):
            # reflect_nac: the forces of the two states along K point against each other, and the force of the
            # target state points against the momentum along K
            expected = (sign1 * sign2 < 0) and (sign2 * sign3 < 0)
            assert expected == ((sign1, sign2, sign3) in [(1, -1, 1), (-1, 1, -1)])
        else:
            # reflect_deltaV: only the force of the target state against the momentum; k1 plays no role
            expected = sign2 * sign3 < 0
            assert expected == ((sign2, sign3) in [(-1, 1), (1, -1)])
        assert result.reflected == expected

        reference, fulfilled = sharc_reflect(velocities, masses, vector, gradient_alpha, gradient_target,
                                             option.startswith('delV'))
        assert fulfilled == expected
        assert np.max(np.abs(result.velocities - reference)) <= 16 * EPS * np.max(np.abs(velocities))
        if not expected:
            assert np.array_equal(result.velocities, velocities)

    @pytest.mark.parametrize('option', ['parallel_nac', 'parallel_diff', 'parallel_enac', 'delV_nac', 'delV_diff',
                                        'delV_enac'])
    @pytest.mark.parametrize('sign1, sign2, sign3', [(0, -1, 1), (0, 1, -1), (1, 0, 1), (-1, 0, -1), (1, -1, 0),
                                                     (-1, 1, 0)])
    def test_a_scalar_product_of_zero(self, option, sign1, sign2, sign3):

        velocities, masses, coordinates, direction, gradient_alpha, gradient_target, _ = reflection_case(
            option, 63, sign1, sign2, sign3)
        result = reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, direction,
                                    option)

        assert (result.k1, result.k2, result.k3)[(sign1, sign2, sign3).index(0)] == 0.0
        # the conditions are strict (< 0). k1 = 0 stops only the 'parallel' rule: 'delV' does not use k1
        expected = option.startswith('delV') and sign1 == 0
        assert result.reflected == expected
        if not expected:
            assert np.array_equal(result.velocities, velocities)

    @pytest.mark.parametrize('option', ['parallel_pvel', 'delV_vel', 'delV_pvel'])
    @pytest.mark.parametrize('sign1, sign2', list(itertools.product((1, -1), repeat=2)))
    def test_the_conditions_of_the_velocity_options(self, option, sign1, sign2):

        velocities, masses, coordinates, _, gradient_alpha, gradient_target, vector = reflection_case(
            option, 64, sign1, sign2, 1)
        result = reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, None, option)

        # along the velocity k3 is (twice) a kinetic energy: positive
        assert result.k3 > 0.0
        assert np.sign(result.k1) == sign1 and np.sign(result.k2) == sign2
        if option.startswith('parallel'):
            expected = sign1 > 0 and sign2 < 0
        else:
            expected = sign2 < 0
        assert result.reflected == expected

        reference, fulfilled = sharc_reflect(velocities, masses, vector, gradient_alpha, gradient_target,
                                             option.startswith('delV'))
        assert fulfilled == expected
        assert np.max(np.abs(result.velocities - reference)) <= 16 * EPS * np.max(np.abs(velocities))
        if expected and option == 'delV_vel':
            # the reflection of every atom about its own velocity: all velocities reversed
            assert np.max(np.abs(result.velocities + velocities)) <= 4 * EPS * np.max(np.abs(velocities))

    @pytest.mark.parametrize('option', REFLECT_FRUSTRATED_OPTIONS)
    @pytest.mark.parametrize('seed', [65, 66, 67])
    def test_every_reflection_keeps_the_kinetic_energy(self, option, seed):

        if option in ('none', 'parallel_vel'):
            velocities, masses, coordinates, direction = system(seed)
            gradient_alpha = gradient_target = None
        else:
            velocities, masses, coordinates, direction, gradient_alpha, gradient_target, _ = reflection_case(
                option, seed, 1, -1, 1)
        result = reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, direction,
                                    option)

        assert result.reflected == (option != 'none')
        ekin = kinetic_energy(velocities, masses)
        assert abs(kinetic_energy(result.velocities, masses) - ekin) <= 8 * EPS * ekin
        # more than that: every atom keeps its speed
        before = np.sqrt(np.sum(velocities**2, axis=1))
        after = np.sqrt(np.sum(result.velocities**2, axis=1))
        assert np.max(np.abs(after - before)) <= 8 * EPS * np.max(before)
        if option != 'none':
            assert np.max(np.abs(result.velocities - velocities)) > 1.0e-3 * np.max(np.abs(velocities))

    @pytest.mark.parametrize('option', REFLECT_GIVEN_K)
    def test_the_reflection_is_per_atom(self, option):

        velocities, masses, coordinates, direction, gradient_alpha, gradient_target, vector = reflection_case(
            option, 68, 1, -1, 1)
        result = reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, direction,
                                    option)
        assert result.reflected
        assert np.array_equal(result.direction, vector)

        for atom in range(len(masses)):
            unit = vector[atom] / np.linalg.norm(vector[atom])
            along_before = float(velocities[atom] @ unit)
            along_after = float(result.velocities[atom] @ unit)
            scale = np.linalg.norm(velocities[atom])
            # the part of the velocity of the atom along its K_i is reversed, the rest is kept
            assert abs(along_after + along_before) <= 8 * EPS * scale
            rest_before = velocities[atom] - along_before * unit
            rest_after = result.velocities[atom] - along_after * unit
            assert np.max(np.abs(rest_after - rest_before)) <= 8 * EPS * scale

        # so the momentum along K is reversed
        after = reflect_frustrated(result.velocities, masses, coordinates, gradient_alpha, gradient_target,
                                   direction, option)
        assert after.k3 == pytest.approx(-result.k3, rel=1.0e-12)
        # and a second frustrated hop at the same place does not reflect again
        assert not after.reflected

    @pytest.mark.parametrize('option', ['parallel_pnac', 'parallel_pdiff', 'parallel_penac', 'delV_pnac',
                                        'delV_pdiff', 'delV_penac'])
    def test_the_reflection_does_not_keep_the_total_momenta(self, option):

        # A statement about the rule of SHARC, pinned here so that it is not changed unnoticed: the reflection of
        # every atom about its own K_i keeps the kinetic energy, but not the total linear and angular momentum,
        # also for a projected K (the comment in the source, "this conserves p and Ekin", holds for Ekin).
        velocities, masses, coordinates, direction, gradient_alpha, gradient_target, _ = reflection_case(
            option, 69, 1, -1, 1)
        result = reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, direction,
                                    option)
        assert result.reflected

        dp = masses[:, None] * (result.velocities - velocities)
        size = np.sum(np.abs(dp))
        centred = coordinates - coordinates.mean(axis=0)
        assert np.max(np.abs(dp.sum(axis=0))) > 1.0e-2 * size
        assert np.max(np.abs(np.cross(centred, dp).sum(axis=0))) > 1.0e-2 * size

    def test_an_atom_without_a_component_of_k_keeps_its_velocity(self):

        # deviation from SHARC, which divides by K_i . K_i
        velocities, masses, coordinates, direction, gradient_alpha, gradient_target, _ = reflection_case(
            'delV_nac', 70, 1, -1, 1)
        direction = direction.copy()
        direction[2] = 0.0
        result = reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, direction,
                                    'delV_nac')
        if not result.reflected:
            result = reflect_frustrated(velocities, masses, coordinates, gradient_alpha, -gradient_target, direction,
                                        'delV_nac')

        assert result.reflected
        assert np.all(np.isfinite(result.velocities))
        assert np.array_equal(result.velocities[2], velocities[2])
        assert not np.array_equal(result.velocities[0], velocities[0])

    def test_delv_does_not_need_the_gradient_of_the_current_state(self):

        velocities, masses, coordinates, direction, gradient_alpha, gradient_target, _ = reflection_case(
            'delV_pdiff', 71, 1, -1, 1)
        with_alpha = reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, direction,
                                        'delV_pdiff')
        without = reflect_frustrated(velocities, masses, coordinates, None, gradient_target, direction, 'delV_pdiff')

        assert with_alpha.reflected and without.reflected
        assert without.k1 is None and with_alpha.k1 is not None
        assert np.array_equal(without.velocities, with_alpha.velocities)

    def test_the_arguments_are_checked_and_not_changed(self):

        velocities, masses, coordinates, direction, gradient_alpha, gradient_target, _ = reflection_case(
            'parallel_pnac', 72, 1, -1, 1)
        arrays = (velocities, masses, coordinates, direction, gradient_alpha, gradient_target)
        copies = [array.copy() for array in arrays]
        result = reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, direction,
                                    'parallel_pnac')
        assert result.reflected and result.velocities is not velocities
        for array, copy in zip(arrays, copies):
            assert np.array_equal(array, copy)

        with pytest.raises(VeloxChemError, match='unknown option'):
            reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, direction, 'delV')
        with pytest.raises(VeloxChemError, match='gradient of the target state'):
            reflect_frustrated(velocities, masses, coordinates, gradient_alpha, None, direction, 'delV_nac')
        with pytest.raises(VeloxChemError, match='gradient of the current state'):
            reflect_frustrated(velocities, masses, coordinates, None, gradient_target, direction, 'parallel_nac')
        with pytest.raises(VeloxChemError, match='needs the vector K'):
            reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, None, 'parallel_diff')
        with pytest.raises(VeloxChemError, match='coordinates'):
            reflect_frustrated(velocities, masses, None, gradient_alpha, gradient_target, direction, 'delV_penac')
        with pytest.raises(VeloxChemError, match='gradient of the target state must have the shape'):
            reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target[:-1], direction,
                               'delV_nac')


# ---------------------------------------------------------------------------------------------------------------------
# 4. the couplings
# ---------------------------------------------------------------------------------------------------------------------


class TestCouplings:

    @pytest.mark.parametrize('seed', [80, 81, 82])
    @pytest.mark.parametrize('coupling', [3.0e-4, -1.2e-3, 5.0e-9])
    def test_the_effective_nac_reproduces_the_time_derivative_coupling(self, seed, coupling):

        velocities, _, _, gradient_difference = system(seed)
        vector = effective_nac(gradient_difference, velocities, coupling)

        # G . v = T, to the rounding of the two terms that cancel in it
        size = abs(float(np.sum(gradient_difference * velocities))) + abs(coupling)
        assert abs(float(np.sum(vector * velocities)) - coupling) <= 16 * EPS * size
        # G - g is along v
        difference = (vector - gradient_difference).reshape(-1)
        flat = velocities.reshape(-1)
        mixing = float(difference @ flat) / float(flat @ flat)
        assert np.max(np.abs(difference - mixing * flat)) <= 16 * EPS * np.max(np.abs(difference))
        # the source of SHARC: fac1 = (T - v.g) / normv / normv with normv = sqrt(v.v)
        normv = math.sqrt(sum(velocities[i, j] * velocities[i, j] for i in range(len(velocities)) for j in range(3)))
        vdotg = sum(velocities[i, j] * gradient_difference[i, j] for i in range(len(velocities)) for j in range(3))
        reference = (coupling - vdotg) / normv / normv * velocities + gradient_difference
        assert np.max(np.abs(vector - reference)) <= 16 * EPS * np.max(np.abs(reference))
        # antisymmetry: G_ba = -G_ab
        assert np.array_equal(effective_nac(-gradient_difference, velocities, -coupling), -vector)

    def test_the_effective_nac_special_cases(self):

        velocities, _, _, gradient_difference = system(83)
        # T exactly zero: the vector is zero (SHARC), not g minus its part along v
        assert np.array_equal(effective_nac(gradient_difference, velocities, 0.0), np.zeros_like(velocities))
        # g . v = T already: G = g
        coupling = float(np.sum(gradient_difference * velocities))
        assert np.max(np.abs(effective_nac(gradient_difference, velocities, coupling) - gradient_difference)) <= (
            4 * EPS * np.max(np.abs(gradient_difference)))

        with pytest.raises(VeloxChemError, match='velocities are zero'):
            effective_nac(gradient_difference, np.zeros_like(velocities), 1.0e-3)
        with pytest.raises(VeloxChemError, match='same shape'):
            effective_nac(gradient_difference[:-1], velocities, 1.0e-3)

    def test_a_hop_along_the_effective_nac(self):

        # the chain of the 'enac' options: T from the curvature of the gap, G from T, the hop along G
        velocities, masses, coordinates, gradient_difference = system(84)
        coupling = curvature_tdc_from_energies([0.020, 0.0165, 0.0142, 0.0131], 20.0)
        assert coupling > 0.0
        vector = effective_nac(gradient_difference, velocities, coupling)
        for option in ('parallel_enac', 'parallel_penac'):
            probe = adjust_momentum(velocities, masses, coordinates, 0.0, 0.0, vector, option)
            gap = 0.5 * probe.b**2 / (4.0 * probe.a)
            result = adjust_momentum(velocities, masses, coordinates, 0.0, gap, vector, option)
            ekin = kinetic_energy(velocities, masses)
            assert result.accepted
            assert abs(kinetic_energy(result.velocities, masses) + gap - ekin) <= 16 * EPS * ekin

    def test_energy_stencils(self):

        timestep = 20.0
        times = timestep * np.arange(7)

        def quadratic(t):
            return 0.03 - 4.0e-4 * t + 3.0e-6 * t**2

        def cubic(t):
            return quadratic(t) + 2.0e-9 * t**3

        # three gaps: (dV(t) - 2 dV(t-dt) + dV(t-2dt)) / dt^2, exact for a quadratic gap
        gaps = quadratic(times[:3])
        expected = 0.5 * math.sqrt(6.0e-6 / gaps[-1])
        assert curvature_tdc_from_energies(gaps, timestep) == pytest.approx(expected, rel=1.0e-9)

        # four gaps or more: (2, -5, 4, -1) / dt^2, exact for a cubic gap
        for count in (4, 5, 7):
            gaps = cubic(times[:count])
            second = 6.0e-6 + 6.0 * 2.0e-9 * times[count - 1]
            expected = 0.5 * math.sqrt(second / gaps[-1])
            assert curvature_tdc_from_energies(gaps, timestep) == pytest.approx(expected, rel=1.0e-9)
            stencil = (2.0 * gaps[-1] - 5.0 * gaps[-2] + 4.0 * gaps[-3] - gaps[-4]) / timestep**2
            assert curvature_tdc_from_energies(gaps, timestep) == 0.5 * math.sqrt(stencil / gaps[-1])
        # the coefficients printed in the manual (2, -5, 5, -5) do not sum to zero: not a second derivative
        assert 2 - 5 + 4 - 1 == 0 and 2 - 5 + 5 - 5 != 0

        # the three-point rule is not exact for the cubic gap, the four-point rule is
        gaps = cubic(times[1:4])
        second = 6.0e-6 + 6.0 * 2.0e-9 * times[3]
        assert curvature_tdc_from_energies(gaps, timestep) != pytest.approx(0.5 * math.sqrt(second / gaps[-1]),
                                                                           rel=1.0e-3)
        # only the last four gaps are used
        gaps = cubic(times)
        assert curvature_tdc_from_energies(gaps, timestep) == curvature_tdc_from_energies(gaps[-4:], timestep)

    def test_energy_method_special_cases(self):

        # the first steps of a trajectory: no coupling yet
        assert curvature_tdc_from_energies([], 20.0) == 0.0
        assert curvature_tdc_from_energies([0.02], 20.0) == 0.0
        assert curvature_tdc_from_energies([0.02, 0.018], 20.0) == 0.0
        # a gap with negative curvature: no coupling
        assert curvature_tdc_from_energies([0.020, 0.0225, 0.0240, 0.0245], 20.0) == 0.0
        # a straight gap: no coupling
        assert curvature_tdc_from_energies([0.5, 0.25, 0.0, -0.25][::-1], 20.0) == 0.0
        # the sign convention of the gap does not matter (the source uses lower minus upper)
        gaps = np.array([0.020, 0.0165, 0.0142, 0.0131])
        value = curvature_tdc_from_energies(gaps, 20.0)
        assert value > 0.0
        assert curvature_tdc_from_energies(-gaps, 20.0) == value
        # a gap of exactly zero is replaced by 1e-8 (SHARC)
        gaps = [0.004, 0.001, 0.0]
        assert curvature_tdc_from_energies(gaps, 20.0) == 0.5 * math.sqrt((0.0 - 2.0 * 0.001 + 0.004) / 20.0**2 /
                                                                         1.0e-8)
        with pytest.raises(VeloxChemError, match='time step'):
            curvature_tdc_from_energies(gaps, 0.0)

    def test_gradient_method(self):

        timestep = 20.0

        def gap(t):
            return 0.03 - 4.0e-4 * t + 3.0e-6 * t**2

        def rate(t):
            return -4.0e-4 + 6.0e-6 * t

        time = 60.0
        value = curvature_tdc_from_gradients(rate(time), rate(time - timestep), gap(time), timestep)
        # the difference of the rates is exact for a quadratic gap
        assert value == pytest.approx(0.5 * math.sqrt(6.0e-6 / gap(time)), rel=1.0e-12)
        # and agrees with the energy method on the same gap
        energies = [gap(time - 3 * timestep), gap(time - 2 * timestep), gap(time - timestep), gap(time)]
        assert value == pytest.approx(curvature_tdc_from_energies(energies, timestep), rel=1.0e-9)

        # the source: fmag = (eh_upper - eh_lower) / (E_upper - E_lower), T = sqrt(fmag) / 2 for fmag > 0, else 0
        assert curvature_tdc_from_gradients(1.0e-4, 3.0e-4, 0.02, timestep) == 0.0
        difference = 3.0e-4 - 1.0e-4
        assert curvature_tdc_from_gradients(3.0e-4, 1.0e-4, 0.02, timestep) == 0.5 * math.sqrt(difference / timestep /
                                                                                                0.02)
        assert curvature_tdc_from_gradients(3.0e-4, 1.0e-4, 0.0, timestep) == 0.5 * math.sqrt(difference / timestep /
                                                                                               1.0e-8)
        with pytest.raises(VeloxChemError, match='time step'):
            curvature_tdc_from_gradients(3.0e-4, 1.0e-4, 0.02, -1.0)

    def test_the_curvature_coupling_is_exact_for_a_linear_crossing(self):

        # Two diabatic states that cross linearly in time, with a constant coupling c (the Landau-Zener model):
        # the adiabatic gap is dV(t) = sqrt((alpha t)^2 + 4 c^2), and the exact time-derivative coupling is
        # |T(t)| = alpha c / ((alpha t)^2 + 4 c^2) = sqrt(dV'' / dV) / 2. The finite differences converge to it
        # with the square of the time step.
        alpha = 2.0e-4
        c = 1.5e-3

        def gap(t):
            return np.sqrt((alpha * t)**2 + 4.0 * c**2)

        def exact(t):
            return alpha * c / ((alpha * t)**2 + 4.0 * c**2)

        # (the crossing takes 2 c / alpha = 15 units of time; the steps resolve it)
        for time in (-30.0, 0.0, 12.0):
            errors = []
            for timestep in (1.0, 0.5, 0.25):
                times = time - timestep * np.arange(3, -1, -1)
                errors.append(abs(curvature_tdc_from_energies(gap(times), timestep) - exact(time)))
            assert errors[2] < 5.0e-4 * exact(time)
            assert errors[0] / errors[1] == pytest.approx(4.0, rel=0.1)
            assert errors[1] / errors[2] == pytest.approx(4.0, rel=0.1)
