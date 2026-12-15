#
#                                   VELOXCHEM
#              ----------------------------------------------------
#                          An Electronic Structure Code
#
#  SPDX-License-Identifier: BSD-3-Clause
#
#  Copyright 2018-2025 VeloxChem developers
#
#  Redistribution and use in source and binary forms, with or without modification,
#  are permitted provided that the following conditions are met:
#
#  1. Redistributions of source code must retain the above copyright notice, this
#     list of conditions and the following disclaimer.
#  2. Redistributions in binary form must reproduce the above copyright notice,
#     this list of conditions and the following disclaimer in the documentation
#     and/or other materials provided with the distribution.
#  3. Neither the name of the copyright holder nor the names of its contributors
#     may be used to endorse or promote products derived from this software without
#     specific prior written permission.
#
#  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
#  ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
#  WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#  DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
#  FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
#  DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
#  SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
#  HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
#  LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
#  OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

"""
The nuclear side of a surface hop for the MSI dynamics: the adjustment of the
momenta after a hop, the reflection after a frustrated hop, and the vectors
they act along.

The rules are those of SHARC 4.1: its options ekincorrect and
reflect_frustrated, the translation-rotation projector, the effective
nonadiabatic coupling and the curvature-driven time-derivative coupling.
Every formula was read in the SHARC source (github.com/sharc-md/sharc4, tag
v4.1, commit 8f11e3f5) and in the SHARC 4.1 manual; the routine and line of
the source are given at each function. Where this module deviates from the
source it says so ("Deviation").

    adjust_momentum(v, M, R, E_alpha, E_beta, K, option)
        the hop alpha -> beta: new velocities, or a frustrated hop
    reflect_frustrated(v, M, R, g_alpha, g_target, K, option)
        the velocities after a frustrated hop
    translation_rotation_projector, project_out_translation_rotation
        the projector 1 - Q of the 'p' options
    effective_nac
        G_ab = g_ab + c v with G_ab . v = T_ab
    curvature_tdc_from_energies, curvature_tdc_from_gradients
        T_ab from the curvature of the energy gap along the trajectory

No option has a default here: which ekincorrect and reflect_frustrated the
dynamics uses is a setting of the user. This module holds no hopping
probability and is not called by any other module yet.

Units: any consistent set in which M v^2 / 2 is an energy in the unit of
E_alpha and E_beta (atomic units: masses in electron masses, velocities in
bohr per atomic unit of time, energies in Hartree). The length of K does not
matter: the scaling factor absorbs it.
"""

import numpy as np

from .errorhandler import assert_msg_critical

# the options of SHARC 4.1 (input.F90, keywords 'ekincorrect' and 'reflect_frustrated'). After 'parallel_' or 'delV_':
#   vel    the velocity
#   pvel   the projected ("vibrational") velocity
#   nac    the nonadiabatic coupling vector <psi_a|d/dR|psi_b>
#   diff   the gradient difference
#   enac   the effective nonadiabatic coupling vector (effective_nac)
#   p...   the vector with translation and rotation projected out
EKINCORRECT_OPTIONS = ('none', 'parallel_vel', 'parallel_pvel', 'parallel_nac', 'parallel_diff', 'parallel_pnac',
                       'parallel_pdiff', 'parallel_enac', 'parallel_penac')

_VECTORS = ('vel', 'pvel', 'nac', 'diff', 'pnac', 'pdiff', 'enac', 'penac')
REFLECT_FRUSTRATED_OPTIONS = (('none', ) + tuple(f'parallel_{vector}' for vector in _VECTORS) +
                              tuple(f'delV_{vector}' for vector in _VECTORS))

# the gap that replaces an energy gap of exactly zero in the curvature-driven coupling (SHARC: "set de=1.d-8")
_SHARC_DEGENERATE_GAP = 1.0e-8

# A principal moment of inertia below this fraction of the largest one counts as zero in the projector: the atoms
# lie on a line and have two rotations. A numerical rank limit, not a physical one: rounding leaves about 1e-15 for
# atoms exactly on a line, and a molecule bent by 1e-4 of its length has 1e-8.
_LINEAR_MOMENT_FRACTION = 1.0e-10


class HopAdjustment:
    """
    The result of adjust_momentum.

    Instance variables
        - accepted: True if the hop is allowed; False for a frustrated hop
          (the velocities are then unchanged).
        - velocities: The velocities after the hop, (natoms, 3).
        - option: The ekincorrect option.
        - direction: The vector K the momenta were changed along (after the
          projection of a 'p' option); None for 'none' and 'parallel_vel'.
        - factor: 'parallel_vel': the factor f of v' = f v. Directional
          options: the f of v'_i = v_i - f K_i / M_i. None if frustrated or
          'none'.
        - a, b, delta: The sums a = sum_i K_i.K_i / (2 M_i), b = sum_i v_i.K_i
          and delta = 4 a (E_alpha - E_beta) + b^2 of a directional option
          (None otherwise).
    """

    def __init__(self, option, velocities):

        self.accepted = True
        self.velocities = velocities
        self.option = option
        self.direction = None
        self.factor = None
        self.a = None
        self.b = None
        self.delta = None


class Reflection:
    """
    The result of reflect_frustrated.

    Instance variables
        - reflected: True if the velocities were changed.
        - velocities: The velocities after the frustrated hop, (natoms, 3).
        - option: The reflect_frustrated option.
        - direction: The vector the reflection acts along (after the
          projection of a 'p' option); None for 'none' and 'parallel_vel'.
        - k1, k2, k3: F_alpha . K, F_target . K (F = -gradient) and
          sum_i M_i v_i . K_i; None for 'none' and 'parallel_vel'.
    """

    def __init__(self, option, velocities):

        self.reflected = False
        self.velocities = velocities
        self.option = option
        self.direction = None
        self.k1 = None
        self.k2 = None
        self.k3 = None


def _vectors(velocities, masses, coordinates=None):
    """
    Returns velocities (natoms, 3), masses (natoms,) and coordinates
    (natoms, 3) or None as float arrays, with their shapes checked.
    """

    velocities = np.array(velocities, dtype=float)
    assert_msg_critical(velocities.ndim == 2 and velocities.shape[1] == 3,
                        f'imhopping: the velocities must have the shape (natoms, 3), not {velocities.shape}.')
    natoms = velocities.shape[0]
    masses = np.array(masses, dtype=float)
    assert_msg_critical(masses.shape == (natoms, ) and bool(np.all(masses > 0.0)),
                        f'imhopping: the masses must be {natoms} positive numbers.')
    if coordinates is not None:
        coordinates = np.array(coordinates, dtype=float)
        assert_msg_critical(coordinates.shape == (natoms, 3),
                            f'imhopping: the coordinates must have the shape ({natoms}, 3), not '
                            f'{coordinates.shape}.')

    return velocities, masses, coordinates


def _atom_mask(atom_mask, natoms):
    """
    Returns the atom mask as a boolean array (all atoms for None).
    """

    if atom_mask is None:
        return np.ones(natoms, dtype=bool)
    mask = np.array(atom_mask, dtype=bool)
    assert_msg_critical(mask.shape == (natoms, ), f'imhopping: atom_mask must have {natoms} entries.')

    return mask


def kinetic_energy(velocities, masses, atom_mask=None):
    """
    Returns sum_i M_i v_i^2 / 2 over the atoms of the mask (all atoms for
    None). SHARC: Calculate_ekin_masked, nuclear.F90 370.

    :param velocities:
        The velocities, (natoms, 3).
    :param masses:
        The masses, (natoms,).
    :param atom_mask:
        A boolean per atom, or None.
    """

    velocities, masses, _ = _vectors(velocities, masses)
    mask = _atom_mask(atom_mask, len(masses))

    return float(0.5 * np.sum(masses[mask, None] * velocities[mask]**2))


def project_out_translation_rotation(vector, coordinates):
    """
    Returns (1 - Q) K: the vector K with its translational and rotational
    parts removed, with all masses set to 1 (SHARC manual section 8.14;
    Shu, Zhang, Varga, Parker, Kanchanakungwankul, Sun, Truhlar, J. Phys.
    Chem. Lett. 11, 1135 (2020)).

        (Q K)_i = (1/N) sum_j K_j + omega x R_i,
        omega = I^-1 sum_j R_j x K_j,
        I = sum_j (R_j.R_j 1 - R_j R_j^T),

    with R_j relative to the unweighted centroid of the coordinates (SHARC:
    compute_projection, qm.f90 3403, "compute the centroid"). The result has
    sum_i K_i = 0 and sum_i R_i x K_i = 0, so momenta changed along it keep
    the total linear and angular momentum.

    Deviations from SHARC: (1) the inertia tensor is inverted in its
    principal axes without the moments that vanish (below 1e-10 of the
    largest), which covers every linear arrangement of the atoms; SHARC
    treats a moment below 1e-8 only along a Cartesian axis, and stops if all
    vanish (here: no rotation is removed). (2) SHARC sets the elements of the
    projector below 1e-8 to zero, this function does not.

    :param vector:
        The vector K, (natoms, 3).
    :param coordinates:
        The coordinates R, (natoms, 3).

    :return:
        The projected vector, (natoms, 3).
    """

    vector = np.array(vector, dtype=float)
    coordinates = np.array(coordinates, dtype=float)
    assert_msg_critical(vector.ndim == 2 and vector.shape[1] == 3 and vector.shape == coordinates.shape,
                        'imhopping: the vector and the coordinates must both have the shape (natoms, 3).')

    relative = coordinates - coordinates.mean(axis=0)
    inertia = np.sum(relative**2) * np.eye(3) - relative.T @ relative
    moments, axes = np.linalg.eigh(inertia)
    rotations = moments > _LINEAR_MOMENT_FRACTION * moments[-1]
    torque = np.sum(np.cross(relative, vector), axis=0)
    omega = axes[:, rotations] @ ((axes[:, rotations].T @ torque) / moments[rotations])

    return vector - vector.mean(axis=0) - np.cross(omega, relative)


def translation_rotation_projector(coordinates):
    """
    Returns the matrix 1 - Q of project_out_translation_rotation, with rows
    and columns in the order (atom 1 x, y, z, atom 2 x, ...): the trans_rot_P
    of SHARC.

    :param coordinates:
        The coordinates R, (natoms, 3).

    :return:
        The projector, (3 natoms, 3 natoms).
    """

    coordinates = np.array(coordinates, dtype=float)
    assert_msg_critical(coordinates.ndim == 2 and coordinates.shape[1] == 3,
                        'imhopping: the coordinates must have the shape (natoms, 3).')
    size = coordinates.size
    projector = np.zeros((size, size))
    for column in range(size):
        unit = np.zeros(size)
        unit[column] = 1.0
        projector[:, column] = project_out_translation_rotation(unit.reshape(-1, 3), coordinates).reshape(-1)

    return projector


def effective_nac(gradient_difference, velocities, time_derivative_coupling):
    """
    Returns the effective nonadiabatic coupling vector of the states a and b
    (SHARC manual section 8.31; Shu, Zhang, Sun, Truhlar, J. Chem. Theory
    Comput. 16, 4098 (2020)):

        G_ab = g_ab + c v,   c = (T_ab - g_ab . v) / (v . v),

    so that G_ab . v = T_ab. g_ab is the gradient difference grad E_a -
    grad E_b, v the velocities and T_ab the time-derivative coupling; the
    scalar products are plain Cartesian ones (no masses). G_ba = -G_ab with
    g_ba = -g_ab and T_ba = -T_ab.

    If T_ab is exactly zero the vector is zero, as in SHARC (qm.f90
    2465-2520: "if traj%NACdt_ss is exactly zero, set effective NAC as
    zero").

    :param gradient_difference:
        g_ab = grad E_a - grad E_b, (natoms, 3).
    :param velocities:
        The velocities, (natoms, 3).
    :param time_derivative_coupling:
        T_ab.

    :return:
        G_ab, (natoms, 3).
    """

    gradient_difference = np.array(gradient_difference, dtype=float)
    velocities = np.array(velocities, dtype=float)
    assert_msg_critical(gradient_difference.shape == velocities.shape and velocities.ndim == 2,
                        'imhopping.effective_nac: gradient difference and velocities must have the same shape '
                        '(natoms, 3).')
    if time_derivative_coupling == 0.0:
        return np.zeros_like(gradient_difference)

    speed_squared = float(np.sum(velocities * velocities))
    assert_msg_critical(speed_squared > 0.0, 'imhopping.effective_nac: the velocities are zero.')
    mixing = (time_derivative_coupling - float(np.sum(gradient_difference * velocities))) / speed_squared

    return gradient_difference + mixing * velocities


def _curvature_tdc(second_derivative, gap):
    """
    Returns T = sqrt(second_derivative / gap) / 2, or 0 for a radicand that
    is not positive; a gap of exactly zero is replaced by 1e-8, as in SHARC.
    """

    if gap == 0.0:
        gap = _SHARC_DEGENERATE_GAP
    radicand = second_derivative / gap

    return 0.5 * float(np.sqrt(radicand)) if radicand > 0.0 else 0.0


def curvature_tdc_from_energies(gaps, timestep):
    """
    Returns the curvature-driven time-derivative coupling of two states from
    the history of their energy gap (SHARC manual section 8.34, ktdc_method
    energy; Shu, Zhang, Chen, Sun, Huang, Truhlar, J. Chem. Theory Comput.
    18, 1320 (2022)):

        T = 1/2 sqrt( (d^2 dV/dt^2) / dV ),   dV = V_upper - V_lower,

    with the second derivative by backward finite differences at the last
    time (SHARC: qm.f90 2239-2336):

        three gaps:          (dV(t) - 2 dV(t-dt) + dV(t-2dt)) / dt^2
        four gaps or more:   (2 dV(t) - 5 dV(t-dt) + 4 dV(t-2dt) - dV(t-3dt)) / dt^2

    (The manual prints the coefficients of the second line as 2, -5, 5, -5,
    which do not sum to zero; the source has 2, -5, 4, -1.) With fewer than
    three gaps the coupling is zero, as in the first steps of a SHARC run. A
    radicand that is not positive gives zero. The value is not negative: it
    is T_ab for a the lower and b the upper state, and T_ba = -T_ab.

    The ratio does not depend on the sign convention of the gap, as long as
    all gaps have the same.

    :param gaps:
        The energy gaps at equally spaced times, the oldest first, the gap at
        the current time last.
    :param timestep:
        The time between two gaps.

    :return:
        T, in 1/(unit of timestep).
    """

    gaps = np.array(gaps, dtype=float).reshape(-1)
    assert_msg_critical(timestep > 0.0, 'imhopping.curvature_tdc_from_energies: the time step must be positive.')
    if gaps.size < 3:
        return 0.0
    if gaps.size == 3:
        second_derivative = (gaps[-1] - 2.0 * gaps[-2] + gaps[-3]) / timestep**2
    else:
        second_derivative = (2.0 * gaps[-1] - 5.0 * gaps[-2] + 4.0 * gaps[-3] - gaps[-4]) / timestep**2

    return _curvature_tdc(second_derivative, float(gaps[-1]))


def curvature_tdc_from_gradients(gap_rate, gap_rate_old, gap, timestep):
    """
    Returns the curvature-driven time-derivative coupling of two states from
    the rate of change of their gap at two times (SHARC manual section 8.34,
    ktdc_method gradient; SHARC: qm.f90 2197-2238):

        T = 1/2 sqrt( ((d dV/dt)(t) - (d dV/dt)(t-dt)) / dt / dV(t) ),
        d dV/dt = (grad V_upper - grad V_lower) . v.

    A radicand that is not positive gives zero; a gap of exactly zero is
    replaced by 1e-8 (SHARC).

    :param gap_rate:
        (grad V_upper - grad V_lower) . v at the current time.
    :param gap_rate_old:
        The same one time step earlier.
    :param gap:
        V_upper - V_lower at the current time.
    :param timestep:
        The time step.

    :return:
        T, in 1/(unit of timestep).
    """

    assert_msg_critical(timestep > 0.0, 'imhopping.curvature_tdc_from_gradients: the time step must be positive.')

    return _curvature_tdc((gap_rate - gap_rate_old) / timestep, float(gap))


def _direction(vector_name, caller, velocities, coordinates, direction):
    """
    Returns the vector of an option: the velocity for 'vel' and 'pvel', else
    the given direction; projected for the names that start with 'p'.
    """

    projected = vector_name.startswith('p')
    base = vector_name[1:] if projected else vector_name

    if base == 'vel':
        vector = velocities.copy()
    else:
        assert_msg_critical(direction is not None,
                            f'imhopping.{caller}: the option needs the vector K ({base}).')
        vector = np.array(direction, dtype=float)
        assert_msg_critical(vector.shape == velocities.shape,
                            f'imhopping.{caller}: K must have the shape {velocities.shape}, not {vector.shape}.')

    if projected:
        assert_msg_critical(coordinates is not None,
                            f'imhopping.{caller}: a projected option needs the coordinates R.')
        vector = project_out_translation_rotation(vector, coordinates)

    return vector


def adjust_momentum(velocities, masses, coordinates, energy_alpha, energy_beta, direction, option, atom_mask=None):
    """
    Adjusts the velocities for a hop from the state alpha to the state beta
    so that the total energy is conserved, or finds the hop frustrated (SHARC
    4.1: option ekincorrect; manual section 8.13; source: the frustration
    test in electronic.f90 823-925, the new velocities in Rescale_velocities,
    nuclear.F90 450-643, with available_ekin 756-771, the vectors in qm.f90
    3194-3290).

    - 'none': the velocities are unchanged and no hop is frustrated (the
      total energy is then not conserved).
    - 'parallel_vel': v' = f v with f = sqrt((E_kin + E_alpha - E_beta) /
      E_kin); frustrated if E_beta > E_alpha + E_kin. With an atom mask, E_kin
      is that of the masked atoms and only they are scaled.
    - every other option acts along a vector K (Tully 1990; in the form of
      Fabiano, Keal, Thiel, Chem. Phys. 349, 334 (2008)):

          a = sum_i K_i.K_i / (2 M_i),   b = sum_i v_i.K_i,
          delta = 4 a (E_alpha - E_beta) + b^2;
          delta < 0: frustrated;
          else v'_i = v_i - f K_i / M_i,
          f = (b + sqrt(delta)) / (2 a) if b < 0, (b - sqrt(delta)) / (2 a) if b >= 0

      (the root of smaller |f|). The momentum of atom i changes by -f K_i.
      K is
          'parallel_nac', 'parallel_diff', 'parallel_enac': the given vector;
          'parallel_pnac', 'parallel_pdiff', 'parallel_penac': the given
              vector with translation and rotation projected out;
          'parallel_pvel': the projected velocity (1 - Q) v; the argument
              direction is not used.

    Deviations from SHARC, which divides by zero in both cases: (1)
    'parallel_vel' with atoms at rest (E_kin = 0) and E_beta < E_alpha is an
    error, since no scaling of a zero velocity can take up the energy; with
    E_beta = E_alpha the hop is accepted unchanged. (2) A directional option
    whose vector K is zero is an error.

    :param velocities:
        The velocities v, (natoms, 3).
    :param masses:
        The masses M, (natoms,).
    :param coordinates:
        The coordinates R, (natoms, 3); used by the projected options only
        (None is allowed for the others).
    :param energy_alpha:
        The potential energy of the current state.
    :param energy_beta:
        The potential energy of the target state.
    :param direction:
        The vector K of the option, (natoms, 3): the nonadiabatic coupling
        vector, the gradient difference or the effective coupling vector.
        None for 'none', 'parallel_vel' and 'parallel_pvel'.
    :param option:
        One of EKINCORRECT_OPTIONS.
    :param atom_mask:
        'parallel_vel' only: a boolean per atom; atoms that are False keep
        their velocity and their kinetic energy is not available (SHARC:
        atommask). The directional options ignore it, as in SHARC.

    :return:
        The HopAdjustment.
    """

    assert_msg_critical(option in EKINCORRECT_OPTIONS,
                        f'imhopping.adjust_momentum: unknown option {option!r}; the options are '
                        f'{list(EKINCORRECT_OPTIONS)}.')
    velocities, masses, coordinates = _vectors(velocities, masses, coordinates)
    result = HopAdjustment(option, velocities.copy())

    if option == 'none':
        return result

    if option == 'parallel_vel':
        mask = _atom_mask(atom_mask, len(masses))
        available = kinetic_energy(velocities, masses, mask)
        new_kinetic = available + energy_alpha - energy_beta
        if new_kinetic < 0.0:
            # frustrated: E_beta > E_alpha + E_kin (SHARC: H_diag(istate) > Emax)
            result.accepted = False
            return result
        if available == 0.0:
            assert_msg_critical(new_kinetic == 0.0,
                                'imhopping.adjust_momentum: parallel_vel cannot place the energy of a downward '
                                'hop: the atoms to scale are at rest.')
            result.factor = 1.0
            return result
        result.factor = float(np.sqrt(new_kinetic / available))
        result.velocities[mask] *= result.factor
        return result

    vector = _direction(option[len('parallel_'):], 'adjust_momentum', velocities, coordinates, direction)
    result.direction = vector
    result.a = float(0.5 * np.sum(vector**2 / masses[:, None]))
    result.b = float(np.sum(velocities * vector))
    assert_msg_critical(result.a > 0.0, 'imhopping.adjust_momentum: the vector K is zero.')
    result.delta = 4.0 * result.a * (energy_alpha - energy_beta) + result.b**2

    if result.delta < 0.0:
        result.accepted = False
        return result

    root = float(np.sqrt(result.delta))
    result.factor = (result.b + root) / (2.0 * result.a) if result.b < 0.0 else (result.b - root) / (2.0 * result.a)
    result.velocities = velocities - result.factor * vector / masses[:, None]

    return result


def reflect_frustrated(velocities, masses, coordinates, gradient_alpha, gradient_target, direction, option,
                       atom_mask=None):
    """
    Returns the velocities after a frustrated hop from the state alpha to the
    target state (SHARC 4.1: option reflect_frustrated; manual section
    8.13.1; source: Rescale_velocities, nuclear.F90 644-746, with reflect_nac
    775-816 and reflect_deltaV 820-857; the vectors in qm.f90 3296-3393).

    - 'none': unchanged.
    - 'parallel_vel': v := -v for the atoms of the mask, without a condition.
    - the other 'parallel_' options and all 'delV_' options act along a
      vector K (as in adjust_momentum; 'vel' and 'pvel' use the velocity and
      the projected velocity). With the forces F = -gradient,

          k1 = F_alpha . K,   k2 = F_target . K,   k3 = sum_i M_i v_i . K_i,

      the velocities are reflected
          'parallel_...':  if k1 k2 < 0 and k2 k3 < 0;
          'delV_...':      if k2 k3 < 0
      (the second is the gradV criterion of Jasper and Truhlar, Chem. Phys.
      Lett. 369, 60 (2003): the force of the target state along K points
      against the momentum along K). The reflection is per atom:

          v_i := v_i - 2 (v_i . K_i) / (K_i . K_i) K_i.

      It keeps the speed of every atom, so the kinetic energy is unchanged.
      It does not keep the total linear or angular momentum in general (a
      reflection of each atom about its own K_i), also with a projected K.

    Deviation from SHARC: an atom with K_i = 0 keeps its velocity (SHARC
    divides by K_i . K_i).

    :param velocities:
        The velocities v, (natoms, 3).
    :param masses:
        The masses M, (natoms,).
    :param coordinates:
        The coordinates R, (natoms, 3); used by the projected options only.
    :param gradient_alpha:
        The gradient of the current state, (natoms, 3). None is allowed for
        'none' and 'parallel_vel', and for the 'delV_' options, which do not
        use it.
    :param gradient_target:
        The gradient of the state of the frustrated hop, (natoms, 3). None is
        allowed for 'none' and 'parallel_vel'.
    :param direction:
        The vector K of the option (nonadiabatic coupling vector, gradient
        difference or effective coupling vector), (natoms, 3). None for the
        'vel' and 'pvel' options and for 'none'.
    :param option:
        One of REFLECT_FRUSTRATED_OPTIONS.
    :param atom_mask:
        'parallel_vel' only: a boolean per atom; atoms that are False keep
        their velocity.

    :return:
        The Reflection.
    """

    assert_msg_critical(option in REFLECT_FRUSTRATED_OPTIONS,
                        f'imhopping.reflect_frustrated: unknown option {option!r}; the options are '
                        f'{list(REFLECT_FRUSTRATED_OPTIONS)}.')
    velocities, masses, coordinates = _vectors(velocities, masses, coordinates)
    result = Reflection(option, velocities.copy())

    if option == 'none':
        return result

    if option == 'parallel_vel':
        mask = _atom_mask(atom_mask, len(masses))
        result.velocities[mask] *= -1.0
        result.reflected = bool(np.any(mask))
        return result

    criterion, vector_name = option.split('_', 1)
    vector = _direction(vector_name, 'reflect_frustrated', velocities, coordinates, direction)
    result.direction = vector

    assert_msg_critical(gradient_target is not None,
                        'imhopping.reflect_frustrated: the option needs the gradient of the target state.')
    gradient_target = np.array(gradient_target, dtype=float)
    assert_msg_critical(gradient_target.shape == velocities.shape,
                        'imhopping.reflect_frustrated: the gradient of the target state must have the shape '
                        f'{velocities.shape}.')
    result.k2 = float(np.sum(-gradient_target * vector))
    result.k3 = float(np.sum(masses[:, None] * velocities * vector))

    if criterion == 'parallel':
        assert_msg_critical(gradient_alpha is not None,
                            'imhopping.reflect_frustrated: the option needs the gradient of the current state.')
        gradient_alpha = np.array(gradient_alpha, dtype=float)
        assert_msg_critical(gradient_alpha.shape == velocities.shape,
                            'imhopping.reflect_frustrated: the gradient of the current state must have the shape '
                            f'{velocities.shape}.')
        result.k1 = float(np.sum(-gradient_alpha * vector))
        reflect = result.k1 * result.k2 < 0.0 and result.k2 * result.k3 < 0.0
    else:
        if gradient_alpha is not None:
            result.k1 = float(np.sum(-np.array(gradient_alpha, dtype=float) * vector))
        reflect = result.k2 * result.k3 < 0.0

    if reflect:
        squares = np.sum(vector**2, axis=1)
        moving = squares > 0.0
        factors = 2.0 * np.sum(velocities[moving] * vector[moving], axis=1) / squares[moving]
        result.velocities[moving] = velocities[moving] - factors[:, None] * vector[moving]
        result.reflected = True

    return result
