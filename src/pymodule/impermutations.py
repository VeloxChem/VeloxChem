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
Feasible permutations of identical atoms for the permutation-symmetric
Shepard interpolation (InterpolationDriver, permutation_symmetry).

The potential energy surface does not change when identical atoms swap
places. A datapoint computed at the geometry X therefore also gives the energy,
gradient and Hessian at every relabelled geometry P X. The interpolation can
use them without new data by relabelling the current geometry instead:

    E(x) = sum_P sum_i w_i(P x) T_i(P x) / sum_P sum_i w_i(P x).

Only permutations that the dynamics can reach without breaking a bond are
used ("feasible" permutations):

    - 'methyl': the three cyclic relabellings of the three terminal atoms
      of a CX3 group (CH3, CF3, NH3+, ...), i.e. its rotations by 120 deg;
    - 'ring': the 180 deg flip of a six-membered ring that hangs on a single
      rotatable bond (phenyl, p-fluorophenyl, 4-pyridyl, ...): the ortho and
      the meta atoms swap, with their terminal substituents.

The permutations of all groups are combined (every product), so the set is
closed and the interpolant is exactly invariant under it.

A permutation is an index array perm: atom a of the relabelled geometry is
atom perm[a] of the original one, i.e. the relabelled coordinates are
x[perm].

Mirror images (InterpolationDriver, mirror_symmetry). The energy is also
invariant under the inversion of all coordinates, x -> -x. A datapoint at X
with E, g and H therefore also gives the data at its mirror image -X: E, -g
and H. A mirror image helps only if the dynamics can reach it. The inversion
reverses the handedness of every tetrahedral centre, which no motion without
breaking a bond restores; a methyl group, for example, comes out with its
hydrogens in the opposite order, which no methyl rotation gives. The mirror
operation is therefore the inversion combined with a relabelling M
(mirror_relabelling) that swaps two identical terminal neighbours of every
such centre (two H of every CH3 and CH2 group), M* x = -x[M]: a feasible
permutation-inversion of the molecular symmetry group (Longuet-Higgins). A
molecule with a stereocentre has no such relabelling; its mirror image is the
other enantiomer, and mirror_symmetry is refused. The sum then runs over the
feasible permutations P and their products with M*:

    E(x) = sum_O sum_i w_i(O x) T_i(O x) / sum_O sum_i w_i(O x),
    O in {P} and {P M*}.

The products with M* are PermutationInversion objects. M* reverses the
methyl rotations and commutes with the ring flips, so the set stays closed
(feasible_operations asserts it).
"""

import itertools

import numpy as np

from .errorhandler import assert_msg_critical
from .imrowdescription import RowDescription

PERMUTATION_KINDS = ('none', 'methyl', 'ring', 'all')
# the interpolation costs one evaluation of every datapoint per permutation
# (per operation with mirror_symmetry)
MAX_PERMUTATIONS = 1024
# atoms with three neighbours whose pyramid does not invert during the
# dynamics (phosphines, sulfoxides, sulfonium ions, ...); three-coordinate N,
# C, O and B are taken as planar or as inverting fast
PYRAMIDAL_ELEMENTS = ('P', 'As', 'Sb', 'S', 'Se', 'Te')


class PermutationInversion:
    """
    A permutation of identical atoms combined with the inversion of all
    coordinates through the origin: the relabelled geometry is -x[perm]. The
    energy is invariant under it; the gradient g at x becomes -g[perm] at
    -x[perm], the Hessian H becomes H[perm, perm].

    :param perm:
        The index array of the permutation (atom a of the relabelled
        geometry is atom perm[a] of x, as for a permutation).
    """

    __slots__ = ('perm',)

    def __init__(self, perm):

        self.perm = np.asarray(perm, dtype=np.int64)

    def __repr__(self):

        return f'PermutationInversion({self.perm.tolist()})'


def permutation_of(operation):
    """
    The index array of an operation: a permutation, or the permutation of a
    PermutationInversion.
    """

    if isinstance(operation, PermutationInversion):
        return operation.perm
    return np.asarray(operation)


def relabelled(array, operation):
    """
    A per-atom array (natoms, 3) of x at the relabelled geometry of an
    operation: x[perm] for a permutation, -x[perm] for a
    PermutationInversion, the array itself for None (the identity). Applies
    to the coordinates and to the gradient of an invariant function.
    """

    if operation is None:
        return array
    out = np.asarray(array)[permutation_of(operation)]
    return -out if isinstance(operation, PermutationInversion) else out


def unrelabelled(array, operation):
    """
    The derivative with respect to x of f(O x), from the per-atom array
    (natoms, 3) of (grad f)(O x) at the relabelled geometry: out[perm] =
    array, negated for a PermutationInversion; the array itself for None.
    """

    if operation is None:
        return array
    out = np.empty_like(array)
    out[permutation_of(operation)] = array
    return -out if isinstance(operation, PermutationInversion) else out


def _neighbours(bonds, n_atoms):

    nb = {a: set() for a in range(n_atoms)}
    for i, j in bonds:
        nb[i].add(j)
        nb[j].add(i)
    return nb


def methyl_rotations(bonds, labels):
    """
    The rotations of every CX3 group: an atom with exactly four neighbours,
    three of them terminal atoms of one element.

    :param bonds:
        The bonds (0-based atom pairs) of the z-matrix.
    :param labels:
        The element labels.

    :return:
        One list per group with its three permutations (identity first).
    """

    n = len(labels)
    nb = _neighbours(bonds, n)
    groups = []
    for a in range(n):
        if len(nb[a]) != 4:
            continue
        terminal = sorted(b for b in nb[a] if len(nb[b]) == 1)
        for element in sorted(set(labels[t] for t in terminal)):
            same = [t for t in terminal if labels[t] == element]
            if len(same) != 3:
                continue
            ops = []
            for shift in range(3):
                perm = np.arange(n)
                perm[same] = np.roll(same, -shift)
                ops.append(perm)
            groups.append(ops)
    return groups


def ring_flips(bonds, labels):
    """
    The 180 deg flips of every six-membered ring with exactly one substituent
    that is not a single atom (the ipso substituent, through which the ring
    rotates) and mirror-identical ortho and meta positions.

    :param bonds:
        The bonds (0-based atom pairs) of the z-matrix.
    :param labels:
        The element labels.

    :return:
        One list per ring, [identity, flip].
    """

    n = len(labels)
    bonds = [tuple(int(x) for x in b) for b in bonds]
    nb = _neighbours(bonds, n)
    ring_bonds = [b for b, r in zip(bonds, RowDescription._ring_bond_flags(bonds)) if r]
    rnb = _neighbours(ring_bonds, n)

    # the rings: connected sets of ring atoms where every atom has two ring
    # neighbours (fused rings are skipped)
    rings, seen = [], set()
    for a in range(n):
        if not rnb[a] or a in seen:
            continue
        ring, front = {a}, {a}
        while front:
            front = {y for x in front for y in rnb[x]} - ring
            ring |= front
        seen |= ring
        if len(ring) == 6 and all(len(rnb[x]) == 2 for x in ring):
            rings.append(ring)

    def substituents(x, ring):
        return [y for y in nb[x] if y not in ring]

    groups = []
    for ring in rings:
        branched = [x for x in ring if any(len(nb[y]) > 1 for y in substituents(x, ring))]
        if len(branched) != 1:
            continue
        ipso = branched[0]
        if len(substituents(ipso, ring)) != 1:
            continue
        o1, o2 = sorted(rnb[ipso])
        m1 = next(iter(rnb[o1] - {ipso}))
        m2 = next(iter(rnb[o2] - {ipso}))
        pairs = [(o1, o2), (m1, m2)]
        mirror = True
        for x, y in ((o1, o2), (m1, m2)):
            sx, sy = substituents(x, ring), substituents(y, ring)
            mirror &= labels[x] == labels[y] and len(sx) == len(sy) <= 1
            if mirror and sx:
                mirror &= labels[sx[0]] == labels[sy[0]]
                pairs.append((sx[0], sy[0]))
        if not mirror:
            continue
        flip = np.arange(n)
        for x, y in pairs:
            flip[x], flip[y] = y, x
        groups.append([np.arange(n), flip])
    return groups


def feasible_permutations(bonds, labels, kind):
    """
    All products of the permutations of kind ('none', 'methyl', 'ring' or
    'all'), the identity first.

    :param bonds:
        The bonds (0-based atom pairs) of the z-matrix.
    :param labels:
        The element labels.
    :param kind:
        One of PERMUTATION_KINDS.

    :return:
        The list of permutations (index arrays).
    """

    assert_msg_critical(kind in PERMUTATION_KINDS,
                        f'feasible_permutations: kind must be one of {PERMUTATION_KINDS}, not {kind}.')
    groups = []
    if kind in ('methyl', 'all'):
        groups += methyl_rotations(bonds, labels)
    if kind in ('ring', 'all'):
        groups += ring_flips(bonds, labels)

    size = int(np.prod([len(g) for g in groups])) if groups else 1
    assert_msg_critical(
        size <= MAX_PERMUTATIONS,
        f'feasible_permutations: {size} permutations ({len(groups)} groups) '
        f'exceed {MAX_PERMUTATIONS}; every datapoint is evaluated once per '
        "permutation. Use 'methyl' or 'ring' instead of 'all'.")

    perms = []
    for combo in itertools.product(*groups):
        perm = np.arange(len(labels))
        for op in combo:
            perm = perm[op]
        perms.append(perm)
    return perms if perms else [np.arange(len(labels))]


def mirror_relabelling(bonds, labels):
    """
    The relabelling M that, combined with the inversion, keeps the handedness
    of every centre whose handedness the dynamics cannot change: two
    identical terminal neighbours of every such centre swap (two H of a CH3
    or CH2 group, two F of a CF2 group, ...). Which two does not matter: the
    choices differ by a rotation of the group.

    Centres with a fixed handedness are the atoms with four neighbours (taken
    as tetrahedral) and the atoms of PYRAMIDAL_ELEMENTS with three
    neighbours. Other atoms with three neighbours (sp2 centres, amines) and
    atoms with two are planar, invert fast or have no handedness; they need
    no swap.

    :param bonds:
        The bonds (0-based atom pairs) of the z-matrix.
    :param labels:
        The element labels.

    :return:
        (perm, unresolved): the index array of M, and the centres (0-based)
        that no swap of identical terminal neighbours restores: stereocentres
        (four different substituents), centres whose identical substituents
        are not single atoms, and atoms with more than four neighbours. With
        unresolved centres the inversion does not give a mirror image that
        the dynamics can reach.
    """

    n = len(labels)
    nb = _neighbours(bonds, n)
    perm = np.arange(n)
    unresolved = []
    for a in range(n):
        if len(nb[a]) > 4:
            unresolved.append(a)
            continue
        if not (len(nb[a]) == 4 or (len(nb[a]) == 3 and labels[a] in PYRAMIDAL_ELEMENTS)):
            continue
        terminal = sorted(b for b in nb[a] if len(nb[b]) == 1)
        pair = None
        for element in sorted(set(labels[t] for t in terminal)):
            same = [t for t in terminal if labels[t] == element]
            if len(same) >= 2:
                pair = same[:2]
                break
        if pair is None:
            unresolved.append(a)
        else:
            perm[pair[0]], perm[pair[1]] = pair[1], pair[0]
    return perm, unresolved


def feasible_operations(bonds, labels, kind, mirror=False):
    """
    The operations of the symmetric Shepard sum, the identity first: the
    feasible permutations of kind (feasible_permutations) and, with mirror,
    each of them combined with the mirror operation M* (inversion with the
    relabelling of mirror_relabelling) as a PermutationInversion. Without
    mirror this is feasible_permutations.

    :param bonds:
        The bonds (0-based atom pairs) of the z-matrix.
    :param labels:
        The element labels.
    :param kind:
        One of PERMUTATION_KINDS.
    :param mirror:
        Add the mirror images.

    :return:
        The list of operations: index arrays, then PermutationInversion
        objects.
    """

    perms = feasible_permutations(bonds, labels, kind)
    if not mirror:
        return perms

    m, unresolved = mirror_relabelling(bonds, labels)
    assert_msg_critical(
        not unresolved,
        'feasible_operations: mirror_symmetry needs a relabelling that restores the '
        'handedness of every centre after the inversion, but no swap of two identical '
        f'terminal neighbours restores the atoms {[a + 1 for a in unresolved]} (1-based): '
        'a stereocentre (the mirror image is the other enantiomer), identical substituents '
        'that are not single atoms, or more than four neighbours. Set mirror_symmetry = False.')
    assert_msg_critical(
        2 * len(perms) <= MAX_PERMUTATIONS,
        f'feasible_operations: {2 * len(perms)} operations with mirror_symmetry exceed '
        f'{MAX_PERMUTATIONS}; every datapoint is evaluated once per operation. '
        "Use 'methyl' or 'ring' instead of 'all'.")

    # closed under composition if M maps the permutation set onto itself
    # (M is its own inverse; relabelling by M, P and M again gives x[M[P][M]])
    keys = {tuple(int(a) for a in p) for p in perms}
    assert_msg_critical(
        all(tuple(int(a) for a in m[p][m]) in keys for p in perms),
        'feasible_operations: the mirror relabelling does not map the feasible '
        'permutations onto themselves; the operations would not form a group. '
        'Set mirror_symmetry = False.')

    return perms + [PermutationInversion(p[m]) for p in perms]
