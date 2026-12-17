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
"""
Energy-ordered physical singlet ladder of a collinear SF-TDDFT root window.

A collinear spin-flip window interleaves singlets, the Ms = 0 triplet
component and spin-incomplete roots.  Landau-Zener surface hopping needs the
*physical adiabatic singlets* S0 < S1 < ... instead.  This module derives them
from the energies, ``<S^2>`` values and cross-geometry overlaps of one window.
It is a set of pure functions: no driver, no state, no file access.

Singlet units
-------------

Every root ``k`` carries the singlet weight ``w_k = clip(1 - <S^2>_k / 2)``.
Filling the weights from the bottom of the energy-ordered window, the first
unit of weight is S0, the second is S1, and so on.  ``shares[n, k]`` is the
part of root ``k`` that belongs to unit ``n``.  A clean singlet root carries
one whole unit; where a singlet and the triplet component mix, two roots share
one unit.  A triplet root has no weight and can therefore never become S0 or
S1, whatever its energy.

Carrier roots
-------------

The dynamics runs on one Serenity root per singlet, the *carrier*, so that the
potential energy, the gradient, the hop energy and the momentum rescaling all
refer to the same quantity.  The order S0 < S1 is fixed by energy and spin
alone.  Overlaps only decide *which of the roots sharing one unit* continues
the previous carrier, and they never move the active surface.  The carrier is
handed to another root of the same unit when that root holds clearly more of
it (``hysteresis``).  The partner must lie within ``partner_window_ev``: two
roots further apart cannot be the two components of a singlet-triplet mixing,
they are different states that happen to have incomplete spin.

A handover between two roots is a step ``dE`` in the potential energy of that
singlet.  It is reported so that the dynamics can compensate it in the kinetic
energy; a mere change of root number is not a handover and has no step.

Landau-Zener energies
---------------------

``lz_energy='carrier'`` (default) passes the carrier energies to the
Landau-Zener detector, the same quantity that drives the nuclei.  A handover
makes the gap jump, so the dynamics restarts the gap history of the affected
pair there: no three-point fit ever spans a handover.

``lz_energy='ladder'`` passes ``ladder_energies[n]``, the share-weighted
energy of unit ``n``.  It needs no such guard because it stays smooth while
the singlet character moves from one root to the other.  It is however biased:
clean SF singlets keep ``<S^2>`` of 0.02-0.15, and the few per cent of weight
missing from S1 are filled from unrelated roots 1-2 eV higher.  This raises S1
by some 45 meV (azobenzene) and lowers the hopping probability at the small
gaps where it matters.  It is kept for comparison.
"""

from dataclasses import dataclass, field

import numpy as np

from .veloxchemlib import hartree_in_ev

LZ_ENERGY_CHOICES = ('carrier', 'ladder')


class SingletLadderError(RuntimeError):
    """Raised when a root window contains no usable singlet ladder."""


@dataclass(frozen=True)
class SingletLadderOptions:
    """
    Result-affecting options of the singlet ladder.

    :param hysteresis:
        A root takes over a singlet only when its share exceeds the share of
        the continued carrier by more than this value.
    :param partner_window_ev:
        Largest energy distance (eV) between two roots that can share one
        singlet through singlet-triplet mixing.
    :param minimum_share:
        Roots holding less than this share of a unit cannot carry it.
    :param singlet_weight_cut:
        Smallest singlet weight of a hop target (0.5 means ``<S^2> <= 1``).
    :param triplet_s2_limit:
        ``<S^2>`` at or above which a root is a triplet.  Propagating on it or
        hopping to it is an error.
    :param lz_energy:
        ``'carrier'`` or ``'ladder'``: energies passed to the Landau-Zener
        detector.
    """

    hysteresis: float = 0.1
    partner_window_ev: float = 0.3
    minimum_share: float = 0.1
    singlet_weight_cut: float = 0.5
    triplet_s2_limit: float = 1.5
    lz_energy: str = 'carrier'

    def __post_init__(self):
        if not 0.0 <= float(self.hysteresis) < 1.0:
            raise ValueError('SingletLadderOptions: hysteresis must be in '
                             '[0, 1).')
        if not float(self.partner_window_ev) > 0.0:
            raise ValueError('SingletLadderOptions: partner_window_ev must be '
                             'positive.')
        if not 0.0 < float(self.minimum_share) < 0.5:
            raise ValueError('SingletLadderOptions: minimum_share must be in '
                             '(0, 0.5).')
        if not 0.0 < float(self.singlet_weight_cut) < 1.0:
            raise ValueError('SingletLadderOptions: singlet_weight_cut must '
                             'be in (0, 1).')
        if not 1.0 <= float(self.triplet_s2_limit) <= 2.0:
            raise ValueError('SingletLadderOptions: triplet_s2_limit must be '
                             'in [1, 2].')
        if self.lz_energy not in LZ_ENERGY_CHOICES:
            raise ValueError('SingletLadderOptions: lz_energy must be one of '
                             + ', '.join(LZ_ENERGY_CHOICES) + '.')

    def as_dict(self):
        """:return: The options as a JSON-serializable dictionary."""

        return {
            'hysteresis': float(self.hysteresis),
            'partner_window_ev': float(self.partner_window_ev),
            'minimum_share': float(self.minimum_share),
            'singlet_weight_cut': float(self.singlet_weight_cut),
            'triplet_s2_limit': float(self.triplet_s2_limit),
            'lz_energy': str(self.lz_energy),
        }


@dataclass(frozen=True)
class SingletLadder:
    """
    Singlet ladder of one window.  Roots are zero-based window positions.

    :param weights:
        Singlet weight of every root.
    :param shares:
        Array (n_singlets, n_roots) with the share of every root in a unit.
    :param carriers:
        Root carrying each singlet.
    :param carrier_energies:
        Energies (Hartree) of the carriers.
    :param ladder_energies:
        Share-weighted energies (Hartree) of the singlet units.
    :param switches:
        One dictionary per carrier handover at this geometry.
    :param unit_overlap:
        Array (n_singlets, n_singlets) with the overlap of every previous
        carrier (rows) with every current unit (columns), or ``None``.
    :param survival:
        Norm of every previous carrier inside the whole current window, or
        ``None``.
    """

    weights: np.ndarray
    shares: np.ndarray
    state_s2: np.ndarray
    carriers: tuple
    carrier_energies: np.ndarray
    ladder_energies: np.ndarray
    switches: tuple = field(default_factory=tuple)
    unit_overlap: np.ndarray = None
    survival: np.ndarray = None

    @property
    def carrier_s2(self):
        """:return: ``<S^2>`` of every carrier."""

        return self.state_s2[list(self.carriers)]

    @property
    def carrier_weights(self):
        """:return: Singlet weight of every carrier."""

        return self.weights[list(self.carriers)]


def singlet_weights(state_s2):
    """
    :param state_s2:
        ``<S^2>`` of every root.

    :return:
        Singlet weight ``clip(1 - <S^2> / 2, 0, 1)`` of every root.
    """

    return np.clip(1.0 - 0.5 * np.asarray(state_s2, dtype=float), 0.0, 1.0)


def singlet_shares(weights, number_of_singlets):
    """
    Fills unit singlets from the bottom of an energy-ordered window.

    :param weights:
        Singlet weights in ascending energy order.
    :param number_of_singlets:
        Number of units to fill.

    :return:
        Array (number_of_singlets, n_roots) of shares; every row sums to one
        unless the window is too small.
    """

    upper = np.cumsum(np.asarray(weights, dtype=float))
    lower = upper - weights

    return np.stack([
        np.clip(np.minimum(upper, n + 1.0) - np.maximum(lower, n), 0.0, None)
        for n in range(int(number_of_singlets))
    ])


def build_singlet_ladder(energies,
                         state_s2,
                         number_of_singlets,
                         previous_carriers=None,
                         window_overlap=None,
                         options=None):
    """
    Derives the energy-ordered singlet ladder and its carrier roots.

    :param energies:
        Root energies in Hartree, any common zero.
    :param state_s2:
        ``<S^2>`` of every root.
    :param number_of_singlets:
        Number of singlets S0, S1, ... to build.
    :param previous_carriers:
        Zero-based carriers at the previous accepted geometry, or ``None`` at
        the first geometry.
    :param window_overlap:
        Absolute state overlap of the complete windows, previous roots in
        rows and current roots in columns.  Required with
        ``previous_carriers``.
    :param options:
        :class:`SingletLadderOptions`.

    :return:
        A :class:`SingletLadder`.

    :raises SingletLadderError:
        When the window is malformed or holds fewer complete singlets than
        requested.
    """

    options = SingletLadderOptions() if options is None else options
    energies = np.asarray(energies, dtype=float).reshape(-1)
    s2 = np.asarray(state_s2, dtype=float).reshape(-1)
    n_roots = energies.size
    n_units = int(number_of_singlets)

    if s2.size != n_roots or not (np.all(np.isfinite(energies)) and
                                  np.all(np.isfinite(s2))):
        raise SingletLadderError(
            'singlet ladder: energies and <S^2> must be finite and equally '
            'long.')

    order = np.argsort(energies, kind='stable')
    weights = singlet_weights(s2)
    shares = np.zeros((n_units, n_roots))
    shares[:, order] = singlet_shares(weights[order], n_units)

    if float(np.min(np.sum(shares, axis=1))) < 1.0 - 1.0e-6:
        raise SingletLadderError(
            f'singlet ladder: the {n_roots}-root window holds only '
            f'{float(np.sum(weights)):.3f} units of singlet weight but '
            f'{n_units} singlets are required; enlarge the response window. '
            f'<S^2> = {np.round(s2, 3).tolist()}.')

    ladder_energies = shares @ energies
    # Roots that may carry unit n: those giving it most of their own weight.
    eligible = ((shares >= 0.5 * weights[None, :]) &
                (shares >= float(options.minimum_share)))

    if previous_carriers is None:
        carriers = tuple(_largest_share(shares[n], eligible[n])
                         for n in range(n_units))
        _check_order(energies, carriers)
        return SingletLadder(weights=weights, shares=shares, state_s2=s2,
                             carriers=carriers,
                             carrier_energies=energies[list(carriers)],
                             ladder_energies=ladder_energies)

    previous = np.asarray(previous_carriers, dtype=int).reshape(-1)
    overlap = np.abs(np.asarray(window_overlap, dtype=float))

    if (previous.size != n_units or overlap.ndim != 2 or
            overlap.shape[1] != n_roots or np.any(previous < 0) or
            np.any(previous >= overlap.shape[0]) or
            not np.all(np.isfinite(overlap))):
        raise SingletLadderError(
            'singlet ladder: the previous carriers do not fit the '
            'cross-geometry window overlap.')

    carriers, switches = [], []
    squared = overlap[previous]**2
    members = eligible.copy()
    for n in range(n_units):
        candidates = np.flatnonzero(eligible[n])
        if candidates.size == 0:
            candidates = np.array([int(np.argmax(shares[n]))])
        # Overlap: which root continues the previous carrier?  Triplet-like
        # roots are traced too: the carrier may have lost its singlet weight
        # within this step, and that loss is a handover as well.
        traced = np.union1d(candidates, np.flatnonzero(weights < 0.5))
        continued = int(traced[np.argmax(overlap[previous[n], traced])])
        partners = _within_window(energies, candidates, continued, options)
        if partners.size == 0:
            # No partner nearby: not a singlet-triplet mixing.
            continued = int(
                candidates[np.argmax(overlap[previous[n], candidates])])
            partners = _within_window(energies, candidates, continued,
                                      options)
        # Spin: has another root taken over most of the unit?
        best = int(partners[np.argmax(shares[n, partners])])
        carrier = continued
        if (continued not in candidates or shares[n, best] -
                shares[n, continued] > float(options.hysteresis)):
            carrier = best
            # The lost root still counts for the confidence if the new carrier
            # holds a part of the previous one, i.e. if the two have mixed.
            if squared[n, best] >= float(options.minimum_share):
                members[n, continued] = True
            switches.append({
                'singlet': n,
                'from_root': continued,
                'to_root': best,
                'energy_step': float(energies[best] - energies[continued]),
                'from_share': float(shares[n, continued]),
                'to_share': float(shares[n, best]),
                'from_s2': float(s2[continued]),
                'to_s2': float(s2[best]),
            })
        carriers.append(carrier)
    carriers = tuple(carriers)
    _check_order(energies, carriers)

    unit_overlap = np.sqrt(np.clip(squared @ members.T.astype(float),
                                   0.0, 1.0))

    return SingletLadder(weights=weights, shares=shares, state_s2=s2,
                         carriers=carriers,
                         carrier_energies=energies[list(carriers)],
                         ladder_energies=ladder_energies,
                         switches=tuple(switches),
                         unit_overlap=unit_overlap,
                         survival=np.sqrt(np.sum(squared, axis=1)))


def _within_window(energies, candidates, root, options):
    """Candidates close enough in energy to be mixing partners of a root."""

    distance = np.abs(energies[candidates] - energies[root])

    return candidates[
        distance * hartree_in_ev() <= float(options.partner_window_ev)]


def _largest_share(shares, eligible):
    """Root with the largest share of a unit among its eligible roots."""

    masked = np.where(eligible, shares, -1.0)

    return int(np.argmax(masked if np.any(eligible) else shares))


def _check_order(energies, carriers):
    """Refuses carriers that coincide or are not in ascending energy order."""

    values = energies[list(carriers)]
    if len(set(carriers)) != len(carriers) or np.any(np.diff(values) < 0.0):
        raise SingletLadderError(
            'singlet ladder: the carrier roots '
            f'{[root + 1 for root in carriers]} are not distinct and '
            'energy-ordered.')
