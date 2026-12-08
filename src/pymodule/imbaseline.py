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

from pathlib import Path

import h5py

from .errorhandler import assert_msg_critical

# File attribute of a database that holds QM - baseline: the label of the
# baseline. Absent for the direct MSI. The name is kept so that the delta
# databases written since 2026-12-07 still read.
BASELINE_ATTRIBUTE = 'msi_delta_baseline'


class MSIBaseline:
    """
    The boundary between the shared MSI code and a model with a baseline,

        E(x) = E_b(x) + sum_i W_i(x) T_i(x),

    where T_i is the Taylor model of E_QM - E_b at datapoint i. The shared
    code uses only the members below. Two spaces meet here: the
    interpolation space (what the datapoints store and the Taylor models
    describe) and the model space (energies that can be compared with QM).

    - label: the baseline stored in the database (file attribute
      BASELINE_ATTRIBUTE); None for the direct MSI.
    - supports_seed_stage: the generator may build a new database.
    - supports_radius_fit: the collector may fit the confidence radii.
    - add_to(molecule, energy, gradient): interpolation space -> model
      space; returns (energy, gradient).
    - remove_from(molecule, energy, gradient, hessian=None): QM space ->
      interpolation space; returns (energy, gradient, hessian). Arguments
      that are None are returned as None.

    Every place that writes a datapoint from QM data, or compares QM data
    with Taylor models, converts the QM data with remove_from first.
    """

    label = None
    supports_seed_stage = True
    supports_radius_fit = True

    def add_to(self, molecule, energy, gradient):
        """
        Converts an energy and gradient from interpolation space to model
        space.

        :param molecule:
            The molecule (its geometry).
        :param energy:
            The interpolated energy (Hartree).
        :param gradient:
            The interpolated gradient (Hartree/bohr).

        :return:
            The energy and gradient of the model.
        """

        raise NotImplementedError

    def remove_from(self, molecule, energy, gradient, hessian=None):
        """
        Converts QM data to interpolation space.

        :param molecule:
            The molecule (its geometry).
        :param energy:
            The QM energy (Hartree), or None.
        :param gradient:
            The QM gradient (Hartree/bohr), or None.
        :param hessian:
            The QM Hessian (Hartree/bohr**2), or None.

        :return:
            The energy, gradient and Hessian in interpolation space (None
            where the argument was None).
        """

        raise NotImplementedError


class NoBaseline(MSIBaseline):
    """
    The direct MSI (VeloxChem's own model): E_b = 0. Both conversions return
    their arguments unchanged, the same objects, so the shared code computes
    exactly what it computed without a baseline.
    """

    def add_to(self, molecule, energy, gradient):

        return energy, gradient

    def remove_from(self, molecule, energy, gradient, hessian=None):

        return energy, gradient, hessian


NO_BASELINE = NoBaseline()


def stored_baseline_label(datafile):
    """
    Returns the baseline label of a database file, or None (direct MSI).

    :param datafile:
        The database file.
    """

    with h5py.File(datafile, 'r') as h5f:
        label = h5f.attrs.get(BASELINE_ATTRIBUTE, None)
    return label.decode('utf-8') if isinstance(label, bytes) else label


def check_database_baseline(datafile, baseline, owner):
    """
    Refuses, before any QM, a database whose data do not belong to baseline:
    a delta database without its baseline, a direct database with a
    baseline, or another baseline. A file that does not exist passes (a new
    database).

    :param datafile:
        The database file.
    :param baseline:
        The MSIBaseline of the run.
    :param owner:
        The name of the calling class (for the error message).
    """

    assert_msg_critical(
        isinstance(baseline, MSIBaseline),
        f'{owner}: baseline must be an MSIBaseline (got {type(baseline).__name__}).')
    if not Path(datafile).is_file():
        return
    stored = stored_baseline_label(datafile)
    assert_msg_critical(
        stored == baseline.label,
        f'{owner}: the database {datafile} holds '
        f"{'QM data' if stored is None else 'QM - ' + str(stored)}, but the baseline is "
        f"{'none (direct MSI)' if baseline.label is None else baseline.label}. Set baseline "
        'to the baseline of the database, or convert a direct database with the '
        'convert_database of the baseline (into a new file).')
