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
The QM dispatch of the MSI code.

IMForceFieldGenerator and IMDatabasePointCollecter compute QM energies,
gradients and Hessians with a triple of drivers (energy, gradient, Hessian) of
one program: xTB, VeloxChem's SCF, or cusp. How each kind of driver is called
is written here once, in one QmEngine per program; compute_qm_energy,
compute_qm_gradient and compute_qm_hessian find the engine of a driver and
call it. The two classes delegate their _compute_energy, _compute_gradient and
_compute_hessian to these functions (before, each held its own copy of the
same isinstance chain).

Shapes. The results carry a leading state axis: energies (K,), gradients
(K, natoms, 3) and Hessians (K, 3 natoms, 3 natoms), in Hartree, Hartree/bohr
and Hartree/bohr^2. Every engine of this module computes one state (the
ground state, or the one state its driver targets), so K = 1; these are the
shapes the MSI code has always passed. A driver that computes several states
of an electronic manifold in one run fills the axis with K > 1 (immanifold.py).

SingleStateManifoldDriver, at the end of the module, gives a driver triple the
interface of a ManifoldDriver (immanifold.py) for its one state.
"""

import numpy as np

from .xtbdriver import XtbDriver
from .xtbgradientdriver import XtbGradientDriver
from .xtbhessiandriver import XtbHessianDriver
from .cuspdriver import CuspDriver, CuspGradientDriver, CuspHessianDriver
from .scfrestdriver import ScfRestrictedDriver
from .scfunrestdriver import ScfUnrestrictedDriver
from .scfgradientdriver import ScfGradientDriver
from .scfhessiandriver import ScfHessianDriver
from .errorhandler import assert_msg_critical
from .immanifold import ManifoldDriver, ManifoldResult, check_state_labels


class QmEngine:
    """
    How the drivers of one QM program are called by the MSI code.

    An engine names the driver classes it handles (energy_drivers,
    gradient_drivers, hessian_drivers) and implements energy, gradient and
    hessian for them. The drivers are muted during the call. All methods
    are static: an engine has no state, the state is in the drivers.

    - energy(qm_driver, molecule, basis) returns (energies, scf_results):
      energies (1,), and the SCF results that the gradient needs (None
      unless the program is VeloxChem's SCF).
    - gradient(grad_driver, molecule, basis, scf_results) returns the
      gradients, (1, natoms, 3).
    - hessian(hess_driver, molecule, basis) returns the Hessians,
      (1, 3 natoms, 3 natoms).
    - prepare(drivers, molecule, with_hessian) is called by the callers that
      need energy, gradient and Hessian at one geometry, before the three
      calls; an engine whose program gives all three in one run does that
      run here (cusp), the others do nothing.
    """

    name = None
    energy_drivers = ()
    gradient_drivers = ()
    hessian_drivers = ()

    @staticmethod
    def prepare(drivers, molecule, with_hessian):

        return None

    @staticmethod
    def energy(qm_driver, molecule, basis):

        raise NotImplementedError

    @staticmethod
    def gradient(grad_driver, molecule, basis, scf_results):

        raise NotImplementedError

    @staticmethod
    def hessian(hess_driver, molecule, basis):

        raise NotImplementedError


class XtbEngine(QmEngine):
    """xTB through XtbDriver, XtbGradientDriver and XtbHessianDriver (no basis set, no SCF results)."""

    name = 'xtb'
    energy_drivers = (XtbDriver,)
    gradient_drivers = (XtbGradientDriver,)
    hessian_drivers = (XtbHessianDriver,)

    @staticmethod
    def energy(qm_driver, molecule, basis):

        qm_driver.ostream.mute()
        qm_driver.compute(molecule)
        qm_energy = qm_driver.get_energy()
        qm_driver.ostream.unmute()
        if qm_energy is None:
            raise RuntimeError('XTB energy is None on this rank after MPI synchronization.')
        qm_energy = np.array([qm_energy])

        return qm_energy, None

    @staticmethod
    def gradient(grad_driver, molecule, basis, scf_results):

        grad_driver.ostream.mute()
        grad_driver.compute(molecule)
        qm_gradient = grad_driver.gradient
        qm_gradient = np.array([qm_gradient])
        grad_driver.ostream.unmute()

        return qm_gradient

    @staticmethod
    def hessian(hess_driver, molecule, basis):

        hess_driver.ostream.mute()
        hess_driver.compute(molecule)
        qm_hessian = hess_driver.hessian
        hess_driver.ostream.unmute()

        if qm_hessian is None:
            raise RuntimeError('XTB Hessian is None on this rank after MPI synchronization.')
        qm_hessians = np.array([qm_hessian])

        return qm_hessians


class CuspEngine(QmEngine):
    """
    The cusp program through CuspDriver (and its subclasses),
    CuspGradientDriver and CuspHessianDriver. The driver keeps the result of
    its last run per geometry, so the gradient and Hessian calls read the run
    of the energy call or of prepare instead of running cusp again.
    """

    name = 'cusp'
    energy_drivers = (CuspDriver,)
    gradient_drivers = (CuspGradientDriver,)
    hessian_drivers = (CuspHessianDriver,)

    @staticmethod
    def prepare(drivers, molecule, with_hessian):

        if with_hessian:
            # one cusp run gives energy, gradient and Hessian; the three calls read it
            drivers[0].ostream.mute()
            drivers[0].compute(molecule, derivative=2)
            drivers[0].ostream.unmute()

    @staticmethod
    def energy(qm_driver, molecule, basis):

        # the energy is always followed by the gradient, so both come from
        # one cusp run (the gradient call reads it)
        qm_driver.ostream.mute()
        qm_energy = np.array([qm_driver.compute(molecule, derivative=1)['energy']])
        qm_driver.ostream.unmute()

        return qm_energy, None

    @staticmethod
    def gradient(grad_driver, molecule, basis, scf_results):

        grad_driver.ostream.mute()
        grad_driver.compute(molecule)
        qm_gradient = np.array([grad_driver.gradient])
        grad_driver.ostream.unmute()

        return qm_gradient

    @staticmethod
    def hessian(hess_driver, molecule, basis):

        hess_driver.ostream.mute()
        hess_driver.compute(molecule)
        qm_hessians = np.array([hess_driver.hessian])
        hess_driver.ostream.unmute()

        return qm_hessians


class ScfEngine(QmEngine):
    """
    VeloxChem's SCF through ScfRestrictedDriver or ScfUnrestrictedDriver,
    ScfGradientDriver and ScfHessianDriver. The gradient needs the SCF
    results of the energy call; the Hessian driver reuses the SCF results
    stored in its SCF driver, so the last SCF must be at its geometry.
    """

    name = 'scf'
    energy_drivers = (ScfRestrictedDriver, ScfUnrestrictedDriver)
    gradient_drivers = (ScfGradientDriver,)
    hessian_drivers = (ScfHessianDriver,)

    @staticmethod
    def energy(qm_driver, molecule, basis):

        qm_driver.ostream.mute()

        scf_results = qm_driver.compute(molecule, basis)
        qm_energy = np.array([qm_driver.scf_energy])

        qm_driver.ostream.unmute()
        qm_driver.filename = None
        qm_driver.checkpoint_file = None

        return qm_energy, scf_results

    @staticmethod
    def gradient(grad_driver, molecule, basis, scf_results):

        grad_driver.ostream.mute()

        grad_driver.compute(molecule, basis, scf_results)
        qm_gradient = grad_driver.gradient
        qm_gradient = np.array([qm_gradient])

        grad_driver.ostream.unmute()

        return qm_gradient

    @staticmethod
    def hessian(hess_driver, molecule, basis):

        hess_driver.ostream.mute()
        hess_driver.compute(molecule, basis)
        qm_hessian = hess_driver.hessian
        qm_hessians = np.array([qm_hessian])
        hess_driver.ostream.unmute()

        return qm_hessians


# the engines in the order in which the drivers are tested (xTB, cusp, SCF)
QM_ENGINES = (XtbEngine, CuspEngine, ScfEngine)


def qm_engine(driver, kind='energy'):
    """
    The engine of a driver.

    :param driver:
        The energy, gradient or Hessian driver.
    :param kind:
        'energy', 'gradient' or 'hessian': which driver of the triple it is.

    :return:
        The QmEngine class, or None if no engine handles the driver.
    """

    for engine in QM_ENGINES:
        if isinstance(driver, getattr(engine, kind + '_drivers')):
            return engine

    return None


def prepare_qm_data(drivers, molecule, with_hessian=True):
    """
    Called before the energy, gradient and Hessian of one geometry are
    computed with a driver triple: lets the engine do a combined run (cusp:
    one run with the Hessian, which the three calls then read).

    :param drivers:
        The (energy, gradient, Hessian) drivers.
    :param molecule:
        The molecule.
    :param with_hessian:
        False if the Hessian is not needed.
    """

    engine = qm_engine(drivers[0], 'energy')
    if engine is not None:
        engine.prepare(drivers, molecule, with_hessian)


def compute_qm_energy(qm_driver, molecule, basis=None):
    """
    Computes the QM energy with the given energy driver (muted).

    :param qm_driver:
        The energy driver (XtbDriver, a cusp driver, ScfRestrictedDriver or
        ScfUnrestrictedDriver).
    :param molecule:
        The molecule.
    :param basis:
        The basis set (SCF drivers only).

    :return:
        The energies (array of one value per state, Hartree), the SCF
        results (SCF drivers, else None) and None (no response results).
    """

    engine = qm_engine(qm_driver, 'energy')

    if engine is None:
        error_txt = "Could not compute the QM energy. "
        error_txt += "Please define a QM driver."
        raise ValueError(error_txt)

    qm_energy, scf_results = engine.energy(qm_driver, molecule, basis)

    return qm_energy, scf_results, None


def compute_qm_gradient(grad_driver, molecule, basis=None, scf_results=None, rsp_results=None):
    """
    Computes the QM gradient with the given gradient driver (muted).

    :param grad_driver:
        The gradient driver (XtbGradientDriver, CuspGradientDriver or
        ScfGradientDriver).
    :param molecule:
        The molecule.
    :param basis:
        The basis set (SCF drivers only).
    :param scf_results:
        The SCF results at this geometry (SCF drivers only).
    :param rsp_results:
        Not used.

    :return:
        The gradients, shape (states, natoms, 3) with one state (Hartree/bohr).
    """

    engine = qm_engine(grad_driver, 'gradient')

    if engine is None:
        error_txt = "Could not compute the QM gradient. "
        error_txt += "Please define a QM gradient driver."
        raise ValueError(error_txt)

    return engine.gradient(grad_driver, molecule, basis, scf_results)


def compute_qm_hessian(hess_driver, molecule, basis=None):
    """
    Computes the QM Hessian with the given Hessian driver (muted). The SCF
    Hessian driver reuses the SCF results stored in its SCF driver, so the
    last SCF must be at this geometry.

    :param hess_driver:
        The Hessian driver (XtbHessianDriver, CuspHessianDriver or
        ScfHessianDriver).
    :param molecule:
        The molecule.
    :param basis:
        The basis set (SCF drivers only).

    :return:
        The Hessians, shape (states, 3 natoms, 3 natoms) with one state
        (Hartree/bohr^2).
    """

    engine = qm_engine(hess_driver, 'hessian')

    if engine is None:
        error_txt = "Could not compute the QM Hessian. "
        error_txt += "Please define a QM Hessian driver."
        raise ValueError(error_txt)

    return engine.hessian(hess_driver, molecule, basis)


class SingleStateManifoldDriver(ManifoldDriver):
    """
    A driver triple of today's MSI code (xTB, VeloxChem's SCF, or cusp:
    energy, gradient and Hessian driver) as a ManifoldDriver for its one
    state. The calls are those of IMForceFieldGenerator._compute_qm_data, in
    the same order, through imqmengine: for derivative 1 and 2 the numbers
    are the same.

    Instance variables
        - drivers: The (energy, gradient, Hessian) drivers.
        - state: The label of the state the drivers compute. Default 'S0'.
        - basis: The basis set (SCF drivers only).
    """

    def __init__(self, drivers, state='S0', basis=None, method_label=None):
        """
        Initializes the adapter.

        :param drivers:
            The (energy, gradient, Hessian) drivers; gradient and Hessian
            driver may be None if they are never asked for.
        :param state:
            The label of the state that the drivers compute.
        :param basis:
            The basis set (SCF drivers only).
        :param method_label:
            The label of the method. Default: get_method_label of the energy
            driver, if it has one.
        """

        assert_msg_critical(
            isinstance(drivers, (list, tuple)) and len(drivers) == 3 and drivers[0] is not None,
            'SingleStateManifoldDriver: drivers must be the (energy, gradient, Hessian) drivers.')
        self.drivers = tuple(drivers)
        self.state = check_state_labels([state], 'SingleStateManifoldDriver')[0]
        self.basis = basis

        # a driver that names its target state (CuspMrsfDriver.state_label) must target the state of the adapter
        state_label = getattr(self.drivers[0], 'state_label', None)
        if callable(state_label):
            assert_msg_critical(
                state_label() == self.state,
                f'SingleStateManifoldDriver: the driver computes {state_label()}, not {self.state}.')

        if method_label is None:
            get_label = getattr(self.drivers[0], 'get_method_label', None)
            method_label = get_label() if callable(get_label) else None
        self.method_label = method_label
        self.supported_states = (self.state, )
        self.max_derivative = 2 if self.drivers[2] is not None else (1 if self.drivers[1] is not None else 0)

    def compute(self, molecule, states=None, derivative=0, couplings=(), reference=None):
        """
        Computes the one state of the drivers; see ManifoldDriver.compute.
        Another state, a coupling or a reference is refused.
        """

        states = (self.state, ) if states is None else tuple(states)
        assert_msg_critical(
            states == (self.state, ),
            f'SingleStateManifoldDriver: the drivers compute only {self.state} (asked for {list(states)}).')
        assert_msg_critical(
            len(tuple(couplings)) == 0,
            'SingleStateManifoldDriver: a single-state driver has no couplings.')
        assert_msg_critical(
            reference is None,
            'SingleStateManifoldDriver: a single-state driver computes no overlaps with a reference.')
        order = self.derivative_orders(states, derivative)[self.state]
        assert_msg_critical(
            order <= self.max_derivative,
            f'SingleStateManifoldDriver: derivative {order} needs a driver that was not given '
            f'(highest order: {self.max_derivative}).')

        result = ManifoldResult(states)

        # the calls of IMForceFieldGenerator._compute_qm_data: the combined run where the program has one (cusp), then
        # energy, gradient and Hessian
        prepare_qm_data(self.drivers, molecule, with_hessian=(order >= 2))

        energies, scf_results, _ = compute_qm_energy(self.drivers[0], molecule, self.basis)
        result.energies[self.state] = float(energies[0])
        result.raw['scf_results'] = scf_results

        if order >= 1:
            gradients = compute_qm_gradient(self.drivers[1], molecule, self.basis, scf_results, None)
            result.gradients[self.state] = gradients[0]

        if order >= 2:
            hessians = compute_qm_hessian(self.drivers[2], molecule, self.basis)
            result.hessians[self.state] = hessians[0]

        return result
