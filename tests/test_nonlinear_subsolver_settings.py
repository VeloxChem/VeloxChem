from mpi4py import MPI
import pytest

from veloxchem.outputstream import OutputStream
from veloxchem.molecule import Molecule
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.scfrestdriver import ScfRestrictedDriver
from veloxchem.cppsolver import ComplexResponseSolver
from veloxchem.lreigensolver import LinearResponseEigenSolver
from veloxchem.cubicresponsedriver import CubicResponseDriver
from veloxchem.excitedstatemomentdriver import ExcitedStateMomentDriver
from veloxchem.quadraticresponsedriver import QuadraticResponseDriver
from veloxchem.shgdriver import ShgDriver
from veloxchem.thgdriver import ThgDriver
from veloxchem.thgreddriver import ThgReducedDriver
from veloxchem.threepatransitiondriver import ThreePATransitionDriver
from veloxchem.tpafulldriver import TpaFullDriver
from veloxchem.tpareddriver import TpaReducedDriver
from veloxchem.tpatransitiondriver import TpaTransitionDriver


@pytest.fixture(scope='module')
def water_scf():
    """Water in STO-3G and its Hartree-Fock results."""

    xyz_string = """3
    xyz
    O   0.000000    0.000000    0.000000
    H   0.758602    0.000000   -0.504284
    H   0.758602    0.000000    0.504284
    """

    molecule = Molecule.read_xyz_string(xyz_string)
    basis = MolecularBasis.read(molecule, 'sto-3g', ostream=None)

    scf_drv = ScfRestrictedDriver()
    scf_drv.ri = False
    scf_drv.ostream.mute()
    scf_results = scf_drv.compute(molecule, basis)

    return molecule, basis, scf_results


@pytest.mark.solvers
class TestNonlinearSubsolverSettings:
    """
    A nonlinear driver copies its settings onto the linear solvers it runs.
    The exchange-correlation screening threshold set on the driver, and not
    on the SCF, must reach every one of them.
    """

    # The driver and the number of linear solvers its compute runs.
    DRIVERS = [
        (QuadraticResponseDriver, 1),
        (CubicResponseDriver, 2),
        (ShgDriver, 1),
        (ThgDriver, 2),
        (ThgReducedDriver, 2),
        (TpaFullDriver, 2),
        (TpaReducedDriver, 2),
        (TpaTransitionDriver, 2),
        (ThreePATransitionDriver, 3),
        (ExcitedStateMomentDriver, 2),
    ]

    # Not the default (None), so a solver that was not given it is seen.
    THRESHOLD = 1.0e-13

    @pytest.mark.parametrize('driver_cls, n_solvers', DRIVERS)
    def test_threshold_reaches_every_solver(self, water_scf, driver_cls,
                                            n_solvers, monkeypatch):

        molecule, basis, scf_results = water_scf

        seen = []

        def recording(solver_cls):
            original = solver_cls.compute

            def compute(solver, *args, **kwargs):
                seen.append(solver.xc_screening_threshold)
                return original(solver, *args, **kwargs)

            return compute

        for solver_cls in (ComplexResponseSolver, LinearResponseEigenSolver):
            monkeypatch.setattr(solver_cls, 'compute', recording(solver_cls))

        drv = driver_cls(MPI.COMM_WORLD, OutputStream())
        drv.ostream.mute()
        for attr in ('a_component', 'b_component', 'c_component',
                     'd_component'):
            if hasattr(drv, attr):
                setattr(drv, attr, 'x')
        if hasattr(drv, 'nstates'):
            drv.nstates = 2
        drv.restart = False
        drv.xc_screening_threshold = self.THRESHOLD

        drv.compute(molecule, basis, scf_results)

        assert seen == [self.THRESHOLD] * n_solvers
