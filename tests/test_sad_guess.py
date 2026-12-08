from pathlib import Path
import pytest
import numpy as np

from mpi4py import MPI

from veloxchem.veloxchemlib import mpi_master
from veloxchem.veloxchemlib import OverlapDriver
from veloxchem.sadguessdriver import SadGuessDriver
from veloxchem.molecule import Molecule
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.mpitask import MpiTask
from veloxchem.outputstream import OutputStream
from veloxchem.scfrestdriver import ScfRestrictedDriver


@pytest.mark.solvers
class TestSadGuess:

    def test_sad_guess(self):

        here = Path(__file__).parent
        inpfile = here / 'data' / 'water.inp'
        outfile = inpfile.with_suffix('.out')

        task = MpiTask([str(inpfile), str(outfile)])

        molecule = task.molecule
        ao_basis = task.ao_basis
        min_basis = task.min_basis

        # compute overlap

        ovl_drv = OverlapDriver()
        S = ovl_drv.compute(molecule, ao_basis)

        # compute initial guess

        sad_drv = SadGuessDriver()
        density = sad_drv.compute(molecule, min_basis, ao_basis,
                                  'restricted')[0]

        # matrix to numpy

        if task.mpi_rank == mpi_master():

            overlap = S.to_numpy()

            assert density.ndim == 2
            assert density.shape[0] == 41
            assert density.shape[1] == 41

            # number of electrons

            assert molecule.number_of_electrons() == 10
            assert molecule.number_of_alpha_electrons() == 5
            assert molecule.number_of_beta_electrons() == 5

            assert abs(2.0 * np.sum(density * overlap) - 10.) < 1.0e-13

        # compute other initial guess

        charge = molecule.get_charge()
        multiplicity = molecule.get_multiplicity()

        # closed-shell cation initial guess

        molecule.set_charge(charge + 2)
        molecule.set_multiplicity(multiplicity)

        density = sad_drv.compute(molecule, min_basis, ao_basis,
                                  'restricted')[0]

        if task.mpi_rank == mpi_master():

            assert molecule.number_of_electrons() == 8
            assert molecule.number_of_alpha_electrons() == 4
            assert molecule.number_of_beta_electrons() == 4

            assert abs(np.sum(density * overlap) - 4.) < 1.0e-13

        # closed-shell anion initial guess

        molecule.set_charge(charge - 2)
        molecule.set_multiplicity(multiplicity)

        density = sad_drv.compute(molecule, min_basis, ao_basis,
                                  'restricted')[0]

        if task.mpi_rank == mpi_master():

            assert molecule.number_of_electrons() == 12
            assert molecule.number_of_alpha_electrons() == 6
            assert molecule.number_of_beta_electrons() == 6

            assert abs(np.sum(density * overlap) - 6.) < 1.0e-13

        # open-shell cation initial guess

        molecule.set_charge(charge + 1)
        molecule.set_multiplicity(multiplicity + 1)

        density_a, density_b = sad_drv.compute(molecule, min_basis, ao_basis,
                                               'unrestricted')

        if task.mpi_rank == mpi_master():

            assert molecule.number_of_electrons() == 9
            assert molecule.number_of_alpha_electrons() == 5
            assert molecule.number_of_beta_electrons() == 4

            assert abs(np.sum(density_a * overlap) - 5.) < 1.0e-13
            assert abs(np.sum(density_b * overlap) - 4.) < 1.0e-13

        # open-shell anion initial guess

        molecule.set_charge(charge - 1)
        molecule.set_multiplicity(multiplicity + 1)

        density_a, density_b = sad_drv.compute(molecule, min_basis, ao_basis,
                                               'unrestricted')

        if task.mpi_rank == mpi_master():

            assert molecule.number_of_electrons() == 11
            assert molecule.number_of_alpha_electrons() == 6
            assert molecule.number_of_beta_electrons() == 5

            assert abs(np.sum(density_a * overlap) - 6.) < 1.0e-13
            assert abs(np.sum(density_b * overlap) - 5.) < 1.0e-13

        # open-shell triplet initial guess

        molecule.set_charge(charge)
        molecule.set_multiplicity(multiplicity + 2)

        density_a, density_b = sad_drv.compute(molecule, min_basis, ao_basis,
                                               'unrestricted')

        if task.mpi_rank == mpi_master():

            assert molecule.number_of_electrons() == 10
            assert molecule.number_of_alpha_electrons() == 6
            assert molecule.number_of_beta_electrons() == 4

            assert abs(np.sum(density_a * overlap) - 6.) < 1.0e-13
            assert abs(np.sum(density_b * overlap) - 4.) < 1.0e-13

    def test_sad_guess_mixed_ecp_warning(self, tmp_path):

        # I1 has a def2 basis set with DEF2-ECP; I2 has the all-electron
        # STO-3G basis set
        mixed = Molecule.read_molecule_string("""I   0.000   0.000   0.000
               I   0.000   0.000   2.670  sto-3g""")
        ecp_only = Molecule.read_molecule_string("""I   0.000   0.000   0.000
               I   0.000   0.000   2.670""")

        warning = ('Mixed ECP and non-ECP heavy atoms (Z >= 37) detected; '
                   'initial guess is poor for atoms without ECP')

        # the initial density of the mixed case has 50 electrons, the 25
        # outside the ECP core of each iodine, for 78 in the molecule
        cases = [
            (mixed, 'def2-svp', [28, 0], 50, True),
            (ecp_only, 'def2-svp', [28, 28], 50, False),
            (ecp_only, 'sto-3g', [0, 0], 106, False),
        ]

        comm = MPI.COMM_WORLD
        output_file = comm.bcast(str(tmp_path / 'sad_mixed_ecp.out'),
                                 root=mpi_master())

        for molecule, label, ref_core_electrons, ref_nelec, warned in cases:
            ao_basis = MolecularBasis.read(molecule, label, ostream=None)
            assert (ao_basis.get_number_of_ecp_core_electrons() ==
                    ref_core_electrons)

            # the minimal basis set chosen by ScfDriver.compute
            min_label = ('AO-START-GUESS-FOR-ECP'
                         if ao_basis.has_ecp() else 'AO-START-GUESS')
            min_basis = MolecularBasis.read(molecule, min_label, ostream=None)

            ostream = OutputStream.create_mpi_ostream(comm, output_file)
            scf_drv = ScfRestrictedDriver(comm, ostream)
            density = scf_drv.gen_initial_density_sad(molecule, ao_basis,
                                                      min_basis)[0]
            ostream.close()

            overlap = OverlapDriver().compute(molecule, ao_basis).to_numpy()
            assert abs(2.0 * np.sum(density * overlap) - ref_nelec) < 1.0e-10

            if comm.Get_rank() == mpi_master():
                output_text = Path(output_file).read_text()
                if warned:
                    assert f'{warning}: 2 (I)' in output_text
                else:
                    assert warning not in output_text

        # the warning is printed by the SCF calculation
        ao_basis = MolecularBasis.read(mixed, 'def2-svp', ostream=None)
        ostream = OutputStream.create_mpi_ostream(comm, output_file)
        scf_drv = ScfRestrictedDriver(comm, ostream)
        scf_results_not_used = scf_drv.compute(mixed, ao_basis)
        ostream.close()

        assert scf_drv.is_converged
        if comm.Get_rank() == mpi_master():
            assert f'{warning}: 2 (I)' in Path(output_file).read_text()
