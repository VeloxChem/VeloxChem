import pytest

from veloxchem.veloxchemlib import mpi_master
from veloxchem.veloxchemlib import Molecule
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.scfrestdriver import ScfRestrictedDriver


@pytest.mark.solvers
class TestSmdSolvation:

    def run_smd_solvation(self, mol, xcfun_label, smd_solvent, ref_epsilon,
                          ref_solv_energy, *, ri):

        basis_label = 'def2-svp'
        bas = MolecularBasis.read(mol, basis_label, ostream=None)

        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.xcfun = xcfun_label

        scf_drv.solvation_model = 'smd'
        scf_drv.smd_solvent = smd_solvent
        scf_drv.ostream.mute()
        scf_results = scf_drv.compute(mol, bas)

        if scf_drv.rank == mpi_master():
            if ri:
                assert scf_results['ri_jk'] or scf_results['ri_coulomb']
                assert not scf_results['ri_fallback']

        if scf_drv.rank == mpi_master():
            assert scf_drv.cpcm_drv.epsilon == ref_epsilon
            assert abs(ref_solv_energy[0] - scf_drv.cpcm_drv.cpcm_epol) < 1.0e-4
            assert abs(ref_solv_energy[1] - scf_drv.smd_cds_energy) < 1.0e-3
            assert abs(sum(ref_solv_energy) - scf_drv.smd_energy) < 1.0e-3

    @pytest.mark.parametrize('ri', [False, True])
    def test_pbe0(self, ri):

        pytest.importorskip('rdkit')

        xyz_string = """9

        H  -1.9489660000  0.3684310000  0.0000000000
        O  -1.1900810000 -0.2164680000  0.0000000000
        C   0.0000000000  0.5547550000  0.0000000000
        C   1.1687830000 -0.4037250000  0.0000000000
        H   0.0394610000  1.1978290000  0.8849450000
        H   0.0394610000  1.1978290000 -0.8849450000
        H   2.1117090000  0.1417520000  0.0000000000
        H   1.1331390000 -1.0401400000 -0.8830790000
        H   1.1331390000 -1.0401400000  0.8830790000
        """
        mol = Molecule.read_xyz_string(xyz_string)

        self.run_smd_solvation(
            mol,
            xcfun_label='pbe0',
            smd_solvent='water',
            ref_epsilon=78.355,
            ref_solv_energy=[-0.01208379720722, 0.00383188957126],
            ri=ri)

    def test_get_solvation_energy(self):

        pytest.importorskip('rdkit')

        mol = Molecule.read_xyz_string("""3
        xyz
        O   0.0000000   0.0000000   0.0000000
        H   0.0000000   0.7600000   0.5900000
        H   0.0000000  -0.7600000   0.5900000
        """)
        bas = MolecularBasis.read(mol, 'sto-3g', ostream=None)

        scf_drv = ScfRestrictedDriver()
        scf_drv.solvation_model = 'smd'
        scf_drv.smd_solvent = 'water'
        scf_drv.ostream.mute()
        scf_drv.compute(mol, bas)

        solv_energy = scf_drv.get_solvation_energy()

        if scf_drv.rank == mpi_master():
            assert solv_energy == scf_drv.smd_energy
            assert abs(-0.007953941928336795 - solv_energy) < 1.0e-6
        else:
            assert solv_energy is None
