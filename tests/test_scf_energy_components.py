from mpi4py import MPI
from pathlib import Path
import pytest

from veloxchem.veloxchemlib import mpi_master
from veloxchem.molecule import Molecule
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.outputstream import OutputStream
from veloxchem.scfrestdriver import ScfRestrictedDriver


@pytest.mark.solvers
class TestScfEnergyComponents:

    @staticmethod
    def get_molecule_and_basis():

        xyz_string = """
        3
        xyz
        O    1.2361419   1.0137761  -0.0612424
        H    0.5104418   0.8944555   0.5514190
        H    1.9926927   1.1973129   0.4956931
        """
        mol = Molecule.read_xyz_string(xyz_string)
        basis_label = 'def2-svp'
        bas = MolecularBasis.read(mol, basis_label, ostream=None)
        return mol, bas

    def run_scf_energy_components(self,
                                  tmp_path,
                                  mol,
                                  bas,
                                  ri,
                                  solvation_model=None,
                                  potfile=None,
                                  vdwfile=None,
                                  pe_potfile=None):

        fname = str(tmp_path / 'vlx_energy_components.out')

        comm = MPI.COMM_WORLD
        ostream = OutputStream.create_mpi_ostream(comm, fname)

        scf_drv = ScfRestrictedDriver(comm, ostream)
        scf_drv.ri = ri
        scf_drv.solvation_model = solvation_model
        scf_drv.point_charges = potfile
        scf_drv.qm_vdw_params = vdwfile
        scf_drv.potfile = pe_potfile
        scf_results = scf_drv.compute(mol, bas)

        energy_keys = [
            'Total Energy',
            'Electronic Energy',
            'Nuclear Repulsion Energy',
            'Nuclei-Point Charges Energy',
            'Electrostatic Solvation Energy',
            'SMD Solvation Energy',
            '... ENP contribution',
            '... CDS contribution',
            'Polarizable Embedding Energy',
            'Electrostatic Contribution',
            'Induced Contribution',
        ]

        # lines that break down another line, not terms of the total
        pe_parts = ['Electrostatic Contribution', 'Induced Contribution']

        energy_components = {}

        if scf_drv.rank == mpi_master():
            if ri:
                assert scf_results['ri_jk'] or scf_results['ri_coulomb']
                assert not scf_results['ri_fallback']

            with open(fname, 'r') as fh:
                for line in fh:
                    for key in energy_keys:
                        if key in line and ':' in line:
                            content = line.split(':')
                            assert content[0].strip() == key
                            energy_components[key] = float(
                                content[1].split()[0])

            assert 'Total Energy' in energy_components

            total_energy = energy_components['Total Energy']
            sum_of_components = sum([
                val for key, val in energy_components.items()
                if key != 'Total Energy' and not key.startswith('...') and
                key not in pe_parts
            ])
            assert abs(total_energy - sum_of_components) < 1.0e-9

            if 'SMD Solvation Energy' in energy_components:
                sum_of_smd_components = sum([
                    val for key, val in energy_components.items()
                    if key.startswith('...')
                ])
                assert abs(energy_components['SMD Solvation Energy'] -
                           sum_of_smd_components) < 1.0e-9

            if 'Polarizable Embedding Energy' in energy_components:
                sum_of_pe_components = sum(
                    [energy_components[key] for key in pe_parts])
                assert abs(energy_components['Polarizable Embedding Energy'] -
                           sum_of_pe_components) < 1.0e-9

    @pytest.mark.parametrize('ri', [False, True])
    def test_scf_with_point_charges_and_vdw(self, tmp_path, ri):

        mol, bas = self.get_molecule_and_basis()

        here = Path(__file__).parent
        potfile = str(here / 'data' / 'pe_water.pot')
        vdwfile = str(here / 'data' / 'pe_water.qm_vdw_params.txt')

        self.run_scf_energy_components(tmp_path,
                                       mol,
                                       bas,
                                       ri,
                                       potfile=potfile,
                                       vdwfile=vdwfile)

    @pytest.mark.parametrize('ri', [False, True])
    def test_scf_with_point_charges(self, tmp_path, ri):

        mol, bas = self.get_molecule_and_basis()

        here = Path(__file__).parent
        potfile = str(here / 'data' / 'pe_water.pot')

        self.run_scf_energy_components(tmp_path, mol, bas, ri, potfile=potfile)

    @pytest.mark.parametrize('ri', [False, True])
    def test_scf_with_pe(self, tmp_path, ri):

        mol, bas = self.get_molecule_and_basis()

        # the two waters of data/pe_water.pot, with polarizable oxygens
        pe_potfile = tmp_path / 'pe_two_waters.pot'
        pe_potfile.write_text("""
            @environment
            units: angstrom
            xyz:
            O  -0.9957202   0.0160415   1.2422556  HOH  1  O
            H  -1.4542703  -0.5669741   1.8472817  HOH  1  H1
            H  -0.9377950  -0.4817912   0.4267562  HOH  1  H2
            O  -0.2432343  -1.0198566  -1.1953808  HOH  2  O
            H   0.4367536  -0.3759433  -0.9973297  HOH  2  H1
            H  -0.5031835  -0.8251492  -2.0957959  HOH  2  H2
            @end
            @charges
            O  -0.67444408  HOH
            H   0.33722206  HOH
            H   0.33722206  HOH
            @end
            @polarizabilities
            O  9.718  0.0  0.0  9.718  0.0  9.718  HOH
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH
            @end
        """)

        self.run_scf_energy_components(tmp_path,
                                       mol,
                                       bas,
                                       ri,
                                       pe_potfile=str(pe_potfile))

    @pytest.mark.parametrize('ri', [False, True])
    def test_scf_with_cpcm(self, tmp_path, ri):

        mol, bas = self.get_molecule_and_basis()

        self.run_scf_energy_components(tmp_path,
                                       mol,
                                       bas,
                                       ri,
                                       solvation_model='cpcm')

    @pytest.mark.parametrize('ri', [False, True])
    def test_scf_with_smd(self, tmp_path, ri):

        pytest.importorskip('rdkit')

        mol, bas = self.get_molecule_and_basis()

        self.run_scf_energy_components(tmp_path,
                                       mol,
                                       bas,
                                       ri,
                                       solvation_model='smd')
