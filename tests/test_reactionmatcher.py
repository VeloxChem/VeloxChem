import pytest
import sys
from pathlib import Path

from veloxchem.molecule import Molecule
from veloxchem.evbdriver import EvbDriver
from veloxchem.reactionmatcher import ReactionMatcher
from veloxchem.outputstream import OutputStream
from veloxchem.errorhandler import VeloxChemError

try:
    import openmm
    import rdkit
except ImportError:
    pass


@pytest.mark.skipif(('openmm' not in sys.modules)
                    or ('rdkit' not in sys.modules),
                    reason='openmm or rdkit not available')
class TestReactionMatcher:

    def run_graph_matcher(
            self,
            rea_smiles=None,
            pro_smiles=None,
            rea=None,
            pro=None,
            breaking_bonds=set(),
            forming_bonds=set(),
    ):
        if rea_smiles is not None:
            rea = []
            for smiles in rea_smiles:
                mol = Molecule.read_smiles(smiles)
                rea.append(mol)

        if pro_smiles is not None:
            pro = []
            for smiles in pro_smiles:
                mol = Molecule.read_smiles(smiles)
                pro.append(mol)

        rea_charges = []
        for mol in rea:
            q = [mol.get_charge() / mol.number_of_atoms()
                 ] * mol.number_of_atoms()
            rea_charges.append(q)

        pro_charges = []
        for mol in pro:
            q = [mol.get_charge() / mol.number_of_atoms()
                 ] * mol.number_of_atoms()
            pro_charges.append(q)

        evb = EvbDriver()
        evb.ostream.mute()
        evb.ffbuilder.reparameterize_bonds = False
        evb.ffbuilder.optimize_ff = False
        evb.build_ff_from_molecules(
            rea,
            pro,
            reactant_partial_charges=rea_charges,
            product_partial_charges=pro_charges,
            forced_breaking_bonds=breaking_bonds,
            forced_forming_bonds=forming_bonds,
        )
        # One step, so one entry in each per-step list.
        return evb.breaking_bonds[0], evb.forming_bonds[0]

    def test_reactionmatcher(self):
        breaking_bonds, forming_bonds = self.run_graph_matcher(
            ['CCO'],
            ['O', 'C=C'],
        )
        # The three hydrogens on the terminal carbon (atom 0) of 'CCO'
        # are symmetry equivalent and can each be the transferred hydrogen.
        option1 = breaking_bonds == {(1, 2),
                                     (0, 3)} and forming_bonds == {(2, 3)}
        option2 = breaking_bonds == {(1, 2),
                                     (0, 4)} and forming_bonds == {(2, 4)}
        option3 = breaking_bonds == {(1, 2),
                                     (0, 5)} and forming_bonds == {(2, 5)}
        assert option1 or option2 or option3

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            ['[Cl-]', 'CCBr'],
            ['[Br-]', 'CCCl'],
        )
        assert breaking_bonds == {(2, 3)}
        assert forming_bonds == {(0, 2)}

        # Needs monomorphism in find forming edges
        breaking_bonds, forming_bonds = self.run_graph_matcher(
            ['C#C', 'CN=[N+]=[N-]'],
            ['CN1N=NC=C1'],
        )
        option1 = breaking_bonds == set() and forming_bonds == {(0, 7), (1, 5)}
        option2 = breaking_bonds == set() and forming_bonds == {(1, 7), (0, 5)}
        assert option1 or option2

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            ['C1=CCCCC1'],
            ['C=C', 'C=CC=C'],
        )
        assert breaking_bonds == {(2, 3), (4, 5)}
        assert forming_bonds == set()

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            ['C1CC=CCC1'],
            ['C=C', 'C=CC=C'],
        )
        assert breaking_bonds == {(0, 1), (4, 5)}
        assert forming_bonds == set()

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            ['O', 'C(C(=O)O)([O-])'],
            ['O', 'C(=C(O)[O-])O'],
            breaking_bonds={(1, 3)},
        )
        assert breaking_bonds == {(3, 8), (0, 2)}
        assert forming_bonds == {(0, 8), (2, 7)}

        # Needs monomorphism in find breaking edges
        breaking_bonds, forming_bonds = self.run_graph_matcher(
            ['CCCCC=N'],
            ['CC3CCCN3'],
        )
        option1 = breaking_bonds == {(1, 9)} and forming_bonds == {(4, 9),
                                                                   (1, 5)}
        option2 = breaking_bonds == {(1, 10)} and forming_bonds == {(4, 10),
                                                                    (1, 5)}
        option3 = breaking_bonds == {(0, 1)} and forming_bonds == {(0, 4),
                                                                   (1, 5)}
        assert option1 or option2 or option3
        # load forcefields

    @pytest.mark.timeconsuming
    def test_copper_complex_1(self):
        data_path = Path(__file__).parent / 'data'
        rea1 = Molecule.read_xyz_file(str(data_path / 'reamatcher_cu-tfe.xyz'))
        rea2 = Molecule.read_xyz_file(str(data_path / 'reamatcher_c-s.xyz'))
        pro1 = Molecule.read_smiles('c1ccccc1[CH]C')
        pro2 = Molecule.read_xyz_file(str(data_path /
                                          'reamatcher_CuOS-tfe.xyz'))

        pro1.set_multiplicity(2)
        pro2.set_multiplicity(2)

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            rea=[rea1, rea2],
            pro=[pro1, pro2],
            breaking_bonds={(72, 77)},
            forming_bonds={(52, 79)},
        )
        # Input is one-indexed, but inner representation is zero-indexed
        assert breaking_bonds == {(71, 76)}
        assert forming_bonds == {(51, 78)}

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            rea=[rea1, rea2],
            pro=[pro1, pro2],
            breaking_bonds={(72, 77)},
        )
        assert breaking_bonds == {(71, 76)}
        assert forming_bonds == {(51, 78)} or forming_bonds == {(51, 79)}

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            rea=[rea1, rea2],
            pro=[pro1, pro2],
            forming_bonds={(52, 79)},
        )
        assert breaking_bonds == {(71, 76)}
        assert forming_bonds == {(51, 78)}

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            rea=[rea1, rea2],
            pro=[pro1, pro2],
        )
        assert breaking_bonds == {(71, 76)}
        assert forming_bonds == {(51, 78)} or forming_bonds == {(51, 79)}

    @pytest.mark.timeconsuming
    def test_taiwaniadduct(self):
        rea1_smiles = "[H][C@@]12[C@H](O)C3=C(C(=O)C(OC)=C(C(C)C)C3=O)[C@@]1(C)CCCC2(C)C"
        rea2_smiles = "[H][C@@]12CCC(=C)[C@H](CC=C(C)C=C)[C@@]1(C)CCC[C@@]2(C)C(=O)OC"
        pro_smiles = "[H][C@@]12[C@H](O)[C@@]34C(C[C@H]5C(=C)CC[C@]6([H])[C@]5(C)CCC[C@@]6(C)C(=O)OC)C(C)=CC[C@@]3(C(=O)C(OC)=C(C(C)C)C4=O)[C@@]1(C)CCCC2(C)C"
        pro_smiles_alt = "[H][C@@]12[C@H](O)[C@@]34CC=C(C)C(C[C@H]5C(=C)CC[C@]6([H])[C@]5(C)CCC[C@@]6(C)C(=O)OC)[C@@]3(C(=O)C(OC)=C(C(C)C)C4=O)[C@@]1(C)CCCC2(C)C"

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            rea_smiles=[rea1_smiles, rea2_smiles],
            pro_smiles=[pro_smiles],
        )

        assert breaking_bonds == set()
        assert forming_bonds == {(3, 59), (4, 63)}

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            rea_smiles=[rea2_smiles, rea1_smiles],
            pro_smiles=[pro_smiles_alt],
        )
        assert breaking_bonds == set()
        assert forming_bonds == {(11, 58), (7, 59)}

    @pytest.mark.timeconsuming
    def test_copper_complex_2(self):
        data_path = Path(__file__).parent / 'data'
        rea = Molecule.read_xyz_file(str(data_path / 'reamatcher_3plus.xyz'))

        pro = Molecule.read_xyz_file(str(data_path / 'reamatcher_5plus.xyz'))

        rea.set_charge(1)
        pro.set_charge(1)

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            rea=[rea],
            pro=[pro],
        )
        # Input is one-indexed, but inner representation is zero-indexed
        assert breaking_bonds == {(1, 99)}
        assert forming_bonds == {(42, 99), (36, 101)}

    def test_gold_complex(self):
        # 157-atom gold-catalyzed intermediate. The reactant and product are
        # nearly isomorphic (2 breaking + 2 forming bonds) but heavily
        # reordered, and contain many alike groups, which used to make the
        # symmetry check of the assist-id search take minutes.
        data_path = Path(__file__).parent / 'data'
        rea = Molecule.read_xyz_file(str(data_path / 'reamatcher_au_rea.xyz'))
        pro = Molecule.read_xyz_file(str(data_path / 'reamatcher_au_int.xyz'))

        breaking_bonds, forming_bonds = self.run_graph_matcher(
            rea=[rea],
            pro=[pro],
        )
        assert breaking_bonds == {(110, 117), (126, 127)}
        # Atoms 125 (C=O) and 126 (C-O-H) are the two resonance-equivalent
        # oxygens of a carboxyl group on C124, and atoms 150, 151 and 152 are
        # the equivalent oxygens of the sulfonate group on S149, which takes
        # the proton. Each choice gives a minimal mapping.
        carboxyl_bonds = [(117, 125), (117, 126)]
        sulfonate_bonds = [(127, 150), (127, 151), (127, 152)]
        assert forming_bonds in [{a, b}
                                 for a in carboxyl_bonds
                                 for b in sulfonate_bonds]

    def test_hydrogen_reduction(self):
        # SN2 on decyl chloride, large enough for the hydrogens to be reduced into their parent atoms
        rea = Molecule.read_smiles('CCCCCCCCCCCl.[OH-]')
        pro = Molecule.read_smiles('CCCCCCCCCCO.[Cl-]')

        rm = ReactionMatcher(ostream=OutputStream(None))
        rm.force_hydrogen_inclusion = False
        mapping, breaking_bonds, forming_bonds = rm.get_mapping(rea, pro)

        n_atoms = rea.number_of_atoms()
        assert len(mapping) == n_atoms
        assert sorted(mapping.values()) == list(range(n_atoms))
        rea_elems = rea.get_element_ids()
        pro_elems = pro.get_element_ids()
        assert all(rea_elems[i] == pro_elems[j] for i, j in mapping.items())
        assert breaking_bonds == {(9, 10)}
        assert forming_bonds == {(9, 32)}

    def test_time_limit(self):
        rea = Molecule.read_smiles('CCCCCCCCCCCl.[OH-]')
        pro = Molecule.read_smiles('CCCCCCCCCCO.[Cl-]')

        rm = ReactionMatcher(ostream=OutputStream(None))
        rm.max_time = 0
        with pytest.raises(VeloxChemError, match='time limit'):
            rm.get_mapping(rea, pro)
