from pathlib import Path
import inspect
import pickle

from mpi4py import MPI
import pytest

from veloxchem.veloxchemlib import BasisFunction
from veloxchem.veloxchemlib import AtomBasis
from veloxchem.veloxchemlib import mpi_master
from veloxchem.errorhandler import VeloxChemError
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.molecule import Molecule
from veloxchem.mpitask import MpiTask
from veloxchem.outputstream import OutputStream


class TestMolecularBasis:

    def get_hydrogen_svp_1s(self):

        bf = BasisFunction(
            [1.301070100000e+01, 1.962257200000e+00, 4.445379600000e-01],
            [1.968215800000e-02, 1.379652400000e-01, 4.783193500000e-01], 0)
        bf.normalize()

        return bf

    def get_hydrogen_svp_2s(self):

        bf = BasisFunction([1.219496200000e-01], [1.000000000000e+00], 0)
        bf.normalize()

        return bf

    def get_hydrogen_svp_1p(self):

        bf = BasisFunction([8.000000000000e-01], [1.000000000000e+00], 1)
        bf.normalize()

        return bf

    def get_hydrogen_svp_2p(self):

        bf = BasisFunction([1.170409905000e-01], [1.000000000000e+00], 1)
        bf.normalize()

        return bf

    def get_hydrogen_svp(self):

        return AtomBasis([
            self.get_hydrogen_svp_1s(),
            self.get_hydrogen_svp_2s(),
            self.get_hydrogen_svp_1p()
        ], 'DEF2-SVP', 1)

    def get_oxygen_svp_1s(self):

        bf = BasisFunction([
            2.266176778500e+03, 3.408701019100e+02, 7.736313516700e+01,
            2.147964494000e+01, 6.658943312400e+00
        ], [
            -5.343180992600e-03, -3.989003923000e-02, -1.785391198500e-01,
            -4.642768495900e-01, -4.430974517200e-01
        ], 0)
        bf.normalize()

        return bf

    def get_oxygen_svp_2s(self):

        bf = BasisFunction([8.097597566800e-01], [1.000000000000e+00], 0)
        bf.normalize()

        return bf

    def get_oxygen_svp_3s(self):

        bf = BasisFunction([2.553077223400e-01], [1.000000000000e+00], 0)
        bf.normalize()

        return bf

    def get_oxygen_svp_1p(self):

        bf = BasisFunction(
            [1.772150431700e+01, 3.863550544000e+00, 1.048092088300e+00],
            [4.339457319300e-02, 2.309412076500e-01, 5.137531106400e-01], 1)
        bf.normalize()

        return bf

    def get_oxygen_svp_2p(self):

        bf = BasisFunction([2.764154441100e-01], [1.000000000000e+00], 1)
        bf.normalize()

        return bf

    def get_oxygen_svp_1d(self):

        bf = BasisFunction([1.200000000000e+00], [1.000000000000e+00], 2)
        bf.normalize()

        return bf

    def get_oxygen_svp(self):

        return AtomBasis([
            self.get_oxygen_svp_1s(),
            self.get_oxygen_svp_2s(),
            self.get_oxygen_svp_3s(),
            self.get_oxygen_svp_1p(),
            self.get_oxygen_svp_2p(),
            self.get_oxygen_svp_1d()
        ], 'DEF2-SVP', 8)

    def get_hydrogen_svp_red(self):

        return AtomBasis(
            [self.get_hydrogen_svp_1s(),
             self.get_hydrogen_svp_2s()], 'DEF2-SVP(Valence)', 1)

    def get_oxygen_svp_red(self):

        return AtomBasis([
            self.get_oxygen_svp_1s(),
            self.get_oxygen_svp_2s(),
            self.get_oxygen_svp_3s(),
            self.get_oxygen_svp_1p(),
            self.get_oxygen_svp_2p()
        ], 'DEF2-SVP(Valence)', 8)

    def get_hydrogen_svpd(self):

        return AtomBasis([
            self.get_hydrogen_svp_1s(),
            self.get_hydrogen_svp_2s(),
            self.get_hydrogen_svp_1p(),
            self.get_hydrogen_svp_2p()
        ], 'DEF2-SVPD', 1)

    def get_h2o(self):

        h2ostr = """O   0.000   0.000  -1.000
                    H   0.000   1.400  -2.100
                    H   0.000  -1.400  -2.100"""

        return Molecule.read_str(h2ostr, 'au')

    def get_h2o_svp(self):

        o_bas = self.get_oxygen_svp()
        h_bas = self.get_hydrogen_svp()

        return MolecularBasis([o_bas, h_bas], [0, 1, 1])

    def get_h2o_mixed(self):

        o_bas = self.get_oxygen_svp()
        h_bas = self.get_hydrogen_svp()
        h_basp = self.get_hydrogen_svpd()

        return MolecularBasis([o_bas, h_bas, h_basp], [0, 1, 2])

    def test_constructor(self):

        h2o = self.get_h2o()
        a_basis = MolecularBasis.read(h2o, 'DEF2-SVP', ostream=None)
        assert a_basis.get_label() == 'DEF2-SVP'
        b_basis = self.get_h2o_svp()
        assert a_basis == b_basis

    def test_constructor_dict(self):

        h2o = self.get_h2o()
        bdict = {'3': 'DEF2-SVPD'}
        a_basis = MolecularBasis.read_dict(h2o, 'DEF2-SVP', bdict, ostream=None)
        assert a_basis.get_label() == 'MIXED-BASIS-SETS'
        b_basis = self.get_h2o_mixed()
        assert a_basis == b_basis

    def test_read_dict_with_ghost_atoms(self):

        mol = Molecule.read_molecule_string("""O     0.000   0.000   0.000
               H     0.000   0.760   0.580
               H     0.000  -0.760   0.580
               Bq_O  3.000   0.000   0.000
               Bq_H  3.000   0.760   0.580""")

        # each ghost atom has the basis set of its own element
        a_basis = MolecularBasis.read_dict(mol, 'cc-pvdz', {}, ostream=None)
        b_basis = MolecularBasis.read(mol, 'cc-pvdz', ostream=None)
        assert a_basis.get_dimensions_of_basis() == 43
        assert a_basis == b_basis

    def test_read_dict_with_ecp(self):

        mol = Molecule.read_molecule_string("""H   0.000   0.000   0.000
               I   0.000   0.000   1.610""")

        a_basis = MolecularBasis.read_dict(mol, 'cc-pvdz', {'2': 'def2-svp'},
                                           ostream=None)
        assert a_basis.has_ecp()
        assert a_basis.get_number_of_ecp_core_electrons() == [0, 28]

    def test_ghost_atom_does_not_share_ecp(self):

        # a ghost atom (Bq_I) has the basis functions of iodine but no ECP; it
        # does not share the atom basis of a real iodine atom with the def2
        # ECP, whichever of the two comes first
        real_first = Molecule.read_molecule_string(
            """H     0.000   0.000   0.000
               I     0.000   0.000   1.610
               Bq_I  0.000   0.000   6.000""")
        ghost_first = Molecule.read_molecule_string(
            """Bq_I  0.000   0.000   6.000
               H     0.000   0.000   0.000
               I     0.000   0.000   1.610""")

        basis = MolecularBasis.read(real_first, 'def2-svp', ostream=None)
        assert basis.get_number_of_ecp_core_electrons() == [0, 28, 0]
        assert list(real_first.get_effective_nuclear_charges(basis)) == [
            1.0, 25.0, 0.0
        ]

        basis = MolecularBasis.read(ghost_first, 'def2-svp', ostream=None)
        assert basis.get_number_of_ecp_core_electrons() == [0, 0, 28]
        assert list(ghost_first.get_effective_nuclear_charges(basis)) == [
            0.0, 1.0, 25.0
        ]

    def test_read_dict_with_atom_basis_labels(self):

        mol = Molecule.read_molecule_string(
            """O   0.000   0.000  -1.000  def2-svpd
               H   0.000   1.400  -2.100
               H   0.000  -1.400  -2.100""",
            units='au')

        # the basis set labels of the atoms in the molecule are applied
        a_basis = MolecularBasis.read_dict(mol, 'def2-svp', {}, ostream=None)
        b_basis = MolecularBasis.read(mol, 'def2-svp', ostream=None)
        assert a_basis == b_basis

        # the dictionary takes precedence over the labels in the molecule
        a_basis = MolecularBasis.read_dict(mol, 'def2-svp', {'1': 'def2-svp'},
                                           ostream=None)
        b_basis = MolecularBasis.read(self.get_h2o(), 'def2-svp', ostream=None)
        assert a_basis == b_basis

    def test_read_dict_default_ostream(self):

        # as in read, no output stream is created when the module is imported
        for method in (MolecularBasis.read, MolecularBasis.read_dict):
            params = inspect.signature(method).parameters
            assert params['ostream'].default is None

    def test_pickle(self):

        a_basis = self.get_h2o_svp()
        bobj = pickle.dumps(a_basis)
        b_basis = pickle.loads(bobj)
        assert a_basis == b_basis

    def test_add(self):

        a_basis = self.get_h2o_svp()

        o_bas = self.get_oxygen_svp()
        h_bas = self.get_hydrogen_svp()
        b_basis = MolecularBasis()
        b_basis.add(o_bas)
        b_basis.add(h_bas)
        b_basis.add(h_bas)
        assert a_basis == b_basis

    def test_reduce_to_valence_basis(self):

        basis = self.get_h2o_svp()
        a_basis = basis.reduce_to_valence_basis()
        o_bas = self.get_oxygen_svp_red()
        h_bas = self.get_hydrogen_svp_red()
        b_basis = MolecularBasis()
        b_basis.add(o_bas)
        b_basis.add(h_bas)
        b_basis.add(h_bas)
        assert a_basis == b_basis

    def test_slice(self):

        ref_basis = self.get_h2o_svp()

        o_bas = self.get_oxygen_svp()
        h_bas = self.get_hydrogen_svp()

        a_basis = MolecularBasis([o_bas, h_bas], [0, 1])
        b_basis = ref_basis.slice([0, 1])
        assert a_basis == b_basis
        b_basis = ref_basis.slice([0, 2])
        assert a_basis == b_basis

        a_basis = MolecularBasis([o_bas], [0])
        b_basis = ref_basis.slice([0])
        assert a_basis == b_basis

        a_basis = MolecularBasis([h_bas], [0])
        b_basis = ref_basis.slice([1])
        assert a_basis == b_basis
        b_basis = ref_basis.slice([2])
        assert a_basis == b_basis

        a_basis = MolecularBasis([h_bas], [0, 0])
        b_basis = ref_basis.slice([1, 2])
        assert a_basis == b_basis

    def test_basis_sets(self):

        basis = self.get_h2o_svp()
        bsets = basis.basis_sets()
        assert len(bsets) == 2
        o_bas = self.get_oxygen_svp()
        assert o_bas == bsets[0]
        h_bas = self.get_hydrogen_svp()
        assert h_bas == bsets[1]

    def test_basis_sets_indices(self):

        basis = self.get_h2o_svp()
        indexes = basis.basis_sets_indices()
        assert indexes == [0, 1, 1]

    def test_max_angular_momentum(self):

        basis = self.get_h2o_svp()
        assert basis.max_angular_momentum() == 2
        assert basis.max_angular_momentum([0, 1]) == 2
        assert basis.max_angular_momentum([0, 2]) == 2
        assert basis.max_angular_momentum([1, 2]) == 1

    def test_basis_functions(self):

        # oxygen basis functions
        o1s = self.get_oxygen_svp_1s()
        o2s = self.get_oxygen_svp_2s()
        o3s = self.get_oxygen_svp_3s()
        o1p = self.get_oxygen_svp_1p()
        o2p = self.get_oxygen_svp_2p()
        o1d = self.get_oxygen_svp_1d()

        # hydrogen basis functions
        h1s = self.get_hydrogen_svp_1s()
        h2s = self.get_hydrogen_svp_2s()
        h1p = self.get_hydrogen_svp_1p()

        # set up basis set for water
        basis = self.get_h2o_svp()

        # test generic getter for basis functions
        a_bfs = basis.basis_functions()
        b_bfs = [o1s, o2s, o3s, o1p, o2p, o1d, h1s, h2s, h1p, h1s, h2s, h1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([1, 2])
        b_bfs = [h1s, h2s, h1p, h1s, h2s, h1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([0, 2])
        b_bfs = [o1s, o2s, o3s, o1p, o2p, o1d, h1s, h2s, h1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions(0)
        b_bfs = [o1s, o2s, o3s, h1s, h2s, h1s, h2s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([1, 2], 0)
        b_bfs = [h1s, h2s, h1s, h2s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([0, 2], 0)
        b_bfs = [o1s, o2s, o3s, h1s, h2s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions(1)
        b_bfs = [o1p, o2p, h1p, h1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([1, 2], 1)
        b_bfs = [h1p, h1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([0, 2], 1)
        b_bfs = [o1p, o2p, h1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions(2)
        b_bfs = [o1d]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([1, 2], 2)
        assert len(a_bfs) == 0

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([0, 2], 2)
        b_bfs = [o1d]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions(0, 5)
        b_bfs = [o1s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([1, 2], 0, 5)
        assert len(a_bfs) == 0

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([0, 2], 0, 5)
        b_bfs = [o1s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions(0, 3)
        b_bfs = [h1s, h1s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([1, 2], 0, 3)
        b_bfs = [h1s, h1s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([0, 2], 0, 3)
        b_bfs = [h1s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions(0, 1)
        b_bfs = [o2s, o3s, h2s, h2s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([1, 2], 0, 1)
        b_bfs = [h2s, h2s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([0, 2], 0, 1)
        b_bfs = [o2s, o3s, h2s]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions(1, 3)
        b_bfs = [o1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([1, 2], 1, 3)
        assert len(a_bfs) == 0

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([0, 2], 1, 3)
        b_bfs = [o1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions(1, 1)
        b_bfs = [o2p, h1p, h1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([1, 2], 1, 1)
        b_bfs = [h1p, h1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

        # test generic getter for basis functions
        a_bfs = basis.basis_functions([0, 2], 1, 1)
        b_bfs = [o2p, h1p]
        assert len(a_bfs) == len(b_bfs)
        for bfa, bfb in zip(a_bfs, b_bfs):
            assert bfa == bfb

    def test_atomic_indices(self):

        # set up basis for water
        basis = self.get_h2o_svp()

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices()
        b_indexes = [0, 0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([1, 2])
        b_indexes = [1, 1, 1, 2, 2, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([0, 2])
        b_indexes = [0, 0, 0, 0, 0, 0, 2, 2, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices(0)
        b_indexes = [0, 0, 0, 1, 1, 2, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([1, 2], 0)
        b_indexes = [1, 1, 2, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([0, 2], 0)
        b_indexes = [0, 0, 0, 2, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices(1)
        b_indexes = [0, 0, 1, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([1, 2], 1)
        b_indexes = [1, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([0, 2], 1)
        b_indexes = [0, 0, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices(2)
        b_indexes = [0]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([1, 2], 2)
        assert len(a_indexes) == 0

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([0, 2], 2)
        b_indexes = [0]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices(0, 5)
        b_indexes = [0]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([1, 2], 0, 5)
        assert len(a_indexes) == 0

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([0, 2], 0, 5)
        b_indexes = [0]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices(0, 3)
        b_indexes = [1, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([1, 2], 0, 3)
        b_indexes = [1, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([0, 2], 0, 3)
        b_indexes = [2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([2, 1], 0, 3)
        b_indexes = [2, 1]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices(0, 1)
        b_indexes = [0, 0, 1, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([1, 2], 0, 1)
        b_indexes = [1, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([0, 2], 0, 1)
        b_indexes = [0, 0, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([2, 0, 1], 0, 1)
        b_indexes = [2, 0, 0, 1]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices(1, 3)
        b_indexes = [0]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([1, 2], 1, 3)
        assert len(a_indexes) == 0

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([0, 2], 1, 3)
        b_indexes = [0]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices(1, 1)
        b_indexes = [0, 1, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([1, 2], 1, 1)
        b_indexes = [1, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([0, 2], 1, 1)
        b_indexes = [0, 2]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices(2, 1)
        b_indexes = [0]
        assert a_indexes == b_indexes

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([1, 2], 2, 1)
        assert len(a_indexes) == 0

        # test getter for atomic indexes
        a_indexes = basis.atomic_indices([0, 2], 2, 1)
        b_indexes = [0]
        assert a_indexes == b_indexes

    def test_total_number_of_basis_functions(self):

        basis = self.get_h2o_svp()

        # total count matches the sum over angular momenta

        assert basis.number_of_basis_functions() == 12
        assert basis.number_of_basis_functions() == sum(
            [basis.number_of_basis_functions(i) for i in range(4)])

        # and matches the number of basis functions actually returned

        assert basis.number_of_basis_functions() == len(basis.basis_functions())

    def test_number_of_basis_functions(self):

        # set up basis for water
        basis = self.get_h2o_svp()

        # test number of basis functions
        assert basis.number_of_basis_functions(0) == 7
        assert basis.number_of_basis_functions(1) == 4
        assert basis.number_of_basis_functions(2) == 1
        assert basis.number_of_basis_functions(3) == 0

        # test number of basis functions
        assert basis.number_of_basis_functions([1, 2], 0) == 4
        assert basis.number_of_basis_functions([1, 2], 1) == 2
        assert basis.number_of_basis_functions([1, 2], 2) == 0
        assert basis.number_of_basis_functions([1, 2], 3) == 0

        # test number of basis functions
        assert basis.number_of_basis_functions([0, 2], 0) == 5
        assert basis.number_of_basis_functions([0, 2], 1) == 3
        assert basis.number_of_basis_functions([0, 2], 2) == 1
        assert basis.number_of_basis_functions([0, 2], 3) == 0

        # test number of basis functions
        assert basis.number_of_basis_functions(0, 5) == 1
        assert basis.number_of_basis_functions(0, 3) == 2
        assert basis.number_of_basis_functions(0, 1) == 4
        assert basis.number_of_basis_functions(1, 3) == 1
        assert basis.number_of_basis_functions(1, 1) == 3
        assert basis.number_of_basis_functions(2, 1) == 1

        # test number of basis functions
        assert basis.number_of_basis_functions([1, 2], 0, 5) == 0
        assert basis.number_of_basis_functions([1, 2], 0, 3) == 2
        assert basis.number_of_basis_functions([1, 2], 0, 1) == 2
        assert basis.number_of_basis_functions([1, 2], 1, 3) == 0
        assert basis.number_of_basis_functions([1, 2], 1, 1) == 2
        assert basis.number_of_basis_functions([1, 2], 2, 1) == 0

        # test number of basis functions
        assert basis.number_of_basis_functions([0, 2], 0, 5) == 1
        assert basis.number_of_basis_functions([0, 2], 0, 3) == 1
        assert basis.number_of_basis_functions([0, 2], 0, 1) == 3
        assert basis.number_of_basis_functions([0, 2], 1, 3) == 1
        assert basis.number_of_basis_functions([0, 2], 1, 1) == 2
        assert basis.number_of_basis_functions([0, 2], 2, 1) == 1

    def test_number_of_primitive_basis_functions(self):

        # set up basis for water
        basis = self.get_h2o_svp()

        # test number of primitive basis functions
        assert basis.number_of_primitive_basis_functions(0) == 15
        assert basis.number_of_primitive_basis_functions(1) == 6
        assert basis.number_of_primitive_basis_functions(2) == 1
        assert basis.number_of_primitive_basis_functions(3) == 0

        # test number of primitive basis functions
        assert basis.number_of_primitive_basis_functions([1, 2], 0) == 8
        assert basis.number_of_primitive_basis_functions([1, 2], 1) == 2
        assert basis.number_of_primitive_basis_functions([1, 2], 2) == 0

        # test number of primitive basis functions
        assert basis.number_of_primitive_basis_functions([0, 2], 0) == 11
        assert basis.number_of_primitive_basis_functions([0, 2], 1) == 5
        assert basis.number_of_primitive_basis_functions([0, 2], 2) == 1

    def test_contraction_depths(self):

        # set up basis for water
        basis = self.get_h2o_svp()

        # test contraction depths
        assert basis.contraction_depths(0) == {1, 3, 5}
        assert basis.contraction_depths(1) == {1, 3}
        assert basis.contraction_depths(2) == {1}

        # test contraction depths
        assert basis.contraction_depths([1, 2], 0) == {1, 3}
        assert basis.contraction_depths([1, 2], 1) == {1}
        assert basis.contraction_depths([1, 2], 2) == set()

        # test contraction depths
        assert basis.contraction_depths([0, 2], 0) == {1, 3, 5}
        assert basis.contraction_depths([0, 2], 1) == {1, 3}
        assert basis.contraction_depths([0, 2], 2) == {1}

    def test_get_dimensions_of_basis(self):

        # set up basis for water
        basis = self.get_h2o_svp()

        # test basis dimensions
        assert basis.get_dimensions_of_basis() == 24

        # test partial basis dimensions
        assert basis.get_dimensions_of_basis(0) == 0
        assert basis.get_dimensions_of_basis(1) == 7
        assert basis.get_dimensions_of_basis(2) == 19
        assert basis.get_dimensions_of_basis(3) == 24

    def test_get_dimensions_of_primitive_basis(self):

        # set up basis for water
        basis = self.get_h2o_svp()

        # test basis dimensions
        assert basis.get_dimensions_of_primitive_basis() == 38

    def test_get_index_map(self):

        # set up basis for water
        basis = self.get_h2o_svp()

        # test compressed indexes map
        assert basis.get_index_map(0, 5) == [7, 0]
        assert basis.get_index_map(0, 3) == [7, 3, 5]
        assert basis.get_index_map(0, 1) == [7, 1, 2, 4, 6]

        # test compressed indexes map
        assert basis.get_index_map(1, 5) == [4]
        assert basis.get_index_map(1, 3) == [4, 7]
        assert basis.get_index_map(1, 1) == [4, 8, 9, 10]

        # test compressed indexes map
        assert basis.get_index_map(2, 5) == [1]
        assert basis.get_index_map(2, 3) == [1]
        assert basis.get_index_map(2, 1) == [1, 19]

        # test compressed indexes map
        assert basis.get_index_map([1, 2], 0, 5) == [7]
        assert basis.get_index_map([1, 2], 0, 3) == [7, 3, 5]
        assert basis.get_index_map([1, 2], 0, 1) == [7, 4, 6]
        assert basis.get_index_map([2, 1], 0, 3) == [7, 5, 3]

        # test compressed indexes map
        assert basis.get_index_map([1, 2], 1, 5) == [4]
        assert basis.get_index_map([1, 2], 1, 3) == [4]
        assert basis.get_index_map([1, 2], 1, 1) == [4, 9, 10]

        # test compressed indexes map
        assert basis.get_index_map([1, 2], 2, 5) == [1]
        assert basis.get_index_map([1, 2], 2, 3) == [1]
        assert basis.get_index_map([1, 2], 2, 1) == [1]

        # test compressed indexes map
        assert basis.get_index_map([0, 2], 0, 5) == [7, 0]
        assert basis.get_index_map([0, 2], 0, 3) == [7, 5]
        assert basis.get_index_map([0, 2], 0, 1) == [7, 1, 2, 6]

        # test compressed indexes map
        assert basis.get_index_map([0, 2], 1, 5) == [4]
        assert basis.get_index_map([0, 2], 1, 3) == [4, 7]
        assert basis.get_index_map([0, 2], 1, 1) == [4, 8, 10]

        # test compressed indexes map
        assert basis.get_index_map([0, 2], 2, 5) == [1]
        assert basis.get_index_map([0, 2], 2, 3) == [1]
        assert basis.get_index_map([0, 2], 2, 1) == [1, 19]

    def test_mpi_bcast(self):

        comm = MPI.COMM_WORLD

        a_basis = None
        if comm.Get_rank() == 0:
            a_basis = self.get_h2o_svp()
            assert a_basis.get_label() == 'DEF2-SVP'
        a_basis = comm.bcast(a_basis)
        b_basis = self.get_h2o_svp()
        assert a_basis == b_basis

    def test_read_auxiliary_basis(self):

        # NOTE: the basis set label given to an atom in the molecule names its
        # orbital basis set. An auxiliary basis set is the basis set asked for
        # on every atom; it once took the labelled atom's orbital basis set as
        # its fitting functions.
        labelled = Molecule.read_molecule_string(
            """O   0.000   0.000  -1.000  def2-svpd
               H   0.000   1.400  -2.100
               H   0.000  -1.400  -2.100""",
            units='au')

        orbital = MolecularBasis.read(labelled, 'def2-svp', ostream=None)
        assert orbital.get_label() == 'MIXED-BASIS-SETS'

        for aux_label in ('def2-universal-jkfit', 'def2-universal-jfit'):
            aux = MolecularBasis.read(labelled,
                                      aux_label,
                                      ostream=None,
                                      auxiliary_basis=True)
            expected = MolecularBasis.read(self.get_h2o(),
                                           aux_label,
                                           ostream=None)
            assert aux.get_label() == aux_label.upper()
            assert aux == expected

    def test_read_auxiliary_basis_without_ecp(self):

        # the def2 ECP of iodine goes with the orbital basis set only
        mol = Molecule.read_molecule_string("""H   0.000   0.000   0.000
               I   0.000   0.000   1.610""")

        orbital = MolecularBasis.read(mol, 'def2-svp', ostream=None)
        assert orbital.has_ecp()

        for aux_label in ('def2-universal-jkfit', 'def2-universal-jfit'):
            aux = MolecularBasis.read(mol,
                                      aux_label,
                                      ostream=None,
                                      auxiliary_basis=True)
            assert not aux.has_ecp()

    def get_hi(self):

        return Molecule.read_molecule_string("""H   0.000   0.000   0.000
               I   0.000   0.000   1.610""")

    def test_read_use_ecp(self):

        mol = self.get_hi()

        # a def2 basis set always gets DEF2-ECP and an ANO basis set never
        # does; use_ecp decides for the other basis sets
        ref_core_electrons = {
            'auto': {
                'sto-3g': [0, 0],
                'def2-svp': [0, 28],
                'ano-rcc-mb': [0, 0]
            },
            True: {
                'sto-3g': [0, 28],
                'def2-svp': [0, 28],
                'ano-rcc-mb': [0, 0]
            },
            False: {
                'sto-3g': [0, 0],
                'def2-svp': [0, 28],
                'ano-rcc-mb': [0, 0]
            },
        }

        values = {
            'auto': ['auto', 'AUTO'],
            True: [True, 'yes', 'True', 'y'],
            False: [False, 'no', 'False', 'n'],
        }

        for key, use_ecp_values in values.items():
            for use_ecp in use_ecp_values:
                for label, ref in ref_core_electrons[key].items():
                    basis = MolecularBasis.read(mol,
                                                label,
                                                ostream=None,
                                                use_ecp=use_ecp)
                    assert basis.get_number_of_ecp_core_electrons() == ref

        # the default is 'auto'
        basis = MolecularBasis.read(mol, 'sto-3g', ostream=None)
        assert not basis.has_ecp()

    def test_read_use_ecp_atom_basis_labels(self):

        mol = Molecule.read_molecule_string(
            """I   0.000   0.000   0.000  ano-rcc-mb
               I   0.000   0.000   2.670
               I   0.000   0.000   5.340  def2-svp""")

        # each atom follows the rule of its own basis set
        basis = MolecularBasis.read(mol, 'sto-3g', ostream=None, use_ecp='yes')
        assert basis.get_number_of_ecp_core_electrons() == [0, 28, 28]

        basis = MolecularBasis.read(mol, 'sto-3g', ostream=None, use_ecp='no')
        assert basis.get_number_of_ecp_core_electrons() == [0, 0, 28]

        # read_dict passes use_ecp on to read
        basis = MolecularBasis.read_dict(mol,
                                         'sto-3g', {'1': 'sto-3g'},
                                         ostream=None,
                                         use_ecp='yes')
        assert basis.get_number_of_ecp_core_electrons() == [28, 28, 28]

    def test_read_use_ecp_auxiliary_basis(self):

        mol = self.get_hi()

        for use_ecp in ('auto', 'yes', 'no'):
            aux = MolecularBasis.read(mol,
                                      'def2-universal-jkfit',
                                      ostream=None,
                                      auxiliary_basis=True,
                                      use_ecp=use_ecp)
            assert not aux.has_ecp()

    def test_read_use_ecp_dummy_and_ghost_atoms(self):

        # a dummy atom (Bq) and a ghost atom (Bq_I) have identifier 0 and get
        # no ECP; the ghost atom has the basis functions of iodine
        dummy = Molecule.read_molecule_string("""H   0.000   0.000   0.000
               I   0.000   0.000   1.610
               Bq  0.000   0.000   4.000""")
        ghost = Molecule.read_molecule_string("""H     0.000   0.000   0.000
               Bq_I  0.000   0.000   1.610""")

        for label in ('def2-svp', 'sto-3g'):
            for use_ecp in ('auto', 'yes', 'no'):
                basis = MolecularBasis.read(dummy,
                                            label,
                                            ostream=None,
                                            use_ecp=use_ecp)
                core_electrons = basis.get_number_of_ecp_core_electrons()
                assert core_electrons[2] == 0

                basis = MolecularBasis.read(ghost,
                                            label,
                                            ostream=None,
                                            use_ecp=use_ecp)
                assert not basis.has_ecp()
                assert basis.basis_sets()[1].get_identifier() == 53

        # with use_ecp, as with a def2 basis set, a ghost atom does not share
        # the ECP of a real atom of its element, whichever comes first
        real_first = Molecule.read_molecule_string(
            """H     0.000   0.000   0.000
               I     0.000   0.000   1.610
               Bq_I  0.000   0.000   6.000""")
        ghost_first = Molecule.read_molecule_string(
            """Bq_I  0.000   0.000   6.000
               H     0.000   0.000   0.000
               I     0.000   0.000   1.610""")

        basis = MolecularBasis.read(real_first,
                                    'sto-3g',
                                    ostream=None,
                                    use_ecp='yes')
        assert basis.get_number_of_ecp_core_electrons() == [0, 28, 0]

        basis = MolecularBasis.read(ghost_first,
                                    'sto-3g',
                                    ostream=None,
                                    use_ecp='yes')
        assert basis.get_number_of_ecp_core_electrons() == [0, 0, 28]

    @staticmethod
    def read_basis_output(molecule, label, use_ecp, fname):

        # each rank writes its own output file
        ostream = OutputStream(fname)
        MolecularBasis.read(molecule, label, ostream=ostream, use_ecp=use_ecp)
        ostream.close()
        return Path(fname).read_text()

    def test_read_use_ecp_warnings(self, tmp_path):

        mol = self.get_hi()
        fname = tmp_path / 'basis.out'

        out = self.read_basis_output(mol, 'def2-svp', 'no', fname)
        assert 'use_ecp: no does not apply to DEF2-SVP; DEF2-ECP is used' in out

        out = self.read_basis_output(mol, 'ano-rcc-mb', 'yes', fname)
        warning = 'use_ecp: yes does not apply to ANO-RCC-MB; DEF2-ECP is not used'
        assert warning in out

        # no warning when use_ecp is followed, or when no atom is from Rb on
        h2o = self.get_h2o()
        for m, label, use_ecp in [(mol, 'sto-3g', 'yes'),
                                  (mol, 'def2-svp', 'yes'),
                                  (mol, 'def2-svp', 'auto'),
                                  (h2o, 'def2-svp', 'no'),
                                  (h2o, 'ano-s-mb', 'yes')]:
            out = self.read_basis_output(m, label, use_ecp, fname)
            assert 'Atomic Basis' in out
            assert 'Warning' not in out

    def test_read_use_ecp_warnings_without_ostream(self, capsys):

        mol = self.get_hi()

        # without an output stream, only the warnings are printed, to
        # standard output
        MolecularBasis.read(mol, 'def2-svp', use_ecp='no')
        out = capsys.readouterr().out
        assert ('* Warning * MolecularBasis.read: use_ecp: no does not apply '
                'to DEF2-SVP; DEF2-ECP is used') in out
        assert 'Reading basis set' not in out

        # read_dict passes no output stream on to read
        MolecularBasis.read_dict(mol, 'ano-rcc-mb', {}, use_ecp='yes')
        out = capsys.readouterr().out
        assert ('* Warning * MolecularBasis.read: use_ecp: yes does not apply '
                'to ANO-RCC-MB; DEF2-ECP is not used') in out

        # nothing is printed when use_ecp is followed, or with an output
        # stream created with OutputStream(None)
        MolecularBasis.read(mol, 'def2-svp', use_ecp='yes')
        MolecularBasis.read(mol,
                            'def2-svp',
                            ostream=OutputStream(None),
                            use_ecp='no')
        assert capsys.readouterr().out == ''

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    def test_read_use_ecp_invalid(self):

        with pytest.raises(VeloxChemError,
                           match='parse_bool: invalid boolean input'):
            MolecularBasis.read(self.get_hi(),
                                'sto-3g',
                                ostream=None,
                                use_ecp='maybe')

    def test_read_use_ecp_input_file(self, tmp_path):

        # use_ecp: yes forces DEF2-ECP on iodine with the all-electron STO-3G
        # basis set
        inp_text = """@jobs
        task: scf
        @end

        @method settings
        basis: sto-3g
        use_ecp: yes
        @end

        @molecule
        charge: 0
        multiplicity: 1
        xyz:
        H   0.000   0.000   0.000
        I   0.000   0.000   1.610
        @end
        """

        # the input file is read on the master rank only
        comm = MPI.COMM_WORLD
        inpfile = None
        if comm.Get_rank() == mpi_master():
            inpfile = str(tmp_path / 'hi_sto3g_forced_def2_ecp.inp')
            Path(inpfile).write_text(inp_text)
        inpfile = comm.bcast(inpfile, root=mpi_master())

        task = MpiTask([inpfile, None])
        assert task.ao_basis.get_number_of_ecp_core_electrons() == [0, 28]

    @staticmethod
    def get_atom_rows(bas_str):

        # an atom row starts with two spaces and the element name
        return [
            line for line in bas_str.splitlines()
            if line.startswith('  ') and line[2:3].isalpha() and
            not line.startswith('  Atom')
        ]

    def test_main_basis_label_with_dummy_atoms(self):

        # three dummy atoms outnumber the two atoms with a basis set
        mol = Molecule.read_molecule_string("""H   0.000   0.000   0.000
               H   0.000   0.000   0.740
               Bq  0.000   0.000   3.000
               Bq  0.000   0.000   4.000
               Bq  0.000   0.000   5.000""")
        basis = MolecularBasis.read(mol, 'def2-svp', ostream=None)

        assert basis.get_main_basis_label() == 'DEF2-SVP'

    def test_main_basis_label_with_ghost_atoms(self):

        # the three ghost atoms carry the default basis set and outnumber the
        # two atoms with a replacement basis set
        mol = Molecule.read_molecule_string(
            """H     0.000   0.000   0.000  sto-3g
               H     0.000   0.000   0.740  sto-3g
               Bq_O  3.000   0.000   0.000
               Bq_H  3.000   0.760   0.580
               Bq_H  3.000  -0.760   0.580""")
        basis = MolecularBasis.read(mol, 'cc-pvdz', ostream=None)

        assert basis.get_main_basis_label() == 'CC-PVDZ'

        bas_str = basis.get_string('Atomic Basis')
        main = bas_str.split('Replacement Basis')[0]
        assert [row.split()[0] for row in self.get_atom_rows(main)
               ] == ['O', 'H']

    def test_get_label_with_dummy_and_ghost_atoms(self):

        for extra_atom in ('Bq    0.000   0.000   3.000',
                           'Bq_O  0.000   0.000   3.000'):
            mol = Molecule.read_molecule_string(
                'H     0.000   0.000   0.000\n' +
                'H     0.000   0.000   0.740\n' + extra_atom)
            basis = MolecularBasis.read(mol, 'def2-svp', ostream=None)
            assert basis.get_label() == 'DEF2-SVP'

    def test_get_string_with_dummy_atoms(self):

        mol = Molecule.read_molecule_string("""H   0.000   0.000   0.000
               H   0.000   0.000   0.740
               Bq  0.000   0.000   3.000
               Bq  0.000   0.000   4.000
               Bq  0.000   0.000   5.000""")
        bas_str = MolecularBasis.read(mol, 'def2-svp',
                                      ostream=None).get_string('Atomic Basis')

        assert 'Basis: DEF2-SVP' in bas_str
        assert 'Replacement Basis' not in bas_str
        assert [row.split()[0] for row in self.get_atom_rows(bas_str)] == ['H']

    def test_get_string_with_replacement_basis(self):

        mol = Molecule.read_molecule_string(
            """O   0.000   0.000   0.000
               H   0.000   0.760   0.580
               H   0.000  -0.760   0.580
               O   3.000   0.000   0.000
               H   3.000   0.760   0.580
               H   3.000  -0.760   0.580
               O   6.000   0.000   0.000  sto-3g
               H   6.000   0.760   0.580  sto-3g
               H   6.000  -0.760   0.580  sto-3g""")
        bas_str = MolecularBasis.read(mol, 'cc-pvdz',
                                      ostream=None).get_string('Atomic Basis')

        # one header for the replacement basis set, with all its elements
        assert bas_str.count('Basis: CC-PVDZ') == 1
        assert bas_str.count('Replacement Basis: STO-3G') == 1
        replacement = bas_str.split('Replacement Basis: STO-3G')[1]
        assert [row.split()[0] for row in self.get_atom_rows(replacement)
               ] == ['O', 'H']

        # without ECP, the rows of the main and the replacement basis sets
        # have the same width
        rows = self.get_atom_rows(bas_str)
        assert len(rows) == 4
        assert len(set(len(row) for row in rows)) == 1

    def test_get_string_with_ecp(self):

        mol = Molecule.read_molecule_string(
            """C   0.000   0.000   0.000
               H   0.000   0.900  -0.600
               H   0.000  -0.900  -0.600  def2-tzvp
               I   1.800   0.000   1.100
               I  -1.800   0.000   1.100  def2-tzvp""")
        bas_str = MolecularBasis.read(mol, 'def2-svp',
                                      ostream=None).get_string('Atomic Basis')

        assert bas_str.count('Basis: DEF2-SVP') == 1
        assert bas_str.count('Replacement Basis: DEF2-TZVP') == 1

        # with an ECP on any atom, every block has the column of core
        # electrons, blank for the atoms without ECP
        assert bas_str.count('Core Electrons') == 2

        rows = self.get_atom_rows(bas_str)
        assert [row.split()[0] for row in rows] == ['C', 'H', 'I', 'H', 'I']
        assert [row.split()[3:] for row in rows] == [[], [], ['28'], [],
                                                     ['28']]
        assert len(set(len(row) for row in rows)) == 1
