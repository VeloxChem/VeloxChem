from pathlib import Path
from copy import deepcopy

import h5py
import numpy as np
import pytest
from mpi4py import MPI

from veloxchem.veloxchemlib import mpi_master
from veloxchem.molecule import Molecule
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.molecularorbitals import MolecularOrbitals, molorb
from veloxchem.outputstream import OutputStream
from veloxchem.scfrestdriver import ScfRestrictedDriver
from veloxchem.scfrestopendriver import ScfRestrictedOpenDriver
from veloxchem.scfunrestdriver import ScfUnrestrictedDriver
from veloxchem.dispersionmodel import DispersionModel
from veloxchem.resultsio import create_hdf5, read_molecule_and_basis
from veloxchem.inputparser import unparse_input, read_unparsed_input_from_hdf5
from veloxchem.errorhandler import VeloxChemError


@pytest.mark.solvers
class TestScfDriverMiscellaneous:
    """
    Supplemental real-SCF coverage for compute() branches not already covered
    in the existing solver tests.

    Existing real tests already cover:
    - default min_basis with and without ECP:
      tests/test_scf_rest.py, tests/test_scf_unrest.py
    - RI-J and RI-JK success paths:
      tests/test_ri_scf.py, tests/test_rijk_scf.py
    - CPCM, SMD, PE, and point charges:
      tests/test_cpcm_solvation_energy.py, tests/test_smd_solvation_energy.py,
      tests/test_fika_scf.py, tests/test_pointcharges.py
    """

    @staticmethod
    def get_water_and_basis():

        xyz_string = """3
        xyz
        O   -0.1858140  -1.1749469   0.7662596
        H   -0.1285513  -0.8984365   1.6808606
        H   -0.0582782  -0.3702550   0.2638279
        """

        molecule = Molecule.read_xyz_string(xyz_string)
        basis = MolecularBasis.read(molecule, "sto-3g", ostream=None)

        return molecule, basis

    @staticmethod
    def get_open_shell_water_and_basis(charge=1, multiplicity=2):

        xyz_string = """3
        xyz
        O   -0.1858140  -1.1749469   0.7662596
        H   -0.1285513  -0.8984365   1.6808606
        H   -0.0582782  -0.3702550   0.2638279
        """

        molecule = Molecule.read_xyz_string(xyz_string)
        molecule.set_charge(charge)
        molecule.set_multiplicity(multiplicity)
        basis = MolecularBasis.read(molecule, "sto-3g", ostream=None)

        return molecule, basis

    @staticmethod
    def run_hf_scf(molecule, basis, ri, configure=None):

        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()

        if configure is not None:
            configure(scf_drv)

        scf_results = scf_drv.compute(molecule, basis)

        TestScfDriverMiscellaneous.check_ri_used(scf_drv, scf_drv.ri)

        return scf_drv, scf_results

    @staticmethod
    def check_ri_used(scf_drv, ri):

        # NOTE: read from the driver rather than from the results, which are
        # None where the SCF did not converge.
        if ri:
            assert scf_drv._uses_ri_jk() or scf_drv._uses_ri_coulomb()

    @staticmethod
    def is_master():

        return MPI.COMM_WORLD.Get_rank() == mpi_master()

    @staticmethod
    def assert_scf_results_close(results, ref_results):
        """
        Asserts that the final SCF results of a modified driver match the
        unmodified reference.
        """

        assert np.abs(results['scf_energy'] -
                      ref_results['scf_energy']) < 1.0e-10
        assert np.max(
            np.abs(
                np.abs(results['C_alpha']) -
                np.abs(ref_results['C_alpha']))) < 1.0e-6
        assert np.max(
            np.abs(results['D_alpha'] - ref_results['D_alpha'])) < 1.0e-6
        assert np.max(
            np.abs(results['E_alpha'] - ref_results['E_alpha'])) < 1.0e-6
        assert np.max(
            np.abs(results['F_alpha'] - ref_results['F_alpha'])) < 1.0e-6

    @pytest.mark.parametrize('ri', [False, True])
    def test_filename_checkpoint_and_restart(self, tmp_path, ri):

        molecule, basis = self.get_water_and_basis()
        filename = str(tmp_path / "water_restart")
        checkpoint_file = Path(f"{filename}_scf.h5")

        # To avoid inconsistency across MPI ranks
        comm = MPI.COMM_WORLD
        filename = comm.bcast(filename, root=mpi_master())
        checkpoint_file = comm.bcast(checkpoint_file, root=mpi_master())

        first_drv, first_results = self.run_hf_scf(
            molecule, basis, ri, lambda drv: setattr(drv, "filename", filename))

        assert first_results is not None
        assert first_drv.checkpoint_file is None
        if self.is_master():
            assert checkpoint_file.is_file()

        second_drv, second_results = self.run_hf_scf(
            molecule, basis, ri, lambda drv: setattr(drv, "filename", filename))

        assert second_results is not None
        assert second_drv.checkpoint_file is None
        assert second_drv.restart
        if self.is_master():
            assert second_drv._ref_mol_orbs is not None
            assert second_results["scf_energy"] == pytest.approx(
                first_results["scf_energy"], abs=1.0e-10)

        third_drv = ScfRestrictedDriver()
        third_drv.ri = ri
        third_drv.ostream.mute()

        # reconstruct molecule and basis
        if self.is_master():
            new_molecule, new_basis = read_molecule_and_basis(
                str(checkpoint_file))
        else:
            new_molecule, new_basis = None, None
        new_molecule = third_drv.comm.bcast(new_molecule, root=mpi_master())
        new_basis = third_drv.comm.bcast(new_basis, root=mpi_master())
        third_drv, third_results = self.run_hf_scf(
            new_molecule, new_basis, ri,
            lambda drv: setattr(drv, "filename", filename))

        assert third_results is not None
        assert third_drv.checkpoint_file is None
        assert third_drv.restart
        if self.is_master():
            assert third_drv._ref_mol_orbs is not None
            assert third_results["scf_energy"] == pytest.approx(
                first_results["scf_energy"], abs=1.0e-10)

    @staticmethod
    def get_hi_and_basis(label, use_ecp):

        molecule = Molecule.read_molecule_string("""H   0.000   0.000   0.000
               I   0.000   0.000   1.610""")
        basis = MolecularBasis.read(molecule,
                                    label,
                                    ostream=None,
                                    use_ecp=use_ecp)

        return molecule, basis

    @pytest.mark.parametrize('ri', [False, True])
    def test_use_ecp_checkpoint_and_restart(self, tmp_path, ri):

        filename = str(tmp_path / 'hi_use_ecp')
        checkpoint_file = Path(f'{filename}_scf.h5')

        # To avoid inconsistency across MPI ranks
        comm = MPI.COMM_WORLD
        filename = comm.bcast(filename, root=mpi_master())
        checkpoint_file = comm.bcast(checkpoint_file, root=mpi_master())

        def set_filename(drv):
            drv.filename = filename

        molecule, ecp_basis = self.get_hi_and_basis('sto-3g', 'yes')
        first_drv, first_results = self.run_hf_scf(molecule, ecp_basis, ri,
                                                   set_filename)
        assert first_results is not None
        assert not first_drv.restart

        # the basis set read back from the checkpoint file has the ECP that
        # use_ecp: yes gave it
        if self.is_master():
            new_molecule_not_used, new_basis = read_molecule_and_basis(
                str(checkpoint_file))
            assert new_basis.get_number_of_ecp_core_electrons() == [0, 28]
            assert new_basis == ecp_basis

        # the same ECP: the checkpoint is used
        second_drv, second_results = self.run_hf_scf(molecule, ecp_basis, ri,
                                                     set_filename)
        assert second_drv.restart
        if self.is_master():
            assert second_results['scf_energy'] == pytest.approx(
                first_results['scf_energy'], abs=1.0e-10)

        # use_ecp changed: the checkpoint is not used
        molecule, ae_basis = self.get_hi_and_basis('sto-3g', 'no')
        third_drv, third_results = self.run_hf_scf(molecule, ae_basis, ri,
                                                   set_filename)
        assert third_results is not None
        assert not third_drv.restart

    @pytest.mark.parametrize('basis_dict', [{}, {'1': 'def2-svp'}])
    @pytest.mark.parametrize('ri', [False, True])
    def test_use_ecp_legacy_checkpoint_not_used(self, tmp_path, basis_dict, ri):

        # A checkpoint file without ecp_core_electrons, written with STO-3G
        # on iodine and no ECP, is not used for an SCF with use_ecp: yes.
        # basis_dict gives hydrogen def2-svp (MIXED-BASIS-SETS).
        filename = str(tmp_path / 'hi_legacy')
        checkpoint_file = Path(f'{filename}_scf.h5')

        # To avoid inconsistency across MPI ranks
        comm = MPI.COMM_WORLD
        filename = comm.bcast(filename, root=mpi_master())
        checkpoint_file = comm.bcast(checkpoint_file, root=mpi_master())

        def set_filename(drv):
            drv.filename = filename

        molecule, basis_not_used = self.get_hi_and_basis('sto-3g', 'auto')
        ae_basis = MolecularBasis.read_dict(molecule,
                                            'sto-3g',
                                            basis_dict,
                                            ostream=None)
        assert ae_basis.get_number_of_ecp_core_electrons() == [0, 0]
        first_drv_not_used, first_results = self.run_hf_scf(
            molecule, ae_basis, ri, set_filename)
        assert first_results is not None

        if self.is_master():
            with h5py.File(checkpoint_file, 'a') as hf:
                del hf['ecp_core_electrons']
        comm.barrier()

        ecp_basis = MolecularBasis.read_dict(molecule,
                                             'sto-3g',
                                             basis_dict,
                                             ostream=None,
                                             use_ecp='yes')
        assert ecp_basis.get_number_of_ecp_core_electrons() == [0, 28]
        assert ecp_basis.get_label() == ae_basis.get_label()
        second_drv, second_results = self.run_hf_scf(molecule, ecp_basis, ri,
                                                     set_filename)
        assert second_results is not None
        assert not second_drv.restart

    def test_read_molecule_and_basis_without_ecp_core_electrons(self, tmp_path):

        # a file written before ecp_core_electrons was stored is read as with
        # use_ecp: auto
        if not self.is_master():
            return

        molecule, basis = self.get_hi_and_basis('def2-svp', 'auto')
        fname = str(tmp_path / 'hi_without_ecp_core_electrons.h5')
        create_hdf5(fname, molecule, basis, 'HF', '')
        with h5py.File(fname, 'a') as hf:
            del hf['ecp_core_electrons']

        new_molecule_not_used, new_basis = read_molecule_and_basis(fname)
        assert new_basis.get_number_of_ecp_core_electrons() == [0, 28]
        assert new_basis == basis

        def match_without_ecp_core_electrons(fname,
                                             label,
                                             current_basis,
                                             with_names=True):
            names = [
                current_basis.basis_sets()[i].get_name()
                for i in current_basis.basis_sets_indices()
            ]
            return MolecularOrbitals.match_hdf5(
                fname,
                molecule.get_element_ids(),
                label,
                'restricted',
                ecp_core_electrons=(
                    current_basis.get_number_of_ecp_core_electrons()),
                atom_basis_names=(names if with_names else None))

        # with a def2 basis set such a file matches under every use_ecp value
        for use_ecp in ('auto', 'yes', 'no'):
            molecule, current_basis = self.get_hi_and_basis('def2-svp', use_ecp)
            assert match_without_ecp_core_electrons(fname, 'DEF2-SVP',
                                                    current_basis)

        # with a basis set that is not def2 such a file had no ECP
        molecule, ae_basis = self.get_hi_and_basis('sto-3g', 'auto')
        ae_fname = str(tmp_path / 'hi_sto3g_without_ecp_core_electrons.h5')
        create_hdf5(ae_fname, molecule, ae_basis, 'HF', '')
        with h5py.File(ae_fname, 'a') as hf:
            del hf['ecp_core_electrons']
        for use_ecp, match in (('auto', True), ('yes', False), ('no', True)):
            molecule, current_basis = self.get_hi_and_basis('sto-3g', use_ecp)
            assert match_without_ecp_core_electrons(ae_fname, 'STO-3G',
                                                    current_basis) == match

        # without atom_basis_names such a file is accepted
        molecule, ecp_basis = self.get_hi_and_basis('sto-3g', 'yes')
        assert match_without_ecp_core_electrons(ae_fname,
                                                'STO-3G',
                                                ecp_basis,
                                                with_names=False)

        # with MIXED-BASIS-SETS the basis set of each atom decides: an ECP on
        # iodine matches with def2-svp on iodine, not with sto-3g
        mixed_basis = MolecularBasis.read_dict(molecule,
                                               'sto-3g', {'2': 'def2-svp'},
                                               ostream=None)
        assert mixed_basis.get_label() == 'MIXED-BASIS-SETS'
        mixed_fname = str(tmp_path / 'hi_mixed_without_ecp_core_electrons.h5')
        create_hdf5(mixed_fname, molecule, mixed_basis, 'HF', '')
        with h5py.File(mixed_fname, 'a') as hf:
            del hf['ecp_core_electrons']
        for basis_dict, use_ecp, match in (
            ({'2': 'def2-svp'}, 'yes', True),
            ({'1': 'def2-svp'}, 'auto', True),
            ({'1': 'def2-svp'}, 'yes', False),
        ):
            current_basis = MolecularBasis.read_dict(molecule,
                                                     'sto-3g',
                                                     basis_dict,
                                                     ostream=None,
                                                     use_ecp=use_ecp)
            assert current_basis.get_label() == 'MIXED-BASIS-SETS'
            assert match_without_ecp_core_electrons(mixed_fname,
                                                    'MIXED-BASIS-SETS',
                                                    current_basis) == match

        # they are compared for a file that has them
        create_hdf5(fname, molecule, basis, 'HF', '')
        for ecp_core_electrons, match in (([0, 28], True), ([0, 0], False)):
            assert MolecularOrbitals.match_hdf5(
                fname,
                molecule.get_element_ids(),
                'DEF2-SVP',
                'restricted',
                ecp_core_electrons=ecp_core_electrons) == match

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    def test_read_molecule_and_basis_ecp_core_electrons_mismatch(
            self, tmp_path, capsys):

        # no use_ecp value gives a def2 basis set without the ECP of iodine
        molecule, basis = self.get_hi_and_basis('def2-svp', 'auto')
        fname = str(tmp_path / 'hi_ecp_core_electrons_mismatch.h5')
        create_hdf5(fname, molecule, basis, 'HF', '')
        with h5py.File(fname, 'a') as hf:
            hf['ecp_core_electrons'][...] = [0, 0]

        capsys.readouterr()
        with pytest.raises(VeloxChemError,
                           match='do not match the basis set DEF2-SVP'):
            read_molecule_and_basis(fname)

        # the trial reads, including use_ecp: no on DEF2-SVP, print nothing
        assert 'Warning' not in capsys.readouterr().out

    @pytest.mark.parametrize('ri', [False, True])
    def test_explicit_checkpoint_file_overrides_filename(self, tmp_path, ri):

        molecule, basis = self.get_water_and_basis()
        filename = str(tmp_path / "water_named_output")
        checkpoint_file = str(tmp_path / "custom_restart_file.h5")

        comm = MPI.COMM_WORLD
        filename = comm.bcast(filename, root=mpi_master())
        checkpoint_file = comm.bcast(checkpoint_file, root=mpi_master())

        def configure(driver):
            driver.filename = filename
            driver.checkpoint_file = checkpoint_file

        first_drv, first_results = self.run_hf_scf(molecule, basis, ri,
                                                   configure)

        assert first_results is not None
        assert first_drv.checkpoint_file == checkpoint_file
        if self.is_master():
            assert Path(checkpoint_file).is_file()
            assert not Path(f"{filename}_scf.h5").exists()

        second_drv, second_results = self.run_hf_scf(molecule, basis, ri,
                                                     configure)

        assert second_results is not None
        assert second_drv.checkpoint_file == checkpoint_file
        assert second_drv.restart
        if self.is_master():
            assert second_drv._ref_mol_orbs is not None
            assert second_results["scf_energy"] == pytest.approx(
                first_results["scf_energy"], abs=1.0e-10)

    @pytest.mark.parametrize('ri', [False, True])
    def test_no_filename_or_checkpoint_file_disables_checkpoint_output(
            self, ri):

        molecule, basis = self.get_water_and_basis()

        scf_drv, scf_results = self.run_hf_scf(molecule, basis, ri)

        assert scf_results is not None
        assert scf_drv.checkpoint_file is None
        assert scf_drv.restart is False

    @pytest.mark.parametrize('ri', [False, True])
    def test_compute_resets_point_charge_energy_on_reuse(self, tmp_path, ri):

        molecule, basis = self.get_water_and_basis()

        ref_drv = ScfRestrictedDriver()
        ref_drv.ri = ri
        ref_drv.ostream.mute()
        ref_drv.acc_type = 'DIIS'
        ref_results = ref_drv.compute(molecule, basis)
        assert ref_results is not None
        self.check_ri_used(ref_drv, ri)

        potfile = tmp_path / 'point_charges.pot'
        potfile.write_text('1\nvalid\nQ 0.0 0.0 5.0 -0.1\n')

        point_charge_drv = ScfRestrictedDriver()
        point_charge_drv.ri = ri
        point_charge_drv.ostream.mute()
        point_charge_drv.acc_type = 'DIIS'
        point_charge_drv.point_charges = str(potfile)
        point_charge_results = point_charge_drv.compute(molecule, basis)
        assert point_charge_results is not None

        point_charge_drv.point_charges = None
        reused_results = point_charge_drv.compute(molecule, basis)
        assert reused_results is not None
        self.check_ri_used(point_charge_drv, ri)

        if self.is_master():
            assert reused_results['scf_energy'] == pytest.approx(
                ref_results['scf_energy'], abs=1.0e-10)

    @pytest.mark.parametrize('ri', [False, True])
    def test_checkpoint_point_charges_roundtrip(self, tmp_path, ri):

        molecule, basis = self.get_water_and_basis()

        here = Path(__file__).parent
        potfile = str(here / 'data' / 'pe_water.pot')
        vdwfile = str(here / 'data' / 'pe_water.qm_vdw_params.txt')
        filename = str(tmp_path / 'water_point_charges_roundtrip')

        comm = MPI.COMM_WORLD
        filename = comm.bcast(filename, root=mpi_master())
        checkpoint_file = comm.bcast(Path(f'{filename}_scf.h5'),
                                     root=mpi_master())

        def configure(driver):
            driver.filename = filename
            driver.point_charges = potfile
            driver.qm_vdw_params = vdwfile

        scf_drv, scf_results = self.run_hf_scf(molecule, basis, ri, configure)

        assert scf_results is not None
        assert isinstance(scf_drv.point_charges, np.ndarray)
        assert isinstance(scf_drv.qm_vdw_params, np.ndarray)

        if self.is_master():
            assert checkpoint_file.is_file()
            checkpoint_scf_input = read_unparsed_input_from_hdf5(
                str(checkpoint_file), group_name='scf_settings')
        else:
            checkpoint_scf_input = None

        checkpoint_scf_input = scf_drv.comm.bcast(checkpoint_scf_input,
                                                  root=mpi_master())

        assert isinstance(checkpoint_scf_input['point_charges'], np.ndarray)
        assert isinstance(checkpoint_scf_input['qm_vdw_params'], np.ndarray)
        assert np.array_equal(checkpoint_scf_input['point_charges'],
                              scf_drv.point_charges)
        assert np.array_equal(checkpoint_scf_input['qm_vdw_params'],
                              scf_drv.qm_vdw_params)

        new_drv = ScfRestrictedDriver()
        new_drv.ostream.mute()
        new_drv.checkpoint_file = str(checkpoint_file)
        new_drv.read_settings(str(checkpoint_file))

        assert isinstance(new_drv.point_charges, np.ndarray)
        assert isinstance(new_drv.qm_vdw_params, np.ndarray)

        new_results = new_drv.compute(molecule, basis)
        assert new_results is not None

        if self.is_master():
            assert new_results['scf_energy'] == pytest.approx(
                scf_results['scf_energy'], abs=1.0e-10)

    @pytest.mark.parametrize('ri', [False, True])
    def test_compute_resets_electric_field_energy_on_reuse(self, ri):

        molecule, basis = self.get_water_and_basis()

        ref_drv = ScfRestrictedDriver()
        ref_drv.ri = ri
        ref_drv.ostream.mute()
        ref_drv.acc_type = 'DIIS'
        ref_results = ref_drv.compute(molecule, basis)
        assert ref_results is not None
        self.check_ri_used(ref_drv, ri)

        field_drv = ScfRestrictedDriver()
        field_drv.ri = ri
        field_drv.ostream.mute()
        field_drv.acc_type = 'DIIS'
        field_drv.electric_field = (0.0, 0.001, 0.0)
        field_results = field_drv.compute(molecule, basis)
        assert field_results is not None

        field_drv.electric_field = None
        reused_results = field_drv.compute(molecule, basis)
        assert reused_results is not None
        self.check_ri_used(field_drv, ri)

        if self.is_master():
            assert reused_results['scf_energy'] == pytest.approx(
                ref_results['scf_energy'], abs=1.0e-10)

    def test_checkpoint_writes_input_groups(self, tmp_path):

        molecule, basis = self.get_water_and_basis()
        filename = str(tmp_path / "water_keywords")
        checkpoint_file = Path(f"{filename}_scf.h5")

        comm = MPI.COMM_WORLD
        filename = comm.bcast(filename, root=mpi_master())
        checkpoint_file = comm.bcast(checkpoint_file, root=mpi_master())

        def configure(driver):
            driver.filename = filename
            driver.max_iter = 37
            driver.density_damping = True
            driver.xcfun = 'blyp'
            driver.ri = True
            driver.ri_auxiliary_basis = 'def2-universal-jkfit'
            driver.ri_metric_threshold = 1.0e-10
            driver.solvation_model = 'cpcm'
            driver.cpcm_custom_vdw_radii = ('Mg', '2.0', '1', '1.0')

        scf_drv, scf_results = self.run_hf_scf(molecule, basis, True, configure)

        assert scf_results is not None
        assert scf_drv.checkpoint_file is None

        scf_keywords = {
            key: val[0] for key, val in scf_drv._input_keywords["scf"].items()
        }
        method_keywords = {
            key: val[0]
            for key, val in scf_drv._input_keywords["method_settings"].items()
        }

        expected_scf = unparse_input(scf_drv, scf_keywords)
        expected_method = unparse_input(scf_drv, method_keywords)

        # test read_unparsed_input_from_hdf5

        if self.is_master():
            assert checkpoint_file.is_file()
            checkpoint_scf_input = read_unparsed_input_from_hdf5(
                str(checkpoint_file), group_name="scf_settings")
            checkpoint_method_input = read_unparsed_input_from_hdf5(
                str(checkpoint_file), group_name="method_settings")
        else:
            checkpoint_scf_input = None
            checkpoint_method_input = None

        checkpoint_scf_input = scf_drv.comm.bcast(checkpoint_scf_input,
                                                  root=mpi_master())
        checkpoint_method_input = scf_drv.comm.bcast(checkpoint_method_input,
                                                     root=mpi_master())

        assert checkpoint_scf_input == expected_scf
        assert checkpoint_method_input == expected_method

        # NOTE: ri_coulomb and ri_jk are not input keywords, so the checkpoint
        # does not carry them and read_settings does not warn about them.
        assert 'ri_coulomb' not in checkpoint_method_input
        assert 'ri_jk' not in checkpoint_method_input

        # test update_settings

        second_drv = ScfRestrictedDriver()
        second_drv.ostream.mute()
        second_drv.update_settings(checkpoint_scf_input,
                                   checkpoint_method_input)

        for key in scf_keywords:
            assert getattr(second_drv, key) == getattr(scf_drv, key)
        for key in method_keywords:
            if key == 'xcfun':
                assert (second_drv.xcfun.get_func_label() ==
                        scf_drv.xcfun.get_func_label())
            else:
                assert getattr(second_drv, key) == getattr(scf_drv, key)

        # test read_settings

        third_drv = ScfRestrictedDriver()
        third_drv.ostream.mute()
        third_drv.checkpoint_file = str(checkpoint_file)
        third_drv.filename = str(tmp_path / "copied_settings_target")

        new_molecule, new_basis = read_molecule_and_basis(str(checkpoint_file))

        third_drv.read_settings(str(checkpoint_file))
        third_results = third_drv.compute(new_molecule, new_basis)

        for key in scf_keywords:
            if key in ('restart', 'filename', 'checkpoint_file'):
                continue
            assert getattr(third_drv, key) == getattr(scf_drv, key)
        for key in method_keywords:
            assert getattr(third_drv, key) == getattr(scf_drv, key)

        assert third_drv.restart
        assert third_drv.filename == str(tmp_path / "copied_settings_target")
        assert third_drv.checkpoint_file == str(checkpoint_file)

        if self.is_master():
            assert third_results['scf_type'] == scf_results['scf_type']
            # NOTE: threaded builds are not bitwise reproducible, so use the
            # same tolerance as assert_scf_results_close.
            assert abs(third_results['scf_energy'] -
                       scf_results['scf_energy']) < 1.0e-10
            assert np.max(
                np.abs(third_results['D_alpha'] -
                       scf_results['D_alpha'])) < 1e-8

        # test read_settings with a different scf_type and invalid restart

        fourth_drv = ScfUnrestrictedDriver()
        fourth_drv.ostream.mute()
        fourth_drv.checkpoint_file = str(checkpoint_file)
        fourth_drv.read_settings(str(checkpoint_file))

        new_molecule, new_basis = read_molecule_and_basis(str(checkpoint_file))
        new_molecule.set_charge(1)
        new_molecule.set_multiplicity(2)

        fourth_results_not_used = fourth_drv.compute(new_molecule, new_basis)

        assert not fourth_drv.restart

    def test_read_settings_imports_only_configuration(self, tmp_path):

        molecule, basis = self.get_water_and_basis()
        filename = str(tmp_path / "water_import_settings")
        checkpoint_file = Path(f"{filename}_scf.h5")

        comm = MPI.COMM_WORLD
        filename = comm.bcast(filename, root=mpi_master())
        checkpoint_file = comm.bcast(checkpoint_file, root=mpi_master())

        def configure(driver):
            driver.filename = filename
            driver.max_iter = 37
            driver.density_damping = True
            driver.xcfun = 'blyp'
            driver.ri = True
            driver.ri_auxiliary_basis = 'def2-universal-jkfit'
            driver.ri_metric_threshold = 1.0e-10

        scf_drv, _ = self.run_hf_scf(molecule, basis, True, configure)

        imported_drv = ScfRestrictedDriver()
        imported_drv.ostream.mute()
        imported_drv.restart = False
        imported_drv.filename = str(tmp_path / "do_not_override")
        imported_drv.checkpoint_file = str(tmp_path / "do_not_override_scf.h5")

        imported_drv.read_settings(str(checkpoint_file))

        assert imported_drv.restart is False
        assert imported_drv.filename == str(tmp_path / "do_not_override")
        assert imported_drv.checkpoint_file == str(tmp_path /
                                                   "do_not_override_scf.h5")
        assert imported_drv.max_iter == scf_drv.max_iter
        assert imported_drv.density_damping == scf_drv.density_damping
        assert (imported_drv.xcfun.get_func_label() ==
                scf_drv.xcfun.get_func_label())
        assert imported_drv.ri == scf_drv.ri
        assert imported_drv.ri_auxiliary_basis == scf_drv.ri_auxiliary_basis
        assert imported_drv.ri_metric_threshold == scf_drv.ri_metric_threshold

    @pytest.mark.parametrize(
        'method_dict, warned_key, expected_ri_coulomb, expected_ri_jk',
        [
            ({'ri_jk': 'no'}, 'ri_jk', False, True),
            ({'ri': 'no', 'ri_coulomb': 'yes'}, 'ri_coulomb', False, False),
            ({'ri': 'no'}, None, False, False),
        ],
    )
    def test_ignored_ri_keys_warn(self, tmp_path, method_dict, warned_key,
                                  expected_ri_coulomb, expected_ri_jk):

        output_file = str(tmp_path / 'ignored_ri_keys.out')

        comm = MPI.COMM_WORLD
        output_file = comm.bcast(output_file, root=mpi_master())

        ostream = OutputStream.create_mpi_ostream(comm, output_file)
        scf_drv = ScfRestrictedDriver(comm, ostream)
        scf_drv.update_settings({}, method_dict)
        ostream.close()

        # NOTE: ri_coulomb and ri_jk follow ri and the functional (here
        # Hartree-Fock), whatever the input gave.
        assert scf_drv.ri_coulomb == expected_ri_coulomb
        assert scf_drv.ri_jk == expected_ri_jk

        if self.is_master():
            output_text = Path(output_file).read_text()
            if warned_key is None:
                assert 'is ignored' not in output_text
                assert 'are ignored' not in output_text
            else:
                assert f'SCF driver: {warned_key} is ignored' in output_text

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    @pytest.mark.parametrize('ri', [False, True])
    def test_solvation_model_with_pressure_raises(self, ri):

        molecule, basis = self.get_water_and_basis()

        def configure(driver):
            driver.solvation_model = 'cpcm'
            driver.pressure = 20000.0

        with pytest.raises(
                VeloxChemError,
                match="ScfRestrictedDriver: The 'solvation_model' option "
                      "is incompatible with GOSTSHYP"):
            self.run_hf_scf(molecule, basis, ri, configure)

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    @pytest.mark.parametrize('ri', [False, True])
    def test_invalid_acc_type_does_not_return_stale_results(self, ri):

        molecule, basis = self.get_water_and_basis()

        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()
        scf_drv.acc_type = 'DIIS'

        scf_results = scf_drv.compute(molecule, basis)
        assert scf_results is not None
        self.check_ri_used(scf_drv, ri)

        scf_drv.acc_type = 'BAD'
        with pytest.raises(VeloxChemError,
                           match='Invalid acceleration type'):
            scf_drv.compute(molecule, basis)

        assert not scf_drv.is_converged
        assert scf_drv.scf_results is None
        assert scf_drv.history is None
        assert scf_drv._iter_data is None
        assert scf_drv.density is None
        assert scf_drv.molecular_orbitals.is_empty()
        assert scf_drv._ref_mol_orbs is None

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    @pytest.mark.parametrize(
        'configure, match',
        [
            (lambda drv: setattr(drv, 'max_iter', 0), 'max_iter'),
            (lambda drv: setattr(drv, 'max_err_vecs', 0), 'max_err_vecs'),
            (lambda drv: setattr(drv, 'conv_thresh', 0.0), 'conv_thresh'),
            (lambda drv: setattr(drv, 'eri_thresh', 0.0), 'eri_thresh'),
            (lambda drv: setattr(drv, 'eri_thresh_tight', 0.0),
             'eri_thresh_tight'),
            (lambda drv: setattr(drv, 'ovl_thresh', 0.0), 'ovl_thresh'),
            (lambda drv: setattr(drv, 'pfon', True) or
             setattr(drv, 'pfon_nocc', 0), 'pfon_nocc'),
            (lambda drv: setattr(drv, 'pfon', True) or
             setattr(drv, 'pfon_nvir', 0), 'pfon_nvir'),
        ])
    @pytest.mark.parametrize('ri', [False, True])
    def test_invalid_scf_controls_raise(self, configure, match, ri):

        molecule, basis = self.get_water_and_basis()

        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()
        configure(scf_drv)

        with pytest.raises(VeloxChemError, match=match):
            scf_drv.compute(molecule, basis)

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    @pytest.mark.parametrize('ri', [False, True])
    def test_invalid_cpcm_grid_per_sphere_raises(self, ri):

        molecule, basis = self.get_water_and_basis()

        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()
        scf_drv.solvation_model = 'cpcm'
        scf_drv.cpcm_grid_per_sphere = (110,)

        with pytest.raises(VeloxChemError, match='cpcm_grid_per_sphere'):
            scf_drv.compute(molecule, basis)

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    @pytest.mark.parametrize('ri', [False, True])
    def test_invalid_guess_unpaired_electrons_raise(self, ri):

        molecule, basis = self.get_open_shell_water_and_basis()

        scf_drv = ScfUnrestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()
        scf_drv.acc_type = 'DIIS'
        scf_drv.guess_unpaired_electrons = 'O(invalid)'

        with pytest.raises(ValueError):
            scf_drv.compute(molecule, basis)

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    @pytest.mark.parametrize('ri', [False, True])
    def test_l2_settings_restored_after_first_step_error(self, ri):

        molecule, basis = self.get_open_shell_water_and_basis()

        scf_drv = ScfUnrestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()
        scf_drv.guess_unpaired_electrons = 'O(invalid)'

        original_conv_thresh = scf_drv.conv_thresh
        original_max_iter = scf_drv.max_iter

        with pytest.raises(ValueError):
            scf_drv.compute(molecule, basis)

        assert scf_drv._first_step is False
        assert scf_drv.conv_thresh == original_conv_thresh
        assert scf_drv.max_iter == original_max_iter

    @pytest.mark.parametrize('ri', [False, True])
    def test_grid_level_consistency(self, ri):

        molecule, basis = self.get_water_and_basis()

        def configure(driver):
            driver.xcfun = "slda"
            driver.grid_level = 2

        scf_drv, scf_results = self.run_hf_scf(molecule, basis, ri, configure)

        assert scf_results is not None
        assert scf_drv._mol_grid is not None
        if self.is_master():
            assert scf_results["grid_level"] == 2
            assert scf_results["xcfun"].lower() == "slda"
            assert np.isfinite(scf_results["scf_energy"])

    @pytest.mark.skipif(not DispersionModel.is_available(),
                        reason='dftd4-python not available')
    @pytest.mark.parametrize('ri', [False, True])
    def test_d4_correction_consistency(self, ri):

        molecule, basis = self.get_water_and_basis()

        ref_drv, ref_results = self.run_hf_scf(molecule, basis, ri)

        def configure(driver):
            driver.dispersion = True

        d4_drv, d4_results = self.run_hf_scf(molecule, basis, ri, configure)

        assert ref_results is not None
        assert d4_results is not None
        assert d4_drv._d4_energy != pytest.approx(0.0, abs=1.0e-12)
        if self.is_master():
            assert (d4_results["scf_energy"] -
                    ref_results["scf_energy"]) == pytest.approx(
                        d4_drv._d4_energy, abs=1.0e-10)

    @pytest.mark.parametrize("requested,expected", [(0, 1), (4, 3)])
    @pytest.mark.parametrize('ri', [False, True])
    def test_print_level_consistency(self, requested, expected, ri):

        molecule, basis = self.get_water_and_basis()

        def configure(driver):
            driver.print_level = requested

        scf_drv, scf_results = self.run_hf_scf(molecule, basis, ri, configure)

        assert scf_results is not None
        assert scf_drv.print_level == expected

    @pytest.mark.parametrize('ri', [False, True])
    def test_compute_return_none_not_converged(self, ri):

        molecule, basis = self.get_water_and_basis()

        def configure(driver):
            driver.max_iter = 1
            driver.conv_thresh = 1.0e-12

        scf_drv, scf_results = self.run_hf_scf(molecule, basis, ri, configure)

        assert scf_results is None
        assert not scf_drv.is_converged

    @pytest.mark.parametrize('acc_type', ['DIIS', 'L2_DIIS'])
    @pytest.mark.parametrize('ri', [False, True])
    def test_scf_history_matches_printed_iteration_table(self, acc_type, ri):

        molecule, basis = self.get_water_and_basis()

        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()
        scf_drv.acc_type = acc_type
        scf_drv.max_iter = 2
        scf_drv.conv_thresh = 1.0e-12

        scf_results = scf_drv.compute(molecule, basis)

        assert scf_results is None
        assert len(scf_drv.history) == 2
        self.check_ri_used(scf_drv, ri)

        assert scf_drv.history[0]['diff_energy'] == pytest.approx(0.0)
        assert scf_drv.history[0]['diff_density'] == pytest.approx(0.0)
        assert scf_drv.history[1]['diff_energy'] == pytest.approx(
            scf_drv.history[1]['energy'] - scf_drv.history[0]['energy'])

    @pytest.mark.parametrize('ri', [False, True])
    def test_scf_results_being_independent(self, ri):

        molecule, basis = self.get_water_and_basis()

        scf_drv, scf_results = self.run_hf_scf(molecule, basis, ri)

        if self.is_master():
            ref_energy = scf_results["scf_energy"]
            scf_results["scf_energy"] = 0.0

            ref_C_alpha = scf_results["C_alpha"].copy()
            scf_results["C_alpha"][:, :] = 0.0

            assert scf_results is not scf_drv.scf_results
            assert scf_results["C_alpha"] is not scf_drv.scf_results["C_alpha"]

            assert ref_energy == scf_drv.scf_results["scf_energy"]
            assert 0.0 == np.max(
                np.abs(ref_C_alpha - scf_drv.scf_results["C_alpha"]))

            assert 0.0 == scf_results["scf_energy"]
            assert 0.0 == np.max(np.abs(scf_results["C_alpha"]))

            assert 0.0 != scf_drv.scf_results["scf_energy"]
            assert 0.0 != np.max(np.abs(scf_drv.scf_results["C_alpha"]))

    @pytest.mark.parametrize('ri', [False, True])
    def test_mom(self, ri):

        molecule, basis = self.get_water_and_basis()

        scf_drv, scf_results = self.run_hf_scf(molecule, basis, ri)

        uhf_drv = ScfUnrestrictedDriver()
        uhf_drv.ri = ri
        uhf_drv.ostream.mute()

        occ_beta = list(range(molecule.number_of_beta_occupied_orbitals(basis)))
        occ_alpha = list(occ_beta)
        occ_alpha[-1] += 1  # HOMO->LUMO excitation

        uhf_drv.maximum_overlap(molecule, basis, scf_drv.molecular_orbitals,
                                occ_alpha, occ_beta)

        scf_results = uhf_drv.compute(molecule, basis)
        self.check_ri_used(uhf_drv, ri)

        ref_energy = {False: -74.54939063506086, True: -74.54944804150537}[ri]

        if self.is_master():
            assert abs(ref_energy - scf_results["scf_energy"]) < 1.0e-8

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='requires standard single-process assertions')
    @pytest.mark.parametrize(
        ('alpha_list', 'beta_list', 'error_pattern'), [
            ([0, 1, 2, 3, 3], [0, 1, 2, 3, 4],
             'alpha occupation list contains duplicate orbital indices'),
            ([0, 1, 2, 3, 4], [-1, 1, 2, 3, 4],
             r'beta occupation list indices must be in the range \[0, 7\)'),
            ([0, 1, 2, 3, 7], [0, 1, 2, 3, 4],
             r'alpha occupation list indices must be in the range \[0, 7\)'),
        ])
    @pytest.mark.parametrize('ri', [False, True])
    def test_mom_rejects_invalid_occupation_indices(self, alpha_list, beta_list,
                                                    error_pattern, ri):

        molecule, basis = self.get_water_and_basis()
        n_mo = basis.get_dimension_of_basis()
        coefficients = np.eye(n_mo)
        energies = np.zeros(n_mo)
        occupations = np.zeros(n_mo)
        orbitals = MolecularOrbitals(
            [coefficients, coefficients], [energies, energies],
            [occupations, occupations], molorb.unrest)

        scf_drv = ScfUnrestrictedDriver(MPI.COMM_WORLD, OutputStream(None))
        scf_drv.ri = ri
        with pytest.raises(VeloxChemError, match=error_pattern):
            scf_drv.maximum_overlap(molecule, basis, orbitals, alpha_list,
                                    beta_list)

    @pytest.mark.parametrize(
        ('alpha_bad', 'beta_bad', 'expected_molist_a', 'expected_molist_b',
         'expected_warning'), [
            ([(4, 1.0)], [], [0, 1, 2, 3], [0, 1, 2, 3],
             'beta orbital trimming list is longer by 1; '
             'removing highest-energy retained MO 5.'),
            ([], [(4, 1.0)], [0, 1, 2, 3], [0, 1, 2, 3],
             'alpha orbital trimming list is longer by 1; '
             'removing highest-energy retained MO 5.'),
            ([(4, 1.0)], [(4, 1.0)], [0, 1, 2, 3], [0, 1, 2, 3], None),
            ([(4, 1.0)], [(3, 1.0)], [0, 1, 2, 3], [0, 1, 2, 4], None),
            ([(3, 2.0), (4, 1.0)], [(4, 1.0)], [0, 1, 2], [0, 1, 2],
             'beta orbital trimming list is longer by 1; '
             'removing highest-energy retained MO 4.'),
            ([(3, 2.0), (4, 1.0)], [], [0, 1, 2], [0, 1, 2],
             'beta orbital trimming list is longer by 2; '
             'removing highest-energy retained MOs 4, 5.'),
        ])
    @pytest.mark.parametrize('ri', [False, True])
    def test_delete_mos_unrest_matches_mo_list_lengths(
            self, alpha_bad, beta_bad, expected_molist_a, expected_molist_b,
            expected_warning, tmp_path, ri):

        outfile = tmp_path / 'delete_mos_unrest.out'
        ostream = OutputStream.create_mpi_ostream(MPI.COMM_WORLD,
                                                  str(outfile))
        scf_drv = ScfUnrestrictedDriver(MPI.COMM_WORLD, ostream)
        scf_drv.ri = ri
        scf_drv.ovl_thresh = 1.0e-6
        fmax = 1.0 / np.sqrt(scf_drv.ovl_thresh)

        orb_a = np.eye(5)
        orb_b = np.eye(5)
        for col, factor in alpha_bad:
            orb_a[0, col] = factor * fmax
        for col, factor in beta_bad:
            orb_b[0, col] = factor * fmax

        eigs_a = np.array([-1.0, -0.8, -0.5, -0.2, 0.4])
        eigs_b = np.array([-0.9, -0.7, -0.4, -0.1, 0.3])

        trimmed = scf_drv._delete_mos_unrest(orb_a, orb_b, eigs_a, eigs_b)

        assert trimmed[0].shape == (5, len(expected_molist_a))
        assert trimmed[1].shape == (5, len(expected_molist_b))
        assert np.array_equal(trimmed[0], orb_a[:, expected_molist_a])
        assert np.array_equal(trimmed[1], orb_b[:, expected_molist_b])
        assert np.array_equal(trimmed[2], eigs_a[expected_molist_a])
        assert np.array_equal(trimmed[3], eigs_b[expected_molist_b])

        if self.is_master():
            scf_drv.ostream.close()
            output = outfile.read_text()
            if expected_warning is None:
                assert 'removing highest-energy retained' not in output
            else:
                assert expected_warning in output

    @pytest.mark.parametrize(
        ('driver_cls', 'open_shell', 'delete_mos_method'), [
            (ScfRestrictedDriver, False, '_delete_mos'),
            (ScfRestrictedOpenDriver, True, '_delete_mos'),
            (ScfUnrestrictedDriver, True, '_delete_mos_unrest'),
        ])
    def test_mo_trimming_calls_can_be_disabled_via_input(
            self, driver_cls, open_shell, delete_mos_method, monkeypatch):

        if open_shell:
            molecule, basis = self.get_open_shell_water_and_basis()
        else:
            molecule, basis = self.get_water_and_basis()

        scf_drv = driver_cls(MPI.COMM_WORLD, OutputStream(None))
        assert scf_drv.trim_mos is True

        scf_drv.update_settings({'trim_mos': 'no'})
        assert scf_drv.trim_mos is False

        def fail_if_called(*args):
            pytest.fail(f'{delete_mos_method} should not be called')

        monkeypatch.setattr(scf_drv, delete_mos_method, fail_if_called)

        n_mos = basis.get_dimension_of_basis()
        fock = np.diag(np.linspace(-1.0, 1.0, n_mos))
        if driver_cls is ScfUnrestrictedDriver:
            eff_fock_mat = (fock, fock)
        else:
            eff_fock_mat = (fock,)

        mol_orbs = scf_drv._gen_molecular_orbitals(
            molecule, basis, eff_fock_mat, np.eye(n_mos))

        if self.is_master():
            assert mol_orbs.number_of_mos() == n_mos

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='requires standard single-process assertions')
    @pytest.mark.parametrize('ri', [False, True])
    def test_delete_mos_unrest_rejects_mismatched_column_counts(self, ri):

        scf_drv = ScfUnrestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ovl_thresh = 1.0e-6

        orb_a = np.eye(4)
        orb_b = np.eye(3)
        eigs_a = np.zeros(4)
        eigs_b = np.zeros(3)

        with pytest.raises(VeloxChemError, match='different numbers of MOs'):
            scf_drv._delete_mos_unrest(orb_a, orb_b, eigs_a, eigs_b)

    @pytest.mark.parametrize('ri', [False, True])
    def test_unrestricted_phase_update_with_fewer_reference_orbitals(self, ri):

        scf_drv = ScfUnrestrictedDriver()
        scf_drv.ri = ri

        ref_alpha = np.eye(3)[:, :2]
        ref_beta = np.eye(3)[:, :2]
        ref_energies = np.zeros(2)
        ref_occupations = np.zeros(2)
        scf_drv._ref_mol_orbs = MolecularOrbitals(
            [ref_alpha, ref_beta], [ref_energies, ref_energies],
            [ref_occupations, ref_occupations], molorb.unrest)

        current_alpha = -np.eye(3)
        current_beta = -np.eye(3)
        current_energies = np.zeros(3)
        current_occupations = np.zeros(3)
        scf_drv._molecular_orbitals = MolecularOrbitals(
            [current_alpha, current_beta],
            [current_energies, current_energies],
            [current_occupations, current_occupations], molorb.unrest)

        scf_drv._update_mol_orbs_phase()

        if self.is_master():
            updated_alpha = scf_drv.molecular_orbitals.alpha_to_numpy()
            updated_beta = scf_drv.molecular_orbitals.beta_to_numpy()
            assert np.allclose(updated_alpha[:, :2], ref_alpha)
            assert np.allclose(updated_beta[:, :2], ref_beta)
            assert np.allclose(updated_alpha[:, 2], [0.0, 0.0, -1.0])
            assert np.allclose(updated_beta[:, 2], [0.0, 0.0, -1.0])

    @pytest.mark.parametrize('ri', [False, True])
    def test_user_supplied_start_orbitals_are_not_checkpoint_restart(
            self, tmp_path, ri):

        molecule, basis = self.get_water_and_basis()
        checkpoint_file = tmp_path / "user_start_should_not_exist.h5"

        ref_drv, ref_results = self.run_hf_scf(molecule, basis, ri)

        start_drv = ScfRestrictedDriver()
        start_drv.ri = ri
        start_drv.ostream.mute()
        start_drv.checkpoint_file = str(checkpoint_file)

        if self.is_master():
            start_orbitals = ref_drv.molecular_orbitals.alpha_to_numpy().copy()
        else:
            start_orbitals = None

        start_drv.set_start_orbitals(molecule, basis, start_orbitals)
        if self.is_master():
            assert not checkpoint_file.exists()
        start_results = start_drv.compute(molecule, basis)
        self.check_ri_used(start_drv, ri)

        assert start_drv.restart is False
        assert start_drv._use_start_orbitals is True
        if self.is_master():
            assert start_drv._ref_mol_orbs is not None
            assert checkpoint_file.exists()
            assert start_results["scf_energy"] == pytest.approx(
                ref_results["scf_energy"], abs=1.0e-10)

    @pytest.mark.parametrize('ri', [False, True])
    def test_user_supplied_converged_orbitals_have_mo_energies(self, ri):

        molecule, basis = self.get_water_and_basis()

        ref_drv, ref_results = self.run_hf_scf(molecule, basis, ri)

        start_drv = ScfRestrictedDriver()
        start_drv.ri = ri
        start_drv.ostream.mute()

        if self.is_master():
            start_orbitals = ref_drv.molecular_orbitals.alpha_to_numpy().copy()
        else:
            start_orbitals = None

        start_drv.set_start_orbitals(molecule, basis, start_orbitals)
        start_results = start_drv.compute(molecule, basis)
        self.check_ri_used(start_drv, ri)

        if self.is_master():
            assert not np.allclose(start_results["E_alpha"], 0.0)
            assert np.max(
                np.abs(start_results["E_alpha"] -
                       ref_results["E_alpha"])) < 1.0e-6
            assert np.max(
                np.abs(start_drv.molecular_orbitals.ea_to_numpy() -
                       ref_results["E_alpha"])) < 1.0e-6

    @pytest.mark.parametrize('ri', [False, True])
    def test_clear_start_orbitals_resets_user_start_mode(self, ri):

        molecule, basis = self.get_water_and_basis()

        ref_drv, _ = self.run_hf_scf(molecule, basis, ri)

        start_drv = ScfRestrictedDriver()
        start_drv.ri = ri
        start_drv.ostream.mute()

        if self.is_master():
            start_orbitals = ref_drv.molecular_orbitals.alpha_to_numpy().copy()
        else:
            start_orbitals = None

        start_drv.set_start_orbitals(molecule, basis, start_orbitals)
        assert start_drv.restart is False
        assert start_drv._use_start_orbitals is True

        start_drv._mom = ('alpha', 'beta')
        start_drv.clear_start_orbitals()

        assert start_drv.restart is False
        assert start_drv._use_start_orbitals is False
        assert start_drv._mom is None

    @pytest.mark.parametrize('ri', [False, True])
    def test_scfdriver_deepcopy(self, ri):

        molecule, basis = self.get_water_and_basis()

        scf_drv, scf_results = self.run_hf_scf(
            molecule, basis, ri, lambda drv: setattr(drv, "xcfun", "pbe"))

        scf_drv_copy = deepcopy(scf_drv)

        assert scf_drv_copy.xcfun == scf_drv.xcfun
        assert scf_drv_copy.scf_energy == scf_drv.scf_energy
        if self.is_master():
            assert np.allclose(scf_drv_copy.scf_results['D_alpha'],
                               scf_drv.scf_results['D_alpha'])

    def test_environment_state_initialized_in_constructor(self):

        # External consumers such as the gradient driver read
        # scf_driver._gostshyp_drv, and the energy printout reads smd_energy
        # and _e_gostshyp. These attributes must exist on a freshly
        # constructed driver, e.g. when SCF results are restored from a
        # checkpoint file without running compute() on this instance.

        for driver in (ScfRestrictedDriver(), ScfUnrestrictedDriver(),
                       ScfRestrictedOpenDriver()):
            driver.ostream.mute()

            assert driver._gostshyp_drv is None
            assert driver._e_gostshyp == 0.0
            assert driver.smd_energy == 0.0
            assert driver.smd_cds_energy == 0.0

    @pytest.mark.parametrize('ri', [False, True])
    def test_restricted_driver_helper_branches(self, ri):

        driver = ScfRestrictedDriver()
        driver.ri = ri
        driver.ostream.mute()

        driver.embedding = {'settings': {'embedding_method': 'fika'}}
        assert driver.get_scf_type_str() == (
            'Spin-Restricted Hartree-Fock with PE')

        driver._dft = True
        assert driver.get_scf_type_str() == (
            'Spin-Restricted Kohn-Sham with PE')

    @pytest.mark.parametrize('ri', [False, True])
    def test_unrestricted_helper_branches_and_natural_orbitals(self, ri):

        molecule, basis = self.get_open_shell_water_and_basis()
        driver = ScfUnrestrictedDriver()
        driver.ri = ri
        driver.ostream.mute()

        n_orbitals = basis.get_dimension_of_basis()
        pfon_fock_a = np.diag(np.linspace(-1.5, 1.5, n_orbitals))
        pfon_fock_b = np.diag(np.linspace(-1.2, 1.8, n_orbitals))

        driver.pfon = True
        driver.pfon_temperature = 200000.0
        driver.pfon_nocc = 1
        driver.pfon_nvir = 1

        mol_orbs = driver._gen_molecular_orbitals(molecule, basis,
                                                  (pfon_fock_a, pfon_fock_b),
                                                  np.eye(n_orbitals))

        nocc_a = molecule.number_of_alpha_occupied_orbitals(basis)
        nocc_b = molecule.number_of_beta_occupied_orbitals(basis)

        if self.is_master():
            assert mol_orbs.get_orbitals_type() == molorb.unrest
            assert mol_orbs.occa_to_numpy().sum() == pytest.approx(nocc_a)
            assert mol_orbs.occb_to_numpy().sum() == pytest.approx(nocc_b)
            assert 0.0 < mol_orbs.occa_to_numpy()[nocc_a] < 1.0
            assert 0.0 < mol_orbs.occb_to_numpy()[nocc_b] < 1.0

        scf_results = driver.compute(molecule, basis)
        natural_orbitals = driver.natural_orbitals()

        assert scf_results is not None
        self.check_ri_used(driver, ri)
        if self.is_master():
            assert natural_orbitals.get_orbitals_type() == molorb.rest
            occupations = natural_orbitals.occa_to_numpy()
            assert np.all(occupations[:-1] >= occupations[1:])
            assert np.all(occupations >= -1.0e-12)
            assert np.all(occupations <= 2.0 + 1.0e-12)

        driver.embedding = {'settings': {'embedding_method': 'fika'}}
        assert driver.get_scf_type_str() == (
            'Spin-Unrestricted Hartree-Fock with PE')

        driver._dft = True
        assert driver.get_scf_type_str() == (
            'Spin-Unrestricted Kohn-Sham with PE')

        copied = deepcopy(driver)
        assert copied.ostream is driver.ostream
        assert copied.comm is driver.comm
        assert copied.xcfun == driver.xcfun
        if self.is_master():
            assert np.allclose(copied.scf_results['D_alpha'],
                               driver.scf_results['D_alpha'])

    def test_restricted_open_helper_branches(self):

        molecule, basis = self.get_open_shell_water_and_basis()
        driver = ScfRestrictedOpenDriver()
        driver.ostream.mute()

        n_orbitals = basis.get_dimension_of_basis()
        pfon_fock = np.diag(np.linspace(-1.5, 1.5, n_orbitals))

        driver.pfon = True
        driver.pfon_temperature = 200000.0
        driver.pfon_nocc = 1
        driver.pfon_nvir = 1

        mol_orbs = driver._gen_molecular_orbitals(molecule, basis, (pfon_fock,),
                                                  np.eye(n_orbitals))

        nocc_a = molecule.number_of_alpha_occupied_orbitals(basis)
        nocc_b = molecule.number_of_beta_occupied_orbitals(basis)

        if self.is_master():
            assert mol_orbs.get_orbitals_type() == molorb.restopen
            assert mol_orbs.occa_to_numpy().sum() == pytest.approx(nocc_a)
            assert mol_orbs.occb_to_numpy().sum() == pytest.approx(nocc_b)
            assert 0.0 < mol_orbs.occa_to_numpy()[nocc_a] < 1.0
            assert 0.0 < mol_orbs.occb_to_numpy()[nocc_b] < 1.0

        driver.embedding = {'settings': {'embedding_method': 'fika'}}
        assert driver.get_scf_type_str() == (
            'Spin-Restricted Open-Shell Hartree-Fock with PE')

        driver._dft = True
        assert driver.get_scf_type_str() == (
            'Spin-Restricted Open-Shell Kohn-Sham with PE')

        copied = deepcopy(driver)
        assert copied.ostream is driver.ostream
        assert copied.comm is driver.comm
        assert copied._scf_type == driver._scf_type

    @pytest.mark.parametrize('ri', [False, True])
    def test_diis_threshold_above_initial_gradient(self, ri):

        # With a DIIS threshold below the initial electronic gradient, no
        # error vectors are stored and the current Fock/Kohn-Sham matrices
        # must be used instead of raising an error.
        molecule, basis = self.get_water_and_basis()

        def configure(driver):
            driver.restart = False
            driver.diis_thresh = 1.0e-8

        scf_drv, scf_results = self.run_hf_scf(molecule, basis, ri, configure)

        assert scf_results is not None
        assert scf_drv.is_converged

    @pytest.mark.parametrize('ri', [False, True])
    def test_guess_unpaired_electrons_warning_for_restricted(
            self, tmp_path, ri):

        molecule, basis = self.get_water_and_basis()

        comm = MPI.COMM_WORLD
        ostream = OutputStream.create_mpi_ostream(
            comm, str(tmp_path / 'guess_restricted.out'))

        scf_drv = ScfRestrictedDriver(comm, ostream)
        scf_drv.ri = ri
        scf_drv.guess_unpaired_electrons = '1(1.0)'
        scf_drv.max_iter = 2
        scf_drv.conv_thresh = 1.0e-12

        scf_results = scf_drv.compute(molecule, basis)

        assert scf_results is None
        self.check_ri_used(scf_drv, ri)
        if self.is_master():
            output = (tmp_path / 'guess_restricted.out').read_text()
            assert 'Ignoring "guess_unpaired_electrons" in spin-restricted SCF calculation.' in output

    @pytest.mark.parametrize('ri', [False, True])
    def test_guess_unpaired_electrons_are_parsed_for_unrestricted(
            self, tmp_path, ri):

        molecule, basis = self.get_water_and_basis()
        molecule.set_charge(1)
        molecule.set_multiplicity(2)

        comm = MPI.COMM_WORLD
        ostream = OutputStream.create_mpi_ostream(
            comm, str(tmp_path / 'guess_unrestricted.out'))

        scf_drv = ScfUnrestrictedDriver(comm, ostream)
        scf_drv.ri = ri
        scf_drv.guess_unpaired_electrons = '1(1.0), 2(-0.5)'
        scf_drv.max_iter = 2
        scf_drv.conv_thresh = 1.0e-12

        scf_results = scf_drv.compute(molecule, basis)

        assert scf_results is None
        self.check_ri_used(scf_drv, ri)
        if self.is_master():
            output = (tmp_path / 'guess_unrestricted.out').read_text()
            assert 'Generating initial guess with user-provided information...' in output
            assert '1.0 unpaired alpha electrons on atom 1 (O)' in output
            assert '0.5 unpaired beta  electrons on atom 2 (H)' in output

    @pytest.mark.parametrize('ri', [False, True])
    def test_level_shifting_real_scf(self, tmp_path, ri):

        molecule, basis = self.get_water_and_basis()

        comm = MPI.COMM_WORLD
        ostream = OutputStream.create_mpi_ostream(
            comm, str(tmp_path / 'level_shifting.out'))

        scf_drv = ScfRestrictedDriver(comm, ostream)
        scf_drv.ri = ri
        scf_drv.acc_type = 'diis'
        scf_drv.level_shifting = 0.2

        scf_results = scf_drv.compute(molecule, basis)
        assert scf_drv.is_converged
        assert scf_drv.level_shifting == 0.0
        self.check_ri_used(scf_drv, ri)

        if self.is_master():
            output = (tmp_path / 'level_shifting.out').read_text()
            assert 'Applying level-shifting' in output
            assert 'Applying pseudo-FON' not in output

        ref_drv, ref_results = self.run_hf_scf(
            molecule, basis, ri, lambda drv: setattr(drv, 'acc_type', 'diis'))
        assert ref_drv.is_converged

        if self.is_master():
            self.assert_scf_results_close(scf_results, ref_results)

    @pytest.mark.parametrize('ri', [False, True])
    def test_level_shift_smoothing_real_scf(self, monkeypatch, ri):

        molecule, basis = self.get_water_and_basis()

        smoothing_calls = []
        original_smooth = ScfRestrictedDriver._smooth_level_shift

        def track_smoothing(driver, level_shift):
            smoothing_calls.append(driver.level_shift_smoothing)
            return original_smooth(driver, level_shift)

        monkeypatch.setattr(ScfRestrictedDriver, '_smooth_level_shift',
                            track_smoothing)

        energies = {}
        for smoothing in (0.0, 0.25):
            def configure(driver, smoothing=smoothing):
                driver.acc_type = 'diis'
                driver.level_shifting = 0.2
                driver.level_shift_smoothing = smoothing

            scf_drv, scf_results = self.run_hf_scf(molecule, basis, ri,
                                                   configure)
            assert scf_drv.is_converged

            if self.is_master():
                energies[smoothing] = scf_results['scf_energy']

        if self.is_master():
            assert len(smoothing_calls) > 1
            assert all(smoothing == 0.25 for smoothing in smoothing_calls)
            assert energies[0.0] == pytest.approx(energies[0.25], abs=1.0e-10)

    @pytest.mark.parametrize('ri', [False, True])
    def test_level_shifting_decrement_and_clamp(self, tmp_path, ri):

        molecule, basis = self.get_water_and_basis()

        comm = MPI.COMM_WORLD
        ostream = OutputStream.create_mpi_ostream(
            comm, str(tmp_path / 'level_shifting_clamp.out'))

        scf_drv = ScfRestrictedDriver(comm, ostream)
        scf_drv.ri = ri
        scf_drv.acc_type = 'diis'
        scf_drv.level_shifting = 0.2
        scf_drv.level_shifting_delta = 0.5

        scf_results_not_used = scf_drv.compute(molecule, basis)
        assert scf_drv.is_converged
        assert scf_drv.level_shifting == 0.0
        self.check_ri_used(scf_drv, ri)

        if self.is_master():
            output = (tmp_path / 'level_shifting_clamp.out').read_text()
            # Level shifting is skipped on the fresh-guess iteration and, with
            # a delta (0.5) larger than the initial value (0.2), is clamped to
            # zero right after the first application.
            assert output.count('Applying level-shifting') == 1
            assert 'Applying level-shifting (0.20au)' in output

    @pytest.mark.parametrize('ri', [False, True])
    def test_pfon_real_scf(self, tmp_path, ri):

        molecule, basis = self.get_water_and_basis()

        comm = MPI.COMM_WORLD
        ostream = OutputStream.create_mpi_ostream(
            comm, str(tmp_path / 'pfon.out'))

        scf_drv = ScfRestrictedDriver(comm, ostream)
        scf_drv.ri = ri
        scf_drv.acc_type = 'diis'
        scf_drv.pfon = True
        scf_drv.pfon_temperature = 1000

        scf_results = scf_drv.compute(molecule, basis)
        assert scf_drv.is_converged
        assert scf_drv.pfon_temperature == 0
        self.check_ri_used(scf_drv, ri)

        if self.is_master():
            output = (tmp_path / 'pfon.out').read_text()
            assert 'Applying pseudo-FON' in output
            assert 'Applying level-shifting' not in output

        ref_drv, ref_results = self.run_hf_scf(
            molecule, basis, ri, lambda drv: setattr(drv, 'acc_type', 'diis'))
        assert ref_drv.is_converged

        if self.is_master():
            self.assert_scf_results_close(scf_results, ref_results)

    @pytest.mark.parametrize('acc_type, expected_acc_type', [
        ('l2_diis', 'DIIS'),
    ])
    @pytest.mark.parametrize(
        'modifier', ['level_shifting', 'pfon', 'density_damping'])
    @pytest.mark.parametrize('ri', [False, True])
    def test_scf_modifiers_use_single_level_diis(self, acc_type,
                                                 expected_acc_type, modifier,
                                                 ri):

        molecule, basis = self.get_water_and_basis()

        def configure(driver):
            driver.acc_type = acc_type
            if modifier == 'level_shifting':
                driver.level_shifting = 0.2
            elif modifier == 'pfon':
                driver.pfon = True
                driver.pfon_temperature = 1000
            elif modifier == 'density_damping':
                driver.density_damping = True

        scf_drv, _ = self.run_hf_scf(molecule, basis, ri, configure)

        assert scf_drv.is_converged
        assert scf_drv.acc_type == expected_acc_type

    @pytest.mark.parametrize('ri', [False, True])
    def test_apply_level_shifting_restricted(self, ri):

        molecule, basis = self.get_water_and_basis()
        n_mo = basis.get_dimension_of_basis()
        nocc = molecule.number_of_alpha_occupied_orbitals(basis)

        fock = np.diag(np.linspace(-1.0, 1.0, n_mo))
        ovl = np.eye(n_mo)
        coeffs = np.eye(n_mo)
        energies = np.diag(fock).copy()
        occupations = np.zeros(n_mo)

        driver = ScfRestrictedDriver()
        driver.ri = ri
        driver.ostream.mute()
        driver.level_shifting = 0.5
        driver._molecular_orbitals = MolecularOrbitals(
            [coeffs], [energies], [occupations], molorb.rest)

        shifted = driver._apply_level_shifting(molecule, basis, (fock,), ovl)

        expected = np.diag(fock).copy()
        expected[nocc:] += 0.5

        if self.is_master():
            assert np.allclose(np.diag(shifted[0]), expected)
            assert np.allclose(np.diag(shifted[0])[:nocc], np.diag(fock)[:nocc])
            assert np.allclose(shifted[0], shifted[0].T)

    @pytest.mark.parametrize('ri', [False, True])
    def test_apply_level_shifting_unrestricted(self, ri):

        molecule, basis = self.get_open_shell_water_and_basis()
        n_mo = basis.get_dimension_of_basis()
        nocc_a = molecule.number_of_alpha_occupied_orbitals(basis)
        nocc_b = molecule.number_of_beta_occupied_orbitals(basis)

        fock_a = np.diag(np.linspace(-1.0, 1.0, n_mo))
        fock_b = np.diag(np.linspace(-0.8, 1.2, n_mo))
        ovl = np.eye(n_mo)
        coeffs = np.eye(n_mo)
        energies_a = np.diag(fock_a).copy()
        energies_b = np.diag(fock_b).copy()
        occupations = np.zeros(n_mo)

        driver = ScfUnrestrictedDriver()
        driver.ri = ri
        driver.ostream.mute()
        driver.level_shifting = 0.5
        driver._molecular_orbitals = MolecularOrbitals(
            [coeffs, coeffs], [energies_a, energies_b],
            [occupations, occupations], molorb.unrest)

        shifted = driver._apply_level_shifting(
            molecule, basis, (fock_a, fock_b), ovl)

        expected_a = np.diag(fock_a).copy()
        expected_a[nocc_a:] += 0.5
        expected_b = np.diag(fock_b).copy()
        expected_b[nocc_b:] += 0.5

        if self.is_master():
            assert np.allclose(np.diag(shifted[0]), expected_a)
            assert np.allclose(np.diag(shifted[1]), expected_b)
            assert np.allclose(shifted[0], shifted[0].T)
            assert np.allclose(shifted[1], shifted[1].T)

    def test_apply_level_shifting_restricted_open(self):

        molecule, basis = self.get_open_shell_water_and_basis()
        n_mo = basis.get_dimension_of_basis()
        nocc_a = molecule.number_of_alpha_occupied_orbitals(basis)

        fock = np.diag(np.linspace(-1.0, 1.0, n_mo))
        ovl = np.eye(n_mo)
        coeffs = np.eye(n_mo)
        energies = np.diag(fock).copy()
        occupations = np.zeros(n_mo)

        driver = ScfRestrictedOpenDriver()
        driver.ostream.mute()
        driver.level_shifting = 0.5
        driver._molecular_orbitals = MolecularOrbitals(
            [coeffs], [energies], [occupations, occupations], molorb.restopen)

        shifted = driver._apply_level_shifting(molecule, basis, (fock,), ovl)

        expected = np.diag(fock).copy()
        expected[nocc_a:] += 0.5

        if self.is_master():
            assert np.allclose(np.diag(shifted[0]), expected)
            assert np.allclose(shifted[0], shifted[0].T)

    @pytest.mark.parametrize('ri', [False, True])
    def test_build_add_level_shift_restricted(self, ri):

        molecule, basis = self.get_water_and_basis()
        n_mo = basis.get_dimension_of_basis()

        fock = np.diag(np.linspace(-1.0, 1.0, n_mo))
        ovl = np.eye(n_mo)
        coeffs = np.eye(n_mo)
        energies = np.diag(fock).copy()
        occupations = np.zeros(n_mo)

        driver = ScfRestrictedDriver()
        driver.ri = ri
        driver.ostream.mute()
        driver.level_shifting = 0.5
        driver._molecular_orbitals = MolecularOrbitals(
            [coeffs], [energies], [occupations], molorb.rest)

        shifted = driver._apply_level_shifting(molecule, basis, (fock,), ovl)
        level_shift = driver._build_level_shift(molecule, basis, ovl)
        rebuilt = driver._add_level_shift((fock,), level_shift)

        if self.is_master():
            assert np.allclose(rebuilt[0], shifted[0])

    @pytest.mark.parametrize('ri', [False, True])
    def test_build_add_level_shift_unrestricted(self, ri):

        molecule, basis = self.get_open_shell_water_and_basis()
        n_mo = basis.get_dimension_of_basis()

        fock_a = np.diag(np.linspace(-1.0, 1.0, n_mo))
        fock_b = np.diag(np.linspace(-0.8, 1.2, n_mo))
        ovl = np.eye(n_mo)
        coeffs = np.eye(n_mo)
        energies_a = np.diag(fock_a).copy()
        energies_b = np.diag(fock_b).copy()
        occupations = np.zeros(n_mo)

        driver = ScfUnrestrictedDriver()
        driver.ri = ri
        driver.ostream.mute()
        driver.level_shifting = 0.5
        driver._molecular_orbitals = MolecularOrbitals(
            [coeffs, coeffs], [energies_a, energies_b],
            [occupations, occupations], molorb.unrest)

        shifted = driver._apply_level_shifting(
            molecule, basis, (fock_a, fock_b), ovl)
        level_shift = driver._build_level_shift(molecule, basis, ovl)
        rebuilt = driver._add_level_shift((fock_a, fock_b), level_shift)

        if self.is_master():
            assert np.allclose(rebuilt[0], shifted[0])
            assert np.allclose(rebuilt[1], shifted[1])

    def test_build_add_level_shift_restricted_open(self):

        molecule, basis = self.get_open_shell_water_and_basis()
        n_mo = basis.get_dimension_of_basis()

        fock = np.diag(np.linspace(-1.0, 1.0, n_mo))
        ovl = np.eye(n_mo)
        coeffs = np.eye(n_mo)
        energies = np.diag(fock).copy()
        occupations = np.zeros(n_mo)

        driver = ScfRestrictedOpenDriver()
        driver.ostream.mute()
        driver.level_shifting = 0.5
        driver._molecular_orbitals = MolecularOrbitals(
            [coeffs], [energies], [occupations, occupations], molorb.restopen)

        shifted = driver._apply_level_shifting(molecule, basis, (fock,), ovl)
        level_shift = driver._build_level_shift(molecule, basis, ovl)
        rebuilt = driver._add_level_shift((fock,), level_shift)

        if self.is_master():
            assert np.allclose(rebuilt[0], shifted[0])

    @pytest.mark.parametrize('ri', [False, True])
    def test_smooth_level_shift_restricted(self, ri):

        driver = ScfRestrictedDriver()
        driver.ri = ri
        driver.ostream.mute()
        driver.level_shift_smoothing = 0.25

        level_shift = (np.diag(np.arange(1.0, 5.0)),)

        first = driver._smooth_level_shift(level_shift)
        assert np.allclose(first[0], level_shift[0])

        smaller = (0.5 * level_shift[0],)
        second = driver._smooth_level_shift(smaller)
        expected = 0.75 * smaller[0] + 0.25 * first[0]
        assert np.allclose(second[0], expected)

    @pytest.mark.parametrize('ri', [False, True])
    def test_smooth_level_shift_unrestricted(self, ri):

        driver = ScfUnrestrictedDriver()
        driver.ri = ri
        driver.ostream.mute()
        driver.level_shift_smoothing = 0.25

        level_shift = (np.diag([0.0, 1.0]), np.diag([0.0, 2.0]))

        first = driver._smooth_level_shift(level_shift)
        assert np.allclose(first[0], level_shift[0])
        assert np.allclose(first[1], level_shift[1])

        smaller = (0.5 * level_shift[0], 0.5 * level_shift[1])
        second = driver._smooth_level_shift(smaller)
        assert np.allclose(second[0], 0.75 * smaller[0] + 0.25 * first[0])
        assert np.allclose(second[1], 0.75 * smaller[1] + 0.25 * first[1])

    @pytest.mark.parametrize('ri', [False, True])
    def test_level_shifting_keywords_parsed(self, ri):

        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()

        scf_drv.update_settings({
            'level_shifting': '0.25',
            'level_shifting_delta': '0.05',
            'level_shift_smoothing': '0.35',
        })

        assert scf_drv.level_shifting == pytest.approx(0.25)
        assert scf_drv.level_shifting_delta == pytest.approx(0.05)
        assert scf_drv.level_shift_smoothing == pytest.approx(0.35)

    @pytest.mark.parametrize('ri', [False, True])
    def test_registered_scf_controls_parse(self, ri):

        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()

        scf_drv.update_settings({'diis_thresh': '1.0e-2'},
                                {'cpcm_radii_scaling': '1.1'})

        assert scf_drv.diis_thresh == pytest.approx(1.0e-2)
        assert scf_drv.cpcm_radii_scaling == pytest.approx(1.1)

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    @pytest.mark.parametrize('ri', [False, True])
    def test_level_shift_smoothing_validation(self, ri):

        molecule, basis = self.get_water_and_basis()

        for bad_value in (-0.1, 1.0, 1.5):
            def configure(driver, bad_value=bad_value):
                driver.level_shifting = 0.2
                driver.level_shift_smoothing = bad_value

            with pytest.raises(VeloxChemError,
                               match="level_shift_smoothing"):
                self.run_hf_scf(molecule, basis, ri, configure)

    @pytest.mark.parametrize('ri', [False, True])
    def test_scf_modifier_delay_convergence(self, ri):

        molecule, basis = self.get_water_and_basis()
        scf_drv = ScfRestrictedDriver(MPI.COMM_WORLD, OutputStream(None))
        scf_drv.ri = ri
        scf_drv.restart = False
        scf_drv._num_iter = 1
        scf_drv._iter_data = {'gradient_norm': 0.0}

        scf_drv._check_convergence(molecule, basis, None, True)
        assert not scf_drv.is_converged

        scf_drv._check_convergence(molecule, basis, None, False)
        assert scf_drv.is_converged

    @pytest.mark.parametrize('ri', [False, True])
    def test_density_damping_marks_next_convergence_check(
            self, monkeypatch, ri):

        molecule, basis = self.get_water_and_basis()

        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()
        scf_drv.acc_type = 'diis'
        scf_drv.density_damping = True
        scf_drv.max_iter = 3
        scf_drv.conv_thresh = 1.0e-12

        # Control the damping branch independently of the numerical SCF
        # trajectory. A gradient above 1.0e-2 activates damping, while the
        # subsequent smaller gradient makes den_damp equal to 1.0 and clears
        # the modifier flag for the next convergence check.
        def controlled_gradient(fock_mat, ovl_mat, den_mat, oao_mat):
            gradient_norm = (2.0e-2
                             if scf_drv._num_iter <= 1 else 1.0e-3)
            e_mat = np.zeros_like(ovl_mat)
            return e_mat, gradient_norm, gradient_norm

        monkeypatch.setattr(scf_drv, '_comp_gradient', controlled_gradient)

        calls = []
        original_check = scf_drv._check_convergence

        def tracked_check(molecule, ao_basis, ovl_mat, use_scf_modifier):
            calls.append((scf_drv._num_iter, use_scf_modifier))
            return original_check(molecule, ao_basis, ovl_mat,
                                  use_scf_modifier)

        monkeypatch.setattr(scf_drv, '_check_convergence', tracked_check)

        scf_drv.compute(molecule, basis)
        self.check_ri_used(scf_drv, ri)

        # The fresh-guess cycle is not damped. Damping after iteration 1 marks
        # iteration 2, and the undamped update after iteration 2 clears the
        # marker for iteration 3.
        assert calls == [(0, False), (1, False), (2, True), (3, False)]

    @pytest.mark.parametrize('ri', [False, True])
    def test_density_damping_changes_real_scf_trajectory(self, ri):

        molecule, basis = self.get_water_and_basis()

        ref_drv = ScfRestrictedDriver()
        ref_drv.ri = ri
        ref_drv.ostream.mute()
        ref_drv.acc_type = 'diis'
        ref_drv.max_iter = 2
        ref_drv.conv_thresh = 1.0e-12
        ref_results = ref_drv.compute(molecule, basis)

        damped_drv = ScfRestrictedDriver()
        damped_drv.ri = ri
        damped_drv.ostream.mute()
        damped_drv.acc_type = 'diis'
        damped_drv.max_iter = 2
        damped_drv.conv_thresh = 1.0e-12
        damped_drv.density_damping = True
        damped_results = damped_drv.compute(molecule, basis)

        assert ref_results is None
        assert damped_results is None
        assert len(ref_drv.history) == len(damped_drv.history) == 2
        self.check_ri_used(ref_drv, ri)
        self.check_ri_used(damped_drv, ri)

        if self.is_master():
            ref_energies = np.array(
                [step['energy'] for step in ref_drv.history])
            damped_energies = np.array(
                [step['energy'] for step in damped_drv.history])
            assert np.max(np.abs(ref_energies - damped_energies)) > 1.0e-4
            assert np.max(np.abs(ref_drv.density[0] -
                                 damped_drv.density[0])) > 1.0e-4

    def test_effective_nuclear_charges_subtract_ecp_core(self):

        class MoleculeStub:

            @staticmethod
            def get_element_ids():
                return np.array([8.0, 1.0])

            @staticmethod
            def number_of_atoms():
                return 2

        class BasisStub:

            @staticmethod
            def get_number_of_ecp_core_electrons():
                return np.array([2.0, 0.0])

        effective_charges = Molecule.get_effective_nuclear_charges(
            MoleculeStub(), BasisStub())

        assert np.allclose(effective_charges, np.array([6.0, 1.0]))
