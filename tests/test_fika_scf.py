from mpi4py import MPI
from pathlib import Path
import h5py
import numpy as np
import pytest

from veloxchem.veloxchemlib import mpi_master, bohr_in_angstrom
from veloxchem.errorhandler import VeloxChemError
from veloxchem.molecule import Molecule
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.scfrestdriver import ScfRestrictedDriver
from veloxchem.lrsolver import LinearResponseSolver
from veloxchem.fikapdbreader import FikaPdbReader
from veloxchem.veloxchemlib import (FikaClassicalSystem, FikaForceField,
                                    fika_polarizable_sites)

from test_fika_pdbreader import get_pdb, get_waters


def write_droplet(directory):
    """
    Acrolein (MOL) and 40 waters in a PDB file in a directory shared by all
    ranks.
    """

    path = None
    if MPI.COMM_WORLD.Get_rank() == mpi_master():
        path = Path(directory) / 'fika_droplet.pdb'
        path.write_text(get_pdb(get_waters(40)))
        path = str(path)
    return MPI.COMM_WORLD.bcast(path, root=mpi_master())


def fika_embedding(pdb_file, damping=None):

    return {
        'settings': {
            'embedding_method': 'fika',
            'damping': damping,
            # these regression values use the no-switching embedding
            'switching': None,
        },
        'inputs': {
            'pdb_file': pdb_file,
            'solvent': {
                'HOH': 'ahlstrom'
            },
        },
    }


def run_scf(molecule, basis, embedding, *, ri):

    scf_drv = ScfRestrictedDriver()
    scf_drv.ri = ri
    scf_drv.ostream.mute()
    scf_drv.conv_thresh = 1.0e-8
    scf_drv.embedding = embedding
    scf_results = scf_drv.compute(molecule, basis)

    if scf_drv.rank == mpi_master():
        if ri:
            assert scf_results['ri_jk'] or scf_results['ri_coulomb']
            assert not scf_results['ri_fallback']

    return scf_drv, scf_results


def run_lrs(molecule, basis, embedding, scf_results):

    lrs_drv = LinearResponseSolver()
    lrs_drv.ostream.mute()
    lrs_drv.conv_thresh = 1.0e-8
    lrs_drv.frequencies = [0.0, 0.04]
    lrs_drv.embedding = embedding
    results = lrs_drv.compute(molecule, basis, scf_results)
    if MPI.COMM_WORLD.Get_rank() != mpi_master():
        return None
    return np.array([
        results['response_functions'][(a, b, w)]
        for w in lrs_drv.frequencies
        for a in 'xyz'
        for b in 'xyz'
    ])


@pytest.mark.solvers
class TestFikaScf:

    @pytest.mark.parametrize('ri', [
        pytest.param(False, marks=pytest.mark.timeconsuming),
        True,
    ])
    def test_scf_and_response(self, tmp_path, ri):

        pdb_file = write_droplet(tmp_path)
        reader = FikaPdbReader()
        residues = reader.read(pdb_file)
        molecule = reader.get_solute(residues)
        basis = MolecularBasis.read(molecule, 'def2-svp', ostream=None)

        ref_file = Path(__file__).parent / 'data' / {
            False: 'fika_pe_reference.h5',
            True: 'fika_pe_reference_ri.h5'
        }[ri]
        with h5py.File(ref_file, 'r') as hf:
            ref_f_emb = np.array(hf.get('droplet_f_emb'))
            ref_response = np.array(hf.get('droplet_response'))

        fika = fika_embedding(pdb_file)
        fika_drv, fika_results = run_scf(molecule, basis, fika, ri=ri)

        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert fika_results['scf_energy'] == pytest.approx(
                {False: -190.61770854930165, True: -190.61756755272114}[ri],
                abs=1.0e-8)
            assert fika_results['E_emb'] == pytest.approx(
                {
                    False: -0.0032606747801258718,
                    True: -0.0032610353369353527
                }[ri],
                abs=1.0e-8)
            assert np.max(np.abs(fika_results['F_emb'] -
                                 ref_f_emb)) < 1.0e-7

            # Induced dipoles of the final density, one per oxygen.
            positions, _, _ = fika_polarizable_sites(
                fika_drv._embedding_drv.classical_system)
            assert fika_results['embedding_induced_dipoles'].shape == (
                positions.shape)

            # Each SCF step starts the dipoles from those of the previous one.
            iterations = fika_drv._embedding_drv.iterations
            assert max(iterations[len(iterations) // 2:]) < iterations[0]

        fika_prop = run_lrs(molecule, basis, fika, fika_results)

        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert np.max(np.abs(fika_prop - ref_response)) < 1.0e-6

    @pytest.mark.parametrize('ri', [
        pytest.param(False, marks=pytest.mark.timeconsuming),
        True,
    ])
    def test_excitations_and_complex_response(self, tmp_path, ri):

        from veloxchem.lreigensolver import LinearResponseEigenSolver
        from veloxchem.tdaeigensolver import TdaEigenSolver
        from veloxchem import ComplexResponse

        pdb_file = write_droplet(tmp_path)
        reader = FikaPdbReader()
        residues = reader.read(pdb_file)
        molecule = reader.get_solute(residues)
        basis = MolecularBasis.read(molecule, 'def2-svp', ostream=None)

        ref_file = Path(__file__).parent / 'data' / {
            False: 'fika_pe_reference.h5',
            True: 'fika_pe_reference_ri.h5'
        }[ri]
        with h5py.File(ref_file, 'r') as hf:
            ref_lr_eigenvalues = np.array(hf.get('droplet_lr_eigenvalues'))
            ref_tda_eigenvalues = np.array(hf.get('droplet_tda_eigenvalues'))
            ref_complex_response = np.array(
                hf.get('droplet_complex_response'))

        embedding = fika_embedding(pdb_file)
        scf_results = run_scf(molecule, basis, embedding, ri=ri)[1]

        def solve(solver, **settings):
            solver.ostream.mute()
            solver.conv_thresh = 1.0e-6
            solver.embedding = embedding
            for key, value in settings.items():
                setattr(solver, key, value)
            return solver.compute(molecule, basis, scf_results)

        rank_is_master = MPI.COMM_WORLD.Get_rank() == mpi_master()

        for solver_class, ref_eigenvalues in [
            (LinearResponseEigenSolver, ref_lr_eigenvalues),
            (TdaEigenSolver, ref_tda_eigenvalues),
        ]:
            results = solve(solver_class(), nstates=4)
            if rank_is_master:
                assert np.max(np.abs(results['eigenvalues'] -
                                     ref_eigenvalues)) < 1.0e-8

        frequencies = [0.0, 0.1, 0.2]
        results = solve(ComplexResponse(),
                        frequencies=frequencies,
                        damping=0.004)
        if rank_is_master:
            values = np.array([
                results['response_functions'][(a, a, w)]
                for w in frequencies
                for a in 'xyz'
            ])
            assert np.max(np.abs(values - ref_complex_response)) < (
                1.0e-7 * np.max(np.abs(ref_complex_response)))

    @pytest.mark.parametrize('ri', [
        pytest.param(False, marks=pytest.mark.timeconsuming),
        True,
    ])
    def test_response_with_subcommunicators(self, tmp_path, ri):

        # With subcommunicators each one embeds its own trial densities.
        from veloxchem.lreigensolver import LinearResponseEigenSolver

        pdb_file = write_droplet(tmp_path)
        reader = FikaPdbReader()
        molecule = reader.get_solute(reader.read(pdb_file))
        basis = MolecularBasis.read(molecule, 'def2-svp', ostream=None)
        embedding = fika_embedding(pdb_file)
        _, scf_results = run_scf(molecule, basis, embedding, ri=ri)

        def excitation_energies(use_subcomms):
            solver = LinearResponseEigenSolver()
            solver.ostream.mute()
            solver.conv_thresh = 1.0e-6
            solver.nstates = 4
            solver.use_subcomms = use_subcomms
            solver.embedding = embedding
            results = solver.compute(molecule, basis, scf_results)
            return results['eigenvalues'] if MPI.COMM_WORLD.Get_rank(
            ) == mpi_master() else None

        reference = excitation_energies(False)
        distributed = excitation_energies(True)
        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert np.max(np.abs(distributed - reference)) < 1.0e-10

    @pytest.mark.parametrize('ri', [False, True])
    @pytest.mark.timeconsuming
    def test_unrestricted(self, tmp_path, ri):

        from veloxchem.scfunrestdriver import ScfUnrestrictedDriver
        from veloxchem.scfrestopendriver import ScfRestrictedOpenDriver
        from veloxchem import (ComplexResponse, ComplexResponseUnrestrictedSolver,
                               LinearResponseUnrestrictedSolver,
                               LinearResponseUnrestrictedEigenSolver,
                               TdaEigenSolver, TdaUnrestrictedEigenSolver)

        pdb_file = write_droplet(tmp_path)
        reader = FikaPdbReader()
        molecule = reader.get_solute(reader.read(pdb_file))
        basis = MolecularBasis.read(molecule, 'def2-svp', ostream=None)
        embedding = fika_embedding(pdb_file)
        master = MPI.COMM_WORLD.Get_rank() == mpi_master()

        def scf(driver_class, mol):
            driver = driver_class()
            driver.ostream.mute()
            driver.ri = ri
            driver.conv_thresh = 1.0e-8
            driver.embedding = embedding
            results = driver.compute(mol, basis)

            if driver.rank == mpi_master():
                if ri:
                    assert results['ri_jk'] or results['ri_coulomb']
                    assert not results['ri_fallback']

            return results

        def solve(solver, scf_results, mol, **settings):
            solver.ostream.mute()
            solver.conv_thresh = 1.0e-6
            solver.embedding = embedding
            for key, value in settings.items():
                setattr(solver, key, value)
            return solver.compute(mol, basis, scf_results)

        def functions(results, frequencies):
            return np.array([
                results['response_functions'][(a, b, w)]
                for w in frequencies
                for a in 'xyz'
                for b in 'xyz'
            ])

        # A closed shell through the unrestricted path gives the restricted
        # results (TDA: closed-shell unrestricted RPA has a triplet
        # instability).
        restricted = run_scf(molecule, basis, embedding, ri=ri)[1]
        unrestricted = scf(ScfUnrestrictedDriver, molecule)
        frequencies = [0.0, 0.05]
        alpha = solve(LinearResponseSolver(), restricted, molecule,
                      frequencies=frequencies)
        alpha_u = solve(LinearResponseUnrestrictedSolver(), unrestricted,
                        molecule,
                        frequencies=frequencies)
        cpp = solve(ComplexResponse(), restricted, molecule,
                    frequencies=[0.1], damping=0.004)
        cpp_u = solve(ComplexResponseUnrestrictedSolver(), unrestricted,
                      molecule,
                      frequencies=[0.1],
                      damping=0.004)
        tda = solve(TdaEigenSolver(), restricted, molecule, nstates=3)
        tda_u = solve(TdaUnrestrictedEigenSolver(), unrestricted, molecule,
                      nstates=8)
        if master:
            assert unrestricted['scf_energy'] == pytest.approx(
                restricted['scf_energy'], abs=1.0e-9)
            assert np.max(
                np.abs(functions(alpha_u, frequencies) -
                       functions(alpha, frequencies))) < 1.0e-7
            assert np.max(
                np.abs(functions(cpp_u, [0.1]) - functions(cpp, [0.1]))) < 1.0e-7
            for energy in tda['eigenvalues']:
                assert np.min(np.abs(tda_u['eigenvalues'] - energy)) < 1.0e-8

        # An open shell: the cation doublet with UHF and ROHF, and the
        # unrestricted solvers.
        cation = Molecule(molecule)
        cation.set_charge(1)
        cation.set_multiplicity(2)
        uhf = scf(ScfUnrestrictedDriver, cation)
        rohf = scf(ScfRestrictedOpenDriver, cation)
        polarizability = solve(LinearResponseUnrestrictedSolver(), uhf, cation,
                               frequencies=[0.0])
        rpa = solve(LinearResponseUnrestrictedEigenSolver(), uhf, cation,
                    nstates=3,
                    max_iter=400)
        if master:
            assert uhf['E_emb'] < 0.0 and rohf['E_emb'] < 0.0
            assert uhf['scf_energy'] < rohf['scf_energy']
            assert all(
                polarizability['response_functions'][(a, a, 0.0)] < 0.0
                for a in 'xyz')
            assert np.all(rpa['eigenvalues'] > 0.0)

    @pytest.mark.parametrize('ri', [False, True])
    def test_fika_embedding_from_potfile(self, tmp_path, ri):
        molecule = Molecule.read_xyz_string("""3
            water
            O  0.000000  0.000000  0.000000
            H  0.000000  0.757000  0.586000
            H  0.000000 -0.757000  0.586000
        """)
        basis = MolecularBasis.read(molecule, 'sto-3g', ostream=None)

        potfile = tmp_path / 'fika.pot'
        potfile.write_text("""
            @environment
            units: angstrom
            xyz:
            O  3.000000  0.000000  0.000000  HOH_pe  1  O
            H  3.757000  0.000000  0.586000  HOH_pe  1  H1
            H  2.243000  0.000000  0.586000  HOH_pe  1  H2
            @end
            @charges
            O  -0.66900000  HOH_pe
            H   0.33450000  HOH_pe
            H   0.33450000  HOH_pe
            @end
            @polarizabilities
            O  9.718  0.0  0.0  9.718  0.0  9.718  HOH_pe
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
            @end
        """)

        # A potfile takes priority over an assigned embedding.
        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()
        scf_drv.embedding = {
            'settings': {
                'embedding_method': 'invalid'
            },
            'inputs': {
                'potfile': 'ignored.pot'
            },
        }
        scf_drv.potfile = str(potfile)
        results = scf_drv.compute(molecule, basis)

        if scf_drv.rank == mpi_master():
            if ri:
                assert results['ri_jk'] or results['ri_coulomb']
                assert not results['ri_fallback']

        assert scf_drv._pe
        assert scf_drv.embedding['settings']['embedding_method'] == 'fika'
        # the potfile path is resolved on the master rank and broadcast
        assert (Path(scf_drv.embedding['inputs']['potfile']).name ==
                potfile.name)
        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert scf_drv.embedding['inputs']['potfile'] == str(potfile)
        assert scf_drv._embedding_drv.classical_system.number_of_residues(
            True) == 1
        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert abs(results['E_emb']) > 0.0

    @pytest.mark.parametrize('old_inputs, warns', [
        ({'potfile': 'old.pot'}, False),
        ({'pdb_file': 'old.pdb', 'solvent': {'HOH': 'ahlstrom'}}, True),
    ])
    def test_potfile_keeps_fika_settings(self, tmp_path, capsys, old_inputs,
                                         warns):

        from veloxchem.sanitychecks import pe_sanity_check

        potfile = tmp_path / 'fika.pot'
        potfile.write_text("""
            @environment
            units: angstrom
            xyz:
            O  3.000000  0.000000  0.000000  HOH_pe  1  O
            H  3.757000  0.000000  0.586000  HOH_pe  1  H1
            H  2.243000  0.000000  0.586000  HOH_pe  1  H2
            @end
            @charges
            O  -0.66900000  HOH_pe
            H   0.33450000  HOH_pe
            H   0.33450000  HOH_pe
            @end
            @polarizabilities
            O  9.718  0.0  0.0  9.718  0.0  9.718  HOH_pe
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
            @end
        """)

        settings = {
            'embedding_method': 'fika',
            'damping': 'thole',
            'thole_a': 2.0,
        }

        # a potfile replaces the inputs of a fika embedding, and its
        # settings are kept
        scf_drv = ScfRestrictedDriver()
        scf_drv.embedding = {'settings': settings, 'inputs': old_inputs}
        scf_drv.potfile = str(potfile)
        pe_sanity_check(scf_drv)

        assert scf_drv._pe
        assert scf_drv.potfile is None
        assert scf_drv.embedding['settings'] == settings
        # the potfile path is resolved on the master rank and broadcast
        assert list(scf_drv.embedding['inputs']) == ['potfile']
        assert (Path(scf_drv.embedding['inputs']['potfile']).name ==
                potfile.name)
        # the assigned dictionary is not changed
        assert settings['damping'] == 'thole'

        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert scf_drv.embedding['inputs']['potfile'] == str(potfile)
            printed = capsys.readouterr().out
            assert ('potfile replaces the inputs' in printed) == warns

    @pytest.mark.parametrize('scf_embedding, route', [
        (False, 'update_settings'),
        (False, 'embedding'),
        (True, 'embedding'),
    ])
    def test_response_embedding_absent_from_scf(self, tmp_path, capsys,
                                                scf_embedding, route):

        molecule = Molecule.read_xyz_string("""3
            water
            O  0.000000  0.000000  0.000000
            H  0.000000  0.757000  0.586000
            H  0.000000 -0.757000  0.586000
        """)
        basis = MolecularBasis.read(molecule, 'sto-3g', ostream=None)

        potfile = tmp_path / 'fika.pot'
        potfile.write_text("""
            @environment
            units: angstrom
            xyz:
            O  3.000000  0.000000  0.000000  HOH_pe  1  O
            H  3.757000  0.000000  0.586000  HOH_pe  1  H1
            H  2.243000  0.000000  0.586000  HOH_pe  1  H2
            @end
            @charges
            O  -0.66900000  HOH_pe
            H   0.33450000  HOH_pe
            H   0.33450000  HOH_pe
            @end
            @polarizabilities
            O  9.718  0.0  0.0  9.718  0.0  9.718  HOH_pe
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
            @end
        """)
        embedding = {
            'settings': {
                'embedding_method': 'fika'
            },
            'inputs': {
                'potfile': str(potfile)
            },
        }

        scf_drv = ScfRestrictedDriver()
        scf_drv.ostream.mute()
        if scf_embedding:
            scf_drv.embedding = embedding
        scf_results = scf_drv.compute(molecule, basis)

        lrs_drv = LinearResponseSolver()
        lrs_drv.frequencies = [0.0]
        if route == 'update_settings':
            # as main.py passes the potfile of an input file
            lrs_drv.update_settings({}, {'potfile': str(potfile)})
        else:
            lrs_drv.embedding = embedding
        capsys.readouterr()
        lrs_drv.compute(molecule, basis, scf_results)

        # a response embedding on a gas-phase SCF is allowed, with a warning
        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            printed = capsys.readouterr().out
            warned = ('absent from the SCF reference: embedding' in printed)
            assert warned == (not scf_embedding)

    def test_pe_input_options(self, tmp_path, capsys):

        molecule = Molecule.read_xyz_string("""3
            water
            O  0.000000  0.000000  0.000000
            H  0.000000  0.757000  0.586000
            H  0.000000 -0.757000  0.586000
        """)
        basis = MolecularBasis.read(molecule, 'sto-3g', ostream=None)

        potfile = tmp_path / 'fika.pot'
        potfile.write_text("""
            @environment
            units: angstrom
            xyz:
            O  3.000000  0.000000  0.000000  HOH_pe  1  O
            H  3.757000  0.000000  0.586000  HOH_pe  1  H1
            H  2.243000  0.000000  0.586000  HOH_pe  1  H2
            @end
            @charges
            O  -0.66900000  HOH_pe
            H   0.33450000  HOH_pe
            H   0.33450000  HOH_pe
            @end
            @polarizabilities
            O  9.718  0.0  0.0  9.718  0.0  9.718  HOH_pe
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
            @end
        """)

        # as main.py passes an input file with a @pe group
        method_dict = {
            'potfile': str(potfile),
            'pe_options': {
                'damping': 'thole',
                'induced_tolerance': '1.0e-9',
            },
        }
        expected = {
            'embedding_method': 'fika',
            'damping': 'thole',
            'induced_dipoles': {
                'tolerance': 1.0e-9
            },
        }

        scf_drv = ScfRestrictedDriver()
        scf_drv.update_settings({}, method_dict)
        assert scf_drv.embedding['settings'] == expected
        assert scf_drv.pe_options == {}

        capsys.readouterr()
        scf_results = scf_drv.compute(molecule, basis)
        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            printed = capsys.readouterr().out
            assert 'damping         : Thole (a = 2.1304), non-default' in printed
            assert 'tolerance       : 1.0e-09' in printed

        # the response inherits the embedding of the SCF, which is the one
        # it forms from the same method settings
        lrs_drv = LinearResponseSolver()
        lrs_drv.frequencies = [0.0]
        lrs_drv.update_settings({}, method_dict)
        capsys.readouterr()
        lrs_drv.compute(molecule, basis, scf_results)
        assert lrs_drv.embedding['settings'] == expected
        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            printed = capsys.readouterr().out
            assert 'damping         : Thole (a = 2.1304), non-default' in printed
            assert 'will be overwritten' not in printed

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    def test_pe_input_options_need_potfile(self):

        scf_drv = ScfRestrictedDriver()
        with pytest.raises(VeloxChemError, match='@pe options need a potfile'):
            scf_drv.update_settings({}, {'pe_options': {'damping': 'thole'}})

    def test_response_restart_needs_same_potfile_content(self, tmp_path,
                                                         capsys):

        molecule = Molecule.read_xyz_string("""3
            water
            O  0.000000  0.000000  0.000000
            H  0.000000  0.757000  0.586000
            H  0.000000 -0.757000  0.586000
        """)
        basis = MolecularBasis.read(molecule, 'sto-3g', ostream=None)

        def potfile_text(scale):
            return f"""
                @environment
                units: angstrom
                xyz:
                O  3.000000  0.000000  0.000000  HOH_pe  1  O
                H  3.757000  0.000000  0.586000  HOH_pe  1  H1
                H  2.243000  0.000000  0.586000  HOH_pe  1  H2
                @end
                @charges
                O  {-0.669 * scale:.6f}  HOH_pe
                H  {0.3345 * scale:.6f}  HOH_pe
                H  {0.3345 * scale:.6f}  HOH_pe
                @end
                @polarizabilities
                O  9.718  0.0  0.0  9.718  0.0  9.718  HOH_pe
                H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
                H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
                @end
            """

        # one directory for all ranks: the response checkpoint is written
        # collectively with parallel HDF5, so all ranks need the same path
        shared_dir = Path(MPI.COMM_WORLD.bcast(str(tmp_path),
                                               root=mpi_master()))
        potfile = shared_dir / 'fika.pot'
        embedding = {
            'settings': {
                'embedding_method': 'fika'
            },
            'inputs': {
                'potfile': str(potfile)
            },
        }

        def write_potfile(scale):
            if MPI.COMM_WORLD.Get_rank() == mpi_master():
                potfile.write_text(potfile_text(scale))
            MPI.COMM_WORLD.barrier()

        def run(prefix):
            # the response restarts only when the SCF restarted
            scf_drv = ScfRestrictedDriver()
            scf_drv.ostream.mute()
            scf_drv.embedding = embedding
            scf_drv.checkpoint_file = str(shared_dir / f'{prefix}_scf.h5')
            scf_results = scf_drv.compute(molecule, basis)

            lrs_drv = LinearResponseSolver()
            lrs_drv.frequencies = [0.0]
            lrs_drv.embedding = embedding
            lrs_drv.checkpoint_file = str(shared_dir / f'{prefix}_rsp.h5')
            capsys.readouterr()
            results = lrs_drv.compute(molecule, basis, scf_results)
            restarted = ('Restarting from checkpoint file' in
                         capsys.readouterr().out)
            if MPI.COMM_WORLD.Get_rank() != mpi_master():
                return None, None
            return results['response_functions'][('x', 'x', 0.0)], restarted

        write_potfile(1.0)
        run('a')
        alpha_same, restarted = run('a')
        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert restarted

        # other content at the same path: the checkpoint does not match
        write_potfile(2.0)
        alpha_changed, restarted = run('a')
        alpha_fresh, _ = run('b')
        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert not restarted
            assert abs(alpha_changed - alpha_fresh) < 1.0e-6
            assert abs(alpha_changed - alpha_same) > 1.0e-4

    @pytest.mark.parametrize('potfile_storage', ['file', 'string'])
    def test_potfile_anisotropic_polarizabilities(self, tmp_path,
                                                  potfile_storage):

        from veloxchem.fikapotfilereader import FikaPotfileReader

        def potfile_text(oxygen):
            return f"""
                @environment
                units: angstrom
                xyz:
                O  3.000000  0.000000  0.000000  HOH_pe  1  O
                H  3.757000  0.000000  0.586000  HOH_pe  1  H1
                H  2.243000  0.000000  0.586000  HOH_pe  1  H2
                @end
                @charges
                O  -0.66900000  HOH_pe
                H   0.33450000  HOH_pe
                H   0.33450000  HOH_pe
                @end
                @polarizabilities
                O  {oxygen}  HOH_pe
                H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
                H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
                @end
            """

        def source(text):
            if potfile_storage == 'file':
                path = tmp_path / 'fika_anisotropic.pot'
                if MPI.COMM_WORLD.Get_rank() == mpi_master():
                    path.write_text(text)
                MPI.COMM_WORLD.barrier()
                return str(path)
            return {'type': 'string', 'text': text}

        # Components rounded separately are accepted as isotropic.
        system = FikaPotfileReader().read(
            source(potfile_text('9.7180000  0.0  0.0  9.7180001  0.0  9.718')))
        assert system.number_of_residues(True) == 1

        molecule = Molecule.read_xyz_string("""3
            water
            O  0.000000  0.000000  0.000000
            H  0.000000  0.757000  0.586000
            H  0.000000 -0.757000  0.586000
        """)
        basis = MolecularBasis.read(molecule, 'sto-3g', ostream=None)

        for oxygen in ('9.0  0.0  0.0  9.718  0.0  10.436',
                       '9.718  0.1  0.0  9.718  0.0  9.718'):
            scf_drv = ScfRestrictedDriver()
            scf_drv.ostream.mute()
            scf_drv.embedding = {
                'settings': {
                    'embedding_method': 'fika'
                },
                'inputs': {
                    'potfile': source(potfile_text(oxygen))
                },
            }
            with pytest.raises(ValueError,
                               match='line 1: anisotropic polarizability of '
                               'O in residue HOH_pe'):
                scf_drv.compute(molecule, basis)

    def test_potfile_polarizabilities_with_atom_index(self):

        from veloxchem.fikapotfilereader import FikaPotfileReader

        def read(polarizabilities):
            text = '\n'.join([
                '@environment',
                'units: angstrom',
                'xyz:',
                'O  3.000000  0.000000  0.000000  HOH_pe  1  O',
                'H  3.757000  0.000000  0.586000  HOH_pe  1  H1',
                'H  2.243000  0.000000  0.586000  HOH_pe  1  H2',
                'O  6.000000  0.000000  0.000000  HOH_pe  2  O',
                'H  6.757000  0.000000  0.586000  HOH_pe  2  H1',
                'H  5.243000  0.000000  0.586000  HOH_pe  2  H2',
                '@end',
                '@charges',
                'O  -0.66900000  HOH_pe',
                'H   0.33450000  HOH_pe',
                'H   0.33450000  HOH_pe',
                '@end',
                '@polarizabilities',
            ] + polarizabilities + ['@end']) + '\n'
            return FikaPotfileReader().read({'type': 'string', 'text': text})

        oxygen = 'O  9.718  0.0  0.0  9.718  0.0  9.718  HOH_pe'
        hydrogen = 'H  0.5  0.0  0.0  0.5  0.0  0.5  HOH_pe'
        no_hydrogen = 'H  0.0  0.0  0.0  0.0  0.0  0.0  HOH_pe'

        # One indexed line for the oxygen gives the sites of a full list
        # with zero hydrogen polarizabilities.
        full = read([oxygen, no_hydrogen, no_hydrogen])
        indexed = read([oxygen + '  1'])
        positions, alphas, owners = fika_polarizable_sites(indexed)
        full_positions, full_alphas, full_owners = fika_polarizable_sites(full)
        assert np.array_equal(positions, full_positions)
        assert alphas == full_alphas == pytest.approx([9.718, 9.718])
        assert owners == full_owners == [0, 1]

        # Indices 1 and 3 give sites on the oxygen and the second hydrogen
        # of each water.
        positions, alphas, owners = fika_polarizable_sites(
            read([oxygen + '  1', hydrogen + '  3']))
        expected = np.array([[3.0, 0.0, 0.0], [2.243, 0.0, 0.586],
                             [6.0, 0.0, 0.0], [5.243, 0.0, 0.586]])
        assert np.allclose(positions, expected / bohr_in_angstrom())
        assert alphas == pytest.approx([9.718, 0.5, 9.718, 0.5])
        assert owners == [0, 0, 1, 1]

        errors = [
            ([oxygen], 'residue HOH_pe has 3 atoms, but 1 polarizabilities'),
            ([oxygen, no_hydrogen, no_hydrogen, no_hydrogen],
             'residue HOH_pe has 3 atoms, but 4 polarizabilities'),
            ([oxygen + '  1', hydrogen],
             'residue HOH_pe: either all or none of its polarizability '
             'lines give an atom index'),
            ([hydrogen + '  1'], 'line 1: atom 1 of residue HOH_pe is not H'),
            ([oxygen + '  4'], 'line 1: atom index 4 outside 1..3'),
            ([oxygen + '  0'], 'line 1: atom index 0 outside 1..3'),
            ([hydrogen + '  3', oxygen + '  1'],
             'line 2: atom indices of residue HOH_pe must increase'),
            ([oxygen + '  one'], "line 1: invalid atom index 'one'"),
        ]
        for polarizabilities, message in errors:
            with pytest.raises(ValueError, match=message):
                read(polarizabilities)

    @pytest.mark.parametrize('ri', [False, True])
    @pytest.mark.parametrize('potfile_storage', ['file', 'string'])
    def test_scf_and_linear_response_from_potfile(self, tmp_path, ri,
                                                  potfile_storage):

        potfile = tmp_path / 'fika_water.pot'
        potfile.write_text("""
            @environment
            units: angstrom
            xyz:
            O  3.000000  0.000000  0.000000  HOH_pe  1  O
            H  3.757000  0.000000  0.586000  HOH_pe  1  H1
            H  2.243000  0.000000  0.586000  HOH_pe  1  H2
            @end
            @charges
            O  -0.66900000  HOH_pe
            H   0.33450000  HOH_pe
            H   0.33450000  HOH_pe
            @end
            @polarizabilities
            O  9.718  0.0  0.0  9.718  0.0  9.718  HOH_pe
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
            H  0.0    0.0  0.0  0.0    0.0  0.0    HOH_pe
            @end
        """)

        molecule = Molecule.read_xyz_string("""3
            water
            O  0.000000  0.000000  0.000000
            H  0.000000  0.757000  0.586000
            H  0.000000 -0.757000  0.586000
        """)
        basis = MolecularBasis.read(molecule, 'def2-svp', ostream=None)

        scf_drv = ScfRestrictedDriver()
        scf_drv.ri = ri
        scf_drv.ostream.mute()
        scf_drv.conv_thresh = 1.0e-8
        if potfile_storage == 'file':
            scf_drv.potfile = str(potfile)
        else:
            scf_drv.embedding = {
                'settings': {
                    'embedding_method': 'fika'
                },
                'inputs': {
                    'potfile': {
                        'type': 'string',
                        'text': potfile.read_text(),
                    },
                },
            }
        scf_results = scf_drv.compute(molecule, basis)

        if scf_drv.rank == mpi_master():
            if ri:
                assert scf_results['ri_jk'] or scf_results['ri_coulomb']
                assert not scf_results['ri_fallback']

        # The response does not receive an embedding: it inherits the SCF
        # potfile and builds the default fika embedding from it.
        lrs_drv = LinearResponseSolver()
        lrs_drv.ostream.mute()
        lrs_drv.a_operator = 'electric dipole'
        lrs_drv.b_operator = 'electric dipole'
        lrs_drv.frequencies = (0.0,)
        lrs_drv.conv_thresh = 1.0e-8
        lrs_results = lrs_drv.compute(molecule, basis, scf_results)

        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert scf_results['scf_energy'] == pytest.approx(
                {False: -75.9588041254, True: -75.9587477569}[ri],
                abs=1.0e-8)
            assert scf_results['E_emb'] == pytest.approx(
                {False: 0.0021369030, True: 0.0021374109}[ri],
                abs=1.0e-8)
            assert scf_results['embedding_method'] == 'fika'
            expected_potfile = (str(potfile)
                                if potfile_storage == 'file' else None)
            assert scf_results['potfile'] == expected_potfile

            assert lrs_drv._pe
            assert lrs_drv.embedding['settings'] == {
                'embedding_method': 'fika'
            }
            if potfile_storage == 'file':
                assert lrs_drv.embedding['inputs']['potfile'] == str(potfile)
            else:
                assert lrs_drv.embedding['inputs']['potfile'] == {
                    'type': 'string',
                    'text': potfile.read_text(),
                }
            assert lrs_drv._embedding_drv.switching is not None

            ref_response = {
                False: np.array([
                    [-3.0013483959, 0.0, -0.0056242824],
                    [0.0, -6.8387290055, 0.0],
                    [-0.0056242824, 0.0, -5.0077482764],
                ]),
                True: np.array([
                    [-3.0008403794, 0.0, -0.0056262815],
                    [0.0, -6.8384659214, 0.0],
                    [-0.0056262815, 0.0, -5.0076506281],
                ]),
            }[ri]
            got_response = np.array([[
                lrs_results['response_functions'][(a, b, 0.0)]
                for b in 'xyz'
            ] for a in 'xyz'])

            assert np.max(np.abs(got_response - ref_response)) < 1.0e-8

    @pytest.mark.parametrize('ri', [False, True])
    def test_damping_and_objects(self, tmp_path, ri):

        pdb_file = write_droplet(tmp_path)
        reader = FikaPdbReader()
        residues = reader.read(pdb_file)
        molecule = reader.get_solute(residues)
        basis = MolecularBasis.read(molecule, 'sto-3g', ostream=None)

        # No damping is the default.
        undamped = fika_embedding(pdb_file)
        del undamped['settings']['damping']
        _, undamped_results = run_scf(molecule, basis, undamped, ri=ri)
        thole = fika_embedding(pdb_file)
        thole['settings']['damping'] = 'thole'
        _, thole_results = run_scf(molecule, basis, thole, ri=ri)

        # The same classical system given as an object.
        system, _ = reader.get_classical_system(residues, {'HOH': 'ahlstrom'})
        objects = {
            'settings': {
                'embedding_method': 'FIKA',
                'switching': None,
            },
            'inputs': {
                'objects': {
                    'classical_system': system
                }
            },
        }
        _, object_results = run_scf(molecule, basis, objects, ri=ri)

        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert abs(thole_results['scf_energy'] -
                       undamped_results['scf_energy']) > 1.0e-6
            assert object_results['scf_energy'] == pytest.approx(
                undamped_results['scf_energy'], abs=1.0e-9)

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='input errors abort MPI runs')
    @pytest.mark.parametrize('ri', [False, True])
    def test_errors(self, tmp_path, ri):

        pdb_file = write_droplet(tmp_path)
        reader = FikaPdbReader()
        residues = reader.read(pdb_file)
        molecule = reader.get_solute(residues)
        basis = MolecularBasis.read(molecule, 'sto-3g', ostream=None)

        def fails(embedding, message, molecule=molecule, basis=basis):
            with pytest.raises(VeloxChemError, match=message):
                run_scf(molecule, basis, embedding, ri=ri)

        # The molecule must be the solute of the PDB file.
        moved = molecule.get_coordinates_in_bohr()
        moved[0, 0] += 0.1
        other = Molecule([int(z) for z in molecule.get_element_ids()], moved,
                         'bohr')
        fails(fika_embedding(pdb_file), 'not the solute of the PDB file',
              molecule=other,
              basis=MolecularBasis.read(other, 'sto-3g', ostream=None))

        embedding = fika_embedding(pdb_file)
        embedding['settings']['damping'] = 'exponential'
        fails(embedding, "damping must be 'thole' or None")

        embedding = fika_embedding(pdb_file)
        embedding['settings']['solver'] = 'jidiis'
        fails(embedding, 'unknown settings')

        embedding = fika_embedding(pdb_file)
        del embedding['inputs']['solvent']
        fails(embedding, "inputs need 'solvent'")

        embedding = fika_embedding(pdb_file)
        embedding['inputs']['objects'] = {}
        fails(embedding, "either 'pdb_file', 'potfile' or 'objects'")

        # Gradients are not available yet.
        from veloxchem.scfgradientdriver import ScfGradientDriver
        scf_drv, scf_results = run_scf(molecule,
                                       basis,
                                       fika_embedding(pdb_file),
                                       ri=ri)
        grad_drv = ScfGradientDriver(scf_drv)
        grad_drv.ostream.mute()
        with pytest.raises(VeloxChemError,
                           match='gradients with the fika embedding'):
            grad_drv.compute(molecule, basis, scf_results)

    @pytest.mark.parametrize('ri', [False, True])
    def test_response_on_fika_reference(self, tmp_path, ri):

        pdb_file = write_droplet(tmp_path)
        reader = FikaPdbReader()
        molecule = reader.get_solute(reader.read(pdb_file))
        basis = MolecularBasis.read(molecule, 'sto-3g', ostream=None)

        _, fika_results = run_scf(molecule,
                                  basis,
                                  fika_embedding(pdb_file),
                                  ri=ri)
        _, gas_results = run_scf(molecule, basis, None, ri=ri)
        # the SCF results are filled on the master rank only
        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            assert fika_results['embedding_method'] == 'fika'
            assert 'embedding_method' not in gas_results

        # Linear response on a fika reference needs the fika embedding; a
        # reused driver accepts a gas-phase reference afterwards.
        lrs_drv = LinearResponseSolver()
        lrs_drv.ostream.mute()
        lrs_drv.frequencies = [0.0]
        lrs_drv.embedding = fika_embedding(pdb_file)
        lrs_drv.compute(molecule, basis, fika_results)
        lrs_drv.embedding = None
        lrs_drv.compute(molecule, basis, gas_results)

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    @pytest.mark.parametrize('ri', [False, True])
    def test_response_on_fika_reference_errors(self, tmp_path, ri):

        pdb_file = write_droplet(tmp_path)
        reader = FikaPdbReader()
        molecule = reader.get_solute(reader.read(pdb_file))
        basis = MolecularBasis.read(molecule, 'sto-3g', ostream=None)

        _, fika_results = run_scf(molecule,
                                  basis,
                                  fika_embedding(pdb_file),
                                  ri=ri)
        _, gas_results = run_scf(molecule, basis, None, ri=ri)

        # Linear response on a fika reference needs the fika embedding; a
        # reused driver accepts a gas-phase reference afterwards.
        lrs_drv = LinearResponseSolver()
        lrs_drv.ostream.mute()
        lrs_drv.frequencies = [0.0]
        with pytest.raises(VeloxChemError,
                           match='SCF reference used the fika embedding'):
            lrs_drv.compute(molecule, basis, fika_results)
        lrs_drv.compute(molecule, basis, gas_results)

        # Nonlinear response rejects the fika embedding, whether it comes
        # from the SCF reference or is set on the driver.
        from veloxchem.quadraticresponsedriver import QuadraticResponseDriver
        from veloxchem.cubicresponsedriver import CubicResponseDriver

        def nonlinear_driver(driver_type):
            driver = driver_type()
            driver.ostream.mute()
            for label in 'abcd':
                if hasattr(driver, f'{label}_component'):
                    setattr(driver, f'{label}_component', 'z')
            return driver

        for driver_type in (QuadraticResponseDriver, CubicResponseDriver):
            driver = nonlinear_driver(driver_type)
            with pytest.raises(VeloxChemError,
                               match='fika embedding is not supported'):
                driver.compute(molecule, basis, fika_results)

        driver = nonlinear_driver(QuadraticResponseDriver)
        driver.embedding = fika_embedding(pdb_file)
        with pytest.raises(VeloxChemError,
                           match='fika embedding is not supported'):
            driver.compute(molecule, basis, gas_results)
