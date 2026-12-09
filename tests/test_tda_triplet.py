from mpi4py import MPI
import h5py
import numpy as np
import pytest

from veloxchem.veloxchemlib import mpi_master
from veloxchem.veloxchemlib import XCIntegrator
from veloxchem.molecule import Molecule
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.scfrestdriver import ScfRestrictedDriver
from veloxchem.scfunrestdriver import ScfUnrestrictedDriver
from veloxchem.tdaeigensolver import TdaEigenSolver
from veloxchem.tdaeigensolverunrest import TdaUnrestrictedEigenSolver
from veloxchem.tddftorbitalresponse import TddftOrbitalResponse
from veloxchem.excitedstateanalysisdriver import ExcitedStateAnalysisDriver
from veloxchem.valetanalyzer import ValetAnalyzer
from veloxchem.outputstream import OutputStream
from veloxchem.rspabsorption import Absorption
from veloxchem.griddriver import GridDriver
from veloxchem.errorhandler import VeloxChemError


@pytest.mark.solvers
class TestTdaTriplet:

    @staticmethod
    def _bcast_path_string(comm, path_string):

        if comm.Get_rank() != mpi_master():
            path_string = None

        return comm.bcast(path_string, root=mpi_master())

    def get_water_system(self, basis_label='def2-svp'):

        xyz_string = """3
        xyz
        O   -0.1858140  -1.1749469   0.7662596
        H   -0.1285513  -0.8984365   1.6808606
        H   -0.0582782  -0.3702550   0.2638279
        """
        mol = Molecule.read_xyz_string(xyz_string)
        bas = MolecularBasis.read(mol, basis_label, ostream=None)

        return mol, bas

    def run_scf(self, mol, bas, xcfun_label, *, ri, driver=None):

        scf_drv = ScfRestrictedDriver() if driver is None else driver
        scf_drv.ostream.mute()
        scf_drv.xcfun = xcfun_label
        scf_drv.ri = ri

        return scf_drv.compute(mol, bas)

    def run_triplets(self, mol, bas, scf_results, xcfun_label, *, ri,
                     nstates=5):

        tda_drv = TdaEigenSolver()
        tda_drv.ostream.mute()
        tda_drv.xcfun = xcfun_label
        tda_drv.ri = ri
        tda_drv.nstates = nstates
        tda_drv.spin = 'triplet'

        return tda_drv, tda_drv.compute(mol, bas, scf_results)

    # Reference values: conv_thresh 1e-8 for the SCF and 1e-7 for the TDA.
    # With RI and a pure functional the triplets differ from those without
    # RI through the ground state only: a triplet has no Coulomb term.
    @pytest.mark.parametrize('xcfun_label, ri, ref_exc_enes', [
        ('hf', False,
         [0.30961783, 0.38563796, 0.38575930, 0.44677671, 0.50707907]),
        ('hf', True,
         [0.30962249, 0.38563639, 0.38575319, 0.44678297, 0.50709449]),
        ('slda', False,
         [0.25442720, 0.32516948, 0.33389701, 0.40197495, 0.47883981]),
        ('slda', True,
         [0.25441282, 0.32515921, 0.33378764, 0.40187357, 0.47885753]),
        ('pbe', False,
         [0.24608911, 0.31789021, 0.32401240, 0.39181956, 0.46948080]),
        ('pbe', True,
         [0.24607201, 0.31787963, 0.32389072, 0.39171232, 0.46949876]),
        ('b3lyp', False,
         [0.25574977, 0.32992805, 0.33347510, 0.40207793, 0.47401503]),
        ('b3lyp', True,
         [0.25575158, 0.32993142, 0.33346795, 0.40207733, 0.47402874]),
        ('cam-b3lyp', False,
         [0.25832906, 0.33380243, 0.33841483, 0.40794875, 0.47479529]),
        ('cam-b3lyp', True,
         [0.25833098, 0.33380604, 0.33840783, 0.40794826, 0.47480886]),
    ])
    def test_triplet_energies(self, xcfun_label, ri, ref_exc_enes):

        # vlxtag: RHF, CIS, triplet
        # vlxtag: RKS, TDA, triplet

        mol, bas = self.get_water_system()
        scf_results = self.run_scf(mol, bas, xcfun_label, ri=ri)

        tda_drv, results = self.run_triplets(mol,
                                             bas,
                                             scf_results,
                                             xcfun_label,
                                             ri=ri)

        if tda_drv.rank == mpi_master():
            tol = 1.0e-6 if xcfun_label == 'hf' else 1.0e-5
            assert np.max(np.abs(results['eigenvalues'] -
                                 np.array(ref_exc_enes))) < tol
            assert results['spin'] == 'triplet'
            for key in [
                    'oscillator_strengths', 'rotatory_strengths',
                    'electric_transition_dipoles',
                    'velocity_transition_dipoles',
                    'magnetic_transition_dipoles'
            ]:
                assert np.max(np.abs(results[key])) == 0.0

    @pytest.mark.parametrize('xcfun_label, ri', [('hf', False), ('pbe', False),
                                                 ('b3lyp', True),
                                                 ('cam-b3lyp', True)])
    def test_triplets_among_unrestricted_roots(self, xcfun_label, ri):

        # The unrestricted TDA of a closed-shell molecule has the singlets and
        # the Ms=0 components of the triplets among its roots.

        mol, bas = self.get_water_system()

        scf_results = self.run_scf(mol, bas, xcfun_label, ri=ri)
        tda_drv, results = self.run_triplets(mol,
                                             bas,
                                             scf_results,
                                             xcfun_label,
                                             ri=ri,
                                             nstates=4)

        uscf_drv = ScfUnrestrictedDriver()
        uscf_results = self.run_scf(mol,
                                    bas,
                                    xcfun_label,
                                    ri=ri,
                                    driver=uscf_drv)

        utda_drv = TdaUnrestrictedEigenSolver()
        utda_drv.ostream.mute()
        utda_drv.xcfun = xcfun_label
        utda_drv.ri = ri
        utda_drv.nstates = 12
        uresults = utda_drv.compute(mol, bas, uscf_results)

        if tda_drv.rank == mpi_master():
            uvals = uresults['eigenvalues']
            assert results['eigenvalues'][-1] < uvals[-1]
            for e in results['eigenvalues']:
                assert np.min(np.abs(uvals - e)) < 1.0e-6

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='the grid is distributed over the ranks')
    @pytest.mark.parametrize('xcfun_label', ['slda', 'pbe', 'b3lyp'])
    def test_triplet_xc_kernel(self, xcfun_label):

        # The closed-shell triplet kernel of a trial density D equals the
        # alpha part of the open-shell kernel of the alpha and beta densities
        # D and -D.

        mol, bas = self.get_water_system()

        scf_drv = ScfRestrictedDriver()
        scf_results = self.run_scf(mol, bas, xcfun_label, ri=False,
                                   driver=scf_drv)

        nocc = mol.number_of_alpha_occupied_orbitals(bas)
        mo = scf_results['C_alpha']
        nvir = mo.shape[1] - nocc

        rng = np.random.default_rng(1)
        dens = mo[:, :nocc] @ rng.standard_normal(
            (nocc, nvir)) @ mo[:, nocc:].T
        dens_gs = scf_results['D_alpha']
        nao = dens.shape[0]

        grid_drv = GridDriver()
        grid_drv.set_level(3)
        molgrid = grid_drv.generate(mol)

        xc_drv = XCIntegrator()

        fock_closed = [np.zeros((nao, nao))]
        xc_drv.integrate_fxc_fock(fock_closed,
                                  mol,
                                  bas,
                                  [dens],
                                  [dens_gs],
                                  molgrid,
                                  scf_drv.xcfun,
                                  spin='triplet')

        fock_open = [np.zeros((nao, nao)), np.zeros((nao, nao))]
        xc_drv.integrate_fxc_fock(fock_open, mol, bas, [dens, -dens],
                                  [dens_gs, dens_gs], molgrid, scf_drv.xcfun)

        assert np.max(np.abs(fock_closed[0])) > 1.0e-2
        assert np.max(np.abs(fock_closed[0] - fock_open[0])) < 1.0e-12

    @pytest.mark.parametrize('ri', [False, True])
    def test_restart_keeps_spin(self, tmp_path, ri):

        mol, bas = self.get_water_system()

        comm = MPI.COMM_WORLD
        filename = self._bcast_path_string(comm, str(tmp_path / 'water'))

        scf_drv = ScfRestrictedDriver()
        scf_drv.ostream.mute()
        scf_drv.filename = filename
        scf_drv.xcfun = 'b3lyp'
        scf_drv.ri = ri
        scf_drv.compute(mol, bas)
        scf_drv.restart = True
        scf_results = scf_drv.compute(mol, bas)

        def run(spin, restart):
            drv = TdaEigenSolver()
            drv.ostream.mute()
            drv.filename = filename
            drv.xcfun = 'b3lyp'
            drv.ri = ri
            drv.nstates = 3
            drv.spin = spin
            drv.restart = restart
            return drv, drv.compute(mol, bas, scf_results)

        # a singlet checkpoint is not taken by a triplet run
        drv_not_used, singlets = run('singlet', False)
        drv, triplets = run('triplet', True)
        assert drv.restart is False

        # a triplet checkpoint is taken by a triplet run
        drv, restarted = run('triplet', True)
        assert drv.restart is True

        if drv.rank == mpi_master():
            assert np.max(
                np.abs(restarted['eigenvalues'] -
                       triplets['eigenvalues'])) < 1.0e-8
            assert np.min(
                np.abs(singlets['eigenvalues'] -
                       triplets['eigenvalues'])) > 1.0e-3

        # a singlet checkpoint without settings groups, as older versions
        # wrote them, is not taken by a triplet run
        drv_not_used, singlets_not_used = run('singlet', False)
        if comm.Get_rank() == mpi_master():
            with h5py.File(f'{filename}_rsp.h5', 'a') as h5f:
                del h5f['response_settings']
                del h5f['method_settings']
        comm.barrier()

        drv, triplets_again = run('triplet', True)
        assert drv.restart is False

        if drv.rank == mpi_master():
            assert np.max(
                np.abs(triplets_again['eigenvalues'] -
                       triplets['eigenvalues'])) < 1.0e-6

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    def test_rejects_meta_gga_and_invalid_spin(self):

        mol, bas = self.get_water_system('sto-3g')

        drv = TdaEigenSolver()
        drv.ostream.mute()
        drv.xcfun = 'tpss'
        drv.spin = 'triplet'

        scf_results = self.run_scf(mol, bas, 'tpss', ri=False)

        with pytest.raises(VeloxChemError, match='meta-GGA'):
            drv.compute(mol, bas, scf_results)

        drv = TdaEigenSolver()
        drv.ostream.mute()
        drv.spin = 'quintet'

        with pytest.raises(VeloxChemError, match='singlet or triplet'):
            drv.compute(mol, bas, self.run_scf(mol, bas, 'hf', ri=False))

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='skip pytest.raises for multiple MPI processes')
    def test_rejects_triplet_where_not_implemented(self, monkeypatch):

        mol, bas = self.get_water_system('sto-3g')
        scf_results = self.run_scf(mol, bas, 'hf', ri=False)

        tda_drv, results = self.run_triplets(mol,
                                             bas,
                                             scf_results,
                                             'hf',
                                             ri=False,
                                             nstates=3)

        orbrsp_drv = TddftOrbitalResponse()
        orbrsp_drv.ostream.mute()
        with pytest.raises(VeloxChemError, match='triplet'):
            orbrsp_drv.compute(mol, bas, scf_results, results)

        esa_drv = ExcitedStateAnalysisDriver(OutputStream(None))
        with pytest.raises(VeloxChemError, match='triplet'):
            esa_drv.compute_density_matrices(mol, bas, scf_results, results,
                                             1)

        valet = ValetAnalyzer()
        valet.initialize(mol, bas)
        with pytest.raises(VeloxChemError, match='triplet'):
            valet.compute_detach_attach_densities(scf_results, results, 1)

        plt = pytest.importorskip('matplotlib.pyplot')
        monkeypatch.setattr(plt, 'show', lambda: None)
        try:
            with pytest.raises(VeloxChemError, match='singlet'):
                tda_drv.plot_uv_vis(results)
        finally:
            plt.close('all')

        # only the TDA eigensolver takes the spin keyword
        rsp_prop = Absorption({'spin': 'triplet', 'tamm_dancoff': 'no'})
        with pytest.raises(VeloxChemError, match='Tamm-Dancoff'):
            rsp_prop.init_driver()
