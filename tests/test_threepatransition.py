from mpi4py import MPI
from pathlib import Path
import h5py
import numpy as np
import pytest

from veloxchem.veloxchemlib import (mpi_master, hartree_in_ev,
                                    hartree_in_inverse_nm,
                                    fine_structure_constant)
from veloxchem.molecule import Molecule
from veloxchem.molecularbasis import MolecularBasis
from veloxchem.outputstream import OutputStream
from veloxchem.scfrestdriver import ScfRestrictedDriver
from veloxchem.resultsio import read_results
from veloxchem.threepatransitiondriver import ThreePATransitionDriver


@pytest.mark.solvers
class TestThreePATransition:

    @staticmethod
    def run_scf(xcfun_label):

        molecule_string = """
            O  0.0           0.0  0.0
            H   .7586020000  0.0  -.5042840000
            H   .7586020000  0.0   .5042840000
        """
        basis_set_label = 'def2-svpd'
        scf_conv_thresh = 1.0e-8

        molecule = Molecule.read_molecule_string(molecule_string)
        basis = MolecularBasis.read(molecule, basis_set_label, ostream=None)

        scf_drv = ScfRestrictedDriver()
        scf_drv.xcfun = xcfun_label
        scf_drv.conv_thresh = scf_conv_thresh
        scf_drv.ostream.mute()
        scf_results = scf_drv.compute(molecule, basis)

        return scf_results, molecule, basis

    def run_scf_restart(self, xcfun_label, filename):

        scf_results, molecule, basis = self.run_scf(xcfun_label)

        scf_drv = ScfRestrictedDriver()
        scf_drv.xcfun = xcfun_label
        scf_drv.conv_thresh = 1.0e-8
        scf_drv.filename = filename
        scf_drv.ostream.mute()
        scf_drv.compute(molecule, basis)
        scf_drv.restart = True
        restarted_results = scf_drv.compute(molecule, basis)

        assert scf_drv.restart

        return restarted_results, molecule, basis

    @classmethod
    def compute_threepatransition(cls, xcfun_label):

        scf_results, molecule, ao_basis = cls.run_scf(xcfun_label)

        threepa_drv = ThreePATransitionDriver()
        threepa_drv.xcfun = xcfun_label
        threepa_drv.nstates = 2
        threepa_drv.conv_thresh = 1.0e-7
        threepa_drv.ostream.mute()

        return threepa_drv.compute(molecule, ao_basis, scf_results)

    @pytest.fixture(scope='class')
    @classmethod
    def threepa_results(cls):

        return cls.compute_threepatransition('hf')

    def get_synthetic_results(self):

        photon_energies = [0.123456789012345, 0.178901234567890]
        return {
            'photon_energies': np.array(photon_energies),
            '3pa_strengths': {
                'linear': np.array([1.0, 2.0]),
                'circular': np.array([10.0, 20.0]),
            },
        }

    def test_get_spectrum(self, threepa_results):

        if MPI.COMM_WORLD.Get_rank() != mpi_master():
            return

        results = threepa_results
        energies = np.asarray(results['photon_energies'])
        assert len(energies) == 2
        assert np.all(np.isfinite(energies))
        assert np.all(energies > 0.0)
        x_data_au = np.linspace(0.9 * energies.min(),
                                1.1 * energies.max(), 5).tolist()
        x_data_ev = [x * hartree_in_ev() for x in x_data_au]
        x_data_nm = [1.0 / (hartree_in_inverse_nm() * x) for x in x_data_au]

        spectrum_au = ThreePATransitionDriver.get_spectrum(
            results, x_data_au, 'au', 0.01, 'au')
        spectrum_ev = ThreePATransitionDriver.get_spectrum(
            results, x_data_ev, 'ev', 0.01 * hartree_in_ev(), 'ev')
        spectrum_nm = ThreePATransitionDriver.get_spectrum(
            results, x_data_nm, 'nm', 0.01, 'au')

        assert spectrum_au['x_label'] == 'Photon energy [a.u.]'
        assert spectrum_ev['x_label'] == 'Photon energy [eV]'
        assert spectrum_nm['x_label'] == 'Wavelength [nm]'
        assert spectrum_au['y_label'] == (
            r'3PA cross-section [$10^{-80}$ cm$^6$ s$^2$ photon$^{-2}$]')

        assert spectrum_au['x_data'] == pytest.approx(x_data_au)
        assert spectrum_ev['x_data'] == pytest.approx(x_data_ev)
        assert spectrum_nm['x_data'] == pytest.approx(x_data_nm)
        assert spectrum_au['y_data'] == pytest.approx(
            spectrum_ev['y_data'], rel=1.0e-12, abs=0.0)
        assert spectrum_au['y_data'] == pytest.approx(
            spectrum_nm['y_data'], rel=1.0e-12, abs=0.0)
        assert all(value > 0.0 for value in spectrum_au['y_data'])

    def test_get_spectrum_resonance(self):

        energy = 0.123456789012345
        strength = 2.5e6
        gamma = 0.004
        results = {
            'photon_energies': np.array([energy]),
            '3pa_strengths': {'linear': np.array([strength])},
        }

        spectrum = ThreePATransitionDriver.get_spectrum(
            results, [0.0, energy], 'au', gamma, 'au')

        # a0**6 * t0**2 in cm**6 s**2, calculated from NIST CODATA 2018 constants.
        atomic_cross_section = 1.28480435108e-83
        sigma_au = ((4.0 * np.pi**3 / 3.0)
                    * fine_structure_constant()**3
                    * energy**3 * strength / gamma)
        expected = sigma_au * atomic_cross_section / 1.0e-80

        assert spectrum['y_data'][0] == 0.0
        assert spectrum['y_data'][1] == pytest.approx(
            expected, rel=1.0e-10, abs=0.0)

    def test_get_spectrum_linewidth(self):

        energy = 0.123456789012345
        gamma = 0.004
        results = {
            'photon_energies': np.array([energy]),
            '3pa_strengths': {'linear': np.array([1.0])},
        }
        x_data = np.array([energy - gamma / 3.0, energy,
                           energy + gamma / 3.0])
        spectrum = ThreePATransitionDriver.get_spectrum(
            results, x_data, 'au', gamma, 'au')

        # Check the Lorentzian width after removing the omega**3 factor.
        profile = np.array(spectrum['y_data']) / x_data**3
        assert profile / profile[1] == pytest.approx(
            [0.5, 1.0, 0.5], rel=1.0e-12, abs=0.0)

    def test_get_spectrum_polarization(self):

        results = self.get_synthetic_results()
        x_data = [0.12, 0.15, 0.18]
        spectrum_linear = ThreePATransitionDriver.get_spectrum(
            results, x_data, 'au', 0.01, 'au', polarization='linear')
        spectrum_circular = ThreePATransitionDriver.get_spectrum(
            results, x_data, 'au', 0.01, 'au', polarization='circular')

        assert spectrum_circular['y_data'] == pytest.approx(
            [10.0 * value for value in spectrum_linear['y_data']],
            rel=1.0e-12, abs=0.0)

    def test_get_spectrum_additivity(self):

        results = self.get_synthetic_results()
        x_data = [0.12, 0.15, 0.18]
        spectrum = ThreePATransitionDriver.get_spectrum(
            results, x_data, 'au', 0.01, 'au')
        expected = np.zeros(len(x_data))
        for idx, energy in enumerate(results['photon_energies']):
            single_state = {
                'photon_energies': np.array([energy]),
                '3pa_strengths': {
                    'linear': results['3pa_strengths']['linear'][idx:idx + 1],
                },
            }
            contribution = ThreePATransitionDriver.get_spectrum(
                single_state, x_data, 'au', 0.01, 'au')
            expected += contribution['y_data']

        assert spectrum['y_data'] == pytest.approx(
            expected, rel=1.0e-12, abs=0.0)

    @pytest.mark.parametrize('section', ['all', 'summary'])
    @pytest.mark.parametrize('max_states', [1, None])
    def test_print_results(self, threepa_results, tmp_path, section,
                           max_states):

        if MPI.COMM_WORLD.Get_rank() != mpi_master():
            return

        outfile = tmp_path / 'threepatransition_print.out'
        threepa_drv = ThreePATransitionDriver(MPI.COMM_WORLD,
                                              OutputStream(outfile))
        threepa_drv.print_results(threepa_results, section=section,
                                  max_states=max_states)
        threepa_drv.ostream.flush()

        printed = outfile.read_text()
        assert '3PA Transition Summary' in printed
        assert '3PA Str. (Linear)' in printed
        assert '3PA Str. (Circular)' in printed
        assert 'OPA Osc. Str.' in printed
        if section == 'all':
            assert 'Components of 3PA Transition Moments' in printed
        elif section == 'summary':
            assert 'Components of 3PA Transition Moments' not in printed
        if max_states == 1:
            assert 'additional state(s) omitted' in printed
        elif max_states is None:
            assert 'additional state(s) omitted' not in printed

    @pytest.mark.parametrize('x_unit', ['au', 'ev', 'nm'])
    @pytest.mark.parametrize('polarization', ['linear', 'circular'])
    @pytest.mark.parametrize('show_sticks', [True, False])
    def test_plot_spectrum(self, threepa_results, x_unit, polarization,
                           show_sticks):

        pytest.importorskip('matplotlib')
        import matplotlib.pyplot as plt

        if MPI.COMM_WORLD.Get_rank() != mpi_master():
            return

        results = threepa_results
        driver = ThreePATransitionDriver()
        driver.ostream.mute()
        fig, ax = plt.subplots()

        try:
            returned_ax = driver.plot_spectrum(
                results, x_unit=x_unit, broadening_value=0.124,
                broadening_unit='ev', polarization=polarization,
                ax=ax, show_sticks=show_sticks)

            assert returned_ax is ax
            assert len(ax.lines) == 1
            x_data = np.asarray(ax.lines[0].get_xdata())
            assert np.all(np.isfinite(x_data))
            assert np.all(np.diff(x_data) > 0.0)

            expected = ThreePATransitionDriver.get_spectrum(
                results, x_data, x_unit, 0.124, 'ev', polarization)
            assert ax.get_xlabel() == expected['x_label']
            assert ax.get_ylabel() == expected['y_label']
            assert ax.lines[0].get_ydata() == pytest.approx(
                expected['y_data'], rel=1.0e-12, abs=0.0)

            assert len(fig.axes) == (2 if show_sticks else 1)
            if show_sticks:
                stick_ax = fig.axes[1]
                assert stick_ax.get_ylabel() == (
                    f'3PA strengths ({polarization}) [a.u.]')
                energies = np.asarray(results['photon_energies'])
                if x_unit == 'ev':
                    positions = energies * hartree_in_ev()
                elif x_unit == 'nm':
                    positions = 1.0 / (hartree_in_inverse_nm() * energies)
                else:
                    positions = energies

                strengths = [results['3pa_strengths'][polarization][idx]
                             for idx in range(len(energies))]
                assert [bar.get_height() for bar in stick_ax.patches] == (
                    pytest.approx(strengths))
                assert [bar.get_x() + bar.get_width() / 2.0
                        for bar in stick_ax.patches] == pytest.approx(positions)
                assert np.all(positions >= x_data.min())
                assert np.all(positions <= x_data.max())
        finally:
            plt.close(fig)

    def test_plot_spectrum_without_ax_returns_none(self, threepa_results):

        pytest.importorskip('matplotlib')
        import matplotlib.pyplot as plt

        if MPI.COMM_WORLD.Get_rank() != mpi_master():
            return

        driver = ThreePATransitionDriver()
        driver.ostream.mute()
        try:
            assert driver.plot_spectrum(threepa_results) is None
        finally:
            plt.close('all')

    @pytest.mark.parametrize('x_unit', ['au', 'ev', 'nm'])
    def test_plot_spectrum_default_grid(self, x_unit):

        pytest.importorskip('matplotlib')
        import matplotlib.pyplot as plt

        if MPI.COMM_WORLD.Get_rank() != mpi_master():
            return

        threepa_results = {
            'photon_energies': np.array([0.15]),
            '3pa_strengths': {
                'linear': np.array([1.0]),
                'circular': np.array([1.5]),
            },
        }

        driver = ThreePATransitionDriver()
        driver.ostream.mute()
        fig, ax = plt.subplots()
        try:
            driver.plot_spectrum(threepa_results, x_unit=x_unit, ax=ax)

            x_data = np.asarray(ax.lines[0].get_xdata())
            y_data = np.asarray(ax.lines[0].get_ydata())
            assert np.all(np.diff(x_data) > 0.0)

            # The default grid extends 10 photon-energy HWHM to each side of
            # the line, where a Lorentzian is 1/101 of its peak.
            assert y_data[0] < 0.02 * np.max(y_data)
            assert y_data[-1] < 0.02 * np.max(y_data)
        finally:
            plt.close(fig)

    @staticmethod
    def get_synthetic_hdf5_results(nstates):

        transition_moments = np.zeros((nstates, 3, 3, 3))
        for idx in range(nstates):
            for i in range(3):
                for j in range(3):
                    for k in range(3):
                        transition_moments[idx, i, j, k] = (
                            0.1 * (idx + 1) + 0.01 * i + 0.001 * j +
                            0.0001 * k)

        return {
            'photon_energies': np.array([0.1104614, 0.1412737][:nstates]),
            'transition_moments': transition_moments,
            '3pa_strengths': {
                'linear': np.array([1.5, 3.0][:nstates]),
                'circular': np.array([2.5, 5.0][:nstates]),
            },
            'ground_state_dipole_moments': np.array([0.0, 0.0, 0.78]),
            'oscillator_strengths': np.array([0.01, 0.02][:nstates]),
            'elec_trans_dipoles': np.array([[0.11, -0.22, 0.33],
                                            [0.44, -0.55, 0.66]][:nstates]),
            'excitation_details': [['1a -> 2a (0.90)'],
                                   ['1b -> 3b (0.80)']][:nstates],
            'rsp_type': 'threepa_transition',
        }

    @staticmethod
    def check_recovered_results(recovered, threepa_results):

        assert recovered['photon_energies'] == pytest.approx(
            threepa_results['photon_energies'])
        assert np.allclose(recovered['transition_moments'],
                           threepa_results['transition_moments'])
        for polarization in ['linear', 'circular']:
            assert np.allclose(
                recovered['3pa_strengths'][polarization],
                threepa_results['3pa_strengths'][polarization])
        assert np.allclose(recovered['ground_state_dipole_moments'],
                           threepa_results['ground_state_dipole_moments'])
        assert np.allclose(recovered['oscillator_strengths'],
                           threepa_results['oscillator_strengths'])
        assert np.allclose(recovered['elec_trans_dipoles'],
                           threepa_results['elec_trans_dipoles'])
        assert recovered['excitation_details'] == threepa_results[
            'excitation_details']
        assert recovered['rsp_type'] == threepa_results['rsp_type']

    def test_threepatransition_results_hdf5_roundtrip(self, tmp_path):

        if MPI.COMM_WORLD.Get_rank() != mpi_master():
            return

        h5file = tmp_path / 'threepatransition_results.h5'
        with h5py.File(h5file, 'w'):
            pass

        threepa_results = self.get_synthetic_hdf5_results(2)

        threepa_drv = ThreePATransitionDriver()
        threepa_drv.ostream.mute()
        threepa_drv._write_final_hdf5(str(h5file), threepa_results)

        recovered = read_results(str(h5file), 'rsp')

        self.check_recovered_results(recovered, threepa_results)

    def test_threepatransition_results_hdf5_roundtrip_without_suffix(
            self, tmp_path):

        if MPI.COMM_WORLD.Get_rank() != mpi_master():
            return

        h5stem = tmp_path / 'threepatransition_results'
        h5file = tmp_path / 'threepatransition_results.h5'
        with h5py.File(h5file, 'w'):
            pass

        threepa_results = self.get_synthetic_hdf5_results(1)

        threepa_drv = ThreePATransitionDriver()
        threepa_drv.ostream.mute()
        threepa_drv._write_final_hdf5(str(h5stem), threepa_results)

        recovered = read_results(str(h5file), 'rsp')

        self.check_recovered_results(recovered, threepa_results)

    def test_threepatransition_write_final_hdf5_without_filename_is_noop(self):

        threepa_results = self.get_synthetic_hdf5_results(1)

        threepa_drv = ThreePATransitionDriver()
        threepa_drv.ostream.mute()
        threepa_drv._write_final_hdf5(None, threepa_results)

    def test_update_settings_and_restart(self, tmp_path):

        threepa_drv = ThreePATransitionDriver()
        threepa_drv.ostream.mute()
        assert threepa_drv.comm == MPI.COMM_WORLD

        threepa_dict = {
            'nstates': 2,
            'eri_thresh': 1e-13,
            'max_iter': 199,
            'conv_thresh': 1e-5,
            'lindep_thresh': 1e-11,
            'restart': False,
            'checkpoint_file': 'mycheckpoint.h5',
            'timing': True,
            'profiling': True,
            'memory_profiling': True,
            'memory_tracing': True,
        }

        for key, val in threepa_dict.items():
            assert getattr(threepa_drv, key) != val

        threepa_drv.update_settings(threepa_dict)

        for key, val in threepa_dict.items():
            assert getattr(threepa_drv, key) == val

        filename = str(tmp_path / 'threepatrans_restart')
        filename = MPI.COMM_WORLD.bcast(filename, root=mpi_master())

        scf_results, molecule, ao_basis = self.run_scf_restart('hf', filename)

        restart_drv = ThreePATransitionDriver()
        restart_drv.ostream.mute()
        restart_drv.filename = filename
        restart_drv.nstates = 2
        restart_drv.conv_thresh = 1.0e-7
        first_results = restart_drv.compute(molecule, ao_basis, scf_results)
        assert restart_drv.checkpoint_file == f'{filename}_rsp.h5'

        restart_drv.restart = True
        restarted_results = restart_drv.compute(molecule, ao_basis, scf_results)
        assert restart_drv.restart

        fresh_drv = ThreePATransitionDriver()
        fresh_drv.ostream.mute()
        fresh_drv.filename = filename
        fresh_drv.nstates = 2
        fresh_drv.conv_thresh = 1.0e-7
        fresh_drv.restart = False
        fresh_results = fresh_drv.compute(molecule, ao_basis, scf_results)
        assert not fresh_drv.restart

        if MPI.COMM_WORLD.Get_rank() == mpi_master():
            restarted_strengths = list(restarted_results['3pa_strengths']['linear'])
            first_strengths = list(first_results['3pa_strengths']['linear'])
            fresh_strengths = list(fresh_results['3pa_strengths']['linear'])

            # For this system the strengths are of order 1e3 to 1e4 a.u.,
            # and the tolerance is relative to them.
            assert restarted_strengths == pytest.approx(fresh_strengths,
                                                        rel=1.0e-6)
            assert first_strengths == pytest.approx(fresh_strengths,
                                                    rel=1.0e-6)

            for suffix in [
                    '.h5',
                    '_rsp_3patrans_1_rpa.h5',
                    '_rsp_3patrans_1_cpp.h5',
                    '_rsp_3patrans_2.h5',
                    '_rsp_3patrans_fock_1.h5',
                    '_rsp_3patrans_fock_2.h5',
            ]:
                assert Path(f'{filename}{suffix}').is_file()
