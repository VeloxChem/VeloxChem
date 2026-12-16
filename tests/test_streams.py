from mpi4py import MPI
from pathlib import Path
import io
import os
import sys
import types
import pytest

from veloxchem.veloxchemlib import mpi_master
from veloxchem.errorhandler import VeloxChemError
from veloxchem.outputstream import OutputStream, format_float


class TestStreams:

    def run_ostream_test(self, ostream, state):

        ostream.print_line('')
        ostream.print_title('')
        ostream.print_separator()
        ostream.print_blank()
        assert ostream.get_state() is state

    def test_file(self):

        here = Path(__file__).parent
        outfile = here / 'data' / 'dummy.out'

        ostream = OutputStream(str(outfile))
        self.run_ostream_test(ostream, True)

        ostream.close()
        assert not ostream.get_state()

    def test_path(self):

        here = Path(__file__).parent
        outfile = here / 'data' / 'dummy.out'

        ostream = OutputStream(outfile)
        self.run_ostream_test(ostream, True)

        ostream.close()
        assert not ostream.get_state()

    def test_file_uses_utf8(self, tmp_path, monkeypatch):

        outfile = tmp_path / 'unicode.out'
        builtin_open = open
        output_encoding = None

        def tracking_open(*args, **kwargs):
            nonlocal output_encoding
            output_encoding = kwargs.get('encoding')
            return builtin_open(*args, **kwargs)

        monkeypatch.setattr('builtins.open', tracking_open)

        ostream = OutputStream(outfile)
        assert output_encoding == 'utf-8'

        reference = 'SoftwareX 7, 1–5 (2018)'
        ostream.print_line(reference)
        ostream.close()

        assert outfile.read_text(encoding='utf-8').rstrip() == reference

    def test_stdout(self):

        ostream = OutputStream(sys.stdout)
        assert ostream.get_state()

    def test_stdout_with_unencodable_character(self, monkeypatch):

        raw = io.BytesIO()
        ascii_stdout = io.TextIOWrapper(raw, encoding='ascii')
        monkeypatch.setattr(sys, 'stdout', ascii_stdout)

        ostream = OutputStream(sys.stdout)
        ostream.print_line('SoftwareX 7, 1–5 (2018)')
        ostream.flush()

        assert b'SoftwareX 7, 1?5 (2018)' in raw.getvalue()

    def test_default(self):

        ostream = OutputStream()
        assert ostream.get_state()

    def test_none(self):

        ostream = OutputStream(None)
        self.run_ostream_test(ostream, False)

    def test_mpi(self):

        comm = MPI.COMM_WORLD
        ostream = OutputStream.create_mpi_ostream(comm)

        if comm.Get_rank() == mpi_master():
            assert ostream.get_state()
        else:
            assert not ostream.get_state()

        ostream.close()

    @staticmethod
    def get_blas_threads_text(tmp_path, monkeypatch, n_omp, blas_pools,
                              main_cpus):
        """
        Returns what print_blas_threads_info writes with n_omp OpenMP
        threads, a fake threadpoolctl which lists blas_pools (None for
        threadpoolctl not installed) and a main thread which may run on
        main_cpus logical cores.
        """

        monkeypatch.setattr('veloxchem.outputstream.get_number_of_threads',
                            lambda: n_omp)
        monkeypatch.setattr('os.sched_getaffinity',
                            lambda pid: set(range(main_cpus)),
                            raising=False)

        if blas_pools is None:
            # NOTE: None in sys.modules makes the import raise ImportError.
            monkeypatch.setitem(sys.modules, 'threadpoolctl', None)
        else:
            fake = types.ModuleType('threadpoolctl')
            fake.threadpool_info = lambda: list(blas_pools)
            monkeypatch.setitem(sys.modules, 'threadpoolctl', fake)

        outfile = tmp_path / 'blas.out'
        ostream = OutputStream(outfile)
        ostream.print_blas_threads_info()
        ostream.close()

        return outfile.read_text(encoding='utf-8')

    @staticmethod
    def get_blas_pool(num_threads, threading_layer):

        return {
            'user_api': 'blas',
            'internal_api': 'openblas',
            'num_threads': num_threads,
            'filepath': '/lib/libopenblas.so',
            'version': '0.3.27',
            'threading_layer': threading_layer,
        }

    def test_blas_threads_fewer_than_openmp(self, tmp_path, monkeypatch):

        text = self.get_blas_threads_text(
            tmp_path, monkeypatch, 16, [self.get_blas_pool(2, 'pthreads')], 2)

        assert ('BLAS library libopenblas.so: openblas 0.3.27, pthreads, 2 ' +
                'threads.') in text
        assert '* Warning *' in text
        assert 'fewer threads than the 16 OpenMP threads' in text
        assert 'libopenblas.so (2)' in text
        if hasattr(os, 'sched_getaffinity'):
            assert 'The main thread may run on 2 logical cores' in text

    def test_blas_threads_not_threaded(self, tmp_path, monkeypatch):

        text = self.get_blas_threads_text(
            tmp_path, monkeypatch, 16, [self.get_blas_pool(1, 'disabled')],
            32)

        assert 'libopenblas.so (1)' in text
        # NOTE: the main thread may run on more logical cores than OpenMP
        # threads, so the sentence on the binding of the main thread is left
        # out.
        assert 'The main thread may run on' not in text

    def test_blas_threads_as_openmp(self, tmp_path, monkeypatch):

        # NOTE: an OpenMP BLAS reports the OpenMP threads even where the main
        # thread is bound to one core.
        text = self.get_blas_threads_text(
            tmp_path, monkeypatch, 16, [self.get_blas_pool(16, 'openmp')], 2)

        assert 'openblas 0.3.27, openmp, 16 threads.' in text
        assert '* Warning *' not in text
        assert 'logical cores' not in text

    def test_blas_threads_without_threadpoolctl(self, tmp_path, monkeypatch):

        text = self.get_blas_threads_text(tmp_path, monkeypatch, 16, None, 2)

        assert text.strip() == ''


class TestFormatFloat:

    def test_format_float(self):

        # (width, decimals, value, expected), grouped by the column formats of
        # the callers. Each group lists a number and its negative for
        #   - a value below 1,
        #   - the most integer digits that keep all decimals,
        #   - one more integer digit: one decimal fewer,
        #   - the most integer digits that keep one decimal,
        #   - one more integer digit: scientific notation,
        #   - a three-digit exponent.
        # With width >= 18, 15 significant digits plus the blank, the sign and
        # the decimal point always fit, so the decimals are reduced only by
        # the 15-digit limit and scientific notation starts at 15 integer
        # digits. With width 11 and 12 the decimals are reduced when the
        # number fills the column.
        cases = [
            # (11, 4)
            (11, 4, 0.5, '     0.5000'),
            (11, 4, -0.5, '    -0.5000'),
            (11, 4, 1234.5678, '  1234.5678'),
            (11, 4, -1234.5678, ' -1234.5678'),
            (11, 4, 12345.6789, '  12345.679'),
            (11, 4, -12345.6789, ' -12345.679'),
            (11, 4, 1234567.8, '  1234567.8'),
            (11, 4, -1234567.8, ' -1234567.8'),
            (11, 4, 12345678.9, '  1.235e+07'),
            (11, 4, -12345678.9, ' -1.235e+07'),
            (11, 4, 1.0e100, '  1.00e+100'),
            (11, 4, -1.0e100, ' -1.00e+100'),

            # (12, 4)
            (12, 4, 0.5, '      0.5000'),
            (12, 4, -0.5, '     -0.5000'),
            (12, 4, 12345.6789, '  12345.6789'),
            (12, 4, -12345.6789, ' -12345.6789'),
            (12, 4, 123456.789, '  123456.789'),
            (12, 4, -123456.789, ' -123456.789'),
            (12, 4, 12345678.9, '  12345678.9'),
            (12, 4, -12345678.9, ' -12345678.9'),
            (12, 4, 123456789.0, '  1.2346e+08'),
            (12, 4, -123456789.0, ' -1.2346e+08'),
            (12, 4, 1.0e100, '  1.000e+100'),
            (12, 4, -1.0e100, ' -1.000e+100'),

            # (19, 8)
            (19, 8, 0.5, '         0.50000000'),
            (19, 8, -0.5, '        -0.50000000'),
            (19, 8, 1234567.12345678, '   1234567.12345678'),
            (19, 8, -1234567.12345678, '  -1234567.12345678'),
            (19, 8, 12345678.12345678, '   12345678.1234568'),
            (19, 8, -12345678.12345678, '  -12345678.1234568'),
            (19, 8, 12345678901234.5, '   12345678901234.5'),
            (19, 8, -12345678901234.5, '  -12345678901234.5'),
            (19, 8, 123456789012345.6, '     1.23456789e+14'),
            (19, 8, -123456789012345.6, '    -1.23456789e+14'),
            (19, 8, 1.0e100, '    1.00000000e+100'),
            (19, 8, -1.0e100, '   -1.00000000e+100'),

            # (20, 8)
            (20, 8, 0.5, '          0.50000000'),
            (20, 8, -0.5, '         -0.50000000'),
            (20, 8, 1234567.12345678, '    1234567.12345678'),
            (20, 8, -1234567.12345678, '   -1234567.12345678'),
            (20, 8, 12345678.12345678, '    12345678.1234568'),
            (20, 8, -12345678.12345678, '   -12345678.1234568'),
            (20, 8, 12345678901234.5, '    12345678901234.5'),
            (20, 8, -12345678901234.5, '   -12345678901234.5'),
            (20, 8, 123456789012345.6, '      1.23456789e+14'),
            (20, 8, -123456789012345.6, '     -1.23456789e+14'),
            (20, 8, 1.0e100, '     1.00000000e+100'),
            (20, 8, -1.0e100, '    -1.00000000e+100'),

            # (21, 8)
            (21, 8, 0.5, '           0.50000000'),
            (21, 8, -0.5, '          -0.50000000'),
            (21, 8, 1234567.12345678, '     1234567.12345678'),
            (21, 8, -1234567.12345678, '    -1234567.12345678'),
            (21, 8, 12345678.12345678, '     12345678.1234568'),
            (21, 8, -12345678.12345678, '    -12345678.1234568'),
            (21, 8, 12345678901234.5, '     12345678901234.5'),
            (21, 8, -12345678901234.5, '    -12345678901234.5'),
            (21, 8, 123456789012345.6, '       1.23456789e+14'),
            (21, 8, -123456789012345.6, '      -1.23456789e+14'),
            (21, 8, 1.0e100, '      1.00000000e+100'),
            (21, 8, -1.0e100, '     -1.00000000e+100'),

            # (23, 6)
            (23, 6, 0.5, '               0.500000'),
            (23, 6, -0.5, '              -0.500000'),
            (23, 6, 123456789.123456, '       123456789.123456'),
            (23, 6, -123456789.123456, '      -123456789.123456'),
            (23, 6, 1234567890.123456, '       1234567890.12346'),
            (23, 6, -1234567890.123456, '      -1234567890.12346'),
            (23, 6, 12345678901234.5, '       12345678901234.5'),
            (23, 6, -12345678901234.5, '      -12345678901234.5'),
            (23, 6, 123456789012345.6, '           1.234568e+14'),
            (23, 6, -123456789012345.6, '          -1.234568e+14'),
            (23, 6, 1.0e100, '          1.000000e+100'),
            (23, 6, -1.0e100, '         -1.000000e+100'),

            # rounding adds an integer digit
            (11, 4, 99999.99999, '  100000.00'),
            (20, 8, 9999999.999999999, '    10000000.0000000'),
            # rounding to an integer adds a digit, rounding to the decimals
            # does not: one decimal fewer than the column holds
            (11, 4, 99999.6, '   99999.60'),
            # rounding to the decimals raises the exponent to 100
            (12, 4, 9.99999e99, '  1.000e+100'),
            # 100 integer digits, the exponent stays at 99: room for a
            # three-digit exponent all the same
            (12, 4, 9.9e99, '   9.900e+99'),

            # zero and non-finite values
            (11, 4, 0.0, '     0.0000'),
            (11, 4, -0.0, '    -0.0000'),
            (11, 4, float('nan'), '        nan'),
            (11, 4, float('-inf'), '       -inf'),
        ]

        for width, decimals, value, expected in cases:
            assert format_float(value, width, decimals) == expected, (
                width, decimals, value)

    @pytest.mark.skipif(MPI.COMM_WORLD.Get_size() > 1,
                        reason='pytest.raises only valid in serial')
    def test_format_float_invalid_arguments(self):

        for width, decimals in [(9, 4), (11, 0)]:
            with pytest.raises(VeloxChemError, match='format_float'):
                format_float(1.0, width, decimals)
