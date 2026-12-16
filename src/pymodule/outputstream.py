#
#                                   VELOXCHEM
#              ----------------------------------------------------
#                          An Electronic Structure Code
#
#  SPDX-License-Identifier: BSD-3-Clause
#
#  Copyright VeloxChem developers
#
#  Redistribution and use in source and binary forms, with or without modification,
#  are permitted provided that the following conditions are met:
#
#  1. Redistributions of source code must retain the above copyright notice, this
#     list of conditions and the following disclaimer.
#  2. Redistributions in binary form must reproduce the above copyright notice,
#     this list of conditions and the following disclaimer in the documentation
#     and/or other materials provided with the distribution.
#  3. Neither the name of the copyright holder nor the names of its contributors
#     may be used to endorse or promote products derived from this software without
#     specific prior written permission.
#
#  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
#  ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
#  WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#  DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
#  FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
#  DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
#  SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION)
#  HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
#  LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT
#  OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

from os import environ
from pathlib import Path
import os
import sys
import time as tm

from .veloxchemlib import mpi_master
from .veloxchemlib import get_number_of_threads
from .errorhandler import assert_msg_critical
from ._version import __version__


def format_float(value, width, decimals):
    """
    Formats a real number right-aligned in a column, with a leading blank and
    a place for the sign (also for a positive number).

    The number is printed in fixed-point notation with at most `decimals`
    decimals and at most 15 significant digits, with fewer decimals as the
    integer part grows. When not even one decimal fits, it is printed
    in scientific notation.

    :param value:
        The real number.
    :param width:
        The width of the column (at least 10).
    :param decimals:
        The maximum number of decimals (at least 1).

    :return:
        The formatted string, of length `width`.
    """

    assert_msg_critical(
        width >= 10 and decimals >= 1,
        'format_float: width must be at least 10 and decimals at least 1')

    # Number of integer digits after rounding to an integer, one for an
    # absolute value below 1. The printed number has as many integer digits
    # or one fewer.
    int_digits = len(f'{abs(value):.0f}')

    # Fixed-point notation: the decimals left after the blank, the sign, the
    # integer part and the decimal point, and at most 15 significant digits.
    ndec = min(decimals, 15 - int_digits, width - 3 - int_digits)
    if ndec >= 1:
        return f'{value:{width}.{ndec}f}'

    # Scientific notation: the decimals left after the blank, the sign, one
    # digit, the decimal point, 'e', the exponent sign and the exponent
    # digits (2 or 3 depending on int_digits).
    exp_digits = 3 if int_digits >= 100 else 2
    ndec_exp = min(decimals, width - 6 - exp_digits)
    return f'{value:{width}.{ndec_exp}e}'


class OutputStream:
    """
    Implements the output stream.

    :param filename:
        Name of the output file (or sys.stdout).
    :param width:
        Width of the output.

    Instance variables
        - width: Width of the output.
        - buffer_lines: The buffered lines of output.
        - stream: The stream to which output is printed.
        - state: The flag for writing to the stream.
    """

    def __init__(self, stream=sys.stdout, width=122):
        """
        Initializes the output stream.
        """

        self.width = width
        self.buffer_lines = []

        if stream is None:
            self.stream = None
            self.state = False

        elif stream is sys.stdout:
            self.stream = sys.stdout
            self.state = True

        elif (isinstance(stream, str) and stream) or isinstance(stream, Path):
            fname = str(stream)
            try:
                self.stream = open(fname, 'w', encoding='utf-8')
                self.state = True
            except OSError:
                self.state = False
            errio = f'OutputStream: cannot open output file {fname}'
            assert_msg_critical(self.state, errio)

        else:
            self.state = False
            errio = f'OutputStream: invalid argument {stream}'
            assert_msg_critical(self.state, errio)

        self._state_backup = None
        self._mute_level = 0

    def __del__(self):
        """
        Deletes the output stream.
        """

        self.close()

    @classmethod
    def create_mpi_ostream(cls, comm, fname=None):
        """
        Creates an MPI output stream that remains active on master rank and
        silent on other ranks.

        :param comm:
            The communicator.

        :return:
            The output stream.
        """

        if comm.Get_rank() == mpi_master():
            if fname is not None and isinstance(fname, str):
                return cls(fname)
            else:
                return cls(sys.stdout)
        else:
            return cls(None)

    def close(self):
        """
        Closes the output stream.
        """

        if self.state:
            if self.buffer_lines:
                self.flush()
            if self.stream is not sys.stdout:
                self.stream.close()
            self.state = False

    @property
    def is_muted(self):
        """
        Checks if the output stream is muted.
        """

        return (self._state_backup is not None and self._mute_level > 0)

    def mute(self):
        """
        Mutes the output stream.
        """

        self._mute_level += 1

        if self._state_backup is None:
            self._state_backup = self.state

        self.state = False

    def unmute(self):
        """
        "Unmutes" the output stream. Note that this only restores the original
        state of the output stream.
        """

        if self._mute_level > 0:
            self._mute_level -= 1

        if self._mute_level == 0 and self._state_backup is not None:
            self.state = self._state_backup
            self._state_backup = None

    def get_state(self):
        """
        :return:
            State of the output stream.
        """

        return self.state

    def flush(self):
        """
        Flushes the buffered output to stream.
        """

        if self.state:
            for line in self.buffer_lines:
                self._write_text(line + '\n')
            self.stream.flush()
            del self.buffer_lines[:]

    def _write_text(self, text):
        """
        Writes text to the stream, replacing characters that the stream's
        encoding cannot represent.

        :param text:
            The text to write.
        """

        try:
            self.stream.write(text)
        except UnicodeEncodeError as err:
            # sys.stdout uses the locale's encoding, which can be ASCII (for
            # example LC_ALL=C with PYTHONUTF8=0); file streams are opened
            # with UTF-8 and do not reach this branch.
            self.stream.write(
                text.encode(err.encoding, errors='replace').decode(
                    err.encoding))

    @staticmethod
    def header(line, width):
        """
        Gets the header string.

        :param line:
            The line of text.
        :param width:
            Width of the output.

        :return:
            The header string.
        """

        length = len(line)
        left = (width - length) // 2
        right = width - length - left
        return ' ' * left + line + ' ' * right

    @staticmethod
    def title(line, width):
        """
        Gets the title string.

        :param line:
            The line of text.
        :param width:
            Width of the output.

        :return:
            The title string.
        """

        length = len(line)
        left = (width - 2 - length) // 2
        right = width - 2 - length - left
        return '!' + ' ' * left + line + ' ' * right + '!'

    @staticmethod
    def info(line, width):
        """
        Gets the information string.

        :param line:
            The line of text.
        :param width:
            Width of the output.

        :return:
            The information string.
        """

        length = len(line)
        left = 9
        right = width - length - left
        return '* Info * ' + line + ' ' * right

    @staticmethod
    def warning(line, width):
        """
        Gets the warning string.

        :param line:
            The line of text.
        :param width:
            Width of the output.

        :return:
            The warning string.
        """

        length = len(line)
        left = 12
        right = width - length - left
        return '* Warning * ' + line + ' ' * right

    @staticmethod
    def tsep(width):
        """
        Gets the separator string.

        :param width:
            Width of the output.

        :return:
            The separator string.
        """

        return '!' + '=' * (width - 2) + '!'

    def print_line(self, line):
        """
        Prints the line to stream.

        :param line:
            The line of text.
        """

        if not self.state:
            return
        self.buffer_lines.append(line)

    def print_blank(self):
        """
        Prints a blank line to stream.
        """

        if not self.state:
            return
        self.buffer_lines.append(' ' * self.width)

    def print_header(self, line):
        """
        Prints a header line to stream.

        :param line:
            The line of text.
        """

        if not self.state:
            return
        self.buffer_lines.append(self.header(line, self.width))

    def print_title(self, line):
        """
        Prints a title line to stream.

        :param line:
            The line of text.
        """

        if not self.state:
            return
        self.buffer_lines.append(self.title(line, self.width))

    def print_info(self, line):
        """
        Prints an information line to stream.

        :param line:
            The line of text.
        """

        if not self.state:
            return
        self.buffer_lines.append(self.info(line, self.width))

    def print_warning(self, line):
        """
        Prints a warning line to stream.

        :param line:
            The line of text.
        """

        if not self.state:
            return
        self.buffer_lines.append('*' * 11 + ' ' * (self.width - 11))
        self.buffer_lines.append(self.warning(line, self.width))
        self.buffer_lines.append('*' * 11 + ' ' * (self.width - 11))

    def print_separator(self):
        """
        Prints a separator line to stream.
        """

        if not self.state:
            return
        self.buffer_lines.append(self.tsep(self.width))

    def print_block(self, block_lines):
        """
        Prints a block of lines to stream.

        :param block_lines:
            The multiple lines of text.
        """

        if not self.state:
            return

        lines = block_lines.splitlines()
        for line in lines:
            self.print_header(line)

    def print_reference(self, line):
        """
        Prints reference to output stream.

        :param lines:
            The reference line.
        """

        if not self.state:
            return

        cur_line = line
        spaces = ' ' * 9

        while len(cur_line) > 100:
            index = cur_line[:100].strip().rfind(' ')
            self.buffer_lines.append(spaces + cur_line[:index].strip())
            cur_line = cur_line[index:]

        self.buffer_lines.append(spaces + cur_line.strip())

    def print_start_header(self, num_nodes):
        """
        Prints start header to output stream.

        :param num_nodes:
            The number of MPI processes.
        """

        if not self.state:
            return tm.time()

        start_time = tm.time()

        self.print_separator()
        self.print_title('')
        self.print_title('VELOXCHEM')
        self.print_title('AN ELECTRONIC STRUCTURE CODE')
        self.print_title(f'Version {__version__}')
        self.print_title('')
        self.print_title('Copyright 2018-2026 VeloxChem developers')
        self.print_separator()
        exec_str = 'VeloxChem execution started'
        if num_nodes > 1:
            exec_str += ' on ' + str(num_nodes) + ' MPI processes'
        exec_str += ' at ' + tm.asctime(tm.localtime(start_time)) + '.'
        self.print_title(exec_str)
        commit_hash_str = self.get_commit_hash()
        if commit_hash_str.lower() != 'unknown':
            self.print_title(f'(build commit {commit_hash_str})')
        self.print_separator()
        self.print_blank()

        if 'OMP_NUM_THREADS' in environ:
            self.print_info('Using {} OpenMP threads per MPI process.'.format(
                environ['OMP_NUM_THREADS']))
            self.print_blank()

        self.print_blas_threads_info()

        return start_time

    def print_blas_threads_info(self):
        """
        Prints the threads of each BLAS library loaded in the process, with a
        warning where a BLAS library runs fewer threads than OpenMP. The BLAS
        libraries are read with threadpoolctl where it is installed; without
        it, nothing is printed.
        """

        if not self.state:
            return

        n_omp = get_number_of_threads()

        # NOTE: the logical cores the main thread may run on (what Linux calls
        # CPUs; a physical core with hyperthreading counts as two), which the
        # warning below names where they are fewer than the OpenMP threads.
        # They are not printed on their own: with OMP_PLACES or OMP_PROC_BIND
        # the main thread is bound to one place, which a BLAS library that
        # uses OpenMP is not limited by. os.sched_getaffinity exists on Linux
        # only.
        n_cpus = None
        if hasattr(os, 'sched_getaffinity'):
            n_cpus = len(os.sched_getaffinity(0))

        # NOTE: threadpoolctl is not a dependency of VeloxChem. The lines are
        # information only, so a library it cannot read leaves them out
        # rather than stopping the run.
        try:
            from threadpoolctl import threadpool_info
            blas_pools = [
                pool for pool in threadpool_info()
                if pool.get('user_api') == 'blas'
            ]
        except Exception:
            blas_pools = []

        fewer = []
        for pool in blas_pools:
            name = Path(pool['filepath']).name
            desc = pool['internal_api']
            if pool.get('version'):
                desc += f' {pool["version"]}'
            if pool.get('threading_layer'):
                desc += f', {pool["threading_layer"]}'
            self.print_info(f'BLAS library {name}: {desc}, ' +
                            f'{pool["num_threads"]} threads.')
            if pool['num_threads'] < n_omp:
                fewer.append(f'{name} ({pool["num_threads"]})')

        if blas_pools:
            self.print_blank()

        # NOTE: the warning names numpy and scipy as examples and no steps of
        # the program: any linear algebra that calls a listed library runs on
        # its threads. The numpy and scipy wheels from PyPI each bring their
        # own OpenBLAS, and the C++ code may link a third library. A BLAS
        # library which starts its own threads (pthreads) while the main
        # thread is bound to fewer logical cores than the OpenMP threads sizes
        # them to, and keeps them on, those logical cores; a BLAS library
        # which uses OpenMP has its threads placed by the OpenMP runtime
        # instead. One which is not threaded runs one thread.
        if fewer:
            warn_msg = ('BLAS libraries with fewer threads than the ' +
                        f'{n_omp} OpenMP threads: {", ".join(fewer)}. ' +
                        'Linear algebra that calls these libraries, for ' +
                        'example from numpy or scipy, runs on fewer threads ' +
                        'and may be slower.')
            if n_cpus is not None and n_cpus < n_omp:
                warn_msg += (' The main thread may run on ' +
                             f'{n_cpus} logical cores, a binding that can ' +
                             'come from OMP_PLACES, OMP_PROC_BIND, taskset, ' +
                             'the MPI launcher or the batch system; a BLAS ' +
                             'library which starts its own threads ' +
                             '(pthreads) uses only those, one which uses ' +
                             'OpenMP is not limited by them.')
            self.print_warning(warn_msg)
            self.print_blank()

    def print_finish_header(self, start_time):
        """
        Prints finish header to output stream.

        :param start_time:
            The start time of the computation.
        """

        if not self.state:
            return

        end_time = tm.time()

        self.print_separator()
        exec_str = 'VeloxChem execution completed at '
        exec_str += tm.asctime(tm.localtime(end_time)) + '.'
        self.print_title(exec_str)
        self.print_separator()
        exec_str = 'Total execution time is '
        exec_str += '{:.2f}'.format(end_time - start_time) + ' sec.'
        self.print_title(exec_str)
        self.print_separator()

        ref_str = 'Rinkevicius, Z.; Li, X.; Vahtras, O.; Ahmadzadeh, K.; '
        ref_str += 'Brand, M.; Ringholm, M.;'
        self.print_title(ref_str)
        ref_str = 'List, N. H.; Scheurer, M.; Scott, M.; Dreuw, A.; Norman, P.'
        self.print_title(ref_str)
        ref_str = 'VeloxChem: A Python-driven Density-functional Theory '
        ref_str += 'Program for Spectroscopy'
        self.print_title(ref_str)
        ref_str = 'Simulations in High-performance Computing Environments.'
        self.print_title(ref_str)
        ref_str = 'WIREs Comput Mol Sci 2020, 10 (5), e1457.'
        self.print_title(ref_str)
        self.print_separator()

        self.flush()

    @staticmethod
    def get_commit_hash():
        """
        Gets commit hash (if it exists).

        :return:
            The commit hash string.
        """

        try:
            from . import __commit__
            return __commit__
        except (ImportError, NameError):
            return 'unknown'
