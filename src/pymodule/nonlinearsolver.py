#
#                                   VELOXCHEM
#              ----------------------------------------------------
#                          An Electronic Structure Code
#
#  SPDX-License-Identifier: BSD-3-Clause
#
#  Copyright 2018-2025 VeloxChem developers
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

from mpi4py import MPI
import numpy as np
import time as tm
import math

from .veloxchemlib import XCIntegrator, MolecularGrid
from .veloxchemlib import release_free_memory
from .veloxchemlib import T4CScreener
from .veloxchemlib import mpi_master
from .veloxchemlib import make_matrix, mat_t
from .matrix import Matrix
from .aodensitymatrix import AODensityMatrix
from .griddriver import GridDriver
from .fockdriver import FockDriver
from .linearsolver import LinearSolver
from .distributedarray import DistributedArray
from .sanitychecks import dft_and_ri_sanity_check
from .sanitychecks import nonlinear_response_environment_sanity_check
from .errorhandler import assert_msg_critical
from .riresponse import print_ri_memory_check
from .rijkresponse import initialize_ri_jk
from .rijkresponse import ri_jk_fock_matrices
from .rijkresponse import ri_jk_slice_factors
from .rijresponse import initialize_ri_j
from .rijresponse import ri_j_coulomb_matrices
from .inputparser import parse_input, print_keywords, print_attributes
from .dftutils import get_default_grid_level, get_optimal_grid_box_size
from .dftutils import get_response_fock_xc_density_memory
from .dftutils import get_response_fock_xc_call_memory
from .batchsize import get_four_center_batch_size
from .batchsize import get_ri_batch_size
from .batchsize import get_ri_density_memory
from .batchsize import get_number_of_batches


# The matrices of n_ao by n_ao which _comp_two_el_int holds on the master
# for each density it builds the Fock matrix of: the density (in dts2 or dts3),
# the Fock matrix the build returns, and its column of fock_mo. A cubic mode
# with a functional also copies fock_mo into fock_mo_2 and fock_mo_3. The
# first-order densities a functional needs are counted by _ri_density_memory.
_RI_BATCH_MATRICES = 3
_RI_BATCH_MATRICES_CUBIC_DFT = 4

# The modes of _comp_two_el_int whose Fock matrices are three-time
# transformed; the other modes are two-time transformed.
_CUBIC_MODES = ('crf', 'tpa', '3pa', 'thg', 'thgred')


def _factor_sizes(dens_factors):
    """
    Gets the sizes of a set of RI-JK factors: the memory of the left factors
    the densities share, and the columns of the right factors of one density.

    :param dens_factors:
        The factors, as _comp_two_el_int takes them (a tuple of left factors
        and lists of right factors, or a dictionary of such tuples), or None.

    :return:
        The memory of the left factors in bytes, an array which the sets of a
        dictionary share counted once, as a broadcast pickles it once; and the
        most columns the right factors of one density have together, each of
        them n_ao rows. Zero and zero for None.
    """

    if dens_factors is None:
        return 0, 0

    sets = (list(dens_factors.values())
            if isinstance(dens_factors, dict) else [dens_factors])

    seen = set()
    left_memory = 0
    columns = 0

    for factors in sets:
        if factors is None:
            continue

        lists = [item for item in factors if isinstance(item, list)]

        for item in factors:
            if not isinstance(item, list) and id(item) not in seen:
                seen.add(id(item))
                left_memory += int(item.nbytes)

        for i in range(len(lists[0]) if lists else 0):
            columns = max(columns, sum(rights[i].shape[1] for rights in lists))

    return left_memory, columns


class NonlinearSolver:
    """
    Implements nonlinear solver.

    :param comm:
        The MPI communicator.
    :param ostream:
        The output stream.

    Instance variables
        - eri_thresh: The electron repulsion integrals screening threshold.
        - batch_size: The batch size for computation of Fock matrices.
        - ri: The flag for the resolution of the identity (RI-J for a pure
          functional, RI-JK otherwise); compute takes it from the SCF results.
        - ri_auxiliary_basis: The RI auxiliary basis set, or None for the
          default of the RI kind used.
        - ri_metric_threshold: The linear dependence threshold of the RI
          metric.
        - ri_memory_budget: The memory the SIMD RI driver of a rank may hold,
          in GB, or None for what is free less the reserves.
        - grid_level: The accuracy level of DFT grid.
        - xcfun: The XC functional.
        - xc_screening_threshold: The value a basis function must reach over a
          grid box to be kept for it.
        - potfile: The potential file for polarizable embedding.
        - electric_field: The static electric field.
        - pressure: The pressure.
        - solvation_model: The solvation model.
        - conv_thresh: The convergence threshold for the solver.
        - max_iter: The maximum number of solver iterations.
        - norm_thresh: The norm threshold for a vector to be considered a zero
          vector.
        - lindep_thresh: The threshold for removing linear dependence in the
          trial vectors.
        - is_converged: The flag for convergence.
        - comm: The MPI communicator.
        - rank: The MPI rank.
        - nodes: Number of MPI processes.
        - ostream: The output stream.
        - restart: The flag for restarting from checkpoint file.
        - checkpoint_file: The name of checkpoint file.
        - timing: The flag for printing timing information.
        - profiling: The flag for printing profiling information.
        - memory_profiling: The flag for printing memory usage.
        - memory_tracing: The flag for tracing memory allocation.
        - filename: The filename.
        - program_end_time: The end time of the program.
    """

    def __init__(self, comm, ostream):
        """
        Initializes nonlinear solver to default setup.
        """

        # ERI settings
        self.eri_thresh = 1.0e-15
        self.batch_size = None

        # RI
        self.ri = True
        # ri_coulomb and ri_jk are not input keywords;
        # dft_and_ri_sanity_check sets them from ri and the functional, in
        # update_settings and compute, and compute takes ri from the SCF
        # results (scf_results_sanity_check).
        self.ri_coulomb = False
        self.ri_jk = False
        # None takes the auxiliary basis set of the RI kind used
        # (sanitychecks.get_ri_auxiliary_basis).
        self.ri_auxiliary_basis = None
        self._ri_jk_drv = None
        self._ri_jk_response_drv = None
        self._ri_jk_aux_basis = None
        self.ri_metric_threshold = 1.0e-12
        self._ri_drv = None

        # Whether the SCF this response is formed on fell back from RI to
        # the four-center integrals, for want of memory or, with RI-JK, for the
        # number of atoms. It is read from the SCF results, and ri, ri_coulomb
        # and ri_jk are left as they were set.
        self._ri_fallback = False

        # Whether the SCF this response is formed on was asked to use RI
        # whatever memory it needs (ScfDriver.force_ri). It is read from the
        # SCF results, and the response then uses RI whatever memory it is
        # predicted to need as well.
        self._force_ri = False

        # The memory the SIMD RI driver of a rank may hold, in GB, taken as it
        # is; None takes what is free less the reserves. An attribute and not
        # an input keyword, as for the gradient's budget. The SCF's
        # ri_memory_budget is not handed on to response.
        self.ri_memory_budget = None

        # The memory each rank keeps back from the RI-JK B vectors or
        # the RI-J integrals for the smallest batch of this driver's nonlinear
        # Fock builds, in bytes, set by _set_ri_reserve_floor before either is
        # set up and read by riresponse.get_ri_memory_budget.
        self._ri_reserve_floor = 0

        # Whether this response fell back from RI to the four-center
        # integrals for want of memory of its own, and what the build was
        # checked with. RI-JK's is decided with the B vectors at the start of
        # each calculation and lent with them (riresponse.lend_ri); RI-J's is
        # decided again whenever the integrals are.
        self._ri_jk_fallback = False
        self._ri_jk_memory = None
        self._ri_j_fallback = False
        self._ri_j_memory = None

        # Whether this solver's RI-JK B vectors are lent to a solver it
        # drives, and whether the ones it holds are borrowed from the driver
        # that drives it, for the duration of one compute (riresponse.lend_ri).
        self._ri_jk_lent = False
        self._ri_jk_borrowing = False

        # dft
        self._dft = False
        self.xcfun = None
        self.grid_level = None
        self.xc_screening_threshold = None

        # polarizable embedding
        self.potfile = None

        # static electric field
        self.electric_field = None

        # pressure
        self.pressure = 0.0

        # solvation model
        self.solvation_model = None

        # solver setup
        self.conv_thresh = 1.0e-4
        self.max_iter = 150
        self.norm_thresh = None
        self.lindep_thresh = None
        self._is_converged = False

        # mpi information
        self._comm = comm
        self._rank = self._comm.Get_rank()
        self._nodes = self._comm.Get_size()

        # output stream
        self._ostream = ostream

        # restart information
        self.restart = True
        self.checkpoint_file = None

        # timing and profiling
        self.timing = False
        self.profiling = False
        self.memory_profiling = False
        self.memory_tracing = False

        # program end time for graceful exit
        self.program_end_time = None

        # filename
        self.filename = None

        self._debug = False
        self._block_size_factor = 8
        self._xcfun_ldstaging = 1024

        # input keywords
        self._input_keywords = {
            'response': {
                'eri_thresh': ('float', 'ERI screening threshold'),
                'xc_screening_threshold':
                    ('float', 'value a basis function must reach over a grid '
                     'box to be kept for it'),
                'batch_size': ('int', 'batch size for Fock build'),
                'max_iter': ('int', 'maximum number of iterations'),
                'conv_thresh': ('float', 'convergence threshold'),
                'norm_thresh': ('float', 'norm threshold for adding vector'),
                'lindep_thresh': ('float', 'threshold for linear dependence'),
                'restart': ('bool', 'restart from checkpoint file'),
                'filename': ('str', 'base name of output files'),
                'checkpoint_file': ('str', 'name of checkpoint file'),
                'timing': ('bool', 'print timing information'),
                'profiling': ('bool', 'print profiling information'),
                'memory_profiling': ('bool', 'print memory usage'),
                'memory_tracing': ('bool', 'trace memory allocation'),
                '_debug': ('bool', 'print debug info'),
                '_block_size_factor': ('int', 'block size factor for ERI'),
            },
            'method_settings': {
                'ri': ('bool', 'use RI approximation'),
                'ri_auxiliary_basis': ('str', 'RI auxiliary basis set'),
                'xcfun': ('str_upper', 'exchange-correlation functional'),
                'grid_level': ('int', 'accuracy level of DFT grid'),
                'electric_field': ('seq_fixed', 'static electric field'),
            },
        }

    @property
    def comm(self):
        """
        Returns the MPI communicator.
        """

        return self._comm

    @property
    def rank(self):
        """
        Returns the MPI rank.
        """

        return self._rank

    @property
    def nodes(self):
        """
        Returns the number of MPI processes.
        """

        return self._nodes

    @property
    def nnodes(self):
        """
        Returns the number of MPI processes.
        """

        return self._nodes

    @property
    def ostream(self):
        """
        Returns the output stream.
        """

        return self._ostream

    @property
    def is_converged(self):
        """
        Returns whether nonlinear solver is converged.
        """

        return self._is_converged

    def print_keywords(self):
        """
        Prints input keywords in nonlinear solver.
        """

        print_keywords(self._input_keywords, self.ostream)

    def print_attributes(self):
        """
        Prints attributes in nonlinear solver.
        """

        print_attributes(self._input_keywords, self.ostream)

    def update_settings(self, rsp_dict, method_dict=None):
        """
        Updates response and method settings in nonlinear solver.

        :param rsp_dict:
            The dictionary of response input.
        :param method_dict:
            The dictionary of method settings.
        """

        if method_dict is None:
            method_dict = {}

        rsp_keywords = {
            key: val[0] for key, val in self._input_keywords['response'].items()
        }

        parse_input(self, rsp_keywords, rsp_dict)

        if 'program_end_time' in rsp_dict:
            self.program_end_time = rsp_dict['program_end_time']
        if 'filename' in rsp_dict:
            self.filename = rsp_dict['filename']
            if 'checkpoint_file' not in rsp_dict:
                self.checkpoint_file = f'{self.filename}_rsp.h5'

        method_keywords = {
            key: val[0]
            for key, val in self._input_keywords['method_settings'].items()
        }

        parse_input(self, method_keywords, method_dict)

        # ri_coulomb and ri_jk are set from ri and the functional by
        # dft_and_ri_sanity_check, and compute takes ri from the SCF results.
        # A value in the input is not used.
        ignored_ri_keys = [
            key for key in ('ri_coulomb', 'ri_jk') if key in method_dict
        ]
        if ignored_ri_keys:
            verb = 'is' if len(ignored_ri_keys) == 1 else 'are'
            self.ostream.print_warning(
                f'{type(self).__name__}: ' + ' and '.join(ignored_ri_keys) +
                f' {verb} ignored. Response takes ri from the SCF, and RI is ' +
                'RI-J for pure functionals and RI-JK for Hartree-Fock and ' +
                'hybrid functionals.')
            self.ostream.print_blank()
            self.ostream.flush()

        dft_and_ri_sanity_check(self, 'update_settings', 'nonlinear')

        nonlinear_response_environment_sanity_check(self)

    def _init_eri(self, molecule, basis, reuse_ri_jk=False):
        """
        Initializes ERI.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param reuse_ri_jk:
            True where the RI-JK B vectors were formed earlier in the same
            calculation and are used again (see rijkresponse.initialize_ri_jk).

        :return:
            The dictionary of ERI information.
        """

        # The RI builds of response use the SIMD RI drivers only (rijresponse,
        # rijkresponse).

        if self.rank == mpi_master():
            screening = T4CScreener()
            screening.partition(basis, molecule, 'eri')
        else:
            screening = None
        screening = self.comm.bcast(screening, root=mpi_master())

        asks_ri_coulomb = (self.ri_coulomb and self._dft and
                           self.xcfun is not None and
                           not self.xcfun.is_hybrid())
        asks_ri_jk = self.ri_jk and not asks_ri_coulomb

        self._print_ri_fallback_info(asks_ri_coulomb, asks_ri_jk)

        if asks_ri_coulomb and not self._ri_fallback:
            initialize_ri_j(self, molecule, basis)

        # NOTE: not gated on _uses_ri_jk(). That reads this response's own
        # fallback, which initialize_ri_jk decides again for each calculation;
        # a fallback left from an earlier calculation would prevent that.
        if asks_ri_jk and not self._ri_fallback:
            initialize_ri_jk(self, molecule, basis, reuse_ri_jk)

        return {
            'screening': screening,
        }

    def _uses_ri_jk(self):
        """
        Checks whether the Fock matrices are formed with the SIMD RI-JK driver,
        which is what ri_jk asks for unless the SCF fell back to the
        four-center integrals, for want of memory or for the number of atoms,
        or this response did, for want of memory.

        :return:
            True if the SIMD RI-JK driver forms the Fock matrices.
        """

        return (self.ri_jk and not self._ri_fallback and
                not self._ri_jk_fallback)

    def _uses_ri_coulomb(self):
        """
        Checks whether the Coulomb matrices are formed with the SIMD RI-J
        driver, which is what ri_coulomb asks for unless the SCF or this
        response fell back to the four-center integrals for want of memory.

        :return:
            True if the SIMD RI-J driver forms the Coulomb matrices.
        """

        return (self.ri_coulomb and not self._ri_fallback and
                not self._ri_j_fallback)

    def _print_ri_fallback_info(self, asks_ri_coulomb, asks_ri_jk):
        """
        Prints that response follows the SCF to the four-center integrals,
        where RI was asked for and the SCF fell back.

        :param asks_ri_coulomb:
            Whether the settings ask for RI-J.
        :param asks_ri_jk:
            Whether the settings ask for RI-JK.
        """

        if not self._ri_fallback or not (asks_ri_coulomb or asks_ri_jk):
            return

        # Response follows the ground state it is handed. RI on top of a
        # four-center SCF would be the response of a different energy. The SCF
        # has already warned, so this is an info line.
        label = 'RI-J' if asks_ri_coulomb else 'RI-JK'
        self.ostream.print_info(
            f'The SCF formed its Fock matrices without {label}, so the ' +
            'response Fock matrices are formed from the four-center integrals.')
        self.ostream.print_blank()
        self.ostream.flush()

    def _init_dft(self, molecule, scf_results):
        """
        Initializes DFT.

        :param molecule:
            The molecule.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.

        :return:
            The dictionary of DFT information.
        """

        if self._dft:
            grid_drv = GridDriver(self.comm)
            grid_level = (get_default_grid_level(self.xcfun)
                          if self.grid_level is None else self.grid_level)
            grid_drv.set_level(grid_level)

            if self.rank == mpi_master():
                nbf = scf_results['C_alpha'].shape[0]
            else:
                nbf = None
            nbf = self.comm.bcast(nbf, root=mpi_master())
            self._xcfun_ldstaging = get_optimal_grid_box_size(nbf)
            # update leading dimension (max batch size for DFT grid)
            self.xcfun._set_leading_dimension(self._xcfun_ldstaging)

            molgrid = grid_drv.generate(molecule, self._xcfun_ldstaging)

            if self.rank == mpi_master():
                # A tuple of one density: the nonlinear exchange-correlation
                # integrations are closed-shell only.
                gs_density = (scf_results['D_alpha'].copy(),)
            else:
                gs_density = None
            gs_density = self.comm.bcast(gs_density, root=mpi_master())

            dft_func_label = self.xcfun.get_func_label().upper()
        else:
            molgrid = MolecularGrid()
            gs_density = AODensityMatrix()
            dft_func_label = 'HF'

        return {
            'molgrid': molgrid,
            'gs_density': gs_density,
            'dft_func_label': dft_func_label,
        }

    def compute(self, molecule, basis, scf_results):
        """
        Solves for the nonlinear response functions. Implemented by the
        derived classes; returns None here.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.

        :return:
            A dictionary containing response functions, solutions, etc.
        """

        return None

    def _comp_nlr_fock(self,
                       mo,
                       molecule,
                       ao_basis,
                       fock_flag,
                       eri_dict,
                       dft_dict,
                       first_order_dens,
                       second_order_dens,
                       third_order_dens,
                       mode,
                       profiler=None,
                       dens_factors=None):
        """
        Computes the perturbed Fock matrices of a set of densities in the MO
        basis (see _comp_two_el_int).

        :param mo:
            The MO coefficients
        :param molecule:
            The molecule
        :param ao_basis:
            The AO basis set
        :param fock_flag:
            'real_and_imag' to pair the columns into complex matrices (real
            part, imaginary part), or 'real' to return them as they are.
        :param eri_dict:
            The dictionary containing ERI information
        :param dft_dict:
            The dictionary containing DFT information
        :param first_order_dens:
            The first-order densities
        :param second_order_dens:
            The second-order densities
        :param third_order_dens:
            The third-order densities
        :param mode:
            The mode for densities in quadratic/cubic response
        :param profiler:
            The profiler
        :param dens_factors:
            The RI-JK factors of the densities, or None (see
            _slice_batch_factors).

        :return:
            The Fock matrices as a distributed array, one matrix per column
            (complex for 'real_and_imag'), or None for another fock_flag.
        """

        f_total = self._comp_two_el_int(mo, molecule, ao_basis, eri_dict,
                                        dft_dict, first_order_dens,
                                        second_order_dens, third_order_dens,
                                        mode, profiler, dens_factors)
        nrows = f_total.data.shape[0]
        half_ncols = f_total.data.shape[1] // 2
        ff_data = np.zeros((nrows, half_ncols), dtype='complex128')
        if fock_flag == 'real_and_imag':
            for i in range(half_ncols):
                ff_data[:, i] = (f_total.data[:, 2 * i] +
                                 1j * f_total.data[:, 2 * i + 1])
            return DistributedArray(ff_data, self.comm, distribute=False)
        elif fock_flag == 'real':
            return f_total
        else:
            return None

    def _note_ri_batch_memory(self, density_memory, ndens, left_memory=0):
        """
        Records, for memory profiling, the most the solver held on the master
        rank for the densities of one batch of an RI build.

        :param density_memory:
            The memory of one density, as get_ri_batch_size took it; None away
            from the master rank, where nothing is recorded.
        :param ndens:
            The densities of the batch.
        :param left_memory:
            The memory of the left RI-JK factors the densities of the batch
            share (_factor_sizes).
        """

        if density_memory is not None:
            self._ri_batch_memory = max(getattr(self, '_ri_batch_memory', 0),
                                        density_memory * ndens + left_memory)

    def _release_freed_memory(self):
        """
        Returns the memory the allocator holds free to the system. Each
        nonlinear driver calls this once at the end of its calculation, not
        after every iteration; the solvers it drives call their own at the end
        of each solve.
        """

        # The memory a calculation frees is partly in pieces the
        # allocator keeps rather than returns. Kept, it stays resident, and
        # what runs next reads it as memory in use and takes a smaller batch or
        # RI budget.
        release_free_memory()

    def _print_ri_memory_check(self):
        """
        Prints, with memory profiling, the most the SIMD RI driver was
        predicted to reach and the solver held for a batch, against the growth
        of each rank's peak after the driver was set up. Every rank must call
        this.
        """

        print_ri_memory_check(self)

    def _ri_density_memory(self, molecule, ao_basis, dft_dict, n_ao, mode,
                           mode_is_cubic, n_factor_columns=0):
        """
        Gets the memory _comp_two_el_int holds on the master rank for each
        density it builds the Fock matrix of, as get_ri_batch_size takes it.
        Called on the master only.

        :param molecule:
            The molecule.
        :param ao_basis:
            The AO basis set.
        :param dft_dict:
            The dictionary of DFT information.
        :param n_ao:
            The number of atomic orbitals.
        :param mode:
            The mode for densities in quadratic/cubic response.
        :param mode_is_cubic:
            True for a cubic mode.
        :param n_factor_columns:
            The columns of n_ao rows of the right RI-JK factors of one
            density (_factor_sizes).

        :return:
            The memory in bytes.
        """

        n_matrices = _RI_BATCH_MATRICES
        n_sliced = 0

        if self._dft:
            # With a functional a batch is made of groups. Each group
            # holds its first-order densities beside the densities whose Fock
            # matrices are built (the second-order ones of a quadratic mode,
            # the second- and third-order ones of a cubic mode), and the
            # exchange-correlation integration slices all of them.
            size_1, size_2, size_3 = self._get_dft_group_sizes(mode)

            n_fock = size_2 + (size_3 if mode_is_cubic else 0)

            if mode_is_cubic:
                n_matrices = _RI_BATCH_MATRICES_CUBIC_DFT

            n_matrices += size_1 / n_fock
            n_sliced = (size_1 + n_fock) / n_fock

        xc_density_memory = get_response_fock_xc_density_memory(
            molecule, ao_basis, dft_dict, self.xcfun if self._dft else None,
            self.xc_screening_threshold)

        return get_ri_density_memory(n_ao, n_matrices, n_factor_columns,
                                     n_sliced, xc_density_memory)

    def _slice_batch_factors(self, dens_factors, batch_ind, batch_start,
                             batch_end, batch_size_second_order,
                             second_order_dens):
        """
        Cuts the RI-JK factors of one batch from the factors of every density
        of a build, in the shape they were given in. Called on the master
        only.

        :param dens_factors:
            The factors of the whole set: a tuple, or for a cubic mode with a
            functional a dictionary of the 'second' and 'third' sets.
        :param batch_ind:
            The index of the batch.
        :param batch_start:
            The first density of the batch.
        :param batch_end:
            The density past the last of the batch.
        :param batch_size_second_order:
            The second-order densities of a batch of a cubic mode with a
            functional, or None.
        :param second_order_dens:
            The second-order densities, whose columns the 'second' set
            follows.

        :return:
            The factors of the batch.
        """

        # Two shapes of factors are taken. A two-time perturbed
        # calculation hands the factors of its densities directly, as a tuple,
        # and so does a three-time one without a functional, which joins its
        # two-time and three-time densities into one array cut with one stride.
        # A three-time one with a functional hands a dictionary of two sets,
        # because its batch holds the two-time densities followed by the
        # three-time ones, cut from two arrays with strides of their own and
        # carrying two different block structures between them.
        if not isinstance(dens_factors, dict):
            return ri_jk_slice_factors(dens_factors, batch_start, batch_end)

        batch_factors = {
            'third':
                ri_jk_slice_factors(dens_factors['third'], batch_start,
                                    batch_end)
        }

        second = dens_factors.get('second')

        if second is not None:
            # The two-time densities are in the batch of a three-time
            # calculation only when there is a functional to integrate, and the
            # stride they are cut with is formed only there. Factors for them
            # without it is a caller which has got the two cases the wrong way
            # round, and is said so rather than left to fail inside the
            # arithmetic.
            assert_msg_critical(
                batch_size_second_order is not None,
                f'{type(self).__name__}: factors for the two-time ' +
                'densities were given where the batch holds none')

            # The stride of the two-time array, formed the same way the
            # densities were cut from it.
            first_two = batch_size_second_order * batch_ind
            last_two = min(first_two + batch_size_second_order,
                           second_order_dens.shape(1))

            batch_factors['second'] = ri_jk_slice_factors(
                second, first_two, last_two)

        return batch_factors

    def _get_nonlinear_fock_modes(self):
        """
        Gets the modes of the nonlinear Fock builds (_comp_nlr_fock) this
        driver makes. A driver which forms RI-JK B vectors returns its own.

        :return:
            A tuple of modes, empty here.
        """

        return ()

    def _set_ri_reserve_floor(self, molecule, basis, scf_results):
        """
        Sets the memory each rank keeps back from the RI-JK B vectors or the
        RI-J integrals for the smallest batch of this driver's nonlinear Fock
        builds, in bytes (_ri_reserve_floor). Every rank must call this,
        before either is set up.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of results from the converged SCF.

        .. note::
            With a functional a batch is one group of densities at least
            (_get_dft_group_sizes), whatever the memory, as the
            exchange-correlation integration takes a group at once; without
            one it is one density. The memory is what _comp_two_el_int is
            charged for those densities: the master's matrices of each
            density (_ri_density_memory) and the exchange-correlation memory
            of a call. With RI-JK each density also has right factors of the
            general shape, max(norb, 2 nocc) columns, and a call the left
            factors (n_ao by norb); RI-J builds take no factors. The largest
            over the driver's modes is kept.
        """

        self._ri_reserve_floor = 0

        modes = self._get_nonlinear_fock_modes()

        # The same conditions as the setups in _init_eri.
        asks_ri_coulomb = (self.ri_coulomb and self._dft and
                           self.xcfun is not None and
                           not self.xcfun.is_hybrid())
        asks_ri_jk = self.ri_jk and not asks_ri_coulomb

        if not ((asks_ri_coulomb or asks_ri_jk) and not self._ri_fallback and
                modes):
            return

        # A grid made for this and let go; the one the builds integrate
        # on is made later by the driver. The largest boxes of the grid set
        # the exchange-correlation memory.
        dft_dict = self._init_dft(molecule, scf_results)

        floor = None

        if self.rank == mpi_master():
            n_ao, n_orb = scf_results['C_alpha'].shape
            nocc = molecule.number_of_alpha_electrons()

            if asks_ri_jk:
                columns = max(n_orb, 2 * nocc)
                left_memory = 8 * n_ao * n_orb
            else:
                columns = 0
                left_memory = 0

            call_memory = get_response_fock_xc_call_memory(
                molecule, basis, dft_dict, self.xcfun if self._dft else None,
                False, self.xc_screening_threshold)

            floor = 0

            for mode in modes:
                mode_is_cubic = mode in _CUBIC_MODES

                if self._dft:
                    _, size_2, size_3 = self._get_dft_group_sizes(mode)
                    n_fock = size_2 + (size_3 if mode_is_cubic else 0)
                else:
                    n_fock = 1

                density_memory = self._ri_density_memory(
                    molecule, basis, dft_dict, n_ao, mode, mode_is_cubic,
                    columns)

                floor = max(
                    floor,
                    int(n_fock * density_memory) + call_memory + left_memory)

        self._ri_reserve_floor = self.comm.bcast(floor, root=mpi_master())

    def _get_dft_group_sizes(self, mode):
        """
        Gets the sizes of a group of densities a nonlinear Fock build with a
        functional takes together, which its batches are made of.

        :param mode:
            The mode for densities in quadratic/cubic response.

        :return:
            The first-order, second-order and third-order densities of a group;
            None for the third-order ones of a quadratic mode.
        """

        size_3 = None

        if mode.lower() == 'crf':
            # 6 first-order densities per frequency triple
            # 6 second-order densities per frequency triple
            # 2 third-order densities per frequency triple
            # the real and the imaginary parts of each complex density count
            # as two; see get_densities in cubicresponsedriver
            size_1, size_2, size_3 = 6, 6, 2

        elif mode.lower() == 'tpa':
            # 12 first-order densities per frequency
            # 24 second-order densities per frequency
            # 6 third-order densities per frequency
            # the real and the imaginary parts of each complex density count
            # as two; see get_densities in tpafulldriver
            size_1, size_2, size_3 = 12, 24, 6

        elif mode.lower() == 'thg':
            # 6 first-order densities per frequency
            # 12 second-order densities per frequency
            # 6 third-order densities per frequency
            # the real and the imaginary parts of each complex density count
            # as two; see get_densities in thgdriver
            size_1, size_2, size_3 = 6, 12, 6

        elif mode.lower() == 'thgred':
            # 3 first-order densities per frequency
            # 6 second-order densities per frequency
            # 3 third-order densities per frequency
            # see get_densities in thgreddriver
            size_1, size_2, size_3 = 3, 6, 3

        elif mode.lower() == '3pa':
            # 4 first-order densities per frequency
            # 9 second-order densities per frequency
            # 6 third-order densities per frequency
            # see get_densities in threepatransitiondriver
            size_1, size_2, size_3 = 4, 9, 6

        elif mode.lower() == 'crf_ii':
            # 12 first-order densities per frequency triple
            # 2 second-order densities per frequency triple
            # the real and the imaginary parts of each complex density count
            # as two; see get_densities_II in cubicresponsedriver
            size_1, size_2 = 12, 2

        elif mode.lower() == '3pa_ii':
            # 13 first-order densities per frequency
            # 6 second-order densities per frequency
            # see get_densities_II in threepatransitiondriver
            size_1, size_2 = 13, 6

        elif mode.lower() == 'tpa_ii':
            # 36 first-order densities per frequency
            # 6 second-order densities per frequency
            # the real and the imaginary parts of each complex density count
            # as two; see get_densities_II in tpafulldriver
            size_1, size_2 = 36, 6

        elif mode.lower() == 'thg_ii':
            # 18 first-order densities per frequency
            # 6 second-order densities per frequency
            # the real and the imaginary parts of each complex density count
            # as two; see get_densities_II in thgdriver
            size_1, size_2 = 18, 6

        elif mode.lower() == 'thgred_ii':
            # 9 first-order densities per frequency
            # 3 second-order densities per frequency
            # see get_densities_II in thgreddriver
            size_1, size_2 = 9, 3

        elif mode.lower() == 'redtpa_i':
            # 6 first-order densities per frequency
            # 6 second-order densities per frequency
            # the real and the imaginary parts of each complex first-order
            # density count as two, and the second-order densities are real;
            # see get_densities in tpareddriver
            size_1, size_2 = 6, 6

        elif mode.lower() == 'redtpa_ii':
            # 18 first-order densities per frequency
            # 6 second-order densities per frequency
            # the real and the imaginary parts of each complex density count
            # as two; see get_densities_II in tpareddriver
            size_1, size_2 = 18, 6

        elif mode.lower() == 'qrf':
            # 4 first-order densities per frequency pair, or per frequency
            # in excitedstatemomentdriver
            # 2 second-order densities per frequency pair, or per frequency
            # in excitedstatemomentdriver
            # the real and the imaginary parts of each complex density count
            # as two; see get_densities in quadraticresponsedriver
            # and in excitedstatemomentdriver
            size_1, size_2 = 4, 2

        elif mode.lower() == 'shg':
            # 6 first-order densities per frequency
            # 12 second-order densities per frequency
            # the real and the imaginary parts of each complex density count
            # as two; see get_densities in shgdriver
            size_1, size_2 = 6, 12

        elif mode.lower() == 'shg_red':
            # 6 first-order densities per frequency
            # 6 second-order densities per frequency
            # the real and the imaginary parts of each complex first-order
            # density count as two, and the second-order densities are real;
            # see get_densities in shgdriver
            size_1, size_2 = 6, 6

        elif mode.lower() == 'tpa_quad':
            # 5 first-order densities per frequency
            # 4 second-order densities per frequency
            # see get_densities in tpatransitiondriver
            size_1, size_2 = 5, 4

        else:
            assert_msg_critical(
                False, f'{type(self).__name__}: Cannot get sizes for mode ' +
                mode.lower())

        return size_1, size_2, size_3

    def _comp_two_el_int(self,
                         mo,
                         molecule,
                         ao_basis,
                         eri_dict,
                         dft_dict,
                         first_order_dens,
                         second_order_dens,
                         third_order_dens,
                         mode,
                         profiler=None,
                         dens_factors=None):
        """
        Computes the two-electron (HF) and Vxc part of the two and three-time
        perturbed Fock matrices.

        :param mo:
            The MO coefficients
        :param molecule:
            The molecule
        :param ao_basis:
            The AO basis set
        :param eri_dict:
            The dictionary containing ERI information
        :param dft_dict:
            The dictionary containing DFT information
        :param first_order_dens:
            The first-order densities, as a distributed array with one AO
            density per column
        :param second_order_dens:
            The second-order densities, in the same form
        :param third_order_dens:
            The third-order densities, in the same form
        :param mode:
            The mode for densities in quadratic/cubic response
        :param profiler:
            The profiler.
        :param dens_factors:
            The RI-JK factors of the densities whose Fock matrices are built,
            on the master rank, or None for a build without RI-JK factors (see
            _slice_batch_factors).

        :return:
            The Fock matrices in the MO basis as a distributed array, one
            matrix per column; for a cubic mode with a functional, those of the
            second-order densities followed by those of the third-order ones.
        """

        if profiler is not None:
            profiler.set_timing_key('Nonlinear Fock')

        fock_drv = FockDriver(self.comm)
        fock_drv.set_block_size_factor(self._block_size_factor)

        screening = eri_dict['screening']

        # sanity check

        mode_is_valid = mode.lower() in [
            'crf', 'tpa', 'crf_ii', 'tpa_ii', 'redtpa_i', 'redtpa_ii', 'qrf',
            'shg', 'shg_red', 'tpa_quad', '3pa', '3pa_ii', 'thg', 'thg_ii', 'thgred', 'thgred_ii'
        ]
        assert_msg_critical(mode_is_valid,
                            f'{type(self).__name__}: Invalid mode ' +
                            mode.lower())

        mode_is_cubic = mode.lower() in _CUBIC_MODES
        mode_is_quadratic = mode.lower() in [
            'crf_ii', 'tpa_ii', 'redtpa_i', 'redtpa_ii', 'qrf', 'shg',
            'shg_red', 'tpa_quad', '3pa_ii', 'thg_ii', 'thgred_ii'
        ]

        # determine number of batches

        if self.rank == mpi_master():
            n_ao = mo.shape[0]
            norb = mo.shape[1]
        else:
            n_ao = None

        if mode_is_cubic:
            if self._dft:
                n_total = second_order_dens.shape(1) + third_order_dens.shape(1)
            else:
                n_total = third_order_dens.shape(1)
        elif mode_is_quadratic:
            n_total = second_order_dens.shape(1)

        density_memory = None

        # Set below only for a cubic mode with a functional, whose
        # second-order densities are cut with a stride of their own.
        batch_size_second_order = None

        # Without factors from the caller, use_ri_jk below is false and
        # the build takes the four-center integrals, and
        # get_four_center_batch_size as the four-center builds of the linear
        # and CPHF solvers. The factors are handed on the master rank alone,
        # so the master decides.
        ri_build = None

        if self.rank == mpi_master():
            ri_build = (self._uses_ri_coulomb() or
                        (self._uses_ri_jk() and dens_factors is not None))

        ri_build = self.comm.bcast(ri_build, root=mpi_master())

        # The exchange-correlation integration holds this once for each build,
        # whatever the number of its densities; both batch sizes subtract it
        # from the memory they divide. The nonlinear exchange-correlation
        # integrations are closed-shell only (see
        # XCIntegrator.integrateKxcFock).
        call_memory = None

        # The factors the caller hands over are those of every density of the
        # build, held on the master. Every rank is sent the factors of one
        # batch at a time below: the right factors of its densities, which are
        # counted with each density, and the left factors they share, which
        # are subtracted with the exchange-correlation memory. The master's
        # whole set is resident when the free memory is read. The pickled copy
        # a broadcast holds while it runs is not counted.
        left_memory = 0
        factor_columns = 0

        if self.rank == mpi_master():
            left_memory, factor_columns = _factor_sizes(dens_factors)

            call_memory = get_response_fock_xc_call_memory(
                molecule, ao_basis, dft_dict,
                self.xcfun if self._dft else None, False,
                self.xc_screening_threshold) + left_memory

        if ri_build:
            if self.rank == mpi_master():
                density_memory = self._ri_density_memory(
                    molecule, ao_basis, dft_dict, n_ao, mode, mode_is_cubic,
                    factor_columns)

            batch_size = get_ri_batch_size(self.batch_size, n_total, n_ao,
                                           density_memory, self.comm,
                                           call_memory)
        else:
            batch_size = get_four_center_batch_size(self.batch_size, n_total,
                                                    n_ao, self.comm,
                                                    call_memory)
        num_batches = get_number_of_batches(n_total, batch_size, self.comm)

        # with a functional, round the batch to whole groups of densities

        if self._dft:

            if self.rank == mpi_master():

                size_1, size_2, size_3 = self._get_dft_group_sizes(mode)

                if mode_is_cubic:
                    batch_size = max((batch_size // (size_2 + size_3)) * size_3,
                                     size_3)
                    batch_size_second_order = (batch_size // size_3) * size_2
                    batch_size_first_order = (batch_size // size_3) * size_1

                    num_1 = first_order_dens.shape(1)
                    num_2 = second_order_dens.shape(1)
                    num_3 = third_order_dens.shape(1)

                    condition = ((num_1 % size_1 == 0) and
                                 (num_2 % size_2 == 0) and
                                 (num_3 % size_3 == 0) and
                                 (num_1 // size_1 == num_3 // size_3) and
                                 (num_2 // size_2 == num_3 // size_3))

                elif mode_is_quadratic:
                    batch_size = max((batch_size // size_2) * size_2, size_2)
                    batch_size_first_order = (batch_size // size_2) * size_1

                    num_1 = first_order_dens.shape(1)
                    num_2 = second_order_dens.shape(1)

                    condition = ((num_1 % size_1 == 0) and
                                 (num_2 % size_2 == 0) and
                                 (num_1 // size_1 == num_2 // size_2))

                errmsg = f'{type(self).__name__}: '
                errmsg += f'inconsistent number of density matrices (mode={mode})'
                assert_msg_critical(condition, errmsg)

            else:
                batch_size = None
                batch_size_first_order = None
                if mode_is_cubic:
                    batch_size_second_order = None

            num_batches = get_number_of_batches(n_total, batch_size, self.comm)
            batch_size = self.comm.bcast(batch_size, root=mpi_master())
            batch_size_first_order = self.comm.bcast(batch_size_first_order,
                                                     root=mpi_master())
            if mode_is_cubic:
                batch_size_second_order = self.comm.bcast(
                    batch_size_second_order, root=mpi_master())

        # The densities whose Fock matrices a batch builds, once a batch
        # with a functional is rounded to whole groups: the second- and
        # third-order ones of a cubic mode, the others of a quadratic mode.
        if density_memory is not None:
            if self._dft and mode_is_cubic:
                fock_densities = batch_size + batch_size_second_order
            else:
                fock_densities = batch_size
            self._note_ri_batch_memory(density_memory,
                                       min(fock_densities, n_total),
                                       left_memory)

        # NOTE: the factors are broadcast as the densities are. They are built
        # on the master rank alone, and the response driver sweeps only the share
        # of the auxiliary basis each rank holds, so every rank has to take the
        # fitted path for the shares to add up. A rank which found none would take
        # use_ri_jk to be false and build its share of the densities from the
        # four-center integrals instead, and the reduction below would add that
        # four-center share to the fitted shares of the other ranks. What came
        # back would be a Fock matrix of neither method. Whether there are factors
        # is broadcast here, and the factors of each batch with its densities
        # below.
        factors_given = self.comm.bcast(dens_factors is not None,
                                        root=mpi_master())

        # go through batches

        dist_fabs = None
        dist_fabs_2 = None
        dist_fabs_3 = None

        batch_str = f'Processing {n_total} Fock build'
        if n_total > 1:
            batch_str += 's'
        batch_str += '...'
        self.ostream.print_info(batch_str)
        self.ostream.flush()

        if self._debug:
            self.ostream.print_info(
                '==DEBUG== batch_size: {}'.format(batch_size))
            self.ostream.print_blank()
            self.ostream.flush()

        for batch_ind in range(num_batches):

            if self._debug:
                self.ostream.print_info('==DEBUG== batch {}/{}'.format(
                    batch_ind + 1, num_batches))
                self.ostream.flush()

            dts1 = []
            dts2 = []
            dts3 = []

            batch_start = batch_size * batch_ind
            batch_end = min(batch_start + batch_size, n_total)

            if self._dft:

                # DFT

                # The exchange-correlation part of the two- and three-time
                # perturbed Fock matrices takes the first-order densities

                batch_start_first_order = batch_size_first_order * batch_ind
                batch_end_first_order = min(
                    batch_start_first_order + batch_size_first_order,
                    first_order_dens.shape(1))

                dist_den_1_batch = DistributedArray(
                    first_order_dens.
                    data[:, batch_start_first_order:batch_end_first_order],
                    self.comm,
                    distribute=False)

                for i in range(dist_den_1_batch.shape(1)):
                    v = dist_den_1_batch.get_full_vector(i)
                    if self.rank == mpi_master():
                        dts1.append(v.reshape(n_ao, n_ao))

                if mode_is_quadratic:

                    # If computing two-time perturbed Fock matrices (DFT) then
                    # include first and second-order perturbed densities

                    dist_den_2_batch = DistributedArray(
                        second_order_dens.data[:, batch_start:batch_end],
                        self.comm,
                        distribute=False)

                    for i in range(dist_den_2_batch.shape(1)):
                        v2 = dist_den_2_batch.get_full_vector(i)
                        if self.rank == mpi_master():
                            dts2.append(v2.reshape(n_ao, n_ao))

                elif mode_is_cubic:

                    # If computing three-time perturbed Fock matrices (DFT)
                    # then include first, second and third-order perturbed
                    # densities

                    batch_start_second_order = batch_size_second_order * batch_ind
                    batch_end_second_order = min(
                        batch_start_second_order + batch_size_second_order,
                        second_order_dens.shape(1))

                    dist_den_2_batch = DistributedArray(
                        second_order_dens.
                        data[:,
                             batch_start_second_order:batch_end_second_order],
                        self.comm,
                        distribute=False)

                    dist_den_3_batch = DistributedArray(
                        third_order_dens.data[:, batch_start:batch_end],
                        self.comm,
                        distribute=False)

                    for i in range(dist_den_2_batch.shape(1)):
                        v2 = dist_den_2_batch.get_full_vector(i)
                        if self.rank == mpi_master():
                            dts2.append(v2.reshape(n_ao, n_ao))

                    for i in range(dist_den_3_batch.shape(1)):
                        v3 = dist_den_3_batch.get_full_vector(i)
                        if self.rank == mpi_master():
                            dts3.append(v3.reshape(n_ao, n_ao))

            else:

                # Hartree-Fock

                if mode_is_quadratic:

                    # If computing two-time perturbed Fock matrices at HF level
                    # only second-order perturbed densities are needed

                    dist_den_2_batch = DistributedArray(
                        second_order_dens.data[:, batch_start:batch_end],
                        self.comm,
                        distribute=False)

                    for i in range(dist_den_2_batch.shape(1)):
                        v2 = dist_den_2_batch.get_full_vector(i)
                        if self.rank == mpi_master():
                            dts2.append(v2.reshape(n_ao, n_ao))

                elif mode_is_cubic:

                    # If computing three-time perturbed Fock matrices at HF
                    # level only third-order perturbed densities are needed

                    dist_den_3_batch = DistributedArray(
                        third_order_dens.data[:, batch_start:batch_end],
                        self.comm,
                        distribute=False)

                    for i in range(dist_den_3_batch.shape(1)):
                        v3 = dist_den_3_batch.get_full_vector(i)
                        if self.rank == mpi_master():
                            dts3.append(v3.reshape(n_ao, n_ao))

            # broadcast densities

            if self.rank == mpi_master():
                num_dts1, num_dts2, num_dts3 = len(dts1), len(dts2), len(dts3)
            else:
                num_dts1, num_dts2, num_dts3 = None, None, None

            num_dts1, num_dts2, num_dts3 = self.comm.bcast(
                (num_dts1, num_dts2, num_dts3), root=mpi_master())

            if self.rank != mpi_master():
                dts1 = [None for x in range(num_dts1)]
                dts2 = [None for x in range(num_dts2)]
                dts3 = [None for x in range(num_dts3)]

            for idx in range(num_dts1):
                dts1[idx] = self.comm.bcast(dts1[idx], root=mpi_master())
            for idx in range(num_dts2):
                dts2[idx] = self.comm.bcast(dts2[idx], root=mpi_master())
            for idx in range(num_dts3):
                dts3[idx] = self.comm.bcast(dts3[idx], root=mpi_master())

            # The factors of this batch and not of the whole set, cut from
            # the same columns as the densities above.
            batch_factors = None

            if factors_given:
                if self.rank == mpi_master():
                    batch_factors = self._slice_batch_factors(
                        dens_factors, batch_ind, batch_start, batch_end,
                        batch_size_second_order, second_order_dens)

                batch_factors = self.comm.bcast(batch_factors,
                                                root=mpi_master())

            if self._dft:
                if mode_is_quadratic:
                    dts_for_fock = dts2
                elif mode_is_cubic:
                    dts_for_fock = dts2 + dts3
            else:
                if mode_is_quadratic:
                    dts_for_fock = dts2
                elif mode_is_cubic:
                    dts_for_fock = dts3

            thresh_int = int(-math.log10(self.eri_thresh))

            # set Fock type (including scaling factor)

            fock_type = '2jk'
            fock_k_factor = 1.0
            if self._dft:
                if self.xcfun.is_hybrid():
                    fock_type = '2jkx'
                    fock_k_factor = self.xcfun.get_frac_exact_exchange()
                else:
                    fock_type = 'j'
                    fock_k_factor = 0.0

            # further determine fock_k_factor, erf_k_coef and omega
            need_omega = (self._dft and self.xcfun.is_range_separated())
            if need_omega:
                fock_k_factor = (self.xcfun.get_rs_alpha() +
                                 self.xcfun.get_rs_beta())
                erf_k_coef = -self.xcfun.get_rs_beta()
                omega = self.xcfun.get_rs_omega()
            else:
                erf_k_coef, omega = None, None

            t0 = tm.time()

            # compute HF contribution to perturbed Fock matrices

            fock_arrays = []

            # The resolution of the identity takes the whole batch at once, as
            # the shared factor is transformed once for all of it, so it
            # replaces the loop rather than sitting inside it.
            #
            # The factors are a tuple or a dictionary of two sets (see
            # _slice_batch_factors).
            factors_are_split = isinstance(batch_factors, dict)

            # The SIMD Coulomb-only driver takes the whole batch too: every
            # density is fitted against the same integrals, and the right-hand
            # sides of the fittings are gathered and reduced in one collective
            # rather than one for each density.
            use_ri_coulomb = (self._uses_ri_coulomb() and fock_type == 'j')

            use_ri_jk = (self._uses_ri_jk() and fock_type != 'j' and
                         batch_factors is not None and
                         (mode_is_quadratic or mode_is_cubic))

            # A hybrid range-separated functional has its attenuated exchange
            # subtracted inside the same call, in the same pass over the
            # auxiliary basis. The four-center correction further down is not
            # reached for this path at all: it sits inside the loop over the
            # densities, and that loop runs zero times here. The coefficient is
            # passed to every one of the calls below, as a batch which took it in
            # one group and not another would be missing the long-range term of
            # half its densities and say nothing about it.
            erf_k_factor = erf_k_coef if need_omega else 0.0

            if use_ri_coulomb:
                fock_arrays = ri_j_coulomb_matrices(
                    self, dts_for_fock, self.comm)

            elif use_ri_jk:
                if not factors_are_split:
                    fock_arrays = ri_jk_fock_matrices(
                        self, ao_basis, batch_factors, fock_k_factor,
                        erf_k_factor)
                else:
                    # The two groups in the order dts_for_fock puts them,
                    # the two-time densities first. They are built apart because
                    # they are block diagonal where the three-time ones live
                    # between the occupied orbitals and the virtual ones, and a
                    # Fock matrix does not depend on the densities beside it, so
                    # two batches laid end to end are the batch.
                    fock_arrays = []

                    second = batch_factors.get('second')

                    if second is not None:
                        fock_arrays += ri_jk_fock_matrices(
                            self, ao_basis, second, fock_k_factor,
                            erf_k_factor)

                    fock_arrays += ri_jk_fock_matrices(
                        self, ao_basis, batch_factors['third'],
                        fock_k_factor, erf_k_factor)

            for idx in range(0 if (use_ri_jk or use_ri_coulomb) else len(dts_for_fock)):
                if self.ri_coulomb:
                    assert_msg_critical(
                        fock_type == 'j',
                        f'{type(self).__name__}: RI is only applicable to pure ' +
                        'DFT functional'
                    )

                den_mat = make_matrix(ao_basis, mat_t.general)
                den_mat.set_values(dts_for_fock[idx])

                fock_mat = fock_drv.compute(screening, den_mat, fock_type,
                                            fock_k_factor, 0.0, thresh_int)

                fock_np = fock_mat.to_numpy()
                fock_mat = Matrix()

                if fock_type == 'j':
                    # for pure functional
                    fock_np *= 2.0

                if need_omega:
                    # for range-separated functional
                    fock_mat = fock_drv.compute(screening, den_mat, 'kx_rs',
                                                erf_k_coef, omega, thresh_int)

                    fock_np -= fock_mat.to_numpy()
                    fock_mat = Matrix()

                fock_arrays.append(fock_np)

            if profiler is not None:
                profiler.add_timing_info('FockERI', tm.time() - t0)

            if self._dft:
                t0 = tm.time()

                xc_drv = XCIntegrator()

                if self.xc_screening_threshold is not None:
                    xc_drv.set_screening_threshold(
                        self.xc_screening_threshold)

                molgrid = dft_dict['molgrid']
                gs_density = dft_dict['gs_density']

                if mode_is_quadratic:
                    # Compute XC contribution to two-time transformed Fock matrices
                    xc_drv.integrate_kxc_fock(fock_arrays, molecule, ao_basis,
                                              dts1, dts2, gs_density, molgrid,
                                              self.xcfun.get_func_label(), mode)
                elif mode_is_cubic:
                    # Compute XC contribution to three-time transformed Fock matrices
                    xc_drv.integrate_kxclxc_fock(fock_arrays, molecule,
                                                 ao_basis, dts1, dts2, dts3,
                                                 gs_density, molgrid,
                                                 self.xcfun.get_func_label(),
                                                 mode)

                if profiler is not None:
                    profiler.add_timing_info('FockXC', tm.time() - t0)

            for idx in range(len(fock_arrays)):
                fock_arrays[idx] = self.comm.reduce(fock_arrays[idx],
                                                    root=mpi_master())

            # AO-to-MO transformation

            t0 = tm.time()

            if self.rank == mpi_master():
                nfocks = len(fock_arrays)
                fock_mo = np.zeros((norb**2, nfocks))
                for i in range(nfocks):
                    fock_mo[:, i] = self.ao2mo(mo, fock_arrays[i].T).reshape(-1)
            else:
                fock_mo = None

            if profiler is not None:
                profiler.add_timing_info('AOtoMO', tm.time() - t0)

            # keep track of Fock matrices

            if self._dft and mode_is_cubic:
                if self.rank == mpi_master():
                    fock_mo_2 = fock_mo[:, :len(dts2)].copy()
                    fock_mo_3 = fock_mo[:, len(dts2):].copy()
                else:
                    fock_mo_2 = None
                    fock_mo_3 = None

                dist_fock_mo_2 = DistributedArray(fock_mo_2, self.comm)
                dist_fock_mo_3 = DistributedArray(fock_mo_3, self.comm)

                if dist_fabs_2 is None:
                    dist_fabs_2 = DistributedArray(dist_fock_mo_2.data,
                                                   self.comm,
                                                   distribute=False)
                else:
                    dist_fabs_2.append(dist_fock_mo_2, axis=1)

                if dist_fabs_3 is None:
                    dist_fabs_3 = DistributedArray(dist_fock_mo_3.data,
                                                   self.comm,
                                                   distribute=False)
                else:
                    dist_fabs_3.append(dist_fock_mo_3, axis=1)

            else:
                dist_fock_mo = DistributedArray(fock_mo, self.comm)

                if dist_fabs is None:
                    dist_fabs = DistributedArray(dist_fock_mo.data,
                                                 self.comm,
                                                 distribute=False)
                else:
                    dist_fabs.append(dist_fock_mo, axis=1)

        if self._dft and mode_is_cubic:
            dist_fabs = DistributedArray(dist_fabs_2.data,
                                         self.comm,
                                         distribute=False)
            dist_fabs.append(dist_fabs_3, axis=1)

        self.ostream.print_blank()

        return dist_fabs

    @staticmethod
    def flip_yz(X):
        """
        This method takes a first-order response vector with a given sign of
        the frequency and returns the first-order response vector with reversed
        frequency argument.

        :param X:
            A response vector N(ω,x) = (Z,-Y^*)

        :return:
            A response vector with reversed optical frequency N(-ω,x) =
            (Y,-Z^*)
        """

        if X.ndim == 1:
            if X.dtype == np.dtype('complex128'):
                new_yz = np.zeros_like(X)
                half_len = X.shape[0] // 2
                new_yz[:half_len] = -X.real[half_len:] + 1j * X.imag[half_len:]
                new_yz[half_len:] = -X.real[:half_len] + 1j * X.imag[:half_len]
                return new_yz

            elif X.dtype == np.dtype('float64'):
                new_yz = np.zeros_like(X)
                half_len = X.shape[0] // 2
                new_yz[:half_len] = -X[half_len:]
                new_yz[half_len:] = -X[:half_len]
                return new_yz

        return None

    def _print_fock_header(self):
        """
        Prints header for Fock computation.
        """

        title = 'Fock Matrix Computation'
        self.ostream.print_header(title)
        self.ostream.print_header('=' * (len(title) + 2))
        self.ostream.print_blank()
        self.ostream.flush()

    def _print_fock_time(self, time):
        """
        Prints time for Fock computation.

        :param time:
            Total time to compute Fock matrices
        """

        cur_str = 'Time spent in Fock matrices: {:.2f} sec'.format(time)
        self.ostream.print_info(cur_str)
        self.ostream.print_blank()
        self.ostream.flush()

    def _print_header(self, title):
        """
        Prints nonlinear solver setup header to output stream.

        :param title:
            The title.
        """

        self.ostream.print_blank()

        self.ostream.print_header(title)
        self.ostream.print_header('=' * (len(title) + 2))
        self.ostream.print_blank()

        width = 60

        cur_str = 'ERI Screening Threshold         : {:.1e}'.format(
            self.eri_thresh)
        self.ostream.print_header(cur_str.ljust(width))
        cur_str = 'Convergence Threshold           : {:.1e}'.format(
            self.conv_thresh)
        self.ostream.print_header(cur_str.ljust(width))
        cur_str = 'Max. Number of Iterations       : {:d}'.format(self.max_iter)
        self.ostream.print_header(cur_str.ljust(width))
        # damping is set by the derived classes which have it.
        damping = getattr(self, 'damping', None)
        if damping is not None:
            cur_str = 'Damping Parameter               : {:.6e}'.format(
                damping)
            self.ostream.print_header(cur_str.ljust(width))

        if self._dft:
            cur_str = 'Exchange-Correlation Functional : '
            cur_str += self.xcfun.get_func_label().upper()
            self.ostream.print_header(cur_str.ljust(width))
            grid_level = (get_default_grid_level(self.xcfun)
                          if self.grid_level is None else self.grid_level)
            cur_str = 'Molecular Grid Level            : ' + str(grid_level)
            self.ostream.print_header(cur_str.ljust(width))

        self.ostream.print_blank()
        self.ostream.flush()

    def _s4(self, k1, k2, k3, D, nocc, norb):
        """
        Used for the contraction of the S[4] tensor with three response vectors

        :param k1:
            A response matrix
        :param k2:
            A response matrix
        :param k3:
            A response matrix
        :param D:
            A density matrix
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The number of total orbitals

        :return:
            The contraction of S[4] for S[4] dict
        """

        S4_123 = self._s4_contract(k1, k2, k3, D, nocc, norb)
        S4_132 = self._s4_contract(k1, k3, k2, D, nocc, norb)

        return S4_123 + S4_132

    def _s4_contract(self, k1, k2, k3, D, nocc, norb):
        """
        Returns the contraction of the S[4] tensor

        :param k1:
            A response matrix
        :param k2:
            A response matrix
        :param k3:
            A response matrix
        :param D:
            A density matrix
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The number of total orbitals

        :return:
            The contraction of S[4] for S[4] dict
        """

        S4N1N2N3 = self.commut(self.commut(k3, self.commut(k2, k1)), D.T)
        S4N1N2N3_c = self.complex_lrmat2vec(S4N1N2N3, nocc, norb)
        return (2. / 6) * S4N1N2N3_c

    @staticmethod
    def flip_xy(X):
        """
        Swaps upper and lower parts of a response vector.

        :param X:
            A response vector v = (Z,-Y^*)

        :return:
            A response vector of the form v' = (-Y^*,Z)
        """

        if X.ndim == 1:
            new_xy = np.zeros_like(X)
            half_len = X.shape[0] // 2
            new_xy[:half_len] = X[half_len:]
            new_xy[half_len:] = X[:half_len]
            return new_xy

        return None

    def _s4_for_r4(self, k1, k2, k3, D, nocc, norb):
        """
        Returns the contraction of S[4] for the contraction of R[4]

        :param k1:
            A response matrix
        :param k2:
            A response matrix
        :param k3:
            A response matrix
        :param D:
            A density matrix
        :param nocc:
            The number of occupied orbitals
        :param norb:
            The number of total orbitals

        :return:
            The contraction of S[4] for the contraction of R[4]
        """

        S4_123 = self._s4_contract(k1, k2, k3, D, nocc, norb)

        return S4_123

    def _collect_vectors_in_columns(self, sendbuf, root=mpi_master()):
        """
        Collects vectors into 2d array (column-wise).

        :param sendbuf:
            The 2d array containing the vector segments in columns.
        :param root:
            The rank which receives the full vectors.

        :return:
            A 2d array containing the full vectors in columns on the root rank,
            None on the other ranks.
        """

        counts = self.comm.gather(sendbuf.size, root=root)
        if self.rank == root:
            displacements = [sum(counts[:p]) for p in range(self.nodes)]
            recvbuf = np.zeros(sum(counts), dtype=sendbuf.dtype).reshape(
                -1, sendbuf.shape[1])
        else:
            displacements = None
            recvbuf = None

        if sendbuf.dtype == np.dtype('float64'):
            mpi_data_type = MPI.DOUBLE
        elif sendbuf.dtype == np.dtype('complex128'):
            mpi_data_type = MPI.C_DOUBLE_COMPLEX

        self.comm.Gatherv(sendbuf,
                          [recvbuf, counts, displacements, mpi_data_type],
                          root=root)

        return recvbuf

    @staticmethod
    def ao2mo(mo, A):
        """
        Transforms a matrix to the molecular orbital basis.

        :param mo:
            The molecular orbital coefficients matrix
        :param A:
            The matrix in AO basis that is converted to MO basis

        :return:
            The matrix in MO basis
        """

        return np.linalg.multi_dot([mo.T, A, mo])

    @staticmethod
    def commut_mo_density(A, nocc):
        """
        Commutes matrix A and MO density

        :param A:
            Matrix A.
        :param nocc:
            Number of occupied orbitals.

        :return:
            A D_mo - D_mo A
        """

        # | 0    -A_ov |
        # | A_vo  0    |

        mat = np.zeros(A.shape, dtype=A.dtype)
        mat[:nocc, nocc:] = -A[:nocc, nocc:]
        mat[nocc:, :nocc] = A[nocc:, :nocc]

        return mat

    @staticmethod
    def commut(A, B):
        """
        Commutes two matrices A and B

        :param A:
            Matrix A.
        :param B:
            Matrix B.

        :return:
            AB - BA
        """

        return np.matmul(A, B) - np.matmul(B, A)

    def _x3_contract(self, k1, k2, X, D, nocc, norb):
        """
        Contracts the generalized dipole gradient tensor of rank 3 with two
        first-order response matrices. X[3]N1N2 = (1/2)[[k2,[k1,X]],D.T]

        :param k1:
            First-order response matrix
        :param k2:
            First-order response matrix
        :param X:
            Dipole integral matrix
        :param D:
            Density matrix
        :param nocc:
            Number of occupied orbitals
        :param norb:
            Number of total orbitals

        :return:
            Returns a matrix
        """

        X3NxNy = self.commut(self.commut(k2, self.commut(k1, X)), D.T)
        X3NxNy_c = self.complex_lrmat2vec(X3NxNy, nocc, norb)
        return (1. / 2) * X3NxNy_c

    def _x2_contract(self, k, X, D, nocc, norb):
        """
        Contracts the generalized dipole gradient tensor of rank 2 with a
        second-order response matrix. X[2]N1 = [[k1,X],D.T]

        :param k:
            Response vector in matrix representation
        :param X:
            Property operator in matrix representation
        :param D:
            Density matrix
        :param nocc:
            Number of occupied orbitals
        :param norb:
            Number of total orbitals

        :return:
            Returns a matrix
        """

        XNx = self.commut(self.commut(k, X), D.T)
        X2Nx_c = self.complex_lrmat2vec(XNx, nocc, norb)
        return X2Nx_c

    def _a2_contract(self, k, A, D, nocc, norb):
        """
        Contracts the generalized dipole gradient tensor of rank 2 with a
        second-order response matrix. A[2]N1 = -(1 / 2)[[k1,A],D.T]

        Note that the sign needs further investigation.

        :param k:
            Response vector in matrix representation
        :param A:
            Property operator in matrix representation
        :param D:
            Density matrix
        :param nocc:
            Number of occupied orbitals
        :param norb:
            Number of total orbitals

        :return:
            Returns a matrix
        """

        ANx = self.commut(self.commut(k.T, A), D.T)
        A2Nx_c = self.complex_lrmat2vec(ANx, nocc, norb)
        return -(1. / 2) * A2Nx_c

    def _a3_contract(self, k1, k2, A, D, nocc, norb):
        """
        Contracts the generalized dipole gradient tensor of rank 3 with two
        first-order response matrices. A[3]N1N2 = -(1/6)[[k2,[k1,A]],D.T]

        :param k1:
            First-order response matrix
        :param k2:
            First-order response matrix
        :param A:
            A dipole integral matrix
        :param D:
            Density matrix
        :param nocc:
            Number of occupied orbitals
        :param norb:
            Number of total orbitals

        :return:
            Returns a matrix
        """

        A3NxNy = self.commut(self.commut(k2.T, self.commut(k1.T, A)), D.T)
        A3NxNy_c = self.complex_lrmat2vec(A3NxNy, nocc, norb)
        return -(1. / 6) * A3NxNy_c

    def _zi(self, kB, kC, kD, Fc, Fd, Fbc, F0):
        """
        Returns a matrix used for the E[4] contraction

        :param kB:
            First-order response matrix
        :param kC:
            First-order response matrix
        :param kD:
            First-order response matrix
        :param Fc:
            First-order perturbed Fock matrix
        :param Fd:
            First-order perturbed Fock matrix
        :param Fbc:
            Second-order perturbed Fock matrix
        :param F0:
            SCF Fock matrix

        :return:
            Returns a matrix
        """
        M1 = self.commut(kC, self.commut(kD, F0) + 3 * Fd)
        M2 = self.commut(kD, self.commut(kC, F0) + 3 * Fc)

        return (self.commut(kB, M1 + M2 + 3 * Fbc))

    @staticmethod
    def anti_sym(vec):
        """
        Returns an antisymmetrized vector

        :param vec:
            The vector to be antisymmetrized

        :return:
            An antisymmetrized vector
        """

        if vec.ndim == 1:
            new_vec = np.zeros_like(vec)
            half_len = vec.shape[0] // 2
            new_vec[:half_len] = vec[:half_len]
            new_vec[half_len:] = -vec[half_len:]
            return new_vec

        return None

    def _xi(self, kA, kB, Fa, Fb, F0):
        """
        Returns a matrix used for the E[3] contraction

        :param kA:
            First-order response matrix
        :param kB:
            First-order response matrix
        :param Fa:
            First-order perturbed Fock matrix
        :param Fb:
            First-order perturbed Fock matrix
        :param F0:
            SCF Fock matrix

        :return:
            Returns a matrix
        """

        return 0.5 * (self.commut(kA,
                                  self.commut(kB, F0) + 2 * Fb) +
                      self.commut(kB,
                                  self.commut(kA, F0) + 2 * Fa))

    @staticmethod
    def complex_lrvec2mat(vec, nocc, norb):
        """
        Converts complex vector to matrix.

        :param vec:
            The complex vector.
        :param nocc:
            Number of occupied orbitals.
        :param norb:
            Number of orbitals.

        :return:
            The complex matrix.
        """

        return (LinearSolver.lrvec2mat(vec.real, nocc, norb) +
                1j * LinearSolver.lrvec2mat(vec.imag, nocc, norb))

    @staticmethod
    def complex_lrmat2vec(mat, nocc, norb):
        """
        Converts complex matrix to vector.

        :param mat:
            The complex matrix.
        :param nocc:
            Number of occupied orbitals.
        :param norb:
            Number of orbitals.

        :return:
            The complex vector.
        """

        return (LinearSolver.lrmat2vec(mat.real, nocc, norb) +
                1j * LinearSolver.lrmat2vec(mat.imag, nocc, norb))

    @staticmethod
    def is_imag(op):
        """
        Checks if an operator is imaginary.

        :param op:
            The operator.

        :return:
            True if operator is imaginary, False otherwise
        """

        return op in [
            'linear momentum',
            'linear_momentum',
            'angular momentum',
            'angular_momentum',
            'magnetic dipole',
            'magnetic_dipole',
        ]

    @staticmethod
    def is_quadrupole(op):
        """
        Checks if an operator is quadrupole.

        :param op:
            The operator.

        :return:
            True if operator is quadrupole, False otherwise
        """

        return op in [
            'quadrupole',
            'electric quadrupole',
            'electric_quadrupole',
        ]

    def is_valid_component(self, comp, op):
        """
        Checks if a component is valid.

        :param comp:
            The component.
        :param op:
            The operator.

        :return:
            True if component is valid, False otherwise
        """

        if self.is_quadrupole(op):
            return comp in ['xx', 'xy', 'xz', 'yy', 'yz', 'zz']
        else:
            return comp in ['x', 'y', 'z']
