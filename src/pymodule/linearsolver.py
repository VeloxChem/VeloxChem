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

from mpi4py import MPI
from pathlib import Path
from datetime import datetime
import numpy as np
import time as tm
import math
import sys
import h5py

from .veloxchemlib import T4CScreener
from .veloxchemlib import release_free_memory
from .veloxchemlib import MolecularGrid, XCIntegrator
from .veloxchemlib import mpi_master, hartree_in_ev
from .veloxchemlib import rotatory_strength_in_cgs
from .veloxchemlib import make_matrix, mat_t
from .matrix import Matrix
from .distributedarray import DistributedArray
from .subcommunicators import SubCommunicators
from .riresponse import print_ri_memory_check
from .riresponse import check_ri_jk_not_lent
from .riresponse import release_ri_jk
from .riresponse import release_ri_j
from .rijkresponse import initialize_ri_jk
from .rijkresponse import ri_jk_fock_matrices
from .rijkresponse import ri_jk_exchange_matrices
from .rijkresponse import ri_jk_fock_matrices_unrestricted
from .rijresponse import initialize_ri_j
from .rijresponse import ri_j_coulomb_matrices
from .rijresponse import ri_j_coulomb_matrices_unrestricted
from .fockdriver import FockDriver
from .griddriver import GridDriver
from .molecularorbitals import MolecularOrbitals, molorb
from .visualizationdriver import VisualizationDriver
from .oneeints import (compute_electric_dipole_integrals,
                       compute_quadrupole_integrals,
                       compute_linear_momentum_integrals,
                       compute_angular_momentum_integrals)
from .sanitychecks import (dft_and_ri_sanity_check, pe_sanity_check,
                           solvation_model_sanity_check,
                           gostshyp_sanity_check,
                           environment_compatibility_sanity_check)
from .errorhandler import assert_msg_critical
from .fikaembedding import fika_embedding_text
from .inputparser import (parse_input, print_keywords, print_attributes,
                          get_random_string_parallel, unparse_input,
                          write_unparsed_input_to_hdf5,
                          read_unparsed_input_from_hdf5)
from .dftutils import (get_default_grid_level, get_optimal_grid_box_size,
                       print_xc_reference, get_response_fock_xc_density_memory,
                       get_response_fock_xc_call_memory)
from .checkpoint import write_rsp_hdf5
from .batchsize import get_four_center_batch_size
from .batchsize import get_ri_batch_size
from .batchsize import get_ri_density_memory
from .batchsize import get_number_of_batches
from .cpcmdriver import CpcmDriver
from .gostshypdriver import GostshypDriver

# The n_ao by n_ao matrices _e2n_half_size_single_comm holds on the master for
# each density of a batch while it splits the Fock matrices: the density (dks),
# the trial vector matrix (kns), the Fock matrix of the build, and, for a
# general trial vector, the gerade and ungerade parts of the Fock matrix
# (raw_fock_ger, raw_fock_ung) and of the trial vector matrix (raw_kns_ger,
# raw_kns_ung). _e2n_half_size_single_comm_unrestricted holds these per spin.
_RI_BATCH_MATRICES = 7
_RI_BATCH_MATRICES_UNRESTRICTED = 14


class LinearSolver:
    """
    Implements linear solver.

    :param comm:
        The MPI communicator.
    :param ostream:
        The output stream.

    Instance variables
        - eri_thresh: The electron repulsion integrals screening threshold.
        - batch_size: The batch size for computation of Fock matrices, None
          to derive it from the free memory.
        - ri: The flag for using the resolution of the identity.
        - ri_coulomb: Whether RI-J is used, set from ri and the functional.
        - ri_jk: Whether RI-JK is used, set from ri and the functional.
        - ri_auxiliary_basis: The RI auxiliary basis set, None for the
          default of the RI kind.
        - ri_metric_threshold: The linear dependence threshold of the RI-JK
          metric.
        - ri_memory_budget: The memory per rank in GB the response's RI
          driver may hold, None to derive it from the free memory.
        - xcfun: The XC functional.
        - grid_level: The accuracy level of DFT grid.
        - xc_screening_threshold: The value a basis function must reach over a
          grid box to be kept for it.
        - potfile: The potential file for polarizable embedding.
        - embedding: The dictionary of the fika embedding settings.
        - pe_options: The options of the @pe input group, which set the
          settings of the fika embedding formed from potfile
          (fika_settings_from_input); emptied once they are applied.
        - electric_field: The static electric field.
        - solvation_model: The solvation model (C-PCM), None for none.
        - non_equilibrium_solv: The flag for using the optical dielectric
          constant in the C-PCM response.
        - cpcm_drv: The C-PCM driver, set by compute.
        - cpcm_epsilon: The dielectric constant of the solvent (C-PCM).
        - cpcm_optical_epsilon: The optical dielectric constant of the solvent
          (C-PCM).
        - cpcm_grid_per_sphere: The numbers of C-PCM grid points per sphere,
          for non-hydrogen and hydrogen atoms.
        - cpcm_cg_thresh: The threshold for solving the C-PCM charges.
        - cpcm_x: The parameter of the C-PCM scaling function.
        - cpcm_radii_scaling: The scaling factor of the C-PCM vdW radii.
        - cpcm_custom_vdw_radii: The custom vdW radii for C-PCM.
        - pressure: The applied hydrostatic pressure.
        - pressure_units: The units of the applied pressure.
        - gostshyp_num_lebedev_points: The number of Lebedev points per van
          der Waals sphere.
        - gostshyp_tssf: The tessellation sphere scaling factor.
        - gostshyp_discretization: The surface discretization method.
        - gostshyp_switching_thresh: The (I)SWIG switching function threshold.
        - gostshyp_r_ext: The extension radius for the outer cavity
          correction in angstrom.
        - gostshyp_tco_tol: The screening threshold for three-center overlap
          integrals.
        - conv_thresh: The convergence threshold for the solver.
        - max_iter: The maximum number of solver iterations.
        - norm_thresh: The norm threshold for a vector to be considered a zero
          vector.
        - lindep_thresh: The threshold for removing linear dependence in the
          trial vectors.
        - restart: The flag for restarting from checkpoint file.
        - checkpoint_file: The name of checkpoint file.
        - force_checkpoint: The flag for writing checkpoint every iteration.
        - save_solutions: The flag for writing the solution vectors to the
          results file.
        - timing: The flag for printing timing information.
        - profiling: The flag for printing profiling information.
        - memory_profiling: The flag for printing memory usage.
        - memory_tracing: The flag for tracing memory allocation.
        - print_level: The verbosity level (1-3).
        - program_end_time: The end time of the program.
        - filename: The base name of output files.
        - nonlinear: The flag for running linear solver in nonlinear response.
        - serial_ratio: The serial ratio as in Amdahl's law, for choosing the
          size of the subcommunicators.
        - use_subcomms: The flag for building Fock matrices on
          subcommunicators.

        The ``comm``, ``rank``, ``nodes`` (``nnodes``), ``ostream`` and
        ``is_converged`` properties provide read-only access to solver state.
        The distributed trial vectors, sigma vectors and Fock matrices in MO
        are held in ``_dist_bger``, ``_dist_bung``, ``_dist_e2bger``,
        ``_dist_e2bung``, ``_dist_fock_ger`` and ``_dist_fock_ung``.
    """

    # The attributes a deepcopy leaves as the constructor sets them: the SIMD
    # RI drivers, which cannot be copied in Python, the description of the
    # RI-JK B vectors, and whether they are lent or borrowed
    # (riresponse.lend_ri). Read by the __deepcopy__ of the eigensolver bases.
    _ri_not_copied = ('_ri_drv', '_ri_jk_drv', '_ri_jk_response_drv',
                      '_ri_jk_aux_basis', '_ri_jk_memory', '_ri_jk_lent',
                      '_ri_jk_borrowing')

    def __init__(self, comm, ostream):
        """
        Initializes linear solver to default setup.
        """

        # ERI settings
        self.eri_thresh = 1.0e-15
        self.batch_size = None

        # RI
        self.ri = True
        # Not input keywords: dft_and_ri_sanity_check sets them from ri and the
        # functional (in update_settings and compute), and compute takes ri
        # from the SCF results (scf_results_sanity_check).
        self.ri_coulomb = False
        self.ri_jk = False
        # None takes the default of the RI kind used
        # (sanitychecks.get_ri_auxiliary_basis).
        self.ri_auxiliary_basis = None
        self.ri_metric_threshold = 1.0e-12
        self._ri_drv = None

        # Whether the SCF fell back from RI to the four-center integrals (for
        # memory or, with RI-JK, for the number of atoms); read from the SCF
        # results. ri, ri_coulomb and ri_jk are left as set.
        self._ri_fallback = False

        # Whether the SCF used RI whatever memory it needs (ScfDriver.force_ri);
        # read from the SCF results, and the response then does the same.
        self._force_ri = False

        # The memory in GB the SIMD RI driver of a rank may hold; None takes
        # the free memory less the reserves. Not an input keyword, as for the
        # gradient's budget; the SCF's ri_memory_budget is not passed on.
        self.ri_memory_budget = None

        # Whether this response fell back from RI to the four-center integrals
        # for its own lack of memory, and the memory the build was checked
        # with. RI-JK decides with the B vectors at the start of each
        # calculation and lends the decision with them (riresponse.lend_ri);
        # RI-J decides again whenever it forms its integrals.
        self._ri_jk_fallback = False
        self._ri_jk_memory = None
        self._ri_j_fallback = False
        self._ri_j_memory = None

        # Whether this solver's RI-JK B vectors are lent to a solver it drives,
        # or borrowed from the driver that drives it, for one compute
        # (riresponse.lend_ri).
        self._ri_jk_lent = False
        self._ri_jk_borrowing = False

        # The RI-JK B vectors, their response driver and auxiliary basis
        # (rijkresponse.initialize_ri_jk, which refuses an auxiliary basis
        # that is not a jkfit one).
        self._ri_jk_drv = None
        self._ri_jk_response_drv = None
        self._ri_jk_aux_basis = None

        # dft
        self.xcfun = None
        self.grid_level = None
        self.xc_screening_threshold = None
        self._dft = False

        # polarizable embedding
        self.potfile = None
        self.pe_options = {}
        self._pe = False
        self.embedding = None
        self._embedding_drv = None

        # static electric field
        self.electric_field = None

        # solvation model
        self.solvation_model = None
        self.non_equilibrium_solv = True

        # C-PCM setup
        self._cpcm = False
        self.cpcm_drv = None
        self.cpcm_epsilon = 78.39
        self.cpcm_optical_epsilon = 1.777849
        self.cpcm_grid_per_sphere = (194, 110)
        self.cpcm_cg_thresh = 1.0e-8
        self.cpcm_x = 0
        self.cpcm_radii_scaling = 1.2
        self.cpcm_custom_vdw_radii = None

        # gostshyp setup
        self._gostshyp = False
        self._gostshyp_drv = None
        self.pressure = 0.0
        self.pressure_units = 'MPa'
        self.gostshyp_num_lebedev_points = 110
        self.gostshyp_tssf = 1.2
        self.gostshyp_discretization = 'swig'
        self.gostshyp_switching_thresh = 1.0e-8
        self.gostshyp_r_ext = 0.25
        self.gostshyp_tco_tol = 1.0e-14
        self._gostshyp_tess_info = None
        self._gostshyp_gs_density = None

        # solver setup
        self.conv_thresh = 1.0e-4
        self.max_iter = 150
        self.norm_thresh = None
        self.lindep_thresh = None
        self._cur_iter = 0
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
        self.force_checkpoint = False
        self.save_solutions = True

        # timing and profiling
        self.timing = False
        self.profiling = False
        self.memory_profiling = False
        self.memory_tracing = False

        # verbosity of output (1-3)
        self.print_level = 1

        # program end time for graceful exit
        self.program_end_time = None

        # filename
        self.filename = None

        # distributed arrays
        self._dist_bger = None
        self._dist_bung = None
        self._dist_e2bger = None
        self._dist_e2bung = None

        # nonlinear flag and distributed Fock matrices
        self.nonlinear = False
        self._dist_fock_ger = None
        self._dist_fock_ung = None

        self._debug = False
        self._block_size_factor = 8
        self._xcfun_ldstaging = 1024

        # serial ratio as in Amdahl's law for estimating parallel efficiency
        self.serial_ratio = 0.05
        self.use_subcomms = False

        # input keywords
        self._input_keywords = {
            'response': {
                'eri_thresh': ('float', 'ERI screening threshold'),
                'xc_screening_threshold':
                    ('float', 'value a basis function must reach over a grid '
                     'box to be kept for it'),
                'batch_size': ('int', 'batch size for Fock build'),
                'conv_thresh': ('float', 'convergence threshold'),
                'max_iter': ('int', 'maximum number of iterations'),
                'norm_thresh': ('float', 'norm threshold for adding vector'),
                'lindep_thresh': ('float', 'threshold for linear dependence'),
                'serial_ratio': ('float', 'serial ratio as in Amdahl\'s law'),
                'use_subcomms': ('bool', 'use subcommunicators for Fock build'),
                'restart': ('bool', 'restart from checkpoint file'),
                'filename': ('str', 'base name of output files'),
                'checkpoint_file': ('str', 'name of checkpoint file'),
                'force_checkpoint':
                    ('bool', 'flag for writing checkpoint every iteration'),
                'save_solutions': ('bool', 'save solutions to file'),
                'timing': ('bool', 'print timing information'),
                'profiling': ('bool', 'print profiling information'),
                'memory_profiling': ('bool', 'print memory usage'),
                'memory_tracing': ('bool', 'trace memory allocation'),
                'print_level': ('int', 'verbosity of output (1-3)'),
                '_debug': ('bool', 'print debug info'),
                '_block_size_factor': ('int', 'block size factor for ERI'),
                'non_equilibrium_solv':
                    ('bool',
                     'toggle use of non-equilibrium solvation for response'),
            },
            'method_settings': {
                'ri': ('bool', 'use RI approximation'),
                'ri_auxiliary_basis': ('str', 'RI auxiliary basis set'),
                'xcfun': ('str_upper', 'exchange-correlation functional'),
                'grid_level': ('int', 'accuracy level of DFT grid'),
                'potfile': ('str', 'potential file for polarizable embedding'),
                'electric_field': ('seq_fixed', 'static electric field'),
                'solvation_model': ('str', 'solvation model'),
                'cpcm_grid_per_sphere':
                    ('seq_fixed_int', 'number of C-PCM grid points per sphere'),
                'cpcm_cg_thresh':
                    ('float', 'threshold for solving C-PCM charges'),
                'cpcm_epsilon':
                    ('float', 'dielectric constant of solvent (C-PCM)'),
                'cpcm_optical_epsilon':
                    ('float', 'optical dielectric constant of solvent (C-PCM)'),
                'cpcm_radii_scaling':
                    ('float', 'scaling factor for C-PCM vdW radii'),
                'cpcm_x': ('float', 'parameter for scaling function (C-PCM)'),
                'cpcm_custom_vdw_radii':
                    ('seq_fixed_str', 'custom vdw radii for C-PCM'),
                'pressure': ('float', 'applied hydrostatic pressure'),
                'pressure_units': ('str', 'units of the applied pressure'),
                'gostshyp_num_lebedev_points': ('int', 'number of grid points per sphere'),
                'gostshyp_tssf': ('float', 'tessellation sphere scaling factor'),
                'gostshyp_discretization': ('str', 'surface discretization method'),
                'gostshyp_switching_thresh': ('float', 'switching function threshold'),
                'gostshyp_r_ext':
                    ('float', 'extension radius for outer cavity correction in angstrom'),
                'gostshyp_tco_tol':
                    ('float', 'three-center overlap integral screening threshold')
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
        Returns whether linear solver is converged.
        """

        return self._is_converged

    def print_keywords(self):
        """
        Prints input keywords in linear solver.
        """

        print_keywords(self._input_keywords, self.ostream)

    def print_attributes(self):
        """
        Prints attributes in linear solver.
        """

        print_attributes(self._input_keywords, self.ostream)

    def update_settings(self, rsp_dict, method_dict=None):
        """
        Updates response and method settings in linear solver.

        :param rsp_dict:
            The dictionary of response input.
        :param method_dict:
            The dictionary of method settings.
        """

        if method_dict is None:
            method_dict = {}

        rsp_keywords = self._get_response_keywords()

        parse_input(self, rsp_keywords, rsp_dict)

        if 'program_end_time' in rsp_dict:
            self.program_end_time = rsp_dict['program_end_time']
        if 'filename' in rsp_dict:
            self.filename = rsp_dict['filename']
            if 'checkpoint_file' not in rsp_dict:
                self.checkpoint_file = f'{self.filename}_rsp.h5'

        method_keywords = self._get_method_keywords()

        parse_input(self, method_keywords, method_dict)

        # ri_coulomb and ri_jk are set from ri and the functional by
        # dft_and_ri_sanity_check, and compute takes ri from the SCF results.
        # A value in the input, or in the method_settings group of a
        # checkpoint file that read_settings passes here, is not used.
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

        dft_and_ri_sanity_check(self, 'update_settings')

        pe_sanity_check(self, method_dict)

        # check solvation model setup
        solvation_model_sanity_check(self)

        # check GOSTSHYP setup
        gostshyp_sanity_check(self)

        assert_msg_critical(not self._smd,
                            'Cannot use SMD in response calculation')

        if self.electric_field is not None:
            assert_msg_critical(
                len(self.electric_field) == 3,
                'LinearSolver: Expecting 3 values in \'electric field\' input')
            assert_msg_critical(
                not self._pe,
                'LinearSolver: \'electric field\' input is incompatible ' +
                'with polarizable embedding')

        # check pairwise compatibility of the environment settings
        environment_compatibility_sanity_check(self)

    def _get_response_keywords(self):
        """
        Gets response keyword types.

        :return:
            The response keyword types.
        """

        return {
            key: val[0] for key, val in self._input_keywords['response'].items()
        }

    def _get_method_keywords(self):
        """
        Gets method keyword types.

        :return:
            The method keyword types.
        """

        return {
            key: val[0]
            for key, val in self._input_keywords['method_settings'].items()
        }

    def read_settings(self, checkpoint_file):
        """
        Reads response and method settings from checkpoint file.

        :param checkpoint_file:
            The checkpoint file to read settings from.
        """

        if self.rank == mpi_master():
            checkpoint_rsp_input = read_unparsed_input_from_hdf5(
                checkpoint_file, group_name='response_settings')
            checkpoint_method_input = read_unparsed_input_from_hdf5(
                checkpoint_file, group_name='method_settings')
        else:
            checkpoint_rsp_input = None
            checkpoint_method_input = None

        checkpoint_rsp_input = self.comm.bcast(checkpoint_rsp_input,
                                               root=mpi_master())
        checkpoint_method_input = self.comm.bcast(checkpoint_method_input,
                                                  root=mpi_master())

        # Avoid importing restart state or checkpoint/output targets when
        # copying settings from an external file.
        checkpoint_rsp_input.pop('restart', None)
        checkpoint_rsp_input.pop('checkpoint_file', None)
        checkpoint_rsp_input.pop('filename', None)

        self.update_settings(checkpoint_rsp_input, checkpoint_method_input)

    def _write_settings_to_checkpoint(self, checkpoint_file=None):
        """
        Writes response and method settings to checkpoint file.

        :param checkpoint_file:
            The checkpoint file name.
        """

        if checkpoint_file is None:
            checkpoint_file = self.checkpoint_file

        if checkpoint_file is None:
            return

        if self.rank == mpi_master():
            write_unparsed_input_to_hdf5(checkpoint_file,
                                         unparse_input(
                                             self,
                                             self._get_response_keywords()),
                                         group_name='response_settings')
            write_unparsed_input_to_hdf5(checkpoint_file,
                                         unparse_input(
                                             self, self._get_method_keywords()),
                                         group_name='method_settings')

    def match_settings(self, checkpoint_file):
        """
        Checks whether response and method settings match a checkpoint file.

        Missing settings groups are treated as a match for backward
        compatibility.

        :param checkpoint_file:
            The checkpoint file to validate.

        :return:
            True if settings match or are unavailable, False otherwise.
        """

        valid_checkpoint = (checkpoint_file and
                            isinstance(checkpoint_file, str) and
                            Path(checkpoint_file).is_file())

        if not valid_checkpoint:
            return False

        # Avoid comparing:
        # 1) restart state or checkpoint/output targets
        # 2) nstates or frequencies (to allow restarting with more states/frequencies)
        # 3) print_level (can differ between input-file and python script)
        # 4) tamm_dancoff (not needed since rsp_vector_labels are different)
        excluded_rsp_keys = {
            'restart',
            'filename',
            'checkpoint_file',
            'nstates',
            'frequencies',
            'print_level',
            'tamm_dancoff',
        }

        # for backward compatibility; such files predate the spin keyword of
        # TdaEigenSolver and hold singlet excited states
        with h5py.File(checkpoint_file, 'r') as h5f:
            if ('response_settings' not in h5f or 'method_settings' not in h5f):
                return getattr(self, 'spin', 'singlet') == 'singlet'

        checkpoint_rsp_input = read_unparsed_input_from_hdf5(
            checkpoint_file, group_name='response_settings')
        checkpoint_method_input = read_unparsed_input_from_hdf5(
            checkpoint_file, group_name='method_settings')

        current_rsp_input = unparse_input(self, self._get_response_keywords())
        current_method_input = unparse_input(self, self._get_method_keywords())

        for key in excluded_rsp_keys:
            checkpoint_rsp_input.pop(key, None)
            current_rsp_input.pop(key, None)

        # Checkpoint files written before TdaEigenSolver had the spin keyword
        # hold singlet excited states.
        if 'spin' in current_rsp_input and 'spin' not in checkpoint_rsp_input:
            checkpoint_rsp_input['spin'] = 'singlet'

        # ri_coulomb and ri_jk are not method keywords, but older checkpoint
        # files hold them. They follow from ri and xcfun, which are compared.
        for key in ('ri_coulomb', 'ri_jk'):
            checkpoint_method_input.pop(key, None)

        return (checkpoint_rsp_input == current_rsp_input and
                checkpoint_method_input == current_method_input)

    def _init_eri(self, molecule, basis, reuse_ri=False):
        """
        Initializes ERI.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param reuse_ri:
            True where the RI-JK B vectors or the RI-J driver, or the fallback
            of either, were set up earlier in the same calculation and are used
            again (see rijkresponse.initialize_ri_jk and
            rijresponse.initialize_ri_j).

        :return:
            The dictionary of ERI information.
        """

        if self.rank == mpi_master():
            screening = T4CScreener()
            screening.partition(basis, molecule, 'eri')
        else:
            screening = None
        screening = self.comm.bcast(screening, root=mpi_master())

        # Response uses the SIMD RI drivers only.
        asks_ri_coulomb = (self.ri_coulomb and self._dft and
                           self.xcfun is not None and
                           not self.xcfun.is_hybrid())
        asks_ri_jk = self.ri_jk and not asks_ri_coulomb

        self._print_ri_fallback_info(asks_ri_coulomb, asks_ri_jk)

        if asks_ri_coulomb and not self._ri_fallback:
            initialize_ri_j(self, molecule, basis, reuse_ri)

        # NOTE: not gated on _uses_ri_jk(). That reads this response's own
        # fallback, which initialize_ri_jk decides again for each calculation;
        # a fallback left from an earlier calculation would prevent that.
        if asks_ri_jk and not self._ri_fallback:
            self._init_simd_ri_jk(molecule, basis, reuse_ri)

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

    def _disable_subcomms_for_ri(self):
        """
        Turns use_subcomms off, with a warning, when the Fock matrices of the
        response are formed with RI-J or RI-JK. Called by the sigma builds of
        this class (_e2n_half_size) and of CphfSolver (build_sigmas) before
        they choose between the single communicator and the subcommunicators.
        """

        # NOTE: each rank holds a share of the auxiliary basis, set up on this
        # solver's communicator (RI-J fits the parts of owned_parts(), RI-JK
        # holds a share of the B vectors). _comp_lr_fock sums the shares over
        # the communicator it is given; on a subcommunicator of more than one
        # rank that is not the whole auxiliary basis. _e2n_half_size_subcomms
        # also builds no density factors, and _comp_lr_fock without them forms
        # the RI-JK Fock matrices from the four-center integrals, on top of an
        # RI ground state. The subcommunicators are turned off on one rank as
        # well, so the setting behaves the same on any number of ranks.
        # TODO: enable subcomms for RI-J and RI-JK
        if self.use_subcomms and self._uses_ri_coulomb():
            self.use_subcomms = False
            warn_msg = 'Use of subcomms is disabled for RI-J.'
            self.ostream.print_warning(warn_msg)
            self.ostream.print_blank()
            self.ostream.flush()

        if self.use_subcomms and self._uses_ri_jk():
            self.use_subcomms = False
            warn_msg = 'Use of subcomms is disabled for RI-JK.'
            self.ostream.print_warning(warn_msg)
            self.ostream.print_blank()
            self.ostream.flush()

    def _get_excitation_orbital_indices(self, nocc, norb):
        """
        Gets the orbitals the trial vectors excite between, in the order
        lrvec2mat lays them out.

        :param nocc:
            The number of occupied orbitals (of one spin).
        :param norb:
            The number of orbitals.

        :return:
            The indices of the occupied orbitals the trial vectors excite from
            and of the virtual orbitals they excite to: the core orbitals and
            every virtual one for core excitation; the core and the highest
            valence orbitals and the lowest virtual ones for a restricted
            subspace; every occupied and every virtual orbital otherwise.
        """

        if getattr(self, 'core_excitation', False):
            occ_inds = list(range(self.num_core_orbitals))
            vir_inds = list(range(nocc, norb))
        elif getattr(self, 'restricted_subspace', False):
            occ_inds = (list(range(self.num_core_orbitals)) +
                        list(range(nocc - self.num_valence_orbitals, nocc)))
            vir_inds = list(range(nocc, nocc + self.num_virtual_orbitals))
        else:
            occ_inds = list(range(nocc))
            vir_inds = list(range(nocc, norb))

        return occ_inds, vir_inds

    def _ri_density_memory(self, molecule, basis, dft_dict, n_ao, n_matrices,
                           n_factor_columns, n_sliced):
        """
        Gets the memory the solver holds on the master rank for each density
        of an RI Fock build, as get_ri_batch_size takes it. Called on the
        master only.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param dft_dict:
            The dictionary of DFT information.

        The other parameters are those of batchsize.get_ri_density_memory.

        :return:
            The memory in bytes.
        """

        xc_density_memory = get_response_fock_xc_density_memory(
            molecule, basis, dft_dict, self.xcfun if self._dft else None,
            self.xc_screening_threshold)

        return get_ri_density_memory(n_ao, n_matrices, n_factor_columns,
                                     n_sliced, xc_density_memory)

    def _xc_call_memory(self, molecule, basis, dft_dict, open_shell):
        """
        Gets the memory a Fock build holds on the master rank once, whatever
        the number of its densities, as get_ri_batch_size and
        get_four_center_batch_size take it: that of the exchange-correlation
        integration. Called on the master only.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param dft_dict:
            The dictionary of DFT information.
        :param open_shell:
            True where the build integrates open-shell densities.

        :return:
            The memory in bytes.
        """

        return get_response_fock_xc_call_memory(
            molecule, basis, dft_dict, self.xcfun if self._dft else None,
            open_shell, self.xc_screening_threshold)

    def _note_ri_batch_memory(self, density_memory, ndens):
        """
        Records, for memory profiling, the most the solver held on the master
        rank for the densities of one batch of an RI build.

        :param density_memory:
            The memory of one density, as get_ri_batch_size took it; None away
            from the master rank, where nothing is recorded.
        :param ndens:
            The densities of the batch.
        """

        if density_memory is not None:
            self._ri_batch_memory = max(getattr(self, '_ri_batch_memory', 0),
                                        density_memory * ndens)

    def release_ri(self):
        """
        Releases the RI set the solver formed for its solve: the RI-JK B
        vectors or the RI-J driver, and the fallback of either. Its results
        are kept; a solver computed again sets up its RI anew. The CPHF
        drivers call this once they have taken cphf_results and, where they
        compute it, omega; after it, compute_omega stops with an error before
        any work, until compute is run again. A solver whose B vectors are
        lent out or borrowed (riresponse.lend_ri) is refused. Every rank must
        call this.
        """

        check_ri_jk_not_lent(self)

        assert_msg_critical(
            not self._ri_jk_borrowing,
            f'{type(self).__name__}.release_ri: its RI-JK B vectors are ' +
            'borrowed from the driver that computes it (riresponse.lend_ri)')

        release_ri_jk(self)
        release_ri_j(self)

        # The allocator may keep the freed RI-JK B vectors resident, and
        # release_ri_jk does not return them to the system; this does
        # (release_ri_j returns the RI-J integrals itself).
        release_free_memory()

    def _release_freed_memory(self):
        """
        Returns the memory the allocator holds free to the system. Each solver
        calls this once at the end of its solve, after it has dropped its trial
        and sigma vectors (the TDA solvers keep theirs in self.solver, and
        CphfSolver.compute calls it after compute_subspace_solver returns),
        not after every iteration.
        """

        # The allocator keeps part of the memory a solve frees. Kept, it stays
        # resident, and what runs next counts it as in use and takes a smaller
        # batch or RI budget.
        release_free_memory()

    def _print_ri_memory_check(self):
        """
        Prints, with memory profiling, the most the simd RI driver was
        predicted to reach against the growth of each rank's peak after it was
        set up. Every rank must call this.
        """

        print_ri_memory_check(self)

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

        # Response follows the ground state: RI on top of a four-center SCF
        # would be the response of a different energy. The SCF has already
        # warned, so this is an info line.
        label = 'RI-J' if asks_ri_coulomb else 'RI-JK'
        self.ostream.print_info(
            f'The SCF formed its Fock matrices without {label}, so the ' +
            'response Fock matrices are formed from the four-center integrals.')
        self.ostream.print_blank()
        self.ostream.flush()

    def _init_simd_ri_jk(self, molecule, basis, reuse=False):
        """
        Forms the B vectors the simd RI-JK response driver contracts.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param reuse:
            True where they were formed earlier in the same calculation and
            are used again (see rijkresponse.initialize_ri_jk).
        """

        initialize_ri_jk(self, molecule, basis, reuse)

    def _init_dft(self, molecule, scf_results, silent=False):
        """
        Initializes DFT.

        :param molecule:
            The molecule.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param silent:
            True to print neither the XC reference nor the grid information.

        :return:
            The dictionary of DFT information.
        """

        if self._dft:
            if not silent:
                print_xc_reference(self.xcfun, self.ostream)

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

            grid_t0 = tm.time()
            molgrid = grid_drv.generate(molecule, self._xcfun_ldstaging)
            n_grid_points = molgrid.number_of_points()
            if (not silent) and (self.print_level > 1):
                self.ostream.print_info(
                    'Molecular grid with {0:d} points generated in {1:.2f} sec.'
                    .format(n_grid_points,
                            tm.time() - grid_t0))
                self.ostream.print_blank()

            if self.rank == mpi_master():
                # a tuple, also for a restricted reference
                if scf_results['scf_type'] == 'restricted':
                    gs_density = (scf_results['D_alpha'].copy(),)
                else:
                    gs_density = (scf_results['D_alpha'].copy(),
                                  scf_results['D_beta'].copy())
            else:
                gs_density = None
            # TODO: bcast D_alpha and D_beta separately
            gs_density = self.comm.bcast(gs_density, root=mpi_master())

            dft_func_label = self.xcfun.get_func_label().upper()
        else:
            molgrid = MolecularGrid()
            gs_density = None
            dft_func_label = 'HF'

        return {
            'molgrid': molgrid,
            'gs_density': gs_density,
            'dft_func_label': dft_func_label,
        }

    def _compute_pe_fock(self, density_matrix, comm):
        """
        Computes the embedding Fock contribution of a response density.

        :param density_matrix:
            The total (alpha + beta) response density matrix.
        :param comm:
            The communicator of the Fock build (a subcommunicator when the
            densities are distributed); the fika embedding is computed on
            its master rank.

        :return:
            The Fock contribution (on the master rank of the communicator).
        """

        return self._embedding_drv.compute_pe_contributions(
            density_matrix=density_matrix, comm=comm)

    def _init_pe(self, molecule, basis, silent=False):
        """
        Initializes polarizable embedding.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param silent:
            True to print neither the embedding information nor its warnings.

        :return:
            The dictionary of polarizable embedding information.
        """

        potfile_text = ''

        if self._pe:
            from .fikaembedding import FikaEmbeddingLRS

            self._embedding_drv = FikaEmbeddingLRS(molecule=molecule,
                                                   ao_basis=basis,
                                                   options=self.embedding,
                                                   comm=self.comm,
                                                   conv_thresh=self.conv_thresh)
            if not silent:
                for line in self._embedding_drv.get_info():
                    self.ostream.print_info(line)
                self.ostream.print_blank()
                for warning in self._embedding_drv.get_warnings():
                    self.ostream.print_warning(warning)
                    self.ostream.print_blank()
            # The text holds a hash of the potfile, which only the master
            # rank reads; the checkpoint is written and checked there.
            if self.rank == mpi_master():
                potfile_text = fika_embedding_text(self.embedding)

        return {
            'potfile_text': potfile_text,
        }

    def _init_cpcm(self, molecule, basis):
        """
        Initializes C-PCM.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        """

        # C-PCM setup
        if self._cpcm:

            self.cpcm_drv = CpcmDriver(self.comm, self.ostream)
            self.cpcm_drv.print_cpcm_info()

            self.cpcm_drv.grid_per_sphere = self.cpcm_grid_per_sphere
            self.cpcm_drv.epsilon = self.cpcm_epsilon
            self.cpcm_drv.optical_epsilon = self.cpcm_optical_epsilon
            self.cpcm_drv.radii_scaling = self.cpcm_radii_scaling
            self.cpcm_drv.x = self.cpcm_x
            self.cpcm_drv.custom_vdw_radii = self.cpcm_custom_vdw_radii

            cpcm_grid_t0 = tm.time()

            self.cpcm_drv.init(molecule, basis, do_nuclear=False)

            if self.print_level > 1:
                self.ostream.print_info(
                    f'C-PCM grid with {self.cpcm_drv.cpcm_grid.shape[0]} points '
                    + f'generated in {tm.time() - cpcm_grid_t0:.2f} sec.')
                self.ostream.print_blank()
                self.ostream.flush()

    def _init_gostshyp(self, molecule, basis, scf_results):
        """
        Initializes GOSTSHYP.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        """

        if self._gostshyp:
            self._gostshyp_drv = GostshypDriver(self.comm, self.ostream)
            self._gostshyp_drv.print_gostshyp_references()
            self._gostshyp_drv.init(molecule, basis, self.pressure,
                                    self.pressure_units,
                                    self.gostshyp_tco_tol)

            self._gostshyp_tess_info = {
                'num_lebedev_points': self.gostshyp_num_lebedev_points,
                'tssf': self.gostshyp_tssf,
                'discretization': self.gostshyp_discretization,
                'switching_thresh': self.gostshyp_switching_thresh,
                'r_ext': self.gostshyp_r_ext,
            }

            if self.rank == mpi_master():
                # a tuple, also for a restricted reference
                if scf_results['scf_type'] == 'restricted':
                    gs_density = (scf_results['D_alpha'].copy(),)
                else:
                    gs_density = (scf_results['D_alpha'].copy(),
                                  scf_results['D_beta'].copy())
            else:
                gs_density = None
            # TODO: bcast D_alpha and D_beta separately
            self._gostshyp_gs_density = self.comm.bcast(
                gs_density, root=mpi_master())

        else:
            self._gostshyp_tess_info = None
            self._gostshyp_gs_density = None

    def _print_gostshyp_neg_amp_info(self):
        """
        Prints information about grid points with negative amplitudes
        excluded in the GOSTSHYP calculation, provided that any grid
        points were excluded.

        The number of excluded grid points is read from the GOSTSHYP
        driver; it is determined from the ground state density the first
        time the GOSTSHYP contribution to the response Fock matrix is
        computed. The count is reduced to the master rank only, and the
        information is checked and printed on the master rank only.
        """

        if (self.rank == mpi_master() and self._gostshyp
                and self._gostshyp_drv is not None
                and self._gostshyp_drv.num_neg_amp > 0):
            valstr = '*** GOSTSHYP information: A total number of '
            valstr += ('{} grid points with negative amplitudes were '
                       'excluded ***'.format(self._gostshyp_drv.num_neg_amp))
            self.ostream.print_header(valstr)
            self.ostream.print_blank()

    def _read_checkpoint(self, rsp_vector_labels):
        """
        Reads distributed arrays from checkpoint file.

        :param rsp_vector_labels:
            The list of labels of vectors.
        """

        dist_arrays = [
            DistributedArray.read_from_hdf5_file(self.checkpoint_file, label,
                                                 self.comm)
            for label in rsp_vector_labels
        ]

        if self.nonlinear:
            (self._dist_bger, self._dist_bung, self._dist_e2bger,
             self._dist_e2bung, self._dist_fock_ger,
             self._dist_fock_ung) = dist_arrays
        else:
            (self._dist_bger, self._dist_bung, self._dist_e2bger,
             self._dist_e2bung) = dist_arrays

        checkpoint_text = 'Restarting from checkpoint file: '
        checkpoint_text += self.checkpoint_file
        self.ostream.print_info(checkpoint_text)
        self.ostream.print_blank()

    def _append_trial_vectors(self, bger, bung):
        """
        Appends distributed trial vectors.

        :param bger:
            The distributed gerade trial vectors.
        :param bung:
            The distributed ungerade trial vectors.
        """

        if self._dist_bger is None:
            self._dist_bger = DistributedArray(bger.data,
                                               self.comm,
                                               distribute=False)
        else:
            self._dist_bger.append(bger, axis=1)

        if self._dist_bung is None:
            self._dist_bung = DistributedArray(bung.data,
                                               self.comm,
                                               distribute=False)
        else:
            self._dist_bung.append(bung, axis=1)

    def _append_sigma_vectors(self, e2bger, e2bung):
        """
        Appends distributed sigma (E2 b) vectors.

        :param e2bger:
            The distributed gerade sigma vectors.
        :param e2bung:
            The distributed ungerade sigma vectors.
        """

        if self._dist_e2bger is None:
            self._dist_e2bger = DistributedArray(e2bger.data,
                                                 self.comm,
                                                 distribute=False)
        else:
            self._dist_e2bger.append(e2bger, axis=1)

        if self._dist_e2bung is None:
            self._dist_e2bung = DistributedArray(e2bung.data,
                                                 self.comm,
                                                 distribute=False)
        else:
            self._dist_e2bung.append(e2bung, axis=1)

    def _append_fock_matrices(self, fock_ger, fock_ung):
        """
        Appends distributed Fock matrices in MO.

        :param fock_ger:
            The distributed gerade Fock matrices in MO.
        :param fock_ung:
            The distributed ungerade Fock matrices in MO.
        """

        if self._dist_fock_ger is None:
            self._dist_fock_ger = DistributedArray(fock_ger.data,
                                                   self.comm,
                                                   distribute=False)
        else:
            self._dist_fock_ger.append(fock_ger, axis=1)

        if self._dist_fock_ung is None:
            self._dist_fock_ung = DistributedArray(fock_ung.data,
                                                   self.comm,
                                                   distribute=False)
        else:
            self._dist_fock_ung.append(fock_ung, axis=1)

    def _clear_subspace_data(self):
        """
        Clears stored reduced-space trial, sigma, and nonlinear Fock data.
        """

        self._dist_bger = None
        self._dist_bung = None
        self._dist_e2bger = None
        self._dist_e2bung = None

        self._dist_fock_ger = None
        self._dist_fock_ung = None

    def _get_initial_guess_size_for_excitations(self, nstates):
        """
        Gets the initial guess size for initial excitations.

        :param nstates:
            The number of states requested.
        :return:
            The size of the initial guess.
        """

        # For RPA/TDA

        if nstates <= self.guess_scaling_threshold:
            # small nstates: guess size increases as multiple of nstates
            return nstates * self.initial_guess_multiplier
        else:
            # large nstates: one more guess per state above the threshold
            return (
                self.guess_scaling_threshold * self.initial_guess_multiplier +
                (nstates - self.guess_scaling_threshold))

    @staticmethod
    def _get_num_refined_roots(ritz_values, nstates, num_extra_roots,
                               cluster_thresh, max_cluster_roots):
        """
        Gets the number of lowest Ritz roots that receive new trial vectors in
        a Davidson iteration of the excited-state eigensolvers.

        The Ritz values of the first iterations can be ordered differently
        from the converged excitation energies. A state whose Ritz value lies
        above root nstates receives no new trial vectors when only nstates
        roots are refined, and the solver can converge without it. The
        num_extra_roots roots above nstates are therefore refined as well.
        While the next root lies within cluster_thresh of the last refined
        root, it is refined too, up to max_cluster_roots more roots, so that a
        near-degenerate group is not split at that point. The callers judge
        convergence on the nstates requested roots only.

        :param ritz_values:
            The Ritz values in ascending order.
        :param nstates:
            The number of requested states.
        :param num_extra_roots:
            The number of roots refined above nstates.
        :param cluster_thresh:
            The largest difference (in Hartree) between neighbouring Ritz
            values that extends the refined roots.
        :param max_cluster_roots:
            The largest number of roots added by that extension.

        :return:
            The number of refined roots.
        """

        nroots = min(nstates + num_extra_roots, len(ritz_values))
        nroots_max = min(nroots + max_cluster_roots, len(ritz_values))

        while (nroots < nroots_max and
               ritz_values[nroots] - ritz_values[nroots - 1] < cluster_thresh):
            nroots += 1

        return nroots

    def _get_excitation_space_dimension_restricted(self, nocc, norb):
        """
        Gets the excitation-space dimension for restricted methods.

        :param nocc:
            Number of occupied orbitals.
        :param norb:
            Number of orbitals.

        :return:
            The excitation-space dimension.
        """

        if getattr(self, 'core_excitation', False):
            return self.num_core_orbitals * (norb - nocc)

        if getattr(self, 'restricted_subspace', False):
            return ((self.num_core_orbitals + self.num_valence_orbitals) *
                    self.num_virtual_orbitals)

        return nocc * (norb - nocc)

    def _get_excitation_space_dimension_unrestricted(self, nocc_a, nocc_b,
                                                     norb):
        """
        Gets the excitation-space dimension for unrestricted methods.

        :param nocc_a:
            Number of alpha occupied orbitals.
        :param nocc_b:
            Number of beta occupied orbitals.
        :param norb:
            Number of orbitals.

        :return:
            The excitation-space dimension.
        """

        if getattr(self, 'core_excitation', False):
            return (self.num_core_orbitals * (norb - nocc_a) +
                    self.num_core_orbitals * (norb - nocc_b))

        return (nocc_a * (norb - nocc_a) + nocc_b * (norb - nocc_b))

    def _check_mpi_oversubscription(self, dimension, label):
        """
        Fails fast if the distributed space would assign zero rows to one or
        more MPI ranks.

        :param dimension:
            The number of distributed rows.
        :param label:
            A short label for the distributed space.
        """

        assert_msg_critical(
            dimension > 0,
            f'{type(self).__name__}: invalid {label} dimension')
        assert_msg_critical(
            self.nodes <= dimension,
            f'{type(self).__name__}: {self.nodes} MPI ranks exceed the '
            f'{label} dimension ({dimension}). Please use at most {dimension} '
            + 'MPI ranks for this calculation.')

    def _add_nstates_to_checkpoint(self):
        """
        Adds nstates to checkpoint file.
        """

        # For RPA/TDA

        if self.checkpoint_file is None:
            return

        if self.rank == mpi_master():
            hf = h5py.File(self.checkpoint_file, 'a')
            key = 'nstates'
            if key in hf:
                del hf[key]
            hf.create_dataset(key, data=np.array([self.nstates]))
            hf.close()

        self.comm.barrier()

    def _read_nstates_from_checkpoint(self):
        """
        Reads nstates from checkpoint file.

        :return:
            The number of excited states.
        """

        # For RPA/TDA

        if self.checkpoint_file is None:
            return None

        nstates = None

        if self.rank == mpi_master():
            hf = h5py.File(self.checkpoint_file, 'r')
            key = 'nstates'
            if key in hf:
                nstates = np.array(hf.get(key))[0]
            hf.close()

        nstates = self.comm.bcast(nstates, root=mpi_master())

        return nstates

    def _add_frequencies_to_checkpoint(self):
        """
        Adds frequencies to checkpoint file.
        """

        # For LR/CPP

        if self.checkpoint_file is None:
            return

        if self.rank == mpi_master():
            hf = h5py.File(self.checkpoint_file, 'a')
            key = 'frequencies'
            if key in hf:
                del hf[key]
            hf.create_dataset(key, data=np.array(self.frequencies))
            hf.close()

        self.comm.barrier()

    def _read_frequencies_from_checkpoint(self):
        """
        Reads frequencies from checkpoint file.

        :return:
            The frequencies.
        """

        # For LR/CPP

        if self.checkpoint_file is None:
            return None

        frequencies = None

        if self.rank == mpi_master():
            hf = h5py.File(self.checkpoint_file, 'r')
            key = 'frequencies'
            if key in hf:
                frequencies = np.array(hf.get(key))
                frequencies = [float(x) for x in frequencies]
            hf.close()

        frequencies = self.comm.bcast(frequencies, root=mpi_master())

        return frequencies

    def compute(self, molecule, basis, scf_results, v_grad=None):
        """
        Solves for the linear equations.

        :param molecule:
            The molecule.
        :param basis:
            The AO basis.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param v_grad:
            The gradients on the right-hand side. If not provided, v_grad will
            be computed for the B operator.

        :return:
            A dictionary containing response functions, solutions, etc.
        """

        return None

    def _e2n_half_size(self,
                       vecs_ger,
                       vecs_ung,
                       molecule,
                       basis,
                       scf_results,
                       eri_dict,
                       dft_dict,
                       pe_dict,
                       profiler=None,
                       method_type='restricted'):
        """
        Computes the E2 b matrix vector products of the trial vectors and
        appends the trial and sigma vectors to the reduced space, on the
        single communicator or on subcommunicators (use_subcomms).

        :param vecs_ger:
            The gerade trial vectors in half-size.
        :param vecs_ung:
            The ungerade trial vectors in half-size.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param eri_dict:
            The dictionary containing ERI information.
        :param dft_dict:
            The dictionary containing DFT information.
        :param pe_dict:
            The dictionary containing PE information.
        :param profiler:
            The profiler.
        :param method_type:
            'restricted' or 'unrestricted'.
        """

        # TODO: support GOSTSHYP with communicator-local drivers in subcomms.
        assert_msg_critical(
            not (self.use_subcomms and self._gostshyp),
            'LinearSolver: Cannot use subcomms with GOSTSHYP')

        self._disable_subcomms_for_ri()

        if self.use_subcomms:
            if method_type == 'restricted':
                self._e2n_half_size_subcomms(vecs_ger, vecs_ung, molecule,
                                             basis, scf_results, eri_dict,
                                             dft_dict, pe_dict, profiler)
            else:
                # TODO: enable subcomms for unrestricted
                assert_msg_critical(
                    False, 'LinearSolver._e2n_half_size: '
                    'Cannot use subcomms for unrestricted case')
        else:
            if method_type == 'restricted':
                self._e2n_half_size_single_comm(vecs_ger, vecs_ung, molecule,
                                                basis, scf_results, eri_dict,
                                                dft_dict, pe_dict, profiler)
            else:
                self._e2n_half_size_single_comm_unrestricted(
                    vecs_ger, vecs_ung, molecule, basis, scf_results, eri_dict,
                    dft_dict, pe_dict, profiler)

    def _e2n_half_size_subcomms(self,
                                vecs_ger,
                                vecs_ung,
                                molecule,
                                basis,
                                scf_results,
                                eri_dict,
                                dft_dict,
                                pe_dict,
                                profiler=None):
        """
        Computes the E2 b matrix vector products and appends the trial and
        sigma vectors to the reduced space.

        :param vecs_ger:
            The gerade trial vectors in half-size.
        :param vecs_ung:
            The ungerade trial vectors in half-size.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param eri_dict:
            The dictionary containing ERI information.
        :param dft_dict:
            The dictionary containing DFT information.
        :param pe_dict:
            The dictionary containing PE information.
        :param profiler:
            The profiler.
        """

        n_ger = vecs_ger.shape(1)
        n_ung = vecs_ung.shape(1)

        n_general = min(n_ger, n_ung)
        n_extra_ger = n_ger - n_general
        n_extra_ung = n_ung - n_general

        n_total = n_general + n_extra_ger + n_extra_ung

        prep_t0 = tm.time()

        # prepare molecular orbitals

        if self.rank == mpi_master():
            assert_msg_critical(
                vecs_ger.data.ndim == 2 and vecs_ung.data.ndim == 2,
                'LinearSolver._e2n_half_size: '
                'invalid shape of trial vectors')

            assert_msg_critical(
                vecs_ger.shape(0) == vecs_ung.shape(0),
                'LinearSolver._e2n_half_size: '
                'inconsistent shape of trial vectors')

            # The build works on real arrays on every path; the damped
            # response stores a complex vector as its real and imaginary parts.
            # A complex array would lose its imaginary part in the four-center
            # build without an error.
            assert_msg_critical(
                not np.iscomplexobj(vecs_ger.data) and
                not np.iscomplexobj(vecs_ung.data),
                'LinearSolver: the trial vectors have to be arrays of real ' +
                'numbers (complex ones as their real and imaginary parts), ' +
                'not arrays of complex numbers')

            mo = scf_results['C_alpha']
            fa = scf_results['F_alpha']

            nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            norb = mo.shape[1]

            if getattr(self, 'core_excitation', False):
                core_exc_orb_inds = list(range(self.num_core_orbitals)) + list(
                    range(nocc, norb))
                mo_core_exc = mo[:, core_exc_orb_inds]
                fa_mo = np.linalg.multi_dot([mo_core_exc.T, fa, mo_core_exc])
            elif getattr(self, 'restricted_subspace', False):
                core_val_exc_inds = (
                    list(range(self.num_core_orbitals)) +
                    list(range(nocc - self.num_valence_orbitals, nocc)) +
                    list(range(nocc, nocc + self.num_virtual_orbitals)))
                mo_core_val_exc = mo[:, core_val_exc_inds]
                fa_mo = np.linalg.multi_dot(
                    [mo_core_val_exc.T, fa, mo_core_val_exc])
            else:
                fa_mo = np.linalg.multi_dot([mo.T, fa, mo])

        else:
            mo = None
            fa = None
            nocc = None
            norb = None
            fa_mo = None

        # determine subcomm size

        if self.rank == mpi_master():
            dt_and_subcomm_size = []

            for subcomm_size in range(1, self.nodes + 1):
                if self.nodes % subcomm_size != 0:
                    continue

                n_subcomms = self.nodes // subcomm_size

                # make sure that number of subcomms does not exceed number
                # of trial vectors
                if n_subcomms > n_total:
                    continue

                ave, res = divmod(n_total, n_subcomms)
                counts = [
                    ave + 1 if p < res else ave for p in range(n_subcomms)
                ]

                time_per_fock = self.serial_ratio + (
                    1 - self.serial_ratio) / subcomm_size
                dt = max(counts) * time_per_fock

                dt_and_subcomm_size.append((dt, subcomm_size))

            # find subcomm_size with smallest dt
            dt_and_subcomm_size.sort()
            subcomm_size = dt_and_subcomm_size[0][1]
        else:
            subcomm_size = None
        subcomm_size = self.comm.bcast(subcomm_size, root=mpi_master())

        # create subcomms

        grps = [p // subcomm_size for p in range(self.nodes)]
        subcomm = SubCommunicators(self.comm, grps)
        local_comm = subcomm.local_comm
        cross_comm = subcomm.cross_comm

        is_local_master = (local_comm.Get_rank() == mpi_master())

        # make data available on local master processes
        # and determine subcomm indices

        subcomm_index = None
        local_master_ranks = None

        if is_local_master:
            mo = cross_comm.bcast(mo, root=mpi_master())
            fa = cross_comm.bcast(fa, root=mpi_master())
            nocc = cross_comm.bcast(nocc, root=mpi_master())
            norb = cross_comm.bcast(norb, root=mpi_master())
            fa_mo = cross_comm.bcast(fa_mo, root=mpi_master())

            subcomm_index = cross_comm.Get_rank()
            local_master_ranks = cross_comm.allgather(self.rank)

        subcomm_index = local_comm.bcast(subcomm_index, root=mpi_master())
        local_master_ranks = local_comm.bcast(local_master_ranks,
                                              root=mpi_master())

        # batch_size corresponds to the number of subcomms
        batch_size = self.nodes // subcomm_size

        num_batches = n_total // batch_size
        if n_total % batch_size != 0:
            num_batches += 1

        if profiler is not None:
            profiler.add_timing_info('PreProc', tm.time() - prep_t0)

        vecs_e2_ger_data = None
        vecs_e2_ung_data = None

        # go through batches

        if self.rank == mpi_master() and self.print_level > 1:
            batch_str = f'Processing {n_total} Fock build'
            if n_total > 1:
                batch_str += 's'
            if batch_size > 1:
                batch_str += f' on {batch_size} subcommunicators'
            batch_str += '...'
            self.ostream.print_info(batch_str)
            self.ostream.print_blank()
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

            # form density matrices

            batch_start = batch_size * batch_ind
            batch_end = min(batch_start + batch_size, n_total)

            if is_local_master:
                dks = []
                kns = []

            vec_list = [None for idx in range(len(local_master_ranks))]

            # TODO: use Alltoallv

            prep_t0 = tm.time()

            e2_ger, e2_ung = None, None
            fock_ger, fock_ung = None, None

            for idx, local_master_rank in enumerate(local_master_ranks):

                if idx + batch_start >= batch_end:
                    break

                col = idx + batch_start

                # determine vec_type

                if col < n_general:
                    vec_type = 'general'
                elif n_extra_ger > 0:
                    vec_type = 'gerade'
                elif n_extra_ung > 0:
                    vec_type = 'ungerade'

                # form full-size vec

                if vec_type == 'general':
                    v_ger = vecs_ger.get_full_vector(col,
                                                     root=local_master_rank)
                    v_ung = vecs_ung.get_full_vector(col,
                                                     root=local_master_rank)
                    if self.rank == local_master_rank:
                        # full-size gerade trial vector
                        vec_list[idx] = np.hstack((v_ger, v_ger))
                        vec_list[idx] += np.hstack((v_ung, -v_ung))

                elif vec_type == 'gerade':
                    v_ger = vecs_ger.get_full_vector(col,
                                                     root=local_master_rank)
                    if self.rank == local_master_rank:
                        # full-size gerade trial vector
                        vec_list[idx] = np.hstack((v_ger, v_ger))

                elif vec_type == 'ungerade':
                    v_ung = vecs_ung.get_full_vector(col,
                                                     root=local_master_rank)
                    if self.rank == local_master_rank:
                        # full-size ungerade trial vector
                        vec_list[idx] = np.hstack((v_ung, -v_ung))

            self.comm.barrier()

            if profiler is not None:
                profiler.add_timing_info('PreProc', tm.time() - prep_t0)

            if subcomm_index + batch_start < batch_end:

                prep_t0 = tm.time()

                local_master_rank = local_master_ranks[subcomm_index]

                if is_local_master:
                    vec = vec_list[subcomm_index]

                    half_size = vec.shape[0] // 2

                    # build density

                    if getattr(self, 'core_excitation', False):
                        kn = self.lrvec2mat(vec, nocc, norb,
                                            self.num_core_orbitals)
                        dak = self.commut_mo_density(kn, nocc,
                                                     self.num_core_orbitals)
                        core_exc_orb_inds = list(range(
                            self.num_core_orbitals)) + list(range(nocc, norb))
                        mo_core_exc = mo[:, core_exc_orb_inds]
                        dak = np.linalg.multi_dot(
                            [mo_core_exc, dak, mo_core_exc.T])
                    elif getattr(self, 'restricted_subspace', False):
                        kn = self.lrvec2mat(vec, nocc, norb,
                                            self.num_core_orbitals,
                                            self.num_valence_orbitals,
                                            self.num_virtual_orbitals)
                        dak = self.commut_mo_density(kn, nocc,
                                                     self.num_core_orbitals,
                                                     self.num_valence_orbitals,
                                                     self.num_virtual_orbitals)
                        core_val_exc_inds = (
                            list(range(self.num_core_orbitals)) + list(
                                range(nocc - self.num_valence_orbitals, nocc)) +
                            list(range(nocc, nocc + self.num_virtual_orbitals)))
                        mo_core_val_exc = mo[:, core_val_exc_inds]
                        dak = np.linalg.multi_dot(
                            [mo_core_val_exc, dak, mo_core_val_exc.T])
                    else:
                        kn = self.lrvec2mat(vec, nocc, norb)
                        dak = self.commut_mo_density(kn, nocc)
                        dak = np.linalg.multi_dot([mo, dak, mo.T])

                    dks.append(dak)
                    kns.append(kn)
                else:
                    dks = None

                if profiler is not None:
                    profiler.add_timing_info('PreProc', tm.time() - prep_t0)

                # form Fock matrices

                fock = self._comp_lr_fock(dks, molecule, basis, eri_dict,
                                          dft_dict, pe_dict, profiler,
                                          local_comm)

                if profiler is not None:
                    # only increment FockCount on local master
                    if is_local_master:
                        profiler.add_timing_info('_FockCount_', 1)

                prep_t0 = tm.time()

                if is_local_master:
                    raw_fock_ger = []
                    raw_fock_ung = []

                    raw_kns_ger = []
                    raw_kns_ung = []

                    col = subcomm_index + batch_start

                    if col < n_general:
                        raw_fock_ger.append(0.5 * (fock[0] - fock[0].T))
                        raw_fock_ung.append(0.5 * (fock[0] + fock[0].T))
                        raw_kns_ger.append(0.5 * (kns[0] + kns[0].T))
                        raw_kns_ung.append(0.5 * (kns[0] - kns[0].T))

                    elif n_extra_ger > 0:
                        raw_fock_ger.append(0.5 * (fock[0] - fock[0].T))
                        raw_kns_ger.append(0.5 * (kns[0] + kns[0].T))

                    elif n_extra_ung > 0:
                        raw_fock_ung.append(0.5 * (fock[0] + fock[0].T))
                        raw_kns_ung.append(0.5 * (kns[0] - kns[0].T))

                    fock = raw_fock_ger + raw_fock_ung
                    kns = raw_kns_ger + raw_kns_ung

                    batch_ger = len(raw_fock_ger)
                    batch_ung = len(raw_fock_ung)

                if is_local_master:

                    e2_ger = np.zeros((half_size, batch_ger))
                    e2_ung = np.zeros((half_size, batch_ung))

                    if self.nonlinear:
                        fock_ger = np.zeros((norb**2, batch_ger))
                        fock_ung = np.zeros((norb**2, batch_ung))

                    for ifock in range(batch_ger + batch_ung):
                        fak = fock[ifock]

                        if getattr(self, 'core_excitation', False):
                            core_exc_orb_inds = list(
                                range(self.num_core_orbitals)) + list(
                                    range(nocc, norb))
                            mo_core_exc = mo[:, core_exc_orb_inds]
                            fak_mo = np.linalg.multi_dot(
                                [mo_core_exc.T, fak, mo_core_exc])
                        elif getattr(self, 'restricted_subspace', False):
                            core_val_exc_inds = (
                                list(range(self.num_core_orbitals)) + list(
                                    range(nocc - self.num_valence_orbitals,
                                          nocc)) +
                                list(
                                    range(nocc,
                                          nocc + self.num_virtual_orbitals)))
                            mo_core_val_exc = mo[:, core_val_exc_inds]
                            fak_mo = np.linalg.multi_dot(
                                [mo_core_val_exc.T, fak, mo_core_val_exc])
                        else:
                            fak_mo = np.linalg.multi_dot([mo.T, fak, mo])

                        kfa_mo = self.commut(fa_mo.T, kns[ifock])

                        fat_mo = fak_mo + kfa_mo

                        if getattr(self, 'core_excitation', False):
                            gmo = -self.commut_mo_density(
                                fat_mo, nocc, self.num_core_orbitals)
                            gmo_vec_halfsize = self.lrmat2vec(
                                gmo, nocc, norb,
                                self.num_core_orbitals)[:half_size]
                        elif getattr(self, 'restricted_subspace', False):
                            gmo = -self.commut_mo_density(
                                fat_mo, nocc, self.num_core_orbitals,
                                self.num_valence_orbitals,
                                self.num_virtual_orbitals)
                            gmo_vec_halfsize = self.lrmat2vec(
                                gmo, nocc, norb, self.num_core_orbitals,
                                self.num_valence_orbitals,
                                self.num_virtual_orbitals)[:half_size]
                        else:
                            gmo = -self.commut_mo_density(fat_mo, nocc)
                            gmo_vec_halfsize = self.lrmat2vec(gmo, nocc,
                                                              norb)[:half_size]

                        # fak_mo_vec uses the full MO coefficient matrix since
                        # it is only for fock_ger/fock_ung in nonlinear response
                        if self.nonlinear:
                            fak_mo_vec = np.linalg.multi_dot(
                                [mo.T, fak, mo]).reshape(norb**2)

                        if ifock < batch_ger:
                            e2_ger[:, ifock] = -gmo_vec_halfsize
                            if self.nonlinear:
                                fock_ger[:, ifock] = fak_mo_vec
                        else:
                            e2_ung[:, ifock - batch_ger] = -gmo_vec_halfsize
                            if self.nonlinear:
                                fock_ung[:, ifock - batch_ger] = fak_mo_vec

                if profiler is not None:
                    profiler.add_timing_info('PostProc', tm.time() - prep_t0)

            self.comm.barrier()

            prep_t0 = tm.time()

            # TODO: use Alltoallv

            local_e2_ger_data = None
            local_e2_ung_data = None

            for idx, local_master_rank in enumerate(local_master_ranks):

                if idx + batch_start >= batch_end:
                    break

                dist_e2_ger = DistributedArray(e2_ger,
                                               self.comm,
                                               root=local_master_rank)
                dist_e2_ung = DistributedArray(e2_ung,
                                               self.comm,
                                               root=local_master_rank)

                # accumulate per-rank data to avoid incremental appending

                if local_e2_ger_data is None:
                    local_e2_ger_data = dist_e2_ger.data.copy()
                else:
                    local_e2_ger_data = np.hstack(
                        (local_e2_ger_data, dist_e2_ger.data))

                if local_e2_ung_data is None:
                    local_e2_ung_data = dist_e2_ung.data.copy()
                else:
                    local_e2_ung_data = np.hstack(
                        (local_e2_ung_data, dist_e2_ung.data))

                if self.nonlinear:
                    dist_fock_ger = DistributedArray(fock_ger,
                                                     self.comm,
                                                     root=local_master_rank)
                    dist_fock_ung = DistributedArray(fock_ung,
                                                     self.comm,
                                                     root=local_master_rank)
                    # TODO: avoid incremental append
                    self._append_fock_matrices(dist_fock_ger, dist_fock_ung)

            # accumulate per-batch data to avoid incremental appending

            if vecs_e2_ger_data is None:
                vecs_e2_ger_data = local_e2_ger_data.copy()
            else:
                vecs_e2_ger_data = np.hstack(
                    (vecs_e2_ger_data, local_e2_ger_data))

            if vecs_e2_ung_data is None:
                vecs_e2_ung_data = local_e2_ung_data.copy()
            else:
                vecs_e2_ung_data = np.hstack(
                    (vecs_e2_ung_data, local_e2_ung_data))

            if profiler is not None:
                profiler.add_timing_info('PostProc', tm.time() - prep_t0)

        prep_t0 = tm.time()

        # append sigma and trial vectors only once

        vecs_e2_ger = DistributedArray(vecs_e2_ger_data,
                                       self.comm,
                                       distribute=False)

        vecs_e2_ung = DistributedArray(vecs_e2_ung_data,
                                       self.comm,
                                       distribute=False)

        self._append_sigma_vectors(vecs_e2_ger, vecs_e2_ung)

        self._append_trial_vectors(vecs_ger, vecs_ung)

        if profiler is not None:
            profiler.add_timing_info('PostProc', tm.time() - prep_t0)

    def _e2n_half_size_single_comm(self,
                                   vecs_ger,
                                   vecs_ung,
                                   molecule,
                                   basis,
                                   scf_results,
                                   eri_dict,
                                   dft_dict,
                                   pe_dict,
                                   profiler=None):
        """
        Computes the E2 b matrix vector products and appends the trial and
        sigma vectors to the reduced space.

        :param vecs_ger:
            The gerade trial vectors in half-size.
        :param vecs_ung:
            The ungerade trial vectors in half-size.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param eri_dict:
            The dictionary containing ERI information.
        :param dft_dict:
            The dictionary containing DFT information.
        :param pe_dict:
            The dictionary containing PE information.
        :param profiler:
            The profiler.
        """

        n_ger = vecs_ger.shape(1)
        n_ung = vecs_ung.shape(1)

        n_general = min(n_ger, n_ung)
        n_extra_ger = n_ger - n_general
        n_extra_ung = n_ung - n_general

        prep_t0 = tm.time()

        # prepare molecular orbitals

        if self.rank == mpi_master():
            assert_msg_critical(
                vecs_ger.data.ndim == 2 and vecs_ung.data.ndim == 2,
                'LinearSolver._e2n_half_size: '
                'invalid shape of trial vectors')

            assert_msg_critical(
                vecs_ger.shape(0) == vecs_ung.shape(0),
                'LinearSolver._e2n_half_size: '
                'inconsistent shape of trial vectors')

            # The build works on real arrays on every path; the damped
            # response stores a complex vector as its real and imaginary parts.
            # A complex array would lose its imaginary part in the four-center
            # build without an error.
            assert_msg_critical(
                not np.iscomplexobj(vecs_ger.data) and
                not np.iscomplexobj(vecs_ung.data),
                'LinearSolver: the trial vectors have to be arrays of real ' +
                'numbers (complex ones as their real and imaginary parts), ' +
                'not arrays of complex numbers')

            mo = scf_results['C_alpha']
            fa = scf_results['F_alpha']

            nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            norb = mo.shape[1]

            if getattr(self, 'core_excitation', False):
                core_exc_orb_inds = list(range(self.num_core_orbitals)) + list(
                    range(nocc, norb))
                mo_core_exc = mo[:, core_exc_orb_inds]
                fa_mo = np.linalg.multi_dot([mo_core_exc.T, fa, mo_core_exc])
            elif getattr(self, 'restricted_subspace', False):
                core_val_exc_inds = (
                    list(range(self.num_core_orbitals)) +
                    list(range(nocc - self.num_valence_orbitals, nocc)) +
                    list(range(nocc, nocc + self.num_virtual_orbitals)))
                mo_core_val_exc = mo[:, core_val_exc_inds]
                fa_mo = np.linalg.multi_dot(
                    [mo_core_val_exc.T, fa, mo_core_val_exc])
            else:
                fa_mo = np.linalg.multi_dot([mo.T, fa, mo])

        # determine number of batches

        n_ao = mo.shape[0] if self.rank == mpi_master() else None

        n_total = n_general + n_extra_ger + n_extra_ung

        # The memory the exchange-correlation integration holds once per
        # build, whatever the number of densities; both batch sizes below
        # subtract it.
        call_memory = None

        if self.rank == mpi_master():
            call_memory = self._xc_call_memory(molecule, basis, dft_dict,
                                               False)

        if self._uses_ri_jk() or self._uses_ri_coulomb():
            # An RI-JK build also holds the two right factors of each density
            # (ri_jk_factors below), n_ao by the occupied orbitals the trial
            # vectors excite from. nocc bounds their number for core
            # excitation and a restricted subspace.
            density_memory = None

            if self.rank == mpi_master():
                density_memory = self._ri_density_memory(
                    molecule, basis, dft_dict, n_ao, _RI_BATCH_MATRICES,
                    2 * nocc if self._uses_ri_jk() else 0, 1)

            batch_size = get_ri_batch_size(self.batch_size, n_total, n_ao,
                                           density_memory, self.comm,
                                           call_memory)
            self._note_ri_batch_memory(density_memory,
                                       min(batch_size, n_total))
        else:
            batch_size = get_four_center_batch_size(self.batch_size, n_total,
                                                    n_ao, self.comm,
                                                    call_memory)
        num_batches = get_number_of_batches(n_total, batch_size, self.comm)

        if profiler is not None:
            profiler.add_timing_info('PreProc', tm.time() - prep_t0)

        vecs_e2_ger_data = None
        vecs_e2_ung_data = None

        # go through batches

        if self.rank == mpi_master() and self.print_level > 1:
            batch_str = f'Processing {n_total} Fock build'
            if n_total > 1:
                batch_str += 's'
            batch_str += '...'
            self.ostream.print_info(batch_str)
            self.ostream.print_blank()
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

            # form density matrices

            batch_start = batch_size * batch_ind
            batch_end = min(batch_start + batch_size, n_total)

            if self.rank == mpi_master():
                dks = []
                kns = []
            else:
                dks = None
            # The factors of the densities for RI-JK, None otherwise. The left
            # factor is the occupied orbitals the trial vectors excite from
            # (fewer than nocc for core excitation or a restricted subspace).
            ri_jk_factors = None

            if self.rank == mpi_master() and self._uses_ri_jk():
                occ_inds, vir_inds = self._get_excitation_orbital_indices(
                    nocc, norb)
                mo_vir_exc = mo[:, vir_inds]
                ri_jk_factors = (mo[:, occ_inds], [], [])

            prep_t0 = tm.time()

            for col in range(batch_start, batch_end):

                # determine vec_type

                if col < n_general:
                    vec_type = 'general'
                elif n_extra_ger > 0:
                    vec_type = 'gerade'
                elif n_extra_ung > 0:
                    vec_type = 'ungerade'

                # form full-size vec

                if vec_type == 'general':
                    v_ger = vecs_ger.get_full_vector(col)
                    v_ung = vecs_ung.get_full_vector(col)
                    if self.rank == mpi_master():
                        # full-size trial vector
                        vec = np.hstack((v_ger, v_ger))
                        vec += np.hstack((v_ung, -v_ung))

                elif vec_type == 'gerade':
                    v_ger = vecs_ger.get_full_vector(col)
                    if self.rank == mpi_master():
                        # full-size gerade trial vector
                        vec = np.hstack((v_ger, v_ger))

                elif vec_type == 'ungerade':
                    v_ung = vecs_ung.get_full_vector(col)
                    if self.rank == mpi_master():
                        # full-size ungerade trial vector
                        vec = np.hstack((v_ung, -v_ung))

                # build density

                if self.rank == mpi_master():
                    half_size = vec.shape[0] // 2

                    if getattr(self, 'core_excitation', False):
                        kn = self.lrvec2mat(vec, nocc, norb,
                                            self.num_core_orbitals)
                        dak = self.commut_mo_density(kn, nocc,
                                                     self.num_core_orbitals)
                        core_exc_orb_inds = list(range(
                            self.num_core_orbitals)) + list(range(nocc, norb))
                        mo_core_exc = mo[:, core_exc_orb_inds]
                        dak = np.linalg.multi_dot(
                            [mo_core_exc, dak, mo_core_exc.T])
                    elif getattr(self, 'restricted_subspace', False):
                        kn = self.lrvec2mat(vec, nocc, norb,
                                            self.num_core_orbitals,
                                            self.num_valence_orbitals,
                                            self.num_virtual_orbitals)
                        dak = self.commut_mo_density(kn, nocc,
                                                     self.num_core_orbitals,
                                                     self.num_valence_orbitals,
                                                     self.num_virtual_orbitals)
                        core_val_exc_inds = (
                            list(range(self.num_core_orbitals)) + list(
                                range(nocc - self.num_valence_orbitals, nocc)) +
                            list(range(nocc, nocc + self.num_virtual_orbitals)))
                        mo_core_val_exc = mo[:, core_val_exc_inds]
                        dak = np.linalg.multi_dot(
                            [mo_core_val_exc, dak, mo_core_val_exc.T])
                    else:
                        kn = self.lrvec2mat(vec, nocc, norb)
                        dak = self.commut_mo_density(kn, nocc)
                        dak = np.linalg.multi_dot([mo, dak, mo.T])

                    # The same density as factors, for RI-JK. lrvec2mat lays
                    # the excitation and de-excitation parts out between the
                    # occupied orbitals the trial vectors excite from and the
                    # virtual ones they excite to, and the commutator puts
                    # those occupied orbitals on the left of the excitation
                    # part and on the right of the de-excitation part. The
                    # density is then C(occ) R1^T + R2 C(occ)^T, with R1 and
                    # R2 the two right factors (rijkresponse).
                    if ri_jk_factors is not None:
                        n_occ_exc = len(occ_inds)
                        n_vir_exc = len(vir_inds)
                        n_ov = n_occ_exc * n_vir_exc
                        zmat = vec[:n_ov].reshape(n_occ_exc, n_vir_exc)
                        ymat = vec[n_ov:].reshape(n_occ_exc, n_vir_exc)
                        ri_jk_factors[1].append(-np.matmul(mo_vir_exc, zmat.T))
                        ri_jk_factors[2].append(np.matmul(mo_vir_exc, ymat.T))

                    dks.append(dak)
                    kns.append(kn)

            if profiler is not None:
                profiler.add_timing_info('PreProc', tm.time() - prep_t0)

            # form Fock matrices

            fock = self._comp_lr_fock(dks, molecule, basis, eri_dict, dft_dict,
                                      pe_dict, profiler,
                                      dens_factors=ri_jk_factors)

            if profiler is not None:
                # only increment FockCount on master rank
                if self.rank == mpi_master():
                    profiler.add_timing_info('_FockCount_', len(dks))

            prep_t0 = tm.time()

            if self.rank == mpi_master():
                raw_fock_ger = []
                raw_fock_ung = []

                raw_kns_ger = []
                raw_kns_ung = []

                for col in range(batch_start, batch_end):
                    ifock = col - batch_start

                    if col < n_general:
                        raw_fock_ger.append(0.5 * (fock[ifock] - fock[ifock].T))
                        raw_fock_ung.append(0.5 * (fock[ifock] + fock[ifock].T))
                        raw_kns_ger.append(0.5 * (kns[ifock] + kns[ifock].T))
                        raw_kns_ung.append(0.5 * (kns[ifock] - kns[ifock].T))

                    elif n_extra_ger > 0:
                        raw_fock_ger.append(0.5 * (fock[ifock] - fock[ifock].T))
                        raw_kns_ger.append(0.5 * (kns[ifock] + kns[ifock].T))

                    elif n_extra_ung > 0:
                        raw_fock_ung.append(0.5 * (fock[ifock] + fock[ifock].T))
                        raw_kns_ung.append(0.5 * (kns[ifock] - kns[ifock].T))

                fock = raw_fock_ger + raw_fock_ung
                kns = raw_kns_ger + raw_kns_ung

                batch_ger = len(raw_fock_ger)
                batch_ung = len(raw_fock_ung)

            e2_ger = None
            e2_ung = None

            fock_ger = None
            fock_ung = None

            if self.rank == mpi_master():

                e2_ger = np.zeros((half_size, batch_ger))
                e2_ung = np.zeros((half_size, batch_ung))

                if self.nonlinear:
                    fock_ger = np.zeros((norb**2, batch_ger))
                    fock_ung = np.zeros((norb**2, batch_ung))

                for ifock in range(batch_ger + batch_ung):
                    fak = fock[ifock]

                    if getattr(self, 'core_excitation', False):
                        core_exc_orb_inds = list(range(
                            self.num_core_orbitals)) + list(range(nocc, norb))
                        mo_core_exc = mo[:, core_exc_orb_inds]
                        fak_mo = np.linalg.multi_dot(
                            [mo_core_exc.T, fak, mo_core_exc])
                    elif getattr(self, 'restricted_subspace', False):
                        core_val_exc_inds = (
                            list(range(self.num_core_orbitals)) + list(
                                range(nocc - self.num_valence_orbitals, nocc)) +
                            list(range(nocc, nocc + self.num_virtual_orbitals)))
                        mo_core_val_exc = mo[:, core_val_exc_inds]
                        fak_mo = np.linalg.multi_dot(
                            [mo_core_val_exc.T, fak, mo_core_val_exc])
                    else:
                        fak_mo = np.linalg.multi_dot([mo.T, fak, mo])

                    kfa_mo = self.commut(fa_mo.T, kns[ifock])

                    fat_mo = fak_mo + kfa_mo

                    if getattr(self, 'core_excitation', False):
                        gmo = -self.commut_mo_density(fat_mo, nocc,
                                                      self.num_core_orbitals)
                        gmo_vec_halfsize = self.lrmat2vec(
                            gmo, nocc, norb, self.num_core_orbitals)[:half_size]
                    elif getattr(self, 'restricted_subspace', False):
                        gmo = -self.commut_mo_density(fat_mo, nocc,
                                                      self.num_core_orbitals,
                                                      self.num_valence_orbitals,
                                                      self.num_virtual_orbitals)
                        gmo_vec_halfsize = self.lrmat2vec(
                            gmo, nocc, norb, self.num_core_orbitals,
                            self.num_valence_orbitals,
                            self.num_virtual_orbitals)[:half_size]
                    else:
                        gmo = -self.commut_mo_density(fat_mo, nocc)
                        gmo_vec_halfsize = self.lrmat2vec(gmo, nocc,
                                                          norb)[:half_size]

                    # fak_mo_vec uses the full MO coefficient matrix since
                    # it is only for fock_ger/fock_ung in nonlinear response
                    if self.nonlinear:
                        fak_mo_vec = np.linalg.multi_dot(
                            [mo.T, fak, mo]).reshape(norb**2)

                    if ifock < batch_ger:
                        e2_ger[:, ifock] = -gmo_vec_halfsize
                        if self.nonlinear:
                            fock_ger[:, ifock] = fak_mo_vec
                    else:
                        e2_ung[:, ifock - batch_ger] = -gmo_vec_halfsize
                        if self.nonlinear:
                            fock_ung[:, ifock - batch_ger] = fak_mo_vec

            dist_e2_ger = DistributedArray(e2_ger, self.comm)
            dist_e2_ung = DistributedArray(e2_ung, self.comm)

            if vecs_e2_ger_data is None:
                vecs_e2_ger_data = dist_e2_ger.data.copy()
            else:
                vecs_e2_ger_data = np.hstack(
                    (vecs_e2_ger_data, dist_e2_ger.data))

            if vecs_e2_ung_data is None:
                vecs_e2_ung_data = dist_e2_ung.data.copy()
            else:
                vecs_e2_ung_data = np.hstack(
                    (vecs_e2_ung_data, dist_e2_ung.data))

            if self.nonlinear:
                dist_fock_ger = DistributedArray(fock_ger, self.comm)
                dist_fock_ung = DistributedArray(fock_ung, self.comm)
                # TODO: avoid incremental append
                self._append_fock_matrices(dist_fock_ger, dist_fock_ung)

            if profiler is not None:
                profiler.add_timing_info('PostProc', tm.time() - prep_t0)

        prep_t0 = tm.time()

        # append sigma and trial vectors only once

        vecs_e2_ger = DistributedArray(vecs_e2_ger_data,
                                       self.comm,
                                       distribute=False)

        vecs_e2_ung = DistributedArray(vecs_e2_ung_data,
                                       self.comm,
                                       distribute=False)

        self._append_sigma_vectors(vecs_e2_ger, vecs_e2_ung)

        self._append_trial_vectors(vecs_ger, vecs_ung)

        if profiler is not None:
            profiler.add_timing_info('PostProc', tm.time() - prep_t0)

    def _comp_lr_fock(self,
                      dens,
                      molecule,
                      basis,
                      eri_dict,
                      dft_dict,
                      pe_dict,
                      profiler=None,
                      comm=None,
                      dens_factors=None,
                      cpcm_non_equilibrium=None,
                      spin='singlet'):
        """
        Computes Fock/Fxc matrix (2e part) for linear response calculation.

        :param dens:
            The density matrix.
        :param molecule:
            The molecule.
        :param basis:
            The basis set.
        :param eri_dict:
            The dictionary containing ERI information.
        :param dft_dict:
            The dictionary containing DFT information.
        :param pe_dict:
            The dictionary containing PE information.
        :param profiler:
            The profiler.
        :param comm:
            The communicator of the Fock build, None for the solver's
            communicator; a subcommunicator also redistributes the DFT grid.
        :param dens_factors:
            The densities as factors, in one of the shapes rijkresponse
            describes (a left factor the batch shares and right factors for
            each density). Only RI-JK uses them: the exchange of a factorized
            density scales with the square of the basis, that of a density
            matrix with its cube. None to form the Fock matrices from the
            densities.
        :param cpcm_non_equilibrium:
            Whether the C-PCM response of a density uses the optical
            dielectric constant: one bool for all densities, or one for each
            density; None for non_equilibrium_solv of the solver.
        :param spin:
            'singlet' or 'triplet': the spin of the excitations the densities
            belong to. A density is the alpha part of a closed-shell
            transition density; its beta part is equal to it for a singlet and
            opposite to it for a triplet. Only TdaEigenSolver passes
            'triplet'.

        :return:
            The Fock matrix (2e part).
        """

        assert_msg_critical(
            spin in ('singlet', 'triplet'),
            f'{type(self).__name__}._comp_lr_fock: spin is singlet or triplet')

        # The beta part of a triplet transition density is opposite to its
        # alpha part, and its total density is zero: the Coulomb matrix and
        # the terms formed from the total density (PE, C-PCM, GOSTSHYP) are
        # zero. The exchange is that of the alpha part; the XC kernel takes
        # both parts.
        triplet = (spin == 'triplet')

        if comm is None:
            comm = self.comm
            redistribute_xc_molgrid = False
        else:
            # use subcommunicators
            redistribute_xc_molgrid = True

        comm_rank = comm.Get_rank()

        screening = eri_dict['screening']

        molgrid = dft_dict['molgrid']
        gs_density = dft_dict['gs_density']
        gs_dm_gost = self._gostshyp_gs_density
        tessellation_settings = self._gostshyp_tess_info

        # FockComm times the broadcast of the densities and the reduction of
        # the Fock matrices. A rank that finishes its share early waits in the
        # reduction (unless a collective inside the build, such as the RI-J
        # fitting, made it wait there), so on more than one rank FockComm
        # includes that wait.
        comm_t0 = tm.time()

        if comm_rank == mpi_master():
            num_densities = len(dens)
        else:
            num_densities = None
        num_densities = comm.bcast(num_densities, root=mpi_master())

        if comm_rank != mpi_master():
            dens = [None for idx in range(num_densities)]

        for idx in range(num_densities):
            dens[idx] = comm.bcast(dens[idx], root=mpi_master())

        # NOTE: the factors are built on the master only and must be broadcast.
        # A rank without them takes use_ri_jk as false and builds its share
        # from the four-center integrals, and the reduction below adds that to
        # the RI share of the master without an error.
        dens_factors = comm.bcast(dens_factors, root=mpi_master())

        if profiler is not None:
            profiler.add_timing_info('FockComm', tm.time() - comm_t0)

        thresh_int = int(-math.log10(self.eri_thresh))

        t0 = tm.time()

        fock_drv = FockDriver(comm)
        fock_drv.set_block_size_factor(self._block_size_factor)

        # determine fock_type and exchange_scaling_factor
        fock_type = '2jk'
        exchange_scaling_factor = 1.0
        if self._dft:
            if self.xcfun.is_hybrid():
                fock_type = '2jkx'
                exchange_scaling_factor = self.xcfun.get_frac_exact_exchange()
            else:
                fock_type = 'j'
                exchange_scaling_factor = 0.0

        # further determine exchange_scaling_factor, erf_k_coef and omega
        need_omega = (self._dft and self.xcfun.is_range_separated())
        if need_omega:
            exchange_scaling_factor = (self.xcfun.get_rs_alpha() +
                                       self.xcfun.get_rs_beta())
            erf_k_coef = -self.xcfun.get_rs_beta()
            omega = self.xcfun.get_rs_omega()
        else:
            erf_k_coef, omega = None, None

        fock_arrays = []

        # RI-JK takes the whole batch at once, as the left factor is
        # transformed once for all of it, so it replaces the loop below.
        use_ri_jk = (self._uses_ri_jk() and fock_type != 'j' and
                     dens_factors is not None)

        # The SIMD RI-J driver takes the whole batch too: every density is
        # fitted against the same integrals, and the right-hand sides of the
        # fittings are reduced in one collective for the batch rather than one
        # per density. A triplet has no Coulomb term.
        use_ri_coulomb = (self._uses_ri_coulomb() and fock_type == 'j' and
                          not triplet)

        # A triplet has no Coulomb term and a pure functional no exact
        # exchange: the two-electron part is zero.
        triplet_zero = (triplet and fock_type == 'j')

        if triplet_zero:
            fock_arrays = [np.zeros(d.shape) for d in dens]

        elif use_ri_coulomb:
            fock_arrays = ri_j_coulomb_matrices(self, dens, comm)

        elif use_ri_jk and triplet:
            fock_arrays = [
                -k for k in ri_jk_exchange_matrices(
                    self, basis, dens_factors, exchange_scaling_factor,
                    erf_k_coef if need_omega else 0.0)
            ]

        elif use_ri_jk:
            # For a range-separated hybrid the attenuated exchange is
            # subtracted inside the same call, in the same pass over the
            # auxiliary basis. The four-center correction in the loop below is
            # not reached: the loop runs zero times on this path.
            fock_arrays = self._comp_ri_jk_fock(
                basis, dens_factors, exchange_scaling_factor,
                erf_k_coef if need_omega else 0.0)

        four_center = not (use_ri_jk or use_ri_coulomb or triplet_zero)

        for idx in range(num_densities if four_center else 0):
            if self.ri_coulomb:
                assert_msg_critical(
                    fock_type == 'j',
                    'LinearSolver: RI is only applicable to pure DFT functional'
                )

            den_mat_for_fock = make_matrix(basis, mat_t.general)
            den_mat_for_fock.set_values(dens[idx])

            if triplet:
                # the scaled exchange alone
                fock_mat = fock_drv.compute(screening, den_mat_for_fock, 'kx',
                                            exchange_scaling_factor, 0.0,
                                            thresh_int)

                fock_np = -fock_mat.to_numpy()

            else:
                fock_mat = fock_drv.compute(screening, den_mat_for_fock,
                                            fock_type, exchange_scaling_factor,
                                            0.0, thresh_int)

                fock_np = fock_mat.to_numpy()

            fock_mat = Matrix()

            if fock_type == 'j':
                # for pure functional
                fock_np *= 2.0

            if need_omega:
                # for range-separated functional
                fock_mat = fock_drv.compute(screening, den_mat_for_fock,
                                            'kx_rs', erf_k_coef, omega,
                                            thresh_int)

                fock_np -= fock_mat.to_numpy()
                fock_mat = Matrix()

            fock_arrays.append(fock_np)

        if profiler is not None:
            profiler.add_timing_info('FockERI', tm.time() - t0)

        if self._dft:
            t0 = tm.time()

            if redistribute_xc_molgrid:
                molgrid.re_distribute_counts_and_displacements(
                    comm.Get_rank(), comm.Get_size())

            xc_drv = XCIntegrator()

            if self.xc_screening_threshold is not None:
                xc_drv.set_screening_threshold(self.xc_screening_threshold)

            xc_drv.integrate_fxc_fock(fock_arrays,
                                      molecule,
                                      basis,
                                      dens,
                                      gs_density,
                                      molgrid,
                                      self.xcfun,
                                      spin=spin)

            if profiler is not None:
                profiler.add_timing_info('FockXC', tm.time() - t0)

        if self._pe and not triplet:
            t0 = tm.time()
            for idx in range(num_densities):
                # closed-shell density only
                dm = dens[idx] * 2.0
                V_emb = self._compute_pe_fock(dm, comm)
                if comm_rank == mpi_master():
                    fock_arrays[idx] += V_emb

            if profiler is not None:
                profiler.add_timing_info('FockPE', tm.time() - t0)

        if self._cpcm and not triplet:

            t0 = tm.time()

            if cpcm_non_equilibrium is None:
                cpcm_non_equilibrium = self.non_equilibrium_solv
            if isinstance(cpcm_non_equilibrium, (bool, np.bool_)):
                cpcm_non_equilibrium = [cpcm_non_equilibrium] * num_densities
            assert_msg_critical(
                len(cpcm_non_equilibrium) == num_densities,
                f'{type(self).__name__}._comp_lr_fock: expected one ' +
                'cpcm_non_equilibrium for each density')

            for idx in range(num_densities):
                Fock_sol = self.cpcm_drv.compute_response_fock(
                    molecule, basis, dens[idx] * 2.0, self.cpcm_cg_thresh,
                    cpcm_non_equilibrium[idx])

                if comm_rank == mpi_master():
                    fock_arrays[idx] += Fock_sol

            if profiler is not None:
                profiler.add_timing_info('FockCPCM', tm.time() - t0)

        if self._gostshyp and not triplet:

            t0 = tm.time()
            gs_dm = gs_dm_gost[0]

            for idx in range(num_densities):

                dm = dens[idx]

                # closed-shell density only
                fock_gost = self._gostshyp_drv.gostshyp_rsp_contrib(gs_dm * 2.0,
                                                                    dm * 2.0,
                                                                    tessellation_settings)

                if comm_rank == mpi_master():
                    fock_arrays[idx] += fock_gost

            if profiler is not None:
                profiler.add_timing_info('FockGOST', tm.time() - t0)

        comm_t0 = tm.time()

        for idx in range(len(fock_arrays)):
            fock_arrays[idx] = comm.reduce(fock_arrays[idx], root=mpi_master())

        if profiler is not None:
            profiler.add_timing_info('FockComm', tm.time() - comm_t0)

        if comm_rank == mpi_master():
            return fock_arrays
        else:
            return None

    def _comp_ri_jk_fock(self,
                         basis,
                         dens_factors,
                         exchange_scaling_factor,
                         erf_exchange_scaling_factor=0.0):
        """
        Computes the two-electron part for a batch of factorized densities.

        :param basis:
            The AO basis set.
        :param dens_factors:
            The factors, in one of the shapes rijkresponse describes.
        :param exchange_scaling_factor:
            The fraction of exact exchange.
        :param erf_exchange_scaling_factor:
            The coefficient of the exchange of the attenuated operator: the erf
            coefficient of a range-separated hybrid functional, zero otherwise.
            It is subtracted as the plain exchange is, the same number the
            four-center build is passed.

        :return:
            The Fock matrices as numpy arrays, one for each density.
        """

        return ri_jk_fock_matrices(self, basis, dens_factors,
                                   exchange_scaling_factor,
                                   erf_exchange_scaling_factor)

    def _comp_lr_fock_unrestricted(self,
                                   dens,
                                   molecule,
                                   basis,
                                   eri_dict,
                                   dft_dict,
                                   pe_dict,
                                   profiler=None,
                                   comm=None,
                                   dens_factors=None):
        """
        Computes Fock/Fxc matrix (2e part) for linear response calculation.

        :param dens:
            The alpha and beta density matrices, as a pair of lists.
        :param molecule:
            The molecule.
        :param basis:
            The basis set.
        :param eri_dict:
            The dictionary containing ERI information.
        :param dft_dict:
            The dictionary containing DFT information.
        :param pe_dict:
            The dictionary containing PE information.
        :param profiler:
            The profiler.
        :param comm:
            The communicator of the Fock build, None for the solver's
            communicator; a subcommunicator also redistributes the DFT grid.
        :param dens_factors:
            The factors of the alpha and the beta densities, as a pair, for
            RI-JK. None to form the Fock matrices from the densities.

        :return:
            The alpha and beta Fock matrices (2e part), alternating.
        """

        dens_a, dens_b = dens

        if comm is None:
            comm = self.comm
            redistribute_xc_molgrid = False
        else:
            # use subcommunicators
            redistribute_xc_molgrid = True

        comm_rank = comm.Get_rank()

        screening = eri_dict['screening']

        molgrid = dft_dict['molgrid']
        gs_density = dft_dict['gs_density']
        gs_dm_gost = self._gostshyp_gs_density
        tessellation_settings = self._gostshyp_tess_info

        # FockComm is timed as in _comp_lr_fock.
        comm_t0 = tm.time()

        if comm_rank == mpi_master():
            num_densities = len(dens_a)
        else:
            num_densities = None
        num_densities = comm.bcast(num_densities, root=mpi_master())

        if comm_rank != mpi_master():
            dens_a = [None for idx in range(num_densities)]
            dens_b = [None for idx in range(num_densities)]

        for idx in range(num_densities):
            dens_a[idx] = comm.bcast(dens_a[idx], root=mpi_master())
            dens_b[idx] = comm.bcast(dens_b[idx], root=mpi_master())

        # NOTE: the factors are built on the master only and must be broadcast.
        # A rank without them takes use_ri_jk as false and builds its share
        # from the four-center integrals, and the reduction below adds that to
        # the RI share of the master without an error.
        dens_factors = comm.bcast(dens_factors, root=mpi_master())

        if profiler is not None:
            profiler.add_timing_info('FockComm', tm.time() - comm_t0)

        thresh_int = int(-math.log10(self.eri_thresh))

        t0 = tm.time()

        fock_drv = FockDriver(comm)
        fock_drv.set_block_size_factor(self._block_size_factor)

        # determine fock_type and exchange_scaling_factor
        fock_type = '2jk'
        exchange_scaling_factor = 1.0
        if self._dft:
            if self.xcfun.is_hybrid():
                fock_type = '2jkx'
                exchange_scaling_factor = self.xcfun.get_frac_exact_exchange()
            else:
                fock_type = 'j'
                exchange_scaling_factor = 0.0

        # further determine exchange_scaling_factor, erf_k_coef and omega
        need_omega = (self._dft and self.xcfun.is_range_separated())
        if need_omega:
            exchange_scaling_factor = (self.xcfun.get_rs_alpha() +
                                       self.xcfun.get_rs_beta())
            erf_k_coef = -self.xcfun.get_rs_beta()
            omega = self.xcfun.get_rs_omega()
        else:
            erf_k_coef, omega = None, None

        fock_arrays = []

        # RI-JK takes the whole batch at once, as each spin's left factor is
        # transformed once for all of it, so it replaces the loop below. The
        # two spins share only the Coulomb of their summed densities; their
        # occupied orbitals differ. The SIMD RI-J driver takes the whole batch
        # too, and reduces the right-hand sides of its fittings in one
        # collective.
        use_ri_coulomb = (self._uses_ri_coulomb() and fock_type == 'j')

        use_ri_jk = (self._uses_ri_jk() and fock_type != 'j' and
                     dens_factors is not None)

        if use_ri_coulomb:
            fock_arrays = ri_j_coulomb_matrices_unrestricted(
                self, dens_a, dens_b, comm)

        elif use_ri_jk:
            # For a range-separated functional the attenuated exchange is
            # subtracted inside the same call. The four-center correction in
            # the loop below is not reached: the loop runs zero times on this
            # path.
            factors_a, factors_b = dens_factors

            fock_arrays = ri_jk_fock_matrices_unrestricted(
                self, basis, factors_a, factors_b, exchange_scaling_factor,
                erf_k_coef if need_omega else 0.0)

        for idx in range(0 if (use_ri_jk or use_ri_coulomb) else num_densities):
            if self.ri_coulomb:
                assert_msg_critical(
                    fock_type == 'j',
                    'LinearSolver: RI is only applicable to pure DFT functional'
                )

            # for now we calculate Ka, Kb and Jab separately for open-shell
            den_mat_for_Ka = make_matrix(basis, mat_t.general)
            den_mat_for_Ka.set_values(dens_a[idx])

            fock_mat = fock_drv.compute(screening, den_mat_for_Ka, 'kx',
                                        exchange_scaling_factor, 0.0,
                                        thresh_int)
            K_a_np = fock_mat.to_numpy()

            den_mat_for_Kb = make_matrix(basis, mat_t.general)
            den_mat_for_Kb.set_values(dens_b[idx])

            fock_mat = fock_drv.compute(screening, den_mat_for_Kb, 'kx',
                                        exchange_scaling_factor, 0.0,
                                        thresh_int)

            K_b_np = fock_mat.to_numpy()

            den_mat_for_Jab = make_matrix(basis, mat_t.general)
            den_mat_for_Jab.set_values(dens_a[idx] + dens_b[idx])

            fock_mat = fock_drv.compute(screening, den_mat_for_Jab, 'j',
                                        exchange_scaling_factor, 0.0,
                                        thresh_int)

            J_ab_np = fock_mat.to_numpy()

            fock_mat_a_np = J_ab_np - K_a_np
            fock_mat_b_np = J_ab_np - K_b_np

            if need_omega:
                # for range-separated functional
                fock_mat = fock_drv.compute(screening, den_mat_for_Ka, 'kx_rs',
                                            erf_k_coef, omega, thresh_int)

                fock_mat_a_np -= fock_mat.to_numpy()

                fock_mat = fock_drv.compute(screening, den_mat_for_Kb, 'kx_rs',
                                            erf_k_coef, omega, thresh_int)

                fock_mat_b_np -= fock_mat.to_numpy()

            den_mat_for_Ka = Matrix()
            den_mat_for_Kb = Matrix()
            den_mat_for_Jab = Matrix()
            fock_mat = Matrix()

            fock_arrays.append(fock_mat_a_np)
            fock_arrays.append(fock_mat_b_np)

        if profiler is not None:
            profiler.add_timing_info('FockERI', tm.time() - t0)

        if self._dft:
            t0 = tm.time()

            if redistribute_xc_molgrid:
                molgrid.re_distribute_counts_and_displacements(
                    comm.Get_rank(), comm.Get_size())

            dens_a_and_b = []
            for da, db in zip(dens_a, dens_b):
                dens_a_and_b.append(da)
                dens_a_and_b.append(db)

            xc_drv = XCIntegrator()

            if self.xc_screening_threshold is not None:
                xc_drv.set_screening_threshold(self.xc_screening_threshold)

            xc_drv.integrate_fxc_fock(fock_arrays, molecule, basis,
                                      dens_a_and_b, gs_density, molgrid,
                                      self.xcfun)

            if profiler is not None:
                profiler.add_timing_info('FockXC', tm.time() - t0)

        if self._pe:
            t0 = tm.time()

            for idx in range(num_densities):
                dm = dens_a[idx] + dens_b[idx]
                V_emb = self._compute_pe_fock(dm, comm)

                if comm_rank == mpi_master():
                    fock_arrays[idx * 2 + 0] += V_emb
                    fock_arrays[idx * 2 + 1] += V_emb

            if profiler is not None:
                profiler.add_timing_info('FockPE', tm.time() - t0)

        if self._cpcm:
            t0 = tm.time()

            for idx in range(num_densities):
                Fock_sol = self.cpcm_drv.compute_response_fock(
                    molecule, basis, dens_a[idx] + dens_b[idx],
                    self.cpcm_cg_thresh, self.non_equilibrium_solv)

                if comm_rank == mpi_master():
                    fock_arrays[idx * 2 + 0] += Fock_sol
                    fock_arrays[idx * 2 + 1] += Fock_sol

            if profiler is not None:
                profiler.add_timing_info('FockCPCM', tm.time() - t0)

        # TODO: validate GOSTSHYP implementation for unrestricted case
        assert_msg_critical(
            not self._gostshyp,
            'LinearSolver: GOSTSHYP is not supported for unrestricted case yet')

        if self._gostshyp:

            t0 = tm.time()

            gs_dm_a = gs_dm_gost[0]
            gs_dm_b = gs_dm_gost[1]

            for idx in range(num_densities):

                fock_gost = self._gostshyp_drv.gostshyp_rsp_contrib(gs_dm_a + gs_dm_b,
                                                                    dens_a[idx] + dens_b[idx],
                                                                    tessellation_settings)

                if comm_rank == mpi_master():
                    fock_arrays[idx * 2 + 0] += fock_gost
                    fock_arrays[idx * 2 + 1] += fock_gost

            if profiler is not None:
                profiler.add_timing_info('FockGOST', tm.time() - t0)

        comm_t0 = tm.time()

        for idx in range(num_densities):
            fock_arrays[idx * 2 + 0] = comm.reduce(fock_arrays[idx * 2 + 0],
                                                   root=mpi_master())
            fock_arrays[idx * 2 + 1] = comm.reduce(fock_arrays[idx * 2 + 1],
                                                   root=mpi_master())

        if profiler is not None:
            profiler.add_timing_info('FockComm', tm.time() - comm_t0)

        if comm_rank == mpi_master():
            return fock_arrays
        else:
            return None

    def _e2n_half_size_single_comm_unrestricted(self,
                                                vecs_ger,
                                                vecs_ung,
                                                molecule,
                                                basis,
                                                scf_results,
                                                eri_dict,
                                                dft_dict,
                                                pe_dict,
                                                profiler=None):
        """
        Computes the E2 b matrix vector products and appends the trial and
        sigma vectors to the reduced space.

        :param vecs_ger:
            The gerade trial vectors in half-size.
        :param vecs_ung:
            The ungerade trial vectors in half-size.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param eri_dict:
            The dictionary containing ERI information.
        :param dft_dict:
            The dictionary containing DFT information.
        :param pe_dict:
            The dictionary containing PE information.
        :param profiler:
            The profiler.
        """

        n_ger = vecs_ger.shape(1)
        n_ung = vecs_ung.shape(1)

        n_general = min(n_ger, n_ung)
        n_extra_ger = n_ger - n_general
        n_extra_ung = n_ung - n_general

        prep_t0 = tm.time()

        # prepare molecular orbitals

        if self.rank == mpi_master():
            assert_msg_critical(
                vecs_ger.data.ndim == 2 and vecs_ung.data.ndim == 2,
                'LinearSolver._e2n_half_size: '
                'invalid shape of trial vectors')

            assert_msg_critical(
                vecs_ger.shape(0) == vecs_ung.shape(0),
                'LinearSolver._e2n_half_size: '
                'inconsistent shape of trial vectors')

            # The build works on real arrays on every path; the damped
            # response stores a complex vector as its real and imaginary parts.
            # A complex array would lose its imaginary part in the four-center
            # build without an error.
            assert_msg_critical(
                not np.iscomplexobj(vecs_ger.data) and
                not np.iscomplexobj(vecs_ung.data),
                'LinearSolver: the trial vectors have to be arrays of real ' +
                'numbers (complex ones as their real and imaginary parts), ' +
                'not arrays of complex numbers')

            mo_a = scf_results['C_alpha']
            mo_b = scf_results['C_beta']

            fa = scf_results['F_alpha']
            fb = scf_results['F_beta']

            nocc_a = molecule.number_of_alpha_occupied_orbitals(basis)
            nocc_b = molecule.number_of_beta_occupied_orbitals(basis)

            norb = mo_a.shape[1]

            if getattr(self, 'core_excitation', False):
                core_exc_orb_inds_a = list(range(
                    self.num_core_orbitals)) + list(range(nocc_a, norb))
                core_exc_orb_inds_b = list(range(
                    self.num_core_orbitals)) + list(range(nocc_b, norb))
                mo_core_exc_a = mo_a[:, core_exc_orb_inds_a]
                mo_core_exc_b = mo_b[:, core_exc_orb_inds_b]
                fa_mo = np.linalg.multi_dot(
                    [mo_core_exc_a.T, fa, mo_core_exc_a])
                fb_mo = np.linalg.multi_dot(
                    [mo_core_exc_b.T, fb, mo_core_exc_b])
            else:
                fa_mo = np.linalg.multi_dot([mo_a.T, fa, mo_a])
                fb_mo = np.linalg.multi_dot([mo_b.T, fb, mo_b])

        else:
            nocc_a = None
            norb = None

        nocc_a, norb = self.comm.bcast((nocc_a, norb), root=mpi_master())

        # determine number of batches

        n_ao = mo_a.shape[0] if self.rank == mpi_master() else None

        n_total = n_general + n_extra_ger + n_extra_ung

        # The memory the exchange-correlation integration holds once per
        # build, whatever the number of densities; both batch sizes below
        # subtract it.
        call_memory = None

        if self.rank == mpi_master():
            call_memory = self._xc_call_memory(molecule, basis, dft_dict,
                                               True)

        if self._uses_ri_jk() or self._uses_ri_coulomb():
            # As in _e2n_half_size_single_comm, for both spins: each RI-JK
            # right factor is n_ao by nocc_a and n_ao by nocc_b, which bound
            # the core excitation case.
            density_memory = None

            if self.rank == mpi_master():
                density_memory = self._ri_density_memory(
                    molecule, basis, dft_dict, n_ao,
                    _RI_BATCH_MATRICES_UNRESTRICTED,
                    2 * (nocc_a + nocc_b) if self._uses_ri_jk() else 0, 2)

            batch_size = get_ri_batch_size(self.batch_size, n_total, n_ao,
                                           density_memory, self.comm,
                                           call_memory)
            self._note_ri_batch_memory(density_memory,
                                       min(batch_size, n_total))
        else:
            batch_size = get_four_center_batch_size(self.batch_size, n_total,
                                                    n_ao, self.comm,
                                                    call_memory)
        num_batches = get_number_of_batches(n_total, batch_size, self.comm)

        if profiler is not None:
            profiler.add_timing_info('PreProc', tm.time() - prep_t0)

        vecs_e2_ger_data = None
        vecs_e2_ung_data = None

        # go through batches

        if self.rank == mpi_master() and self.print_level > 1:
            batch_str = f'Processing {n_total} Fock build'
            if n_total > 1:
                batch_str += 's'
            batch_str += '...'
            self.ostream.print_info(batch_str)
            self.ostream.print_blank()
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

            # form density matrices

            batch_start = batch_size * batch_ind
            batch_end = min(batch_start + batch_size, n_total)

            if self.rank == mpi_master():
                dks_a = []
                kns_a = []
                dks_b = []
                kns_b = []
            else:
                dks_a = None
                kns_a = None
                dks_b = None
                kns_b = None

            # The factors of each spin's densities for RI-JK, None otherwise.
            # The left factor of a spin is the occupied orbitals of that spin
            # the trial vectors excite from (the core ones for core
            # excitation), so each spin has its own set.
            ri_jk_factors = None

            if self.rank == mpi_master() and self._uses_ri_jk():
                occ_inds_a, vir_inds_a = self._get_excitation_orbital_indices(
                    nocc_a, norb)
                occ_inds_b, vir_inds_b = self._get_excitation_orbital_indices(
                    nocc_b, norb)
                ri_jk_factors = ((mo_a[:, occ_inds_a], [], []),
                                 (mo_b[:, occ_inds_b], [], []))
                ri_jk_spins = ((ri_jk_factors[0], mo_a[:, vir_inds_a],
                                len(occ_inds_a), len(vir_inds_a)),
                               (ri_jk_factors[1], mo_b[:, vir_inds_b],
                                len(occ_inds_b), len(vir_inds_b)))

            prep_t0 = tm.time()

            for col in range(batch_start, batch_end):

                # determine vec_type

                if col < n_general:
                    vec_type = 'general'
                elif n_extra_ger > 0:
                    vec_type = 'gerade'
                elif n_extra_ung > 0:
                    vec_type = 'ungerade'

                # form full-size vec

                if getattr(self, 'core_excitation', False):
                    n_ov_a = self.num_core_orbitals * (norb - nocc_a)
                else:
                    n_ov_a = nocc_a * (norb - nocc_a)

                if vec_type == 'general':
                    v_ger = vecs_ger.get_full_vector(col)
                    v_ung = vecs_ung.get_full_vector(col)
                    if self.rank == mpi_master():
                        v_ger_a = v_ger[:n_ov_a]
                        v_ger_b = v_ger[n_ov_a:]
                        v_ung_a = v_ung[:n_ov_a]
                        v_ung_b = v_ung[n_ov_a:]
                        # full-size trial vector
                        vec_a = np.hstack((v_ger_a, v_ger_a))
                        vec_a += np.hstack((v_ung_a, -v_ung_a))
                        vec_b = np.hstack((v_ger_b, v_ger_b))
                        vec_b += np.hstack((v_ung_b, -v_ung_b))

                elif vec_type == 'gerade':
                    v_ger = vecs_ger.get_full_vector(col)
                    if self.rank == mpi_master():
                        v_ger_a = v_ger[:n_ov_a]
                        v_ger_b = v_ger[n_ov_a:]
                        # full-size gerade trial vector
                        vec_a = np.hstack((v_ger_a, v_ger_a))
                        vec_b = np.hstack((v_ger_b, v_ger_b))

                elif vec_type == 'ungerade':
                    v_ung = vecs_ung.get_full_vector(col)
                    if self.rank == mpi_master():
                        v_ung_a = v_ung[:n_ov_a]
                        v_ung_b = v_ung[n_ov_a:]
                        # full-size ungerade trial vector
                        vec_a = np.hstack((v_ung_a, -v_ung_a))
                        vec_b = np.hstack((v_ung_b, -v_ung_b))

                # build density

                if self.rank == mpi_master():
                    half_size_a = vec_a.shape[0] // 2
                    half_size_b = vec_b.shape[0] // 2

                    if getattr(self, 'core_excitation', False):
                        kn_a = self.lrvec2mat(vec_a, nocc_a, norb,
                                              self.num_core_orbitals)
                        kn_b = self.lrvec2mat(vec_b, nocc_b, norb,
                                              self.num_core_orbitals)
                        dak = self.commut_mo_density(kn_a, nocc_a,
                                                     self.num_core_orbitals)
                        dbk = self.commut_mo_density(kn_b, nocc_b,
                                                     self.num_core_orbitals)
                        core_exc_orb_inds_a = list(range(
                            self.num_core_orbitals)) + list(range(nocc_a, norb))
                        core_exc_orb_inds_b = list(range(
                            self.num_core_orbitals)) + list(range(nocc_b, norb))
                        mo_core_exc_a = mo_a[:, core_exc_orb_inds_a]
                        mo_core_exc_b = mo_b[:, core_exc_orb_inds_b]
                        dak = np.linalg.multi_dot(
                            [mo_core_exc_a, dak, mo_core_exc_a.T])
                        dbk = np.linalg.multi_dot(
                            [mo_core_exc_b, dbk, mo_core_exc_b.T])
                    else:
                        kn_a = self.lrvec2mat(vec_a, nocc_a, norb)
                        kn_b = self.lrvec2mat(vec_b, nocc_b, norb)
                        dak = self.commut_mo_density(kn_a, nocc_a)
                        dbk = self.commut_mo_density(kn_b, nocc_b)
                        dak = np.linalg.multi_dot([mo_a, dak, mo_a.T])
                        dbk = np.linalg.multi_dot([mo_b, dbk, mo_b.T])

                    # The same densities as factors, spin by spin, as in
                    # _e2n_half_size_single_comm: each density is
                    # C(occ) R1^T + R2 C(occ)^T with the occupied orbitals of
                    # that spin the trial vectors excite from.
                    if ri_jk_factors is not None:
                        for (factors, mo_vir_exc, n_occ_exc,
                             n_vir_exc), vec_spin in zip(ri_jk_spins,
                                                         (vec_a, vec_b)):
                            n_ov = n_occ_exc * n_vir_exc
                            zmat = vec_spin[:n_ov].reshape(n_occ_exc, n_vir_exc)
                            ymat = vec_spin[n_ov:].reshape(n_occ_exc, n_vir_exc)
                            factors[1].append(-np.matmul(mo_vir_exc, zmat.T))
                            factors[2].append(np.matmul(mo_vir_exc, ymat.T))

                    dks_a.append(dak)
                    dks_b.append(dbk)
                    kns_a.append(kn_a)
                    kns_b.append(kn_b)

            if profiler is not None:
                profiler.add_timing_info('PreProc', tm.time() - prep_t0)

            # form Fock matrices

            fock = self._comp_lr_fock_unrestricted(
                (dks_a, dks_b), molecule, basis, eri_dict, dft_dict, pe_dict,
                profiler, dens_factors=ri_jk_factors)

            if profiler is not None:
                # only increment FockCount on master rank
                if self.rank == mpi_master():
                    # Jab, Ka and Kb: three Fock builds per open-shell density
                    profiler.add_timing_info('_FockCount_', len(dks_a) * 3)

            prep_t0 = tm.time()

            if self.rank == mpi_master():
                raw_fock_ger_a = []
                raw_fock_ung_a = []
                raw_fock_ger_b = []
                raw_fock_ung_b = []

                raw_kns_ger_a = []
                raw_kns_ung_a = []
                raw_kns_ger_b = []
                raw_kns_ung_b = []

                for col in range(batch_start, batch_end):
                    ifock = col - batch_start
                    fock_a_np = fock[ifock * 2 + 0]
                    fock_b_np = fock[ifock * 2 + 1]

                    if col < n_general:
                        raw_fock_ger_a.append(0.5 * (fock_a_np - fock_a_np.T))
                        raw_fock_ung_a.append(0.5 * (fock_a_np + fock_a_np.T))
                        raw_kns_ger_a.append(0.5 *
                                             (kns_a[ifock] + kns_a[ifock].T))
                        raw_kns_ung_a.append(0.5 *
                                             (kns_a[ifock] - kns_a[ifock].T))
                        raw_fock_ger_b.append(0.5 * (fock_b_np - fock_b_np.T))
                        raw_fock_ung_b.append(0.5 * (fock_b_np + fock_b_np.T))
                        raw_kns_ger_b.append(0.5 *
                                             (kns_b[ifock] + kns_b[ifock].T))
                        raw_kns_ung_b.append(0.5 *
                                             (kns_b[ifock] - kns_b[ifock].T))

                    elif n_extra_ger > 0:
                        raw_fock_ger_a.append(0.5 * (fock_a_np - fock_a_np.T))
                        raw_kns_ger_a.append(0.5 *
                                             (kns_a[ifock] + kns_a[ifock].T))
                        raw_fock_ger_b.append(0.5 * (fock_b_np - fock_b_np.T))
                        raw_kns_ger_b.append(0.5 *
                                             (kns_b[ifock] + kns_b[ifock].T))

                    elif n_extra_ung > 0:
                        raw_fock_ung_a.append(0.5 * (fock_a_np + fock_a_np.T))
                        raw_kns_ung_a.append(0.5 *
                                             (kns_a[ifock] - kns_a[ifock].T))
                        raw_fock_ung_b.append(0.5 * (fock_b_np + fock_b_np.T))
                        raw_kns_ung_b.append(0.5 *
                                             (kns_b[ifock] - kns_b[ifock].T))

                fock_a = raw_fock_ger_a + raw_fock_ung_a
                kns_a = raw_kns_ger_a + raw_kns_ung_a
                fock_b = raw_fock_ger_b + raw_fock_ung_b
                kns_b = raw_kns_ger_b + raw_kns_ung_b

                batch_ger = len(raw_fock_ger_a)
                batch_ung = len(raw_fock_ung_a)

            e2_ger_a = None
            e2_ung_a = None
            e2_ger_b = None
            e2_ung_b = None

            fock_ger_a = None
            fock_ung_a = None
            fock_ger_b = None
            fock_ung_b = None

            if self.rank == mpi_master():

                e2_ger_a = np.zeros((half_size_a, batch_ger))
                e2_ung_a = np.zeros((half_size_a, batch_ung))
                e2_ger_b = np.zeros((half_size_b, batch_ger))
                e2_ung_b = np.zeros((half_size_b, batch_ung))

                if self.nonlinear:
                    fock_ger_a = np.zeros((norb**2, batch_ger))
                    fock_ung_a = np.zeros((norb**2, batch_ung))
                    fock_ger_b = np.zeros((norb**2, batch_ger))
                    fock_ung_b = np.zeros((norb**2, batch_ung))

                for ifock in range(batch_ger + batch_ung):
                    fak = fock_a[ifock]
                    fbk = fock_b[ifock]

                    if getattr(self, 'core_excitation', False):
                        core_exc_orb_inds_a = list(range(
                            self.num_core_orbitals)) + list(range(nocc_a, norb))
                        core_exc_orb_inds_b = list(range(
                            self.num_core_orbitals)) + list(range(nocc_b, norb))
                        mo_core_exc_a = mo_a[:, core_exc_orb_inds_a]
                        mo_core_exc_b = mo_b[:, core_exc_orb_inds_b]
                        fak_mo = np.linalg.multi_dot(
                            [mo_core_exc_a.T, fak, mo_core_exc_a])
                        fbk_mo = np.linalg.multi_dot(
                            [mo_core_exc_b.T, fbk, mo_core_exc_b])
                    else:
                        fak_mo = np.linalg.multi_dot([mo_a.T, fak, mo_a])
                        fbk_mo = np.linalg.multi_dot([mo_b.T, fbk, mo_b])

                    kfa_mo = self.commut(fa_mo.T, kns_a[ifock])
                    kfb_mo = self.commut(fb_mo.T, kns_b[ifock])

                    fat_mo = fak_mo + kfa_mo
                    fbt_mo = fbk_mo + kfb_mo

                    if getattr(self, 'core_excitation', False):
                        gmo_a = -self.commut_mo_density(fat_mo, nocc_a,
                                                        self.num_core_orbitals)
                        gmo_b = -self.commut_mo_density(fbt_mo, nocc_b,
                                                        self.num_core_orbitals)
                        gmo_vec_halfsize_a = self.lrmat2vec(
                            gmo_a, nocc_a, norb,
                            self.num_core_orbitals)[:half_size_a]
                        gmo_vec_halfsize_b = self.lrmat2vec(
                            gmo_b, nocc_b, norb,
                            self.num_core_orbitals)[:half_size_b]
                    else:
                        gmo_a = -self.commut_mo_density(fat_mo, nocc_a)
                        gmo_b = -self.commut_mo_density(fbt_mo, nocc_b)
                        gmo_vec_halfsize_a = self.lrmat2vec(
                            gmo_a, nocc_a, norb)[:half_size_a]
                        gmo_vec_halfsize_b = self.lrmat2vec(
                            gmo_b, nocc_b, norb)[:half_size_b]

                    # fak_mo_vec uses the full MO coefficient matrix since
                    # it is only for fock_ger/fock_ung in nonlinear response
                    if self.nonlinear:
                        fak_mo_vec = np.linalg.multi_dot(
                            [mo_a.T, fak, mo_a]).reshape(norb**2)
                        fbk_mo_vec = np.linalg.multi_dot(
                            [mo_b.T, fbk, mo_b]).reshape(norb**2)

                    if ifock < batch_ger:
                        e2_ger_a[:, ifock] = -gmo_vec_halfsize_a
                        e2_ger_b[:, ifock] = -gmo_vec_halfsize_b
                        if self.nonlinear:
                            fock_ger_a[:, ifock] = fak_mo_vec
                            fock_ger_b[:, ifock] = fbk_mo_vec
                    else:
                        e2_ung_a[:, ifock - batch_ger] = -gmo_vec_halfsize_a
                        e2_ung_b[:, ifock - batch_ger] = -gmo_vec_halfsize_b
                        if self.nonlinear:
                            fock_ung_a[:, ifock - batch_ger] = fak_mo_vec
                            fock_ung_b[:, ifock - batch_ger] = fbk_mo_vec

                # put alpha and beta together
                e2_ger = np.vstack((e2_ger_a, e2_ger_b))
                e2_ung = np.vstack((e2_ung_a, e2_ung_b))

            else:
                e2_ger = None
                e2_ung = None

            dist_e2_ger = DistributedArray(e2_ger, self.comm)
            dist_e2_ung = DistributedArray(e2_ung, self.comm)

            if vecs_e2_ger_data is None:
                vecs_e2_ger_data = dist_e2_ger.data.copy()
            else:
                vecs_e2_ger_data = np.hstack(
                    (vecs_e2_ger_data, dist_e2_ger.data))

            if vecs_e2_ung_data is None:
                vecs_e2_ung_data = dist_e2_ung.data.copy()
            else:
                vecs_e2_ung_data = np.hstack(
                    (vecs_e2_ung_data, dist_e2_ung.data))

            if self.nonlinear:
                # TODO: unrestricted for nonlinear
                pass

            if profiler is not None:
                profiler.add_timing_info('PostProc', tm.time() - prep_t0)

        prep_t0 = tm.time()

        # append sigma and trial vectors only once

        vecs_e2_ger = DistributedArray(vecs_e2_ger_data,
                                       self.comm,
                                       distribute=False)

        vecs_e2_ung = DistributedArray(vecs_e2_ung_data,
                                       self.comm,
                                       distribute=False)

        self._append_sigma_vectors(vecs_e2_ger, vecs_e2_ung)

        self._append_trial_vectors(vecs_ger, vecs_ung)

        if profiler is not None:
            profiler.add_timing_info('PostProc', tm.time() - prep_t0)

    def _write_checkpoint(self, molecule, basis, dft_dict, pe_dict, labels):
        """
        Writes checkpoint file.

        :param molecule:
            The molecule.
        :param basis:
            The basis set.
        :param dft_dict:
            The dictionary containing DFT information.
        :param pe_dict:
            The dictionary containing PE information.
        :param labels:
            The list of labels.
        """

        if self.checkpoint_file is None and self.filename is None:
            return

        if self.checkpoint_file is None and self.filename is not None:
            self.checkpoint_file = f'{self.filename}_rsp.h5'

        t0 = tm.time()

        if self.rank == mpi_master():
            # No ostream: the arrays are added below, and the line about the
            # file is printed after them.
            success = write_rsp_hdf5(self.checkpoint_file, [], [], molecule,
                                     basis, dft_dict, pe_dict, None)
        else:
            success = False
        success = self.comm.bcast(success, root=mpi_master())

        if success:
            self._write_settings_to_checkpoint(self.checkpoint_file)

            if self.nonlinear:
                dist_arrays = [
                    self._dist_bger, self._dist_bung, self._dist_e2bger,
                    self._dist_e2bung, self._dist_fock_ger, self._dist_fock_ung
                ]
            else:
                dist_arrays = [
                    self._dist_bger, self._dist_bung, self._dist_e2bger,
                    self._dist_e2bung
                ]

            for dist_array, label in zip(dist_arrays, labels):
                dist_array.append_to_hdf5_file(self.checkpoint_file, label)

            self.ostream.print_info(
                f'Checkpoint written to file: {self.checkpoint_file} ' +
                f'(took {tm.time() - t0:.2f} sec).')
            self.ostream.print_blank()

    def _graceful_exit(self, molecule, basis, dft_dict, pe_dict, labels):
        """
        Gracefully exits the program.

        :param molecule:
            The molecule.
        :param basis:
            The basis set.
        :param dft_dict:
            The dictionary containing DFT information.
        :param pe_dict:
            The dictionary containing PE information.
        :param labels:
            The list of labels.

        :return:
            The return code.
        """

        self.ostream.print_blank()
        self.ostream.print_info('Preparing for a graceful termination...')
        self.ostream.print_blank()
        self.ostream.flush()

        self._write_checkpoint(molecule, basis, dft_dict, pe_dict, labels)

        self.ostream.print_info('...done.')
        self.ostream.print_blank()
        self.ostream.print_info('Exiting program.')
        self.ostream.print_blank()
        self.ostream.flush()

        sys.exit(0)

    def _need_graceful_exit(self, next_iter_in_hours):
        """
        Checks if a graceful exit is needed.

        :param next_iter_in_hours:
            The predicted time for the next iteration in hours.

        :return:
            True if a graceful exit is needed, False otherwise.
        """

        need_exit = False

        if self.program_end_time is not None:
            remaining_hours = (self.program_end_time -
                               datetime.now()).total_seconds() / 3600
            # exit gracefully when the remaining time is not sufficient to
            # complete the next iteration (plus 25% to be on the safe side).
            if remaining_hours < next_iter_in_hours * 1.25:
                need_exit = True

        need_exit = self.comm.bcast(need_exit, root=mpi_master())

        return need_exit

    def _print_header(self, title, nstates=None, n_freqs=None, n_points=None):
        """
        Prints linear response solver setup header to output stream.

        :param title:
            The name of the solver.
        :param nstates:
            The number of excited states (TDA/RPA).
        :param n_freqs:
            The number of frequencies (LR/CPP).
        :param n_points:
            The number of integration points (C6).
        """

        self.ostream.print_blank()
        self.ostream.print_header('{:s} Setup'.format(title))
        self.ostream.print_header('=' * (len(title) + 8))
        self.ostream.print_blank()

        str_width = 60

        # print solver-specific info

        if nstates is not None:
            cur_str = 'Number of States                : ' + str(nstates)
            self.ostream.print_header(cur_str.ljust(str_width))
        if getattr(self, 'spin', 'singlet') == 'triplet':
            cur_str = 'Spin of Excited States          : Triplet'
            self.ostream.print_header(cur_str.ljust(str_width))
        if n_freqs is not None:
            cur_str = 'Number of Frequencies           : ' + str(n_freqs)
            self.ostream.print_header(cur_str.ljust(str_width))
        if n_points is not None:
            cur_str = 'Number of Integration Points    : ' + str(n_points)
            self.ostream.print_header(cur_str.ljust(str_width))

        # print general info

        cur_str = 'Max. Number of Iterations       : ' + str(self.max_iter)
        self.ostream.print_header(cur_str.ljust(str_width))
        cur_str = 'Convergence Threshold           : {:.1e}'.format(
            self.conv_thresh)
        self.ostream.print_header(cur_str.ljust(str_width))

        cur_str = 'ERI Screening Threshold         : {:.1e}'.format(
            self.eri_thresh)
        self.ostream.print_header(cur_str.ljust(str_width))

        if self._dft:
            cur_str = 'Exchange-Correlation Functional : '
            cur_str += self.xcfun.get_func_label().upper()
            self.ostream.print_header(cur_str.ljust(str_width))
            grid_level = (get_default_grid_level(self.xcfun)
                          if self.grid_level is None else self.grid_level)
            cur_str = 'Molecular Grid Level            : ' + str(grid_level)
            self.ostream.print_header(cur_str.ljust(str_width))

        if self._cpcm:
            cur_str = 'Solvation Model                 : '
            cur_str += 'C-PCM'
            self.ostream.print_header(cur_str.ljust(str_width))
            cur_str = 'C-PCM Points per Hydrogen Sphere: '
            cur_str += f'{self.cpcm_grid_per_sphere[1]}'
            self.ostream.print_header(cur_str.ljust(str_width))
            cur_str = 'C-PCM Points per non-H Sphere   : '
            cur_str += f'{self.cpcm_grid_per_sphere[0]}'
            self.ostream.print_header(cur_str.ljust(str_width))
            cur_str = 'Non-Equilibrium solvation       : '
            cur_str += f'{self.non_equilibrium_solv}'
            self.ostream.print_header(cur_str.ljust(str_width))
            cur_str = 'C-PCM Dielectric Constant       : '
            cur_str += f'{self.cpcm_epsilon}'
            self.ostream.print_header(cur_str.ljust(str_width))
            if self.non_equilibrium_solv:
                cur_str = 'C-PCM Optical Dielectric Const. : '
                cur_str += f'{self.cpcm_optical_epsilon}'
                self.ostream.print_header(cur_str.ljust(str_width))

        if self._gostshyp:
            cur_str = 'Pressure Model                  : '
            cur_str += 'GOSTSHYP'
            self.ostream.print_header(cur_str.ljust(str_width))
            cur_str = 'Input Pressure                  : '
            cur_str += f'{self.pressure} '
            cur_str += self.pressure_units
            self.ostream.print_header(cur_str.ljust(str_width))
            cur_str = 'vdW Cavity Switching Function   : '
            cur_str += self.gostshyp_discretization.upper()
            self.ostream.print_header(cur_str.ljust(str_width))
            cur_str = 'vdW Sphere Scaling Factor       : '
            cur_str += f'{self.gostshyp_tssf}'
            self.ostream.print_header(cur_str.ljust(str_width))
            cur_str = 'Grid Points per vdW Sphere      : '
            cur_str += f'{self.gostshyp_num_lebedev_points}'
            self.ostream.print_header(cur_str.ljust(str_width))
            cur_str = 'Extension radius for OCC        : '
            cur_str += f'{self.gostshyp_r_ext}'
            self.ostream.print_header(cur_str.ljust(str_width))

        self.ostream.print_blank()
        self.ostream.flush()

    def _print_iteration(self, relative_residual_norm, xvs):
        """
        Prints information of the current iteration. Implemented by the
        derived solvers.

        :param relative_residual_norm:
            The relative residual norms.
        :param xvs:
            The solver-specific values printed with the residual norms.
        """

        return

    def _print_convergence(self, title):
        """
        Prints information after convergence.

        :param title:
            The name of the solver.
        """

        width = 92
        output_conv = '*** '
        if self._is_converged:
            output_conv += '{:s} converged'.format(title)
        else:
            output_conv += '{:s} NOT converged'.format(title)
        output_conv += ' in {:d} iterations. '.format(self._cur_iter + 1)
        output_conv += 'Time: {:.2f} sec'.format(tm.time() - self.start_time)
        self.ostream.print_header(output_conv.ljust(width))
        self.ostream.print_blank()
        self.ostream.print_blank()
        self.ostream.flush()

    def _check_convergence(self, relative_residual_norm):
        """
        Checks convergence.

        :param relative_residual_norm:
            Relative residual norms.
        """

        self._is_converged = False

        if self.rank == mpi_master():
            max_residual = max(relative_residual_norm.values())
            if max_residual < self.conv_thresh:
                self._is_converged = True

        self._is_converged = self.comm.bcast(self._is_converged,
                                             root=mpi_master())

    def _decomp_grad(self, grad):
        """
        Decomposes gradient into gerade and ungerade parts.

        :param grad:
            The gradient.

        :return:
            A tuple containing gerade and ungerade parts of gradient.
        """

        assert_msg_critical(grad.ndim == 1,
                            'LinearSolver._decomp_grad: Expecting a 1D array')

        assert_msg_critical(
            grad.shape[0] % 2 == 0,
            'LinearSolver._decomp_grad: size of array should be even')

        half_size = grad.shape[0] // 2

        # grad may be complex
        grad_T = np.zeros_like(grad)
        grad_T[:half_size] = grad[half_size:]
        grad_T[half_size:] = grad[:half_size]

        ger = 0.5 * (grad + grad_T)[:half_size]
        ung = 0.5 * (grad - grad_T)[:half_size]

        return ger.T, ung.T

    def _get_precond(self, orb_ene, nocc, norb, w):
        """
        Constructs the preconditioner. Implemented by the derived solvers.

        :param orb_ene:
            The orbital energies.
        :param nocc:
            The number of occupied orbitals.
        :param norb:
            The number of orbitals.
        :param w:
            The frequency.

        :return:
            The preconditioner.
        """

        return None

    def _preconditioning(self, precond, v_in):
        """
        Applies the preconditioner to a vector. Implemented by the derived
        solvers.

        :param precond:
            The preconditioner.
        :param v_in:
            The input vector.

        :return:
            The preconditioned vector.
        """

        return None

    def _precond_trials(self, vectors, precond):
        """
        Applies preconditioner to trial vectors.

        :param vectors:
            The set of vectors.
        :param precond:
            The preconditioner.

        :return:
            The preconditioned trial vectors.
        """

        return None, None

    def _setup_trials(self,
                      vectors,
                      precond,
                      dist_bger=None,
                      dist_bung=None,
                      renormalize=True,
                      allow_empty=False):
        """
        Computes orthonormalized trial vectors.

        :param vectors:
            The set of vectors.
        :param precond:
            The preconditioner.
        :param dist_bger:
            The distributed gerade subspace.
        :param dist_bung:
            The distributed ungerade subspace.
        :param renormalize:
            The flag for normalization.
        :param allow_empty:
            If True, return empty sets when no vector is left after the
            projection onto the complement of the subspace and the removal of
            linear dependence, instead of stopping.

        :return:
            The orthonormalized gerade and ungerade trial vectors.
        """

        dist_new_ger, dist_new_ung = self._precond_trials(vectors, precond)

        if self.rank == mpi_master():
            no_trials = (dist_new_ger.data.size == 0 and
                         dist_new_ung.data.size == 0)
            # At the initial guess (no reduced space yet) the vectors are the
            # right-hand sides, and an empty set means that all of them were
            # below norm_thresh after preconditioning.
            if no_trials and dist_bger is None and dist_bung is None:
                self.ostream.print_warning(
                    'All right-hand sides are zero; the response functions '
                    'vanish.')
                self.ostream.flush()
            assert_msg_critical(not no_trials,
                                'LinearSolver: trial vectors are empty')

        if dist_new_ger.data.size == 0:
            dist_new_ger.data = np.zeros((dist_new_ung.shape(0), 0))

        if dist_new_ung.data.size == 0:
            dist_new_ung.data = np.zeros((dist_new_ger.shape(0), 0))

        if dist_bger is not None:
            # t = t - (b (b.T t))
            bT_new_ger = dist_bger.matmul_AtB_allreduce(dist_new_ger, 2.0)
            dist_new_ger_proj = dist_bger.matmul_AB_no_gather(bT_new_ger)
            dist_new_ger.data -= dist_new_ger_proj.data

        if dist_bung is not None:
            # t = t - (b (b.T t))
            bT_new_ung = dist_bung.matmul_AtB_allreduce(dist_new_ung, 2.0)
            dist_new_ung_proj = dist_bung.matmul_AB_no_gather(bT_new_ung)
            dist_new_ung.data -= dist_new_ung_proj.data

        if renormalize:
            has_global_ger_rows = self.comm.allreduce(
                int(dist_new_ger.data.ndim > 0 and dist_new_ger.shape(0) > 0),
                op=MPI.SUM) > 0
            if has_global_ger_rows:
                dist_new_ger = self._remove_linear_dependence_half_size(
                    dist_new_ger, self.lindep_thresh)
                dist_new_ger = self._orthogonalize_gram_schmidt_half_size(
                    dist_new_ger)
                dist_new_ger = self._normalize_half_size(dist_new_ger)

            has_global_ung_rows = self.comm.allreduce(
                int(dist_new_ung.data.ndim > 0 and dist_new_ung.shape(0) > 0),
                op=MPI.SUM) > 0
            if has_global_ung_rows:
                dist_new_ung = self._remove_linear_dependence_half_size(
                    dist_new_ung, self.lindep_thresh)
                dist_new_ung = self._orthogonalize_gram_schmidt_half_size(
                    dist_new_ung)
                dist_new_ung = self._normalize_half_size(dist_new_ung)

        # The preconditioned vectors can all be removed above when what is
        # left of them after the projection is too small, for example when the
        # residuals lie inside the reduced space. The callers cannot continue
        # without new vectors, and the iteration could not make progress, so
        # stop here. Callers pass allow_empty=True only when adding guess
        # vectors to a subspace restored from a checkpoint; there an empty set
        # means that the subspace already contains the guesses, and the
        # iterations add vectors where the residuals require them.
        if self.rank == mpi_master() and not allow_empty:
            assert_msg_critical(
                dist_new_ger.shape(1) + dist_new_ung.shape(1) > 0,
                'LinearSolver: No new trial vectors can be added to the '
                'reduced space. The remaining equations cannot be converged.')

        return dist_new_ger, dist_new_ung

    def _get_num_trial_vectors(self, dist_ger, dist_ung):
        """
        Gets the total number of gerade and ungerade trial vectors, the same
        on all ranks.

        :param dist_ger:
            The distributed gerade trial vectors.
        :param dist_ung:
            The distributed ungerade trial vectors.

        :return:
            The number of trial vectors.
        """

        if self.rank == mpi_master():
            n_trials = dist_ger.shape(1) + dist_ung.shape(1)
        else:
            n_trials = None

        return self.comm.bcast(n_trials, root=mpi_master())

    def get_prop_grad(self,
                      operator,
                      components,
                      molecule,
                      basis,
                      scf_results,
                      spin='alpha'):
        """
        Computes property gradients for linear response equations.

        :param operator:
            The string for the operator.
        :param components:
            The string for Cartesian components.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param spin:
            The spin of the orbitals ('alpha' or 'beta').

        :return:
            The property gradients.
        """

        # compute 1e integral

        assert_msg_critical(
            operator in [
                'dipole', 'electric dipole', 'electric_dipole', 'quadrupole',
                'electric quadrupole', 'electric_quadrupole', 'linear_momentum',
                'linear momentum', 'angular_momentum', 'angular momentum',
                'magnetic dipole', 'magnetic_dipole'
            ], f'LinearSolver.get_prop_grad: unsupported operator {operator}')

        integrals = None

        if operator in ['dipole', 'electric dipole', 'electric_dipole']:
            if self.rank == mpi_master():
                dipole_mats = compute_electric_dipole_integrals(
                    molecule, basis, [0.0, 0.0, 0.0])
                integrals = {
                    'x': dipole_mats[0],
                    'y': dipole_mats[1],
                    'z': dipole_mats[2],
                }

        elif operator in [
                'quadrupole', 'electric quadrupole', 'electric_quadrupole'
        ]:
            if self.rank == mpi_master():
                quadrupole_mats = compute_quadrupole_integrals(
                    molecule, basis, [0.0, 0.0, 0.0])
                integrals = {
                    'xx': quadrupole_mats[0],
                    'xy': quadrupole_mats[1],
                    'xz': quadrupole_mats[2],
                    'yy': quadrupole_mats[3],
                    'yz': quadrupole_mats[4],
                    'zz': quadrupole_mats[5],
                }

        elif operator in ['linear_momentum', 'linear momentum']:
            if self.rank == mpi_master():
                linmom_mats = compute_linear_momentum_integrals(molecule, basis)
                integrals = {
                    'x': -1.0 * linmom_mats[0],
                    'y': -1.0 * linmom_mats[1],
                    'z': -1.0 * linmom_mats[2],
                }

        elif operator in ['angular_momentum', 'angular momentum']:
            if self.rank == mpi_master():
                angmom_mats = compute_angular_momentum_integrals(
                    molecule, basis, [0.0, 0.0, 0.0])
                integrals = {
                    'x': -1.0 * angmom_mats[0],
                    'y': -1.0 * angmom_mats[1],
                    'z': -1.0 * angmom_mats[2],
                }

        elif operator in ['magnetic_dipole', 'magnetic dipole']:
            if self.rank == mpi_master():
                angmom_mats = compute_angular_momentum_integrals(
                    molecule, basis, [0.0, 0.0, 0.0])
                integrals = {
                    'x': 0.5 * angmom_mats[0],
                    'y': 0.5 * angmom_mats[1],
                    'z': 0.5 * angmom_mats[2],
                }

        # compute right-hand side

        if self.rank == mpi_master():
            integral_comps = [integrals[p] for p in components]

            if spin == 'alpha':
                mo = scf_results['C_alpha']
                nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            elif spin == 'beta':
                mo = scf_results['C_beta']
                nocc = molecule.number_of_beta_occupied_orbitals(basis)
            norb = mo.shape[1]

            factor = np.sqrt(2.0)

            if getattr(self, 'core_excitation', False):
                core_exc_orb_inds = list(range(self.num_core_orbitals)) + list(
                    range(nocc, norb))
                mo_core_exc = mo[:, core_exc_orb_inds]
                matrices = [
                    factor * (-1.0) * self.commut_mo_density(
                        np.linalg.multi_dot([mo_core_exc.T, P.T, mo_core_exc]),
                        nocc, self.num_core_orbitals) for P in integral_comps
                ]
                gradients = tuple(
                    self.lrmat2vec(m, nocc, norb, self.num_core_orbitals)
                    for m in matrices)
            elif getattr(self, 'restricted_subspace', False):
                core_val_exc_inds = (
                    list(range(self.num_core_orbitals)) +
                    list(range(nocc - self.num_valence_orbitals, nocc)) +
                    list(range(nocc, nocc + self.num_virtual_orbitals)))
                mo_core_val_exc = mo[:, core_val_exc_inds]
                matrices = [
                    factor * (-1.0) * self.commut_mo_density(
                        np.linalg.multi_dot([
                            mo_core_val_exc.T, P, mo_core_val_exc
                        ]), nocc, self.num_core_orbitals,
                        self.num_valence_orbitals, self.num_virtual_orbitals)
                    for P in integral_comps
                ]
                gradients = tuple(
                    self.lrmat2vec(m, nocc, norb, self.num_core_orbitals,
                                   self.num_valence_orbitals,
                                   self.num_virtual_orbitals) for m in matrices)
            else:
                matrices = [
                    factor * (-1.0) * self.commut_mo_density(
                        np.linalg.multi_dot([mo.T, P.T, mo]), nocc)
                    for P in integral_comps
                ]
                gradients = tuple(
                    self.lrmat2vec(m, nocc, norb) for m in matrices)

            return gradients

        else:
            return tuple()

    def get_complex_prop_grad(self,
                              operator,
                              components,
                              molecule,
                              basis,
                              scf_results,
                              spin='alpha'):
        """
        Computes complex property gradients for linear response equations.

        :param operator:
            The string for the operator.
        :param components:
            The string for Cartesian components.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param scf_results:
            The dictionary of tensors from converged SCF wavefunction.
        :param spin:
            The spin of the orbitals ('alpha' or 'beta').

        :return:
            The complex property gradients.
        """

        # compute 1e integral

        assert_msg_critical(
            operator in [
                'dipole', 'electric dipole', 'electric_dipole', 'quadrupole',
                'electric quadrupole', 'electric_quadrupole', 'linear_momentum',
                'linear momentum', 'angular_momentum', 'angular momentum',
                'magnetic dipole', 'magnetic_dipole'
            ],
            f'LinearSolver.get_complex_prop_grad: unsupported operator {operator}'
        )

        integrals = None

        if operator in ['dipole', 'electric dipole', 'electric_dipole']:
            if self.rank == mpi_master():
                dipole_mats = compute_electric_dipole_integrals(
                    molecule, basis, [0.0, 0.0, 0.0])
                integrals = {
                    'x': dipole_mats[0] + 0j,
                    'y': dipole_mats[1] + 0j,
                    'z': dipole_mats[2] + 0j,
                }

        elif operator in [
                'quadrupole', 'electric quadrupole', 'electric_quadrupole'
        ]:
            if self.rank == mpi_master():
                quadrupole_mats = compute_quadrupole_integrals(
                    molecule, basis, [0.0, 0.0, 0.0])
                integrals = {
                    'xx': quadrupole_mats[0] + 0j,
                    'xy': quadrupole_mats[1] + 0j,
                    'xz': quadrupole_mats[2] + 0j,
                    'yy': quadrupole_mats[3] + 0j,
                    'yz': quadrupole_mats[4] + 0j,
                    'zz': quadrupole_mats[5] + 0j,
                }

        elif operator in ['linear_momentum', 'linear momentum']:
            if self.rank == mpi_master():
                linmom_mats = compute_linear_momentum_integrals(molecule, basis)
                integrals = {
                    'x': -1j * linmom_mats[0],
                    'y': -1j * linmom_mats[1],
                    'z': -1j * linmom_mats[2],
                }

        elif operator in ['angular_momentum', 'angular momentum']:
            if self.rank == mpi_master():
                angmom_mats = compute_angular_momentum_integrals(
                    molecule, basis, [0.0, 0.0, 0.0])
                integrals = {
                    'x': -1j * angmom_mats[0],
                    'y': -1j * angmom_mats[1],
                    'z': -1j * angmom_mats[2],
                }

        elif operator in ['magnetic_dipole', 'magnetic dipole']:
            if self.rank == mpi_master():
                angmom_mats = compute_angular_momentum_integrals(
                    molecule, basis, [0.0, 0.0, 0.0])
                integrals = {
                    'x': 0.5j * angmom_mats[0],
                    'y': 0.5j * angmom_mats[1],
                    'z': 0.5j * angmom_mats[2],
                }

        # compute right-hand side

        if self.rank == mpi_master():
            integral_comps = [integrals[p] for p in components]

            if spin == 'alpha':
                mo = scf_results['C_alpha']
                nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            elif spin == 'beta':
                mo = scf_results['C_beta']
                nocc = molecule.number_of_beta_occupied_orbitals(basis)
            norb = mo.shape[1]

            factor = np.sqrt(2.0)
            matrices = [
                factor * (-1.0) * self.commut_mo_density(
                    np.linalg.multi_dot([mo.T, P.T, mo]), nocc)
                for P in integral_comps
            ]

            gradients = tuple(self.lrmat2vec(m, nocc, norb) for m in matrices)
            return gradients

        else:
            return tuple()

    @staticmethod
    def commut_mo_density(A,
                          nocc,
                          num_core_orbitals=None,
                          num_valence_orbitals=None,
                          num_vir_orbitals=None):
        """
        Commutes matrix A and MO density.

        :param A:
            Matrix A.
        :param nocc:
            Number of occupied orbitals.
        :param num_core_orbitals:
            The number of core orbitals (core excitation or restricted
            subspace).
        :param num_valence_orbitals:
            The number of valence orbitals (restricted subspace).
        :param num_vir_orbitals:
            The number of virtual orbitals (restricted subspace).

        :return:
            A D_mo - D_mo A
        """

        # | 0    -A_ov |
        # | A_vo  0    |

        mat = np.zeros(A.shape, dtype=A.dtype)

        if (num_core_orbitals is not None and
            (None in (num_valence_orbitals, num_vir_orbitals)) and
                num_core_orbitals > 0):
            mat[:num_core_orbitals,
                num_core_orbitals:] = -A[:num_core_orbitals, num_core_orbitals:]
            mat[num_core_orbitals:, :num_core_orbitals] = A[
                num_core_orbitals:, :num_core_orbitals]

        elif ((None not in (num_core_orbitals, num_valence_orbitals,
                            num_vir_orbitals)) and
              num_core_orbitals + num_valence_orbitals > 0):
            num_core_val_orbs = num_core_orbitals + num_valence_orbitals
            mat[:num_core_val_orbs,
                num_core_val_orbs:] = -A[:num_core_val_orbs, num_core_val_orbs:]
            mat[num_core_val_orbs:, :num_core_val_orbs] = A[
                num_core_val_orbs:, :num_core_val_orbs]

        else:
            mat[:nocc, nocc:] = -A[:nocc, nocc:]
            mat[nocc:, :nocc] = A[nocc:, :nocc]

        return mat

    @staticmethod
    def commut(A, B):
        """
        Commutes two matrices A and B.

        :param A:
            Matrix A.
        :param B:
            Matrix B.

        :return:
            AB - BA
        """

        return np.matmul(A, B) - np.matmul(B, A)

    @staticmethod
    def lrvec2mat(vec,
                  nocc,
                  norb,
                  num_core_orbitals=None,
                  num_valence_orbitals=None,
                  num_vir_orbitals=None):
        """
        Converts vectors to matrices.

        :param vec:
            The vectors.
        :param nocc:
            Number of occupied orbitals.
        :param norb:
            Number of orbitals.
        :param num_core_orbitals:
            The number of core orbitals (core excitation or restricted
            subspace).
        :param num_valence_orbitals:
            The number of valence orbitals (restricted subspace).
        :param num_vir_orbitals:
            The number of virtual orbitals (restricted subspace).

        :return:
            The matrices.
        """

        nvir = norb - nocc

        if (num_core_orbitals is not None and
            (None in (num_valence_orbitals, num_vir_orbitals)) and
                num_core_orbitals > 0):
            n_ov = num_core_orbitals * nvir
            mat = np.zeros((num_core_orbitals + nvir, num_core_orbitals + nvir),
                           dtype=vec.dtype)
            # excitation and de-excitation
            mat[:num_core_orbitals, num_core_orbitals:] = vec[:n_ov].reshape(
                num_core_orbitals, nvir)
            mat[num_core_orbitals:, :num_core_orbitals] = vec[n_ov:].reshape(
                num_core_orbitals, nvir).T

        elif ((None not in (num_core_orbitals, num_valence_orbitals,
                            num_vir_orbitals)) and
              num_core_orbitals + num_valence_orbitals > 0):
            nvir = num_vir_orbitals
            num_core_val_orbs = num_core_orbitals + num_valence_orbitals
            n_ov = num_core_val_orbs * nvir
            mat = np.zeros((num_core_val_orbs + nvir, num_core_val_orbs + nvir),
                           dtype=vec.dtype)
            # excitation and de-excitation
            mat[:num_core_val_orbs, num_core_val_orbs:] = vec[:n_ov].reshape(
                num_core_val_orbs, nvir)
            mat[num_core_val_orbs:, :num_core_val_orbs] = vec[n_ov:].reshape(
                num_core_val_orbs, nvir).T

        else:
            n_ov = nocc * nvir
            mat = np.zeros((norb, norb), dtype=vec.dtype)
            # excitation and de-excitation
            mat[:nocc, nocc:] = vec[:n_ov].reshape(nocc, nvir)
            mat[nocc:, :nocc] = vec[n_ov:].reshape(nocc, nvir).T

        return mat

    @staticmethod
    def lrmat2vec(mat,
                  nocc,
                  norb,
                  num_core_orbitals=None,
                  num_valence_orbitals=None,
                  num_vir_orbitals=None):
        """
        Converts matrices to vectors.

        :param mat:
            The matrices.
        :param nocc:
            Number of occupied orbitals.
        :param norb:
            Number of orbitals.
        :param num_core_orbitals:
            The number of core orbitals (core excitation or restricted
            subspace).
        :param num_valence_orbitals:
            The number of valence orbitals (restricted subspace).
        :param num_vir_orbitals:
            The number of virtual orbitals (restricted subspace).

        :return:
            The vectors.
        """

        nvir = norb - nocc

        if (num_core_orbitals is not None and
            (None in (num_valence_orbitals, num_vir_orbitals)) and
                num_core_orbitals > 0):
            n_ov = num_core_orbitals * nvir
            vec = np.zeros(n_ov * 2, dtype=mat.dtype)
            # excitation and de-excitation
            vec[:n_ov] = mat[:num_core_orbitals,
                             num_core_orbitals:].reshape(n_ov)
            vec[n_ov:] = mat[num_core_orbitals:, :num_core_orbitals].T.reshape(
                n_ov)
        elif ((None not in (num_core_orbitals, num_valence_orbitals,
                            num_vir_orbitals)) and
              num_core_orbitals + num_valence_orbitals > 0):
            nvir = num_vir_orbitals
            num_core_val_orbs = num_core_orbitals + num_valence_orbitals
            n_ov = num_core_val_orbs * nvir
            vec = np.zeros(n_ov * 2, dtype=mat.dtype)
            # excitation and de-excitation
            vec[:n_ov] = mat[:num_core_val_orbs,
                             num_core_val_orbs:].reshape(n_ov)
            vec[n_ov:] = mat[num_core_val_orbs:, :num_core_val_orbs].T.reshape(
                n_ov)
        else:
            n_ov = nocc * nvir
            vec = np.zeros(n_ov * 2, dtype=mat.dtype)
            # excitation and de-excitation
            vec[:n_ov] = mat[:nocc, nocc:].reshape(n_ov)
            vec[n_ov:] = mat[nocc:, :nocc].T.reshape(n_ov)

        return vec

    @staticmethod
    def remove_linear_dependence(basis, threshold):
        """
        Removes linear dependence in a set of vectors.

        :param basis:
            The set of vectors.
        :param threshold:
            The threshold for removing linear dependence.

        :return:
            The new set of vectors.
        """

        Sb = np.matmul(basis.T, basis)
        l, T = np.linalg.eigh(Sb)
        b_norm = np.sqrt(Sb.diagonal())
        mask = l > b_norm * threshold
        return np.matmul(basis, T[:, mask])

    def _remove_linear_dependence_half_size(self, basis, threshold):
        """
        Removes linear dependence in a set of symmetrized vectors.

        :param basis:
            The set of upper parts of symmetrized vectors.
        :param threshold:
            The threshold for removing linear dependence.

        :return:
            The new set of vectors.
        """

        half_Sb = basis.matmul_AtB(basis)

        if self.rank == mpi_master():
            Sb = 2.0 * half_Sb
            l, T = np.linalg.eigh(Sb)
            b_norm = np.sqrt(Sb.diagonal())
            mask = l > b_norm * threshold
            Tmask = T[:, mask].copy()
        else:
            Tmask = None
        Tmask = self.comm.bcast(Tmask, root=mpi_master())

        return basis.matmul_AB_no_gather(Tmask)

    def _remove_linear_dependence_full_size(self, basis, threshold):
        """
        Removes linear dependence in a set of full-size vectors.

        :param basis:
            The set of vectors.
        :param threshold:
            The threshold for removing linear dependence.

        :return:
            The new set of vectors.
        """

        Sb = basis.matmul_AtB(basis)

        if self.rank == mpi_master():
            l, T = np.linalg.eigh(Sb)
            b_norm = np.sqrt(Sb.diagonal())
            mask = l > b_norm * threshold
            Tmask = T[:, mask].copy()
        else:
            Tmask = None
        Tmask = self.comm.bcast(Tmask, root=mpi_master())

        return basis.matmul_AB_no_gather(Tmask)

    @staticmethod
    def orthogonalize_gram_schmidt(tvecs):
        """
        Applies modified Gram-Schmidt orthogonalization to trial vectors.

        :param tvecs:
            The trial vectors.

        :return:
            The orthogonalized trial vectors.
        """

        if tvecs.shape[1] > 0:

            f = 1.0 / np.linalg.norm(tvecs[:, 0])
            tvecs[:, 0] *= f

            for i in range(1, tvecs.shape[1]):
                for j in range(i):
                    f = np.dot(tvecs[:, i], tvecs[:, j]) / np.dot(
                        tvecs[:, j], tvecs[:, j])
                    tvecs[:, i] -= f * tvecs[:, j]
                f = 1.0 / np.linalg.norm(tvecs[:, i])
                tvecs[:, i] *= f

        return tvecs

    def _orthogonalize_gram_schmidt_half_size(self, tvecs):
        """
        Applies modified Gram-Schmidt orthogonalization to trial vectors.

        :param tvecs:
            The trial vectors.

        :return:
            The orthogonalized trial vectors.
        """

        invsqrt2 = 1.0 / np.sqrt(2.0)

        if tvecs.shape(1) > 0:

            n2 = tvecs.dot(0, tvecs, 0)
            f = invsqrt2 / np.sqrt(n2)
            tvecs.data[:, 0] *= f

            for i in range(1, tvecs.shape(1)):
                for j in range(i):
                    dot_ij = tvecs.dot(i, tvecs, j)
                    dot_jj = tvecs.dot(j, tvecs, j)
                    f = dot_ij / dot_jj
                    tvecs.data[:, i] -= f * tvecs.data[:, j]
                n2 = tvecs.dot(i, tvecs, i)
                f = invsqrt2 / np.sqrt(n2)
                tvecs.data[:, i] *= f

        return tvecs

    @staticmethod
    def _orthogonalize_gram_schmidt_full_size(tvecs):
        """
        Applies modified Gram-Schmidt orthogonalization to full-size trial
        vectors.

        :param tvecs:
            The trial vectors.

        :return:
            The orthogonalized trial vectors.
        """

        if tvecs.shape(1) > 0:

            n2 = tvecs.dot(0, tvecs, 0)
            tvecs.data[:, 0] *= 1.0 / np.sqrt(n2)

            for i in range(1, tvecs.shape(1)):
                for j in range(i):
                    dot_ij = tvecs.dot(i, tvecs, j)
                    dot_jj = tvecs.dot(j, tvecs, j)
                    tvecs.data[:, i] -= (dot_ij / dot_jj) * tvecs.data[:, j]

                n2 = tvecs.dot(i, tvecs, i)
                tvecs.data[:, i] *= 1.0 / np.sqrt(n2)

        return tvecs

    @staticmethod
    def normalize(vecs):
        """
        Normalizes vectors by dividing by vector norm.

        :param vecs:
            The vectors.

        :return:
            The normalized vectors.
        """

        if len(vecs.shape) != 1:
            for vec in range(vecs.shape[1]):
                invnorm = 1.0 / np.linalg.norm(vecs[:, vec])
                vecs[:, vec] *= invnorm
        else:
            invnorm = 1.0 / np.linalg.norm(vecs)
            vecs *= invnorm

        return vecs

    def _normalize_half_size(self, vecs):
        """
        Normalizes half-sized vectors by dividing by vector norm.

        :param vecs:
            The half-sized vectors.

        :return:
            The normalized vectors.
        """

        invsqrt2 = 1.0 / np.sqrt(2.0)

        invnorm = invsqrt2 / vecs.norm(axis=0)

        vecs.data *= invnorm

        return vecs

    @staticmethod
    def _normalize_full_size(vecs):
        """
        Normalizes full-size vectors by dividing by vector norm.

        :param vecs:
            The vectors.

        :return:
            The normalized vectors.
        """

        invnorm = 1.0 / vecs.norm(axis=0)

        vecs.data *= invnorm

        return vecs

    @staticmethod
    def construct_ediag_sdiag_half(orb_ene,
                                   nocc,
                                   norb,
                                   num_core_orbitals=None,
                                   num_valence_orbitals=None,
                                   num_vir_orbitals=None):
        """
        Gets the upper half of E0 and S0 diagonal elements as arrays.

        :param orb_ene:
            Orbital energies.
        :param nocc:
            Number of occupied orbitals.
        :param norb:
            Number of orbitals.
        :param num_core_orbitals:
            The number of core orbitals (core excitation or restricted
            subspace).
        :param num_valence_orbitals:
            The number of valence orbitals (restricted subspace).
        :param num_vir_orbitals:
            The number of virtual orbitals (restricted subspace).

        :return:
            The upper half of E0 and S0 diagonal elements as numpy arrays.
        """

        nvir = norb - nocc
        evir = orb_ene[nocc:]

        if (num_core_orbitals is not None and
            (None in (num_valence_orbitals, num_vir_orbitals)) and
                num_core_orbitals > 0):
            n_ov = num_core_orbitals * nvir
            eocc = orb_ene[:num_core_orbitals]
        elif ((None not in (num_core_orbitals, num_valence_orbitals,
                            num_vir_orbitals)) and
              num_core_orbitals + num_valence_orbitals > 0):
            nvir = num_vir_orbitals
            num_core_val_orbs = num_core_orbitals + num_valence_orbitals
            n_ov = num_core_val_orbs * nvir
            eocc = np.hstack((orb_ene[:num_core_orbitals],
                              orb_ene[nocc - num_valence_orbitals:nocc]))
            evir = orb_ene[nocc:nocc + num_vir_orbitals]
        else:
            n_ov = nocc * nvir
            eocc = orb_ene[:nocc]

        ediag = (-eocc.reshape(-1, 1) + evir).reshape(n_ov)
        sdiag = np.ones(ediag.shape)

        return ediag, sdiag

    def _compute_nto(self, t_mat, mo_occ, mo_vir):
        """
        Gets the natural transition orbitals.

        :param t_mat:
            The excitation vector in matrix form (N_occ x N_virt).
        :param mo_occ:
            The MO coefficients of occupied orbitals.
        :param mo_vir:
            The MO coefficients of virtual orbitals.

        :return:
            The NTOs as a MolecularOrbitals object.
        """

        # SVD
        u_mat, s_diag, vh_mat = np.linalg.svd(t_mat, full_matrices=True)
        lam_diag = s_diag**2

        # holes in increasing order of lambda
        # particles in decreasing order of lambda
        nto_occ = np.flip(np.matmul(mo_occ, u_mat), axis=1)
        nto_vir = np.matmul(mo_vir, vh_mat.T)

        # NTOs including holes and particles
        nto_orbs = np.concatenate((nto_occ, nto_vir), axis=1)

        nto_lam = np.zeros(nto_orbs.shape[1])
        nocc = nto_occ.shape[1]
        for i_nto in range(lam_diag.size):
            nto_lam[nocc - 1 - i_nto] = -lam_diag[i_nto]
            nto_lam[nocc + i_nto] = lam_diag[i_nto]

        nto_mo = MolecularOrbitals.create_nto([nto_orbs], [nto_lam],
                                              molorb.rest)

        return nto_mo

    def _compute_nto_unrestricted(self, t_mat, mo_occ, mo_vir):
        """
        Gets the natural transition orbitals.

        :param t_mat:
            The excitation vector in matrix form (N_occ x N_virt).
        :param mo_occ:
            The MO coefficients of occupied orbitals.
        :param mo_vir:
            The MO coefficients of virtual orbitals.

        :return:
            The NTOs as a MolecularOrbitals object.
        """

        t_mat_a, t_mat_b = t_mat
        mo_occ_a, mo_occ_b = mo_occ
        mo_vir_a, mo_vir_b = mo_vir

        # SVD
        u_mat_a, s_diag_a, vh_mat_a = np.linalg.svd(t_mat_a, full_matrices=True)
        lam_diag_a = s_diag_a**2

        u_mat_b, s_diag_b, vh_mat_b = np.linalg.svd(t_mat_b, full_matrices=True)
        lam_diag_b = s_diag_b**2

        # holes in increasing order of lambda
        # particles in decreasing order of lambda
        nto_occ_a = np.flip(np.matmul(mo_occ_a, u_mat_a), axis=1)
        nto_vir_a = np.matmul(mo_vir_a, vh_mat_a.T)

        nto_occ_b = np.flip(np.matmul(mo_occ_b, u_mat_b), axis=1)
        nto_vir_b = np.matmul(mo_vir_b, vh_mat_b.T)

        # NTOs including holes and particles
        nto_orbs_a = np.concatenate((nto_occ_a, nto_vir_a), axis=1)
        nto_orbs_b = np.concatenate((nto_occ_b, nto_vir_b), axis=1)

        nto_lam_a = np.zeros(nto_orbs_a.shape[1])
        nocc_a = nto_occ_a.shape[1]
        for i_nto in range(lam_diag_a.size):
            nto_lam_a[nocc_a - 1 - i_nto] = -lam_diag_a[i_nto]
            nto_lam_a[nocc_a + i_nto] = lam_diag_a[i_nto]

        nto_lam_b = np.zeros(nto_orbs_b.shape[1])
        nocc_b = nto_occ_b.shape[1]
        for i_nto in range(lam_diag_b.size):
            nto_lam_b[nocc_b - 1 - i_nto] = -lam_diag_b[i_nto]
            nto_lam_b[nocc_b + i_nto] = lam_diag_b[i_nto]

        nto_mo = MolecularOrbitals.create_nto([nto_orbs_a, nto_orbs_b],
                                              [nto_lam_a, nto_lam_b],
                                              molorb.unrest)

        return nto_mo

    def write_nto_cubes(self,
                        cubic_grid,
                        molecule,
                        basis,
                        root,
                        nto_mo,
                        nto_pairs=None,
                        nto_thresh=0.1,
                        nto_spin=''):
        """
        Writes cube files for natural transition orbitals.

        :param cubic_grid:
            The cubic grid.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param root:
            The index of the root (0-based).
        :param nto_mo:
            The NTOs as a MolecularOrbitals object.
        :param nto_pairs:
            The number of NTO pairs.
        :param nto_thresh:
            The threshold for writing NTO to cube file.
        :param nto_spin:
            The spin of the NTOs ('alpha' or 'beta'), '' for restricted.

        :return:
            Values of lambda and names of cube files.
        """

        filenames = []

        if self.filename is not None:
            base_fname = self.filename
        else:
            name_string = get_random_string_parallel(self.comm)
            base_fname = 'vlx_' + name_string

        vis_drv = VisualizationDriver(self.comm)

        if getattr(self, 'core_excitation', False):
            nocc = self.num_core_orbitals
        elif getattr(self, 'restricted_subspace', False):
            nocc = self.num_core_orbitals + self.num_valence_orbitals
        else:
            if nto_spin == '' or nto_spin == 'alpha':
                nocc = molecule.number_of_alpha_occupied_orbitals(basis)
            elif nto_spin == 'beta':
                nocc = molecule.number_of_beta_occupied_orbitals(basis)
        nvir = nto_mo.number_of_mos() - nocc
        if getattr(self, 'restricted_subspace', False):
            nvir = self.num_virtual_orbitals

        if nto_spin == '' or nto_spin == 'alpha':
            lam_diag = nto_mo.occa_to_numpy()[nocc:nocc + min(nocc, nvir)]
            nto_coefs = nto_mo.alpha_to_numpy()
            cube_spin_str = 'alpha'
        elif nto_spin == 'beta':
            lam_diag = nto_mo.occb_to_numpy()[nocc:nocc + min(nocc, nvir)]
            nto_coefs = nto_mo.beta_to_numpy()
            cube_spin_str = 'beta'

        for i_nto in range(lam_diag.size):
            if lam_diag[i_nto] < nto_thresh:
                continue

            if (nto_pairs is not None) and (i_nto >= nto_pairs):
                continue

            self.ostream.print_info('  lambda: {:.4f}'.format(lam_diag[i_nto]))

            # hole
            ind_occ = nocc - i_nto - 1
            vis_drv.compute(cubic_grid, molecule, basis, nto_coefs, ind_occ)

            if self.rank == mpi_master():
                occ_cube_name = '{:s}_{:s}{:d}_NTO_H{:d}{:s}.cube'.format(
                    base_fname, self._get_state_letter(), root + 1, i_nto + 1,
                    nto_spin[:1])
                vis_drv.write_data(occ_cube_name, cubic_grid, molecule, 'nto',
                                   ind_occ, cube_spin_str)
                filenames.append(occ_cube_name)

                self.ostream.print_info(
                    '    Cube file (hole)     : {:s}'.format(occ_cube_name))
                self.ostream.flush()

            # electron
            ind_vir = nocc + i_nto
            vis_drv.compute(cubic_grid, molecule, basis, nto_coefs, ind_vir)

            if self.rank == mpi_master():
                vir_cube_name = '{:s}_{:s}{:d}_NTO_P{:d}{:s}.cube'.format(
                    base_fname, self._get_state_letter(), root + 1, i_nto + 1,
                    nto_spin[:1])
                vis_drv.write_data(vir_cube_name, cubic_grid, molecule, 'nto',
                                   ind_vir, cube_spin_str)
                filenames.append(vir_cube_name)

                self.ostream.print_info(
                    '    Cube file (particle) : {:s}'.format(vir_cube_name))
                self.ostream.flush()

        self.ostream.print_blank()

        return lam_diag, filenames

    def get_detach_attach_densities(self, z_mat, y_mat, mo_occ, mo_vir):
        """
        Gets the detachment and attachment densities.

        :param z_mat:
            The excitation vector in matrix form (N_occ x N_virt).
        :param y_mat:
            The de-excitation vector in matrix form (N_occ x N_virt).
        :param mo_occ:
            The MO coefficients of occupied orbitals.
        :param mo_vir:
            The MO coefficients of virtual orbitals.

        :return:
            The detachment and attachment densities. The detachment density
            carries a negative sign and the difference density is the sum of
            the two.
        """

        dens_D = -np.linalg.multi_dot([mo_occ, z_mat, z_mat.T, mo_occ.T])
        dens_A = np.linalg.multi_dot([mo_vir, z_mat.T, z_mat, mo_vir.T])

        if y_mat is not None:
            dens_D -= np.linalg.multi_dot([mo_occ, y_mat, y_mat.T, mo_occ.T])
            dens_A += np.linalg.multi_dot([mo_vir, y_mat.T, y_mat, mo_vir.T])

        return dens_D, dens_A

    def _get_esa_transition_density(self, z_mat_1, y_mat_1, z_mat_2, y_mat_2,
                                    mo_occ, mo_vir):
        """
        Gets the transition density between two excited states.

        :param z_mat_1:
            The excitation vector of the first state in matrix form
            (N_occ x N_virt).
        :param y_mat_1:
            The de-excitation vector of the first state in matrix form
            (N_occ x N_virt).
        :param z_mat_2:
            The excitation vector of the second state in matrix form
            (N_occ x N_virt).
        :param y_mat_2:
            The de-excitation vector of the second state in matrix form
            (N_occ x N_virt).
        :param mo_occ:
            The MO coefficients of occupied orbitals.
        :param mo_vir:
            The MO coefficients of virtual orbitals.

        :return:
            The transition density matrix in the AO basis.
        """

        esa_trans_dens = (
            np.linalg.multi_dot(
                [mo_vir, z_mat_1.T, z_mat_2, mo_vir.T]) -
            np.linalg.multi_dot(
                [mo_occ, z_mat_1, z_mat_2.T, mo_occ.T]))

        esa_trans_dens += (
            np.linalg.multi_dot(
                [mo_vir, y_mat_1.T, y_mat_2, mo_vir.T]) -
            np.linalg.multi_dot(
                [mo_occ, y_mat_1, y_mat_2.T, mo_occ.T]))

        return esa_trans_dens

    def write_detach_attach_cubes(self, cubic_grid, molecule, basis, root,
                                  dens_DA):
        """
        Writes cube files for detachment and attachment densities.

        :param cubic_grid:
            The cubic grid.
        :param molecule:
            The molecule.
        :param basis:
            The AO basis set.
        :param root:
            The index of the root (0-based).
        :param dens_DA:
            The AODensityMatrix object containing detachment and attachment
            densities.

        :return:
            The list containing the names of the cube files.
        """

        filenames = []

        if self.filename is not None:
            base_fname = self.filename
        else:
            name_string = get_random_string_parallel(self.comm)
            base_fname = 'vlx_' + name_string

        vis_drv = VisualizationDriver(self.comm)

        vis_drv.compute(cubic_grid, molecule, basis, dens_DA, 0, 'alpha')

        if self.rank == mpi_master():
            detach_cube_name = '{:s}_{:s}{:d}_detach.cube'.format(
                base_fname, self._get_state_letter(), root + 1)
            vis_drv.write_data(detach_cube_name, cubic_grid, molecule,
                               'detachment', 0, 'alpha')
            filenames.append(detach_cube_name)

            self.ostream.print_info(
                '  Cube file (detachment) : {:s}'.format(detach_cube_name))
            self.ostream.flush()

        vis_drv.compute(cubic_grid, molecule, basis, dens_DA, 1, 'alpha')

        if self.rank == mpi_master():
            attach_cube_name = '{:s}_{:s}{:d}_attach.cube'.format(
                base_fname, self._get_state_letter(), root + 1)
            vis_drv.write_data(attach_cube_name, cubic_grid, molecule,
                               'attachment', 1, 'alpha')
            filenames.append(attach_cube_name)

            self.ostream.print_info(
                '  Cube file (attachment) : {:s}'.format(attach_cube_name))
            self.ostream.flush()

        self.ostream.print_blank()

        return filenames

    def get_excitation_details(self, eigvec, nocc, nvir, coef_thresh=0.2):
        """
        Gets excitation details.

        :param eigvec:
            The eigenvectors.
        :param nocc:
            The number of occupied molecular orbitals.
        :param nvir:
            The number of virtual molecular orbitals.
        :param coef_thresh:
            The threshold for including transitions.

        :return:
            The excitation details as a list of strings.
        """

        if getattr(self, 'core_excitation', False):
            n_ov = self.num_core_orbitals * nvir
        else:
            n_ov = nocc * nvir

        assert_msg_critical(
            eigvec.size == n_ov or eigvec.size == n_ov * 2,
            'LinearSolver.get_excitation_details: Inconsistent size')

        excitations = []
        de_excitations = []

        for i in range(nocc):
            if getattr(self, 'core_excitation', False):
                homo_str = f'core_{i + 1}'
            elif getattr(self, 'restricted_subspace', False):
                if i < self.num_core_orbitals and self.num_core_orbitals > 0:
                    homo_str = f'core_{i + 1}'
                else:
                    homo_str = 'HOMO' if i == nocc - 1 else f'HOMO-{nocc - 1 - i}'
            else:
                homo_str = 'HOMO' if i == nocc - 1 else f'HOMO-{nocc - 1 - i}'

            for a in range(nvir):
                lumo_str = 'LUMO' if a == 0 else f'LUMO+{a}'

                ia = i * nvir + a

                exc_coef = eigvec[ia]
                if abs(exc_coef) > coef_thresh:
                    excitations.append((
                        abs(exc_coef),
                        f'{homo_str:<8s} -> {lumo_str:<8s} {exc_coef:10.4f}',
                    ))

                if eigvec.size == n_ov * 2:
                    de_exc_coef = eigvec[n_ov + ia]
                    if abs(de_exc_coef) > coef_thresh:
                        de_excitations.append((
                            abs(de_exc_coef),
                            f'{homo_str:<8s} <- {lumo_str:<8s} {de_exc_coef:10.4f}',
                        ))

        excitation_details = []
        for exc in sorted(excitations, reverse=True):
            excitation_details.append(exc[1])
        for de_exc in sorted(de_excitations, reverse=True):
            excitation_details.append(de_exc[1])

        return excitation_details

    def get_excitation_details_unrestricted(self,
                                            eigvec,
                                            nocc,
                                            nvir,
                                            coef_thresh=0.2):
        """
        Gets excitation details for an unrestricted reference.

        :param eigvec:
            The alpha and beta parts of the eigenvector.
        :param nocc:
            The numbers of alpha and beta occupied molecular orbitals.
        :param nvir:
            The numbers of alpha and beta virtual molecular orbitals.
        :param coef_thresh:
            The threshold for including transitions.

        :return:
            The excitation details as a list of strings.
        """

        eigvec_a, eigvec_b = eigvec
        nocc_a, nocc_b = nocc
        nvir_a, nvir_b = nvir

        if getattr(self, 'core_excitation', False):
            n_ov_a = self.num_core_orbitals * nvir_a
            n_ov_b = self.num_core_orbitals * nvir_b
        else:
            n_ov_a = nocc_a * nvir_a
            n_ov_b = nocc_b * nvir_b

        assert_msg_critical(
            eigvec_a.size == n_ov_a or eigvec_a.size == n_ov_a * 2,
            'LinearSolver.get_excitation_details_unrestricted: ' +
            'Inconsistent size')

        assert_msg_critical(
            eigvec_b.size == n_ov_b or eigvec_b.size == n_ov_b * 2,
            'LinearSolver.get_excitation_details_unrestricted: ' +
            'Inconsistent size')

        excitations = []
        de_excitations = []

        for nocc, nvir, eigvec, spin in [(nocc_a, nvir_a, eigvec_a, 'a'),
                                         (nocc_b, nvir_b, eigvec_b, 'b')]:
            for i in range(nocc):
                if getattr(self, 'core_excitation', False):
                    homo_str = f'core_{i + 1}'
                else:
                    homo_str = 'HOMO' if i == nocc - 1 else f'HOMO-{nocc - 1 - i}'
                homo_str += f'({spin})'

                for a in range(nvir):
                    lumo_str = 'LUMO' if a == 0 else f'LUMO+{a}'
                    lumo_str += f'({spin})'

                    ia = i * nvir + a

                    exc_coef = eigvec[ia]
                    if abs(exc_coef) > coef_thresh:
                        excitations.append((
                            abs(exc_coef),
                            f'{homo_str:<12s} -> {lumo_str:<12s} {exc_coef:10.4f}',
                        ))

                    if eigvec.size == nocc * nvir * 2:
                        de_exc_coef = eigvec[nocc * nvir + ia]
                        if abs(de_exc_coef) > coef_thresh:
                            de_excitations.append((
                                abs(de_exc_coef),
                                f'{homo_str:<12s} <- {lumo_str:<12s} {de_exc_coef:10.4f}',
                            ))

        excitation_details = []
        for exc in sorted(excitations, reverse=True):
            excitation_details.append(exc[1])
        for de_exc in sorted(de_excitations, reverse=True):
            excitation_details.append(de_exc[1])

        return excitation_details

    def _get_state_letter(self):
        """
        Gets the letter that labels the excited states.

        :return:
            'T' for triplet excited states (the spin of TdaEigenSolver set to
            'triplet'), 'S' otherwise.
        """

        if getattr(self, 'spin', 'singlet') == 'triplet':
            return 'T'
        return 'S'

    def _print_transition_dipoles(self, title, trans_dipoles):
        """
        Prints transition dipole moments to output stream.

        :param title:
            The title to be printed to the output stream.
        :param trans_dipoles:
            The transition dipole moments.
        """

        spin_str = self._get_state_letter()

        valstr = title
        self.ostream.print_header(valstr.ljust(92))
        self.ostream.print_header(('-' * len(valstr)).ljust(92))
        valstr = '                     '
        valstr += '{:>13s}{:>13s}{:>13s}'.format('X', 'Y', 'Z')
        self.ostream.print_header(valstr.ljust(92))
        for s, r in enumerate(trans_dipoles):
            valstr = 'Excited State {:>5s}: '.format(spin_str + str(s + 1))
            valstr += '{:13.6f}{:13.6f}{:13.6f}'.format(r[0], r[1], r[2])
            self.ostream.print_header(valstr.ljust(92))
        self.ostream.print_blank()
        self.ostream.flush()

    def _print_absorption(self, title, results):
        """
        Prints absorption to output stream.

        :param title:
            The title to be printed to the output stream.
        :param results:
            The dictionary containing response results.
        """

        spin_str = self._get_state_letter()

        valstr = title
        self.ostream.print_header(valstr.ljust(92))
        self.ostream.print_header(('-' * len(valstr)).ljust(92))
        for s, e in enumerate(results['eigenvalues']):
            valstr = 'Excited State {:>5s}: '.format(spin_str + str(s + 1))
            valstr += '{:15.8f} a.u. '.format(e)
            valstr += '{:12.5f} eV'.format(e * hartree_in_ev())
            f = results['oscillator_strengths'][s]
            valstr += '    Osc.Str. {:9.4f}'.format(f)
            self.ostream.print_header(valstr.ljust(92))
        self.ostream.print_blank()
        self.ostream.flush()

    def _print_ecd(self, title, results):
        """
        Prints electronic circular dichroism to output stream.

        :param title:
            The title to be printed to the output stream.
        :param results:
            The dictionary containing response results.
        """

        spin_str = self._get_state_letter()

        valstr = title
        self.ostream.print_header(valstr.ljust(92))
        self.ostream.print_header(('-' * len(valstr)).ljust(92))
        for s, R in enumerate(results['rotatory_strengths']):
            valstr = 'Excited State {:>5s}: '.format(spin_str + str(s + 1))
            valstr += '    Rot.Str. '
            valstr += f'{(R / rotatory_strength_in_cgs()):13.6f} a.u.'
            valstr += f'{R:11.4f} [10**(-40) cgs]'
            self.ostream.print_header(valstr.ljust(92))
        self.ostream.print_blank()
        self.ostream.flush()

    def _print_excitation_details(self, title, results):
        """
        Prints excitation details.

        :param title:
            The title to be printed to the output stream.
        :param results:
            The dictionary containing response results.
        """

        self.ostream.print_header(title.ljust(92))
        self.ostream.print_blank()

        nstates = results['eigenvalues'].size
        excitation_details = results['excitation_details']

        for s in range(nstates):
            valstr = 'Excited state {}'.format(s + 1)
            self.ostream.print_header(valstr.ljust(92))
            self.ostream.print_header(('-' * len(valstr)).ljust(92))

            for exc_str in excitation_details[s]:
                self.ostream.print_header(exc_str.ljust(92))
            self.ostream.print_blank()

        self.ostream.flush()

    def _print_excited_state_absorption(self, title, results):
        """
        Prints excited state absorption.

        :param title:
            The title to be printed to the output stream.
        :param results:
            The dictionary containing response results.
        """

        self.ostream.print_blank()
        self.ostream.print_header(title.ljust(92))
        self.ostream.print_blank()

        for excitation in results['esa_results']:
            from_state = excitation['from_state']
            to_state = excitation['to_state']
            ene_in_ev = excitation['excitation_energy'] * hartree_in_ev()
            osc_str = excitation['oscillator_strength']
            trans_dipole = excitation['transition_dipole']

            valstr = f'{from_state:<4s}-> {to_state:<4s}'
            valstr += f' {ene_in_ev:10.5f} eV'
            valstr += f'     Osc.Str. {osc_str:8.4f}'
            valstr += '    Trans.Dipole '
            for i in range(3):
                valstr += f'{trans_dipole[i]:8.4f}'
            self.ostream.print_header(valstr.ljust(92))

        self.ostream.print_blank()
        self.ostream.flush()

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
