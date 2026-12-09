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
from datetime import datetime, timedelta
from pathlib import Path
import traceback
import sys
import os

from .veloxchemlib import mpi_master
from .veloxchemlib import parse_xc_func
from .veloxchemlib import xcfun as xcfun_enum
from .mpitask import MpiTask
from .molecularbasis import MolecularBasis
from .scfrestdriver import ScfRestrictedDriver
from .scfunrestdriver import ScfUnrestrictedDriver
from .scfrestopendriver import ScfRestrictedOpenDriver
from .mmforcefieldgenerator import MMForceFieldGenerator
from .respchargesdriver import RespChargesDriver
from .espchargesdriver import EspChargesDriver
from .excitondriver import ExcitonModelDriver
from .numerovdriver import NumerovDriver
from .mp2driver import Mp2Driver
from .peforcefieldgenerator import PEForceFieldGenerator
from .scfgradientdriver import ScfGradientDriver
from .tddftgradientdriver import TddftGradientDriver
from .tddftorbitalresponse import TddftOrbitalResponse
from .scfhessiandriver import ScfHessianDriver
from .optimizationdriver import OptimizationDriver
from .pulsedrsp import PulsedResponse
from .rsppolarizability import Polarizability
from .rspabsorption import Absorption
from .rsplinabscross import LinearAbsorptionCrossSection
from .rspcdspec import CircularDichroismSpectrum
from .rspordspec import OpticalRotatoryDispersionSpectrum
from .rspc6 import C6
from .rsprixs import RIXS
from .rspshg import SHG
from .rspthg import THG
from .rspthgred import ThgReduced
from .rsptpatransition import TpaTransition
from .rspdoublerestrans import DoubleResTransition
from .rspthreepatransition import ThreePATransition
from .rsptpa import TPA
from .lrsolver import LinearResponseSolver
from .cppsolver import ComplexResponseSolver
from .polarizabilitygradient import PolarizabilityGradient
from .vibrationalanalysis import VibrationalAnalysis
from .visualizationdriver import VisualizationDriver
from .ensembledriver import EnsembleDriver
from .xtbdriver import XtbDriver
from .xtbgradientdriver import XtbGradientDriver
from .xtbhessiandriver import XtbHessianDriver
from .xpsdriver import XPSDriver
from .cli import cli
from .errorhandler import assert_msg_critical, VeloxChemError
from .inputparser import parse_bool


def select_scf_driver(task, scf_type):
    """
    Selects SCF driver.

    :param task:
        The MPI task.
    :param scf_type:
        The type of SCF calculation (restricted, unrestricted, or
        restricted_openshell).

    :return:
        The SCF driver object.
    """

    # check number of MPI nodes
    if task.mpi_rank == mpi_master():
        n_ao = task.ao_basis.get_dimensions_of_basis()
        assert_msg_critical(task.mpi_size == 1 or task.mpi_size <= n_ao,
                            'SCF: too many MPI processes')

    nalpha = task.molecule.number_of_alpha_occupied_orbitals(task.ao_basis)
    nbeta = task.molecule.number_of_beta_occupied_orbitals(task.ao_basis)

    if scf_type == 'restricted' and nalpha == nbeta:
        scf_drv = ScfRestrictedDriver(task.mpi_comm, task.ostream)
    elif scf_type == 'restricted' and nalpha != nbeta:
        scf_drv = ScfUnrestrictedDriver(task.mpi_comm, task.ostream)
    elif scf_type == 'unrestricted':
        scf_drv = ScfUnrestrictedDriver(task.mpi_comm, task.ostream)
    elif scf_type == 'restricted_openshell':
        scf_drv = ScfRestrictedOpenDriver(task.mpi_comm, task.ostream)
    else:
        assert_msg_critical(False, f'SCF: invalid scf_type {scf_type}')

    # set print level for input file based calculation
    scf_drv.print_level = 2

    return scf_drv


def select_rsp_property(task, mol_orbs, rsp_dict, method_dict):
    """
    Selects response property.

    :param task:
        The MPI task.
    :param mol_orbs:
        The molecular orbitals.
    :param rsp_dict:
        The dictionary of response input.
    :param method_dict:
        The dictionary of method settings.

    :return:
        The response property object.
    """

    # check number of MPI nodes
    if task.mpi_rank == mpi_master():
        nocc_a = task.molecule.number_of_alpha_occupied_orbitals(task.ao_basis)
        nocc_b = task.molecule.number_of_beta_occupied_orbitals(task.ao_basis)
        n_ov_a = nocc_a * (mol_orbs.number_of_mos() - nocc_a)
        n_ov_b = nocc_b * (mol_orbs.number_of_mos() - nocc_b)
        assert_msg_critical(
            task.mpi_size == 1 or task.mpi_size <= min(n_ov_a, n_ov_b),
            'Response: too many MPI processes')

    # check property type
    if 'property' in rsp_dict:
        prop_type = rsp_dict['property'].lower()
    else:
        prop_type = 'custom'

    if prop_type in [
            'polarizability',
            'dipole polarizability',
    ]:
        rsp_prop = Polarizability(rsp_dict, method_dict)

    elif prop_type in [
            'absorption',
            'uv-vis',
            'ecd',
    ]:
        assert_msg_critical(
            not ('frequencies' in rsp_dict and 'nstates' in rsp_dict),
            'Response: frequencies and nstates cannot both be specified')

        if 'frequencies' not in rsp_dict:
            rsp_prop = Absorption(rsp_dict, method_dict)
        elif 'frequencies' in rsp_dict and prop_type in [
                'absorption', 'uv-vis'
        ]:
            rsp_prop = LinearAbsorptionCrossSection(rsp_dict, method_dict)
        elif 'frequencies' in rsp_dict and prop_type == 'ecd':
            rsp_prop = CircularDichroismSpectrum(rsp_dict, method_dict)

    elif prop_type in [
            'linear absorption cross-section (cpp)',
            'linear absorption cross-section(cpp)',
            'linear absorption (cpp)',
            'linear absorption(cpp)',
            'absorption (cpp)',
            'absorption(cpp)',
    ]:
        rsp_prop = LinearAbsorptionCrossSection(rsp_dict, method_dict)

    elif prop_type in [
            'circular dichroism spectrum (cpp)',
            'circular dichroism spectrum(cpp)',
            'circular dichroism (cpp)',
            'circular dichroism(cpp)',
            'ecd (cpp)',
            'ecd(cpp)',
    ]:
        rsp_prop = CircularDichroismSpectrum(rsp_dict, method_dict)

    elif prop_type in [
            'optical rotatory dispersion (cpp)',
            'optical rotatory dispersion(cpp)',
            'optical rotation (cpp)',
            'optical rotation(cpp)',
            'ord (cpp)',
            'ord(cpp)',
    ]:
        rsp_prop = OpticalRotatoryDispersionSpectrum(rsp_dict, method_dict)

    elif prop_type == 'c6':
        rsp_prop = C6(rsp_dict, method_dict)

    elif prop_type == 'rixs':
        rsp_prop = RIXS(rsp_dict, method_dict)

    elif prop_type == 'shg':
        rsp_prop = SHG(rsp_dict, method_dict)

    elif prop_type == 'tpa transition':
        rsp_prop = TpaTransition(rsp_dict, method_dict)

    elif prop_type == 'excited state moment':
        rsp_prop = DoubleResTransition(rsp_dict, method_dict)

    elif prop_type == 'thg':
        rsp_prop = THG(rsp_dict, method_dict)

    elif prop_type in ['thgred', 'thg reduced']:
        rsp_prop = ThgReduced(rsp_dict, method_dict)

    elif prop_type == '3pa transition':
        rsp_prop = ThreePATransition(rsp_dict, method_dict)

    elif prop_type == 'tpa':
        rsp_prop = TPA(rsp_dict, method_dict)

    else:
        assert_msg_critical(False,
                            f'Response: invalid response property {prop_type}')

    # set print level for input file based calculation
    rsp_prop.print_level = 2

    return rsp_prop


def updated_dict_with_eri_settings(settings_dict, scf_drv):
    """
    Returns an updated dictionary with ERI settings from SCF driver.

    :param settings_dict:
        The original dictionary of settings.
    :param scf_drv:
        The SCF driver.

    :return:
        An updated dictionary with updated ERI settings.
    """

    new_dict = dict(settings_dict)

    if 'eri_thresh' not in new_dict:
        new_dict['eri_thresh'] = scf_drv.eri_thresh

    if not scf_drv.restart:
        new_dict['restart'] = 'no'

    return new_dict


def check_checkpoint_files(input_dict):
    """
    Checks that no checkpoint file set in the input is the final h5 file of
    the run. Every rank must call this.

    :param input_dict:
        The input dictionary, with the input file's path without its suffix
        under 'filename'.
    """

    # NOTE: every driver writes its results to the final h5 file of the run,
    # f'{filename}.h5'. A checkpoint file of that name would be overwritten by
    # the results, and a restart from it would then fail. Checkpoint files
    # sharing a name with each other, or with the names a driver derives from
    # its checkpoint file, are not checked here.
    final_h5 = Path(f"{input_dict['filename']}.h5").resolve()

    for group, settings in input_dict.items():
        if isinstance(settings, dict) and 'checkpoint_file' in settings:
            checkpoint_file = settings['checkpoint_file']
            assert_msg_critical(
                Path(checkpoint_file).resolve() != final_h5,
                f'@{group}: checkpoint_file {checkpoint_file} collides with ' +
                'the final h5 file of this run, where the results are ' +
                'written; set another name, or leave it unset for the default')


def main():
    """
    Runs VeloxChem with command line arguments.
    """
    try:
        return _main_body()
    except VeloxChemError as e:
        sys.stdout.flush()
        sys.stderr.flush()
        if os.environ.get("VLX_DEBUG"):
            traceback.print_exc()
        else:
            print(f'* VeloxChemError * {e}', file=sys.stderr)
            print("(set VLX_DEBUG=1 for full traceback)", file=sys.stderr)
        return 1


def _main_body():
    """
    Implementation of main.
    """

    program_start_time = datetime.now()

    # Parse command line

    parser = cli()
    args = parser.parse_args()

    # MPI task

    task = MpiTask([args.input_file, args.output_file], MPI.COMM_WORLD)
    task_type = task.input_dict['jobs']['task'].lower()

    check_checkpoint_files(task.input_dict)

    # Timelimit

    if 'maximum_hours' in task.input_dict['jobs']:
        maximum_hours = float(task.input_dict['jobs']['maximum_hours'])
        program_end_time = program_start_time + timedelta(hours=maximum_hours)
    else:
        program_end_time = None

    # Method settings
    # Note: the @pe group is added to method_dict as pe_options

    method_dict = (dict(task.input_dict['method_settings'])
                   if 'method_settings' in task.input_dict else {})
    method_dict['pe_options'] = (dict(task.input_dict['pe'])
                                 if 'pe' in task.input_dict else {})

    use_xtb = ('xtb' in method_dict)

    # Exciton model

    if task_type == 'exciton':
        exciton_dict = (dict(task.input_dict['exciton'])
                        if 'exciton' in task.input_dict else {})
        exciton_dict['program_end_time'] = program_end_time
        exciton_dict['filename'] = task.input_dict['filename']

        exciton_drv = ExcitonModelDriver(task.mpi_comm, task.ostream)
        exciton_drv.update_settings(exciton_dict, method_dict)
        exciton_drv.compute(task.molecule, task.ao_basis)

    # Force field generator

    if task_type == 'mm force field':
        force_field_dict = (dict(task.input_dict['force_field'])
                            if 'force_field' in task.input_dict else {})
        force_field_dict['filename'] = task.input_dict['filename']

        resp_dict = (dict(task.input_dict['resp_charges'])
                     if 'resp_charges' in task.input_dict else {})
        resp_dict['filename'] = task.input_dict['filename']

        force_field_drv = MMForceFieldGenerator(task.mpi_comm, task.ostream)
        force_field_drv.update_settings(force_field_dict, resp_dict)
        force_field_drv.compute(task.molecule, task.ao_basis)

    # Ensemble/trajectory calculation

    if task_type == 'ensemble':
        ensemble_dict = (dict(task.input_dict['ensemble'])
                         if 'ensemble' in task.input_dict else {})
        ensemble_dict['filename'] = task.input_dict['filename']

        spect_dict = (dict(task.input_dict['spectrum_settings'])
                      if 'spectrum_settings' in task.input_dict else {})
        scf_dict = (dict(task.input_dict['scf'])
                    if 'scf' in task.input_dict else {})
        rsp_dict = (dict(task.input_dict['response'])
                    if 'response' in task.input_dict else {})

        ens_drv = EnsembleDriver(task.mpi_comm, task.ostream)
        ens_drv.update_settings(ensemble_dict, spect_dict, scf_dict, rsp_dict,
                                method_dict)
        ens_drv.compute_from_input()

    # Diatomic vibronic spectrum using Numerov

    if task_type == 'numerov':
        numerov_dict = (dict(task.input_dict['numerov'])
                        if 'numerov' in task.input_dict else {})

        scf_dict = (dict(task.input_dict['scf'])
                    if 'scf' in task.input_dict else {})

        numerov_drv = NumerovDriver(task.mpi_comm, task.ostream)
        numerov_drv.update_settings(numerov_dict, scf_dict, method_dict)
        numerov_drv.compute(task.molecule, task.ao_basis)

    # Self-consistent field
    run_scf = task_type in [
        'hf', 'rhf', 'uhf', 'rohf', 'scf', 'uscf', 'roscf', 'wavefunction',
        'wave function', 'mp2', 'ump2', 'romp2', 'gradient', 'uscf_gradient',
        'hessian', 'optimize', 'response', 'pulses', 'visualization', 'loprop',
        'pe force field', 'vibrational', 'polarizability_gradient', 'xps'
    ]

    run_scf_only = task_type in [
        'hf', 'rhf', 'uhf', 'rohf', 'scf', 'uscf', 'roscf', 'wavefunction',
        'wave function'
    ]

    scf_type = 'restricted'
    if task_type in ['uhf', 'uscf', 'ump2', 'uscf_gradient']:
        scf_type = 'unrestricted'
    elif task_type in ['rohf', 'roscf', 'romp2']:
        scf_type = 'restricted_openshell'

    if run_scf:
        assert_msg_critical(task.molecule.number_of_atoms(),
                            'Molecule: no atoms found in molecule')

        # Triplet excited states come from TdaEigenSolver only, and nothing
        # computes their gradient or Hessian. Checked here, before the SCF.
        rsp_input = task.input_dict.get('response', {})
        rsp_spin = str(rsp_input.get('spin', 'singlet')).lower()
        if rsp_spin != 'singlet':
            assert_msg_critical(
                rsp_spin == 'triplet',
                'Response: spin is singlet or triplet')
            assert_msg_critical(
                task_type == 'response' and scf_type == 'restricted' and
                str(rsp_input.get('property', '')).lower()
                in ['absorption', 'uv-vis', 'ecd'] and
                'frequencies' not in rsp_input and
                parse_bool(rsp_input.get('tamm_dancoff', False)),
                'Response: triplet excited states are only implemented ' +
                'for the Tamm-Dancoff approximation with a restricted ' +
                'reference')
            assert_msg_critical(
                not any(key in task.input_dict for key in [
                    'orbital_response', 'gradient', 'vibrational',
                    'optimize_excited_state'
                ]),
                'Response: gradients and Hessians of triplet excited ' +
                'states are not implemented')
            xc_label = str(method_dict.get('xcfun', 'hf'))
            if xc_label.lower() != 'hf':
                assert_msg_critical(
                    parse_xc_func(xc_label.upper()).get_func_type() !=
                    xcfun_enum.mgga,
                    'Response: triplet excited states are not implemented ' +
                    'for meta-GGA functionals')

        scf_dict = (dict(task.input_dict['scf'])
                    if 'scf' in task.input_dict else {})
        scf_dict['program_end_time'] = program_end_time
        scf_dict['filename'] = task.input_dict['filename']

        if use_xtb:
            if 'potfile' in method_dict:
                errmsg = 'XtbDriver: The \'potfile\' keyword is not supported '
                errmsg += 'in XTB calculation.'
                if task.mpi_rank == mpi_master():
                    assert_msg_critical(False, errmsg)
            xtb_drv = XtbDriver(task.mpi_comm, task.ostream)
            xtb_drv.set_method(method_dict['xtb'].lower())
            xtb_drv.xtb_verbose = True
            xtb_results_not_used = xtb_drv.compute(task.molecule)
        else:
            scf_drv = select_scf_driver(task, scf_type)
            scf_drv.update_settings(scf_dict, method_dict)

            # For SCF geometry optimization, a common use case is to continue
            # from a checkpoint. Here we check if this is the case, and if so,
            # SCF for the input geometry will be skipped and will be taken care
            # of by the optimization driver.
            # This needs restart in both @optimize (default yes) and @scf
            # (default yes). OptimizationDriver.compute checks only its own
            # restart; when the SCF below runs, it writes the input geometry
            # to the checkpoint file, which the optimization driver then
            # reads.
            use_checkpoint_geometry = False

            if task_type == 'optimize':
                opt_dict = (dict(task.input_dict['optimize'])
                            if 'optimize' in task.input_dict else {})
                opt_restart = parse_bool(opt_dict.get('restart', True))
                opt_irc = parse_bool(opt_dict.get('irc', False))
                scf_restart = parse_bool(scf_dict.get('restart', True))
                # not an excited state geometry optimization
                if 'response' not in task.input_dict:
                    if opt_restart and scf_restart:
                        # not an irc
                        if not opt_irc:
                            # check validity of checkpoint
                            ecp_core_electrons = (
                                task.ao_basis.get_number_of_ecp_core_electrons(
                                ))
                            atom_basis_names = [
                                task.ao_basis.basis_sets()[i].get_name()
                                for i in task.ao_basis.basis_sets_indices()
                            ]
                            use_checkpoint_geometry = scf_drv.validate_checkpoint(
                                task.molecule.get_element_ids(),
                                task.ao_basis.get_label(),
                                scf_drv.scf_type,
                                ecp_core_electrons=ecp_core_electrons,
                                atom_basis_names=atom_basis_names)

            if not use_checkpoint_geometry:
                scf_results = scf_drv.compute(task.molecule, task.ao_basis,
                                              task.min_basis)

                mol_orbs = scf_drv.molecular_orbitals
                density = scf_drv.density

                if not scf_drv.is_converged:
                    return 1

                if (scf_drv.electric_field is not None and
                        task.molecule.get_charge() != 0):
                    if not run_scf_only:
                        task.ostream.print_warning(
                            'Charged molecule in electric field: stopping after SCF.')
                        task.finish()
                        return 0

    # Gradient

    if task_type in ['gradient', 'uscf_gradient']:

        grad_dict = (dict(task.input_dict['gradient'])
                     if 'gradient' in task.input_dict else {})
        grad_dict['program_end_time'] = program_end_time
        grad_dict['filename'] = task.input_dict['filename']

        run_excited_state_gradient = ('response' in task.input_dict)
        run_ground_state_gradient = (not run_excited_state_gradient)

        if run_ground_state_gradient:

            if use_xtb:
                grad_drv = XtbGradientDriver(xtb_drv)
                # set print level for input file based calculation
                grad_drv.print_level = 2
                grad_drv.update_settings(grad_dict, method_dict)
                grad_drv.compute(task.molecule)

            else:
                grad_drv = ScfGradientDriver(scf_drv)
                # set print level for input file based calculation
                grad_drv.print_level = 2
                grad_drv.update_settings(grad_dict, method_dict)
                grad_drv.compute(task.molecule, task.ao_basis, scf_results)

        elif run_excited_state_gradient:

            assert_msg_critical(
                not use_xtb,
                'Excited-state gradient is not supported with xTB')

            rsp_dict = dict(task.input_dict['response'])
            rsp_dict['program_end_time'] = program_end_time
            rsp_dict['filename'] = task.input_dict['filename']
            rsp_dict = updated_dict_with_eri_settings(rsp_dict, scf_drv)

            orbrsp_dict = (dict(task.input_dict['orbital_response'])
                           if 'orbital_response' in task.input_dict else {})

            assert_msg_critical(
                rsp_dict['property'].lower() in ['absorption', 'uv-vis', 'ecd'],
                'Invalid response property for gradient calculation')

            rsp_prop = select_rsp_property(task, mol_orbs, rsp_dict,
                                           method_dict)
            rsp_prop.init_driver(task.mpi_comm,
                                 task.ostream,
                                 method_type=scf_drv.scf_type)
            rsp_prop.compute(task.molecule, task.ao_basis, scf_results)

            # NOTE: the analytical gradient reads the response's results and
            # the type of its solver, and its numerical gradient computes the
            # response again, which sets up the RI anew. The response's RI set
            # is released so that the orbital response (CPHF) after it decides
            # RI or four-center with that memory free.
            rsp_prop._rsp_driver.release_ri()

            tddftgrad_drv = TddftGradientDriver(scf_drv)
            # set print level for input file based calculation
            tddftgrad_drv.print_level = 2
            tddftgrad_drv.update_settings(grad_dict, rsp_dict, orbrsp_dict,
                                          method_dict)
            tddftgrad_drv.compute(task.molecule, task.ao_basis, scf_drv,
                                  rsp_prop._rsp_driver, rsp_prop._rsp_property)

    # Hessian
    if task_type == 'hessian':
        hessian_dict = (dict(task.input_dict['hessian'])
                        if 'hessian' in task.input_dict else {})

        orbrsp_dict = (dict(task.input_dict['orbital_response'])
                       if 'orbital_response' in task.input_dict else {})
        orbrsp_dict['program_end_time'] = program_end_time
        orbrsp_dict['filename'] = task.input_dict['filename']

        if use_xtb:
            hessian_drv = XtbHessianDriver(xtb_drv)
            # set print level for input file based calculation
            hessian_drv.print_level = 2
            hessian_drv.update_settings(method_dict, hessian_dict)
            hessian_drv.compute(task.molecule)

        else:
            hessian_drv = ScfHessianDriver(scf_drv)
            # set print level for input file based calculation
            hessian_drv.print_level = 2
            hessian_drv.update_settings(method_dict, hessian_dict, orbrsp_dict)
            hessian_drv.compute(task.molecule, task.ao_basis)

    # Geometry optimization

    if task_type == 'optimize':

        if 'potfile' in method_dict:
            errmsg = 'OptimizationDriver: The \'potfile\' keyword is not '
            errmsg += 'supported in geometry optimization.'
            if task.mpi_rank == mpi_master():
                assert_msg_critical(False, errmsg)

        opt_dict = (dict(task.input_dict['optimize'])
                    if 'optimize' in task.input_dict else {})
        opt_dict['filename'] = task.input_dict['filename']

        run_excited_state_gradient = ('response' in task.input_dict)
        run_ground_state_gradient = (not run_excited_state_gradient)

        if run_ground_state_gradient:

            if use_xtb:
                grad_drv = XtbGradientDriver(xtb_drv)
                opt_drv = OptimizationDriver(grad_drv)
                opt_drv.keep_files = True
                opt_drv.update_settings(opt_dict)
                opt_results_not_used = opt_drv.compute(task.molecule)

            else:
                grad_drv = ScfGradientDriver(scf_drv)
                opt_drv = OptimizationDriver(grad_drv)
                opt_drv.keep_files = True
                opt_drv.update_settings(opt_dict)
                opt_results_not_used = opt_drv.compute(task.molecule,
                                                       task.ao_basis)

        elif run_excited_state_gradient:

            assert_msg_critical(
                not use_xtb,
                'Excited-state gradient is not supported with xTB')

            grad_dict = (task.input_dict['gradient']
                         if 'gradient' in task.input_dict else {})

            rsp_dict = dict(task.input_dict['response'])
            rsp_dict['program_end_time'] = program_end_time
            rsp_dict['filename'] = task.input_dict['filename']
            rsp_dict = updated_dict_with_eri_settings(rsp_dict, scf_drv)

            orbrsp_dict = (dict(task.input_dict['orbital_response'])
                           if 'orbital_response' in task.input_dict else {})

            assert_msg_critical(
                rsp_dict['property'].lower() in ['absorption', 'uv-vis', 'ecd'],
                'Invalid response property for geometry optimization')

            rsp_prop = select_rsp_property(task, mol_orbs, rsp_dict,
                                           method_dict)
            rsp_prop.init_driver(task.mpi_comm,
                                 task.ostream,
                                 method_type=scf_drv.scf_type)
            rsp_prop.compute(task.molecule, task.ao_basis, scf_results)

            tddftgrad_drv = TddftGradientDriver(scf_drv)
            tddftgrad_drv.update_settings(grad_dict, rsp_dict, orbrsp_dict,
                                          method_dict)

            opt_drv = OptimizationDriver(tddftgrad_drv)
            opt_drv.keep_files = True
            opt_drv.update_settings(opt_dict)
            opt_results_not_used = opt_drv.compute(task.molecule, task.ao_basis,
                                                   scf_drv,
                                                   rsp_prop._rsp_driver,
                                                   rsp_prop._rsp_property)

    # Vibrational analysis

    if task_type == 'vibrational':

        vib_dict = (task.input_dict['vibrational']
                    if 'vibrational' in task.input_dict else {})
        vib_dict['filename'] = task.input_dict['filename']

        hessian_dict = (task.input_dict['hessian']
                        if 'hessian' in task.input_dict else {})

        polgrad_dict = (task.input_dict['polarizability_gradient']
                        if 'polarizability_gradient' in task.input_dict else {})

        orbrsp_dict = (task.input_dict['orbital_response']
                       if 'orbital_response' in task.input_dict else {})
        orbrsp_dict['program_end_time'] = program_end_time
        orbrsp_dict['filename'] = task.input_dict['filename']

        rsp_dict = (task.input_dict['response']
                    if 'response' in task.input_dict else {})
        rsp_dict['filename'] = task.input_dict['filename']

        grad_dict = (task.input_dict['gradient']
                     if 'gradient' in task.input_dict else {})

        run_excited_state_vibanalysis = ('state_deriv_index' in vib_dict)
        run_ground_state_vibanalysis = (not run_excited_state_vibanalysis)

        if use_xtb:
            vibrational_drv = VibrationalAnalysis(xtb_drv)
            # set print level for input file based calculation
            vibrational_drv.print_level = 2
            vibrational_drv.update_settings(method_dict,
                                            vib_dict,
                                            hessian_dict=hessian_dict,
                                            cphf_dict=orbrsp_dict,
                                            rsp_dict=rsp_dict,
                                            polgrad_dict=polgrad_dict)

        else:
            if run_ground_state_vibanalysis:
                vibrational_drv = VibrationalAnalysis(scf_drv)
                # set print level for input file based calculation
                vibrational_drv.print_level = 2
                vibrational_drv.update_settings(method_dict,
                                                vib_dict,
                                                hessian_dict=hessian_dict,
                                                cphf_dict=orbrsp_dict,
                                                rsp_dict=rsp_dict,
                                                polgrad_dict=polgrad_dict)
            elif run_excited_state_vibanalysis:
                assert_msg_critical(
                    rsp_dict['property'].lower()
                    in ['absorption', 'uv-vis', 'ecd'],
                    'Invalid response property for vibrational analysis')

                rsp_prop = select_rsp_property(task, mol_orbs, rsp_dict,
                                               method_dict)
                rsp_prop.init_driver(task.mpi_comm,
                                     task.ostream,
                                     method_type=scf_drv.scf_type)
                rsp_prop.compute(task.molecule, task.ao_basis, scf_results)

                vibrational_drv = VibrationalAnalysis(scf_drv,
                                                      rsp_prop._rsp_driver)
                # set print level for input file based calculation
                vibrational_drv.print_level = 2
                vibrational_drv.update_settings(method_dict,
                                                vib_dict,
                                                hessian_dict=hessian_dict,
                                                cphf_dict=orbrsp_dict,
                                                rsp_dict=rsp_dict,
                                                polgrad_dict=polgrad_dict)

        vib_results_not_used = vibrational_drv.compute(task.molecule,
                                                       task.ao_basis)

    # Polarizability gradient

    if task_type == 'polarizability_gradient':

        polgrad_dict = (task.input_dict['polarizability_gradient']
                        if 'polarizability_gradient' in task.input_dict else {})
        orbrsp_dict = (task.input_dict['orbital_response']
                       if 'orbital_response' in task.input_dict else {})
        rsp_dict = (task.input_dict['response']
                    if 'response' in task.input_dict else {})

        rsp_dict['program_end_time'] = program_end_time
        rsp_dict['filename'] = task.input_dict['filename']
        rsp_dict = updated_dict_with_eri_settings(rsp_dict, scf_drv)

        polgrad_drv = PolarizabilityGradient(scf_drv, task.mpi_comm,
                                             task.ostream)
        polgrad_drv.update_settings(polgrad_dict, orbrsp_dict, method_dict)

        polgrad_drv.print_level = 2
        polgrad_drv.do_print_polgrad = True

        if polgrad_drv.is_complex:
            lr_drv = ComplexResponseSolver()
        else:
            lr_drv = LinearResponseSolver()
        lr_drv.a_operator = "electric dipole"
        lr_drv.b_operator = "electric dipole"
        lr_drv.update_settings(rsp_dict, method_dict)
        lr_drv.frequencies = polgrad_drv.frequencies
        lr_results = lr_drv.compute(task.molecule, task.ao_basis, scf_results)

        # NOTE: the polarizability gradient reads only lr_results; the linear
        # response's RI set is released so that its CPHF decides RI or
        # four-center with that memory free.
        lr_drv.release_ri()

        polgrad_results_not_used = polgrad_drv.compute(
            task.molecule, task.ao_basis, scf_drv.scf_results, lr_results)

    # Response

    if (task_type == 'response' and
            scf_drv.scf_type in ['restricted', 'unrestricted']):

        rsp_dict = (dict(task.input_dict['response'])
                    if 'response' in task.input_dict else {})
        rsp_dict['program_end_time'] = program_end_time
        rsp_dict['filename'] = task.input_dict['filename']
        rsp_dict = updated_dict_with_eri_settings(rsp_dict, scf_drv)

        # NOTE: of what a response task runs below, only the excited-state
        # gradient, vibrational analysis and optimization are given the SCF
        # driver, and the gradients read the RI driver it formed. Without
        # those sections in the input, the RI driver is released before the
        # response forms its own.
        if not any(key in task.input_dict for key in
                   ['gradient', 'vibrational', 'optimize_excited_state']):
            scf_drv.release_ri()

        rsp_prop = select_rsp_property(task, mol_orbs, rsp_dict, method_dict)
        rsp_prop.init_driver(task.mpi_comm,
                             task.ostream,
                             method_type=scf_drv.scf_type)
        rsp_prop.compute(task.molecule, task.ao_basis, scf_results)

        if not rsp_prop.is_converged:
            return 1

        # Calculate the excited-state gradient if requested

        if 'property' in rsp_dict:
            prop_type = rsp_dict['property'].lower()
        else:
            prop_type = None

        if prop_type in ['absorption', 'uv-vis', 'ecd']:

            # NOTE: what follows (the orbital response, the gradient, the
            # excited-state Hessian) reads the response's results and the type
            # of its solver, and computes the response again where it needs
            # it, which sets up the RI anew. The response's RI set is released
            # so that the orbital response (CPHF) decides RI or four-center
            # with that memory free.
            if any(key in task.input_dict for key in
                   ['orbital_response', 'gradient', 'vibrational']):
                rsp_prop._rsp_driver.release_ri()

            if 'orbital_response' in task.input_dict:
                orbrsp_dict = task.input_dict['orbital_response']
                if 'tamm_dancoff' in rsp_dict:
                    orbrsp_dict['tamm_dancoff'] = rsp_dict['tamm_dancoff']
                # TODO: if gradient dict is not defined, do just the
                # orbital response. This is for testing/benchmarking
                # only and should be removed or done in a better way
                # (e.g. task_type = orbital-response)
                if 'gradient' not in task.input_dict:
                    orbrsp_drv = TddftOrbitalResponse(task.mpi_comm,
                                                      task.ostream)
                    orbrsp_drv.update_settings(orbrsp_dict, method_dict)
                    orbrsp_drv.compute(task.molecule, task.ao_basis,
                                       scf_drv.scf_results,
                                       rsp_prop._rsp_property)
            else:
                orbrsp_dict = {}

            # Excited state gradient
            if 'gradient' in task.input_dict:
                grad_dict = task.input_dict['gradient']
                tddftgrad_drv = TddftGradientDriver(scf_drv)
                # set print level for input file based calculation
                tddftgrad_drv.print_level = 2
                tddftgrad_drv.update_settings(grad_dict, rsp_dict, orbrsp_dict,
                                              method_dict)
                tddftgrad_drv.compute(task.molecule, task.ao_basis, scf_drv,
                                      rsp_prop._rsp_driver,
                                      rsp_prop._rsp_property)

            # Excited state Hessian and vibrational analysis
            if 'vibrational' in task.input_dict:
                vib_dict = task.input_dict['vibrational']
                vib_dict['filename'] = task.input_dict['filename']

                hessian_dict = (task.input_dict['hessian']
                                if 'hessian' in task.input_dict else {})

                polgrad_dict = (task.input_dict['polarizability_gradient']
                                if 'polarizability_gradient' in task.input_dict
                                else {})

                orbrsp_dict = (task.input_dict['orbital_response']
                               if 'orbital_response' in task.input_dict else {})
                orbrsp_dict['program_end_time'] = program_end_time
                orbrsp_dict['filename'] = task.input_dict['filename']

                rsp_dict = (task.input_dict['response']
                            if 'response' in task.input_dict else {})
                rsp_dict['filename'] = task.input_dict['filename']

                grad_dict = (task.input_dict['gradient']
                             if 'gradient' in task.input_dict else {})

                vibrational_drv = VibrationalAnalysis(scf_drv,
                                                      rsp_prop._rsp_driver)
                # set print level for input file based calculation
                vibrational_drv.print_level = 2
                vibrational_drv.update_settings(method_dict,
                                                vib_dict,
                                                hessian_dict=hessian_dict,
                                                cphf_dict=orbrsp_dict,
                                                rsp_dict=rsp_dict,
                                                polgrad_dict=polgrad_dict)

                vib_results_not_used = vibrational_drv.compute(
                    task.molecule, task.ao_basis)

            # Excited state optimization
            if 'optimize_excited_state' in task.input_dict:
                opt_dict = task.input_dict['optimize_excited_state']
                tddftgrad_drv = TddftGradientDriver(scf_drv)
                tddftgrad_drv.update_settings(opt_dict, rsp_dict, orbrsp_dict,
                                              method_dict)
                opt_drv = OptimizationDriver(tddftgrad_drv)
                opt_drv.compute(task.molecule, task.ao_basis, scf_drv,
                                rsp_prop._rsp_driver, rsp_prop._rsp_property)

    # Pulsed Linear Response Theory

    if ((task_type == 'pulses' or 'pulses' in task.input_dict) and
            scf_drv.scf_type == 'restricted'):
        prt_dict = (task.input_dict['pulses']
                    if 'pulses' in task.input_dict else {})

        cpp_dict = updated_dict_with_eri_settings({}, scf_drv)

        pulsed_response = PulsedResponse(task.mpi_comm, task.ostream)
        pulsed_response.update_settings(prt_dict, cpp_dict, method_dict)
        pulsed_response.compute(task.molecule, task.ao_basis, scf_results)

    # MP2 perturbation theory

    if task_type in ['mp2', 'ump2', 'romp2']:
        mp2_dict = task.input_dict['mp2'] if 'mp2' in task.input_dict else {}
        mp2_dict = updated_dict_with_eri_settings(mp2_dict, scf_drv)

        mp2_drv = Mp2Driver(task.mpi_comm, task.ostream)
        mp2_drv.update_settings(mp2_dict, method_dict)
        mp2_drv.compute(task.molecule, task.ao_basis, scf_results)

    # XPS

    if task_type == 'xps':
        assert_msg_critical(
            not use_xtb,
            'XPS task is not supported with xTB; please use an SCF/DFT method.')

        xps_dict = (dict(task.input_dict['xps'])
                    if 'xps' in task.input_dict else {})
        xps_dict['filename'] = task.input_dict['filename']

        xps_drv = XPSDriver(task.mpi_comm, task.ostream)
        xps_drv.update_settings(xps_dict, method_dict)
        element = xps_dict['element'] if 'element' in xps_dict else None

        assert_msg_critical(
            'elements' not in xps_dict,
            'XPS task uses only element in the xps input group')

        assert_msg_critical(element is not None,
                            'XPS task requires element in the xps input group')

        xps_results = xps_drv.compute(task.molecule,
                                      task.ao_basis,
                                      scf_drv,
                                      element=element)
        xps_drv.print_results(xps_results)

    # Cube file

    if task_type == 'visualization':
        cube_dict = (task.input_dict['visualization']
                     if 'visualization' in task.input_dict else {})

        mol_orbs = mol_orbs.broadcast(task.mpi_comm, root=mpi_master())
        density = density.broadcast(task.mpi_comm, root=mpi_master())

        vis_drv = VisualizationDriver(task.mpi_comm)
        vis_drv.gen_cubes(cube_dict, task.molecule, task.ao_basis, mol_orbs,
                          density)

    # PE force field

    if task_type in ['loprop', 'pe force field']:
        pe_ff_gen = PEForceFieldGenerator(task.mpi_comm, task.ostream)
        pe_ff_gen.compute(task.molecule, task.ao_basis, scf_results)

    # RESP/ESP charges

    if task_type in ['resp charges', 'esp charges']:
        if (task_type == 'resp charges' and 'resp_charges' in task.input_dict):
            charges_dict = task.input_dict['resp_charges']
        elif (task_type == 'esp charges' and 'esp_charges' in task.input_dict):
            charges_dict = task.input_dict['esp_charges']
        else:
            charges_dict = {}

        charges_dict['filename'] = task.input_dict['filename']

        if task_type == 'resp charges':
            chg_drv = RespChargesDriver(task.mpi_comm, task.ostream)
        elif task_type == 'esp charges':
            chg_drv = EspChargesDriver(task.mpi_comm, task.ostream)

        chg_drv.update_settings(charges_dict, method_dict)

        if task.molecule.number_of_atoms() == 0:
            molecules = chg_drv.read_multiple_molecules()
            basis_name = task.input_dict['method_settings']['basis'].upper()
            basis_path = task.input_dict['method_settings'].get(
                'basis_path', '.')
            use_ecp = task.input_dict['method_settings'].get('use_ecp', 'auto')
            basis_sets = [
                MolecularBasis.read(mol,
                                    basis_name,
                                    basis_path,
                                    verbose=False,
                                    use_ecp=use_ecp) for mol in molecules
            ]
            chg_drv.compute(molecules, basis_sets)
        else:
            chg_drv.compute(task.molecule, task.ao_basis)

    # All done

    task.finish()
    return 0
