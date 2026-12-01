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
import hashlib
import json
import time
import numpy as np

from .veloxchemlib import (mpi_master, bohr_in_angstroms,
                           chemical_element_identifier, chemical_element_label,
                           FikaChargeSummation, FikaClassicalSystem,
                           FikaInnerSwitch, FikaQmmmEmbeddingDriver,
                           FikaQmmmEmbeddingOptions, FikaQmmmSources,
                           FikaTholeDamping)
from .errorhandler import assert_msg_critical
from .fikapotfilesource import (normalize_potfile_source,
                                potfile_source_description,
                                potfile_source_path)

# Default inner switching function of the fika embedding (angstrom): r_on and
# r_off for every pair of atoms of different residues, and element-pair radii.
# The radii have two roles.
# - Bonded pairs: a covalent bond between residues keeps a reduced coupling
#   across the bond (peptide C-N, 1.33 A: S 0.26 with 1.0/1.9). Two bonds that
#   1.0/1.9 leaves nearly unswitched get larger radii: the phosphodiester
#   P-O3' bond of nucleic acids (1.52-1.67 A; S 0.65-0.89 with 1.0/1.9,
#   0.25-0.54 with 1.2/2.1) and the disulfide S-S bond (2.04 A; S 1 with
#   1.0/1.9, 0.38 with 1.65/2.55).
# - Nonbonded pairs: an H is bonded within its own residue, so H-O, H-N and
#   H-H pairs of different residues are hydrogen bonds or other contacts,
#   which 1.0/1.9 would scale (S 0.60 at 1.5 A, 0.92 at 1.7 A). Their radii
#   0.6/1.5 leave them unswitched from 1.5 A and scale only shorter contacts.
default_fika_switching = {
    'r_on': 1.0,
    'r_off': 1.9,
    'pairs': {
        'P-O': [1.2, 2.1],
        'S-S': [1.65, 2.55],
        'H-O': [0.6, 1.5],
        'H-N': [0.6, 1.5],
        'H-H': [0.6, 1.5],
    },
}


def fika_switching_pairs(switching):
    """
    Gets the element-pair radii of a switching dictionary.

    :param switching:
        The switching dictionary; its optional 'pairs' entry maps element
        pairs such as 'C-N' to [r_on, r_off] (in the unit of the
        dictionary).

    :return:
        A dictionary {(atomic number, atomic number): (r_on, r_off)}.
    """

    result = {}
    for key, radii in switching.get('pairs', {}).items():
        symbols = str(key).split('-')
        assert_msg_critical(
            len(symbols) == 2,
            f"fika embedding: switching pair '{key}' needs the form 'A-B'")
        elements = tuple(
            chemical_element_identifier(symbol.strip().upper())
            for symbol in symbols)
        assert_msg_critical(
            all(z > 0 for z in elements),
            f"fika embedding: switching pair '{key}' has an unknown element")
        assert_msg_critical(
            len(radii) == 2,
            f"fika embedding: switching pair '{key}' needs [r_on, r_off]")
        r_on, r_off = float(radii[0]), float(radii[1])
        assert_msg_critical(
            0.0 <= r_on < r_off,
            f"fika embedding: switching pair '{key}' needs 0 <= r_on < r_off")
        assert_msg_critical(
            elements not in result and elements[::-1] not in result,
            f"fika embedding: switching pair '{key}' given twice")
        result[elements] = (r_on, r_off)
    return result


def fika_switching_radii(switching):
    """
    Gets the radii of a switching dictionary in bohr, each entry given
    replacing its default in default_fika_switching: r_on, r_off and each
    element pair of 'pairs' (an unordered pair). Entries not given keep their
    defaults; the unit of the dictionary applies to the given entries.

    :param switching:
        The switching dictionary (see fika_embedding_sanity_check).

    :return:
        r_on, r_off and {(atomic number, atomic number): (r_on, r_off)}, in
        bohr.
    """

    unit = str(switching.get('unit', 'angstrom')).lower()
    assert_msg_critical(
        (len(unit) >= 3 and 'angstrom'.startswith(unit)) or
        unit in ('au', 'bohr'),
        'fika embedding: switching unit must be angstrom or bohr')
    angstrom = 1.0 / bohr_in_angstroms()
    scale = angstrom if 'angstrom'.startswith(unit) else 1.0

    r_on = (float(switching['r_on']) * scale if 'r_on' in switching else
            default_fika_switching['r_on'] * angstrom)
    r_off = (float(switching['r_off']) * scale if 'r_off' in switching else
             default_fika_switching['r_off'] * angstrom)
    assert_msg_critical(0.0 <= r_on < r_off,
                        'fika embedding: switching needs 0 <= r_on < r_off')

    pairs = {
        tuple(sorted(elements)): (a * angstrom, b * angstrom)
        for elements, (a, b) in fika_switching_pairs(
            default_fika_switching).items()
    }
    for elements, (a, b) in fika_switching_pairs(switching).items():
        pairs[tuple(sorted(elements))] = (a * scale, b * scale)
    return r_on, r_off, pairs


def is_fika_embedding(embedding):
    """
    Checks whether an embedding dictionary selects the fika embedding.

    :param embedding:
        The embedding dictionary (or None).

    :return:
        True if settings.embedding_method is 'fika' (case insensitive).
    """

    if not isinstance(embedding, dict):
        return False
    method = embedding.get('settings', {}).get('embedding_method', '')
    return isinstance(method, str) and method.lower() == 'fika'


def fika_embedding_text(embedding):
    """
    Gets a canonical text of a fika embedding dictionary to compare
    checkpoints: its settings and inputs (objects by type), and for a potfile
    given as a file the SHA-256 hash of the file. A checkpoint written with
    other content at the same path then does not match. Call it on the master
    rank, which reads the potfile.

    :param embedding:
        The embedding dictionary.

    :return:
        The text.
    """

    data = dict(embedding)

    potfile = embedding.get('inputs', {}).get('potfile')
    if potfile is not None:
        path = potfile_source_path(potfile)
        if path is not None:
            with open(path, 'rb') as fh:
                data['potfile_sha256'] = hashlib.sha256(fh.read()).hexdigest()

    return json.dumps(data, sort_keys=True,
                      default=lambda obj: f'<{type(obj).__name__}>')


def fika_embedding_sanity_check(embedding):
    """
    Checks a fika embedding dictionary:

        settings:
            - embedding_method: 'fika'
            - damping: 'thole' or None (default: None, no damping). Damping
              and switching are mutually exclusive.
            - thole_a: the Thole parameter (default 2.1304)
            - switching: dictionary with r_on, r_off, pairs (element pairs
              such as 'P-O' with [r_on, r_off]) and unit ('angstrom', the
              default, or 'bohr'), the inner switching function of the MM
              permanent-charge field and the MM dipole coupling of pairs of
              different residues. Each entry given replaces its default in
              default_fika_switching (r_on 1.0, r_off 1.9 angstrom, pairs
              P-O, S-S, H-O, H-N and H-H); entries not given keep their
              defaults. Set switching to None to disable it.
            - induced_dipoles: tolerance, field_accuracy, max_iterations,
              summation ('automatic', 'direct' or 'multipole')
            - fock_threshold, fock_summation
        inputs: one of
            - pdb_file, solvent, and optionally radius or shells, unit
              ('angstrom' or 'bohr') and solute (residue name, 'MOL'): the QM
              molecule is the solute of the PDB file;
            - potfile: a potential-file descriptor with the classical
              environment. A string is a legacy file path; an explicit
              descriptor is ``{'type': 'file', 'path': ...}`` or
              ``{'type': 'string', 'text': ...}``;
            - objects: {'classical_system': FikaClassicalSystem}.

    :param embedding:
        The embedding dictionary.
    """

    assert_msg_critical(is_fika_embedding(embedding),
                        'fika embedding: embedding_method must be fika')
    settings = embedding['settings']
    inputs = embedding.get('inputs')
    assert_msg_critical(isinstance(inputs, dict),
                        "fika embedding: missing 'inputs' dictionary")

    known = {
        'embedding_method', 'damping', 'thole_a', 'switching',
        'induced_dipoles', 'fock_threshold', 'fock_summation'
    }
    unknown = set(settings) - known
    assert_msg_critical(
        not unknown,
        f'fika embedding: unknown settings {sorted(unknown)}')
    damping = settings.get('damping')
    assert_msg_critical(
        damping is None or str(damping).lower() in ('thole', 'none'),
        "fika embedding: damping must be 'thole' or None")
    switching = settings.get('switching')
    damping_enabled = (damping is not None and
                       str(damping).lower() != 'none')
    assert_msg_critical(
        not (damping_enabled and switching is not None),
        'fika embedding: damping and switching are mutually exclusive')
    if switching is not None:
        assert_msg_critical(
            isinstance(switching, dict),
            'fika embedding: switching must be a dictionary')
        unknown = set(switching) - {'r_on', 'r_off', 'unit', 'pairs'}
        assert_msg_critical(
            not unknown,
            f'fika embedding: unknown switching entries {sorted(unknown)}')
        assert_msg_critical(
            isinstance(switching.get('pairs', {}), dict),
            'fika embedding: switching pairs must be a dictionary')
        fika_switching_radii(switching)
    dipoles = settings.get('induced_dipoles', {})
    assert_msg_critical(
        isinstance(dipoles, dict) and not (set(dipoles) - {
            'tolerance', 'field_accuracy', 'max_iterations', 'summation'
        }), 'fika embedding: induced_dipoles takes tolerance, ' +
        'field_accuracy, max_iterations and summation')
    for key in ('summation',):
        if key in dipoles:
            assert_msg_critical(
                str(dipoles[key]).lower() in ('automatic', 'direct',
                                              'multipole'),
                'fika embedding: summation must be automatic, direct or ' +
                'multipole')

    has_pdb = 'pdb_file' in inputs
    has_potfile = 'potfile' in inputs
    has_objects = 'objects' in inputs
    assert_msg_critical(
        sum((has_pdb, has_potfile, has_objects)) == 1,
        "fika embedding: inputs need either 'pdb_file', 'potfile' or " +
        "'objects'")
    if has_pdb:
        assert_msg_critical('solvent' in inputs,
                            "fika embedding: inputs need 'solvent'")
        unknown = set(inputs) - {
            'pdb_file', 'solvent', 'radius', 'shells', 'unit', 'solute'
        }
    elif has_potfile:
        unknown = set(inputs) - {'potfile'}
        try:
            normalize_potfile_source(inputs['potfile'])
        except (TypeError, ValueError) as exc:
            assert_msg_critical(False, f'fika embedding: {exc}')
    else:
        assert_msg_critical(
            isinstance(inputs['objects'], dict) and isinstance(
                inputs['objects'].get('classical_system'),
                FikaClassicalSystem),
            "fika embedding: objects need a 'classical_system' " +
            '(FikaClassicalSystem)')
        unknown = set(inputs) - {'objects'}
    assert_msg_critical(not unknown,
                        f'fika embedding: unknown inputs {sorted(unknown)}')


# The keys of the @pe input group: the settings of the fika embedding with
# switching and induced_dipoles flattened into prefixed keys.
fika_pe_input_keys = {
    'damping': 'str_lower',
    'thole_a': 'float',
    'switching': 'str_lower',
    'switching_parameters': 'switching_list',
    'switching_unit': 'str_lower',
    'induced_tolerance': 'float',
    'induced_field_accuracy': 'float',
    'induced_max_iterations': 'int',
    'induced_summation': 'str_lower',
    'fock_threshold': 'float',
    'fock_summation': 'str_lower',
}


def _switching_parameters(text):
    """
    Converts the value of the @pe option switching_parameters, triples of
    label, r_on and r_off separated by spaces or commas (label 'default' for
    the radii of every other pair, or an element pair such as P-O), into the
    entries of a switching dictionary.

    :param text:
        The option value.

    :return:
        A dictionary with r_on and r_off (from 'default') and pairs.
    """

    tokens = text.replace(',', ' ').split()
    assert_msg_critical(
        tokens and len(tokens) % 3 == 0,
        'fika embedding: @pe option switching_parameters needs triples of ' +
        'label, r_on and r_off')
    entries = {}
    pairs = {}
    for k in range(0, len(tokens), 3):
        label = tokens[k]
        try:
            r_on, r_off = float(tokens[k + 1]), float(tokens[k + 2])
        except ValueError:
            assert_msg_critical(
                False, 'fika embedding: @pe option switching_parameters: ' +
                f'{label} needs two numbers, not {tokens[k + 1]} ' +
                f'{tokens[k + 2]}')
        if label.lower() == 'default':
            assert_msg_critical(
                'r_on' not in entries,
                'fika embedding: @pe option switching_parameters: default ' +
                'given twice')
            entries['r_on'], entries['r_off'] = r_on, r_off
        else:
            assert_msg_critical(
                label not in pairs,
                'fika embedding: @pe option switching_parameters: ' +
                f'{label} given twice')
            pairs[label] = [r_on, r_off]
    if pairs:
        entries['pairs'] = pairs
    return entries


def fika_settings_from_input(pe_options):
    """
    Converts the options of the @pe input group into the settings of the
    fika embedding (see fika_embedding_sanity_check). Keys that are not given
    keep their defaults.

    :param pe_options:
        The dictionary of the @pe input group: key and value strings, with
        the keys of fika_pe_input_keys.

    :return:
        The settings dictionary, with embedding_method 'fika'.
    """

    unknown = set(pe_options) - set(fika_pe_input_keys)
    assert_msg_critical(
        not unknown,
        f'fika embedding: unknown @pe options {sorted(unknown)}; the @pe ' +
        f'group takes {", ".join(fika_pe_input_keys)}')

    values = {}
    for key, val in pe_options.items():
        value_type = fika_pe_input_keys[key]
        text = str(val).strip()
        try:
            if value_type == 'float':
                values[key] = float(text)
            elif value_type == 'int':
                values[key] = int(text)
            elif value_type == 'switching_list':
                values[key] = _switching_parameters(text)
            else:
                values[key] = text.lower()
        except ValueError:
            assert_msg_critical(
                False, f'fika embedding: @pe option {key} needs a value ' +
                f'of type {value_type}, not {text}')

    settings = {'embedding_method': 'fika'}

    if 'damping' in values:
        settings['damping'] = (None if values['damping'] == 'none' else
                               values['damping'])
    if 'thole_a' in values:
        settings['thole_a'] = values['thole_a']

    radii = dict(values.get('switching_parameters', {}))
    if 'switching_unit' in values:
        radii['unit'] = values['switching_unit']
    if 'switching' in values:
        assert_msg_critical(
            values['switching'] == 'none',
            'fika embedding: @pe option switching takes only none; give ' +
            'the radii as switching_parameters')
        assert_msg_critical(
            not radii,
            'fika embedding: @pe option switching: none excludes ' +
            'switching_parameters and switching_unit')
        settings['switching'] = None
    elif radii:
        settings['switching'] = radii

    dipoles = {
        key[len('induced_'):]: values[key]
        for key in ('induced_tolerance', 'induced_field_accuracy',
                    'induced_max_iterations', 'induced_summation')
        if key in values
    }
    if dipoles:
        settings['induced_dipoles'] = dipoles

    for key in ('fock_threshold', 'fock_summation'):
        if key in values:
            settings[key] = values[key]

    return settings


class FikaEmbedding:
    """
    Polarizable embedding through fika: the classical system (from a PDB
    file with the fika force-field library, a potential file, or given as an
    object) and the options of FikaQmmmEmbeddingDriver. The embedding is
    computed on the master rank (with its OpenMP threads); the other ranks
    get no contribution, as the SCF and response drivers use it there only.

    Tolerances follow the convergence threshold of the calling driver: the
    induced-dipole tolerance min(1e-8, conv_thresh / 10), the field accuracy
    a tenth of it and the Fock screening threshold min(1e-12, conv_thresh *
    1e-4), unless set.

    :param molecule:
        The QM molecule; with a PDB file it must be the solute.
    :param ao_basis:
        The AO basis set.
    :param options:
        The embedding dictionary (see fika_embedding_sanity_check).
    :param comm:
        The MPI communicator.
    :param conv_thresh:
        The convergence threshold of the calling driver.
    """

    def __init__(self, molecule, ao_basis, options, comm=None, conv_thresh=1.0e-6):

        if comm is None:
            comm = MPI.COMM_WORLD

        fika_embedding_sanity_check(options)

        self.comm = comm
        self.rank = comm.Get_rank()
        self.molecule = molecule
        self.basis = ao_basis
        self.options = options

        settings = options['settings']
        inputs = options['inputs']

        if 'pdb_file' in inputs:
            from .fikapdbreader import FikaPdbReader

            reader = FikaPdbReader(comm)
            residues = reader.read(inputs['pdb_file'])
            solute = inputs.get('solute', 'MOL')
            self.classical_system, self.residues = reader.get_classical_system(
                residues,
                inputs['solvent'],
                radius=inputs.get('radius'),
                shells=inputs.get('shells'),
                solute=solute,
                unit=inputs.get('unit', 'angstrom'))
            self._check_molecule(reader.get_solute(residues, solute))
        elif 'potfile' in inputs:
            from .fikapotfilereader import FikaPotfileReader

            self.classical_system = FikaPotfileReader(comm).read(
                inputs['potfile'])
            self.residues = None
        else:
            self.classical_system = inputs['objects']['classical_system']
            self.residues = None

        damping = settings.get('damping')
        if damping is None or str(damping).lower() == 'none':
            self.damping = None
        else:
            self.damping = FikaTholeDamping(settings.get('thole_a', 2.1304))

        switching = settings.get('switching')
        if (switching is None and 'switching' not in settings and
                self.damping is None):
            switching = default_fika_switching
        if switching is None:
            self.switching = None
        else:
            r_on, r_off, pairs = fika_switching_radii(switching)
            self.switching = FikaInnerSwitch(r_on, r_off, pairs)

        dipoles = settings.get('induced_dipoles', {})
        self.driver_options = FikaQmmmEmbeddingOptions()
        induced = self.driver_options.induced
        induced.tolerance = dipoles.get('tolerance',
                                        min(1.0e-8, 0.1 * conv_thresh))
        induced.field_accuracy = dipoles.get('field_accuracy',
                                             0.1 * induced.tolerance)
        if 'max_iterations' in dipoles:
            induced.max_iterations = dipoles['max_iterations']
        induced.summation = self._summation(dipoles.get('summation',
                                                        'automatic'))
        self.driver_options.induced = induced
        self.driver_options.fock_threshold = settings.get(
            'fock_threshold', min(1.0e-12, 1.0e-4 * conv_thresh))
        self.driver_options.fock_summation = self._summation(
            settings.get('fock_summation', 'automatic'))
        # Unconverged dipoles are reported below (assert_msg_critical).
        self.driver_options.allow_unconverged = True

        # Built on first use by the rank that computes: the geometry-only
        # parts (sites, permanent field and Fock matrix, dipole operator) are
        # then reused by every computation.
        self.driver = None
        self.result = None
        self.timing = 0.0

    @staticmethod
    def _summation(value):

        return {
            'automatic': FikaChargeSummation.automatic,
            'direct': FikaChargeSummation.direct,
            'multipole': FikaChargeSummation.multipole,
        }[str(value).lower()]

    def _check_molecule(self, solute):
        """
        Checks that the QM molecule is the solute of the PDB file.
        """

        same = np.array_equal(self.molecule.get_element_ids(),
                              solute.get_element_ids())
        if same:
            same = np.max(
                np.abs(self.molecule.get_coordinates_in_bohr() -
                       solute.get_coordinates_in_bohr()),
                initial=0.0) < 1.0e-8
        assert_msg_critical(
            same, 'fika embedding: the molecule is not the solute of the ' +
            'PDB file (take it from FikaPdbReader.get_solute)')

    def _compute(self, density_matrix, sources, initial_guess=None):
        """
        Computes the embedding of a density on the master rank, the dipole
        solve starting from `initial_guess` (None: alpha F).
        """

        t0 = time.time()
        if self.driver is None:
            self.driver = FikaQmmmEmbeddingDriver(self.molecule, self.basis,
                                                  self.classical_system,
                                                  self.damping,
                                                  self.driver_options,
                                                  self.switching)
        result = self.driver.compute(np.asarray(density_matrix), sources,
                                     initial_guess)
        assert_msg_critical(
            result.induced.converged,
            'fika embedding: induced dipoles did not converge in ' +
            f'{result.induced.iterations} iterations (residual ' +
            f'{result.induced.residual:.2e})')
        self.timing += time.time() - t0
        return result

    def _has_default_switching(self):
        """
        Checks whether the switching function is the default for the damping:
        default_fika_switching without damping, none with damping.

        :return:
            True if the switching function is the default.
        """

        if self.damping is not None:
            return self.switching is None

        if self.switching is None:
            return False

        r_on, r_off, pairs = fika_switching_radii({})
        current = {
            tuple(sorted(elements)): radii
            for elements, radii in self.switching.pairs.items()
        }
        return bool(
            np.isclose(self.switching.r_on, r_on) and
            np.isclose(self.switching.r_off, r_off) and
            set(current) == set(pairs) and
            all(np.allclose(current[key], pairs[key]) for key in pairs))

    def get_info(self):
        """
        Gets lines describing the embedding (for the output header). Damping
        and switching are listed only where they differ from the defaults.
        """

        system = self.classical_system
        lines = ['Polarizable embedding: fika']
        if 'pdb_file' in self.options['inputs']:
            inputs = self.options['inputs']
            lines.append(f"- pdb_file        : {inputs['pdb_file']}")
            lines.append(f"- solvent         : {inputs['solvent']}")
            for key in ('radius', 'shells'):
                if key in inputs:
                    lines.append(f'- {key:<15s} : {inputs[key]} ' +
                                 inputs.get('unit', 'angstrom'))
        elif 'potfile' in self.options['inputs']:
            inputs = self.options['inputs']
            source = potfile_source_description(inputs['potfile'])
            lines.append(f"- potfile         : {source}")
        lines.append('- residues        : ' +
                     f'{system.number_of_residues(True)} polarizable, ' +
                     f'{system.number_of_residues(False)} nonpolarizable')
        # Damping and switching are listed only where they differ from the
        # defaults: no damping, and default_fika_switching without damping
        # (none with damping, as the two are mutually exclusive).
        if self.damping is not None:
            lines.append('- damping         : ' +
                         f'Thole (a = {self.damping.a}), non-default')
        if not self._has_default_switching():
            lines.append('- switching       : ' + (
                'none' if self.switching is None else
                f'S(r), r_on = {self.switching.r_on:.4f}, '
                f'r_off = {self.switching.r_off:.4f} bohr') + ', non-default')
            if self.switching is not None:
                for (za, zb), (r_on, r_off) in sorted(
                        self.switching.pairs.items()):
                    label = (chemical_element_label(za) + '-' +
                             chemical_element_label(zb))
                    lines.append(f'  {label:<15s} : r_on = {r_on:.4f}, ' +
                                 f'r_off = {r_off:.4f} bohr')
        induced = self.driver_options.induced
        lines.append(f'- tolerance       : {induced.tolerance:.1e} ' +
                     f'(field accuracy {induced.field_accuracy:.1e}, ' +
                     f'Fock threshold {self.driver_options.fock_threshold:.1e})')
        return lines

    def get_warnings(self):
        """
        Gets warnings about the embedding settings (for the output header):
        without the switching function, close sites of different residues
        (for example bonded across a peptide bond) can be overpolarized.

        :return:
            The list of warning texts (empty with the switching function).
        """

        if self.switching is not None:
            return []

        return [
            'fika embedding: no switching function. Close polarizable sites '
            'of different residues (for example bonded across a peptide '
            'bond) can be overpolarized.'
        ]


class FikaEmbeddingSCF(FikaEmbedding):
    """
    The fika embedding of the SCF density: energy and Fock contribution, the
    induced dipoles of each iteration starting from those of the previous
    one.
    """

    def __init__(self, molecule, ao_basis, options, comm=None, conv_thresh=1.0e-6):

        super().__init__(molecule, ao_basis, options, comm, conv_thresh)
        self.iterations = []

    def compute_pe_contributions(self, density_matrix):
        """
        Computes the embedding energy and Fock contribution of the total
        density (master rank).

        :param density_matrix:
            The total (alpha + beta) AO density matrix.

        :return:
            The embedding energy and Fock contribution (0 and None on other
            ranks).
        """

        if self.rank != mpi_master():
            return 0.0, None

        guess = None if self.result is None else self.result.induced.dipoles
        self.result = self._compute(density_matrix, FikaQmmmSources.all, guess)
        self.iterations.append(self.result.induced.iterations)
        return self.result.energy(), self.result.fock()

    def get_induced_dipoles(self):
        """
        Gets the induced dipoles of the last evaluation (master rank), in the
        order of fika_polarizable_sites.
        """

        return None if self.result is None else self.result.induced.dipoles

    def get_pe_summary(self):
        """
        Gets lines summarizing the embedding energy (master rank).
        """

        if self.result is None:
            return []
        r = self.result
        return [
            'Polarizable Embedding (fika) Energy Contributions',
            '------------------------------------',
            'Electrostatic Contribution         :' +
            f'{r.electron_permanent_energy + r.nuclear_permanent_energy:20.10f} a.u.',
            'Induced Contribution               :' +
            f'{r.polarization_energy:20.10f} a.u.',
            '------------------------------------',
            f'Induced dipoles: {len(r.induced.dipoles)} sites, ' +
            f'{sum(self.iterations)} CG iterations in {len(self.iterations)} ' +
            f'evaluations, {self.timing:.2f} sec.',
        ]


class FikaEmbeddingLRS(FikaEmbedding):
    """
    The fika embedding in linear response: the Fock contribution of the
    dipoles induced by the electron field of a perturbed density alone. With
    subcommunicators each subcommunicator's master embeds its own densities,
    so the classical system is built on every rank.
    """

    def compute_pe_contributions(self, density_matrix, comm=None):
        """
        Computes the Fock contribution of a perturbed density on the master
        rank of `comm`, e.g. of the subcommunicator building its Fock matrix.

        :param density_matrix:
            The perturbed total AO density matrix (any symmetry; its
            symmetric part acts).
        :param comm:
            The communicator; None for the communicator of the embedding.

        :return:
            The Fock contribution (None on other ranks).
        """

        rank = self.rank if comm is None else comm.Get_rank()
        if rank != mpi_master():
            return None

        return self._compute(density_matrix,
                             FikaQmmmSources.electrons_only).induced_fock
