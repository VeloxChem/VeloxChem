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

from copy import deepcopy
from os import environ
from pathlib import Path

from .errorhandler import assert_msg_critical
from .inputparser import InputParser, parse_bool
from .outputstream import OutputStream
from .veloxchemlib import AtomBasis
from .veloxchemlib import BasisFunction
from .veloxchemlib import MolecularBasis
from .veloxchemlib import BaseCorePotential
from .veloxchemlib import AtomCorePotential
from .veloxchemlib import tensor_order
from .veloxchemlib import chemical_element_name
from .veloxchemlib import chemical_element_identifier
from .environment import get_basis_path


def _known_aliases_for_basis_sets():
    """
    Maps from common basis name to basis filename.

    :return:
        A dictionary that maps from common basis name to basis filename.
    """

    return {
        '6-31G*': '6-31G_D_',
        '6-31G**': '6-31G_D,P_',
        '6-31+G*': '6-31+G_D_',
        '6-31+G**': '6-31+G_D,P_',
        '6-31++G*': '6-31++G_D_',
        '6-31++G**': '6-31++G_D,P_',
        '6-311G*': '6-311G_D_',
        '6-311G**': '6-311G_D,P_',
        '6-311+G*': '6-311+G_D_',
        '6-311+G**': '6-311+G_D,P_',
        '6-311++G*': '6-311++G_D_',
        '6-311++G**': '6-311++G_D,P_',
        '6-31G(2DF,P)': '6-31G_2DF,P_',
        '6-31G(3DF,3PD)': '6-31G_3DF,3PD_',
        '6-311G(2DF,2PD)': '6-311G_2DF,2PD_',
        '6-311+G(2D,P)': '6-311+G_2D,P_',
        '6-311++G(2D,2P)': '6-311++G_2D,2P_',
        '6-311++G(3DF,3PD)': '6-311++G_3DF,3PD_',
        'DEF2-SV(P)': 'DEF2-SV_P_',
    }


def _known_basis_set_categories():
    """
    Maps from basis set file name to the category of the orbital basis set.

    :return:
        A dictionary that maps from basis set file name to a tuple of the zeta
        level of the valence functions (1 for a minimal basis set) and whether
        the basis set has diffuse functions. Auxiliary (fitting) basis sets,
        the effective core potentials and the basis sets of the starting guess
        are not in it.
    """

    # NOTE: the zeta level is that of the valence split: 6-311G is counted as
    # triple-zeta, pcseg-0 (without polarization functions) and the 6-31G sets
    # with added polarization functions as double-zeta. pcX-n is counted as
    # pcseg-n. Sadlej-pVTZ is counted as having diffuse functions.
    groups = [
        (1, False, [
            'STO-3G', 'STO-3G-OLD', 'STO-6G', 'ANO-L-MB', 'ANO-RCC-MB',
            'ANO-S-MB'
        ]),
        (2, False, [
            '6-31G', '6-31G_D_', '6-31G_D,P_', '6-31G_2DF,P_',
            '6-31G_3DF,3PD_', 'CC-PVDZ', 'CC-PCVDZ', 'DEF2-SVP', 'DEF2-SV_P_',
            'PCSEG-0', 'PCSEG-1', 'PCX-1', 'ANO-L-VDZP', 'ANO-S-VDZP'
        ]),
        (2, True, [
            '6-31+G', '6-31++G', '6-31+G_D_', '6-31++G_D_', '6-31+G_D,P_',
            '6-31++G_D,P_', 'AUG-CC-PVDZ', 'AUG-CC-PCVDZ', 'DAUG-CC-PVDZ',
            'DAUG-CC-PCVDZ', 'TAUG-CC-PVDZ', 'TAUG-CC-PCVDZ', 'DEF2-SVPD',
            'AUG-PCSEG-0', 'AUG-PCSEG-1', 'AUG-PCX-1'
        ]),
        (3, False, [
            '6-311G', '6-311G_D_', '6-311G_D,P_', '6-311G_2DF,2PD_', 'CC-PVTZ',
            'CC-PCVTZ', 'DEF2-TZVP', 'DEF2-TZVPP', 'PCSEG-2', 'PCX-2',
            'ANO-L-VTZP'
        ]),
        (3, True, [
            '6-311+G', '6-311++G', '6-311+G_D_', '6-311++G_D_',
            '6-311+G_D,P_', '6-311++G_D,P_', '6-311+G_2D,P_',
            '6-311++G_2D,2P_', '6-311++G_3DF,3PD_', 'AUG-CC-PVTZ',
            'AUG-CC-PCVTZ', 'DAUG-CC-PVTZ', 'DAUG-CC-PCVTZ', 'TAUG-CC-PVTZ',
            'TAUG-CC-PCVTZ', 'DEF2-TZVPD', 'DEF2-TZVPPD', 'AUG-PCSEG-2',
            'AUG-PCX-2', 'SADLEJ-PVTZ'
        ]),
        (4, False, [
            'CC-PVQZ', 'CC-PCVQZ', 'DEF2-QZVP', 'DEF2-QZVPP', 'PCSEG-3',
            'PCX-3', 'ANO-L-VQZP'
        ]),
        (4, True, [
            'AUG-CC-PVQZ', 'AUG-CC-PCVQZ', 'DAUG-CC-PVQZ', 'DAUG-CC-PCVQZ',
            'TAUG-CC-PVQZ', 'TAUG-CC-PCVQZ', 'DEF2-QZVPD', 'DEF2-QZVPPD',
            'AUG-PCSEG-3', 'AUG-PCX-3'
        ]),
        (5, False, ['CC-PV5Z', 'CC-PCV5Z', 'PCSEG-4', 'PCX-4']),
        (5, True, [
            'AUG-CC-PV5Z', 'AUG-CC-PCV5Z', 'DAUG-CC-PV5Z', 'DAUG-CC-PCV5Z',
            'TAUG-CC-PV5Z', 'TAUG-CC-PCV5Z', 'AUG-PCSEG-4', 'AUG-PCX-4'
        ]),
        (6, False, ['CC-PV6Z', 'CC-PV6Z-NO-OPT-GC']),
        (6, True, ['AUG-CC-PV6Z', 'DAUG-CC-PV6Z', 'TAUG-CC-PV6Z']),
    ]

    return {
        fname: (zeta, diffuse) for zeta, diffuse, fnames in groups
        for fname in fnames
    }


def get_basis_set_category(name):
    """
    Gets the category of an orbital basis set.

    :param name:
        The name of the basis set, a common name or a file name, in any case.

    :return:
        A tuple of the zeta level of the valence functions (1 for a minimal
        basis set) and whether the basis set has diffuse functions, or None for
        a basis set not in _known_basis_set_categories.
    """

    return _known_basis_set_categories().get(_basis_name_to_file(name.upper()))


def _basis_name_to_file(name):
    """
    Determines basis set file name from common name.

    :param name:
        Common name of the basis set.

    :return:
        The file name of the basis set.
    """

    known_aliases = _known_aliases_for_basis_sets()

    if name in known_aliases:
        return known_aliases[name]
    else:
        return name


def _basis_file_to_name(fname):
    """
    Determines basis set common name from file name.

    :param fname:
        Name of the basis set file.

    :return:
        The common name of the basis set.
    """

    common_names = []

    for key, val in _known_aliases_for_basis_sets().items():
        if str(fname) == val and key not in common_names:
            common_names.append(key)

    if common_names:
        return sorted(common_names)[0]
    else:
        return str(fname)


def _read_atom_basis(basis_data, elem_id, basis_name):
    """
    Reads basis set data for single atom.

    :param basis_data:
        List with atomic basis data.
    :param elem_id:
        The chemical element identifier.
    :param basis_name:
        Name of the basis set.

    :return:
        The atom basis set.
    """

    atom_basis = AtomBasis()

    basis_data_copy = list(basis_data)

    while basis_data_copy:
        shell_title = basis_data_copy.pop(0).split()
        assert_msg_critical(
            len(shell_title) == 2 or len(shell_title) == 3,
            'Basis set parser: {}'.format(' '.join(shell_title)))

        if len(shell_title) == 3:
            ncgto = int(shell_title[2])
            err_gc = 'MolecularBasis.read: '
            err_gc += 'General contraction format is currently not supported'
            assert_msg_critical(ncgto == 1, err_gc)

        angl = tensor_order(shell_title[0])
        npgto = int(shell_title[1])

        expons = [0.0] * npgto
        coeffs = [0.0] * npgto

        for i in range(npgto):
            prims = basis_data_copy.pop(0).split()
            assert_msg_critical(
                len(prims) == 2, 'Basis set parser: {}'.format(' '.join(prims)))

            expons[i] = float(prims[0])
            coeffs[i] = float(prims[1])

        bf = BasisFunction(expons, coeffs, angl)
        bf.normalize()

        atom_basis.add(bf)

    atom_basis.set_identifier(elem_id)
    atom_basis.set_name(basis_name.upper())

    return atom_basis


def _read_atom_ecp(ecp_data, elem_id, basis_name):
    """
    Reads ECP data for single atom.

    :param ecp_data:
        List with atomic ECP data.
    :param elem_id:
        The chemical element identifier.
    :param basis_name:
        Name of the basis set.

    :return:
        The atom ECP.
    """

    ecp_data_copy = list(ecp_data)

    ecp_num_elec = ecp_data_copy.pop(0).split()
    assert_msg_critical(ecp_num_elec[0] == 'NELEC',
                        'MolecularBasis.read: Incorrect ECP format')
    ecp_num_elec = int(ecp_num_elec[1])

    l_pot = None
    p_pot = []
    p_angl = []

    while ecp_data_copy:
        shell_title = ecp_data_copy.pop(0).split()
        assert_msg_critical(
            len(shell_title) == 3,
            'ECP parser: {}'.format(' '.join(shell_title)))

        ecp_type = shell_title[0]
        assert_msg_critical(ecp_type in ['UL', 'UP'],
                            'MolecularBasis.read: Incorrect ECP type')

        angl = tensor_order(shell_title[1])
        npgto = int(shell_title[2])

        radial_orders = [0] * npgto
        expons = [0.0] * npgto
        coeffs = [0.0] * npgto

        for i in range(npgto):
            prims = ecp_data_copy.pop(0).split()
            assert_msg_critical(
                len(prims) == 3, 'ECP parser: {}'.format(' '.join(prims)))

            radial_orders[i] = int(prims[0])
            expons[i] = float(prims[1])
            coeffs[i] = float(prims[2])

        if ecp_type == 'UL':
            l_pot = BaseCorePotential(expons, coeffs, radial_orders)
        elif ecp_type == 'UP':
            p_pot.append(BaseCorePotential(expons, coeffs, radial_orders))
            p_angl.append(angl)

    assert_msg_critical(
        (l_pot is not None and len(p_pot) > 0 and len(p_pot) == len(p_angl)),
        'MolecularBasis.read: Inconsistency in atom ECP')

    atom_ecp = AtomCorePotential(l_pot, p_pot, p_angl, ecp_num_elec)

    return atom_ecp


def _read_basis_file(basis_name, basis_path, ostream):
    """
    Reads basis set from given file.

    :param basis_name:
        Name of the basis set.
    :param basis_path:
        Path to the basis set.
    :param ostream:
        The output stream.

    :return:
        The dictionary with basis set.
    """

    # de-alias basis set name to basis set file
    fname = _basis_name_to_file(basis_name.upper())

    # searching order:
    # 1. given basis_path
    # 2. current directory
    # 3. VLXBASISPATH
    # 4. built-in basis path

    basis_file = Path(basis_path, fname)

    if not basis_file.is_file() and basis_path != '.':
        basis_file = Path('.', fname)

    if not basis_file.is_file() and 'VLXBASISPATH' in environ:
        basis_file = Path(environ['VLXBASISPATH'], fname)

    if not basis_file.is_file():
        basis_file = get_basis_path() / fname

    assert_msg_critical(
        basis_file.is_file(),
        f'MolecularBasis: Could not find basis set file {fname}')

    basis_info = 'Reading basis set from file: ' + str(basis_file)
    ostream.print_info(basis_info)
    ostream.print_blank()

    basis_dict = InputParser(str(basis_file)).input_dict

    assert_msg_critical(fname.upper() == basis_dict['basis_set_name'].upper(),
                        '_read_basis_file: Inconsistent basis set name')

    return basis_dict


def _gen_basis_key(elem_name, basis_dict):
    """
    Generates basis set key for given chemical element.

    :param elem_name:
        The chemical element name.
    :param basis_dict:
        The basis set dictionary.

    :return:
        The basis set key.
    """

    basis_key = 'atombasis_{}'.format(elem_name.lower())

    assert_msg_critical(
        (basis_key == 'atombasis_bq') or (basis_key in basis_dict),
        'MolecularBasis.read: Unsupported chemical element ' +
        f'{elem_name} in ' + basis_dict['basis_set_name'].upper())

    return basis_key


def _get_atom_bas_label(basis_name,
                        atom_basis_labels,
                        idx,
                        auxiliary_basis=False):
    """
    Gets atom basis label.

    :param basis_name:
        The name of the basis set.
    :param atom_basis_labels:
        The list of atom basis labels.
    :param idx:
        The index of the atom.
    :param auxiliary_basis:
        Whether the basis set is an auxiliary (fitting) basis set, which the
        basis set labels of the atoms do not apply to.
    :return:
        The atom basis label.
    """

    # NOTE: the basis set label given to an atom in the molecule names its
    # orbital basis set. It does not apply to the basis set of the starting
    # guess, nor to an auxiliary basis set, which would otherwise take that
    # orbital basis set as its fitting functions.
    if auxiliary_basis or basis_name.upper() in [
            'AO-START-GUESS', 'AO-START-GUESS-FOR-ECP'
    ]:
        atom_bas_label = basis_name.upper()
    else:
        atom_bas_label = atom_basis_labels[idx].upper()
        if atom_bas_label == '':
            atom_bas_label = basis_name.upper()

    return atom_bas_label


def _parse_use_ecp(use_ecp):
    """
    Parses the use_ecp option of MolecularBasis.read.

    :param use_ecp:
        'auto', or a boolean given as True/False or as a string that
        parse_bool accepts ('yes', 'no', 'true', 'false', 'y', 'n').

    :return:
        'auto', True or False.
    """

    if isinstance(use_ecp, str) and use_ecp.strip().lower() == 'auto':
        return 'auto'

    return parse_bool(use_ecp.strip() if isinstance(use_ecp, str) else use_ecp)


def _atom_uses_def2_ecp(atom_bas_label, use_ecp):
    """
    Determines whether an atom of an element from Rb on is given DEF2-ECP.

    :param atom_bas_label:
        The basis set label of the atom, in upper case.
    :param use_ecp:
        'auto', True or False, as returned by _parse_use_ecp.

    :return:
        Whether the atom is given DEF2-ECP.
    """

    # A def2 basis set for elements from Rb on was made for DEF2-ECP and
    # describes only the electrons outside its core. An ANO basis set is
    # all-electron.
    if atom_bas_label.startswith('DEF2-'):
        return True
    if atom_bas_label.startswith('ANO-'):
        return False
    return (use_ecp is True)


@staticmethod
def _MolecularBasis_read(molecule,
                         basis_name,
                         basis_path='.',
                         ostream=None,
                         verbose=False,
                         auxiliary_basis=False,
                         use_ecp='auto'):
    """
    Reads AO basis set from file for given molecule.

    :param molecule:
        The molecule.
    :param basis_name:
        Name of the basis set.
    :param basis_path:
        Path to the basis set.
    :param ostream:
        The output stream.
    :param verbose:
        Whether to print to standard output when no output stream is given.
    :param auxiliary_basis:
        Whether the basis set is an auxiliary (fitting) basis set, such as the
        one of the resolution of the identity. Every atom is then given the
        named basis set, and the basis set labels of the atoms in the molecule,
        which name their orbital basis sets, are not applied.
    :param use_ecp:
        Whether atoms from Rb on are given DEF2-ECP. 'auto' gives it to the
        atoms with a def2 basis set. True (or 'yes') also gives it to the
        atoms with other basis sets, except ANO basis sets. False (or 'no')
        gives it to no other atoms. Atoms with a def2 basis set always get
        DEF2-ECP and atoms with an ANO basis set never do; a warning is
        printed when this overrides True or False. An auxiliary basis set
        never gets DEF2-ECP.

    When no output stream is given and verbose is False, only these warnings
    are printed, to standard output; an output stream created with
    OutputStream(None) prints nothing.

    :return:
        The molecular basis set.
    """

    # A use_ecp that the basis set overrides is reported even without an
    # output stream, since the basis set then differs from the one asked for.
    print_warnings = (ostream is None and not verbose)

    if ostream is None:
        if verbose:
            ostream = OutputStream()
        else:
            ostream = OutputStream(None)

    use_ecp = _parse_use_ecp(use_ecp)

    basis_dict = {}

    atom_basis_labels = []
    atom_basis_elements = []

    for bas_label, bas_elem in molecule.get_atom_basis_labels():
        atom_basis_labels.append(bas_label)
        atom_basis_elements.append(bas_elem)

    # DEF2-ECP has entries from Rb (Z = 37) on. An auxiliary (fitting) basis
    # set is not given the ECP, which belongs to the orbital basis set it is
    # used with. Dummy and ghost atoms have identifier 0 and get no ECP.
    ecp_elem_id_mininum = 37
    def2_ecp_per_atom = []
    overridden_labels = []
    for idx, elem_id in enumerate(molecule.get_identifiers()):
        if auxiliary_basis or elem_id < ecp_elem_id_mininum:
            def2_ecp_per_atom.append(False)
            continue
        atom_bas_label = _get_atom_bas_label(basis_name, atom_basis_labels, idx,
                                             auxiliary_basis)
        gets_def2_ecp = _atom_uses_def2_ecp(atom_bas_label, use_ecp)
        def2_ecp_per_atom.append(gets_def2_ecp)
        # use_ecp is 'auto', True or False (from _parse_use_ecp); a True or
        # False that the basis set overrides is reported below
        if (use_ecp != 'auto' and gets_def2_ecp != use_ecp and
                atom_bas_label not in overridden_labels):
            overridden_labels.append(atom_bas_label)
    need_def2_ecp = any(def2_ecp_per_atom)

    for label in overridden_labels:
        if use_ecp:
            warn_msg = (
                f'use_ecp: yes does not apply to {label}; DEF2-ECP is not used')
        else:
            warn_msg = f'use_ecp: no does not apply to {label}; DEF2-ECP is used'
        if print_warnings:
            print(f'* Warning * MolecularBasis.read: {warn_msg}')
        else:
            ostream.print_warning(warn_msg)
    if overridden_labels:
        ostream.print_blank()

    # read atom basis sets defined in molecule
    for atom_bas_label in set(atom_basis_labels):
        if atom_bas_label != '' and not auxiliary_basis:
            basis_dict[atom_bas_label.upper()] = _read_basis_file(
                atom_bas_label, basis_path, ostream)

    # read default basis set
    if basis_name.upper() not in basis_dict:
        basis_dict[basis_name.upper()] = _read_basis_file(
            basis_name, basis_path, ostream)

    # read ECP
    if need_def2_ecp:
        basis_dict['DEF2-ECP'] = _read_basis_file('DEF2-ECP', basis_path,
                                                  ostream)

    mol_basis = MolecularBasis()

    for idx, elem_id in enumerate(molecule.get_identifiers()):
        atom_bas_label = _get_atom_bas_label(basis_name, atom_basis_labels, idx,
                                             auxiliary_basis)

        basis_key = _gen_basis_key(atom_basis_elements[idx],
                                   basis_dict[atom_bas_label])

        if basis_key == 'atombasis_bq':
            # dummy atom
            atom_basis = AtomBasis()
            atom_basis.set_identifier(0)
            atom_basis.set_name('')
        else:
            if elem_id == 0:
                basis_elem_id = chemical_element_identifier(
                    atom_basis_elements[idx])
            else:
                basis_elem_id = elem_id

            atom_basis = _read_atom_basis(basis_dict[atom_bas_label][basis_key],
                                          basis_elem_id, atom_bas_label)

        if def2_ecp_per_atom[idx]:
            elem_name = atom_basis_elements[idx]
            ecp_key = 'atomecp_{}'.format(elem_name.lower())
            assert_msg_critical(
                ecp_key in basis_dict['DEF2-ECP'],
                f'MolecularBasis.read: DEF2-ECP has no ECP for {elem_name}')
            atom_ecp = _read_atom_ecp(basis_dict['DEF2-ECP'][ecp_key], elem_id,
                                      'DEF2-ECP')
            atom_basis.set_ecp_potential(atom_ecp)

        mol_basis.add(atom_basis)

    ostream.print_block(mol_basis.info_str('Atomic Basis'))
    ostream.flush()

    return mol_basis


@staticmethod
def _MolecularBasis_read_dict(molecule,
                              basis_name,
                              basis_dict,
                              basis_path='.',
                              ostream=None,
                              use_ecp='auto'):
    """
    Reads AO basis set from file for given molecule, with the basis sets of
    selected atoms given in a dictionary.

    :param molecule:
        The molecule.
    :param basis_name:
        Name of the basis set.
    :param basis_dict:
        Dictionary that maps from the index of an atom, counted from 1 and
        given as a string, to the name of its basis set. It takes precedence
        over the basis set label of the atom in the molecule.
    :param basis_path:
        Path to the basis set.
    :param ostream:
        The output stream, or None as in MolecularBasis.read.
    :param use_ecp:
        Whether atoms from Rb on are given DEF2-ECP, as in MolecularBasis.read.

    :return:
        The molecular basis set.
    """

    # MolecularBasis.read takes the basis set labels of the atoms from the
    # molecule; a copy of the molecule is given the basis sets in basis_dict
    # as labels.
    labelled_molecule = deepcopy(molecule)
    for idxstr, bas_label in basis_dict.items():
        labelled_molecule.set_atom_basis_label(int(idxstr) - 1, bas_label)

    return MolecularBasis.read(labelled_molecule,
                               basis_name,
                               basis_path=basis_path,
                               ostream=ostream,
                               use_ecp=use_ecp)


@staticmethod
def _MolecularBasis_get_avail_basis(element_label=None):
    """
    Gets the names of available orbital basis sets for an element.

    The basis sets of the starting guess (file names starting with
    AO-START-GUESS), the auxiliary (fitting) basis sets (file names ending with
    -JFIT, -JKFIT or -RIFIT) and the effective core potentials (file names
    ending with -ECP) are not listed.

    :param element_label:
        The label of the chemical element.

    :return:
        The sorted list of basis sets.
    """

    avail_basis = set()

    basis_path = get_basis_path()
    basis_files = sorted((x for x in basis_path.iterdir() if x.is_file()))

    for x in basis_files:
        if (x.name.upper().startswith('AO-START-GUESS') or
                x.name.upper().endswith(('-JFIT', '-JKFIT', '-RIFIT', '-ECP'))):
            continue
        name = _basis_file_to_name(x.name)
        basis = InputParser(str(x)).input_dict
        # check that the given element appears as key
        # and that its value is a non-empty list
        if element_label is not None:
            elem = f'atombasis_{element_label.lower()}'
            if elem in basis.keys():
                if basis[elem]:
                    avail_basis.add(name)
        else:
            avail_basis.add(name)

    return sorted(list(avail_basis))


def _MolecularBasis_get_string(self, title):
    """
    Returns string representation of molecular basis.

    :param title:
        The title of molecular basis.

    :return:
        A string with representation of molecular basis.
    """

    mlabel = self.get_main_basis_label()

    has_ecp = False
    for abasis in self.basis_sets():
        if abasis.has_ecp():
            has_ecp = True
            break

    label = 'Molecular Basis (' + title + ')'
    bas_str = f'{label:^60s}\n'
    label = (len(label) + 2) * "="
    bas_str += f'{label:^60s}\n\n'
    label = "Basis: " + mlabel
    bas_str += f'{label:<60s}\n\n'
    label = 'Contracted GTOs'
    bas_str += "  Atom " + f'{label:<26}'
    label = 'Primitive GTOs'
    bas_str += f'{label:<30}'
    if has_ecp:
        label = 'Core Electrons'
        bas_str += f'{label:<16}'
    bas_str += '\n\n'

    for abasis in self.basis_sets():
        if abasis.get_name() == mlabel:
            id_elem = abasis.get_identifier()
            bas_str += f'  {chemical_element_name(id_elem):<6s}'
            bas_str += f'{abasis.contraction_str():<26s}'
            bas_str += f'{abasis.primitives_str():<30s}'
            if abasis.has_ecp():
                atom_ecp = abasis.get_ecp_potential()
                n_core_elec = atom_ecp.number_of_core_electrons()
                bas_str += f'{str(n_core_elec):<16s}'
            elif has_ecp:
                bas_str += f'{"":<16s}'
            bas_str += '\n'
    bas_str += '\n'

    # The replacement atom bases are listed under one header per basis set
    # name, in the order the names first appear. MolecularBasis.read gives a
    # dummy atom (Bq) an atom basis with identifier 0, an empty name and no
    # functions; it is not listed. A ghost atom (Bq_O) gets the atom basis of
    # its element, with the identifier of the element and the name of the
    # basis set, and is listed with it.
    replacement_names = []
    for abasis in self.basis_sets():
        is_dummy = (abasis.get_identifier() == 0 and abasis.get_name() == '')
        if (not is_dummy and abasis.get_name() != mlabel and
                abasis.get_name() not in replacement_names):
            replacement_names.append(abasis.get_name())

    for rname in replacement_names:
        label = "Replacement Basis: " + rname
        bas_str += f'{label:<60s}\n\n'
        label = 'Contracted GTOs'
        bas_str += "  Atom " + f'{label:<26}'
        label = 'Primitive GTOs'
        bas_str += f'{label:<30}'
        if has_ecp:
            label = 'Core Electrons'
            bas_str += f'{label:<16}'
        bas_str += '\n\n'
        for abasis in self.basis_sets():
            if abasis.get_name() != rname:
                continue
            id_elem = abasis.get_identifier()
            bas_str += f'  {chemical_element_name(id_elem):<6s}'
            bas_str += f'{abasis.contraction_str():<26s}'
            bas_str += f'{abasis.primitives_str():<30s}'
            if abasis.has_ecp():
                atom_ecp = abasis.get_ecp_potential()
                n_core_elec = atom_ecp.number_of_core_electrons()
                bas_str += f'{str(n_core_elec):<16s}'
            elif has_ecp:
                bas_str += f'{"":<16s}'
            bas_str += '\n'
        bas_str += '\n'

    label = 'Contracted Basis Functions : '
    label += f'{self.get_dimensions_of_basis()}'
    bas_str += f'{label:<60s}\n'
    label = 'Primitive Basis Functions  : '
    label += f'{self.get_dimensions_of_primitive_basis()}'
    bas_str += f'{label:<60s}\n\n'

    return bas_str


def _MolecularBasis_has_ecp(self):
    """
    Returns whether the molecular basis object contains ECP.

    :return:
        True if the molecular basis object contains ECP, False otherwise.
    """

    for atom_basis in self.basis_sets():
        if atom_basis.has_ecp():
            return True
    return False


def _MolecularBasis_get_number_of_ecp_core_electrons(self):
    """
    Computes number of ECP core electrons of the atoms.

    :return:
        A list of number of ECP core electrons for the atoms.
    """

    core_electrons = []
    basis_sets = self.basis_sets()
    for basis_index in self.basis_sets_indices():
        atom_basis = basis_sets[basis_index]
        if atom_basis.has_ecp():
            atom_ecp = atom_basis.get_ecp_potential()
            n_core_elec = atom_ecp.number_of_core_electrons()
            assert_msg_critical(
                n_core_elec >= 0,
                'MolecularBasis.get_number_of_ecp_core_electrons: ECP core electron count must be non-negative'
            )
            assert_msg_critical(
                n_core_elec % 2 == 0,
                'MolecularBasis.get_number_of_ecp_core_electrons: ECP core electron count must be even'
            )
            core_electrons.append(n_core_elec)
        else:
            core_electrons.append(0)

    return core_electrons


MolecularBasis.read = _MolecularBasis_read
MolecularBasis.read_dict = _MolecularBasis_read_dict
MolecularBasis.get_avail_basis = _MolecularBasis_get_avail_basis
MolecularBasis.get_string = _MolecularBasis_get_string
MolecularBasis.info_str = _MolecularBasis_get_string
MolecularBasis.has_ecp = _MolecularBasis_has_ecp
MolecularBasis.get_number_of_ecp_core_electrons = _MolecularBasis_get_number_of_ecp_core_electrons
