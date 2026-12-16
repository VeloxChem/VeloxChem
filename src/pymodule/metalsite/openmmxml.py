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

"""
Writing the fitted metal site out as an OpenMM force field XML.

create_enzyme_system puts the fitted terms onto one System, by index. That
system describes one topology and nothing else: it cannot be solvated,
extended or handed on, because everything downstream of it builds its own
system and throws the edits away. The same parameters written as a force
field XML can be loaded beside the protein force field and used to build
whatever system the caller wants.

What that costs is a restructured topology. A metal-ligand bond has to be
a real bond for OpenMM to write a bonded term across it, and once it is,
the coordinating residues no longer match the protein force field's own
templates. So the sidechains the active site was cut from -- from CB
outward, exactly where extract_active_site truncates -- are moved into one
residue of their own together with the metals, and that residue is what
this module writes a template for. The backbone stays where it is, which
is what keeps the chain intact, the residue numbering readable and a PDB
round trip lossless.

Two templates would then be ambiguous, since OpenMM matches a residue to a
template on the bond graph alone and the stubs left behind are all
isomorphic. The XML therefore carries an InitializationScript that
registers a template matcher keyed on chain and residue id, which is
consulted before the graph search: the file stays self-contained and no
caller has to pass a residueTemplates mapping. Those ids are what ties
the file to a topology, so a PDB of it has to be written with
keepIds=True -- PDBFile numbers the residues from one otherwise, and the
file can then no longer load the topology it was written for.

The fitted metal terms are added by a Script rather than written as
<Bond> and <Angle> entries, and that is forced by how amber14 is keyed.
Telling two metal-ligand bonds of the same kind apart needs an atom type
per coordinating atom -- five of the metal-oxygen bonds of a two-zinc site
share one pair of atom classes while their fitted equilibria span 0.196 to
0.279 nm -- but every bonded term in amber14 names its atoms by type
rather than by class, so an atom given a type of its own inherits none of
the protein force field's covalent terms and all of them would have to be
written out again. Leaving every atom on the type the protein force field
gave it keeps those terms exactly as they were, and the metal terms are
put on by name instead. The script runs on every createSystem, so a
solvated or rebuilt system gets them too.

The atoms of a small molecule have no type in the protein force field, so
the file defines one for each, and the script adds the terms inside the
molecule as well.

A structure can hold several equivalent sites. Each becomes a residue of its
own with the same atom names, and all of them get the same terms.
"""

from io import StringIO
import xml.etree.ElementTree as ET
import string
import sys

import numpy as np

from ..errorhandler import assert_msg_critical
from . import util

try:
    import openmm.app as mmapp
    from openmm.app.internal import compiled
except ImportError:
    pass

# The residue the metals and the coordinating sidechains are moved into.
SITE_RESIDUE_NAME = 'MSI'
# Not a standard PDB residue name, which is what makes PDBFile write a
# CONECT record for every bond the residue takes part in and read it back:
# a metal-to-protein bond is only read back when the protein atom sits in a
# residue the reader does not think it already knows the bonding of.
SITE_RESIDUE_ID = '1'

# What a run writes beside the system.
SITE_XML_FILE = 'metal_site.xml'
SITE_TOPOLOGY_FILE = 'metal_site.pdb'

# One letter per source residue, appended to the atom name it came in with
# so that the merged residue holds no two atoms of the same name. Kept to a
# single character because a PDB atom name is four columns wide.
SLOT_LETTERS = string.ascii_uppercase


# ----------------------------------------------------------------------
# restructuring
# ----------------------------------------------------------------------


def restructure_topology(topology, positions, active_site, forcefield):
    """
    Moves the active site into a residue of its own and bonds the metals.

    The atoms the active site was cut from -- everything it holds except
    the capping hydrogens, which stand for alpha carbons that stay behind
    -- are taken out of their residues and put into one new residue at the
    end of a chain of its own. The backbone of every coordinating residue
    stays exactly where it was, so the chain keeps its residue list intact
    and nothing downstream of this sees a gap where a residue used to be.

    The metal-ligand bonds are added as real topology bonds, which is what
    makes OpenMM write bonded terms across them -- and, with them, the
    1-2 and 1-3 exclusions and the 1-4 scaling a bonded metal model should
    have and the injected system never had.

    :param topology:
        The protonated OpenMM topology the active site was extracted from.
    :param positions:
        Its positions as an (N, 3) array in Angstrom.
    :param active_site:
        The active site, for the map back to the topology.
    :param forcefield:
        The force field generator, for the metal bonds to add.

    :return:
        A dictionary holding the new topology and positions, the map from
        old atom index to new and back, the new residue of every site
        ('sites') and where each active site atom ended up in it, under what
        name, and the new residues the sidechains were taken out of, keyed by
        the index they had in the old topology. 'site_residue' and
        'site_atom_index' are those of the first site.
    """

    assert_msg_critical('openmm.app' in sys.modules,
                        'restructure_topology: openmm is required')

    sites = util.equivalent_sites(active_site)
    atom_map = active_site['atom_map']
    caps = set(active_site['cap_indices'])
    site_indices = [index for index in sorted(atom_map) if index not in caps]
    moved = {
        site['atom_map'][index] for site in sites for index in site_indices
    }

    assert_msg_critical(
        len(moved) == len(site_indices) * len(sites), 'restructure_topology: '
        'two active site atoms map to one topology atom')

    atoms = list(topology.atoms())

    assert_msg_critical(
        max(moved) < len(atoms), 'restructure_topology: the atom map does '
        'not index this topology. Extract the active site from the topology '
        'the system is built from; prepare_protein renumbers the atoms, so '
        'it must run first.')

    names = _site_atom_names(atoms, atom_map, site_indices)

    new_topology = mmapp.Topology()
    box_vectors = topology.getPeriodicBoxVectors()
    if box_vectors is not None:
        new_topology.setPeriodicBoxVectors(box_vectors)

    index_map = {}
    stub_residues = {}

    for chain in topology.chains():
        kept = []
        for residue in chain.residues():
            original = list(residue.atoms())
            remaining = [atom for atom in original if atom.index not in moved]
            if remaining:
                kept.append((residue, remaining, len(remaining) != len(original)))

        if not kept:
            continue

        new_chain = new_topology.addChain(chain.id)
        for residue, remaining, is_stub in kept:
            new_residue = new_topology.addResidue(residue.name, new_chain,
                                                  residue.id,
                                                  residue.insertionCode)
            if is_stub:
                stub_residues[residue.index] = new_residue
            for atom in remaining:
                index_map[atom.index] = new_topology.addAtom(
                    atom.name, atom.element, new_residue, atom.id).index

    used_chains = {chain.id for chain in topology.chains()}
    merged = []
    for site in sites:
        chain_id = _free_chain_id(used_chains)
        used_chains.add(chain_id)
        site_residue = new_topology.addResidue(
            SITE_RESIDUE_NAME, new_topology.addChain(chain_id),
            SITE_RESIDUE_ID)

        site_atom_index = {}
        for index in site_indices:
            atom = atoms[site['atom_map'][index]]
            new_atom = new_topology.addAtom(names[index], atom.element,
                                            site_residue)
            index_map[atom.index] = new_atom.index
            site_atom_index[index] = new_atom.index
        merged.append({
            'residue': site_residue,
            'atom_index': site_atom_index
        })

    new_atoms = list(new_topology.atoms())
    bonded = set()

    for first, second in topology.bonds():
        pair = (index_map[first.index], index_map[second.index])
        new_topology.addBond(new_atoms[pair[0]], new_atoms[pair[1]])
        bonded.add(frozenset(pair))

    metal_bonds, _, _ = metal_term_keys(forcefield, active_site)
    for site in merged:
        for key in metal_bonds:
            pair = (site['atom_index'][key[0]], site['atom_index'][key[1]])
            if frozenset(pair) not in bonded:
                new_topology.addBond(new_atoms[pair[0]], new_atoms[pair[1]])
                bonded.add(frozenset(pair))

    new_positions = np.zeros((new_topology.getNumAtoms(), 3))
    for old_index, new_index in index_map.items():
        new_positions[new_index] = positions[old_index]

    return {
        'topology': new_topology,
        'positions': new_positions,
        'atom_index_map': index_map,
        'sites': merged,
        'site_atom_index': merged[0]['atom_index'],
        'site_atom_name': names,
        'site_indices': site_indices,
        'atom_source': {new: old for old, new in index_map.items()},
        'site_residue': merged[0]['residue'],
        'stub_residues': stub_residues,
        'metal_bonds': metal_bonds,
    }


def _site_atom_names(atoms, atom_map, site_indices):
    """
    Names the atoms of the merged residue, uniquely and in four characters.

    An atom keeps the name it came in with, with one letter appended for
    the residue it came out of, so that a name still says what the atom was.
    Anything that would not fit a PDB atom name field, or that would repeat
    a name already taken, falls back to the element and a running number.

    :return:
        The name for each active site index.
    """

    slots = {}
    for index in site_indices:
        residue = atoms[atom_map[index]].residue
        if residue.index not in slots:
            assert_msg_critical(
                len(slots) < len(SLOT_LETTERS),
                '_site_atom_names: the active site holds more than '
                f'{len(SLOT_LETTERS)} residues')
            slots[residue.index] = SLOT_LETTERS[len(slots)]

    names = {}
    taken = set()
    for index in site_indices:
        atom = atoms[atom_map[index]]
        name = f'{atom.name}{slots[atom.residue.index]}'
        if len(name) > 4 or name in taken:
            symbol = atom.element.symbol if atom.element is not None else 'X'
            counter = 1
            name = f'{symbol}{counter}'
            while name in taken or len(name) > 4:
                counter += 1
                name = f'{symbol}{counter}'
        taken.add(name)
        names[index] = name

    return names


def _free_chain_id(used):
    """
    Returns a chain id that is not in use yet.

    :param used:
        The chain ids in use.
    """

    for candidate in SLOT_LETTERS + string.digits + string.ascii_lowercase:
        if candidate not in used:
            return candidate

    assert_msg_critical(
        False, '_free_chain_id: no single character is left to name the '
        'chain of the metal site with')


def metal_term_keys(forcefield, active_site):
    """
    Every metal term that reaches the restructured topology, by kind.

    :return:
        The tuple of the bond, angle and improper keys, with the terms
        naming a capping hydrogen already dropped.
    """

    caps = set(active_site['cap_indices'])
    bonds, angles = util.get_metal_keys(forcefield, active_site)
    impropers = util.get_metal_impropers(forcefield, active_site)

    return ([key for key in bonds if not caps & set(key)],
            [key for key in angles if not caps & set(key)],
            [key for key in impropers if not caps & set(key)])


def ligand_terms(forcefield, active_site):
    """
    The terms inside the small molecules of the site.

    The protein force field knows nothing about these molecules, so every
    one of their bonded terms is carried over, unlike those of a residue.

    :return:
        The tuple of the bonds, as (key, length, force constant), the angles,
        as (key, angle in radians, force constant), and the torsions, as
        (atoms, periodicity, phase in radians, barrier), impropers included.
        All in active site indices and OpenMM units.
    """

    bonds, angles, dihedrals, impropers = util.get_ligand_keys(
        forcefield, active_site)

    torsions = []
    for key in dihedrals:
        term = forcefield.dihedrals[key]
        if term['multiple']:
            torsions.extend(
                (key, abs(int(period)), float(np.radians(phase)),
                 float(barrier)) for period, phase, barrier in zip(
                     term['periodicity'], term['phase'], term['barrier']))
        else:
            torsions.append((key, abs(int(term['periodicity'])),
                             float(np.radians(term['phase'])),
                             float(term['barrier'])))
    for key in impropers:
        term = forcefield.impropers[key]
        # the central atom goes third; see create_enzyme_system
        torsions.append(((key[1], key[2], key[0], key[3]),
                         abs(int(term['periodicity'])),
                         float(np.radians(term['phase'])),
                         float(term['barrier'])))

    return ([(key, float(forcefield.bonds[key]['equilibrium']),
              float(forcefield.bonds[key]['force_constant'])) for key in bonds],
            [(key, float(np.radians(forcefield.angles[key]['equilibrium'])),
              float(forcefield.angles[key]['force_constant']))
             for key in angles], torsions)


def _ligand_atom_types(active_site):
    """
    Names an atom type for every atom of the small molecules of the site.

    :return:
        The type name by active site index.
    """

    return {
        index: f'{SITE_RESIDUE_NAME}-{ligand["residue"]}-{number}'
        for ligand in active_site.get('ligands', [])
        for number, index in enumerate(ligand['indices'], 1)
    }


def _ligand_template_charges(active_site, forcefield):
    """
    The charges the small molecules of the site start from.

    The fitted charges of a molecule in the cluster do not add up to its
    formal charge, since some of it has moved to the metal. The charge the
    region around the site has to keep is the formal one, so the templates
    carry that, as the ion templates do for the metals. The fitted charges
    replace these afterwards.

    :return:
        The charge by active site index.
    """

    charges = {}
    for ligand in active_site.get('ligands', []):
        indices = ligand['indices']
        fitted = [float(forcefield.atoms[index]['charge']) for index in indices]
        shift = (ligand['charge'] - sum(fitted)) / len(indices)
        charges.update(
            (index, charge + shift) for index, charge in zip(indices, fitted))

    return charges


def _add_ligand_types(root, active_site, forcefield):
    """
    Writes the atom types of the small molecules into a force field XML, with
    the Lennard-Jones parameters the generator gave the atoms.

    :param root:
        The ForceField element.
    """

    types = _ligand_atom_types(active_site)
    if not types:
        return

    elements = active_site['molecule'].get_labels()
    atom_types = ET.SubElement(root, 'AtomTypes')
    nonbonded = ET.SubElement(root,
                              'NonbondedForce',
                              coulomb14scale=repr(1.0 / 1.2),
                              lj14scale='0.5')
    # the charges are on the residue templates, as they are in amber14
    ET.SubElement(nonbonded, 'UseAttributeFromResidue', name='charge')

    for index, name in types.items():
        atom = forcefield.atoms[index]
        ET.SubElement(atom_types,
                      'Type',
                      {'class': name},
                      name=name,
                      element=elements[index],
                      mass=repr(float(atom['mass'])))
        ET.SubElement(nonbonded,
                      'Atom',
                      type=name,
                      sigma=repr(float(atom['sigma'])),
                      epsilon=repr(float(atom['epsilon'])))


# ----------------------------------------------------------------------
# what the protein force field says
# ----------------------------------------------------------------------


def load_protein_forcefield(topology, active_site, forcefield,
                            forcefield_files):
    """
    Loads the protein force field with what the metal site needs in addition.

    OpenMM finds the template of a residue by its elements and bonds. A lone
    iron atom fits the templates of Fe(II) and Fe(III) equally well, and a
    small molecule fits none, so both are assigned explicitly: the metals by
    their charge, the molecules to a template written here.

    :param topology:
        The protonated topology.
    :param active_site:
        The active site.
    :param forcefield:
        The force field generator of the active site.
    :param forcefield_files:
        The OpenMM force field files for the protein.

    :return:
        The ForceField.
    """

    assert_msg_critical('openmm.app' in sys.modules,
                        'load_protein_forcefield: openmm is required')

    atoms = list(topology.atoms())
    files = list(forcefield_files)
    ligands = active_site.get('ligands', [])
    types = _ligand_atom_types(active_site)
    charges = _ligand_template_charges(active_site, forcefield)

    if ligands:
        root = ET.Element('ForceField')
        _add_ligand_types(root, active_site, forcefield)
        residues = ET.SubElement(root, 'Residues')
        matrix = active_site['connectivity_matrix']
        for ligand in ligands:
            element = ET.SubElement(residues,
                                    'Residue',
                                    name=f'{SITE_RESIDUE_NAME}-'
                                    f'{ligand["residue"]}')
            indices = ligand['indices']
            for index in indices:
                ET.SubElement(element,
                              'Atom',
                              name=str(index),
                              type=types[index],
                              charge=repr(charges[index]))
            for number, first in enumerate(indices):
                for second in indices[number + 1:]:
                    if matrix[first, second]:
                        ET.SubElement(element,
                                      'Bond',
                                      atomName1=str(first),
                                      atomName2=str(second))
        files.append(StringIO(ET.tostring(root, encoding='unicode')))

    protein_ff = mmapp.ForceField(*files)

    assignment = {}
    metal_charges = active_site.get('metal_charges') or []
    elements = active_site['molecule'].get_labels()
    for site in util.equivalent_sites(active_site):
        atom_map = site['atom_map']
        for index, charge in zip(site['metal_indices'], metal_charges):
            name = util.METAL_STATES[elements[index]][charge]['template']
            assert_msg_critical(
                name in protein_ff._templates, 'load_protein_forcefield: '
                f'{list(forcefield_files)} hold no ion template {name}, which '
                f'describes {elements[index]} with charge {charge:+d}')
            assignment[atoms[atom_map[index]].residue.index] = name
        for ligand in ligands:
            residue = atoms[atom_map[ligand['indices'][0]]].residue
            assignment[residue.index] = (
                f'{SITE_RESIDUE_NAME}-{ligand["residue"]}')

    def matcher(openmm_ff, residue, *args):
        # the same force field can be asked about another topology, whose
        # residues have other indices
        if residue.chain.topology is not topology:
            return None
        name = assignment.get(residue.index)
        return None if name is None else openmm_ff._templates[name]

    protein_ff.registerTemplateMatcher(matcher)

    return protein_ff


def untemplated_molecules(topology, forcefield_files, site_residues):
    """
    The small molecules outside the active site that no force field file
    describes. The enzyme model cannot be built while there are any.

    :param topology:
        The protonated topology.
    :param forcefield_files:
        The OpenMM force field files for the protein.
    :param site_residues:
        The indices of the residues of the active site and its copies.

    :return:
        The residue labels, sorted and without repeats.
    """

    candidates = [
        residue for residue in topology.residues()
        if residue.index not in site_residues and util.is_small_molecule(residue)
        and residue.name not in util.WATER_NAMES
    ]
    if not candidates:
        return []

    protein_ff = mmapp.ForceField(*forcefield_files)
    bonded = protein_ff._buildBondedToAtomList(topology)

    return sorted({
        util.residue_label(residue)
        for residue in candidates
        if protein_ff._getResidueTemplateMatches(residue, bonded)[1] is None
    })


def protein_atom_parameters(topology, forcefield_files, active_site,
                            forcefield):
    """
    Reads the atom type and charge the protein force field gives every atom.

    Asked of the topology as it stands, before any metal bond is added, so
    that every residue still matches a template of its own. Every atom
    keeps the type read here, which is what leaves the covalent terms of
    the coordinating residues exactly as the protein force field wrote
    them; only the charges change, and only where the fit covers them.

    :param topology:
        The protonated topology, without the metal bonds.
    :param forcefield_files:
        The OpenMM force field files for the protein.
    :param active_site:
        The active site, for the charges of the metals and for the small
        molecules, whose atom types are defined by the site itself.
    :param forcefield:
        The force field generator of the active site.

    :return:
        The tuple of the loaded ForceField and, per topology atom index,
        the atom type and charge it was given.
    """

    assert_msg_critical('openmm.app' in sys.modules,
                        'protein_atom_parameters: openmm is required')

    protein_ff = load_protein_forcefield(topology, active_site, forcefield,
                                         forcefield_files)
    bonded_to_atom = protein_ff._buildBondedToAtomList(topology)
    templates = protein_ff.getMatchingTemplates(topology)

    parameters = {}
    for residue, template in zip(topology.residues(), templates):
        assert_msg_critical(
            template is not None, 'protein_atom_parameters: the protein '
            f'force field has no template for {residue.name}{residue.id}. '
            'The topology must be the one the active site was extracted '
            'from, before any metal bond was added to it.')

        matches = compiled.matchResidueToTemplate(residue, template,
                                                  bonded_to_atom, False, False)

        assert_msg_critical(
            matches is not None, 'protein_atom_parameters: the template '
            f'{template.name} stopped matching {residue.name}{residue.id}')

        for atom, index in zip(residue.atoms(), matches):
            template_atom = template.atoms[index]
            parameters[atom.index] = {
                'type': template_atom.type,
                'charge': template_atom.parameters['charge'],
            }

    # equivalent atoms of a molecule, such as the oxygens of a phosphate, can
    # be matched in any order, so these are assigned by name instead
    types = _ligand_atom_types(active_site)
    charges = _ligand_template_charges(active_site, forcefield)
    for site in util.equivalent_sites(active_site):
        for index, name in types.items():
            parameters[site['atom_map'][index]] = {
                'type': name,
                'charge': charges[index],
            }

    return protein_ff, parameters


# ----------------------------------------------------------------------
# templates
# ----------------------------------------------------------------------


def build_templates(topology,
                    active_site,
                    restructured,
                    partial_charges,
                    protein_parameters):
    """
    Builds the residue templates the restructured topology needs.

    One for the merged site residue, carrying the fitted charges, and one
    for every backbone stub the sidechains were taken out of, carrying the
    protein force field's own charges with the shift that gives the
    coordination region its charge back. The shift is the one
    redistribute_backbone_charges applies to a built system, computed
    through the same function, so the two paths cannot drift apart on it.

    :param topology:
        The original protonated topology.
    :param active_site:
        The active site.
    :param restructured:
        What restructure_topology returned.
    :param partial_charges:
        The active site charges, capping hydrogens included.
    :param protein_parameters:
        What protein_atom_parameters returned for the original topology.

    :return:
        The tuple of the template list and the backbone charge correction
        of util.backbone_charge_shift for the first site, whose 'shift' is
        what each atom the active site does not cover took on.
    """

    charges = util.redistribute_cap_charges(active_site, partial_charges)
    source = restructured['atom_source']

    types = {}
    new_charges = {}
    corrections = []

    for site, merged in zip(util.equivalent_sites(active_site),
                            restructured['sites']):
        correction = util.backbone_charge_shift(
            lambda index: protein_parameters[index]['charge'], topology, site,
            charges)
        corrections.append(correction)

        for index in restructured['site_indices']:
            new_index = merged['atom_index'][index]
            types[new_index] = protein_parameters[site['atom_map'][index]]['type']
            new_charges[new_index] = float(charges[index])

        for res_index in correction['residue_indices']:
            # a metal or a small molecule leaves nothing behind
            stub = restructured['stub_residues'].get(res_index)
            for atom in stub.atoms() if stub is not None else ():
                protein = protein_parameters[source[atom.index]]
                types[atom.index] = protein['type']
                new_charges[atom.index] = protein['charge'] + correction['shift']

    bonded = {}
    for first, second in restructured['topology'].bonds():
        bonded.setdefault(first.index, set()).add(second.index)
        bonded.setdefault(second.index, set()).add(first.index)

    residues = [site['residue'] for site in restructured['sites']]
    templates = [
        _template_of_residue(residue, bonded, types, new_charges,
                             f'{residue.name}-{residue.chain.id}{residue.id}')
        for residue in residues
    ]

    for stub in restructured['stub_residues'].values():
        templates.append(
            _template_of_residue(
                stub, bonded, types, new_charges,
                f'{stub.name}-{stub.chain.id}{stub.id}-{SITE_RESIDUE_NAME}'))

    return templates, corrections[0]


def _template_of_residue(residue, bonded, types, charges, name):
    """
    Turns one residue of the restructured topology into a template.

    The bonds and the external bonds are read off the topology rather than
    worked out from what the residue is meant to be, so a template says
    exactly what OpenMM will be matching it against.

    :return:
        The template, as its name, the residue it is for, its atoms with
        their types and charges, its internal bonds and its external ones.
    """

    members = list(residue.atoms())
    member_indices = {atom.index for atom in members}
    name_of = {atom.index: atom.name for atom in members}

    atoms = []
    for atom in members:
        assert_msg_critical(
            atom.index in types, '_template_of_residue: no atom type for '
            f'{atom.name} of {residue.name}{residue.id}')
        atoms.append((atom.name, types[atom.index], charges[atom.index]))

    internal = []
    external = []
    for atom in members:
        for other in sorted(bonded.get(atom.index, ())):
            if other in member_indices:
                if other > atom.index:
                    internal.append((atom.name, name_of[other]))
            else:
                external.append(atom.name)

    return {
        'name': name,
        'chain': residue.chain.id,
        'residue_id': residue.id,
        'residue_name': residue.name,
        'atoms': atoms,
        'bonds': internal,
        'external': external,
    }


# ----------------------------------------------------------------------
# the xml
# ----------------------------------------------------------------------

# Registered while the file is loaded and consulted before the graph
# search, so the file needs no residueTemplates mapping from its caller.
# OpenMM matches a residue to a template on the bond graph alone, and the
# backbone stubs are all isomorphic to one another, so without this the
# first two of them are a "Multiple non-identical matching templates"
# error. Keyed on chain and residue id, which a rebuilt topology keeps and
# an object-keyed mapping would not.
MATCHER_SCRIPT = '\n'.join([
    'class _MetalSiteTemplateMatcher(object):',
    '    def __init__(self, assignment):',
    '        self.assignment = assignment',
    '',
    '    def __call__(self, forcefield, residue, bondedToAtom,',
    '                 ignoreExternalBonds, ignoreExtraParticles):',
    '        name = self.assignment.get((residue.chain.id, residue.id))',
    '        if name is None:',
    '            return None',
    '        return forcefield._templates[name]',
    '',
    'self.registerTemplateMatcher(_MetalSiteTemplateMatcher({assignment}))',
    '',
])

# The fitted metal terms. Written here rather than as <Bond>, <Angle> and
# <Improper> entries because every bonded term in amber14 names its atoms
# by type, so telling one metal-ligand bond from another -- which needs a
# type per coordinating atom -- would cost every covalent term those atoms
# take part in as well. See the module docstring.
#
# Impropers would have to be here in any case: OpenMM builds one out of a
# residue template only for a central atom and three atoms bonded to it,
# and the improper a bidentate carboxylate gets names the metal, which its
# central carbon is not bonded to.
#
# The proper torsions the protein force field writes across a metal bond
# are zeroed first, before anything is added. They come from its wildcard
# entries -- X-CT-S-X for a bound cysteine, X-CR-NB-X and X-CV-NB-X for a
# bound histidine -- and reach the metal only because the bond is now a
# real one. Two of the three keep the metal in the plane of an imidazole,
# which is what the fitted improper on the coordinating nitrogen already
# does, at four times the barrier and without anything having fitted it.
# Nothing about the metal should come from a wildcard, so they go, and the
# fit is left to describe the coordination on its own.
#
# Executed with the locals of createSystem as its namespace, so `sys` is
# the System being built and `topology` the topology it is being built
# for. Nothing imported by forcefield.py is in scope, which is why the
# forces are found by class name.
TERM_SCRIPT = '\n'.join([
    '_ms_sites = {sites}',
    '_ms_expected = {expected}',
    '_ms_bonds = {bonds}',
    '_ms_angles = {angles}',
    '_ms_impropers = {impropers}',
    '_ms_ligand_bonds = {ligand_bonds}',
    '_ms_ligand_angles = {ligand_angles}',
    '_ms_ligand_torsions = {ligand_torsions}',
    '',
    '_ms_indices = {{}}',
    'for _ms_residue in topology.residues():',
    '    if (_ms_residue.chain.id, _ms_residue.id) in _ms_sites:',
    '        _ms_index = _ms_indices.setdefault(',
    '            (_ms_residue.chain.id, _ms_residue.id), {{}})',
    '        for _ms_atom in _ms_residue.atoms():',
    '            _ms_index[_ms_atom.name] = _ms_atom.index',
    '',
    'for _ms_site in _ms_sites:',
    '    _ms_found = len(_ms_indices.get(_ms_site, ()))',
    '    if _ms_found != _ms_expected:',
    '        raise ValueError(',
    '            "metal site force field: expected %d atoms in residue %s of "',
    '            "chain %s, found %d. The metal site is keyed on chain and "',
    '            "residue id, so it cannot be renamed or renumbered after the "',
    '            "force field was written."',
    '            % (_ms_expected, _ms_site[1], _ms_site[0], _ms_found))',
    '',
    '_ms_forces = {{}}',
    'for _ms_force in sys.getForces():',
    '    _ms_forces[_ms_force.__class__.__name__] = _ms_force',
    '',
    'for _ms_kind, _ms_terms in (',
    '        ("HarmonicBondForce", _ms_bonds + _ms_ligand_bonds),',
    '        ("HarmonicAngleForce", _ms_angles + _ms_ligand_angles),',
    '        ("PeriodicTorsionForce", _ms_impropers + _ms_ligand_torsions)):',
    '    if _ms_terms and _ms_kind not in _ms_forces:',
    '        raise ValueError(',
    '            "metal site force field: the system has no %s to add the "',
    '            "fitted metal terms to" % _ms_kind)',
    '',
    '_ms_pairs = set()',
    'for _ms_index in _ms_indices.values():',
    '    for _ms_names, _ms_length, _ms_k in _ms_bonds:',
    '        _ms_pairs.add(frozenset((_ms_index[_ms_names[0]],',
    '                                 _ms_index[_ms_names[1]])))',
    '',
    'if "PeriodicTorsionForce" in _ms_forces:',
    '    _ms_force = _ms_forces["PeriodicTorsionForce"]',
    '    for _ms_i in range(_ms_force.getNumTorsions()):',
    '        _ms_p = _ms_force.getTorsionParameters(_ms_i)',
    '        if (frozenset(_ms_p[0:2]) in _ms_pairs',
    '                or frozenset(_ms_p[1:3]) in _ms_pairs',
    '                or frozenset(_ms_p[2:4]) in _ms_pairs):',
    '            _ms_force.setTorsionParameters(',
    '                _ms_i, _ms_p[0], _ms_p[1], _ms_p[2], _ms_p[3],',
    '                _ms_p[4], _ms_p[5], 0.0)',
    '',
    'for _ms_index in _ms_indices.values():',
    '    for _ms_names, _ms_length, _ms_k in _ms_bonds + _ms_ligand_bonds:',
    '        _ms_forces["HarmonicBondForce"].addBond(',
    '            _ms_index[_ms_names[0]], _ms_index[_ms_names[1]],',
    '            _ms_length, _ms_k)',
    '',
    '    for _ms_names, _ms_angle, _ms_k in _ms_angles + _ms_ligand_angles:',
    '        _ms_forces["HarmonicAngleForce"].addAngle(',
    '            _ms_index[_ms_names[0]], _ms_index[_ms_names[1]],',
    '            _ms_index[_ms_names[2]], _ms_angle, _ms_k)',
    '',
    '    for _ms_names, _ms_period, _ms_phase, _ms_barrier in (',
    '            _ms_impropers + _ms_ligand_torsions):',
    '        _ms_forces["PeriodicTorsionForce"].addTorsion(',
    '            _ms_index[_ms_names[0]], _ms_index[_ms_names[1]],',
    '            _ms_index[_ms_names[2]], _ms_index[_ms_names[3]],',
    '            _ms_period, _ms_phase, _ms_barrier)',
    '',
])


def forcefield_xml(active_site, forcefield, restructured, templates,
                   forcefield_files):
    """
    Writes the force field XML for the restructured topology.

    :param active_site:
        The active site.
    :param forcefield:
        The force field generator carrying the fitted metal terms.
    :param restructured:
        What restructure_topology returned.
    :param templates:
        The residue templates, from build_templates.
    :param forcefield_files:
        The protein force field files the templates name atom types of,
        recorded in a comment so that a reader knows what the file has to
        be loaded beside.

    :return:
        The XML as a string.
    """

    root = ET.Element('ForceField')

    # every atom keeps the type the protein force field gave it, so the
    # file says nothing on its own and has to be loaded beside the same
    # files it was written against
    root.append(
        ET.Comment(' Load beside: ' + ', '.join(forcefield_files) + ' '))

    _add_ligand_types(root, active_site, forcefield)

    residues = ET.SubElement(root, 'Residues')
    for template in templates:
        element = ET.SubElement(residues, 'Residue', name=template['name'])
        for name, atom_type, charge in template['atoms']:
            ET.SubElement(element,
                          'Atom',
                          name=name,
                          type=atom_type,
                          charge=repr(float(charge)))
        for first, second in template['bonds']:
            ET.SubElement(element, 'Bond', atomName1=first, atomName2=second)
        for name in template['external']:
            ET.SubElement(element, 'ExternalBond', atomName=name)

    assignment = {(template['chain'], template['residue_id']): template['name']
                  for template in templates}
    initialization = ET.SubElement(root, 'InitializationScript')
    initialization.text = '\n' + MATCHER_SCRIPT.format(
        assignment=repr(assignment))

    bonds, angles, impropers = metal_term_keys(forcefield, active_site)
    names = restructured['site_atom_name']
    ligand_bonds, ligand_angles, ligand_torsions = ligand_terms(
        forcefield, active_site)

    def named(terms):
        return [(tuple(names[index] for index in term[0]), ) + term[1:]
                for term in terms]

    bond_terms = [((names[key[0]], names[key[1]]),
                   float(forcefield.bonds[key]['equilibrium']),
                   float(forcefield.bonds[key]['force_constant']))
                  for key in bonds]

    angle_terms = [((names[key[0]], names[key[1]], names[key[2]]),
                    float(np.radians(forcefield.angles[key]['equilibrium'])),
                    float(forcefield.angles[key]['force_constant']))
                   for key in angles]

    # the central atom of an improper key goes third, which is where
    # OpenMM puts it when it builds one out of a residue template itself
    improper_terms = [
        ((names[key[1]], names[key[2]], names[key[0]], names[key[3]]),
         int(forcefield.impropers[key]['periodicity']),
         float(np.radians(forcefield.impropers[key]['phase'])),
         float(forcefield.impropers[key]['barrier'])) for key in impropers
    ]

    script = ET.SubElement(root, 'Script')
    script.text = '\n' + TERM_SCRIPT.format(
        sites=repr([(site['residue'].chain.id, site['residue'].id)
                    for site in restructured['sites']]),
        expected=len(restructured['site_indices']),
        bonds=repr(bond_terms),
        angles=repr(angle_terms),
        impropers=repr(improper_terms),
        ligand_bonds=repr(named(ligand_bonds)),
        ligand_angles=repr(named(ligand_angles)),
        ligand_torsions=repr(named(ligand_torsions)))

    ET.indent(root, space=' ')

    return ET.tostring(root, encoding='unicode') + '\n'


# ----------------------------------------------------------------------
# the whole of it
# ----------------------------------------------------------------------
