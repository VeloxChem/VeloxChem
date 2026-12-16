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
Small molecules bound to the metals of a site.

A structure file says where the heavy atoms of a bound phosphate or oxide
are and nothing else: no hydrogens, no bonds and no charge. A SMILES string
gives all three at once, so every small molecule of an active site is
described by one, from the defaults below or from the user. This module
matches that description to the atoms in the file, decides where the
hydrogens go, and writes hydrogens and bonds into the topology.

A pure module like openmmxml: no stream, no communicator and no printing.
What was chosen is handed back, and the caller reports it.
"""

import sys

import numpy as np

from ..errorhandler import assert_msg_critical
from . import util

try:
    import openmm.app as mmapp
except ImportError:
    pass

try:
    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms
    from rdkit.Geometry import Point3D
except ImportError:
    pass

# What a small molecule is taken to be when the user says nothing. Anything
# that is not listed has to be defined: the charge of an unknown molecule is
# never guessed.
DEFAULT_LIGAND_DEFINITIONS = {
    'O': '[OH-]',
    'OH': '[OH-]',
    'PO4': 'OP(=O)([O-])[O-]',
    'HOH': 'O',
    'WAT': 'O',
    'CL': '[Cl-]',
}

# X-H distances in Angstrom for the hydrogens of a single heavy atom, and the
# H-O-H angle of a water.
SINGLE_ATOM_BOND_LENGTHS = {'O': 0.97, 'N': 1.02, 'S': 1.34}
WATER_ANGLE = 104.5

# The step in degrees of the scan that turns a hydrogen away from the metals.
TORSION_STEP = 10

# Two heavy atoms closer than the sum of their covalent radii plus this, in
# Angstrom, are bonded.
BOND_TOLERANCE = 0.45


def definition_of(residue, definitions):
    """
    Looks up the SMILES string of a small molecule.

    :param residue:
        The topology residue.
    :param definitions:
        The ligand_definitions setting, keyed by label ('PO4605') or by
        residue name ('PO4'). It wins over the defaults.

    :return:
        The SMILES string, or None when there is none.
    """

    for table in (definitions or {}, DEFAULT_LIGAND_DEFINITIONS):
        for key in (util.residue_label(residue), residue.name):
            if key in table:
                return table[key]

    return None


def describe_ligand(residue, positions, smiles, metal_positions, atoms=None):
    """
    Matches a SMILES string to the heavy atoms of a residue and places the
    hydrogens it asks for.

    Where equivalent atoms could carry a hydrogen, as the oxygens of a
    phosphate, the one furthest from the metals gets it, since a protonated
    oxygen is the weaker ligand. The hydrogens of a single atom point away
    from the metals.

    :param residue:
        The topology residue. Hydrogens it already has are ignored and
        replaced.
    :param positions:
        The positions of the topology in Angstrom.
    :param smiles:
        The SMILES string.
    :param metal_positions:
        The positions of the metals, as a sequence of vectors.
    :param atoms:
        The names of the atoms that carry the hydrogens, to overrule the
        choice; None for none.

    :return:
        A dictionary holding the SMILES string, the formal charge, the bonds
        between heavy atoms as pairs of names, and the hydrogens as tuples of
        name, parent name and position.
    """

    assert_msg_critical('rdkit' in sys.modules,
                        'describe_ligand: rdkit is required')

    label = util.residue_label(residue)
    heavy = [atom for atom in residue.atoms() if atom.element.symbol != 'H']
    coordinates = np.array([positions[atom.index] for atom in heavy])
    metals = np.array(metal_positions, dtype=float).reshape(-1, 3)

    template = Chem.MolFromSmiles(smiles)
    assert_msg_critical(template is not None,
                        f'ligand_definitions: cannot read {smiles} for {label}')

    matches = _matches(template, heavy, coordinates)
    assert_msg_critical(
        len(matches) > 0, f'ligand_definitions: {smiles} does not match the '
        f'atoms of {label}, which are {[atom.name for atom in heavy]}')

    protonated = [
        atom.GetIdx() for atom in template.GetAtoms()
        if atom.GetTotalNumHs() > 0
    ]

    if atoms is not None:
        matches = [
            match for match in matches
            if {heavy[match[index]].name for index in protonated} == set(atoms)
        ]
        assert_msg_critical(
            len(matches) > 0, f'{label}: {smiles} cannot put its hydrogens on '
            f'{sorted(atoms)}')

    def distance_to_metals(match):
        # carbons cannot be chosen between and would only blur the decision
        carriers = [
            match[index] for index in protonated
            if template.GetAtomWithIdx(index).GetSymbol() != 'C'
        ]
        if not carriers or len(metals) == 0:
            return 0.0
        return sum(
            np.min(np.linalg.norm(metals - coordinates[carrier], axis=1))
            for carrier in carriers)

    # rounded, so that a tie is settled by the order of the matches and not
    # by the last digit of a coordinate
    match = max(matches, key=lambda m: round(distance_to_metals(m), 3))

    if len(heavy) == 1:
        placed = _single_atom_hydrogens(template.GetAtomWithIdx(0),
                                        coordinates[0], metals)
        parents = [0] * len(placed)
    else:
        parents, placed = _molecule_hydrogens(template, match, coordinates,
                                              metals)

    bonds = [(heavy[match[bond.GetBeginAtomIdx()]].name,
              heavy[match[bond.GetEndAtomIdx()]].name)
             for bond in template.GetBonds()]

    taken = {atom.name for atom in heavy}
    hydrogens = []
    for parent, position in zip(parents, placed):
        number = 1
        while f'H{number}' in taken:
            number += 1
        taken.add(f'H{number}')
        hydrogens.append((f'H{number}', heavy[parent].name, position))

    return {
        'residue': label,
        'smiles': smiles,
        'charge': int(Chem.GetFormalCharge(template)),
        'bonds': bonds,
        'hydrogens': hydrogens,
    }


def _matches(template, heavy, coordinates):
    """
    Every way the atoms of a SMILES string can be laid onto a residue.

    Bond orders and charges are left out of the comparison, since the
    structure file holds neither.

    :return:
        Tuples giving the residue atom for each atom of the template.
    """

    if len(heavy) != template.GetNumAtoms():
        return []

    def bare(elements, bonds):
        molecule = Chem.RWMol()
        for element in elements:
            atom = Chem.Atom(element)
            atom.SetNoImplicit(True)
            molecule.AddAtom(atom)
        for first, second in bonds:
            molecule.AddBond(first, second, Chem.BondType.SINGLE)
        return molecule.GetMol()

    table = Chem.GetPeriodicTable()
    elements = [atom.element.symbol for atom in heavy]
    radii = [table.GetRcovalent(element) for element in elements]

    found = bare(elements, [
        (i, j) for i in range(len(heavy)) for j in range(i + 1, len(heavy))
        if np.linalg.norm(coordinates[i] - coordinates[j]) < radii[i] +
        radii[j] + BOND_TOLERANCE
    ])
    wanted = bare([atom.GetSymbol() for atom in template.GetAtoms()],
                  [(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
                   for bond in template.GetBonds()])

    if found.GetNumBonds() != wanted.GetNumBonds():
        return []

    return list(
        found.GetSubstructMatches(wanted, uniquify=False, maxMatches=10000))


def _away_from(position, metals):
    """
    The unit vector pointing away from the metals around a position.
    """

    direction = np.zeros(3)
    for metal in metals:
        step = position - metal
        direction += step / np.linalg.norm(step)

    if np.linalg.norm(direction) < 1.0e-3:
        # no metals, or metals on exactly opposite sides: any direction
        # perpendicular to them is as good as any other
        axis = metals[0] - position if len(metals) else np.array([1.0, 0.0, 0.0])
        direction = _perpendicular(axis)

    return direction / np.linalg.norm(direction)


def _perpendicular(axis):
    """
    A unit vector perpendicular to an axis.
    """

    helper = np.eye(3)[int(np.argmin(np.abs(axis)))]
    vector = np.cross(axis, helper)

    return vector / np.linalg.norm(vector)


def _single_atom_hydrogens(atom, position, metals):
    """
    Places the hydrogens of a molecule with one heavy atom, such as a
    hydroxide or a water.

    :return:
        The hydrogen positions.
    """

    count = atom.GetTotalNumHs()
    if count == 0:
        return []

    assert_msg_critical(
        count <= 2, 'describe_ligand: a single heavy atom with '
        f'{count} hydrogens is not supported')

    length = SINGLE_ATOM_BOND_LENGTHS.get(atom.GetSymbol(), 1.0)
    direction = _away_from(position, metals)

    if count == 1:
        return [position + length * direction]

    half = np.radians(WATER_ANGLE / 2.0)
    # in the plane perpendicular to the one the metals span, where the lone
    # pairs of a bridging water would leave them
    axis = (np.cross(metals[0] - position, metals[1] - position)
            if len(metals) > 1 else np.zeros(3))
    if np.linalg.norm(axis) < 1.0e-3:
        axis = _perpendicular(direction)
    axis = axis / np.linalg.norm(axis)

    return [
        position + length * (np.cos(half) * direction + sign * np.sin(half) * axis)
        for sign in (1.0, -1.0)
    ]


def _molecule_hydrogens(template, match, coordinates, metals):
    """
    Places the hydrogens of a molecule with several heavy atoms.

    RDKit gives the bond lengths and angles. A lone hydrogen on a terminal
    atom can still turn around the bond behind it, so it is turned to where it
    is furthest from the metals and the other heavy atoms.

    :return:
        The tuple of the parent of each hydrogen, as an index into the
        residue's heavy atoms, and the positions.
    """

    molecule = Chem.Mol(template)
    conformer = Chem.Conformer(molecule.GetNumAtoms())
    for index, target in enumerate(match):
        conformer.SetAtomPosition(index, Point3D(*map(float,
                                                      coordinates[target])))
    molecule.AddConformer(conformer, assignId=True)

    count = molecule.GetNumAtoms()
    molecule = Chem.AddHs(molecule, addCoords=True)
    conformer = molecule.GetConformer()

    parents = []
    for index in range(count, molecule.GetNumAtoms()):
        parent = molecule.GetAtomWithIdx(index).GetNeighbors()[0]
        parents.append(match[parent.GetIdx()])

        heavy_neighbors = [
            atom for atom in parent.GetNeighbors() if atom.GetSymbol() != 'H'
        ]
        if parent.GetTotalNumHs(includeNeighbors=True) != 1 or (
                len(heavy_neighbors) != 1):
            continue

        center = heavy_neighbors[0]
        others = [
            atom.GetIdx() for atom in center.GetNeighbors()
            if atom.GetIdx() not in (parent.GetIdx(), index)
            and atom.GetSymbol() != 'H'
        ]
        if not others:
            continue

        torsion = (others[0], center.GetIdx(), parent.GetIdx(), index)
        obstacles = np.array(
            list(metals) + [
                coordinates[target] for heavy, target in enumerate(match)
                if heavy not in (parent.GetIdx(), center.GetIdx())
            ])

        def clearance(angle):
            rdMolTransforms.SetDihedralDeg(conformer, *torsion, float(angle))
            position = np.array(conformer.GetAtomPosition(index))
            return np.min(np.linalg.norm(obstacles - position, axis=1))

        best = max(range(0, 360, TORSION_STEP),
                   key=lambda angle: round(clearance(angle), 3))
        rdMolTransforms.SetDihedralDeg(conformer, *torsion, float(best))

    return parents, [
        np.array(conformer.GetAtomPosition(index))
        for index in range(count, molecule.GetNumAtoms())
    ]


def apply_descriptions(topology, positions, descriptions):
    """
    Writes the hydrogens and the bonds of small molecules into a topology.

    Residues keep their index, their id and their chain; atoms are
    renumbered, so this runs before anything refers to one.

    :param topology:
        The OpenMM topology.
    :param positions:
        Its positions in Angstrom.
    :param descriptions:
        What describe_ligand returned, by residue index.

    :return:
        The tuple of the new topology and its positions.
    """

    new_topology = mmapp.Topology()
    box_vectors = topology.getPeriodicBoxVectors()
    if box_vectors is not None:
        new_topology.setPeriodicBoxVectors(box_vectors)

    new_atoms = {}
    new_positions = []

    for chain in topology.chains():
        new_chain = new_topology.addChain(chain.id)
        for residue in chain.residues():
            new_residue = new_topology.addResidue(residue.name, new_chain,
                                                  residue.id,
                                                  residue.insertionCode)
            description = descriptions.get(residue.index)
            by_name = {}

            for atom in residue.atoms():
                if description is not None and atom.element.symbol == 'H':
                    continue
                new_atom = new_topology.addAtom(atom.name, atom.element,
                                                new_residue, atom.id)
                new_atoms[atom.index] = new_atom
                by_name[atom.name] = new_atom
                new_positions.append(positions[atom.index])

            if description is None:
                continue

            for first, second in description['bonds']:
                new_topology.addBond(by_name[first], by_name[second])
            for name, parent, position in description['hydrogens']:
                hydrogen = new_topology.addAtom(
                    name, mmapp.element.hydrogen, new_residue)
                new_positions.append(position)
                new_topology.addBond(by_name[parent], hydrogen)

    for bond in topology.bonds():
        first, second = bond.atom1, bond.atom2
        # the bonds inside a described residue come from its description
        if (first.residue.index == second.residue.index
                and first.residue.index in descriptions):
            continue
        if first.index in new_atoms and second.index in new_atoms:
            new_topology.addBond(new_atoms[first.index], new_atoms[second.index],
                                 bond.type, bond.order)

    return new_topology, np.array(new_positions)
