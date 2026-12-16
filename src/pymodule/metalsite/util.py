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
What every phase of the metal site force field code shares.

The constants, the Shell base class the stateless phase classes derive
from, the on_master / collective decorators that make their methods
MPI-safe, the formatting helpers, and the plain helpers more than one
phase reads. A plain helper here is deterministic and costs nothing, so it
is not decorated: broadcasting a string is not worth a collective.
Anything that reads a file, draws a random number or takes more than a few
milliseconds belongs on a shell, decorated.
"""

from mpi4py import MPI
from pathlib import Path
import functools
import json
import numpy as np
import sys

from ..veloxchemlib import mpi_master
from ..outputstream import OutputStream
from ..mmforcefieldgenerator import MMForceFieldGenerator
from ..errorhandler import assert_msg_critical

try:
    import openmm.app as mmapp
except ImportError:
    pass

# Elements recognized when scanning a structure for metal centers. A
# center that is found but not supported is reported rather than ignored.
METAL_ELEMENTS = ('Zn', 'Fe', 'Cu', 'Mg', 'Mn', 'Co', 'Ni', 'Ca', 'Cd')

# The oxidation states a metal can be given, by element: the residue template
# of the protein force field's ion file that describes the ion, and the
# numbers of unpaired electrons the d shell can hold, high spin first. An
# element without an entry is rejected instead of silently treated as if it
# behaved like one that has been checked.
METAL_STATES = {
    'Zn': {
        2: {
            'template': 'ZN',
            'unpaired': (0, ),
        },
    },
    'Fe': {
        2: {
            'template': 'FE2',
            'unpaired': (4, 2, 0),
        },
        3: {
            'template': 'FE',
            'unpaired': (5, 3, 1),
        },
    },
}

SUPPORTED_METAL_ELEMENTS = tuple(METAL_STATES)

# The charge of a metal that has only one plausible oxidation state. Any
# other element has to be given one through metal_charges: a wrong guess
# would produce a plausible but wrong force field.
DEFAULT_METAL_CHARGES = {'Zn': 2}

# Supported elements no finished run has been checked for yet. They are used
# with a printed warning.
UNVALIDATED_METAL_ELEMENTS = ('Fe', )

# Elements that can donate a lone pair to a metal center.
DONOR_ELEMENTS = ('N', 'O', 'S', 'Se', 'F', 'Cl', 'Br', 'I')

# How much closer one carboxylate oxygen has to be than the other, in
# Angstrom, before the pair stops counting as a chelating bidentate and
# becomes a monodentate contact of the near oxygen alone.
BIDENTATE_ASYMMETRY = 0.75

# How much further than the bonding cutoff (the metal_bond_cutoff setting),
# in Angstrom, a contact is reported without being made a bond, so that a
# near miss is visible in the coordination table. It is a margin rather
# than a distance of its own because the two are not independent: a scan
# that stops before the bonding cutoff would drop contacts that are bonds,
# so raising metal_bond_cutoff past a fixed report cutoff used to have no
# effect at all.
REPORT_CUTOFF_MARGIN = 0.5

# Length, in Angstrom, of the C-H bond of the hydrogen that caps a
# sidechain where the CA-CB bond was cut.
CAP_BOND_LENGTH = 1.09

# How much further out than its residue's shortest metal bond, in Angstrom,
# the weak arm of a bridging residue has to sit before the fit drops it.
WEAK_BRIDGE_TOLERANCE = 0.25

# Where _seed_metal_terms took a term's equilibrium from, written into the
# comment of every term it touches so that the force field says it without
# being asked again. printing.print_mm_optimization reads them back for the
# crude-pass table, so the two sides cannot drift on the wording.
SEEDED_FROM_REQUEST = 'asked for with the bond'
SEEDED_FROM_TABLE = 'given equilibrium'
SEEDED_FROM_GEOMETRY = 'measured on the input geometry'

# What the crude-pass table calls each of them.
SEEDED_EQUILIBRIUM_LABELS = {
    SEEDED_FROM_REQUEST: 'requested',
    SEEDED_FROM_TABLE: 'given',
    SEEDED_FROM_GEOMETRY: 'measured',
}

# Residues whose sidechain can bridge two metal centers. A carboxylate has
# two donor oxygens and a thiolate sulfur has several lone pairs, so both
# can reach two metals at once. An imidazole nitrogen has a single lone
# pair in the ring plane, so a histidine bound to two metals is a geometric
# artifact rather than a bridge, however short the second contact looks.
BRIDGING_RESIDUES = ('ASP', 'ASH', 'GLU', 'GLH', 'CYS', 'CYM', 'CYX')

# Residues whose sidechain ends in a carboxylate, whose two oxygens are
# interchangeable for as long as neither of them is bound.
CARBOXYLATE_RESIDUES = ('ASP', 'ASH', 'GLU', 'GLH')

# Atoms dropped when truncating a sidechain at the CA-CB bond. CA itself
# is replaced by a capping hydrogen rather than dropped.
BACKBONE_ATOM_NAMES = ('N', 'C', 'O', 'OXT', 'H', 'H2', 'H3', 'HA', 'HA2',
                       'HA3', 'HXT')

# Two metals this close together, in Angstrom, belong to one site even when
# no ligand is found between them.
SITE_METAL_DISTANCE = 5.0

# How well two sites have to agree, as the heavy-atom RMSD in Angstrom after
# superposition, to be given the same parameters.
EQUIVALENT_SITE_RMSD = 0.5

# Residues that are neither an amino acid nor a small molecule: water counts
# as a ligand only where it is bonded to a metal, and the caps of a chain
# belong to the protein.
WATER_NAMES = ('HOH', 'WAT', 'H2O', 'DOD', 'SOL', 'TIP', 'TP3')
CHAIN_CAP_NAMES = ('ACE', 'NME', 'NH2', 'NMA')

# Residues the CA-CB truncation cannot cut, and why. A residue that only
# coordinates a metal is always one of ASP/GLU/CYS/HIS and never lands
# here, but include_residue takes any residue at all, so the rule the
# truncation relies on is written down where it is enforced.
UNTRUNCATABLE_RESIDUES = {
    'GLY':
    'has no CB to cut at',
    'PRO':
    'has a sidechain that closes back onto the backbone nitrogen, '
    'so cutting at CA-CB leaves CD with a dangling valence and no cap',
}

# Net charge of each protonation variant, for the active site charge
# bookkeeping. Note that CYX here is Modeller's variant of that name - a
# cysteine with no HG, which for a metal-bound sidechain is a thiolate -
# and not Amber's disulfide-bridged CYX, which is neutral.
# Every residue the truncation can cut needs an entry, since
# include_residue can put any of them in the cluster.
VARIANT_CHARGES = {
    'ASP': -1,
    'ASH': 0,
    'GLU': -1,
    'GLH': 0,
    'CYS': 0,
    'CYX': -1,
    'HID': 0,
    'HIE': 0,
    'HIP': 1,
    'HIN': -1,
    'HIS': 0,
    'LYS': 1,
    'LYN': 0,
    'ARG': 1,
    'TYR': 0,
    'SER': 0,
    'THR': 0,
    'ASN': 0,
    'GLN': 0,
    'MET': 0,
    'TRP': 0,
    'ALA': 0,
    'GLY': 0,
    'ILE': 0,
    'LEU': 0,
    'PHE': 0,
    'PRO': 0,
    'VAL': 0,
}

# Names of the intermediates kept in the working folder. Each expensive
# step writes its result under one of these as soon as it has it, and picks
# it up again on a later run, so a failure part way through does not cost
# the steps that already succeeded.
GEOMETRY_FILE = 'opt_active_site.xyz'
# written for inspection only: the crude pass is cheap enough to repeat,
# so unlike the others this one is never read back
MM_GEOMETRY_FILE = 'mm_active_site.xyz'
HESSIAN_FILE = 'hessian.txt'
CHARGES_FILE = 'partial_charges.txt'
ENZYME_SYSTEM_FILE = 'enzyme_system.xml'
# written by compute() once the metal terms are fitted, for whatever
# comes after the run to read. Never read back by a run of its own: the
# fit is cheap next to everything that feeds it, and it belongs to the
# geometry it was made from. The crude pre-QM pass builds a force field
# of its own and is deliberately not written here, since it carries
# seeded force constants rather than fitted ones.
FORCEFIELD_FILE = 'forcefield.json'
# what each result of the QM was computed for, so that a later run does not
# pick up the result of another charge or spin state
RUN_STATE_FILE = 'run_state.json'

# Written into the comment of an atom by annotate_atoms, so that a force
# field on its own still says which atoms these are. The truncation is
# what knows it, and nothing about a bare force field and a geometry
# recovers it afterwards without guessing.
BETA_CARBON_COMMENT = 'beta carbon'
CAP_COMMENT = 'capping hydrogen'

# What the generator writes on a term it found no parameters for, and on
# an atom GAFF could not type at all. A term marked this way carries a
# flat fallback constant rather than a tabulated or fitted one, which is
# what _check_atom_types looks for. Match these exactly: 'Guessed from
# Hessian' is a Seminario fit and 'X-c2-os-X(Guessed for ...)' is a
# wildcard match, and neither is a missing parameter.
UNPARAMETERIZED_COMMENT = 'Guessed'
UFF_TYPE_COMMENT = 'UFF'

# Comment written on every metal bond and angle the Hessian fit sets, in
# place of the seeding's; the generator would otherwise append to whatever
# the seeded pass wrote.
FITTED_COMMENT = 'fitted from the Hessian'

# Literature equilibrium metal-ligand distances in nm. The crude pre-QM
# pass measures its equilibrium values on the input geometry instead;
# assign this to metal_bond_equilibria to impose these in their place.
LITERATURE_METAL_BONDS = {
    ('Zn', 'N'): 0.205,
    ('Zn', 'O'): 0.200,
    ('Zn', 'S'): 0.230,
}

# Force constants the crude pre-QM pass gives every metal term, in
# kJ/mol/nm^2 and kJ/mol/rad^2. Nothing at that stage says anything about the
# stiffness of a metal term, so they are flat: only the equilibrium values
# carry information until the Hessian is fitted.
DEFAULT_METAL_BOND_FORCE_CONSTANT = 100000.0
DEFAULT_METAL_ANGLE_FORCE_CONSTANT = 200.0

# Barrier, in kJ/mol, for the improper that nudges a metal into the plane
# of a coordinating histidine ring or a bidentate carboxylate
# (_add_metal_planarity_impropers). Deliberately weak -- of the same order
# as the generic sp2-planarity improper GAFF itself falls back on
# (1.1 kcal/mol, see MMForceFieldGenerator.populate_impropers) -- since it
# is a soft nudge towards the coordination geometry the lone pair actually
# favours, not a restraint the fit is meant to enforce.
DEFAULT_METAL_PLANARITY_FORCE_CONSTANT = 4.184

# How far a metal bond may move during the crude pre-QM relaxation, in
# Angstrom, before the relaxation table flags it.
MM_BOND_CHANGE_WARNING = 0.25

# How many bonds out from a metal center extract_pairs walks when picking
# the atom pairs of the partial Hessian.
HESSIAN_BOND_COUNT = 2

# ----------------------------------------------------------------------
# the shell and its decorators
# ----------------------------------------------------------------------


class MasterSection:
    """
    Where a process is with respect to master-only work: inside a section,
    in which a shell method runs on the master rank alone and broadcasts
    afterwards, or outside one.

    One per process, held on Shell, since it is a fact about the process
    and not about an object: a master-only method on one shell calling a
    master-only method on another must not broadcast from inside the
    master's body, and the guard on a collective must see it from any
    shell. Sections nest; the outermost one is the one that broadcasts.
    """

    def __init__(self):

        self.depth = 0

    @property
    def active(self):
        """
        Whether a master-only section is open.
        """

        return self.depth > 0

    def __enter__(self):

        self.depth += 1

        return self

    def __exit__(self, exc_type, exc_value, traceback):

        self.depth -= 1

        return False


class Shell:
    """
    The base of the phase classes: a communicator, an output stream and the
    settings a subclass takes at construction, and nothing else. A phase
    class holds no intermediate: a method takes what it works on and
    returns what it produces, so an interface builds one afresh from its
    settings whenever a phase runs.

    :param comm:
        The MPI communicator.
    :param ostream:
        The output stream.
    """

    # shared by every shell of the process; see MasterSection
    master_section = MasterSection()

    def __init__(self, comm=None, ostream=None):

        if comm is None:
            comm = MPI.COMM_WORLD

        if ostream is None:
            if comm.Get_rank() == mpi_master():
                ostream = OutputStream(sys.stdout)
            else:
                ostream = OutputStream(None)

        # output stream
        self.ostream = ostream

        # mpi information
        self.comm = comm
        self.rank = self.comm.Get_rank()
        self.nodes = self.comm.Get_size()


def on_master(method):
    """
    Runs the body on the master rank only and hands what it returned -- or
    the exception it raised -- to every rank. A call from inside an open
    master section runs inline, since the outermost section broadcasts.

    The master keeps what it computed: bcast hands the root an unpickled
    copy of its own value as well, and a copy is not the same thing -- a
    force field generator comes back with a silent stream, and a large
    topology is pickled twice for nothing.

    :param method:
        The method to decorate.

    :return:
        The decorated method.
    """

    @functools.wraps(method)
    def wrapper(self, *args, **kwargs):

        if self.master_section.active:
            return method(self, *args, **kwargs)

        with self.master_section:
            outcome = None
            if self.rank == mpi_master():
                try:
                    outcome = ('value', method(self, *args, **kwargs))
                except Exception as error:
                    outcome = ('error', error)
            if self.nodes > 1:
                received = self.comm.bcast(outcome, root=mpi_master())
                if self.rank != mpi_master():
                    outcome = received

        kind, payload = outcome

        if kind == 'error':
            raise payload

        return payload

    return wrapper


def collective(method):
    """
    Marks a method every rank must enter, because it calls a VeloxChem
    driver on self.comm. Refuses to be called from inside a master section,
    which is the one way to deadlock under mpiexec.

    :param method:
        The method to decorate.

    :return:
        The decorated method.
    """

    @functools.wraps(method)
    def wrapper(self, *args, **kwargs):
        assert_msg_critical(
            not self.master_section.active,
            f'{method.__name__} is a collective step and was called from '
            'inside a master-only one')

        return method(self, *args, **kwargs)

    return wrapper


# ----------------------------------------------------------------------
# the shared line shapes
# ----------------------------------------------------------------------


def param(label, value, label_width=26, value_width=20):
    """
    Formats one parameter line with fixed label and value widths.

    print_header centers text, so all lines need the same total length to
    appear left-aligned relative to each other.

    :param label:
        The parameter name.
    :param value:
        The parameter value.
    :param label_width:
        The width of the label field.
    :param value_width:
        The width of the value field.

    :return:
        The formatted line.
    """

    return f'{label:<{label_width}} : {str(value):>{value_width}}'


def print_param_list(label, items, ostream, value_width=20):
    """
    Prints a list of values as parameter lines of uniform width.

    print_header centers each line, so a value that overflows the field
    would make its line start further left than the others. Long lists are
    therefore wrapped over several lines, with the label only on the
    first.

    :param label:
        The parameter name.
    :param items:
        The values to list.
    :param ostream:
        The output stream.
    :param value_width:
        The width of the value field.
    """

    chunks = []
    current = ''

    for item in items:
        candidate = item if not current else f'{current}, {item}'
        if len(candidate) > value_width and current:
            chunks.append(current + ',')
            current = item
        else:
            current = candidate

    if current:
        chunks.append(current)

    for i, chunk in enumerate(chunks):
        ostream.print_header(param(label if i == 0 else '', chunk))


def print_section(title, ostream):
    """
    Prints a title underlined to its own length.

    Hand-counting that length is how an underline ends up one character
    short of the title it sits under.

    :param title:
        The title.
    :param ostream:
        The output stream.
    """

    ostream.print_header(title)
    ostream.print_header(len(title) * '-')


def ic_cell(ic_rmsd, name):
    """
    Formats one internal coordinate type for a table cell.

    :param ic_rmsd:
        The deviations, as get_ic_rmsd reports them.
    :param name:
        The type to format.

    :return:
        The cell.
    """

    if ic_rmsd is None:
        return ''

    found = ic_rmsd.get(name)

    if found is None:
        return ''

    return f'{found["rms"]:.2f} / {found["max"]:.2f}'


# ----------------------------------------------------------------------
# plain helpers shared by more than one phase
# ----------------------------------------------------------------------


def residue_label(residue):
    """
    Returns the ASP130-style label a residue is named by.

    This label is load-bearing: it is what a user
    request is matched against, what update_protonation_state writes as a
    protonation_overrides key, and what active_site['residues'] holds. It
    is built in one place so that all of those agree on it.

    :param residue:
        The topology residue.

    :return:
        The label.
    """

    return f'{residue.name}{residue.id}'


def is_small_molecule(residue):
    """
    Says whether a residue is a molecule of its own rather than part of a
    protein chain: anything that has no backbone and is not a metal ion.

    Water is one as well; WATER_NAMES tells it apart where that matters.

    :param residue:
        The topology residue.

    :return:
        True for a small molecule.
    """

    if residue.name in CHAIN_CAP_NAMES:
        return False

    names = set()
    nonmetal = False
    for atom in residue.atoms():
        names.add(atom.name)
        if atom.element is not None and atom.element.symbol not in METAL_ELEMENTS:
            nonmetal = True

    return nonmetal and not {'N', 'CA', 'C'} <= names


def is_backbone_atom(atom):
    """
    Says whether an atom belongs to the protein backbone. The name alone does
    not: the oxygen of a hydroxide or a water is called O as well.

    :param atom:
        The topology atom.

    :return:
        True for a backbone atom.
    """

    return (atom.name in BACKBONE_ATOM_NAMES
            and not is_small_molecule(atom.residue))


def metal_label(metal):
    """
    Returns the FE602-style label of a metal entry of the binding modes.

    :param metal:
        The metal entry.

    :return:
        The label.
    """

    return f'{metal["res_name"]}{metal["resid"]}'


def _metal_setting(table, metal):
    """
    Looks up what a setting says about one metal: its label wins over its
    element.

    :param table:
        The setting, keyed by label ('FE602') or by element ('Fe').
    :param metal:
        The metal entry.

    :return:
        The value, or None when the setting says nothing about the metal.
    """

    for key in (metal_label(metal), metal['element']):
        if table and key in table:
            return table[key]

    return None


def check_metal_keys(table, metals, setting):
    """
    Checks that every key of a per-metal setting names a metal of the
    structure, so that a misspelled label is not silently ignored.

    :param table:
        The setting, or None.
    :param metals:
        Every metal entry of the structure.
    :param setting:
        The name of the setting, for the error message.
    """

    known = {metal_label(metal) for metal in metals}
    known |= {metal['element'] for metal in metals}
    unknown = [key for key in (table or {}) if key not in known]

    assert_msg_critical(
        not unknown, f'{setting}: {unknown} name(s) no metal of this '
        f'structure. It can be keyed on {sorted(known)}')


def metal_charge(metal, metal_charges):
    """
    Returns the oxidation state of a metal.

    :param metal:
        The metal entry.
    :param metal_charges:
        The metal_charges setting, or None.

    :return:
        The formal charge.
    """

    element = metal['element']
    label = metal_label(metal)
    states = METAL_STATES[element]
    charge = _metal_setting(metal_charges, metal)

    if charge is None:
        charge = DEFAULT_METAL_CHARGES.get(element)

    assert_msg_critical(
        charge is not None, f'metal_charges: the oxidation state of {label} '
        f'must be given, since {element} can be any of {sorted(states)}. Set '
        f"metal_charges = {{'{element}': {max(states)}}} or name one metal "
        f"as {{'{label}': {max(states)}}}")

    assert_msg_critical(
        charge in states, f'metal_charges: {element} with charge {charge} is '
        f'not supported for {label}. Known charges: {sorted(states)}')

    return int(charge)


def site_spin_state(metals, multiplicity, metal_spins):
    """
    Works out the multiplicity of a site and the unpaired electrons of its
    metals from the two settings that can name them.

    :param metals:
        The metal entries of the site, with their formal charges.
    :param multiplicity:
        The multiplicity setting, or None.
    :param metal_spins:
        The metal_spins setting: signed numbers of unpaired electrons by
        label or element, or None.

    :return:
        The tuple of the multiplicity and the list of signed unpaired
        electrons per metal, which is None when metal_spins is not set.
    """

    unpaired = [
        METAL_STATES[metal['element']][metal['formal_charge']]['unpaired']
        for metal in metals
    ]

    if metal_spins:
        spins = []
        for metal, allowed in zip(metals, unpaired):
            label = metal_label(metal)
            spin = _metal_setting(metal_spins, metal)
            if spin is None and allowed == (0, ):
                spin = 0
            assert_msg_critical(
                spin is not None, f'metal_spins: nothing is given for {label}')
            assert_msg_critical(
                abs(spin) in allowed, f'metal_spins: {label} with charge '
                f'{metal["formal_charge"]:+d} cannot have {spin} unpaired '
                f'electrons. Possible numbers: {list(allowed)}, negative for '
                'the opposite direction')
            spins.append(int(spin))

        net = sum(spins)
        assert_msg_critical(
            net >= 0, f'metal_spins: the spins add up to {net}. Swap all '
            'signs, so that the excess is positive')
        assert_msg_critical(
            multiplicity is None or multiplicity == net + 1,
            f'metal_spins gives multiplicity {net + 1}, but multiplicity is '
            f'set to {multiplicity}. Set only one of the two')

        return net + 1, spins

    if multiplicity is None:
        open_shell = [
            metal_label(metal) for metal, allowed in zip(metals, unpaired)
            if allowed != (0, )
        ]
        parallel = sum(max(allowed) for allowed in unpaired) + 1
        assert_msg_critical(
            not open_shell, 'multiplicity: the spin state of '
            f'{", ".join(open_shell)} must be given. Set multiplicity '
            f'({parallel} for high spin and parallel), or metal_spins for '
            'antiparallel spins')
        return 1, None

    return int(multiplicity), None


def site_state(active_site):
    """
    The charge and spin state of an active site, in a form that can be
    written to a file and compared.

    :param active_site:
        The active site.

    :return:
        The dictionary of the metals, the multiplicity and the charge.
    """

    molecule = active_site['molecule']
    labels = molecule.get_labels()
    metals = active_site['metal_indices']
    charges = active_site.get('metal_charges')
    spins = active_site.get('metal_spins')

    return {
        'metals': [{
            'element': labels[index],
            'charge': None if charges is None else int(charges[i]),
            'unpaired': None if spins is None else int(spins[i]),
        } for i, index in enumerate(metals)],
        'multiplicity': int(molecule.get_multiplicity()),
        'charge': int(round(molecule.get_charge())),
    }


def load_run_state(folder):
    """
    Reads what the results in a folder were computed for.

    :param folder:
        The folder of a run.

    :return:
        The state by result file name, or None when the folder has no state
        file, which is the case for runs made before it was introduced.
    """

    path = Path(folder) / RUN_STATE_FILE

    if not path.is_file():
        return None

    return json.loads(path.read_text())


def _site_index_map(active_site):
    """
    Maps a topology atom index back to the active site index that holds it.

    A capping hydrogen is mapped to the CA it replaces rather than to an
    atom of its own, so its entry is left out: the site holds no alpha
    carbon, and reading a cap's position back as that CA's is the one way
    this inversion goes wrong.

    :param active_site:
        The active site.

    :return:
        The dictionary from topology atom index to active site index.
    """

    caps = set(active_site['cap_indices'])

    return {
        top_index: site_index
        for site_index, top_index in active_site['atom_map'].items()
        if site_index not in caps
    }


def empty_request():
    """
    A new, empty record of what the user has decided about a metal site.

    - manual_bonds: the metal bonds added or removed by hand, as records
      of (residue index, atom name, metal residue index, action).
    - variants: the protonation variant of each residue, by residue index,
      as the protonation actually built it.
    - coordinating_residues: residues that are ligands whatever their
      distance.
    - extra_residues / excluded_residues: residues put into or taken out
      of the truncated cluster by hand.
    - site: which metal site of the structure is worked on.
    - small_molecules: what each bound small molecule was built as, by
      residue index: its label, SMILES string and charge.

    :return:
        The empty request.
    """

    return {
        'manual_bonds': [],
        'variants': {},
        'coordinating_residues': [],
        'extra_residues': [],
        'excluded_residues': [],
        'site': 0,
        'small_molecules': {},
    }


def connectivity_bonds(connectivity_matrix):
    """
    Reads a connectivity matrix as the list of bonds Molecule.show draws.

    The pairs are zero-indexed and plain ints, since they are handed to
    RDKit, which does not take numpy integers.

    :param connectivity_matrix:
        The connectivity of an active site.

    :return:
        The bonds, as index pairs.
    """

    matrix = np.asarray(connectivity_matrix)

    return [(int(i), int(j)) for i, j in zip(*np.triu_indices_from(matrix, k=1))
            if matrix[i, j]]


def extract_pairs(connectivity_matrix, source_atoms, bond_count=2):
    """
    Finds the atom pairs needed for a pair-restricted Hessian.

    Walks the connectivity outwards from the source atoms and returns
    every bonded pair encountered within bond_count bonds. That is exactly
    what the Seminario method reads: a bond (i, j) uses the (i, j) block
    and an angle (i, j, k) uses the (i, j) and (j, k) blocks, never
    (i, k). A bond_count of one therefore covers the metal bonds and a
    bond_count of two additionally covers every angle involving a metal.

    :param connectivity_matrix:
        The connectivity matrix.
    :param source_atoms:
        The indices to walk out from, typically the metal centers.
    :param bond_count:
        The number of bonds to walk.

    :return:
        The tuple of the sorted pair list and the sorted atom list.
    """

    connectivity_matrix = np.asarray(connectivity_matrix)
    source_atoms = list(source_atoms)

    def neighbors(index):
        return set(np.where(connectivity_matrix[index])[0].tolist())

    visited = set(source_atoms)
    pairs = set()
    frontier = list(source_atoms)

    for _ in range(bond_count):
        next_frontier = []
        for index in frontier:
            for neighbor in neighbors(index):
                pairs.add((min(index, neighbor), max(index, neighbor)))
                if neighbor not in visited:
                    visited.add(neighbor)
                    next_frontier.append(neighbor)
        frontier = next_frontier

    pairs = sorted(pairs)
    atoms = sorted({index for pair in pairs for index in pair})

    return pairs, atoms


def get_metal_keys(forcefield, active_site):
    """
    Returns the bond and angle keys that involve a metal center.

    :param forcefield:
        The force field generator.
    :param active_site:
        The active site, for the indices of the metal centers.

    :return:
        The tuple of the bond key list and the angle key list.
    """

    metals = set(active_site['metal_indices'])

    bonds = [key for key in forcefield.bonds if metals & set(key)]
    angles = [key for key in forcefield.angles if metals & set(key)]

    return bonds, angles


def get_metal_impropers(forcefield, active_site):
    """
    Returns the improper keys that involve a metal center.

    Kept apart from get_metal_keys, whose two return values five callers
    unpack, and filtered to the metal the same way they are: every other
    improper of the site belongs to a residue the protein force field
    parameterizes itself, so transferring those would put a second copy of
    a term beside the one already there.

    :param forcefield:
        The force field generator.
    :param active_site:
        The active site, for the indices of the metal centers.

    :return:
        The improper key list.
    """

    metals = set(active_site['metal_indices'])

    return [key for key in forcefield.impropers if metals & set(key)]


def ligand_pairs(active_site):
    """
    The bonds inside the small molecules of an active site.

    :param active_site:
        The active site.

    :return:
        The bonded pairs, as sorted tuples.
    """

    matrix = np.asarray(active_site['connectivity_matrix'])

    return [(first, second) for ligand in active_site.get('ligands', [])
            for first in ligand['indices'] for second in ligand['indices']
            if first < second and matrix[first, second]]


def get_ligand_keys(forcefield, active_site):
    """
    Returns the keys of the terms inside the small molecules of a site. A
    term that also names a metal is a metal term and is not among them.

    :param forcefield:
        The force field generator.
    :param active_site:
        The active site.

    :return:
        The tuple of the bond, angle, dihedral and improper key lists.
    """

    members = [
        set(ligand['indices']) for ligand in active_site.get('ligands', [])
    ]

    return tuple([key for key in table if any(set(key) <= atoms
                                              for atoms in members)]
                 for table in (forcefield.bonds, forcefield.angles,
                               forcefield.dihedrals, forcefield.impropers))


def active_site_residues(binding_modes):
    """
    The residues the truncated active site holds.

    A residue is in the cluster when it coordinates a metal, when it is a
    small molecule within ligand_cutoff of one, or when include_residue asked
    for it, and out of it when remove_residue said so. Only the requests are
    stored; the membership itself is
    worked out here every time it is needed, so that a re-detection which
    gains or loses a contact cannot leave a stored set behind.

    :param binding_modes:
        The binding modes.

    :return:
        The residue indices, sorted.
    """

    residues = {ligand['res_index'] for ligand in binding_modes['ligands']}
    residues |= set(binding_modes.get('nearby_molecules', []))
    residues |= set(binding_modes.get('extra_residues', []))
    residues -= set(binding_modes.get('excluded_residues', []))

    return sorted(residues)


def known_variants(res_name):
    """
    The protonation variants OpenMM will accept for a residue.

    Modeller keeps them in hydrogens.xml and refuses anything else from
    deep inside addHydrogens, with a bare ValueError. Asking it what it
    knows before it is called turns that into an error naming the legal
    set, and keeps the check and the thing it guards from drifting apart.

    :param res_name:
        The residue name, as the topology has it.

    :return:
        The variant names, as a tuple. Empty for a residue whose
        protonation Modeller does not offer a choice about.
    """

    assert_msg_critical('openmm' in sys.modules,
                        'known_variants: openmm is required')

    mmapp.Modeller._loadStandardHydrogenDefinitions()
    spec = mmapp.Modeller._residueHydrogens.get(res_name)

    if spec is None:
        return ()

    return tuple(spec.variants)


def check_variant(residue, variant):
    """
    Checks that a protonation variant can be asked for and paid for.

    Two things have to hold, and they come from different places: OpenMM
    has to know how to build the variant, and the charge bookkeeping of
    the active site has to know what it is worth. A variant that passes
    one and not the other fails much later and much less clearly - either
    inside addHydrogens or on the cluster charge - so both are checked
    here.

    :param residue:
        The residue the variant is for.
    :param variant:
        The variant name.
    """

    label = residue_label(residue)
    legal = known_variants(residue.name)

    assert_msg_critical(
        len(legal) > 0, 'check_variant: '
        f'{label} has no protonation variants to choose between; OpenMM '
        'builds it one way only')

    assert_msg_critical(
        variant in legal, 'check_variant: '
        f'{variant} is not a protonation variant of {label}. The variants '
        f'OpenMM knows for {residue.name} are {list(legal)}')

    assert_msg_critical(
        variant in VARIANT_CHARGES, 'check_variant: no charge known for '
        f'variant {variant}, so the charge of the active site could not be '
        'counted. Add it to VARIANT_CHARGES')


def _forcefield_elements(forcefield):
    """
    Returns the element of every atom of a force field generator.

    The generator names its atoms after the element followed by a counter,
    and reads the element back out of that name when it writes an OpenMM
    XML, so the name is where the element of a loaded force field lives.

    :param forcefield:
        The force field generator.

    :return:
        The element symbols in atom order.
    """

    elements = []

    for atom in forcefield.atoms.values():
        element = ''
        for character in atom['name']:
            if character.isdigit():
                break
            element += character
        elements.append(element)

    return elements


def _check_forcefield(forcefield, active_site, source):
    """
    Checks that a force field describes the extracted active site.

    Its bonds and angles are keyed by plain atom indices, which fit any
    cluster of the same size, so a force field belonging to another site
    would otherwise be applied to this one without a word.

    :param forcefield:
        The force field generator.
    :param active_site:
        The active site, to validate against.
    :param source:
        Where the force field came from, for the message: a caller loading
        one of many folders needs to be told which of them is the bad one.
    """

    labels = list(active_site['molecule'].get_labels())
    elements = _forcefield_elements(forcefield)

    assert_msg_critical(
        len(elements) == len(labels),
        f'_check_forcefield: the force field of {source} has {len(elements)} '
        f'atoms but the geometry has {len(labels)}')

    assert_msg_critical(
        elements == labels,
        f'_check_forcefield: the elements of the force field of {source} do '
        'not match the geometry, so it describes a different structure')


def save_forcefield(filename, forcefield):
    """
    Writes a force field to a JSON file.

    Only the parameters are written: the atoms, the bonds, the angles, the
    dihedrals and the impropers, with the redistributed charges already
    sitting on the atoms. The geometry is not part of it, which is why
    load_forcefield reads the molecule back off the active site.

    :param filename:
        The name of the JSON file.
    :param forcefield:
        The force field generator to write.
    """

    MMForceFieldGenerator.save_forcefield_as_json(forcefield, str(filename))


def load_forcefield(filename):
    """
    Reads a force field back from a JSON file.

    The file carries the parameters alone: no molecule, and nothing that
    says which site they belong to. A caller that wants to write OpenMM
    files or minimize on it attaches the molecule itself, and one loading
    from a folder it did not write checks the pair with _check_forcefield
    first, as templates.build does. partial_charges is restored from the
    charges of the atoms, which are the redistributed ones that
    build_forcefield wrote.

    :param filename:
        The name of the JSON file.

    :return:
        The force field generator.
    """

    assert_msg_critical(
        Path(filename).is_file(),
        f'load_forcefield: forcefield file {filename} not found')

    forcefield = MMForceFieldGenerator.load_forcefield_from_json_file(
        str(filename))
    forcefield.partial_charges = np.array(
        [atom['charge'] for atom in forcefield.atoms.values()])

    return forcefield


def _bond_separation(bonded, first, second, limit):
    """
    How many bonds apart two atoms are, up to a limit.

    :param bonded:
        The neighbours of every atom index, as a dictionary of sets.
    :param first:
        One atom index.
    :param second:
        The other.
    :param limit:
        How many bonds out to look.

    :return:
        The number of bonds on the shortest path, or limit + 1 when there
        is none that short.
    """

    reached = {first}
    frontier = [first]
    for distance in range(1, limit + 1):
        frontier = [
            neighbour for atom in frontier
            for neighbour in bonded.get(atom, ()) if neighbour not in reached
        ]
        if not frontier:
            break
        if second in frontier:
            return distance
        reached.update(frontier)

    return limit + 1


def equivalent_sites(active_site):
    """
    The active site and every equivalent site of the same structure, which
    all take the parameters fitted for the first.

    :param active_site:
        The active site.

    :return:
        One active site dictionary per site, which differ only in the atoms
        of the topology they map to.
    """

    assert_msg_critical(
        not active_site.get('unmatched_sites'), 'equivalent_sites: the '
        f'structure also holds {active_site.get("unmatched_sites")}, which '
        'is not equivalent to the fitted site and would be left without '
        'parameters. Remove its residues with delete_residues')

    return [active_site] + [
        dict(active_site, atom_map=copy['atom_map'])
        for copy in active_site.get('copies', [])
    ]


def redistribute_cap_charges(active_site, partial_charges):
    """
    Moves the charge of the capping hydrogens onto the rest of the active site.

    The operation is idempotent: the caps end up at zero, so a second pass
    finds nothing left to move. Both build_forcefield and
    redistribute_charges apply it, and either may be handed charges that
    have already been through it.

    :param active_site:
        The active site, for the indices of the capping hydrogens.
    :param partial_charges:
        The charges fitted on the whole active site.

    :return:
        A copy of the charges with the caps emptied and their charge spread
        over the other atoms.
    """

    charges = np.array(partial_charges, dtype=float)
    caps = set(active_site['cap_indices'])
    rest = [index for index in range(charges.size) if index not in caps]

    assert_msg_critical(
        len(rest) > 0, 'redistribute_cap_charges: the active site '
        'is nothing but capping hydrogens')

    cap_charge = sum(charges[index] for index in caps)
    charges[list(caps)] = 0.0
    charges[rest] += cap_charge / len(rest)

    return charges


def backbone_charge_shift(charge_of, topology, active_site, partial_charges):
    """
    Works out how much charge the coordination region loses when the fitted
    charges replace the protein force field's own, and what each atom the
    active site does not cover has to take on to give it back.

    Kept apart from redistribute_backbone_charges because the same
    correction is applied in two places -- onto a built system, and into
    the residue templates of an OpenMM force field XML -- and a rule
    stated twice is a rule that drifts. Nothing here knows about a system:
    the caller looks the protein charges up and hands over the lookup.

    :param charge_of:
        A callable taking a topology atom index and returning the charge
        the protein force field gives that atom.
    :param topology:
        The protonated topology the active site was extracted from.
    :param active_site:
        The active site, for the map back to the topology.
    :param partial_charges:
        The active site charges, with the capping hydrogens already folded
        in.

    :return:
        A dictionary holding the charges the active site covers, keyed by
        topology index, the residues and atoms of the region they sit in,
        the atoms of it the site does not cover, and the shift each of
        those takes on.
    """

    charges = np.asarray(partial_charges)
    caps = set(active_site['cap_indices'])
    atom_map = active_site['atom_map']

    # the caps map to the alpha carbons they replaced, so they have to be
    # left out or CA would be counted as covered by the active site
    covered = {
        atom_map[index]: charges[index]
        for index in range(len(charges)) if index not in caps
    }

    # The atom map indexes the topology the active site was extracted
    # from. Handing over a different one - most easily by running
    # prepare_protein after the extraction rather than before it - silently
    # writes the active site charges onto whatever atoms happen to hold those
    # indices, so the elements are checked before anything is modified.
    atoms = list(topology.atoms())
    labels = active_site['molecule'].get_labels()
    site_of = _site_index_map(active_site)
    mismatched = [
        index for index in covered
        if index >= len(atoms) or atoms[index].element is None
        or atoms[index].element.symbol != labels[site_of[index]]
    ]

    assert_msg_critical(
        not mismatched, 'backbone_charge_shift: the '
        'atom map does not match this topology. Extract the active site '
        'from the same topology the system is built from; '
        'prepare_protein renumbers the atoms, so it must run first.')

    residue_indices = {atoms[index].residue.index for index in covered}
    region = [
        atom for residue in topology.residues()
        if residue.index in residue_indices for atom in residue.atoms()
    ]
    uncovered = [atom for atom in region if atom.index not in covered]

    total_before = sum(charge_of(atom.index) for atom in region)
    total_after = (sum(covered.values()) +
                   sum(charge_of(atom.index) for atom in uncovered))
    difference = total_before - total_after

    assert_msg_critical(
        len(uncovered) > 0 or abs(difference) < 1.0e-6,
        'backbone_charge_shift: the '
        f'coordination region is off by {difference:+.4f} e with no '
        'uncovered atom to absorb it')

    return {
        'covered': covered,
        'residue_indices': residue_indices,
        'region': region,
        'uncovered': uncovered,
        'shift': difference / len(uncovered) if uncovered else 0.0,
        'total_before': total_before,
        'total_after': total_after,
        'difference': difference,
    }


def d4_charges(active_site):
    """
    Returns D4 partial charges for the active site.

    The fallback wherever charges are wanted and none were fitted. They
    are cheap - a fraction of a millisecond - and they sum to the charge
    of the site exactly, but they are not RESP: on a binuclear zinc site
    they put about 0.3 e less on each metal. Good enough to relax a
    geometry on, and worth knowing about before they reach anything else,
    which is why QmParameterizer.d4_charges announces them and this does
    not.

    :param active_site:
        The active site.

    :return:
        The charges as an (N,) numpy array, capping hydrogens included.
    """

    molecule = active_site['molecule']

    return np.array(molecule.get_partial_charges(molecule.get_charge()))


def constrained_indices(active_site, constrain_capping_hydrogens):
    """
    Returns the active site indices held fixed during optimization.

    The beta carbons are always constrained: that is where the backbone
    actually holds the sidechain in place. The capping hydrogens merely
    stand in for the alpha carbons, and constraining them as well makes the
    truncated fragment rigid.

    :param active_site:
        The extracted active site.
    :param constrain_capping_hydrogens:
        Whether the capping hydrogens are frozen along with the beta carbons.

    :return:
        The sorted list of active site indices.
    """

    indices = set(active_site['beta_carbon_indices'])

    if constrain_capping_hydrogens:
        indices |= set(active_site['cap_indices'])

    return sorted(indices)


def freeze_constraints(frozen_indices):
    """
    Returns the geomeTRIC constraint the optimization is run under.

    What is frozen is what the fitted parameters end up describing, so it is
    worth being able to read it before paying for the optimization that uses
    it.

    :param frozen_indices:
        The zero-based active site indices to freeze, as constrained_indices
        returns them.

    :return:
        The constraint as geomeTRIC reads it, or None when nothing is frozen.
    """

    if len(frozen_indices) == 0:
        return None

    # geomeTRIC indexes atoms from one
    selection = ','.join(str(index + 1) for index in sorted(frozen_indices))

    return f'freeze xyz {selection}'
