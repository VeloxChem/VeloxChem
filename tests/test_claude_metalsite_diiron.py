"""
Iron sites, bound small molecules and repeated sites of the metal site force
field builder, on the metal site residues of PDB entry 4D02: a dimer with a
di-iron site in each copy, bridged by an oxygen atom and a phosphate.

No test runs QM. Hessians are made up, and the drivers are replaced where
their input is what is being tested.
"""

from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace
import json
import random
import sys

import numpy as np
import pytest

from veloxchem.errorhandler import VeloxChemError
from veloxchem.metalsite import ligands, openmmxml, qm, util
from veloxchem.metalsite.metalffmanager import MetalForceFieldManager
from veloxchem.metalsite.metalsiteffbuilder import MetalSiteForceFieldBuilder
from veloxchem.outputstream import OutputStream

mmapp = pytest.importorskip('openmm.app')
mm = pytest.importorskip('openmm')
unit = pytest.importorskip('openmm.unit')
pytest.importorskip('pdbfixer')
pytest.importorskip('rdkit')

DATA = Path(__file__).parent / 'data'
DIIRON = DATA / 'fe_site_4d02.cif'
DIZINC = DATA / 'zn_site_ECDDHH.pdb'

FMN = ('Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(CC(O)C(O)C(O)COP(=O)([O-])[O-])c2cc1C')

FERRIC = {'metal_charges': {'Fe': 3}, 'multiplicity': 11}
MIXED = {'metal_charges': {'FE602': 2, 'FE603': 3}, 'multiplicity': 10}
FERROUS = {'metal_charges': {'Fe': 2}, 'multiplicity': 9}


@pytest.fixture(autouse=True)
def _reproducible(monkeypatch):
    """
    Seeds the stream OpenMM places hydrogens from, and keeps a collected
    output stream from closing the capture of a later test.
    """

    random.seed(20251216)
    monkeypatch.setattr(OutputStream, 'close', lambda self: None)


def make_builder(folder, **settings):

    builder = MetalSiteForceFieldBuilder(ostream=OutputStream(None))
    builder.folder = str(folder)
    builder.prune_weak_bridge_bonds = False
    builder.do_qm_optimization = False
    builder.do_resp = False
    builder.basis_set_label = 'no-such-basis'

    for key, value in settings.items():
        setattr(builder, key, value)

    return builder


def diiron(folder, mm_opt=False, structure=DIIRON, site=None, **settings):

    settings = {
        **FERRIC, 'delete_residues': ['GOL', 'FMN', 'PO4606'],
        **settings
    }
    builder = make_builder(folder, **settings)
    builder.build_active_site(str(structure), mm_opt=mm_opt, site=site)

    return builder


def made_up_hessian(builder, seed=1):
    """
    A symmetric Hessian with a stiff spring along every pair the fit reads,
    so that every fitted force constant is positive.
    """

    active_site = builder.active_site
    coordinates = active_site['molecule'].get_coordinates_in_bohr()
    generator = np.random.default_rng(seed)
    n_atoms = len(coordinates)
    hessian = np.zeros((3 * n_atoms, 3 * n_atoms))

    pairs, _ = builder._qm().hessian_pairs(active_site)
    for first, second in pairs:
        axis = coordinates[second] - coordinates[first]
        axis /= np.linalg.norm(axis)
        block = -(0.1 + 0.1 * generator.random()) * np.outer(axis, axis)
        block -= 0.02 * np.eye(3)
        for i, j in ((first, second), (second, first)):
            hessian[3 * i:3 * i + 3, 3 * j:3 * j + 3] += block
            hessian[3 * i:3 * i + 3, 3 * i:3 * i + 3] -= block

    return hessian


def fitted(folder, **settings):

    builder = diiron(folder, **settings)
    builder.build_forcefield(hessian=made_up_hessian(builder))

    return builder


def bonded_metals(active_site, residue):
    """
    The metals each atom of a small molecule is bonded to, by atom index.
    """

    matrix = active_site['connectivity_matrix']
    ligand = next(entry for entry in active_site['ligands']
                  if entry['residue'] == residue)

    return {
        index: [metal for metal in active_site['metal_indices']
                if matrix[index, metal]]
        for index in ligand['indices']
    }


def hydrogen_parents(active_site, residue):
    """
    The atom names that carry the hydrogens of a small molecule.
    """

    matrix = active_site['connectivity_matrix']
    elements = active_site['molecule'].get_labels()
    ligand = next(entry for entry in active_site['ligands']
                  if entry['residue'] == residue)

    return [
        active_site['labels'][parent].split()[-1]
        for index in ligand['indices'] if elements[index] == 'H'
        for parent in np.where(matrix[index])[0]
    ]


class TestMetalState:

    def test_iron_needs_a_charge_and_a_spin(self, tmp_path):

        with pytest.raises(VeloxChemError, match='FE602.*must be given'):
            diiron(tmp_path, metal_charges=None)
        with pytest.raises(VeloxChemError, match='multiplicity'):
            diiron(tmp_path, multiplicity=None)

    def test_a_wrong_charge_or_label_is_refused(self, tmp_path):

        with pytest.raises(VeloxChemError, match='charge 4 is not supported'):
            diiron(tmp_path, metal_charges={'Fe': 4})
        with pytest.raises(VeloxChemError, match='FE999'):
            diiron(tmp_path, metal_charges={'Fe': 3, 'FE999': 2})

    def test_an_impossible_multiplicity_is_refused(self, tmp_path):

        with pytest.raises(VeloxChemError, match='multiplicity 10 is impossible'):
            diiron(tmp_path, multiplicity=10)

    def test_other_metals_are_still_refused(self, tmp_path):

        copper = tmp_path / 'cu.pdb'
        copper.write_text(DIZINC.read_text().replace('ZN', 'CU').replace(
            'Zn', 'Cu'))

        with pytest.raises(VeloxChemError, match='are supported'):
            make_builder(tmp_path).build_active_site(str(copper))

    @pytest.mark.parametrize('spins, multiplicity', [
        ({'FE602': 5, 'FE603': -5}, 1),
        ({'Fe': 5}, 11),
    ])
    def test_spins_set_the_multiplicity(self, tmp_path, spins, multiplicity):

        builder = diiron(tmp_path, multiplicity=None, metal_spins=spins)

        assert builder.active_site_molecule.get_multiplicity() == multiplicity
        assert len(builder.active_site['metal_spins']) == 2

    @pytest.mark.parametrize('spins, multiplicity, message', [
        ({'FE602': 5, 'FE603': -5}, 11, 'Set only one'),
        ({'FE602': 4, 'FE603': -5}, None, 'cannot have 4'),
        ({'FE602': 3, 'FE603': -5}, None, 'Swap all'),
        ({'FE602': 5}, None, 'FE603'),
    ])
    def test_contradicting_spins_are_refused(self, tmp_path, spins,
                                             multiplicity, message):

        with pytest.raises(VeloxChemError, match=message):
            diiron(tmp_path, multiplicity=multiplicity, metal_spins=spins)

    def test_the_state_survives_edits(self, tmp_path):

        builder = make_builder(tmp_path, multiplicity=3)
        builder.build_active_site(str(DIZINC), mm_opt=False)
        assert builder.active_site_molecule.get_multiplicity() == 3

        builder.update_protonation_state('187', 'HIE')
        assert builder.active_site_molecule.get_multiplicity() == 3
        builder.mm_optimize_active_site()
        assert builder.active_site_molecule.get_multiplicity() == 3

    def test_results_of_another_state_are_not_reused(self, tmp_path):

        builder = fitted(tmp_path)
        recorded = json.loads((tmp_path / util.RUN_STATE_FILE).read_text())
        assert recorded[util.HESSIAN_FILE]['multiplicity'] == 11
        assert recorded[util.HESSIAN_FILE]['ligands'] == {
            'O604': '[OH-]',
            'PO4605': 'OP(=O)([O-])[O-]'
        }

        same = diiron(tmp_path)
        same.build_forcefield()
        assert np.allclose(same.hessian, builder.hessian)

        other = diiron(tmp_path, **FERROUS)
        with pytest.raises(VeloxChemError, match='another state'):
            other.build_forcefield()

        # what is handed in is an instruction, not a guess about a folder
        other.build_forcefield(hessian=builder.hessian,
                               opt_geometry=builder.active_site_molecule,
                               partial_charges=builder.partial_charges)

    def test_a_folder_without_a_state_is_accepted(self, tmp_path):

        fitted(tmp_path)
        (tmp_path / util.RUN_STATE_FILE).unlink()

        builder = diiron(tmp_path)
        stream = OutputStream(sys.stdout)
        warnings = []
        stream.print_warning = warnings.append
        builder.ostream = stream
        builder.build_forcefield()

        assert any('cannot be checked' in line for line in warnings)

    def test_a_template_of_another_state_does_not_match(self, tmp_path):

        fitted(tmp_path / 'ferric', mm_opt=True)

        manager = MetalForceFieldManager(ostream=OutputStream(None))
        manager.load_template_from_folder(tmp_path / 'ferric',
                                          fallback='mm_opt')

        # an oxidation state that differs, with the same atoms
        other = diiron(tmp_path / 'ferrous', mm_opt=True, **FERROUS)
        assert not manager.compare_active_site(other, mm_opt=False)
        entry = manager._comparison['templates']['ferric']
        assert entry['status'] == 'state'

        same = diiron(tmp_path / 'same', mm_opt=True)
        manager.compare_active_site(same, mm_opt=False)
        entry = manager._comparison['templates']['ferric']
        assert entry['status'] == 'measured'


class TestSites:

    def test_long_chain_names_are_shortened(self, tmp_path):

        topology, positions = make_builder(
            tmp_path)._sites().load_and_prepare_protein(str(DIIRON))
        names = [chain.id for chain in topology.chains()]

        # one character each, which is what a PDB file can hold, and no repeats
        assert all(len(name) == 1 for name in names)
        assert len(set(names)) == len(names) == 2 * 9
        # the same atoms in the same places
        irons = [
            positions[atom.index] for atom in topology.atoms()
            if atom.element.symbol == 'Fe'
        ]
        assert np.allclose(irons[2], [36.212, 81.498, 66.137], atol=2.0e-3)

    def test_two_equivalent_sites(self, tmp_path):

        builder = diiron(tmp_path)
        modes = builder.binding_modes
        site = builder.active_site

        assert [len(names) for names in modes['sites']] == [2, 2]
        assert len(modes['metals']) == 2
        assert len(site['copies']) == 1
        assert site['copies'][0]['rmsd'] < 0.1
        assert site['unmatched_sites'] == []

        # every atom has a partner of the same element in the other chain
        atoms = list(builder.enzyme_topology.atoms())
        for index, other in site['copies'][0]['atom_map'].items():
            mine = atoms[site['atom_map'][index]]
            assert mine.element is atoms[other].element
            assert mine.name == atoms[other].name
            assert mine.residue.chain.id != atoms[other].residue.chain.id

    def test_the_other_site_gives_the_same_cluster(self, tmp_path):

        first = diiron(tmp_path / 'a').active_site
        second = diiron(tmp_path / 'b', site=1).active_site

        assert second['residues'] == first['residues']
        assert np.array_equal(first['connectivity_matrix'],
                              second['connectivity_matrix'])
        with pytest.raises(VeloxChemError, match='no site 2'):
            diiron(tmp_path / 'c', site=2)

    def test_sites_with_other_residue_numbers(self, tmp_path):
        """
        Without matching names the residues are paired by structure.
        """

        lines = []
        for line in DIIRON.read_text().splitlines():
            fields = line.split()
            if len(fields) == 26 and fields[23] == 'A-2':
                fields[21] = str(int(fields[21]) + 1000)
                line = ' '.join(fields)
            lines.append(line)
        renumbered = tmp_path / 'renumbered.cif'
        renumbered.write_text('\n'.join(lines) + '\n')

        builder = diiron(tmp_path / 'run',
                         structure=renumbered,
                         metal_charges={'Fe': 3},
                         delete_residues=['GOL', 'FMN', 'PO4606', 'PO41606'])

        site = builder.active_site
        assert site['unmatched_sites'] == []
        assert len(site['copies']) == 1
        assert site['copies'][0]['rmsd'] < 0.1

    def test_a_different_site_is_reported_and_stops_the_enzyme(self, tmp_path):

        # the second copy loses its bridging oxygen
        lines = [
            line for line in DIIRON.read_text().splitlines()
            if not (line.startswith('HETATM') and ' E-2 ' in line)
        ]
        changed = tmp_path / 'changed.cif'
        changed.write_text('\n'.join(lines) + '\n')

        builder = diiron(tmp_path / 'run', structure=changed)
        assert builder.active_site['copies'] == []
        assert len(builder.active_site['unmatched_sites']) == 1

        builder.build_forcefield(hessian=made_up_hessian(builder))
        with pytest.raises(VeloxChemError, match='not equivalent'):
            builder.create_enzyme_forcefield()

    def test_an_edit_reaches_every_copy(self, tmp_path):

        builder = diiron(tmp_path)
        builder.update_protonation_state('HIS84', 'HIP')

        assert len(builder.active_site['copies']) == 1
        names = [
            sum(atom.element.symbol == 'H' for atom in residue.atoms())
            for residue in builder.enzyme_topology.residues()
            if util.residue_label(residue) == 'HIS84'
        ]
        assert len(names) == 2 and names[0] == names[1]

    def test_zinc_is_still_one_site(self, tmp_path):

        builder = make_builder(tmp_path)
        builder.build_active_site(str(DIZINC), mm_opt=False)

        assert len(builder.binding_modes['sites']) == 1
        assert builder.active_site['copies'] == []
        assert builder.active_site['ligands'] == []


class TestLigands:

    @pytest.mark.parametrize('state, charge', [(FERRIC, 0), (MIXED, -1),
                                               (FERROUS, -2)])
    def test_the_cluster(self, tmp_path, state, charge):

        builder = diiron(tmp_path, **state)
        molecule = builder.active_site_molecule

        assert molecule.number_of_atoms() == 82
        assert molecule.get_charge() == charge
        assert builder.active_site['residues'] == [
            'HIS79', 'GLU81', 'ASP83', 'HIS84', 'HIS147', 'ASP166', 'HIS227',
            'O604', 'PO4605'
        ]

    def test_both_bridges_reach_both_irons(self, tmp_path):

        site = diiron(tmp_path).active_site

        oxygen = [metals for metals in bonded_metals(site, 'O604').values()
                  if metals]
        assert oxygen == [site['metal_indices']]

        phosphate = [metals for metals in bonded_metals(site, 'PO4605').values()
                     if metals]
        assert sorted(phosphate) == [[index] for index in site['metal_indices']]

        # six ligands each
        matrix = site['connectivity_matrix']
        assert [matrix[metal].sum() for metal in site['metal_indices']] == [6, 6]

    def test_small_molecules_are_kept_whole(self, tmp_path):

        site = diiron(tmp_path).active_site
        atoms = {
            index for ligand in site['ligands'] for index in ligand['indices']
        }

        assert len(atoms) == 2 + 6
        assert not atoms & set(site['cap_indices'])
        assert not atoms & set(site['beta_carbon_indices'])
        assert not atoms & set(util.constrained_indices(site, True))

    def test_hydrogens_point_away_from_the_metals(self, tmp_path):

        site = diiron(tmp_path).active_site
        coordinates = site['molecule'].get_coordinates_in_angstrom()
        elements = site['molecule'].get_labels()

        # O1 and O4 are the two that bind no metal, O4 is further away
        assert hydrogen_parents(site, 'PO4605') == ['O4']

        for ligand in site['ligands']:
            for index in ligand['indices']:
                if elements[index] != 'H':
                    continue
                distances = np.linalg.norm(coordinates - coordinates[index],
                                           axis=1)
                assert min(distances[metal]
                           for metal in site['metal_indices']) > 2.3
                assert 0.9 < np.sort(distances)[1] < 1.05
                assert np.sort(distances)[2] > 1.5

    def test_the_protonation_can_be_changed(self, tmp_path):

        builder = diiron(tmp_path)

        builder.update_protonation_state('O604', '[O-2]')
        assert builder.active_site_molecule.number_of_atoms() == 81
        assert builder.active_site_molecule.get_charge() == -1

        builder.update_protonation_state('PO4605',
                                         'OP(=O)([O-])[O-]',
                                         atoms=['O1'])
        assert builder.active_site_molecule.get_charge() == -1
        assert hydrogen_parents(builder.active_site, 'PO4605') == ['O1']
        assert len(builder.active_site['copies']) == 1

        builder.update_protonation_state('PO4605', '[O-]P(=O)([O-])[O-]')
        assert builder.active_site_molecule.number_of_atoms() == 80
        assert builder.active_site_molecule.get_charge() == -2

    def test_definitions_by_name_and_label(self, tmp_path):

        builder = diiron(tmp_path,
                         ligand_definitions={
                             'O': '[O-2]',
                             'PO4605': '[O-]P(=O)([O-])[O-]'
                         })

        assert builder.active_site_molecule.number_of_atoms() == 80
        assert builder.active_site_molecule.get_charge() == -2

    def test_an_unknown_or_wrong_definition_is_refused(self, tmp_path):

        with pytest.raises(VeloxChemError, match='does not match'):
            diiron(tmp_path, ligand_definitions={'PO4': 'OS(=O)(=O)[O-]'})
        with pytest.raises(VeloxChemError, match='cannot put'):
            diiron(tmp_path,
                   ligand_definitions={'PO4': ('OP(=O)([O-])[O-]', ['P'])})

        unknown = tmp_path / 'unknown.cif'
        unknown.write_text(DIIRON.read_text().replace('PO4', 'XYZ'))
        with pytest.raises(VeloxChemError, match=r"ligand_definitions\['XYZ'\]"):
            diiron(tmp_path / 'run',
                   structure=unknown,
                   delete_residues=['GOL', 'FMN', 'XYZ606'])

    def test_a_molecule_can_be_taken_out(self, tmp_path):

        builder = diiron(tmp_path)
        builder.remove_residue('PO4605')

        assert builder.active_site_molecule.number_of_atoms() == 76
        assert builder.active_site_molecule.get_charge() == 2
        assert len(builder.active_site['copies']) == 1

    def test_water_counts_only_when_bonded(self, tmp_path):

        near = ('HETATM 9001 O O . HOH X 6 . ? {} ? ? ? ? ? ? 901 HOH A O 1')
        text = DIIRON.read_text().rstrip('#\n')

        # 2.3 A and 3.3 A from iron 602, away from the other ligands
        iron = np.array([22.291, 57.386, 28.361])
        builder = diiron(tmp_path / 'reference')
        site = builder.active_site
        others = site['molecule'].get_coordinates_in_angstrom()[2:]
        directions = np.random.default_rng(0).normal(size=(2000, 3))
        directions /= np.linalg.norm(directions, axis=1)[:, None]

        for distance, atoms in ((2.3, 85), (3.3, 82)):
            spots = iron + distance * directions
            clear = [
                np.min(np.linalg.norm(others - spot, axis=1)) for spot in spots
            ]
            spot = spots[int(np.argmax(clear))]
            structure = tmp_path / f'water_{atoms}.cif'
            structure.write_text(
                text + '\n' + near.format(' '.join(f'{x:.3f}' for x in spot) +
                                          ' 1.00 20.00') + '\n#\n')
            built = diiron(tmp_path / f'run_{atoms}', structure=structure)
            assert built.active_site_molecule.number_of_atoms() == atoms

    def test_a_free_molecule_with_a_definition(self):
        """
        The ligand module on its own: FMN has rings, carbons and hydroxyls.
        """

        structure = mmapp.PDBxFile(str(DIIRON))
        positions = np.array(structure.positions.value_in_unit(unit.angstrom))
        residue = next(entry for entry in structure.topology.residues()
                       if entry.name == 'FMN')

        description = ligands.describe_ligand(residue, positions, FMN, [])

        assert description['charge'] == -2
        assert len(description['hydrogens']) == 19
        assert len(description['bonds']) == 33

    def test_the_fit_covers_the_ligand_terms(self, tmp_path):

        builder = diiron(tmp_path)
        site = builder.active_site
        pairs, _ = builder._qm().hessian_pairs(site)
        assert set(util.ligand_pairs(site)) <= set(pairs)
        assert len(util.ligand_pairs(site)) == 1 + 5

        forcefield = builder.build_forcefield(hessian=made_up_hessian(builder))
        bonds, angles, _, _ = util.get_ligand_keys(forcefield, site)
        assert len(bonds) == 6 and len(angles) == 7
        for key in bonds:
            assert forcefield.bonds[key]['comment'] == util.FITTED_COMMENT
            assert forcefield.bonds[key]['force_constant'] > 0.0

        builder = diiron(tmp_path / 'off', fit_ligand_terms=False)
        forcefield = builder.build_forcefield(hessian=made_up_hessian(builder))
        assert all(forcefield.bonds[key]['comment'] != util.FITTED_COMMENT
                   for key in bonds)

    def test_the_crude_relaxation_keeps_the_site_together(self, tmp_path):

        before = diiron(tmp_path / 'a').active_site
        after = diiron(tmp_path / 'b', mm_opt=True).active_site

        matrix = before['connectivity_matrix']
        distances = [
            np.linalg.norm(
                site['molecule'].get_coordinates_in_angstrom()[:, None] -
                site['molecule'].get_coordinates_in_angstrom()[None, :],
                axis=2) for site in (before, after)
        ]
        metals = before['metal_indices']
        bonded = np.argwhere(matrix[metals])
        for metal, other in bonded:
            moved = distances[1][metals[metal], other]
            assert abs(moved - distances[0][metals[metal], other]) < 0.5


class TestEnzyme:

    @staticmethod
    def system_of(builder):

        result = builder.create_enzyme_forcefield()
        xml = Path(builder.folder) / openmmxml.SITE_XML_FILE
        forcefield = mmapp.ForceField(*builder.protein_forcefield_files,
                                      str(xml))

        return result, forcefield.createSystem(result['topology'])

    @staticmethod
    def charges_of(system):

        force = next(entry for entry in system.getForces()
                     if isinstance(entry, mm.NonbondedForce))

        return [
            force.getParticleParameters(index)[0].value_in_unit(
                unit.elementary_charge)
            for index in range(force.getNumParticles())
        ], [
            force.getParticleParameters(index)[1:]
            for index in range(force.getNumParticles())
        ]

    @pytest.mark.parametrize('state', [FERRIC, MIXED, FERROUS])
    def test_the_charge_is_a_whole_number(self, tmp_path, state):

        builder = fitted(tmp_path, **state)
        result, system = self.system_of(builder)
        charges, _ = self.charges_of(system)

        # every residue of the fixture belongs to one of the two sites, and the
        # backbone and the chain ends add up to nothing
        cluster = builder.active_site_molecule.get_charge()
        assert sum(charges) == pytest.approx(2 * cluster, abs=1.0e-4)

        # the correction must not move a charge onto the backbone that comes
        # from the name of the iron residue rather than from its state
        assert abs(result['backbone_shift']) < 0.05

    def test_the_charge_correction_is_idempotent(self, tmp_path):
        """
        A corrected system holds the right charge, so correcting it again
        must not move anything.
        """

        builder = fitted(tmp_path)
        system, topology = builder.create_enzyme_system()
        before, _ = self.charges_of(system)

        for site in util.equivalent_sites(builder.active_site):
            builder._enzyme().redistribute_charges(system, topology, site,
                                                   builder.partial_charges)
        after, _ = self.charges_of(system)

        assert np.allclose(before, after, atol=1.0e-9)

    def test_both_sites_get_the_same_terms(self, tmp_path):

        builder = fitted(tmp_path)
        result, system = self.system_of(builder)
        sites = [
            residue for residue in result['topology'].residues()
            if residue.name == openmmxml.SITE_RESIDUE_NAME
        ]
        assert len(sites) == 2

        names = [[atom.name for atom in site.atoms()] for site in sites]
        assert names[0] == names[1]
        assert len(names[0]) == 82 - 7

        place = {
            atom.index: (number, atom.name)
            for number, site in enumerate(sites) for atom in site.atoms()
        }
        terms = ([], [])
        for force in system.getForces():
            kind = type(force).__name__
            if kind == 'HarmonicBondForce':
                entries = [(force.getBondParameters(i), 2)
                           for i in range(force.getNumBonds())]
            elif kind == 'HarmonicAngleForce':
                entries = [(force.getAngleParameters(i), 3)
                           for i in range(force.getNumAngles())]
            elif kind == 'PeriodicTorsionForce':
                entries = [(force.getTorsionParameters(i), 4)
                           for i in range(force.getNumTorsions())]
            else:
                continue
            for values, count in entries:
                if not all(index in place for index in values[:count]):
                    continue
                number = place[values[0]][0]
                terms[number].append(
                    (kind, tuple(place[index][1] for index in values[:count]),
                     tuple(round(float(value._value), 6)
                           if hasattr(value, '_value') else value
                           for value in values[count:])))

        assert len(terms[0]) > 100
        assert sorted(terms[0]) == sorted(terms[1])

        charges, others = self.charges_of(system)
        for first, second in zip(*[list(site.atoms()) for site in sites]):
            assert charges[first.index] == charges[second.index]
            assert others[first.index] == others[second.index]

    def test_no_bond_of_the_small_molecules_is_missing(self, tmp_path):

        builder = fitted(tmp_path)
        result, system = self.system_of(builder)
        force = next(entry for entry in system.getForces()
                     if isinstance(entry, mm.HarmonicBondForce))
        described = {
            frozenset(force.getBondParameters(i)[:2])
            for i in range(force.getNumBonds())
        }
        constrained = {
            frozenset(system.getConstraintParameters(i)[:2])
            for i in range(system.getNumConstraints())
        }

        for bond in result['topology'].bonds():
            pair = frozenset((bond.atom1.index, bond.atom2.index))
            assert pair in described or pair in constrained

    @pytest.mark.parametrize('state, types', [
        (FERRIC, ['Fe3+', 'Fe3+']),
        (MIXED, ['Fe2+', 'Fe3+']),
        (FERROUS, ['Fe2+', 'Fe2+']),
    ])
    def test_the_iron_type_follows_the_charge(self, tmp_path, state, types):

        builder = fitted(tmp_path, **state)
        result = builder.create_enzyme_forcefield()
        site = next(template for template in result['templates']
                    if template['residue_name'] == openmmxml.SITE_RESIDUE_NAME)

        assert [entry[1].split('-')[-1] for entry in site['atoms'][:2]] == types

    def test_the_two_routes_agree(self, tmp_path):
        """
        The injected system and the one from the XML have the same energy
        terms; only the exclusions of the metal bonds differ on purpose.
        """

        builder = fitted(tmp_path)
        injected, _ = builder.create_enzyme_system()
        result, system = self.system_of(builder)

        mine, _ = self.charges_of(injected)
        theirs, _ = self.charges_of(system)
        assert sorted(np.round(mine, 5)) == sorted(np.round(theirs, 5))

        def energies(built, topology, positions):
            for number, force in enumerate(built.getForces()):
                force.setForceGroup(number)
            context = mm.Context(built, mm.VerletIntegrator(0.001),
                                 mm.Platform.getPlatformByName('Reference'))
            context.setPositions(np.array(positions) * unit.angstrom)
            return {
                type(force).__name__: context.getState(
                    getEnergy=True,
                    groups={number}).getPotentialEnergy().value_in_unit(
                        unit.kilojoule_per_mole)
                for number, force in enumerate(built.getForces())
            }

        first = energies(injected, builder.enzyme_topology,
                         builder.enzyme_positions)
        second = energies(system, result['topology'], result['positions'])
        for name in ('HarmonicBondForce', 'HarmonicAngleForce',
                     'PeriodicTorsionForce'):
            assert first[name] == pytest.approx(second[name], rel=1.0e-6)

    def test_the_files_load_again(self, tmp_path):

        builder = fitted(tmp_path)
        builder.create_enzyme_forcefield()

        pdb = mmapp.PDBFile(str(tmp_path / openmmxml.SITE_TOPOLOGY_FILE))
        forcefield = mmapp.ForceField(
            *builder.protein_forcefield_files,
            str(tmp_path / openmmxml.SITE_XML_FILE))
        system = forcefield.createSystem(pdb.topology)
        charges, _ = self.charges_of(system)

        assert sum(charges) == pytest.approx(round(sum(charges)), abs=1.0e-4)

    def test_missing_parameters_are_named_early(self, tmp_path):

        builder = make_builder(tmp_path, **FERRIC)
        warnings = []
        stream = OutputStream(None)
        stream.print_warning = warnings.append
        builder.ostream = stream
        builder.build_active_site(str(DIIRON), mm_opt=False)

        found = [line for line in warnings if 'No force field' in line]
        assert len(found) == 1
        assert all(name in found[0]
                   for name in ('FMN482', 'GOL609', 'GOL610', 'PO4606'))

    def test_a_force_field_for_fmn(self, tmp_path):

        builder = diiron(tmp_path,
                         delete_residues=['GOL', 'PO4606'],
                         ligand_definitions={'FMN': FMN})
        assert builder.active_site_molecule.number_of_atoms() == 82

        # D4 charges here; a production run uses RESP
        path = builder.create_ligand_forcefield('FMN')
        assert path in builder.protein_forcefield_files

        builder.build_forcefield(hessian=made_up_hessian(builder))
        _, system = self.system_of(builder)
        charges, _ = self.charges_of(system)
        assert sum(charges) == pytest.approx(round(sum(charges)), abs=1.0e-3)


class TestSpinInput:

    @pytest.fixture
    def drivers(self, monkeypatch):
        """
        Replaces every driver by one that records its input.
        """

        calls = []

        class FakeScf:

            scf_type = 'unrestricted'

            def __init__(self, *args):
                self.ostream = OutputStream(None)
                self.guess_unpaired_electrons = ''
                self.solvation_model = None
                self.xcfun = None
                self.scf_results = {}

            def compute(self, molecule, basis):
                calls.append((self.scf_type, self.xcfun, basis,
                              self.guess_unpaired_electrons))
                self.scf_results = {'of': 'this run'}

        class FakeRestricted(FakeScf):

            scf_type = 'restricted'

        class FakeHessian:

            def __init__(self, scf_driver):
                self.ostream = OutputStream(None)

            def compute(self, molecule, basis):
                size = 3 * molecule.number_of_atoms()
                self.hessian = np.zeros((size, size))

        class FakeResp:

            def __init__(self, *args):
                self.ostream = OutputStream(None)

            def compute(self, molecule, basis=None, scf_results=None):
                calls.append(('resp', basis, scf_results))
                return np.zeros(molecule.number_of_atoms())

        monkeypatch.setattr(qm, 'ScfUnrestrictedDriver', FakeScf)
        monkeypatch.setattr(qm, 'ScfRestrictedDriver', FakeRestricted)
        monkeypatch.setattr(qm, 'ScfHessianDriver', FakeHessian)
        monkeypatch.setattr(qm, 'RespChargesDriver', FakeResp)
        monkeypatch.setattr(qm.MolecularBasis, 'read',
                            lambda molecule, label, *args, **kwargs: label)

        return SimpleNamespace(calls=calls, Restricted=FakeRestricted)

    def antiparallel(self, folder, **settings):

        return diiron(folder,
                      multiplicity=None,
                      metal_spins={
                          'FE602': 5,
                          'FE603': -5
                      },
                      do_resp=True,
                      **settings)

    def test_antiparallel_spins_reach_every_driver(self, tmp_path, drivers):

        builder = self.antiparallel(tmp_path)
        builder.calculate_hessian()
        builder.calculate_partial_charges()

        assert drivers.calls == [
            ('unrestricted', 'PBE0', 'no-such-basis', '1(5),2(-5)'),
            ('unrestricted', None, '6-31g*', '1(5),2(-5)'),
            ('resp', '6-31g*', {'of': 'this run'}),
        ]

    def test_parallel_spins_leave_resp_to_itself(self, tmp_path, drivers):

        builder = diiron(tmp_path, do_resp=True)
        builder.calculate_hessian()
        builder.calculate_partial_charges()

        assert drivers.calls == [('unrestricted', 'PBE0', 'no-such-basis', ''),
                                 ('resp', None, None)]

    def test_the_optimization_can_start_from_another_state(
            self, tmp_path, monkeypatch):
        """
        The geometry is taken over, the charge and spin are not.
        """

        parallel = diiron(tmp_path / 'parallel')
        moved = parallel.active_site_molecule
        shifted = moved.get_coordinates_in_angstrom() + [0.0, 0.0, 0.01]
        start = tmp_path / 'start.xyz'
        start.write_text('\n'.join(
            [str(len(shifted)), ''] + [
                f'{label} {x:.10f} {y:.10f} {z:.10f}'
                for label, (x, y, z) in zip(moved.get_labels(), shifted)
            ]) + '\n')
        seen = []

        def optimize(qm_shell, active_site):
            seen.append(active_site['molecule'])
            return active_site['molecule'], {}

        monkeypatch.setattr(qm.QmParameterizer, 'optimize_active_site',
                            optimize)
        builder = self.antiparallel(tmp_path / 'antiparallel')
        builder.optimize_geometry(start_geometry=str(start))

        assert np.allclose(seen[0].get_coordinates_in_angstrom(), shifted,
                           atol=1.0e-6)
        assert seen[0].get_multiplicity() == 1
        assert seen[0].get_charge() == 0

    def test_a_given_restricted_driver_is_refused(self, tmp_path, drivers):

        builder = self.antiparallel(tmp_path, scf_drv=drivers.Restricted())

        with pytest.raises(VeloxChemError, match='unrestricted SCF driver'):
            builder.calculate_hessian()

    def test_the_spin_state_is_read_off_the_scf(self, tmp_path, monkeypatch):
        """
        Two orbitals on each of two irons, with a surplus of one alpha
        electron on the first and of one beta electron on the second.
        """

        builder = self.antiparallel(tmp_path)
        overlap = np.eye(4)
        overlap[0, 1] = overlap[1, 0] = 0.2
        alpha = np.diag([1.0, 0.0, 0.0, 0.0])
        beta = np.diag([0.0, 0.0, 1.0, 0.0])
        results = {
            'scf_energy': -2.5,
            'scf_type': 'unrestricted',
            'S': overlap,
            'D_alpha': alpha,
            'D_beta': beta,
        }
        driver = SimpleNamespace(scf_results=results,
                                 compute_s2=lambda *args: 1.0)
        monkeypatch.setattr(
            qm, 'VisualizationDriver', lambda *args: SimpleNamespace(
                map_atom_to_atomic_orbitals=lambda *a: [[0, 1], [2, 3]]))

        warnings = []
        stream = OutputStream(None)
        stream.print_warning = warnings.append
        builder.ostream = stream
        site = deepcopy(builder.active_site)
        summary = builder._qm().summarize_scf(driver, site['molecule'], None,
                                              site)

        assert summary == {
            'scf_energy': -2.5,
            's2': 1.0,
            'metal_spin_populations': [1.0, -1.0]
        }
        # one electron instead of five is not the requested state
        assert len(warnings) == 1 and '+5, -5' in warnings[0]
