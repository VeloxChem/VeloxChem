"""Working script: build a graphite electrode system and, optionally, run the solvation FEP.

Same steps as prepare-system.ipynb, with the graphite built on its own first:

  1. solute force field   VeloxChem MMForceFieldGenerator from SMILES or xyz (RESP, GAFF2;
                          solute_multiplicity for radicals), or an existing solute.pdb + solute.xml
  2. graphite             graphite_builder.GraphiteBuilder: the carbon electrode only
  3. solvent              VeloxChem SolvationBuilder, packed around graphite + solute
                          (pure water unless an electrolyte is given)
  4. OpenMM system        solute.xml + graphite terms + water/ion force field + uniform field
  5. minimise + short MD  starting structure for the FEP, at fixed volume (or z-NPT with
                          md.pressure_coupling='z', as water_4V); with md.report_ps,
                          initial.pdb + trajectory.dcd + observables.csv (MDOutput, as water_4V)
  6. files                system.xml, system.pdb, solute.pdb, solute.xml, metadata.json
  7. FEP                  SolvationFepDriver.compute_solvation_from_openmm_files(...)

Edit CONFIG below, or put any of its keys in a JSON file:

    python build_system.py                 # CONFIG as written
    python build_system.py my_run.json     # CONFIG updated with my_run.json

Adsorption of a (charged) solute = two FEPs in the same slab box, the solute held by a
flat-bottom window on its height above the top layer: restraint {'leg': 'surface'} and
{'leg': 'mid'}; then
    python build_system.py --adsorption runs/surface runs/mid
gives K_ads and dG_ads (system_tools.adsorption_free_energy). The SolvationFEP driver applies
no ion corrections (raw PME result), so the bulk reference (system='bulk_reference': solute
in a cubic water box) is uncorrected too; drivers with ion_corrections use 'none' for slab
runs and 'auto' with SPC/E for the bulk reference.

Differences from the notebook: no barostat (fixed volume; a barostat with a field is
wrong on GPU), and no absolute-position restraint (the solute is placed at height_nm).
"""
from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

import numpy as np
from openmm import unit

from . import system_tools as T  # noqa: E402
from .system_tools import GraphiteBuilder  # noqa: E402
from ..environment import get_data_path  # noqa: E402

CONFIG = dict(
    output='runs/example',
    system='electrode',            # or 'bulk_reference': the solute in a cubic box, no graphite
    bulk_box_nm=5.0,               # edge of the bulk-reference box
    # 1. solute: a folder with solute.pdb + solute.xml, or SMILES / xyz (+ charge for xyz)
    solute_dir=str(get_data_path() / 'electrode' / 'examples' / '14a'),
    solute_smiles=None,
    solute_xyz=None,
    solute_charge=0,
    solute_multiplicity=None,      # for SMILES / xyz; None: 1 for an even electron count, 2 for odd
                                   # (a radical, e.g. a reduced ester); open shells get UHF RESP
    # 2. graphite (GraphiteBuilder arguments) and optional surface features
    graphite=dict(carbon_set='wu_aluru', layers=3, lateral_nm=[5.0, 5.0], stacking='AB',
                  orientation='armchair_x', mobility='frozen'),
    surface=dict(step=None,        # e.g. {'edge': 'zigzag', 'keep_fraction': 0.5}
                 defects=None,     # e.g. {'vacancies': 1, 'stone_wales': 1}
                 groups=None,      # e.g. {'carboxylate': 2, 'epoxide': 1}
                 seed=1),
    # 3. solvent
    electrolyte=None,              # None: pure water; {'KOH': 1.0}: 1 mol/kg KOH;
                                   # {'H2SO4': 3.39}: 3.39 mol/kg H2SO4 as H3O+ + HSO4- (= 3 M)
    counterion='K',                # added only to neutralise a charged solute / surface
                                   # (an acid electrolyte neutralises with its own H3O+/HSO4-)
    box_z_nm=7.0,
    # lateral box from the solute (as run_interface_sweep.py --padding-nm in interface_water_voltage_4V):
    # side = solute diameter + 2 * padding_nm, rounded UP to whole graphite cells; replaces
    # graphite.lateral_nm (and bulk_box_nm for the bulk reference). None: use lateral_nm as given.
    # padding_diameter_nm: use this diameter instead of the solute's own (one box for several species).
    padding_nm=None,
    padding_diameter_nm=None,
    liquid_density=997.0,         # kg/m3; calibrate once per campaign (calibrate=True)
    calibrate=False,
    height_nm=0.40,                # solute COM above the top carbon layer
    solute_xy_nm=None,             # lateral position (default: box centre)
    flip=False,
    # starting orientation (slab systems): None = flat, ring plane parallel to the sheet; or
    #   {'flip': True, 'spin_deg': 90}            upside down, turned 90 deg in the plane
    #   {'tilt_deg': 90, 'bay': 'up'}             edge-on, N atoms pointing away from the sheet
    # (tilt is a turn about the molecule's long axis; raise height_nm for tilted starts)
    orientation=None,
    # solute atom indices (xyz order) of the ring that defines the molecular plane, for a
    # molecule with a side chain on one face: placement puts the ring centre at height_nm with
    # the chain up, and the tilt, ring height (observables, pre-FEP MD) use these atoms.
    # None: the plane of all heavy atoms, placed by the COM (planar molecules).
    plane_atoms=None,
    # solute atom indices (xyz order) that mark the 'bay' edge for orientation['bay'] (edge-on
    # starts: 'up' = these atoms' edge points into the liquid). None: the N atoms (phenanthroline
    # bay). 14a: the CH2-COO- arm, because its two imidazole N sit on the long axis.
    bay_atoms=None,
    seed=1,
    # adsorption legs: None (no restraint), or a flat-bottom window on the solute COM height h
    # above the top layer, on in every FEP window:
    #   {'leg': 'surface', 'h_min': 0.0, 'h_max': 0.8, 'k': 2000}   (nm, kJ/mol/nm^2)
    #   {'leg': 'mid', 'half_width': 0.15, 'k': 2000}               (placed and held mid-liquid)
    # 'release_after_prep': True (desorption runs, z-NPT only): the window holds the solute
    # during minimisation and the nvt_ps preparation, then its k is set to 0 and the production
    # MD (observables frame 0 on) is free; no FEP.
    # oxidise_after_prep={'solute_dir': ...} (with release_after_prep): at the release the solute's
    # nonbonded parameters switch to that force field (vertical oxidation on the surface, 14a -> 14a_ox)
    # and the counterion(s) nearest the liquid mid-plane are switched off to keep the box neutral.
    restraint=None,
    liquid_density_from=None,      # calibration.json of a calibration run: overrides liquid_density
    calibration=dict(bulk_box_nm=4.0, bulk_equil_ps=200, bulk_frames=100, bulk_stride=250,
                     iterations=3, tol=0.005, equil_ps=100, frames=50, stride=500),
    cutoff_nm=1.0,                 # LJ/PME real-space cutoff (Wu-Aluru fitted with 1.2 nm)
    switch_nm=0.9,
    # 4. field along +z in V/nm (E > 0: top face anode-like, bottom face cathode-like)
    field_V_per_nm=0.0,
    # 5. minimisation + MD before the FEP
    md=dict(minimize=True, steps=10000, timestep_fs=2.0, platform=None,
            report_ps=10.0,            # trajectory.dcd + observables.csv every 10 ps (None: off)
            dcd_ps=None,               # trajectory.dcd interval if longer (a multiple of report_ps)
            # None: fixed volume throughout. 'z': as the water_4V sweeps, x/y fixed and z free
            # at 1 bar during production MD and in every FEP window, after nvt_ps at fixed
            # volume and an optional high-pressure/temperature stage (hpht); the slab is made
            # one rigid molecule at z = 0 and the field energy is checked under z scaling.
            pressure_coupling=None, pressure_bar=1.0, barostat_frequency=25, nvt_ps=1000.0,
            hpht=None,                 # e.g. {'ps': 4000, 'pressure_bar': 1000, 'temperature_k': 500}
            # FEP windows after z-NPT MD: 'fixed' = fixed volume at the last MD box, or 'z' =
            # keep the z barostat in every window, as the water_4V sweeps did. Both are exact:
            # the SolvationFEP driver re-evaluates each snapshot in its own box
            fep_windows='fixed'),
    # 7. FEP (SolvationFepDriver settings)
    fep=dict(run=False, num_steps=50000, num_snapshots=500, save_trajectory_xtc=True,
             save_system_xml=True, platform=None),
)


def set_solute_multiplicity(mol, multiplicity=None):
    """Sets the solute's spin multiplicity: the given one, or the lowest one for its electron
    count (1 for an even number of electrons, 2 for odd). Molecule.check_multiplicity checks it."""
    if multiplicity is None:
        multiplicity = 1 if mol.number_of_electrons() % 2 == 0 else 2
    mol.set_multiplicity(int(multiplicity))
    if int(multiplicity) < 1 or not mol.check_multiplicity():
        raise ValueError(f'solute multiplicity {multiplicity} does not fit {mol.number_of_electrons()} electrons '
                         f'(charge {mol.get_charge():g})')
    return mol.get_multiplicity()


def solute_files(cfg, out):
    """Step 1: solute.pdb + solute.xml, from solute_dir or generated with MMForceFieldGenerator.
    Generated files (out/solute_ff) are reused only for the same SMILES or xyz, charge and
    multiplicity, as recorded in solute_ff/solute_input.json."""
    if cfg.get('solute_dir'):
        d = Path(cfg['solute_dir'])
        return d / 'solute.pdb', d / 'solute.xml'
    import hashlib
    import veloxchem as vlx
    if cfg.get('solute_smiles'):
        mol = vlx.Molecule.read_smiles(cfg['solute_smiles'])
        source = dict(smiles=cfg['solute_smiles'])
    elif cfg.get('solute_xyz'):
        mol = vlx.Molecule.read_xyz_file(cfg['solute_xyz'])
        mol.set_charge(cfg.get('solute_charge', 0))
        source = dict(xyz_sha256=hashlib.sha256(Path(cfg['solute_xyz']).read_bytes()).hexdigest())
    else:
        raise ValueError('give solute_dir, solute_smiles or solute_xyz')
    set_solute_multiplicity(mol, cfg.get('solute_multiplicity'))
    record = dict(source, charge=float(mol.get_charge()), multiplicity=int(mol.get_multiplicity()))
    stem = Path(out) / 'solute_ff' / 'solute'
    record_file = stem.parent / 'solute_input.json'
    if stem.with_suffix('.xml').exists():
        if record_file.exists() and json.loads(record_file.read_text()) != record:
            raise ValueError(f'{stem.parent} was generated for {record_file.read_text().strip()}, not for '
                             f'{json.dumps(record)}: remove it or use another output folder')
        return stem.with_suffix('.pdb'), stem.with_suffix('.xml')
    stem.parent.mkdir(parents=True, exist_ok=True)
    ff = vlx.MMForceFieldGenerator()
    ff.create_topology(mol)                  # GAFF2 + RESP (HF/6-31G*, UHF if open-shell), as in the notebook
    ff.write_openmm_files(str(stem), T.SOLUTE_RESNAME)
    record_file.write_text(json.dumps(record, indent=1))
    return stem.with_suffix('.pdb'), stem.with_suffix('.xml')


def solute_diameter_nm(solute_pdb):
    """2 x the largest atom distance from the (unweighted) centroid, H included: the same measure
    as run_interface_sweep.py in interface_water_voltage_4V."""
    from openmm.app import PDBFile
    xyz = np.asarray(PDBFile(str(solute_pdb)).getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    return 2.0 * float(np.linalg.norm(xyz - xyz.mean(axis=0), axis=1).max())


def apply_padding(cfg, solute_pdb, bulk):
    """padding_nm set: lateral box (or the bulk cube) = diameter + 2 * padding, whole graphite
    cells, rounded up. Changes cfg in place; returns the record for metadata (None if unset)."""
    pad = cfg.get('padding_nm')
    if pad is None:
        return None
    if pad < 0:
        raise ValueError('padding_nm must be >= 0')
    diameter = cfg.get('padding_diameter_nm') or solute_diameter_nm(solute_pdb)
    side = diameter + 2.0 * pad
    rec = dict(padding_nm=pad, diameter_nm=round(diameter, 4),
               diameter_source='padding_diameter_nm' if cfg.get('padding_diameter_nm') else 'solute')
    if bulk:
        cfg['bulk_box_nm'] = side
        rec['bulk_box_nm'] = side
    else:
        from .graphite.graphite import padded_lateral_nm
        g = dict(cfg['graphite'])
        rec['lateral_nm_requested'] = g.get('lateral_nm')
        g['lateral_nm'] = padded_lateral_nm(side, side, orientation=g.get('orientation', 'armchair_x'))
        cfg['graphite'] = g
        rec['lateral_nm'] = [round(v, 5) for v in g['lateral_nm']]
    print(f"padding {pad} nm around a {diameter:.3f} nm solute: "
          + (f"bulk box {side:.3f} nm" if bulk else f"lateral box {rec['lateral_nm']} nm"))
    return rec


def make_graphite(cfg):
    """Step 2: the carbon electrode, with its optional surface features."""
    gb = GraphiteBuilder(**cfg['graphite'])
    s = cfg.get('surface') or {}
    if s.get('step'):
        gb.add_step(**s['step'])
    if s.get('defects'):
        gb.add_defects(seed=s.get('seed'), **s['defects'])
    if s.get('groups'):
        gb.add_groups(s['groups'], seed=s.get('seed'))
    if s.get('face_charge_uC_cm2') is not None:          # constant-charge electrode: [top, bottom] or top
        fc = s['face_charge_uC_cm2']
        fc = list(fc) if isinstance(fc, (list, tuple)) else [fc, None]
        gb.set_face_charge(*fc)
    return gb


def solute_orientation(cfg, solute_pdb, solute_xml):
    """Step 2b: the solute's starting orientation above the sheet -> (flip, rotation or None),
    as place_solute applies them to the plane frame (x long axis, z ring normal)."""
    o = cfg.get('orientation') or {}
    flip = bool(o.get('flip', cfg.get('flip', False)))
    tilt, spin = np.radians(o.get('tilt_deg', 0.0)), np.radians(o.get('spin_deg', 0.0))
    if o.get('bay') and tilt:
        _, xyz, mass, _, labels = T._read_solute(str(solute_pdb), str(solute_xml))
        x = T.plane_frame(xyz, mass, cfg.get('plane_atoms'))
        if flip:
            x[:, 1:] *= -1
        n_atoms = list(cfg.get('bay_atoms') or [i for i, e in enumerate(labels) if e == 'N'])
        if not n_atoms:
            raise ValueError("orientation 'bay' needs N atoms (or bay_atoms) in the solute")
        if abs(x[n_atoms, 1].mean()) < 0.05:
            raise ValueError(f"orientation 'bay': the bay atoms sit on the long axis (y = "
                             f"{x[n_atoms, 1].mean():+.3f} nm); give bay_atoms off the axis")
        if (x[n_atoms, 1].mean() > 0) != (o['bay'] == 'up'):   # +tilt about x sends +y up
            tilt = -tilt
    if not tilt and not spin:
        return flip, None
    c, s = np.cos(tilt), np.sin(tilt)
    rx = np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
    c, s = np.cos(spin), np.sin(spin)
    rz = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    return flip, rz @ rx


def electrolyte(cfg):
    """Step 3: species and proportions for SolvationBuilder.custom_solvate."""
    e = cfg.get('electrolyte')
    if not e:
        return T.pure_water()
    if set(e) == {'KOH'}:
        return T.koh_mixture(e['KOH'])
    if set(e) == {'H2SO4'}:
        return T.h2so4_mixture(e['H2SO4'])
    if set(e) == {'species', 'proportions'}:
        return list(e['species']), list(e['proportions'])
    if set(e) == {'phosphate'}:                 # None: the pH 12.3 buffer; or {'HPO4':, 'PO4':, 'OH':} mol/kg
        return T.phosphate_mixture(e['phosphate'])
    raise ValueError("electrolyte: None, {'KOH': molality}, {'H2SO4': molality}, {'phosphate': None|dict} or "
                     "{'species': [...], 'proportions': [...]}")


def leg_window(cfg, graphite):
    """Solute placement height and flat-bottom window for the restraint leg (or none)."""
    r = cfg.get('restraint')
    if not r:
        return cfg['height_nm'], None
    k = float(r.get('k', 2000.0))
    if r['leg'] == 'surface':
        return cfg['height_nm'], dict(leg='surface', lo=float(r.get('h_min', 0.0)),
                                      hi=float(r.get('h_max', 0.8)), k=k)
    if r['leg'] == 'mid':
        # restraint.h_center (nm above the top layer) moves the window off the mid-plane
        # (2026-12-01 mid-height control: the mid leg must not depend on where in the bulk it sits)
        h_mid = float(r['h_center']) if r.get('h_center') is not None else 0.5 * (cfg['box_z_nm'] - graphite.thickness)
        w = float(r.get('half_width', 0.15))
        return h_mid, dict(leg='mid', lo=h_mid - w, hi=h_mid + w, k=k)
    raise ValueError("restraint leg must be 'surface' or 'mid'")


CONTACT_NM = 0.35                   # contact cutoff, as in the water_4V sweep


class MDOutput:
    """water_4V-style record of the pre-FEP MD, written into the leg folder:

      initial.pdb       the minimised start (frame 0)
      trajectory.dcd    all atoms, unwrapped, one frame per report interval (frames 1, 2, ...)
      observables.csv   one row per frame, starting with frame 0:
                        step, time; potential energy with the field term split out (its own
                        force group), kinetic energy, temperature; box and field x Lz;
                        solute COM z, height above the top layer, ring-plane tilt to z and
                        reorientation since frame 0; closest heavy atom to the top layer and
                        heavy atoms within 0.35 nm of it; water O, cation-centre and anion-O
                        atoms within 0.35 nm of solute heavy atoms; water O between the solute
                        and the sheet (within 0.5 nm laterally of the COM); the same distances
                        to the bottom face (the periodic image below the slab: for a free
                        solute, which may adsorb on either face)
    dcd_every: trajectory.dcd interval in steps (a multiple of every; default every).
    The final frame is system.pdb (the FEP start)."""

    def __init__(self, es, sim, out, every, timestep_fs, dcd_every=None, plane_atoms=None):
        from openmm import app
        self.es, self.sim, self.every, self.dt_fs = es, sim, int(every), float(timestep_fs)
        self.dcd_every = int(dcd_every or every)
        n = es.system.getNumParticles()
        mass = np.array([es.system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(n)])
        idx = es.indices
        self.solute = np.array(idx['solute'], int)
        self.m_solute = mass[self.solute]
        self.heavy = self.solute[self.m_solute > 2.0]
        # ring atoms of a side-chain molecule: the plane (tilt) and an extra ring_height column
        self.ring = self.solute[np.asarray(plane_atoms, int)] if plane_atoms is not None else None
        self.m_ring = mass[self.ring] if self.ring is not None else None
        self.plane = self.ring if self.ring is not None else self.heavy
        self.top = np.array(idx.get('top_layer') or [], int)
        self.bottom = np.array(idx.get('bottom_layer') or [], int)
        anion = np.array(idx.get('anion') or [], int)
        anion_o = anion[(mass[anion] > 15.0) & (mass[anion] < 17.0)] if len(anion) else anion
        self.partners = dict(water_oxygen=np.array(idx.get('water_O') or [], int),
                             cation_center=np.array(idx.get('cation_center') or [], int),
                             anion_oxygen=anion_o if len(anion_o) else np.array(idx.get('anion_center') or [], int))
        self.field_group = es.metadata.get('force_groups', {}).get('field')
        self.E = es.metadata['field']['V_per_nm']
        import openmm as mm
        dof = 3 * int((mass > 0).sum()) - es.system.getNumConstraints()
        if any(isinstance(f, mm.CMMotionRemover) for f in es.system.getForces()):
            dof -= 3
        self.dof = dof
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        state = sim.context.getState(getPositions=True)
        x0 = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        with open(out / 'initial.pdb', 'w') as fh:
            app.PDBFile.writeFile(sim.topology, x0 * unit.nanometer, fh)
        self.normal0 = self._normal(x0)
        self.reporter = app.DCDReporter(str(out / 'trajectory.dcd'), self.dcd_every, enforcePeriodicBox=False)
        sim.reporters.append(self.reporter)
        self.fh = open(out / 'observables.csv', 'w')
        self.header = False
        self.box_z = []

    def _normal(self, x):
        h = x[self.plane]
        return np.linalg.svd(h - h.mean(0), full_matrices=False)[2][-1]

    @staticmethod
    def _contacts(a, b, box, cut):
        if not len(b):
            return 0
        d = b[None, :, :] - a[:, None, :]
        d -= box * np.round(d / box)
        return int(((d ** 2).sum(-1) <= cut * cut).any(0).sum())

    def record(self):
        sim = self.sim
        st = sim.context.getState(getPositions=True, getEnergy=True)
        x = st.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        box = np.diag(st.getPeriodicBoxVectors(asNumpy=True).value_in_unit(unit.nanometer))
        pot = st.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        kin = st.getKineticEnergy().value_in_unit(unit.kilojoule_per_mole)
        fe = (sim.context.getState(getEnergy=True, groups={self.field_group}).getPotentialEnergy()
              .value_in_unit(unit.kilojoule_per_mole) if self.field_group is not None else 0.0)
        if not (np.isfinite(x).all() and np.isfinite(pot + kin)):
            raise RuntimeError('non-finite coordinates or energy during the pre-FEP MD')
        self.box_z.append(float(box[2]))
        com = (x[self.solute] * self.m_solute[:, None]).sum(0) / self.m_solute.sum()
        n = self._normal(x)
        row = dict(step=sim.currentStep, time_ns=sim.currentStep * self.dt_fs / 1e6,
                   potential_energy_kJ_mol=pot, field_energy_kJ_mol=fe,
                   potential_energy_without_field_kJ_mol=pot - fe, kinetic_energy_kJ_mol=kin,
                   temperature_K=2 * kin / (self.dof * 0.00831446261815324),
                   box_x_nm=box[0], box_y_nm=box[1], box_z_nm=box[2], box_voltage_V=self.E * box[2],
                   solute_com_z_nm=float(com[2] % box[2]),
                   # unwrapped lateral COM (2026-11-26: sliding / 2D diffusion on the surface); the
                   # context positions are continuous, so displacements need no unwrapping
                   solute_com_x_nm=float(com[0]), solute_com_y_nm=float(com[1]),
                   plane_tilt_to_z_deg=float(np.degrees(np.arccos(min(1.0, abs(n[2]))))),
                   plane_reorientation_deg=float(np.degrees(np.arccos(min(1.0, abs(n @ self.normal0))))))
        if len(self.top):
            ztop = x[self.top, 2].mean()
            dz = x[self.heavy, 2] - ztop
            w = self.partners['water_oxygen']
            lat = x[w, :2] - com[:2]
            lat -= box[:2] * np.round(lat / box[:2])
            below = (x[w, 2] > ztop) & (x[w, 2] < com[2]) & ((lat ** 2).sum(1) < 0.25)
            if self.ring is not None:
                row['ring_height_nm'] = float((x[self.ring, 2] * self.m_ring).sum() / self.m_ring.sum() - ztop)
            row.update(solute_height_nm=float(com[2] - ztop), solute_min_plane_distance_nm=float(dz.min()),
                       solute_heavy_plane_contacts=int((dz <= CONTACT_NM).sum()),
                       water_oxygen_between_solute_and_sheet=int(below.sum()))
        else:
            row.update(solute_height_nm='', solute_min_plane_distance_nm='', solute_heavy_plane_contacts='',
                       water_oxygen_between_solute_and_sheet='')
        if len(self.bottom):       # bottom face: below the liquid, at z = Lz - t/2 (mod Lz)
            zbot = float(np.mod(x[self.bottom, 2].mean(), box[2]))
            zc = float(com[2] % box[2])
            hz = np.mod(x[self.heavy, 2], box[2])
            w = self.partners['water_oxygen']
            wz = np.mod(x[w, 2], box[2])
            lat = x[w, :2] - com[:2]
            lat -= box[:2] * np.round(lat / box[:2])
            above = (wz < zbot) & (wz > zc) & ((lat ** 2).sum(1) < 0.25)
            if self.ring is not None:
                zr = float(np.mod((x[self.ring, 2] * self.m_ring).sum() / self.m_ring.sum(), box[2]))
                row['ring_height_bottom_nm'] = zbot - zr
            row.update(solute_height_bottom_nm=zbot - zc, solute_min_bottom_distance_nm=float((zbot - hz).min()),
                       solute_heavy_bottom_contacts=int(((zbot - hz) <= CONTACT_NM).sum()),
                       water_oxygen_between_solute_and_bottom=int(above.sum()))
        for k, ii in self.partners.items():
            row[f'{k}_contacts'] = self._contacts(x[self.heavy], x[ii], box, CONTACT_NM) if len(ii) else ''
        if not self.header:
            self.fh.write(','.join(row) + '\n')
            self.header = True
        self.fh.write(','.join(f'{v:.6g}' if isinstance(v, float) else str(v) for v in row.values()) + '\n')
        self.fh.flush()

    def close(self):
        if self.reporter in self.sim.reporters:
            self.sim.reporters.remove(self.reporter)
        self.fh.close()


def solute_heights(es, sim, steps, every=100, bin_nm=0.05, output=None, lz_range=1.0, plane_atoms=None):
    """Solute COM height above the top layer, sampled during MD (window check), and the
    cation/anion centre density along z (per nm^3, cell z) in the first and second half of
    the run: with an electrolyte and a field, the second half should match the first once
    the double layers have formed. Also the tilt of the solute's ring plane (angle between
    its normal and z: 0 flat, 90 edge-on). With plane_atoms (ring atoms of a side-chain molecule)
    the tilt uses the ring alone and the ring-centre heights are returned too.
    Returns (heights, profiles or None, tilts, ring heights or None)."""
    idx = es.indices
    m = np.array([es.system.getParticleMass(i)._value for i in idx['solute']])
    heavy = [i for i, mi in zip(idx['solute'], m) if mi > 2.0]
    ring = None if plane_atoms is None else np.asarray(idx['solute'])[np.asarray(plane_atoms, int)]
    m_ring = None if ring is None else m[np.asarray(plane_atoms, int)]
    plane = heavy if ring is None else ring
    tilts, ring_hs = [], []
    ions = {k: idx[k] for k in ('cation_center', 'anion_center') if idx.get(k)}
    lx, ly, lz = es.metadata['box_nm']
    edges = np.arange(0.0, lz * lz_range + bin_nm, bin_nm)    # lz_range > 1 when z may grow
    hist = {k: np.zeros((2, len(edges) - 1)) for k in ions}
    n = max(1, steps // every)
    hs = []
    for f in range(n):
        sim.step(every)
        if output and sim.currentStep % output.every == 0:
            output.record()
        x = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        hs.append(float((x[idx['solute'], 2] * m).sum() / m.sum() - x[idx['top_layer'], 2].mean()))
        if ring is not None:
            ring_hs.append(float((x[ring, 2] * m_ring).sum() / m_ring.sum() - x[idx['top_layer'], 2].mean()))
        normal = np.linalg.svd(x[plane] - x[plane].mean(0))[2][-1]
        tilts.append(float(np.degrees(np.arccos(min(1.0, abs(normal[2]))))))
        for k, ii in ions.items():
            zi = x[ii, 2] if lz_range > 1 else np.mod(x[ii, 2], lz)    # the liquid never wraps in z
            hist[k][int(2 * f >= n)] += np.histogram(zi, bins=edges)[0]
    if not ions:
        return np.array(hs), None, np.array(tilts), (np.array(ring_hs) if ring is not None else None)
    frames = np.array([n - n // 2, max(n // 2, 1)])      # frames in the first and second half
    prof = {k: (h / (frames[:, None] * lx * ly * bin_nm)).round(4).tolist() for k, h in hist.items()}
    return np.array(hs), dict(z_nm=(0.5 * (edges[1:] + edges[:-1])).round(4).tolist(), bin_nm=bin_nm,
                              halves='[first half, second half] of the pre-FEP MD', **prof), np.array(tilts), \
        (np.array(ring_hs) if ring is not None else None)


def equilibrate_z_npt(sim, md, out, seed=1, temperature=298.15):
    """water_4V preparation before z-NPT production: nvt_ps at fixed volume (barostat
    frequency 0), then the z barostat on; optional hpht stage (raised pressure and temperature,
    then back to pressure_bar and 298.15 K with new velocities). Logs equilibration.csv and
    hpht.csv; production time starts at 0 afterwards."""
    import openmm as mm
    from openmm import app
    dt = md.get('timestep_fs', 2.0)
    every = max(1, round(md.get('report_ps', 10.0) * 1000 / dt))
    baro = [f for f in sim.system.getForces() if isinstance(f, mm.MonteCarloAnisotropicBarostat)]
    if len(baro) != 1:
        raise RuntimeError('z-NPT preparation needs exactly one z barostat')
    baro = baro[0]

    def run(name, steps):
        with open(Path(out) / f'{name}.csv', 'w') as fh:
            r = app.StateDataReporter(fh, every, step=True, time=True, potentialEnergy=True,
                                      temperature=True, volume=True, density=True, separator=',')
            sim.reporters.append(r)
            try:
                sim.step(steps)
            finally:
                sim.reporters.remove(r)

    log = {}
    nvt = round(md.get('nvt_ps', 1000.0) * 1000 / dt)
    if nvt:
        print(f'z-NPT preparation: {nvt:,} steps at fixed volume', flush=True)
        run('equilibration', nvt)
    log['nvt_ps'] = nvt * dt / 1000
    baro.setFrequency(int(md.get('barostat_frequency', 25)))
    sim.context.reinitialize(preserveState=True)
    p0 = float(md.get('pressure_bar', 1.0))
    pz, tk = mm.MonteCarloAnisotropicBarostat.PressureZ(), mm.MonteCarloAnisotropicBarostat.Temperature()
    sim.context.setParameter(pz, p0)
    h = md.get('hpht') or {}
    if h.get('ps'):
        steps = round(h['ps'] * 1000 / dt)
        ph, th = float(h.get('pressure_bar', 1000.0)), float(h.get('temperature_k', 500.0))
        print(f'high-pressure/temperature z-NPT: {steps:,} steps at {ph:g} bar, {th:g} K', flush=True)
        sim.context.setParameter(pz, ph)
        sim.context.setParameter(tk, th)
        sim.integrator.setTemperature(th * unit.kelvin)
        run('hpht', steps)
        sim.context.setParameter(pz, p0)
        sim.context.setParameter(tk, temperature)
        sim.integrator.setTemperature(temperature * unit.kelvin)
        sim.context.setVelocitiesToTemperature(temperature * unit.kelvin, seed)
        log.update(hpht_ps=steps * dt / 1000, hpht_pressure_bar=ph, hpht_temperature_k=th)
    sim.currentStep = 0
    sim.context.setTime(0.0)
    lz = sim.context.getState().getPeriodicBoxVectors()[2][2].value_in_unit(unit.nanometer)
    log.update(pressure_bar=p0, barostat_frequency=baro.getFrequency(), box_z_after_preparation_nm=lz)
    print(f'z-NPT preparation done: box z {lz:.3f} nm; ' + (f'production at {p0:g} bar, z free' if baro.getFrequency()
          else 'barostat_frequency 0: production at FIXED VOLUME'), flush=True)
    return log


def ghost_solute(es):
    """Pure-liquid reference (cfg ghost_solute: true; 2026-11-16, Wang 2025 phi0_H2O): the
    builder needs a solute, so a neutral one is built and then switched off: zero charges
    and LJ epsilon (NonbondedForce particles and its exceptions), removed from the field
    force. It keeps its mass and bonded terms, so it is an intact molecule that interacts
    with nothing (it still counts in the kinetic degrees of freedom).

    A charged solute (2026-11-27, electrolyte-only calibration run 'calib'): the |q| monovalent
    ions of the opposite sign nearest the liquid mid-plane (cell z; slab centred on 0) are switched
    off as well (charge, LJ epsilon, mass 0, field force), as oxidise() does, so the box stays
    neutral and the electrolyte keeps the cation:anion ratio of the salt (KOH: K+ = OH-)."""
    import openmm as mm
    nb = T.nonbonded_force(es.system)
    sol = set(es.indices.get('solute') or [])
    q0 = 0.0
    for i in sol:
        q, sig, eps = nb.getParticleParameters(i)
        q0 += q.value_in_unit(mm.unit.elementary_charge)
        nb.setParticleParameters(i, 0.0, sig, 0.0)
    ions = []
    if abs(q0) > 1e-6:
        n = int(round(abs(q0)))
        if abs(abs(q0) - n) > 1e-3:
            raise ValueError(f'ghost_solute: solute charge {q0:+.4f} e is not an integer')
        pool = list(es.indices.get('cation' if q0 < 0 else 'anion') or [])
        pool = [i for i in pool if abs(nb.getParticleParameters(i)[0].value_in_unit(mm.unit.elementary_charge)
                                       + np.sign(q0)) < 1e-3]          # monovalent, opposite sign
        if len(pool) < n:
            raise ValueError(f'ghost_solute: solute charge {q0:+.0f} e but only {len(pool)} counter-ions')
        x = np.asarray(es.positions, float)
        lz = float(es.metadata['box_nm'][2])
        zc = np.mod(x[pool, 2], lz)
        ions = [int(pool[k]) for k in np.argsort(np.abs(zc - 0.5 * lz))[:n]]
        for i in ions:
            q, sig, eps = nb.getParticleParameters(i)
            nb.setParticleParameters(i, 0.0, sig, 0.0)
            es.system.setParticleMass(i, 0.0)
    total = sum(nb.getParticleParameters(i)[0].value_in_unit(mm.unit.elementary_charge)
                for i in range(es.system.getNumParticles()))
    if abs(total) > 1e-4:
        raise ValueError(f'ghost_solute: box charge {total:+.4f} e after switching off')
    sol_or_ion = sol | set(ions)
    n_ex = 0
    for k in range(nb.getNumExceptions()):
        i, j, qq, sig, eps = nb.getExceptionParameters(k)
        if i in sol or j in sol:
            nb.setExceptionParameters(k, i, j, 0.0, sig, 0.0); n_ex += 1
    for f in es.system.getForces():
        if isinstance(f, mm.CustomExternalForce) and f.getName() == T.FIELD_FORCE_NAME:
            for k in range(f.getNumParticles()):
                i, par = f.getParticleParameters(k)
                if i in sol_or_ion:
                    f.setParticleParameters(k, i, [0.0])
    es.metadata['ghost_solute'] = dict(n_atoms=len(sol), exceptions_zeroed=n_ex, solute_charge_e=round(q0, 4),
                                       ghost_counterions=ions)
    print(f'ghost solute: {len(sol)} atoms, {n_ex} exceptions switched off (pure-liquid reference)'
          + (f'; solute charge {q0:+.0f} e, counter-ion(s) {ions} switched off too' if ions else ''))
    return es


def ghost_counterions(es):
    """Switch off the neutralising counterion(s) (cfg ghost_counterion: true; 2026-11-16, user:
    charged solute in water without a mobile ion). The builder must add one to pass its
    neutrality check; here its charge and LJ epsilon are set to 0 in NonbondedForce, it is
    removed from the field force and given zero mass (it stays put and interacts with
    nothing). The box then carries the solute's net charge; OpenMM PME treats that with a
    uniform neutralising background (no force on any particle). Only for pure water, where
    the counterion is the only ion ('anion' or 'cation' indices)."""
    import openmm as mm
    nb = T.nonbonded_force(es.system)
    ions = list(es.indices.get('anion') or []) + list(es.indices.get('cation') or [])
    if not ions or len(ions) > 4:
        raise ValueError(f'ghost_counterion: expected 1-4 counterion atoms, found {len(ions)}')
    q0 = 0.0
    for i in ions:
        q, sig, eps = nb.getParticleParameters(i)
        q0 += q.value_in_unit(mm.unit.elementary_charge)
        nb.setParticleParameters(i, 0.0, sig, 0.0)
        es.system.setParticleMass(i, 0.0)
    for f in es.system.getForces():
        if isinstance(f, mm.CustomExternalForce) and f.getName() == T.FIELD_FORCE_NAME:
            for k in range(f.getNumParticles()):
                i, par = f.getParticleParameters(k)
                if i in ions:
                    f.setParticleParameters(k, i, [0.0])
    es.metadata['ghost_counterions'] = dict(indices=ions, charge_removed_e=q0,
                                            net_charge_e=-q0, note='PME uniform background')
    print(f'ghost counterion(s) {ions}: charge {q0:+.3f} e switched off; box net charge {-q0:+.3f} e')
    return es


def charge_slab(es, cfg):
    """Symmetric constant-charge electrode (cfg charged_slab = {'e_per_face': n}; 2026-12-01
    fixed-charge reference for the uniform-field model). The two OUTER carbon layers (top_layer,
    bottom_layer) each carry +n e (or -n e for n < 0), spread evenly over their atoms; the inner
    layers stay neutral. By symmetry the field inside the slab is zero, so both faces are the same
    kind of electrode (anode-like for n > 0) with sigma = n / area, and no applied field is used.

    Neutrality: 2|n| monovalent liquid ions of the same sign as the slab charge, those nearest the
    liquid mid-plane, are switched off (charge, LJ epsilon, mass 0), as ghost_solute does; the
    liquid then holds 2n excess counter-charge, which goes to the two double layers. Raise the
    electrolyte molality by the same number of ion pairs (make_configs) so the bulk stays at the
    target concentration. Intra-slab 1-4 Coulomb pairs stay excluded (their charge products are
    left at 0: a constant of order q_C^2, no force on the liquid)."""
    import openmm as mm
    spec = cfg['charged_slab']
    n = int(spec['e_per_face'])
    if n == 0:
        return es
    if float(cfg.get('field_V_per_nm') or 0.0) != 0.0:
        raise ValueError('charged_slab: use field_V_per_nm 0 (the slab charge replaces the field)')
    nb = T.nonbonded_force(es.system)
    faces = {'top_layer': list(es.indices['top_layer']), 'bottom_layer': list(es.indices['bottom_layer'])}
    q_c = n / len(faces['top_layer'])
    if len(faces['bottom_layer']) != len(faces['top_layer']):
        raise ValueError('charged_slab: top and bottom layers differ in size')
    for idx in faces.values():
        for i in idx:
            q, sig, eps = nb.getParticleParameters(i)
            if abs(q.value_in_unit(mm.unit.elementary_charge)) > 1e-12:
                raise ValueError('charged_slab: carbon already charged')
            nb.setParticleParameters(i, q_c, sig, eps)
    # switch off 2|n| ions with the slab's sign (cations for a positive slab)
    pool = list(es.indices.get('cation' if n > 0 else 'anion') or [])
    sign = 1.0 if n > 0 else -1.0
    pool = [i for i in pool if abs(nb.getParticleParameters(i)[0].value_in_unit(mm.unit.elementary_charge) - sign) < 1e-3]
    need = 2 * abs(n)
    if len(pool) < need:
        raise ValueError(f'charged_slab: need {need} ions to switch off, only {len(pool)}')
    x = np.asarray(es.positions, float)
    lz = float(es.metadata['box_nm'][2])
    zc = np.mod(x[pool, 2], lz)
    ions = [int(pool[k]) for k in np.argsort(np.abs(zc - 0.5 * lz))[:need]]
    for i in ions:
        q, sig, eps = nb.getParticleParameters(i)
        nb.setParticleParameters(i, 0.0, sig, 0.0)
        es.system.setParticleMass(i, 0.0)
    for f in es.system.getForces():
        if isinstance(f, mm.CustomExternalForce) and f.getName() == T.FIELD_FORCE_NAME:
            for k in range(f.getNumParticles()):
                i, par = f.getParticleParameters(k)
                if i in ions:
                    f.setParticleParameters(k, i, [0.0])
    total = sum(nb.getParticleParameters(i)[0].value_in_unit(mm.unit.elementary_charge)
                for i in range(es.system.getNumParticles()))
    if abs(total) > 1e-4:
        raise ValueError(f'charged_slab: box charge {total:+.4f} e')
    area = float(es.metadata['box_nm'][0] * es.metadata['box_nm'][1])
    sigma = n / area * 16.0218
    es.metadata['charged_slab'] = dict(e_per_face=n, q_per_carbon_e=q_c, atoms_per_face=len(faces['top_layer']),
                                       sigma_uC_cm2=sigma, ghost_ions=ions,
                                       note='outer layers charged equally; inner layers neutral; no field')
    print(f'charged slab: {n:+d} e on each outer layer ({q_c:+.5f} e per carbon, sigma {sigma:+.3f} uC/cm2 per face); '
          f'{need} liquid ions switched off for neutrality', flush=True)
    return es


WINDOW_FORCE_NAME = 'solute height window'


def release_window(es, sim):
    """Desorption runs (restraint.release_after_prep): switch the surface window off (k = 0)
    after the restrained preparation, in the running context and in es.system (so system.xml
    records it). The force stays in place with k = 0, so force indices do not change."""
    done = 0
    for system, ctx in ((sim.system, sim.context), (es.system, None)):
        forces = [f for f in system.getForces() if f.getName() == WINDOW_FORCE_NAME]
        if len(forces) != 1:
            raise RuntimeError(f'release_after_prep: expected one {WINDOW_FORCE_NAME!r} force, found {len(forces)}')
        f = forces[0]
        groups, (k, lo, hi) = f.getBondParameters(0)
        f.setBondParameters(0, groups, [0.0, lo, hi])
        if ctx is not None:
            f.updateParametersInContext(ctx)
            done += 1
    e = sim.context.getState(getEnergy=True, groups={T.FORCE_GROUPS['restraint']}).getPotentialEnergy()
    e = e.value_in_unit(unit.kilojoule_per_mole)
    if done != 1 or abs(e) > 1e-6:
        raise RuntimeError(f'release_after_prep: window not released (restraint energy {e:g} kJ/mol)')
    print(f'surface window released (k {k:g} -> 0) after the preparation: production MD is unrestrained', flush=True)
    return dict(released_after='z-NPT preparation (nvt_ps at fixed volume)', k_before=float(k),
                lo_nm=float(lo), hi_nm=float(hi))


def solute_nonbonded(solute_dir):
    """Per-atom (q e, sigma nm, epsilon kJ/mol) and element of the solute force field in
    solute_dir (solute.pdb + solute.xml), in pdb atom order."""
    from openmm import app
    d = Path(solute_dir)
    pdb = app.PDBFile(str(d / 'solute.pdb'))
    solo = app.ForceField(str(d / 'solute.xml')).createSystem(pdb.topology, nonbondedMethod=app.NoCutoff)
    nb = T.nonbonded_force(solo)      # keep solo referenced: a force of a freed System reads as empty
    par = [nb.getParticleParameters(i) for i in range(nb.getNumParticles())]
    return ([(q.value_in_unit(unit.elementary_charge), s.value_in_unit(unit.nanometer),
              e.value_in_unit(unit.kilojoule_per_mole)) for q, s, e in par],
            [a.element.symbol for a in pdb.topology.atoms()])


def oxidise(es, sim, ox):
    """Vertical oxidation on the surface (cfg oxidise_after_prep = {'solute_dir': ...}; oxidation
    run, 2026-11-25, user: 14a is oxidised on the surface, then see whether and how it moves away).

    At the end of the restrained preparation the solute's nonbonded parameters (charges, LJ and
    the scaled 1-4 pairs) switch to those of the force field in ox['solute_dir'] (14a -> 14a_ox,
    -3 -> -2) while water, ions and double layer are still arranged for the old state. Bonded
    terms stay those of the old solute (same atoms and connectivity; 14a vs 14a_ox DFT bond
    lengths differ by 0.01 A rms, at most 0.04 A). The electron goes to the electrode, which this model
    cannot charge, so the box is kept neutral by switching off the counterion(s) nearest the
    liquid mid-plane, far from both double layers: charge and LJ epsilon 0, field term 0, mass 0
    (it stays put and interacts with nothing), as ghost_counterions does. Applied to the running
    context (reinitialised, state preserved) and to es.system (system.xml)."""
    import openmm as mm
    new, elements = solute_nonbonded(ox['solute_dir'])
    sol = list(es.indices['solute'])
    atoms = list(es.topology.atoms())
    if len(new) != len(sol) or [atoms[i].element.symbol for i in sol] != elements:
        raise ValueError(f"oxidise: {ox['solute_dir']} does not match the solute atoms (count or order)")
    nb0 = T.nonbonded_force(es.system)
    old = {i: tuple(v.value_in_unit(u) for v, u in zip(nb0.getParticleParameters(i), (
        unit.elementary_charge, unit.nanometer, unit.kilojoule_per_mole))) for i in sol}
    newp = dict(zip(sol, new))
    dq = sum(v[0] for v in new) - sum(v[0] for v in old.values())
    n_ghost = int(round(dq))
    if abs(dq - n_ghost) > 1e-3 or n_ghost < 1:
        raise ValueError(f'oxidise: charge change {dq:+.4f} e; expected a positive integer (oxidation)')
    # scale factors of the solute's 1-4 pairs, measured from the existing exceptions
    sset = set(sol)
    qs, es_ = [], []
    for k in range(nb0.getNumExceptions()):
        i, j, qq, sg, ep = nb0.getExceptionParameters(k)
        if i in sset and j in sset:
            qq, ep = qq.value_in_unit(unit.elementary_charge ** 2), ep.value_in_unit(unit.kilojoule_per_mole)
            if qq != 0.0 and old[i][0] * old[j][0] != 0.0:
                qs.append(qq / (old[i][0] * old[j][0]))
            if ep != 0.0 and old[i][2] * old[j][2] > 0.0:
                es_.append(ep / np.sqrt(old[i][2] * old[j][2]))
    q14, e14 = float(np.median(qs)), float(np.median(es_))
    if np.ptp(qs) > 1e-4 or np.ptp(es_) > 1e-4:
        raise ValueError(f'oxidise: 1-4 scale factors are not uniform (q {np.ptp(qs):.2e}, LJ {np.ptp(es_):.2e})')
    # counterion(s) to switch off: cations nearest the liquid mid-plane (cell z, slab centred on 0)
    state = sim.context.getState(getPositions=True)
    x = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    lz = state.getPeriodicBoxVectors()[2][2].value_in_unit(unit.nanometer)
    cations = list(es.indices.get('cation') or [])
    if len(cations) < n_ghost:
        raise ValueError('oxidise: not enough cations to keep the box neutral')
    zc = np.mod(x[cations, 2], lz)
    ghosts = [cations[k] for k in np.argsort(np.abs(zc - 0.5 * lz))[:n_ghost]]
    for system in (sim.system, es.system):
        nb = T.nonbonded_force(system)
        for i in sol:
            nb.setParticleParameters(i, newp[i][0], newp[i][1], newp[i][2])
        for k in range(nb.getNumExceptions()):
            i, j, qq, sg, ep = nb.getExceptionParameters(k)
            if i in sset and j in sset and (qq.value_in_unit(unit.elementary_charge ** 2) != 0.0
                                            or ep.value_in_unit(unit.kilojoule_per_mole) != 0.0):
                nb.setExceptionParameters(k, i, j, q14 * newp[i][0] * newp[j][0],
                                          0.5 * (newp[i][1] + newp[j][1]),
                                          e14 * np.sqrt(newp[i][2] * newp[j][2]))
        for g in ghosts:
            q, sg, ep = nb.getParticleParameters(g)
            nb.setParticleParameters(g, 0.0, sg, 0.0)
            system.setParticleMass(g, 0.0)
        field = [f for f in system.getForces()
                 if isinstance(f, mm.CustomExternalForce) and f.getName() == T.FIELD_FORCE_NAME]
        if len(field) != 1:
            raise RuntimeError('oxidise: expected one field force')
        seen = set()
        for k in range(field[0].getNumParticles()):
            i, par = field[0].getParticleParameters(k)
            if i in sset:
                field[0].setParticleParameters(k, i, [newp[i][0]])
                seen.add(i)
            elif i in ghosts:
                field[0].setParticleParameters(k, i, [0.0])
        if any(newp[i][0] != 0.0 for i in sset - seen):
            raise RuntimeError('oxidise: a charged solute atom is missing from the field force')
        total = sum(nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge)
                    for i in range(system.getNumParticles()))
        if abs(total) > 1e-4:
            raise RuntimeError(f'oxidise: box charge {total:+.4f} e after the switch')
    sim.context.reinitialize(preserveState=True)
    info = dict(at='release (end of the restrained z-NPT preparation)', solute_dir=str(ox['solute_dir']),
                solute_charge_before_e=round(sum(v[0] for v in old.values()), 4),
                solute_charge_after_e=round(sum(v[0] for v in new), 4), scale_14_coulomb=q14, scale_14_lj=e14,
                ghost_counterions=ghosts, ghost_z_nm=[float(np.mod(x[g, 2], lz)) for g in ghosts],
                box_z_nm=float(lz), bonded='unchanged (old solute)')
    print(f"oxidised on the surface: solute {info['solute_charge_before_e']:+.0f} -> "
          f"{info['solute_charge_after_e']:+.0f} e ({ox['solute_dir']}); counterion(s) {ghosts} switched off "
          f"at z {', '.join(f'{z:.2f}' for z in info['ghost_z_nm'])} nm (mid-plane {0.5 * lz:.2f})", flush=True)
    return info


def main(cfg):
    out = Path(cfg['output'])
    out.mkdir(parents=True, exist_ok=True)
    solute_pdb, solute_xml = solute_files(cfg, out)                      # 1
    species, proportions = electrolyte(cfg)                              # 3
    bulk = cfg.get('system', 'electrode') == 'bulk_reference'
    padding = apply_padding(cfg, solute_pdb, bulk)                       # lateral box from the solute
    graphite = None if bulk else make_graphite(cfg)                      # 2
    height, window = (None, None) if bulk else leg_window(cfg, graphite)
    flip, rotation = (False, None) if bulk else solute_orientation(cfg, solute_pdb, solute_xml)
    if bulk:
        print(f"bulk reference: {cfg['bulk_box_nm']} nm cubic box; electrolyte: {species}")
    else:
        print(f"graphite: {graphite.kind}, {graphite.n_atoms} atoms, {graphite.carbon_set}, "
              f"{graphite.model.mobility}; electrolyte: {species}; restraint: {window}")

    def make(rho, field):                                                # 3 + 4
        if bulk:
            return T.build_reference(solute_pdb, solute_xml, species, proportions,
                                     box_nm=cfg['bulk_box_nm'], liquid_density=rho,
                                     counterion=cfg.get('counterion', 'K'), seed=cfg.get('seed'),
                                     cutoff_nm=cfg.get('cutoff_nm', 1.0),
                                     switch_nm=cfg.get('switch_nm', 0.9))
        return T.build(graphite, solute_pdb, solute_xml, species, proportions,
                       box_z_nm=cfg['box_z_nm'], liquid_density=rho, height_nm=height,
                       solute_xy_nm=cfg.get('solute_xy_nm'), flip=flip, rotation=rotation,
                       field_V_per_nm=field, counterion=cfg.get('counterion', 'K'),
                       seed=cfg.get('seed'), height_window=window, plane_atoms=cfg.get('plane_atoms'),
                       cutoff_nm=cfg.get('cutoff_nm', 1.0), switch_nm=cfg.get('switch_nm', 0.9))

    rho, calibration = cfg['liquid_density'], None
    md = cfg.get('md') or {}
    if cfg.get('liquid_density_from'):                    # a calibration run's calibration.json
        cal = json.loads(Path(cfg['liquid_density_from']).read_text())
        key = 'bulk_density_kg_m3' if bulk else 'liquid_density'
        rho = float(cal[key])
        print(f"liquid_density {rho:.1f} kg/m3 from {cfg['liquid_density_from']} ({key})")
    if cfg.get('calibrate') and not bulk:
        c = cfg.get('calibration') or {}
        ref = T.bulk_reference(species, proportions, platform=md.get('platform'), liquid_density=rho,
                               box_nm=c.get('bulk_box_nm', 4.0), equil_ps=c.get('bulk_equil_ps', 200),
                               frames=c.get('bulk_frames', 100), stride=c.get('bulk_stride', 250))
        bulk_system = ref['system'].system
        mass = sum(bulk_system.getParticleMass(i).value_in_unit(unit.dalton)
                   for i in range(bulk_system.getNumParticles()))
        bulk_density = mass / ref['volume_nm3'] * T.DA_PER_NM3_TO_KG_PER_M3
        rho, history = T.calibrate(lambda r: make(r, 0.0), ref['slot_density'], rho,
                                   iterations=c.get('iterations', 3), tol=c.get('tol', 0.005),
                                   equil_ps=c.get('equil_ps', 100), frames=c.get('frames', 50),
                                   stride=c.get('stride', 500), platform=md.get('platform'))
        calibration = dict(bulk_slot_density=ref['slot_density'], bulk_density_kg_m3=bulk_density,
                           bulk_volume_nm3=ref['volume_nm3'], liquid_density=rho, history=history,
                           settings=c)
        print(f'calibrated liquid_density = {rho:.1f} kg/m3 (reuse it for every field); '
              f'bulk NPT density {bulk_density:.1f} kg/m3')
    es = make(rho, 0.0 if bulk else cfg['field_V_per_nm'])
    es.metadata['solute']['orientation'] = cfg.get('orientation')
    if padding:
        es.metadata['padding'] = padding
    if cfg.get('ghost_counterion'):
        ghost_counterions(es)
    if cfg.get('ghost_solute'):
        ghost_solute(es)
    if cfg.get('charged_slab'):
        charge_slab(es, cfg)

    npt = md.get('pressure_coupling') == 'z'
    release = bool((cfg.get('restraint') or {}).get('release_after_prep'))
    if release and not (npt and md.get('nvt_ps', 1000.0) and md.get('steps')):
        raise ValueError('restraint.release_after_prep needs md.pressure_coupling z, nvt_ps > 0 and md.steps')
    if release and (cfg.get('fep') or {}).get('run'):
        raise ValueError('restraint.release_after_prep is for MD-only runs (fep.run false)')
    if cfg.get('oxidise_after_prep') and not release:
        raise ValueError('oxidise_after_prep needs restraint.release_after_prep (the oxidised solute is released)')
    if md.get('pressure_coupling') not in (None, 'z'):
        raise ValueError("md.pressure_coupling must be None or 'z'")
    if md.get('minimize', True) or md.get('steps'):                     # 5
        prep = None
        if npt:
            T.make_slab_rigid_for_barostat(es)                          # no-op without graphite
            if md.get('fep_windows', 'fixed') not in ('fixed', 'z'):
                raise ValueError("md.fep_windows must be 'fixed' or 'z'")
        sim = T.make_simulation(es, timestep_fs=md.get('timestep_fs', 2.0), seed=cfg.get('seed') or 1,
                                platform=md.get('platform'), minimize=md.get('minimize', True),
                                barostat_z=0 if npt else None)
        if npt:
            check = T.check_field_scaling(sim, es)
            if check:
                print(f"field energy under z scaling OK on {check['platform']}: "
                      f"{check['delta_kj_mol']:+.3f} vs {check['expected_kj_mol']:+.3f} kJ/mol")
            prep = equilibrate_z_npt(sim, md, out, seed=cfg.get('seed') or 1)
            prep['field_scaling_check'] = check
            if release:
                es.metadata['restraint_release'] = release_window(es, sim)
                if cfg.get('oxidise_after_prep'):
                    es.metadata['oxidation'] = oxidise(es, sim, cfg['oxidise_after_prep'])
                window = None              # production: plain MD with observables, no window statistics
        heights = profiles = tilts = ring_heights = None
        output = None
        if md.get('steps') and md.get('report_ps'):              # water_4V-style trajectory + observables
            every = max(1, round(md['report_ps'] * 1000 / md.get('timestep_fs', 2.0)))
            every = max(100, 100 * round(every / 100))           # a multiple of the height sampling stride
            dcd_every = every * max(1, round((md.get('dcd_ps') or md['report_ps']) / md['report_ps']))
            output = MDOutput(es, sim, out, every, md.get('timestep_fs', 2.0), dcd_every=dcd_every,
                              plane_atoms=cfg.get('plane_atoms'))
            output.record()                                      # frame 0 = initial.pdb
        try:
            if md.get('steps') and window:
                heights, profiles, tilts, ring_heights = solute_heights(
                    es, sim, int(md['steps']), output=output, lz_range=1.15 if npt else 1.0,
                    plane_atoms=cfg.get('plane_atoms'))
            elif md.get('steps') and output:
                left = int(md['steps'])
                while left > 0:
                    k = min(output.every, left)
                    sim.step(k)
                    left -= k
                    if sim.currentStep % output.every == 0:
                        output.record()
            elif md.get('steps'):
                sim.step(int(md['steps']))
        finally:
            if output:
                output.close()
        state = sim.context.getState(getPositions=True)
        es.positions = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        es.metadata['pre_fep_md'] = dict(minimized=md.get('minimize', True), steps=md.get('steps', 0),
                                         timestep_fs=md.get('timestep_fs', 2.0),
                                         ensemble=('NVT (barostat_frequency 0)' if npt and not md.get('barostat_frequency', 25)
                                                   else 'z-NPT (x, y fixed)' if npt else 'NVT'))
        if npt:                     # carry the final box into system.xml/pdb; FEP windows keep z-NPT
            box = state.getPeriodicBoxVectors()
            es.topology.setPeriodicBoxVectors(box)
            es.system.setDefaultPeriodicBoxVectors(*box)
            lz_end = box[2][2].value_in_unit(unit.nanometer)
            es.metadata['box_nm_initial'] = list(es.metadata['box_nm'])
            es.metadata['box_nm'] = [es.metadata['box_nm'][0], es.metadata['box_nm'][1], lz_end]
            lz_mean = float(np.mean(output.box_z)) if output and output.box_z else lz_end
            g = es.metadata.get('graphite') or {}
            if g.get('top_face_z') is not None:        # profiles average over the moving box
                g['bottom_face_z_initial'] = g['bottom_face_z']
                g['bottom_face_z'] = lz_mean - g['top_face_z']
            fep_windows = md.get('fep_windows', 'fixed')
            if fep_windows == 'z':
                es.system.addForce(T.z_barostat(298.15, md.get('pressure_bar', 1.0),
                                                md.get('barostat_frequency', 25), cfg.get('seed') or 1))
                es.metadata['pressure_coupling'] = 'z'
            es.metadata['pre_fep_md']['z_npt'] = dict(
                prep, box_z_final_nm=lz_end, box_z_mean_nm=lz_mean,
                fep_windows=('z-NPT, same barostat' if fep_windows == 'z'
                             else 'fixed volume at the last MD box'))
        if output:
            es.metadata['pre_fep_md']['outputs'] = dict(
                report_interval_steps=output.every, dcd_interval_steps=output.dcd_every,
                report_ps=output.every * md.get("timestep_fs", 2.0) / 1000,
                files=['initial.pdb', 'trajectory.dcd (frames 1..N, unwrapped)', 'observables.csv (frames 0..N)'],
                contact_cutoff_nm=CONTACT_NM, field_force_group=output.field_group)
        if heights is not None:
            outside = float(((heights < window['lo']) | (heights > window['hi'])).mean())
            es.metadata['pre_fep_md']['solute_height_nm'] = dict(
                min=float(heights.min()), mean=float(heights.mean()), max=float(heights.max()),
                fraction_outside_window=outside)
            if ring_heights is not None:       # ring centre of a side-chain molecule (contact check)
                es.metadata['pre_fep_md']['ring_height_nm'] = dict(
                    min=float(ring_heights.min()), mean=float(ring_heights.mean()), max=float(ring_heights.max()),
                    plane_atoms=list(cfg['plane_atoms']))
                print(f"ring centre height {ring_heights.min():.2f}..{ring_heights.max():.2f} nm "
                      f"(mean {ring_heights.mean():.2f})")
            if profiles:
                es.metadata['pre_fep_md']['ion_profiles'] = profiles
            tail = tilts[-max(1, len(tilts) // 10):]
            es.metadata['pre_fep_md']['solute_tilt_deg'] = dict(
                first=float(tilts[0]), mean=float(tilts.mean()), last_10pct_mean=float(tail.mean()),
                max=float(tilts.max()), fraction_below_30=float((tilts < 30).mean()))
            print(f"solute tilt {tilts[0]:.0f} deg at start, {tail.mean():.0f} deg over the last 10 % "
                  f"(0 flat, 90 edge-on)")
            print(f"solute height {heights.min():.2f}..{heights.max():.2f} nm (mean "
                  f"{heights.mean():.2f}); window {window['lo']:.2f}..{window['hi']:.2f}; "
                  f"outside {100 * outside:.0f} % of frames")

    folder = T.write_fep_inputs(es, out, overwrite=True)                 # 6
    (folder / 'config.json').write_text(json.dumps(cfg, indent=1, default=str))
    if calibration:
        (folder / 'calibration.json').write_text(json.dumps(calibration, indent=1, default=float))
    liq = es.metadata['liquid']
    print(f"wrote {folder}: {es.metadata['n_particles']} particles, {liq['species_counts']}")
    for w in es.metadata['warnings']:
        print('WARNING:', w[:200])

    fep = dict(cfg.get('fep') or {})                                     # 7
    if fep.pop('run', False):
        results = T.run_fep(folder, **{k: v for k, v in fep.items() if v is not None})
        print('FEP free energy (kJ/mol):', results['free_energy'])
    return es


def adsorption(surface_dir, mid_dir, temperature=298.15):
    res = T.adsorption_free_energy(surface_dir, mid_dir, temperature)
    (Path(surface_dir) / 'adsorption.json').write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
    return res


def load_config(argv):
    cfg = copy.deepcopy(CONFIG)
    if argv:
        user = json.loads(Path(argv[0]).read_text())
        for k, v in user.items():
            if isinstance(v, dict) and isinstance(cfg.get(k), dict):
                cfg[k].update(v)
            else:
                cfg[k] = v
    return cfg


if __name__ == '__main__':
    if sys.argv[1:2] == ['--adsorption']:
        adsorption(*sys.argv[2:4], *[float(t) for t in sys.argv[4:5]])
    else:
        main(load_config(sys.argv[1:]))
