"""HPO4 2- and PO4 3- for the pH 12.3 phosphate buffer: the same recipe as HSO4- (phen
campaign, make_hso4.py) and the solutes (make_solute.py).

    python make_phosphate.py       # writes HPO4.{pdb,xml} (residue HPO), PO4.{pdb,xml} (residue PO4),
                                   # *_opt.xyz, *_provenance.json next to this file

1. B3LYP-D3/def2-TZVP optimisation in C-PCM water from the SMILES geometry (singlet). Gas phase
   stretches these multiply charged anions (P-OH 1.80, PO4 P-O 1.61 A; exp. ~1.58-1.60 and
   ~1.53-1.54 A), and the GAFF2 bond lengths are taken from this geometry;
2. GAFF2 types/terms and RESP charges at HF/6-31G* in the gas phase (the usual RESP) (MMForceFieldGenerator.create_topology
   default) at the optimised geometry.
Not fitted to any phosphate solution property (status 'computed' in system_tools.SPECIES): a
full-charge PO4 3- next to 2.5 M K+ may over-pair; the bulk check (bulk_check.py) tests that.
P is the first atom: it is the anion centre for slot counting.
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import veloxchem as vlx

HERE = Path(__file__).resolve().parent
BASIS = 'def2-tzvp'   # def2-SVP left P-OH at 1.73 A and PO4 P-O at 1.58 A even in C-PCM
IONS = {'HPO4': ('P(=O)([O-])([O-])O', -2, 'HPO'),
        'PO4': ('P(=O)([O-])([O-])[O-]', -3, 'PO4')}
os.chdir(HERE)
for name in (sys.argv[1:] or IONS):
    smiles, charge, resname = IONS[name]
    t0 = time.time()
    mol = vlx.Molecule.read_smiles(smiles)
    mol.set_charge(charge)
    mol.set_multiplicity(1)
    basis = vlx.MolecularBasis.read(mol, BASIS)
    scf = vlx.ScfRestrictedDriver()
    scf.xcfun = 'b3lyp'
    scf.dispersion = True
    scf.conv_thresh = 1e-6
    scf.solvation_model = 'cpcm'               # water (VeloxChem default epsilon)
    scf.ostream.mute()
    scf_res = scf.compute(mol, basis)
    opt = vlx.OptimizationDriver(scf)
    opt.ostream.mute()
    opt_res = opt.compute(mol, basis, scf_res)
    Path(f'{name}_opt.xyz').write_text(opt_res['final_geometry'])
    mol_opt = vlx.Molecule.read_xyz_string(opt_res['final_geometry'])
    mol_opt.set_charge(charge)
    mol_opt.set_multiplicity(1)
    t1 = time.time()
    ff = vlx.MMForceFieldGenerator()
    ff.ostream.mute()
    ff.create_topology(mol_opt)                   # RESP HF/6-31G* + GAFF2
    ff.write_openmm_files(name, resname)
    n = mol_opt.number_of_atoms()
    q = [ff.atoms[i]['charge'] for i in range(n)]
    xyz = mol_opt.get_coordinates_in_angstrom()
    labels = mol_opt.get_labels()
    p = labels.index('P')
    po = sorted(round(float(np.linalg.norm(xyz[i] - xyz[p])), 4) for i in range(n) if labels[i] == 'O')
    Path(f'{name}_provenance.json').write_text(json.dumps(dict(
        smiles=smiles, charge=charge, multiplicity=1,
        optimisation='B3LYP-D3/def2-TZVP in C-PCM water, VeloxChem OptimizationDriver',
        charges='RESP HF/6-31G* (MMForceFieldGenerator.create_topology default)', force_field='GAFF2',
        labels=labels, resp_charges=q, gaff_types=[ff.atoms[i]['type'] for i in range(n)],
        P_O_angstrom=po, total_charge=sum(q), veloxchem=getattr(vlx, '__version__', '?'),
        optimisation_s=t1 - t0, parametrisation_s=time.time() - t1), indent=1))
    print(f'{name}: total charge {sum(q):+.4f}, P-O {po} A, charges '
          + ' '.join(f'{l}{q[i]:+.3f}' for i, l in enumerate(labels)) + f', {time.time() - t0:.0f} s')
