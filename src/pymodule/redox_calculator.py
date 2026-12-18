"""
redox_calculator.py
====================
Automated redox potential and pKa calculator using VeloxChem.

Gibbs free energy composite protocol
--------------------------------------
G_total = E_SP(solvent, basis_sp, xcfun_sp)
        + G_corr(MM)

where the thermal correction is:

    G_corr(MM) = G_vib(MM) - E_elec(MM)

The MM force field is built automatically by MMForceFieldGenerator using
GAFF atom types and fast electronegativity-equalisation (EEM) charges
(resp=False), so no extra DFT charge calculation is needed for the
correction step.  The Hessian is evaluated numerically by MMHessianDriver.

This replaces the previous xTB dependency entirely.

Physical chemistry conventions
--------------------------------
* All internal energies are in atomic units (Hartree).
* Reduction potentials referenced to SHE via the absolute electrode scale
  (E_ref = 4.28 V -- Trasatti 1986; Reuter & Scheffler 2001).
* Proton free energy in aqueous solution: G(H+) = -0.4390 au
  (Tissandier et al., J. Phys. Chem. A 1998, 102, 7787).
* Electron free energy correction: G(e-) = -0.0015 au
  (Kelly et al., J. Phys. Chem. B 2006, 110, 16066).
* pKa = dG(deprotonation) / (RT ln10),  RT ln10 = 1.364 kcal/mol at 298 K.
* PCET Nernst shift: dE = -(0.05916 / n) * m * pH  (25 degC, aqueous).

Multiplicity assignment
------------------------
Closed-shell molecules -> singlet (mult = 1).
Open-shell molecules   -> doublet (mult = 2).
First-row TM complexes -> warning emitted; verify manually.
"""

from __future__ import annotations

import ast
import hashlib
import logging
import os
import time
import itertools
import traceback
from collections import Counter
from dataclasses import dataclass
from typing import Optional
import uuid

import h5py
import re
import networkx as nx
import numpy as np
import pandas as pd
import veloxchem as vlx
from networkx.algorithms import isomorphism
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import Draw, AllChem
from veloxchem.atomtypeidentifier import AtomTypeIdentifier 
import gc
import ctypes
try:
    _LIBC = ctypes.CDLL("libc.so.6")
except Exception:
    _LIBC = None


log = logging.getLogger(__name__)







# ---------------------------------------------------------------------------
# MPI helpers
# ---------------------------------------------------------------------------
try:
    from mpi4py import MPI

    MPI_COMM = MPI.COMM_WORLD
    MPI_CTRL_COMM = MPI_COMM.Dup()  # separate communicator for Python control messages
    MPI_RANK = MPI_COMM.Get_rank()
    MPI_SIZE = MPI_COMM.Get_size()
except Exception as exc:
    # Serial fallback is OK. If the script was launched under MPI but mpi4py is
    # missing, fail clearly instead of silently running duplicated serial jobs.
    _mpi_env_vars = (
        "OMPI_COMM_WORLD_RANK",
        "PMI_RANK",
        "PMIX_RANK",
        "MV2_COMM_WORLD_RANK",
        "SLURM_PROCID",
    )
    if any(var in os.environ for var in _mpi_env_vars):
        raise RuntimeError(
            "This script was launched under MPI, but mpi4py could not be imported. "
            "Load/install mpi4py in the same environment as VeloxChem."
        ) from exc

    MPI_COMM = None
    MPI_CTRL_COMM = None
    MPI_RANK = 0
    MPI_SIZE = 1

def _cleanup_memory(where: str = "") -> None:
    """Best-effort Python + glibc heap cleanup."""
    gc.collect()

    if _LIBC is not None:
        try:
            _LIBC.malloc_trim(0)
        except Exception:
            pass

    if where:
        _print0(f"[memory cleanup] {where}")

def _is_rank0() -> bool:
    return MPI_RANK == 0


def _print0(*args, **kwargs) -> None:
    if _is_rank0():
        print(*args, flush=True, **kwargs)


def _barrier() -> None:
    if MPI_CTRL_COMM is not None:
        MPI_CTRL_COMM.Barrier()


def _bcast_from_rank0(obj):
    if MPI_CTRL_COMM is None:
        return obj
    return MPI_CTRL_COMM.bcast(obj, root=0)


def _mpi_root_value(action, stage):
    """Run local Python work on rank 0; share its value or traceback."""
    payload = None
    if _is_rank0():
        try:
            payload = (action(), None)
        except Exception:
            payload = (None, traceback.format_exc())
    value, error = _bcast_from_rank0(payload)
    if error is not None:
        raise RuntimeError(f"{stage} failed on rank 0:\n{error}")
    return value


def _mpi_compute(action, stage):
    """All ranks enter a driver; share Python errors after it returns.

    A native crash or a hang inside a driver still requires MPI/Slurm to stop
    the job. This helper cannot recover a broken MPI collective.
    """
    value, error = None, None
    try:
        value = action()
    except Exception:
        error = f"Rank {MPI_RANK}:\n{traceback.format_exc()}"
    errors = MPI_CTRL_COMM.allgather(error) if MPI_CTRL_COMM is not None else [error]
    if any(item is not None for item in errors):
        details = "\n".join(item for item in errors if item is not None)
        raise RuntimeError(f"{stage} failed:\n{details}")
    return value


def _status(msg: str, *args) -> None:
    """Print and log a status message from MPI rank 0 only."""
    if not _is_rank0():
        return
    rendered = msg % args if args else msg
    print(rendered, flush=True)
    log.info(rendered)


# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
G_PROTON_AQ: float   = -0.43073   # au   G(H+, aq, 1M) = -270.3 kcal/mol
                                   # Tissandier et al. J.Phys.Chem.A 1998 (-265.9 kcal/mol solvation)
                                   # + gas-phase H+ free energy (-6.28 kcal/mol)
                                   # + 1 atm -> 1 M standard state correction (+1.89 kcal/mol)
                                   # used for DFT/SMD pKa calculations.
                                   # (Truhlar/Cramer convention; widely used with
                                   # implicit solvation models including SMD)
G_ELECTRON: float    = -0.0015   # au   G(e-) correction, Kelly 2006
CONV_EV: float       = 27.2114   # Ha -> eV
AU_TO_KCAL: float    = 627.509   # Ha -> kcal/mol
E_REF_SHE: float     =  4.28    # V    absolute SHE,     Trasatti 1986
RT_LN10_KCAL: float  =  1.364   # kcal/mol  (RT ln10 at 298.15 K)
NERNST_FACTOR: float =  0.05916  # V per pH unit per electron (25 degC)

FIRST_ROW_TM: frozenset = frozenset(
    {"Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn"}
)

# Covalent cutoffs for protic-site detection (Angstrom)
BOND_CUTOFF: dict[str, float] = {
    "O": 1.10, "N": 1.15, "S": 1.45, "P": 1.50
}


# ---------------------------------------------------------------------------
# Result containers
# ---------------------------------------------------------------------------


@dataclass
class GibbsResult:
    """
    All computed quantities for one charge/protonation state.

    The SMD and vacuum single-point energies are always stored.  Named
    solvation free energies from external computations (FEP, COSMO-RS, ...)
    are stored in ``solvation_data`` and can be used to recompute ``G_total``
    on demand via ``g_total_with(label)``.

    Default G_total formula
    -----------------------
    ::

        G_total = scf_solvent + g_corr

    With a named external solvation energy swapped in
    -------------------------------------------------
    ::

        G_total(label) = scf_vacuum + solvation_data[label] + g_corr

    Attributes
    ----------
    g_total : float
        Default composite Gibbs free energy using SMD (au).
    charge : int
        Formal charge.
    multiplicity : int
        Spin multiplicity.
    scf_solvent : float
        DFT single-point energy in implicit solvent (au).
    scf_vacuum : float
        DFT single-point energy in vacuum (au).
    g_corr : float
        MM Gibbs thermal correction G_vib(MM) - E_MM (au).
    geometry_xyz : str
        XYZ block of the optimised geometry (Angstrom).
    is_fragmented:   bool  = False
    used_vertical_fallback: bool = False
    vertical_fallback_reason: str = ""
        True if the molecule broke apart during optimisation.
    skeleton_smiles : str
        Charge- and H-stripped canonical SMILES.
    label : str
        Short identifier, e.g. "M", "M+", "MH+_site3".
    solvation_data : dict[str, float]
        Named solvation free energies in Hartree, keyed by a user-supplied
        label such as "MD", "COSMO-RS", "FEP".  Populated via
        ``add_solvation()`` or ``RedoxCalculator.register_solvation()``.
        Each entry represents a *total* G_solv to replace scf_solvent with,
        not a correction on top of it.
    """
    g_total:         float = 0.0
    charge:          int   = 0
    multiplicity:    int   = 1
    scf_solvent:     float = 0.0
    scf_vacuum:      float = 0.0
    g_corr:          float = 0.0   # xTB thermal correction: G(xTB) - E_elec(xTB)
    geometry_xyz:    str   = ""
    is_fragmented:   bool  = False
    used_vertical_fallback: bool = False
    vertical_fallback_reason: str = ""
    skeleton_smiles: str   = ""
    atom_symbols:    str   = ""
    bond_edges:      str   = ""
    label:           str   = ""
    mm_corr_available: bool = True   # False if MM Gibbs correction failed
    # Populated after construction; not a dataclass field with a mutable default
    # so we initialise it in __post_init__.
    solvation_data:  dict  = None   # type: ignore[assignment]

    def __post_init__(self) -> None:
        if self.solvation_data is None:
            self.solvation_data = {}

    def add_solvation(self, name: str, dg_solv: float) -> None:
        """
        Store a named solvation free energy (Hartree) for this state.

        Parameters
        ----------
        name : str
            Arbitrary label, e.g. ``"MD"``, ``"COSMO-RS"``, ``"FEP"``.
        dg_solv : float
            Total solvation free energy in Hartree.
            Sign convention: negative = stabilised by solvent.
            This value *replaces* ``scf_solvent`` in the G_total formula;
            it is not added on top of it.
        """
        self.solvation_data[name] = dg_solv
        log.debug(
            "GibbsResult '%s': stored solvation_data['%s'] = %.6f au",
            self.label, name, dg_solv,
        )

    def g_total_with(self, name: str) -> float:
        """
        Return G_total with the named solvation free energy swapped in.

        Formula::

            G_total(name) = scf_vacuum + solvation_data[name] + g_corr

        Parameters
        ----------
        name : str
            Key in ``solvation_data``.

        Returns
        -------
        float : G_total in Hartree.

        Raises
        ------
        KeyError if ``name`` is not in ``solvation_data``.
        """
        if name not in self.solvation_data:
            available = list(self.solvation_data.keys())
            raise KeyError(
                f"Solvation label {name!r} not found for state {self.label!r}. "
                f"Available: {available}"
            )
        return self.scf_vacuum + self.solvation_data[name] + self.g_corr

    def as_dict(self) -> dict:
        """Return a flat dictionary suitable for HDF5 storage."""
        d = {k: v for k, v in self.__dict__.items() if k != "solvation_data"}
        # Store each named solvation value as a separate key
        for name, val in self.solvation_data.items():
            d[f"solvation_data_{name}"] = val
        return d


@dataclass
class RedoxProfile:
    """
    Complete thermodynamic profile for one molecule.

    GibbsResult objects and scalar properties are named attributes,
    so IDE auto-complete and ``vars(profile)`` work naturally.

    Charge-state results
    --------------------
    M            : neutral reference state
    M_ox         : one-electron oxidised  (M+)
    M_ox2        : two-electron oxidised (M++), optional
    M_red        : one-electron reduced   (M-)
    M_red2       : two-electron reduced   (M--), optional
    MH_plus      : protonated, charge +1  (MH+)
    MH_rad       : protonated neutral radical (MH-)
    M_deprot     : deprotonated anion     (M_dep-)
    M_deprot_rad : deprotonated neutral radical (M_dep-)

    Derived scalars  (None if the required states were not computed)
    ----------------------------------------------------------------
    E_ox         : M -> M+       oxidation potential (V vs SHE)
    E_ox2        : M+ -> M++     sequential second oxidation potential (V vs SHE)
    E_red        : M -> M-       reduction potential (V vs SHE)
    E_red2       : M- -> M--     sequential second reduction potential (V vs SHE)
    E_pcet_red   : M -> MH-      PCET reduction      (V vs SHE)
    E_pcet_ox    : M -> M_dep-   PCET oxidation      (V vs SHE)
    pKa_MH_plus  : MH+ -> M  + H+
    pKa_MH_rad   : MH- -> M- + H+
    pKa_M        : M   -> M_dep- + H+
    pKa_M_plus   : M+  -> M_dep- + H+
    """
    # Gibbs results
    M:             Optional[GibbsResult] = None
    M_ox:          Optional[GibbsResult] = None
    M_red:         Optional[GibbsResult] = None
    MH_plus:       Optional[GibbsResult] = None
    MH_rad:        Optional[GibbsResult] = None
    M_deprot:      Optional[GibbsResult] = None
    M_deprot_rad:  Optional[GibbsResult] = None

    # Reduction potentials (V vs SHE)
    E_ox:        Optional[float] = None
    E_red:       Optional[float] = None
    E_pcet_red:  Optional[float] = None
    E_pcet_ox:   Optional[float] = None

    # pKa values
    pKa_MH_plus: Optional[float] = None
    pKa_MH_rad:  Optional[float] = None
    pKa_M:       Optional[float] = None
    pKa_M_plus:  Optional[float] = None
    M_ox2:       Optional[GibbsResult] = None
    E_ox2:       Optional[float] = None
    M_red2:      Optional[GibbsResult] = None
    E_red2:      Optional[float] = None

    def apply_solvation(
        self,
        name: str,
        calc: "RedoxCalculator",
    ) -> "RedoxProfile":
        """
        Return a new RedoxProfile with G_total recomputed for every state
        using the named solvation free energy, and all potentials and pKa
        values derived from those updated energies.

        The original profile is not modified.

        For states where ``solvation_data[name]`` is missing the default
        ``g_total`` (SMD-based) is kept unchanged, and a warning is logged.

        Formula applied per state::

            G_total(name) = scf_vacuum + solvation_data[name] + g_corr

        Parameters
        ----------
        name : str
            Key in each ``GibbsResult.solvation_data``.
        calc : RedoxCalculator
            Used to recompute potentials and pKas with the correct pH and
            physical constants.  Typically the same instance that produced
            this profile.

        Returns
        -------
        RedoxProfile with updated ``g_total`` values on each GibbsResult
        and freshly derived ``E_ox``, ``E_red``, ``pKa_M``, etc.

        Example
        -------
        ::

            profile = calc.run("c1ccccc1O")

            # Add FEP values after the fact
            profile.M.add_solvation("MD", -0.0145)
            profile.M_ox.add_solvation("MD", -0.0089)
            profile.M_red.add_solvation("MD", -0.0201)

            profile_md = profile.apply_solvation("MD", calc)
            print(profile_md.E_red)
        """
        import copy

        new = copy.deepcopy(self)

        # Update g_total for every state that has the named solvation entry
        state_attrs = (
            "M", "M_ox", "M_ox2", "M_red", "M_red2", "MH_plus", "MH_rad",
            "M_deprot", "M_deprot_rad",
        )
        for attr in state_attrs:
            res: Optional[GibbsResult] = getattr(new, attr)
            if res is None:
                continue
            if name in res.solvation_data:
                res.g_total = res.g_total_with(name)
            else:
                log.warning(
                    "apply_solvation(%r): state '%s' has no entry for '%s', "
                    "keeping default G_total (SMD-based).",
                    name, res.label, name,
                )

        # Recompute all derived quantities from the updated g_total values
        new.E_ox2 = None
        if new.M_ox2 and new.M_ox:
            a, b = new.M_ox2, new.M_ox
            ga, gb = a.g_total, b.g_total
            if a.mm_corr_available != b.mm_corr_available:
                if a.mm_corr_available: ga -= a.g_corr
                else: gb -= b.g_corr
            new.E_ox2 = calc.reduction_potential(g_ox=ga, g_red=gb)

        new.E_red2 = None
        if new.M_red and new.M_red2:
            a, b = new.M_red, new.M_red2
            ga, gb = a.g_total, b.g_total
            if a.mm_corr_available != b.mm_corr_available:
                if a.mm_corr_available: ga -= a.g_corr
                else: gb -= b.g_corr
            new.E_red2 = calc.reduction_potential(g_ox=ga, g_red=gb)

        new.E_ox = new.E_red = new.E_pcet_red = new.E_pcet_ox = None
        new.pKa_MH_plus = new.pKa_MH_rad = new.pKa_M = new.pKa_M_plus = None

        if new.M:
            g_M = new.M.g_total
            if new.M_ox:
                new.E_ox = calc.reduction_potential(
                    g_ox=new.M_ox.g_total, g_red=g_M
                )
            if new.M_red:
                new.E_red = calc.reduction_potential(
                    g_ox=g_M, g_red=new.M_red.g_total
                )
            if new.MH_rad:
                new.E_pcet_red = calc.reduction_potential(
                    g_ox=g_M, g_red=new.MH_rad.g_total, n=1, m=1
                )
            if new.M_deprot_rad:
                new.E_pcet_ox = calc.reduction_potential(
                    g_ox=new.M_deprot_rad.g_total, g_red=g_M, n=1, m=1
                )
            if new.MH_plus:
                new.pKa_MH_plus = calc.pka(
                    g_acid=new.MH_plus.g_total, g_base=new.M.g_total
                )
            if new.MH_rad and new.M_red:
                new.pKa_MH_rad = calc.pka(
                    g_acid=new.MH_rad.g_total, g_base=new.M_red.g_total
                )
            if new.M_deprot:
                new.pKa_M = calc.pka(
                    g_acid=new.M.g_total, g_base=new.M_deprot.g_total
                )
            if new.M_ox and new.M_deprot_rad:
                new.pKa_M_plus = calc.pka(
                    g_acid=new.M_ox.g_total, g_base=new.M_deprot_rad.g_total
                )

        return new
    
def _text_from_h5(value) -> str:
    """Decode HDF5 bytes/scalars to plain text."""
    if isinstance(value, bytes):
        return value.decode("utf-8")
    return str(value)


def _formula_from_labels(labels: list[str]) -> str:
    """Hill formula from a list of element symbols."""
    counts = Counter(labels)
    order = [el for el in ("C", "H") if el in counts]
    order += sorted(k for k in counts if k not in ("C", "H"))
    return "".join(
        f"{el}{counts[el] if counts[el] > 1 else ''}" for el in order
    )


def _all_atom_graph(mol_obj) -> nx.Graph:
    """
    Build a full atom graph (including hydrogens) from a VeloxChem molecule.
    This is stricter than the current heavy-atom graph and is better for
    distinguishing many isomers/protomers/tautomers.
    """
    labels = list(mol_obj.get_labels())
    bonds = sorted(_geometry_bonds(mol_obj))

    G = nx.Graph()
    for i, sym in enumerate(labels):
        G.add_node(i, element=sym)
    for i, j in bonds:
        G.add_edge(i, j)
    return G


def _graph_from_atom_symbols_and_bond_edges(
    atom_symbols: str,
    bond_edges: str,
) -> tuple[nx.Graph, str]:
    """
    Rebuild a full atom graph from the HDF5 datasets:
        atom_symbols = "C,C,O,H,H,..."
        bond_edges   = "[(0, 1), (1, 2), ...]"
    """
    labels = [x.strip() for x in atom_symbols.split(",") if x.strip()]
    edges = ast.literal_eval(bond_edges)

    G = nx.Graph()
    for i, sym in enumerate(labels):
        G.add_node(i, element=sym)
    for i, j in edges:
        G.add_edge(int(i), int(j))

    formula = _formula_from_labels(labels)
    return G, formula


def _load_completed_records(output_folder: str) -> list[dict]:
    """
    Load all completed .h5 files into a structural record list.

    Each record has:
        {
            "graph": nx.Graph (all atoms, including H),
            "formula": str,
            "label": str,
            "charge": int,
            "multiplicity": int,
            "filename": str,
        }

    Prefers stored atom_symbols + bond_edges. Falls back to geometry_xyz.
    """
    records: list[dict] = []

    if not os.path.exists(output_folder):
        return records

    log.info("Building completed-record database from %s ...", output_folder)

    for fname in os.listdir(output_folder):
        if not fname.endswith(".h5"):
            continue

        path = os.path.join(output_folder, fname)

        try:
            with h5py.File(path, "r") as f:
                if "label" not in f:
                    continue

                label = _text_from_h5(f["label"][()])
                charge = int(f["charge"][()]) if "charge" in f else 0
                mult = int(f["multiplicity"][()]) if "multiplicity" in f else 1

                graph = None
                formula = None

                if "atom_symbols" in f and "bond_edges" in f:
                    atom_symbols = _text_from_h5(f["atom_symbols"][()])
                    bond_edges = _text_from_h5(f["bond_edges"][()])
                    graph, formula = _graph_from_atom_symbols_and_bond_edges(
                        atom_symbols, bond_edges
                    )
                elif "geometry_xyz" in f:
                    xyz = _text_from_h5(f["geometry_xyz"][()])
                    mol = vlx.Molecule.read_xyz_string(xyz)
                    graph = _all_atom_graph(mol)
                    formula = _mol_formula(mol)

            if graph is None or formula is None:
                continue

            records.append({
                "graph": graph,
                "formula": formula,
                "label": label,
                "charge": charge,
                "multiplicity": mult,
                "filename": fname,
            })

        except Exception as exc:
            log.debug("Could not read %s: %s", fname, exc)

    log.info("Completed-record database: %d record(s).", len(records))
    return records


def existing_states_for_molecule(mol_obj, records: list[dict]) -> dict[str, list[dict]]:
    """
    Return all matching saved states for this molecule, keyed by state label.

    Matching is based on:
      1) full formula
      2) all-atom graph isomorphism (includes hydrogens)

    This is intentionally independent of filename, SMILES text, or CSV labels.
    """
    query_g = _all_atom_graph(mol_obj)
    query_formula = _mol_formula(mol_obj)

    nm = isomorphism.categorical_node_match("element", None)
    state_map: dict[str, list[dict]] = {}

    for rec in records:
        if rec["formula"] != query_formula:
            continue
        if len(rec["graph"]) != len(query_g):
            continue
        if isomorphism.GraphMatcher(
            rec["graph"], query_g, node_match=nm
        ).is_isomorphic():
            state_map.setdefault(rec["label"], []).append(rec)

    return state_map


def molecule_already_done(
    mol_obj,
    records: list[dict],
    required_labels: tuple[str, ...] = ("M",),
) -> bool:
    """
    True if the requested labels already exist for this molecule.

    Examples
    --------
    Only skip if the anchor state exists:
        molecule_already_done(mol, records, ("M",))

    Only skip if all core ET states exist:
        molecule_already_done(mol, records, ("M", "M+", "M-"))
    """
    state_map = existing_states_for_molecule(mol_obj, records)
    return all(lbl in state_map for lbl in required_labels)


def register_profile_records(profile: RedoxProfile, records: list[dict]) -> None:
    """
    Add all successfully computed states from a profile into the in-memory
    completed-record database so later rows in the same process_csv() call
    can be skipped correctly.
    """
    for attr in (
        "M", "M_ox", "M_ox2", "M_red", "M_red2",
        "MH_plus", "MH_rad",
        "M_deprot", "M_deprot_rad",
    ):
        res = getattr(profile, attr)
        if res is None:
            continue

        try:
            mol = vlx.Molecule.read_xyz_string(res.geometry_xyz)
            records.append({
                "graph": _all_atom_graph(mol),
                "formula": _mol_formula(mol),
                "label": res.label,
                "charge": int(res.charge),
                "multiplicity": int(res.multiplicity),
                "filename": "",
            })
        except Exception as exc:
            log.debug("Could not register state %s in memory: %s", attr, exc)

def _next_formula_iso_tag(output_folder: str, formula: str) -> str:
    """
    Examples
    --------
    If output_folder already contains:
        C3H8O_q0_m1_M.h5
        C3H8O_q1_m2_M+_iso1.h5
    then this returns:
        iso2

    Notes
    -----
    - Looks only at filenames, not HDF5 contents.
    - Safe for serial runs.
    - Not race-safe for parallel jobs writing to the same folder.
    """
    if not os.path.exists(output_folder):
        return "iso0"

    same_formula_seen = False
    max_idx = -1

    # matches filenames like:
    #   C3H8O_q0_m1_M_iso2.h5
    #   C3H8O_q1_m2_M+_iso7.h5
    rx = re.compile(
        rf"^{re.escape(formula)}_q.*?_iso(\d+)\.h5$"
    )

    prefix = f"{formula}_q"

    for fname in os.listdir(output_folder):
        if not fname.endswith(".h5"):
            continue
        if not fname.startswith(prefix):
            continue

        same_formula_seen = True
        m = rx.match(fname)

        if m:
            max_idx = max(max_idx, int(m.group(1)))
        else:
            # legacy untagged same-formula file counts as occupying iso0
            max_idx = max(max_idx, 0)

    if not same_formula_seen:
        return "iso0"

    return f"iso{max_idx + 1}"

def _resolve_run_tag(
    output_folder: str,
    formula: str,
    file_tag: str = "",
    row_index: Optional[int] = None,
    ) -> str:

    if file_tag:
        return str(file_tag)
    if row_index is not None:
        return f"row{int(row_index)}"
    return _next_formula_iso_tag(output_folder, formula)

def _mol_formula(mol_obj) -> str:
    """Hill-ordered molecular formula from a VeloxChem Molecule."""
    counts = Counter(mol_obj.get_labels())
    order = [el for el in ("C", "H") if el in counts]
    order += sorted(k for k in counts if k not in ("C", "H"))
    return "".join(
        f"{el}{counts[el] if counts[el] > 1 else ''}" for el in order
    )


def _xyz_block(mol_obj) -> str:
    """Serialise a VeloxChem Molecule to an XYZ string."""
    labels = mol_obj.get_labels()
    coords = mol_obj.get_coordinates_in_angstrom()
    lines = [str(len(labels)), ""]
    for sym, c in zip(labels, coords):
        lines.append(f"{sym:4s} {c[0]:16.8f} {c[1]:16.8f} {c[2]:16.8f}")
    return "\n".join(lines)


    """
    Simple molecule identifier from VeloxChem Molecule: Hill formula.
    Used for HDF5 provenance only -- not for comparison or deduplication.
    """
    return _mol_formula(mol_obj)


def _skeleton_smiles(input_data) -> str:
    """
    Skeleton identifier for a molecule -- heavy-atom formula + sorted
    adjacency list from geometry-based bond perception.

    Accepts a VeloxChem Molecule or an XYZ string.
    Used for HDF5 storage and graph-based deduplication.
    Returns a stable string key, not a SMILES.
    """
    try:
        if isinstance(input_data, str):
            mol = vlx.Molecule.read_xyz_string(input_data)
        else:
            mol = input_data
        formula = _mol_formula(mol)
        bonds   = sorted(_geometry_bonds(mol))
        return f"{formula}|{bonds}"
    except Exception as exc:
        log.debug("Skeleton identifier failed: %s", exc)
        return "Unknown"


def _connectivity_payload(input_data) -> tuple[str, str]:
    """
    Return atom symbols and bond edges in a stable, index-preserving form.

    Output
    ------
    atom_symbols : str
        Comma-separated atom symbols in the exact atom index order used
        by the bond list, e.g. "C,C,O,O,H,H,H,H"
    bond_edges : str
        Python-literal list of 0-based bonded pairs, e.g.
        "[(0, 1), (1, 2), (1, 3)]"

    Accepts a VeloxChem Molecule or an XYZ string.
    """
    if isinstance(input_data, str):
        mol = vlx.Molecule.read_xyz_string(input_data)
    else:
        mol = input_data

    labels = list(mol.get_labels())
    bonds = sorted(_geometry_bonds(mol))
    atom_symbols = ",".join(labels)
    bond_edges = str(bonds)
    return atom_symbols, bond_edges


def _valid_multiplicity(mol_obj, charge: int) -> int:
    """Return 1 (singlet) or 2 (doublet); warn on TM detection."""
    n_elec = mol_obj.number_of_electrons()
    mult = 1 if n_elec % 2 == 0 else 2
    if any(sym in FIRST_ROW_TM for sym in mol_obj.get_labels()):
        log.warning(
            "Transition metal detected (charge %d -> mult %d). "
            "Higher spin states may be more stable -- verify manually.",
            charge, mult,
        )
    return mult


def _mol_from_smiles(smiles: str, charge: int = 0,
                     mult: Optional[int] = None):
    """
    Build a 3-D VeloxChem Molecule from SMILES using VeloxChem's own
    read_smiles() (which handles 3D embedding internally).

    Parameters
    ----------
    smiles : str
    charge : int   -- formal charge (default 0).
    mult   : int or None -- spin multiplicity. If None, inferred from
             electron count (1 = singlet, 2 = doublet).
    """
    vx_mol = vlx.Molecule.read_smiles(smiles)
    if vx_mol is None or vx_mol.number_of_atoms() == 0:
        raise ValueError(f"VeloxChem could not parse SMILES: {smiles!r}")
    vx_mol.set_charge(charge)
    resolved_mult = mult if mult is not None else _valid_multiplicity(vx_mol, charge)
    vx_mol.set_multiplicity(resolved_mult)
    return vx_mol

def _scalar_from_h5(value):
    """Convert HDF5 scalar/bytes/numpy scalar to plain Python type."""
    if isinstance(value, bytes):
        return value.decode("utf-8")
    if isinstance(value, np.generic):
        return value.item()
    return value


def _load_gibbs_from_h5(path: str) -> GibbsResult:
    """Load a previously saved GibbsResult from HDF5."""
    kwargs = {}
    solvation_data = {}

    with h5py.File(path, "r") as f:
        for key in f.keys():
            val = _scalar_from_h5(f[key][()])

            if key.startswith("solvation_data_"):
                solvation_name = key[len("solvation_data_"):]
                solvation_data[solvation_name] = float(val)
            else:
                kwargs[key] = val

    # normalize types expected by GibbsResult
    kwargs["g_total"] = float(kwargs.get("g_total", 0.0))
    kwargs["charge"] = int(kwargs.get("charge", 0))
    kwargs["multiplicity"] = int(kwargs.get("multiplicity", 1))
    kwargs["scf_solvent"] = float(kwargs.get("scf_solvent", 0.0))
    kwargs["scf_vacuum"] = float(kwargs.get("scf_vacuum", 0.0))
    kwargs["g_corr"] = float(kwargs.get("g_corr", 0.0))
    kwargs["geometry_xyz"] = str(kwargs.get("geometry_xyz", ""))
    kwargs["is_fragmented"] = bool(kwargs.get("is_fragmented", False))
    kwargs["used_vertical_fallback"] = bool(
        kwargs.get("used_vertical_fallback", False)
    )
    kwargs["vertical_fallback_reason"] = str(
        kwargs.get("vertical_fallback_reason", "")
    )
    kwargs["skeleton_smiles"] = str(kwargs.get("skeleton_smiles", ""))
    kwargs["atom_symbols"] = str(kwargs.get("atom_symbols", ""))
    kwargs["bond_edges"] = str(kwargs.get("bond_edges", ""))
    kwargs["label"] = str(kwargs.get("label", ""))
    kwargs["mm_corr_available"] = bool(kwargs.get("mm_corr_available", True))
    kwargs["solvation_data"] = solvation_data

    return GibbsResult(**kwargs)

def _save_to_h5(path: str, result: GibbsResult) -> None:
    """Persist a GibbsResult to HDF5 from MPI rank 0 only.

    Non-rank-0 MPI processes return immediately, so all ranks may call this
    helper safely but only rank 0 touches the HDF5 file. There is deliberately
    no MPI barrier here.
    """
    if not _is_rank0():
        return

    if os.path.exists(path):
        log.warning("Overwriting HDF5 file: %s", path)

    with h5py.File(path, "w") as f:
        for key, val in result.as_dict().items():
            if val is None:
                continue
            try:
                f.create_dataset(key, data=val)
            except TypeError:
                f.create_dataset(key, data=str(val))
        f.flush()

def _run_sp(
    mol_obj,
    basis_name: str,
    xcfun: str,
    ri_jk: bool,
    dispersion: bool,
    solvation: Optional[str],
    mult: int,
    smd_solvent: Optional[str] = None,
    cpcm_epsilon: Optional[float] = None,
    return_objects: bool = False,
) -> dict:
    """Run one DFT single-point.

    If return_objects=False, return only small scalar values and explicitly
    release the VeloxChem driver/basis before returning.
    """
    drv = vlx.ScfUnrestrictedDriver() if mult > 1 else vlx.ScfRestrictedDriver()

    drv.xcfun = xcfun
    drv.conv_thresh = 1e-6
    drv.ri_jk = ri_jk
    drv.max_iter = 200
    drv.dispersion = dispersion
    drv.solvation_model = solvation

    if solvation == "smd" and smd_solvent:
        drv.smd_solvent = smd_solvent
    elif solvation == "cpcm" and cpcm_epsilon is not None and hasattr(drv, "cpcm_epsilon"):
        drv.cpcm_epsilon = cpcm_epsilon

    basis = vlx.MolecularBasis.read(mol_obj, basis_name)
    results = _mpi_compute(lambda: drv.compute(mol_obj, basis), "single-point SCF")

    def extract_scalars():
        clean = {}
        for key in ("scf_energy", "energy", "smd_energy",
                    "smd_solvation_energy", "solvation_energy"):
            if key in results:
                clean[key] = float(results[key])
        if "scf_energy" not in clean and "energy" in clean:
            clean["scf_energy"] = clean["energy"]
        if "scf_energy" not in clean:
            raise RuntimeError("SCF returned no electronic energy.")
        return clean

    clean = _mpi_root_value(extract_scalars, "single-point result")
    if return_objects:
        # Driver/basis objects stay local: never pickle/broadcast them.
        local_results = dict(results) if isinstance(results, dict) else {}
        local_results.update(clean)
        local_results["scf_driver"] = drv
        local_results["basis"] = basis
        return local_results

    # Explicitly release big objects before the next SCF.
    del results
    del basis
    del drv

    _cleanup_memory("_run_sp finished")

    return clean


# ---------------------------------------------------------------------------
# Harmonic thermochemistry (self-contained, no VibrationalAnalysis needed)
# ---------------------------------------------------------------------------

def _thermal_gibbs(
    mol_obj,
    frequencies_cm: np.ndarray,
    temperature: float = 298.15,
    pressure: float = 101325.0,
) -> tuple:
    """
    Full ideal-gas harmonic-oscillator / rigid-rotor Gibbs free energy
    in Hartree, including translational, rotational, and vibrational
    contributions.

    Returns
    -------
    tuple : (G_vib_only, G_trans + G_rot + G_vib)
        G_vib_only    -- purely vibrational contribution (Hartree).
                        Use this for pKa and potentials so that
                        translational/rotational terms cancel correctly
                        between states.
        G_full        -- complete thermal correction including trans + rot.
                        Stored for reference but not used in thermochemistry.

    Why vib-only for thermochemistry
    ---------------------------------
    For isoatomic reactions (ET: M -> M+, M -> M-) the trans/rot terms are
    nearly identical for both states and cancel in the energy difference.
    For proton-transfer reactions (pKa: M -> M_dep- + H+) the proton's
    trans/rot contribution is already absorbed into G_PROTON_AQ = -0.43073 au
    (Tissandier 1998), so adding trans/rot again from the MM correction
    double-counts it and gives a wrong pKa.  Using only the vibrational
    correction avoids both problems.
        ------------------------------------------------
    Modes below 10 cm^-1 (translations, rotations, numerical noise) and
    imaginary modes (negative frequencies) are skipped.

    Parameters
    ----------
    mol_obj        : VeloxChem Molecule -- provides masses and coordinates.
    frequencies_cm : ndarray -- MM frequencies in cm^-1 (from MMHessianDriver).
    temperature    : float   -- temperature in Kelvin (default 298.15 K).
    pressure       : float   -- pressure in Pa (default 101325 Pa = 1 atm).

    Returns
    -------
    float : G in Hartree  (to be subtracted from E_MM to give G_corr).
    """
    # ---- physical constants ------------------------------------------
    h      = 6.62607015e-34     # J*s
    k_B    = 1.380649e-23      # J/K
    N_A    = 6.02214076e23     # mol^-1
    R      = k_B * N_A         # J/mol/K
    c      = 2.99792458e10     # cm/s
    pi     = np.pi
    amu    = 1.66053906660e-27  # kg
    J_to_Ha     = 1.0 / 4.3597447222e-18   # J/molecule -> Hartree
    JpMol_to_Ha = J_to_Ha / N_A            # J/mol      -> Hartree
    ang_to_m = 1e-10

    kT = k_B * temperature     # J/molecule (for partition function arguments)
    RT = R  * temperature      # J/mol      (for molar H and G)

    # ---- molecular mass ----------------------------------------------
    # Use VeloxChem's masses (amu), convert to kg
    masses_amu = np.array(mol_obj.get_masses(), dtype=float)  # (N,) in amu
    M_kg       = float(np.sum(masses_amu)) * amu  # total mass in kg

    # ---- moments of inertia ------------------------------------------
    coords_ang = mol_obj.get_coordinates_in_angstrom()   # (N, 3) A
    coords_m   = coords_ang * ang_to_m
    masses_kg  = masses_amu * amu

    # Centre of mass
    com = np.sum(masses_kg[:, None] * coords_m, axis=0) / M_kg
    r   = coords_m - com   # (N, 3) relative coords in m

    # Inertia tensor
    I = np.zeros((3, 3))
    for i, (m, ri) in enumerate(zip(masses_kg, r)):
        I[0, 0] += m * (ri[1]**2 + ri[2]**2)
        I[1, 1] += m * (ri[0]**2 + ri[2]**2)
        I[2, 2] += m * (ri[0]**2 + ri[1]**2)
        I[0, 1] -= m * ri[0] * ri[1]
        I[0, 2] -= m * ri[0] * ri[2]
        I[1, 2] -= m * ri[1] * ri[2]
    I[1, 0] = I[0, 1]
    I[2, 0] = I[0, 2]
    I[2, 1] = I[1, 2]

    I_eigs = np.sort(np.linalg.eigvalsh(I))   # (3,) ascending

    # Detect linear molecule: smallest moment negligible
    is_linear = (I_eigs[0] < 1e-44)   # ~1e-44 kg*m2 threshold
    sigma = 1   # symmetry number (conservative default)

    # ---- translational partition function (Sackur-Tetrode) -----------
    # q_trans = (2pi M kT / h2)^(3/2) * kT/P   (per molecule)
    # Molar entropy:  S_trans = R * (ln(q_trans) + 5/2)
    # Molar enthalpy: H_trans = 5/2 * RT  (3/2 kT kinetic + kT pV work)
    # Molar G_trans  = H_trans - T * S_trans
    lam_th  = h / np.sqrt(2 * pi * M_kg * kT)   # thermal de Broglie wavelength
    q_trans = (kT / pressure) / lam_th**3        # dimensionless, per molecule

    H_trans = 2.5 * RT                            # J/mol
    S_trans = R * (np.log(q_trans) + 2.5)         # J/mol/K  (Sackur-Tetrode)
    G_trans = H_trans - temperature * S_trans      # J/mol

    # ---- rotational partition function (rigid rotor) -----------------
    if mol_obj.number_of_atoms() == 1:
        G_rot = 0.0

    elif is_linear:
        I_rot = I_eigs[1]
        if I_rot < 1e-50:
            G_rot = 0.0
        else:
            q_rot = (8 * pi**2 * I_rot * kT) / (sigma * h**2)
            H_rot = RT                             # J/mol
            S_rot = R * (np.log(q_rot) + 1.0)     # J/mol/K
            G_rot = H_rot - temperature * S_rot    # J/mol

    else:
        I_A, I_B, I_C = I_eigs
        if I_A < 1e-50 or I_B < 1e-50 or I_C < 1e-50:
            G_rot = 0.0
        else:
            q_rot = (pi**0.5 / sigma) * np.sqrt(
                (8 * pi**2 * I_A * kT / h**2)
                * (8 * pi**2 * I_B * kT / h**2)
                * (8 * pi**2 * I_C * kT / h**2)
            )
            H_rot = 1.5 * RT                       # J/mol
            S_rot = R * (np.log(q_rot) + 1.5)      # J/mol/K
            G_rot = H_rot - temperature * S_rot     # J/mol

    # ---- vibrational partition function (quasi-RRHO, molar) ----------
    # Each mode contributes:
    #   U_i   = N_A * h*nu * (0.5 + 1/(exp(x)-1))    J/mol
    #   S_i   = R   * (x/(exp(x)-1) - ln(1-exp(-x))) J/mol/K
    #   G_i   = U_i - T * S_i                         J/mol
    # where x = h*nu / (k_B * T)
    cutoff       = 10.0   # cm^-1 -- quasi-RRHO floor
    sorted_freqs = np.sort(frequencies_cm)
    n_skip       = 6      # always skip 6 translations + rotations
    vib_freqs    = sorted_freqs[n_skip:]   # 3N-6 genuine modes

    G_vib_J = 0.0   # accumulate in J/mol
    for nu in vib_freqs:
        if nu <= 0.0:
            continue

        nu_eff = max(nu, cutoff)
        hnu    = h * nu_eff * c   # J per quantum (single molecule)

        if temperature < 1e-6:
            G_vib_J += N_A * 0.5 * hnu   # ZPE only, molar
            continue

        x = hnu / kT   # dimensionless

        if x > 700:
            G_vib_J += N_A * 0.5 * hnu
            continue

        exp_x  = np.exp(x)
        U_i    = N_A * hnu * (0.5 + 1.0 / (exp_x - 1.0))   # J/mol
        S_i    = R   * (x  / (exp_x - 1.0) - np.log(1.0 - np.exp(-x)))  # J/mol/K
        G_vib_J += U_i - temperature * S_i

    G_vib = G_vib_J * JpMol_to_Ha   # J/mol -> Hartree

    # ---- convert J/mol -> Hartree and return -------------------------
    G_trans_Ha  = G_trans * JpMol_to_Ha
    G_rot_Ha    = G_rot   * JpMol_to_Ha
    G_trans_rot = G_trans_Ha + G_rot_Ha
    # G_vib already in Hartree

    return G_vib, G_trans_rot, G_vib + G_trans_rot


# ---------------------------------------------------------------------------
# Bond perception from DFT geometry
# ---------------------------------------------------------------------------

def _geometry_bonds(mol_obj, scale: float = 1.2) -> set:
    """
    Detect bonded atom pairs using VeloxChem's own connectivity matrix.

    Returns
    -------
    set of (int, int) -- 0-based, always (min, max) ordered.
    """
    conn  = mol_obj.get_connectivity_matrix()
    n     = mol_obj.number_of_atoms()
    bonds = set()
    for i in range(n):
        for j in range(i + 1, n):
            if conn[i, j] == 1:
                bonds.add((i, j))
    return bonds


# ---------------------------------------------------------------------------
# xTB Gibbs thermal correction
# ---------------------------------------------------------------------------

def _xtb_gibbs_correction(
    mol_obj,
    temperature: float = 298.15,
) -> tuple:
    """
    Compute the Gibbs thermal correction using xTB + VeloxChem VibrationalAnalysis.

    VibrationalAnalysis.compute() returns a dict with:
      'gibbs_free_energy' -- G = E_elec(xTB) + ZPE + H_vib + H_trans + H_rot
                             - T*(S_vib + S_trans + S_rot)  (Hartree)

    The xTB electronic energy is available as vib.hessian_driver.elec_energy.

    The thermal correction added on top of the DFT single-point is:

        g_corr = gibbs_free_energy - elec_energy(xTB)
               = ZPE + H_vib + H_trans + H_rot - T*(S_vib + S_trans + S_rot)

    This is the standard composite protocol: DFT provides the electronic
    energy reference, xTB provides the thermal correction.

    Parameters
    ----------
    mol_obj     : VeloxChem Molecule at the DFT-optimised geometry.
    temperature : float -- temperature in Kelvin (default 298.15 K).

    Returns
    -------
    float : g_corr in Hartree  (gibbs_free_energy - elec_energy).
    """
    from veloxchem import XtbDriver, VibrationalAnalysis

    xtb_drv = XtbDriver()
    
    vib = VibrationalAnalysis(xtb_drv)
    
    vib.temperature = temperature

    vib_results = _mpi_compute(lambda: vib.compute(mol_obj), "xTB frequencies")

    def extract_correction():
        return (float(vib_results["gibbs_free_energy"])
                - float(vib.hessian_driver.elec_energy))

    return _mpi_root_value(extract_correction, "xTB Gibbs correction")



def _scf_gibbs_correction(
    mol_obj,
    basis_name: str,
    xcfun: str,
    temperature: float = 298.15,
    ri_jk: bool = False,
    dispersion: bool = True,
    solvation: Optional[str] = None,
    mult: Optional[int] = None,
    smd_solvent: Optional[str] = None,
    cpcm_epsilon: Optional[float] = None,
) -> float:
    """
    Compute a harmonic Gibbs thermal correction from an SCF/DFT Hessian.

    The returned quantity is the additive thermal correction

        g_corr = G(SCF) - E_elec(SCF)

    suitable for the composite free-energy expression

        G_total = E_SP(solvent) + g_corr
    """
    from veloxchem import VibrationalAnalysis

    if mult is None:
        mult = int(mol_obj.get_multiplicity())

    scf_drv = vlx.ScfUnrestrictedDriver() if mult > 1 else vlx.ScfRestrictedDriver()
    scf_drv.xcfun = xcfun
    scf_drv.conv_thresh = 1.0e-6
    scf_drv.ri_jk = ri_jk
    scf_drv.max_iter = 200
    scf_drv.dispersion = dispersion


    basis = vlx.MolecularBasis.read(mol_obj, basis_name)
    scf_results = _mpi_compute(lambda: scf_drv.compute(mol_obj, basis), "frequency SCF")

    vib = VibrationalAnalysis(scf_drv)
    vib.temperature = temperature

    vib_results = _mpi_compute(lambda: vib.compute(mol_obj, basis), "SCF frequencies")

    def extract_correction():
        gibbs = float(vib_results["gibbs_free_energy"])

        e_scf = None
        hess_drv = getattr(vib, "hessian_driver", None)
        if hess_drv is not None and hasattr(hess_drv, "elec_energy"):
            try:
                e_scf = float(hess_drv.elec_energy)
            except Exception:
                e_scf = None
        if e_scf is None and hasattr(scf_drv, "elec_energy"):
            try:
                e_scf = float(scf_drv.elec_energy)
            except Exception:
                e_scf = None
        if e_scf is None and isinstance(scf_results, dict) and "scf_energy" in scf_results:
            e_scf = float(scf_results["scf_energy"])
        if e_scf is None:
            raise RuntimeError("Could not determine SCF electronic energy for Gibbs correction.")

        g_corr = gibbs - e_scf
        log.debug(
            "_scf_gibbs_correction: G(SCF)=%.6f  E_elec(SCF)=%.6f  g_corr=%.6f au",
            gibbs, e_scf, g_corr,
        )
        return g_corr

    return _mpi_root_value(extract_correction, "SCF Gibbs correction")


def _repair_ff_bonds(ff_gen, mol_obj, scale: float = 1.2) -> int:
    """
    Add any bonds present in the DFT geometry but missing from the GAFF
    force field, then rebuild the topology so angles/dihedrals are consistent.

    This is the primary defence against GAFF mis-typing radical cations and
    other unusual charge states: their bonding topology is taken as ground
    truth from the DFT-optimised geometry rather than from GAFF's atom-type
    perception.

    Force constant scaling
    ----------------------
    Missing bonds are added with a force constant scaled from a reference
    C-C aromatic value by the inverse square of the actual bond length::

        k = k_ref * (r_ref / r_actual)2

    where k_ref = 200 000 kJ/mol/nm2 and r_ref = 0.140 nm.  This gives
    a stiff but not unreasonable constraint that keeps the Hessian positive
    definite without requiring an accurate GAFF type assignment.

    Parameters
    ----------
    ff_gen  : MMForceFieldGenerator -- modified in place.
    mol_obj : VeloxChem Molecule -- the optimised geometry.
    scale   : float -- covalent radius tolerance (default 1.2).

    Returns
    -------
    int : number of bonds added.
    """
    geom_bonds = _geometry_bonds(mol_obj, scale)

    ff_bonds = set()
    for i, j in ff_gen.bonds:
        ff_bonds.add((min(i, j), max(i, j)))

    missing = geom_bonds - ff_bonds
    if not missing:
        return 0

    coords = mol_obj.get_coordinates_in_angstrom()
    k_ref  = 200_000.0   # kJ/mol/nm2
    r_ref  = 0.140       # nm

    for i, j in sorted(missing):
        r_nm = float(np.linalg.norm(coords[i] - coords[j])) * 0.1
        r_nm = max(r_nm, 0.05)
        log.info(
            "  Bond repair: adding bond %d-%d  r=%.3f nm  "
            "k=%.0f kJ/mol/nm2 [geometry-based]",
            i + 1, j + 1, r_nm, k_ref * (r_ref / r_nm) ** 2,
        )
        # add_bond updates connectivity_matrix in place (expects 1-based)
        ff_gen.add_bond([i + 1, j + 1])

    n_added = len(missing)

    # Rebuild topology so angles, dihedrals, and impropers are all consistent
    # with the corrected connectivity.
    ff_gen.create_topology(mol_obj, resp=False)

    # Override force constants for the repaired bonds with distance-scaled values
    for i, j in sorted(missing):
        key = (min(i, j), max(i, j))
        if key not in ff_gen.bonds:
            key = (max(i, j), min(i, j))
        if key in ff_gen.bonds:
            r_nm = float(np.linalg.norm(coords[i] - coords[j])) * 0.1
            r_nm = max(r_nm, 0.05)
            ff_gen.bonds[key]["force_constant"] = k_ref * (r_ref / r_nm) ** 2
            ff_gen.bonds[key]["comment"] += " [geometry-repaired]"

    return n_added


# ---------------------------------------------------------------------------
# MM Gibbs correction  (no VibrationalAnalysis dependency)
# ---------------------------------------------------------------------------

def _mm_gibbs_correction(
    mol_obj,
    hessian_step_size: float,
    openmm_platform: str,
    temperature: float = 298.15,
    workdir: Optional[str] = None,
) -> float:
    """
    Compute G_corr = G_thermal(MM) - E_MM in Hartree.

    This helper no longer creates transient per-rank scratch directories.
    If a work directory is supplied by the caller, all auxiliary files are
    written there. If no directory is supplied, a deterministic local
    ``_vlx_mm_gibbs_work`` directory is used.
    """
    from veloxchem import MMForceFieldGenerator, MMHessianDriver

    if workdir is None:
        formula = _mol_formula(mol_obj)
        charge = int(mol_obj.get_charge())
        mult = int(mol_obj.get_multiplicity())
        workdir = os.path.join(
            os.getcwd(),
            "_vlx_mm_gibbs_work",
            f"{formula}_q{charge}_m{mult}_rank{MPI_RANK}",
        )

    if _is_rank0():
        os.makedirs(workdir, exist_ok=True)
    _barrier()

    # ---- 1. Force field (EEM charges, no QM) ---------------------
    ff_gen = MMForceFieldGenerator()
    ff_gen.molecule_name = os.path.join(workdir, "mol")
    ff_gen.create_topology(mol_obj, resp=False)

    # ---- 2. Bond repair ------------------------------------------
    # Check that every bond in the DFT geometry is present in the GAFF
    # topology. Missing bonds are added with geometry-derived force constants.
    n_repaired = _repair_ff_bonds(ff_gen, mol_obj)
    if n_repaired:
        log.warning(
            "  Bond repair: %d bond(s) missing from GAFF topology added "
            "from DFT geometry with scaled force constants. Thermal correction "
            "for this state is approximate.",
            n_repaired,
        )

    # ---- 3. Numerical MM Hessian + frequencies -------------------
    hess_drv = MMHessianDriver()
    hess_drv.step_size = hessian_step_size
    hess_drv.openmm_platform = openmm_platform
    hess_drv.compute(mol_obj, ff_gen)

    # Sanity check: after skipping the 6 lowest modes (translations +
    # rotations), count how many genuine vibrational modes are negative.
    n_atoms = mol_obj.number_of_atoms()
    n_internal = max(1, 3 * n_atoms - 6)
    sorted_freqs = np.sort(hess_drv.frequencies)
    internal_freqs = sorted_freqs[6:]
    n_negative = int(np.sum(internal_freqs < -10.0))
    if n_negative > max(1, n_internal // 5):
        raise ValueError(
            f"MM Hessian has {n_negative}/{n_internal} negative internal "
            f"frequencies (< -10 cm^-1) -- GAFF force field cannot describe "
            f"charge={mol_obj.get_charge()}, mult={mol_obj.get_multiplicity()}. "
            f"Most negative: {internal_freqs[0]:.1f} cm^-1."
        )

    # ---- 4. Vibrational and rigid-body thermal corrections -------
    g_vib, g_trans_rot, g_full = _thermal_gibbs(
        mol_obj, hess_drv.frequencies, temperature
    )

    log.debug(
        "_mm_gibbs_correction: G_vib=%.6f  G_trans_rot=%.6f  G_full=%.6f au",
        g_vib, g_trans_rot, g_full,
    )
    return g_vib, g_trans_rot, g_full

def _equiv_atom_groups(mol_obj) -> list[list[int]]:
    """
    Return 0-based equivalence groups from VeloxChem/GAFF atom typing.

    Example output:
        [[12, 17], [4, 6], [14, 19], ...]
    """
    #from veloxchem import atomtypeidentifier
    try:
        idtf = AtomTypeIdentifier()

        # Generates the internal typing needed before identify_equivalences()
        idtf.generate_gaff_atomtypes(mol_obj)
        idtf.identify_equivalences()
        
        equiv = getattr(idtf, "equivalent_charges", "") or ""
        if not equiv:
            return []

        groups: list[list[int]] = []
        for chunk in str(equiv).split(","):
            chunk = chunk.strip()
            if not chunk:
                continue

            parts = [x.strip() for x in chunk.split("=") if x.strip()]
            if len(parts) < 2:
                continue

            try:
                # VeloxChem uses 1-based atom numbering here -> convert to 0-based
                group = sorted({int(x) - 1 for x in parts})
            except ValueError:
                continue

            if len(group) > 1:
                groups.append(group)

        return groups

    except Exception as exc:
        log.warning("Equivalence detection failed; using all protic sites. Reason: %s", exc)
        return []


def _unique_sites_by_equivalence(site_indices: list[int], equiv_groups: list[list[int]]) -> list[int]:
    """
    Keep one representative per equivalence group, preserving ascending order.

    Any site not present in an equivalence group is kept as-is.
    """
    sites = sorted(set(site_indices))
    if not sites or not equiv_groups:
        return sites

    rep_map: dict[int, int] = {}

    for group in equiv_groups:
        members_in_sites = sorted(i for i in group if i in sites)
        if not members_in_sites:
            continue
        rep = members_in_sites[0]
        for idx in members_in_sites:
            rep_map[idx] = rep

    unique_sites: list[int] = []
    seen_reps: set[int] = set()

    for idx in sites:
        rep = rep_map.get(idx, idx)
        if rep in seen_reps:
            continue
        seen_reps.add(rep)
        unique_sites.append(rep)

    return unique_sites


# ---------------------------------------------------------------------------
# Main calculator class
# ---------------------------------------------------------------------------

class RedoxCalculator:
    """
    Compute reduction potentials and pKa values via a composite QM/xTB protocol.

    Thermodynamic cycle
    -------------------
    ::

        G_total = E_SP(solvent, basis_sp, xcfun_sp)
                + G_vib(xTB) + G_trans_rot(xTB)

    The thermal correction can be selected with ``gibbs_correction_method``:
    ``"xtb"`` uses xTB/VibrationalAnalysis, ``"scf"`` uses an SCF Hessian,
    and ``"none"`` skips the correction entirely so ``G_total = E_SP(solvent)``.

    Parameters
    ----------
    output_folder : str
        Directory for HDF5 output files (created if absent).
        Default: ``"redox_results"``.
    basis_opt : str
        Basis set for DFT geometry optimisation. Default: ``"def2-SVP"``.
    basis_sp : str
        Basis set for DFT single-point energies. Default: ``"def2-SVPD"``.
    xcfun_opt : str
        XC functional for geometry optimisation. Default: ``"b3lyp"``.
    xcfun_sp : str
        XC functional for single-point energies. Default: ``"b3lyp"``.
    solvation_model : str or None
        Implicit solvent model. Default: ``"smd"``.
    pH : float
        Solution pH. Default: ``7.0``.
    temperature : float
        Temperature in Kelvin. Default: ``298.15``.
    ri_jk : bool
        Use RI-JK density fitting for single-points. Default: ``True``.
    sp_dispersion : bool
        Apply D3BJ dispersion to single-points. Default: ``True``.
    second_oxidation : bool
        Also compute M++ and the second oxidation potential E_ox2 (M+ -> M++).
        Default: ``False``.
    second_reduction : bool
        Also compute M-- and the second reduction potential E_red2 (M- -> M--).
        Default: ``False``.
    from_neutral_geometry : bool
        Build M+ / M- and the protonated / deprotonated states from the
        optimised neutral geometry and optimise them directly, instead of
        running a separate conformer search for each state.
        Default: ``False``.
    """

    def __init__(
        self,
        output_folder: str = "redox_results",
        basis_opt: str = "def2-SVP",
        basis_sp: str = "def2-tzvp",
        xcfun_opt: str = "b3lyp",
        xcfun_sp: str = "b3lyp",
        solvation_model: str = "smd",
        smd_solvent: str = "water",
        conformer_use_solvent: bool = True,
        conformer_cpcm_epsilon: float = 78.39,
        max_conformers: int = 5,
        conformer_basis: str = "def2-svp",
        gibbs_correction_method: str = "none",
        scf_gibbs_basis: Optional[str] = None,
        scf_gibbs_xcfun: Optional[str] = None,
        scf_gibbs_solvation: Optional[str] = None,
        pH: float = 7.0,
        temperature: float = 298.15,
        ri_jk: bool = True,
        sp_dispersion: bool = True,
        rerun_spin_density: bool = False,
        conformer_dynamics_solvent: str = "explicit",
        conformer_explicit_solvent: str = "spce",
        conformer_explicit_neutralize: bool = False,
        conformer_explicit_nonbonded_cutoff_nm: float = 1.0,
        conformer_explicit_minimize_iterations: int = 2000,
        conformer_explicit_equilibration_steps: int = 2000,
        conformer_explicit_equilibration_temperature: float = 300.0,
        conformer_explicit_sampling_steps: int = 20000,
        conformer_explicit_sampling_snapshots: int = 200,
        conformer_explicit_sampling_temperature: float = 1000.0,
        conformer_explicit_langevin_friction_ps: float = 1.0,
        conformer_explicit_timestep_fs: float = 0.5,
        from_neutral_geometry: bool = False,
        second_oxidation: bool = False,
        second_reduction: bool = False,

    ) -> None:
        self.output_folder = output_folder
        self.basis_opt = basis_opt
        self.basis_sp = basis_sp
        self.xcfun_opt = xcfun_opt
        self.xcfun_sp = xcfun_sp
        self.solvation_model = solvation_model
        self.smd_solvent = smd_solvent
        self.conformer_use_solvent = conformer_use_solvent
        self.conformer_cpcm_epsilon = conformer_cpcm_epsilon
        self.max_conformers = max_conformers
        self.conformer_basis = conformer_basis
        self.gibbs_correction_method = str(gibbs_correction_method).strip().lower()
        if self.gibbs_correction_method in {"no", "off", "skip", "zero"}:
            self.gibbs_correction_method = "none"
        if self.gibbs_correction_method not in {"none", "xtb", "scf"}:
            raise ValueError(
                f"Unsupported gibbs_correction_method {gibbs_correction_method!r}. "
                "Use 'none', 'xtb', or 'scf'."
            )
        self.scf_gibbs_basis = scf_gibbs_basis or basis_opt
        self.scf_gibbs_xcfun = scf_gibbs_xcfun or xcfun_opt
        self.scf_gibbs_solvation = scf_gibbs_solvation
        self.pH = pH
        self.temperature = temperature
        self.ri_jk = ri_jk
        self.sp_dispersion = sp_dispersion
        self.rerun_spin_density = rerun_spin_density
        self.from_neutral_geometry = bool(from_neutral_geometry)
        self.second_oxidation = bool(second_oxidation)
        self.second_reduction = bool(second_reduction)

        # OpenMM conformer-dynamics solvent model.  The large-conformer branch
        # defaults to explicit CSPC/E water.  Set conformer_dynamics_solvent=
        # "implicit" to recover the previous GB-style OpenMM sampling path.
        self.conformer_dynamics_solvent = str(conformer_dynamics_solvent).strip().lower()
        if self.conformer_dynamics_solvent not in {"explicit", "implicit"}:
            raise ValueError(
                "conformer_dynamics_solvent must be 'explicit' or 'implicit', "
                f"got {conformer_dynamics_solvent!r}."
            )
        self.conformer_explicit_solvent = str(conformer_explicit_solvent).strip().lower()
        self.conformer_explicit_neutralize = bool(conformer_explicit_neutralize)
        self.conformer_explicit_nonbonded_cutoff_nm = float(conformer_explicit_nonbonded_cutoff_nm)
        self.conformer_explicit_minimize_iterations = int(conformer_explicit_minimize_iterations)
        self.conformer_explicit_equilibration_steps = int(conformer_explicit_equilibration_steps)
        self.conformer_explicit_equilibration_temperature = float(conformer_explicit_equilibration_temperature)
        self.conformer_explicit_sampling_steps = int(conformer_explicit_sampling_steps)
        self.conformer_explicit_sampling_snapshots = int(conformer_explicit_sampling_snapshots)
        self.conformer_explicit_sampling_temperature = float(conformer_explicit_sampling_temperature)
        self.conformer_explicit_langevin_friction_ps = float(conformer_explicit_langevin_friction_ps)
        self.conformer_explicit_timestep_fs = float(conformer_explicit_timestep_fs)

        self._solvation_registry: dict[str, dict[str, float]] = {}
        if _is_rank0():
            os.makedirs(self.output_folder, exist_ok=True)
        _barrier()

    def _state_h5_path(self, mol_obj, label: str, file_tag: str = "") -> str:
        """Return the exact HDF5 path for one state."""
        charge = int(mol_obj.get_charge())
        mult = _valid_multiplicity(mol_obj, charge)
        formula = _mol_formula(mol_obj)
        suffix = f"_{file_tag}" if file_tag else ""
        file_name_base = f"{formula}_q{charge}_m{mult}_{label}{suffix}"
        return os.path.join(self.output_folder, f"{file_name_base}.h5")

    def _file_tag_from_filename(self, fname: str, label: str) -> str:
        """
        Extract the trailing run tag from an HDF5 filename using the stored
        state label.

        Examples
        --------
        C15H14N2O3S_q0_m1_M_row1.h5           -> row1
        C15H14N2O3S_q0_m1_M_iso0.h5           -> iso0
        C15H14N2O3S_q0_m1_M.h5                -> ""
        C15H15N2O3S_q1_m1_MH+_site3_iso0.h5   -> iso0
        """
        stem = fname[:-3] if fname.endswith(".h5") else fname
        bare = f"_{label}"
        tagged = f"_{label}_"

        if stem.endswith(bare):
            return ""

        idx = stem.rfind(tagged)
        if idx == -1:
            return ""

        return stem[idx + len(tagged):]

    def _result_graph_and_formula(
        self,
        result: GibbsResult,
    ) -> tuple[Optional[nx.Graph], Optional[str]]:
        """Rebuild an all-atom graph + formula from a saved GibbsResult."""
        try:
            if result.atom_symbols and result.bond_edges:
                return _graph_from_atom_symbols_and_bond_edges(
                    str(result.atom_symbols),
                    str(result.bond_edges),
                )
            if result.geometry_xyz:
                mol = vlx.Molecule.read_xyz_string(str(result.geometry_xyz))
                return _all_atom_graph(mol), _mol_formula(mol)
        except Exception as exc:
            log.debug(
                "Could not rebuild graph for saved state %s: %s",
                result.label,
                exc,
            )
        return None, None

    def _find_existing_state_by_structure(
        self,
        mol_obj,
        *,
        exact_label: Optional[str] = None,
        label_prefixes: Optional[tuple[str, ...]] = None,
    ) -> tuple[Optional[GibbsResult], Optional[str], Optional[str]]:
        """
        Find an existing saved state by structural identity rather than by
        exact filename.

        Matching criteria
        -----------------
        - charge
        - multiplicity
        - full molecular formula
        - all-atom graph isomorphism (including hydrogens)

        Optionally restrict by an exact label or by label prefix(es). This is
        used to recover the correct existing iso-tag for a molecule even when
        filenames are not based on row indices.
        """
        if not os.path.isdir(self.output_folder):
            return None, None, None

        charge = int(mol_obj.get_charge())
        mult = _valid_multiplicity(mol_obj, charge)
        mol_obj.set_multiplicity(mult)

        query_formula = _mol_formula(mol_obj)
        query_graph = _all_atom_graph(mol_obj)
        nm = isomorphism.categorical_node_match("element", None)

        matches: list[tuple[GibbsResult, str, str]] = []

        for fname in os.listdir(self.output_folder):
            if not fname.endswith('.h5'):
                continue

            path = os.path.join(self.output_folder, fname)
            try:
                result = _load_gibbs_from_h5(path)
            except Exception as exc:
                log.debug("Could not load existing state %s: %s", path, exc)
                continue

            if exact_label is not None and str(result.label) != exact_label:
                continue
            if label_prefixes is not None and not any(
                str(result.label).startswith(prefix) for prefix in label_prefixes
            ):
                continue
            if int(result.charge) != charge:
                continue
            if int(result.multiplicity) != mult:
                continue

            result_graph, result_formula = self._result_graph_and_formula(result)
            if result_graph is None or result_formula is None:
                continue
            if result_formula != query_formula:
                continue
            if len(result_graph) != len(query_graph):
                continue
            if not isomorphism.GraphMatcher(
                result_graph,
                query_graph,
                node_match=nm,
            ).is_isomorphic():
                continue

            tag = self._file_tag_from_filename(fname, str(result.label))
            matches.append((result, path, tag))

        if not matches:
            return None, None, None

        best_res, best_path, best_tag = min(matches, key=lambda item: item[0].g_total)
        return best_res, best_path, best_tag

    def _resolve_run_tag_for_molecule(
        self,
        mol_obj,
        file_tag: str = "",
        row_index: Optional[int] = None,
    ) -> str:
        """
        Choose the run tag for this molecule.

        Priority
        --------
        1. explicit ``file_tag``
        2. existing anchor state (label == 'M') found by structure
        3. ``row_index`` tag
        4. next available iso-tag for this formula

        This lets reruns continue inside the correct existing iso-tagged result
        set instead of creating a new iso-tag every time.
        """
        if file_tag:
            return str(file_tag)

        existing_anchor, existing_path, existing_tag = self._find_existing_state_by_structure(
            mol_obj,
            exact_label='M',
        )
        if existing_anchor is not None:
            log.info(
                "Resolved run tag '%s' from existing anchor state %s",
                existing_tag if existing_tag else '<empty>',
                existing_path,
            )
            return existing_tag or ''

        if row_index is not None:
            return f"row{int(row_index)}"

        return _next_formula_iso_tag(self.output_folder, _mol_formula(mol_obj))
    
    def _get_or_compute_et_state(
        self,
        mol_obj,
        label: str,
        file_tag: str = "",
        vertical_fallback_xyz: Optional[str] = None,
        vertical_fallback_g_corr: Optional[float] = None,
        vertical_fallback_corr_available: bool = True,
        starting_xyz: Optional[str] = None,
    ) -> Optional[GibbsResult]:

        charge = int(mol_obj.get_charge())
        mult = _valid_multiplicity(mol_obj, charge)
        mol_obj.set_multiplicity(mult)

        h5_path = self._state_h5_path(mol_obj, label, file_tag=file_tag)
        existing = None
        existing_path = h5_path

        if os.path.exists(h5_path):
            try:
                existing = _load_gibbs_from_h5(h5_path)
                log.info("Reusing existing ET state from %s", h5_path)
            except Exception as exc:
                log.warning(
                    "Could not load %s (%s). Trying structure-based reuse.",
                    h5_path,
                    exc,
                )

        if existing is None:
            existing, existing_path, existing_tag = (
                self._find_existing_state_by_structure(
                    mol_obj,
                    exact_label=label,
                )
            )

        # Old fragmented ET results were adiabatic calculations on a broken or
        # rearranged structure.  If the neutral reference geometry is now
        # available, replace such a result with the vertical fallback.
        if (
            existing is not None
            and label in ("M+", "M-", "M++", "M--")
            and existing.is_fragmented
            and not existing.used_vertical_fallback
            and vertical_fallback_xyz
        ):
            log.warning(
                "Existing %s state fragmented and has no vertical fallback; "
                "recomputing it at the optimised neutral geometry.",
                label,
            )
            existing = None

        if existing is not None:
            if self.rerun_spin_density and label in ("M+", "M_ox"):
                _status("Rerunning M_ox SCF for spin-density output")

                spin_mol = vlx.Molecule.read_xyz_string(existing.geometry_xyz)
                spin_mol.set_charge(existing.charge)
                spin_mol.set_multiplicity(existing.multiplicity)

                sp_solv = _run_sp(
                    spin_mol,
                    self.basis_sp,
                    self.xcfun_sp,
                    self.ri_jk,
                    self.sp_dispersion,
                    self.solvation_model,
                    existing.multiplicity,
                    smd_solvent=self.smd_solvent,
                    return_objects=True,
                )

                state_name = (
                    str(existing.label)
                    .replace("+", "plus")
                    .replace("-", "minus")
                    .replace("/", "_")
                    .replace("\\", "_")
                    .replace(" ", "_")
                )

                spin_path = self.calculate_spin_density_and_plot_from_scf(
                    result=existing,
                    mol_obj=spin_mol,
                    basis=sp_solv["basis"],
                    scf_driver=sp_solv["scf_driver"],
                    file_tag=Path(existing_path).stem,
                    state_name=state_name,
                )

                _print0(f"Saved M_ox spin-density plot: {spin_path}")

                del sp_solv
                _cleanup_memory("M_ox spin-density rerun finished")

            return existing

        seed_xyz = starting_xyz or vertical_fallback_xyz
        if (
            self.from_neutral_geometry
            and label in ("M+", "M-", "M++", "M--")
            and seed_xyz
        ):
            _status("%s: skipping conformer search, optimising from neutral geometry", label)
            seed = vlx.Molecule.read_xyz_string(seed_xyz)
            seed.set_charge(charge)
            seed.set_multiplicity(mult)
        else:
            seed = self._conformer_search(mol_obj, label)
        return self.compute_gibbs(
            seed,
            label,
            file_tag=file_tag,
            reuse_existing=False,
            vertical_fallback_xyz=vertical_fallback_xyz,
            vertical_fallback_g_corr=vertical_fallback_g_corr,
            vertical_fallback_corr_available=vertical_fallback_corr_available,
        )

    def _get_or_compute_state(self, mol_obj, label: str, file_tag: str = "",
                              conformer_search: bool = False,
                              screening: bool = False) -> Optional[GibbsResult]:
        """
        Reuse a saved GibbsResult by exact filename first, then by structural
        identity, otherwise compute it.

        This allows restarts to recover states even when the folder uses iso
        tags instead of the exact tag requested by the current run.
        """
        charge = int(mol_obj.get_charge())
        mult = _valid_multiplicity(mol_obj, charge)
        mol_obj.set_multiplicity(mult)

        def load_existing():
            h5_path = self._state_h5_path(mol_obj, label, file_tag=file_tag)

            if os.path.exists(h5_path):
                try:
                    log.info("Reusing existing state from %s", h5_path)
                    return _load_gibbs_from_h5(h5_path)
                except Exception as exc:
                    log.warning(
                        "Could not load existing state %s (%s). Will try structure-based reuse.",
                        h5_path,
                        exc,
                    )

            existing, existing_path, existing_tag = self._find_existing_state_by_structure(mol_obj)
            if existing is not None:
                log.info(
                    "Reusing state by structure from %s (saved label=%s, tag=%s)",
                    existing_path,
                    existing.label,
                    existing_tag if existing_tag else '<empty>',
                )
                return existing

            return None

        existing = _mpi_root_value(load_existing, f"{label}: cached state lookup")
        if existing is not None:
            return existing
        if conformer_search:
            mol_obj = self._conformer_search(mol_obj, label)
        return self.compute_gibbs(mol_obj, label, file_tag=file_tag,
                                  screening=screening)


    def _load_existing_run_results(self, file_tag: str = "") -> list[GibbsResult]:
        """
        Load all previously saved GibbsResult files for the current run tag.

        This lets ``run()`` reconstruct an incomplete profile from disk and
        then only calculate the states that are still missing.
        """
        results: list[GibbsResult] = []

        if not os.path.isdir(self.output_folder):
            return results

        suffix = f"_{file_tag}.h5" if file_tag else ".h5"

        for fname in os.listdir(self.output_folder):
            if not fname.endswith(".h5"):
                continue
            if file_tag and not fname.endswith(suffix):
                continue

            path = os.path.join(self.output_folder, fname)
            try:
                results.append(_load_gibbs_from_h5(path))
            except Exception as exc:
                log.debug("Could not load existing run result %s: %s", path, exc)

        return results

    def _best_existing_state(
        self,
        file_tag: str,
        prefixes: tuple[str, ...],
    ) -> Optional[GibbsResult]:
        """
        Return the lowest-G existing state whose label starts with one of the
        requested prefixes, restricted to the current run tag.
        """
        matches = [
            res
            for res in self._load_existing_run_results(file_tag=file_tag)
            if any(str(res.label).startswith(prefix) for prefix in prefixes)
        ]

        if not matches:
            return None

        best = min(matches, key=lambda r: r.g_total)
        log.info(
            "Recovered existing state %s for prefixes %s from run tag %s",
            best.label,
            prefixes,
            file_tag,
        )
        return best

    def _scan_missing_protonation_states(
        self,
        profile: RedoxProfile,
        mol_obj,
        init_charge: int,
        basic_atoms: list[int],
        run_tag: str,
        conformer_search: bool = True,
    ) -> None:
        """
        Ensure MH_plus and MH_rad are present. Reuse any existing state files
        first, then compute only the states that are still missing.
        """
        if profile.MH_plus is not None and profile.MH_rad is not None:
            log.info("Protonation branch already complete from existing files.")
            return

        if not basic_atoms:
            log.warning(
                "No basic site(s) found. MH_plus/MH_rad cannot be generated, so "
                "PCET reduction and protonation pKa values may be incomplete."
            )
            return

        log.info("Scanning %d basic site(s) for protonation.", len(basic_atoms))

        # Every site: optimisation + solvent SP only (screening). The site
        # with the lowest solvent SP then gets the Gibbs correction and the
        # vacuum SP in _select_best_site.
        plus_results = []
        rad_results = []

        for idx in basic_atoms:
            if profile.MH_plus is None:
                plus_results.append(self._get_or_compute_state(
                    self.protonate(mol_obj, idx, init_charge + 1),
                    f"MH+_site{idx}",
                    file_tag=run_tag,
                    conformer_search=conformer_search,
                    screening=True,
                ))

            if profile.MH_rad is None:
                rad_results.append(self._get_or_compute_state(
                    self.protonate(mol_obj, idx, init_charge),
                    f"MH_rad_site{idx}",
                    file_tag=run_tag,
                    conformer_search=conformer_search,
                    screening=True,
                ))

        if profile.MH_plus is None:
            profile.MH_plus = self._select_best_site(plus_results, file_tag=run_tag)
        if profile.MH_rad is None:
            profile.MH_rad = self._select_best_site(rad_results, file_tag=run_tag)

        if profile.MH_plus is None:
            log.warning("No MH_plus state available after protonation scan.")
        if profile.MH_rad is None:
            log.warning("No MH_rad state available after protonation scan.")

    def _scan_missing_deprotonation_states(
        self,
        profile: RedoxProfile,
        mol_obj,
        init_charge: int,
        acidic_H: list[int],
        run_tag: str,
        conformer_search: bool = True,
    ) -> None:
        """
        Ensure M_deprot and M_deprot_rad are present. Reuse any existing state
        files first, then compute only the states that are still missing.
        """
        if profile.M_deprot is not None and profile.M_deprot_rad is not None:
            log.info("Deprotonation branch already complete from existing files.")
            return

        if not acidic_H:
            log.warning(
                "No acidic H site(s) found. M_deprot/M_deprot_rad cannot be generated, "
                "so PCET oxidation and deprotonation pKa values may be incomplete."
            )
            return

        log.info("Scanning %d acidic site(s) for deprotonation.", len(acidic_H))

        # Same screening as for protonation: solvent SP for every site, the
        # full treatment only for the lowest-energy site.
        dep_results = []
        dep_rad_results = []

        for h_idx in acidic_H:
            if profile.M_deprot is None:
                dep_results.append(self._get_or_compute_state(
                    self.deprotonate(mol_obj, h_idx, init_charge - 1),
                    f"M_deprot_site{h_idx}",
                    file_tag=run_tag,
                    conformer_search=conformer_search,
                    screening=True,
                ))

            if profile.M_deprot_rad is None:
                dep_rad_results.append(self._get_or_compute_state(
                    self.deprotonate(mol_obj, h_idx, init_charge),
                    f"M_deprot_rad_site{h_idx}",
                    file_tag=run_tag,
                    conformer_search=conformer_search,
                    screening=True,
                ))

        if profile.M_deprot is None:
            profile.M_deprot = self._select_best_site(dep_results, file_tag=run_tag)
        if profile.M_deprot_rad is None:
            profile.M_deprot_rad = self._select_best_site(dep_rad_results, file_tag=run_tag)

        if profile.M_deprot is None:
            log.warning("No M_deprot state available after deprotonation scan.")
        if profile.M_deprot_rad is None:
            log.warning("No M_deprot_rad state available after deprotonation scan.")

    
    # ------------------------------------------------------------------
    # Named solvation interface
    # ------------------------------------------------------------------
    def calculate_spin_density_and_plot_from_scf(self, result: GibbsResult, mol_obj, basis, scf_driver,
        file_tag: str, state_name: str, out_subdir: str = "spin_density", threshold: float = 0.02) -> Optional[str]: 
        
        # RDKit image generation and PNG writing are serial side effects.
        if not _is_rank0():
            return None

        if result is None:
            return None

        atom_spin = np.zeros(mol_obj.number_of_atoms())

        if result.multiplicity != 1:
            D_alpha = scf_driver.scf_tensors["D_alpha"]
            D_beta = scf_driver.scf_tensors["D_beta"]
            S = scf_driver.scf_tensors["S"]

            ao_spin = np.diag((D_alpha - D_beta) @ S)
            ao_labels = basis.get_ao_basis_map(mol_obj)

            for ao_idx, label in enumerate(ao_labels):
                match = re.match(r"\s*(\d+)\s+[A-Z][a-z]?\s+", str(label))
                if match is None:
                    raise ValueError(f"Could not parse AO label: {label!r}")

                atom_idx = int(match.group(1)) - 1
                atom_spin[atom_idx] += ao_spin[ao_idx]

        atom_symbols = [
            x.strip()
            for x in result.atom_symbols.split(",")
            if x.strip()
        ]

        bond_edges = ast.literal_eval(result.bond_edges) if result.bond_edges else []

        rw = Chem.RWMol()

        for symbol in atom_symbols:
            atom = Chem.Atom(symbol)
            atom.SetNoImplicit(True)
            rw.AddAtom(atom)

        for i, j in bond_edges:
            rw.AddBond(int(i), int(j), Chem.BondType.SINGLE)

        mol_rd = rw.GetMol()
        AllChem.Compute2DCoords(mol_rd)

        n = min(mol_rd.GetNumAtoms(), len(atom_spin))

        for atom in mol_rd.GetAtoms():
            idx = atom.GetIdx()
            if idx < n:
                atom.SetProp("atomNote", f"{idx}\n{atom_spin[idx]:+.2f}")

        max_spin = max(abs(x) for x in atom_spin[:n]) if n else 1.0
        if max_spin < 1e-8:
            max_spin = 1.0

        highlight_atoms = []
        highlight_colors = {}
        highlight_radii = {}

        for i, spin in enumerate(atom_spin[:n]):
            if abs(spin) < threshold:
                continue

            intensity = min(abs(spin) / max_spin, 1.0)

            highlight_atoms.append(i)
            highlight_radii[i] = 0.35 + 0.35 * intensity

            if spin > 0:
                highlight_colors[i] = (
                    1.0,
                    1.0 - intensity,
                    1.0 - intensity,
                )
            else:
                highlight_colors[i] = (
                    1.0 - intensity,
                    1.0 - intensity,
                    1.0,
                )

        img = Draw.MolToImage(
            mol_rd,
            size=(800, 550),
            highlightAtoms=highlight_atoms,
            highlightAtomColors=highlight_colors,
            highlightAtomRadii=highlight_radii,
        )

        out_dir = Path(self.output_folder) / out_subdir
        out_dir.mkdir(parents=True, exist_ok=True)

        filename = f"{file_tag}_{state_name}_spin.png"
        path = out_dir / filename

                # Save atomic spin populations for the oxidised state only.
        if result.label in ("M+", "M_ox"):
            spin_df = pd.DataFrame({
                "atom_index": np.arange(len(atom_spin)),
                "element": mol_obj.get_labels(),
                "spin_density": atom_spin,
            })

            csv_path = path.with_suffix(".csv")
            spin_df.to_csv(csv_path, index=False)
            print(f"Saved M_ox spin density: {csv_path}")

        img.save(str(path))

        return str(path)
    
    def _explicit_solvent_openmm_sampling(self, input_data, label: str):
        """Run rank-0 OpenMM conformational sampling in explicit solvent.

        The workflow is intentionally the same as the tested standalone CSPC/E
        preparation used for this project:

        1. Build a GAFF solute force field using the molecule partial charges.
        2. Pack an explicit CSPC/E water box with ``SolvationBuilder``.
        3. Build a periodic PME OpenMM ``System`` without counterions by default.
        4. Minimise the packed box and briefly equilibrate it at 300 K.
        5. Load the relaxed box into ``vlx.OpenMMDynamics``.
        6. Run high-temperature conformational sampling, returning solute-only
           VeloxChem molecules for the existing DFT/SMD ranking step.

        This helper is called only on MPI rank 0.  The sampled solute XYZ
        geometries are subsequently broadcast by ``_conformer_search``.
        """
        if not _is_rank0():
            raise RuntimeError(
                "_explicit_solvent_openmm_sampling must only be called on MPI rank 0."
            )

        try:
            import openmm as mm
            from openmm import app, unit
        except ImportError as exc:
            raise ImportError(
                "Explicit-solvent conformer dynamics requires OpenMM's Python package "
                "(`import openmm`). Install OpenMM in the VeloxChem environment."
            ) from exc

        charge = int(input_data.get_charge())
        multiplicity = int(input_data.get_multiplicity())

        safe_label = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(label)).strip("_") or "state"
        formula = _mol_formula(input_data)
        run_id = uuid.uuid4().hex[:8]
        box_dir = (
            Path(self.output_folder)
            / "_explicit_solvent_sampling"
            / f"{formula}_q{charge}_m{multiplicity}_{safe_label}_{run_id}"
        )
        box_dir.mkdir(parents=True, exist_ok=False)

        _status(
            "[%s] Preparing explicit %s solvent box in %s",
            label,
            self.conformer_explicit_solvent,
            box_dir,
        )

        # Build the solute force field on COMM_SELF because the complete
        # explicit-solvent preparation is deliberately rank-0-only.
        if MPI_COMM is not None:
            try:
                ff_gen = vlx.MMForceFieldGenerator(MPI.COMM_SELF)
            except TypeError:
                ff_gen = vlx.MMForceFieldGenerator()
                if hasattr(ff_gen, "_comm"):
                    ff_gen._comm = MPI.COMM_SELF
        else:
            ff_gen = vlx.MMForceFieldGenerator()

        partial_charges = input_data.get_partial_charges(charge)
        if partial_charges is not None:
            ff_gen.partial_charges = partial_charges
        ff_gen.create_topology(input_data)

        # Pack explicit solvent.  Counterions remain disabled by default to
        # reproduce the supplied/tested workflow exactly.
        builder = vlx.SolvationBuilder()
        builder.workdir = box_dir
        builder.solvate(
            input_data,
            solvent=self.conformer_explicit_solvent,
            neutralize=self.conformer_explicit_neutralize,
            equilibrate=False,
        )
        builder.write_openmm_files(solute_ff=ff_gen)

        pdb_path = box_dir / "system.pdb"
        solute_xml = box_dir / "solute.xml"
        solvent_xml = box_dir / "solvent_1.xml"
        for required in (pdb_path, solute_xml, solvent_xml):
            if not required.exists():
                raise FileNotFoundError(
                    f"Explicit-solvent preparation did not create expected file: {required}"
                )

        # Create the periodic OpenMM System with PME electrostatics.
        pdb = app.PDBFile(str(pdb_path))
        forcefield = app.ForceField(str(solute_xml), str(solvent_xml))
        system = forcefield.createSystem(
            pdb.topology,
            nonbondedMethod=app.PME,
            nonbondedCutoff=(
                self.conformer_explicit_nonbonded_cutoff_nm * unit.nanometer
            ),
            constraints=app.HBonds,
        )

        system_xml = box_dir / "system.xml"
        with system_xml.open("w") as handle:
            handle.write(mm.XmlSerializer.serialize(system))

        # Relax the packed box before the high-temperature conformational run.
        equil_temperature = self.conformer_explicit_equilibration_temperature
        integrator = mm.LangevinMiddleIntegrator(
            equil_temperature * unit.kelvin,
            self.conformer_explicit_langevin_friction_ps / unit.picosecond,
            self.conformer_explicit_timestep_fs * unit.femtosecond,
        )
        simulation = app.Simulation(pdb.topology, system, integrator)
        simulation.context.setPositions(pdb.positions)

        _status(
            "[%s] Minimising explicit-solvent box (max %d iterations)...",
            label,
            self.conformer_explicit_minimize_iterations,
        )
        simulation.minimizeEnergy(
            maxIterations=self.conformer_explicit_minimize_iterations
        )
        state = simulation.context.getState(getEnergy=True)
        min_energy = state.getPotentialEnergy().value_in_unit(
            unit.kilojoules_per_mole
        )
        _status(
            "[%s] Explicit-solvent energy after minimisation: %.3f kJ/mol",
            label,
            min_energy,
        )

        _status(
            "[%s] Equilibrating explicit-solvent box at %.1f K for %d steps...",
            label,
            equil_temperature,
            self.conformer_explicit_equilibration_steps,
        )
        simulation.context.setVelocitiesToTemperature(
            equil_temperature * unit.kelvin
        )
        simulation.step(self.conformer_explicit_equilibration_steps)

        state = simulation.context.getState(getPositions=True, getEnergy=True)
        equil_energy = state.getPotentialEnergy().value_in_unit(
            unit.kilojoules_per_mole
        )
        _status(
            "[%s] Explicit-solvent energy after equilibration: %.3f kJ/mol",
            label,
            equil_energy,
        )

        relaxed_pdb = box_dir / "system_relaxed.pdb"
        with relaxed_pdb.open("w") as handle:
            app.PDBFile.writeFile(
                pdb.topology,
                state.getPositions(),
                handle,
                keepIds=True,
            )

        # Hand the prepared periodic system to VeloxChem/OpenMM.  Setting
        # ``molecule`` and ``labels`` makes conformational_sampling return only
        # the solute coordinates, while the dynamics still runs in the full
        # explicit solvent box.
        omm = vlx.OpenMMDynamics()
        omm.load_system_from_files(str(system_xml), str(relaxed_pdb))
        omm.molecule = input_data
        omm.labels = input_data.get_labels()

        _status(
            "[%s] Explicit-solvent conformational sampling: %d steps, %d snapshots, %.1f K",
            label,
            self.conformer_explicit_sampling_steps,
            self.conformer_explicit_sampling_snapshots,
            self.conformer_explicit_sampling_temperature,
        )
        sampled = omm.conformational_sampling(
            nsteps=self.conformer_explicit_sampling_steps,
            snapshots=self.conformer_explicit_sampling_snapshots,
            temperature=self.conformer_explicit_sampling_temperature,
        )

        if isinstance(sampled, dict):
            molecules = sampled.get("molecules", [])
        else:
            molecules = sampled or []

        for mol in molecules:
            mol.set_charge(charge)
            mol.set_multiplicity(multiplicity)

        _status(
            "[%s] Explicit-solvent dynamics returned %d solute conformer(s).",
            label,
            len(molecules),
        )
        return molecules

    def _conformer_search(self, input_data, label: str):
        """
        MPI-safe conformer search.

        Strategy
        --------
        1. Count systematic ConformerGenerator combinations on rank 0 only.
           The private _get_dihedral_candidates() call is forced onto COMM_SELF
           because it calls internal MPI barriers.
        2. Broadcast the rank-0 count/decision to all ranks.
        3. If combinations < 10000:
           - all MPI ranks enter ConformerGenerator.generate(), because it is
             already MPI-aware internally.
           - only rank 0 receives/serializes the returned conformer dictionary.
        4. If combinations >= 10000 or counting fails:
           - only rank 0 runs OpenMM conformational sampling.
           - by default the dynamics is performed in an explicit CSPC/E water
             box prepared with SolvationBuilder; the previous implicit path is
             available with conformer_dynamics_solvent="implicit".
        5. Rank 0 serializes conformers to XYZ and broadcasts them to all ranks.
        6. All ranks enter the same SCF-ranking loop.
        7. Rank 0 selects the lowest-energy conformer and broadcasts it.
        """
        max_conformers = self.max_conformers
        basis_label = self.conformer_basis

        charge = int(input_data.get_charge())
        multiplicity = int(input_data.get_multiplicity())

        # ---------------------------------------------------------------
        # Count systematic conformer combinations.
        # Rank 0 only, using COMM_SELF, because _get_dihedral_candidates()
        # calls internal MPI barriers and must not touch MPI_COMM_WORLD here.
        # ---------------------------------------------------------------
        n_combinations = None
        count_failed = False
        count_error = None

        if _is_rank0():
            try:
                if MPI_COMM is not None:
                    try:
                        conf_probe = vlx.ConformerGenerator(MPI.COMM_SELF)
                    except TypeError:
                        conf_probe = vlx.ConformerGenerator()
                        if hasattr(conf_probe, "_comm"):
                            conf_probe._comm = MPI.COMM_SELF
                else:
                    conf_probe = vlx.ConformerGenerator()

                conf_probe.top_file_name = f"mol_{label}_probe"

                dihedrals_candidates, _, _ = conf_probe._get_dihedral_candidates(
                    input_data,
                    conf_probe.top_file_name,
                    None,
                )

                dih_angles = [item[1] for item in dihedrals_candidates]

                n_combinations = 1
                for angles in dih_angles:
                    n_combinations *= len(angles)

            except Exception as exc:
                count_failed = True
                count_error = str(exc)

        # Broadcast rank-0 decision to all ranks on the control communicator.
        n_combinations = _bcast_from_rank0(n_combinations)
        count_failed = _bcast_from_rank0(count_failed)
        count_error = _bcast_from_rank0(count_error)

        if n_combinations is not None and not isinstance(n_combinations, int):
            raise RuntimeError(
                f"Internal MPI broadcast error for {label}: "
                f"n_combinations should be int/None, got {type(n_combinations).__name__}. "
                "Python broadcasts are still colliding with VeloxChem collectives."
            )

        if count_failed or n_combinations is None:
            _status(
                "[%s] Could not count conformer combinations (%s); "
                "using OpenMM conformational sampling.",
                label,
                count_error,
            )
        else:
            _status("[%s] Conformer combinations: %d", label, n_combinations)

        use_openmm_sampling = (
            count_failed
            or n_combinations is None
            or n_combinations >= 10000
        )

        # ---------------------------------------------------------------
        # Generate conformers.
        # - ConformerGenerator branch: all ranks enter generate().
        # - OpenMMDynamics branch: rank 0 only, then broadcast.
        # ---------------------------------------------------------------
        generation_payload = None

        if not use_openmm_sampling:
            # ConformerGenerator is MPI-aware, so all ranks must enter.
            if _is_rank0():
                top_file_name = f"conf_{uuid.uuid4().hex[:8]}"
            else:
                top_file_name = None
            top_file_name = _bcast_from_rank0(top_file_name)

            try:
                _status(
                    "[%s] Using MPI ConformerGenerator (%d combinations).",
                    label,
                    n_combinations,
                )

                conf = vlx.ConformerGenerator()
                conf.implicit_solvent_model = "gbn"
                partial_charges = input_data.get_partial_charges(charge)
                if partial_charges is not None:
                    conf.partial_charges = partial_charges
                conf.top_file_name = top_file_name
                conf.solvent_dielectric = self.conformer_cpcm_epsilon

                conformers_dict = conf.generate(input_data)

                if _is_rank0():
                    if isinstance(conformers_dict, dict):
                        molecules_rank0 = conformers_dict.get("molecules", [])
                    else:
                        molecules_rank0 = []

                    molecule_xyz = []
                    for mol in molecules_rank0:
                        mol.set_charge(charge)
                        mol.set_multiplicity(multiplicity)
                        molecule_xyz.append(_xyz_block(mol))

                    generation_payload = {
                        "ok": True,
                        "molecule_xyz": molecule_xyz,
                        "error": None,
                    }

            except Exception:
                if _is_rank0():
                    generation_payload = {
                        "ok": False,
                        "molecule_xyz": [],
                        "error": traceback.format_exc(),
                    }

            generation_payload = _bcast_from_rank0(generation_payload)

            if not isinstance(generation_payload, dict):
                raise RuntimeError(
                    f"Internal MPI broadcast error in ConformerGenerator branch for {label}: "
                    f"expected dict, got {type(generation_payload).__name__}"
                )

            if not generation_payload["ok"]:
                raise RuntimeError(
                    f"ConformerGenerator failed for {label}:\n"
                    + generation_payload["error"]
                )

        else:
            # OpenMMDynamics is not used as an MPI-collective calculation here.
            # Only rank 0 runs sampling, then all ranks receive the geometries.
            if _is_rank0():
                try:
                    if n_combinations is None:
                        _status(
                            "[%s] Conformer count unknown; "
                            "using rank-0 OpenMM conformational sampling.",
                            label,
                        )
                    else:
                        _status(
                            "[%s] Too many conformer combinations (%d); "
                            "using rank-0 OpenMM conformational sampling.",
                            label,
                            n_combinations,
                        )

                    if self.conformer_dynamics_solvent == "explicit":
                        molecules_rank0 = self._explicit_solvent_openmm_sampling(
                            input_data,
                            label,
                        )
                    else:
                        # Backward-compatible implicit-solvent OpenMM path.
                        if MPI_COMM is not None:
                            try:
                                ff_gen = vlx.MMForceFieldGenerator(MPI.COMM_SELF)
                            except TypeError:
                                ff_gen = vlx.MMForceFieldGenerator()
                                if hasattr(ff_gen, "_comm"):
                                    ff_gen._comm = MPI.COMM_SELF
                        else:
                            ff_gen = vlx.MMForceFieldGenerator()

                        partial_charges = input_data.get_partial_charges(charge)
                        if partial_charges is not None:
                            ff_gen.partial_charges = partial_charges
                        ff_gen.molecule_name = f"mol_{uuid.uuid4().hex[:8]}"
                        ff_gen.create_topology(input_data)

                        omm = vlx.OpenMMDynamics()
                        omm.create_system_from_molecule(
                            input_data,
                            ff_gen,
                            solvent="implicit",
                        )
                        omm.solvent_dielectric = self.conformer_cpcm_epsilon

                        sampled = omm.conformational_sampling(
                            nsteps=10000,
                            snapshots=100,
                        )

                        if isinstance(sampled, dict):
                            molecules_rank0 = sampled.get("molecules", [])
                        else:
                            molecules_rank0 = sampled or []

                    molecule_xyz = []
                    for mol in molecules_rank0:
                        mol.set_charge(charge)
                        mol.set_multiplicity(multiplicity)
                        molecule_xyz.append(_xyz_block(mol))

                    generation_payload = {
                        "ok": True,
                        "molecule_xyz": molecule_xyz,
                        "error": None,
                    }

                except Exception:
                    generation_payload = {
                        "ok": False,
                        "molecule_xyz": [],
                        "error": traceback.format_exc(),
                    }

            generation_payload = _bcast_from_rank0(generation_payload)

            if not isinstance(generation_payload, dict):
                raise RuntimeError(
                    f"Internal MPI broadcast error in OpenMM branch for {label}: "
                    f"expected dict, got {type(generation_payload).__name__}"
                )

            if not generation_payload["ok"]:
                raise RuntimeError(
                    f"Rank 0 failed during OpenMM conformer sampling for {label}:\n"
                    + generation_payload["error"]
                )

        molecules = []
        for xyz in generation_payload["molecule_xyz"]:
            mol = vlx.Molecule.read_xyz_string(xyz)
            mol.set_charge(charge)
            mol.set_multiplicity(multiplicity)
            molecules.append(mol)

        if not molecules:
            _status("[%s] Conformer search produced no molecules; using input geometry.", label)
            return input_data

        if len(molecules) == 1:
            only_mol = molecules[0]
            only_mol.set_charge(charge)
            only_mol.set_multiplicity(multiplicity)

            _status(
                "[%s] Conformer search produced 1 molecule; skipping SMD SCF ranking.",
                label,
            )

            _barrier()
            return only_mol

        _status(
            "[%s] Conformer search produced %d molecule(s); ranking up to %d.",
            label,
            len(molecules),
            min(max_conformers, len(molecules)),
        )

        # ---------------------------------------------------------------
        # Collective MPI section: SCF conformer ranking.
        # Every rank must enter the same SCF calls in the same order.
        # Do not catch-and-continue here: if one rank fails during a collective
        # SCF call while another continues, MPI can hang.
        # ---------------------------------------------------------------
        ranked_results = []
        n_to_rank = min(max_conformers, len(molecules))

        for i, molecule in enumerate(molecules[:n_to_rank], start=1):
            _status("[%s] SMD SCF-ranking conformer %d/%d", label, i, n_to_rank)

            molecule.set_charge(charge)
            molecule.set_multiplicity(multiplicity)

            try:
                basis = vlx.MolecularBasis.read(molecule, basis_label)

                scf_drv = (
                    vlx.ScfUnrestrictedDriver()
                    if molecule.get_multiplicity() > 1
                    else vlx.ScfRestrictedDriver()
                )

                scf_drv.xcfun = "b3lyp"
                scf_drv.ri_jk = True
                scf_drv.dispersion = True
                scf_drv.solvation_model = "smd"
                scf_drv.smd_solvent = self.smd_solvent
                scf_drv.max_iter = 300

                scf_results = scf_drv.compute(molecule, basis)

                if _is_rank0():
                    if scf_results is None:
                        _status("[%s] Conformer %d SCF returned None; skipping.", label, i)
                        continue

                    if "scf_energy" not in scf_results:
                        _status("[%s] Conformer %d has no scf_energy; skipping.", label, i)
                        continue

                    scf_energy = float(scf_results["scf_energy"])
                    ranked_results.append({
                        "conformer_index": i,
                        "energy_au": scf_energy,
                        "geometry_xyz": _xyz_block(molecule),
                    })

            except Exception as exc:
                raise RuntimeError(
                    f"[{label}] Conformer {i} SCF-ranking failed on rank {MPI_RANK}: {exc}"
                ) from exc

        # Rank 0 selects the best conformer and broadcasts it.
        best_payload = None
        if _is_rank0():
            if not ranked_results:
                _status("[%s] No conformers passed SMD SCF ranking; using input geometry.", label)
                best_payload = {
                    "geometry_xyz": _xyz_block(input_data),
                    "conformer_index": 0,
                    "energy_au": None,
                }
            else:
                ranked_results.sort(key=lambda x: x["energy_au"])
                best_payload = ranked_results[0]
                _status(
                    "[%s] Selected conformer %d with SMD SCF energy %.8f au.",
                    label,
                    best_payload["conformer_index"],
                    best_payload["energy_au"],
                )

        best_payload = _bcast_from_rank0(best_payload)

        if not isinstance(best_payload, dict):
            raise RuntimeError(
                f"Internal MPI broadcast error for best conformer in {label}: "
                f"expected dict, got {type(best_payload).__name__}"
            )

        mol = vlx.Molecule.read_xyz_string(best_payload["geometry_xyz"])
        mol.set_charge(charge)
        mol.set_multiplicity(multiplicity)

        _barrier()
        return mol

    def register_solvation(
        self,
        name: str,
        energies: dict[str, float],
    ) -> None:
        """
        Register a set of named solvation free energies to be attached to
        computed results during ``run()``.

        Each entry replaces ``scf_solvent`` in the G_total formula when you
        later call ``profile.apply_solvation(name, calc)``::

            G_total(name) = scf_vacuum + energies[state_label] + g_corr

        Parameters
        ----------
        name : str
            Arbitrary label for this solvation method, e.g. ``"MD"``,
            ``"COSMO-RS"``, ``"FEP"``.  This is the key you pass to
            ``apply_solvation()`` later.
        energies : dict[str, float]
            Mapping from state label to solvation free energy in Hartree.
            State labels are the base labels used internally: ``"M"``,
            ``"M+"``, ``"M-"``, ``"MH+"``, ``"MH_rad"``, ``"M_deprot"``,
            ``"M_deprot_rad"``.  You do not need to provide all states --
            missing ones keep their default SMD-based G_total.

        Examples
        --------
        Register FEP values before running::

            calc.register_solvation("MD", {
                "M":  -0.0145,
                "M+": -0.0089,
                "M-": -0.0201,
            })
            profile = calc.run("c1ccccc1O")
            profile_md = profile.apply_solvation("MD", calc)

        Load from a JSON file::

            import json
            with open("fep_solvation.json") as f:
                calc.register_solvation("FEP", json.load(f))
        """
        self._solvation_registry[name] = dict(energies)
        log.info(
            "Registered solvation '%s' for states: %s",
            name, list(energies.keys()),
        )

    def clear_solvation(self, name: Optional[str] = None) -> None:
        """
        Remove named solvation registrations from the calculator.

        Parameters
        ----------
        name : str or None
            If given, remove only that solvation set.
            If None (default), remove all registered solvation sets.

        Note: this does not affect ``solvation_data`` already attached to
        GibbsResult objects from a previous ``run()``.
        """
        if name is None:
            self._solvation_registry.clear()
            log.info("All solvation registrations cleared.")
        else:
            self._solvation_registry.pop(name, None)
            log.info("Solvation registration '%s' cleared.", name)

    # ------------------------------------------------------------------
    # Thermochemistry formulas
    # ------------------------------------------------------------------

    def reduction_potential(
        self,
        g_ox: float,
        g_red: float,
        n: int = 1,
        m: int = 0,
    ) -> float:
        """
        pH-corrected reduction potential (V vs SHE).

        Half-reaction:  Ox + n e- + m H+ -> Red

        Parameters
        ----------
        g_ox, g_red : float  -- Gibbs energies of Ox and Red states (au).
        n : int              -- electrons transferred.
        m : int              -- protons transferred (0 = pure ET, 1 = PCET).

        Returns
        -------
        float : E  (V vs SHE)
        """
        dg_au = g_red - (g_ox + m * G_PROTON_AQ + n * G_ELECTRON)
        e_abs = -dg_au * CONV_EV / n              # vacuum-scale absolute potential
        return (e_abs - E_REF_SHE) - (NERNST_FACTOR / n) * m * self.pH

    def pka(self, g_acid: float, g_base: float) -> float:
        """
        pKa for the deprotonation  HA -> A- + H+.

        Parameters
        ----------
        g_acid : float  -- G of the protonated (HA) form (au).
        g_base : float  -- G of the conjugate base (A-) form (au).

        Returns
        -------
        float : pKa  (positive = weak acid, negative = strong acid)
        """
        dg_kcal = ((g_base + G_PROTON_AQ) - g_acid) * AU_TO_KCAL
        return dg_kcal / RT_LN10_KCAL

    # ------------------------------------------------------------------
    # Protonation / deprotonation site handling
    # ------------------------------------------------------------------

    def find_protic_sites(self, mol_obj) -> tuple[list[int], list[int]]:
        """
        Identify acidic H atoms and basic heavy atoms (O, N, S, P),
        then prune symmetry-equivalent sites so only one representative
        per equivalent set is scanned.
        """
        labels = mol_obj.get_labels()
        coords = mol_obj.get_coordinates_in_angstrom()

        acidic_H: list[int] = []
        basic_atoms: list[int] = []

        for i, si in enumerate(labels):
            if si in BOND_CUTOFF:
                cutoff = BOND_CUTOFF[si]

                bound_H = []
                for j, sj in enumerate(labels):
                    if sj == "H":
                        if float(np.linalg.norm(coords[i] - coords[j])) < cutoff:
                            acidic_H.append(j)
                            bound_H.append(j)

                # Protonation-site rule:
                # - O atoms that already have H attached are treated as acidic O-H
                #   sites only, not as basic protonation sites. This avoids trying
                #   to make carboxylic-acid/alcohol/phenol OH2+ starting structures.
                # - N/S/P atoms are still allowed as basic sites even if they already
                #   carry H, so N-H -> NH2+ remains possible.
                if si == "O" and bound_H:
                    continue

                basic_atoms.append(i)

        acidic_H = sorted(set(acidic_H))
        basic_atoms = sorted(set(basic_atoms))

        equiv_groups = _equiv_atom_groups(mol_obj)

        if equiv_groups:
            old_n_h = len(acidic_H)
            old_n_b = len(basic_atoms)

            acidic_H = _unique_sites_by_equivalence(acidic_H, equiv_groups)
            basic_atoms = _unique_sites_by_equivalence(basic_atoms, equiv_groups)

            log.info(
                "Equivalent-site pruning: acidic H %d -> %d, basic atoms %d -> %d",
                old_n_h, len(acidic_H), old_n_b, len(basic_atoms),
            )

        return acidic_H, basic_atoms

    def protonate(self, mol_obj, atom_idx: int, new_charge: int):
        """
        Add one H atom 1.0 A from ``atom_idx``, directed radially outward.

        Parameters
        ----------
        mol_obj    : VeloxChem Molecule.
        atom_idx   : int -- index of the basic atom to protonate.
        new_charge : int -- formal charge of the resulting species.

        Returns
        -------
        VeloxChem Molecule (protonated).
        """
        labels = mol_obj.get_labels()
        coords = mol_obj.get_coordinates_in_angstrom()
        center = np.mean(coords, axis=0)
        vec    = coords[atom_idx] - center
        norm   = np.linalg.norm(vec)
        vec    = vec / norm if norm > 1e-6 else np.array([0.0, 0.0, 1.0])
        new_coords = np.vstack([coords, coords[atom_idx] + vec * 1.0])
        new_labels = list(labels) + ["H"]
        xyz = "\n".join(
            [str(len(new_labels)), ""]
            + [f"{s:4s} {c[0]:.8f} {c[1]:.8f} {c[2]:.8f}"
               for s, c in zip(new_labels, new_coords)]
        )
        new_mol = vlx.Molecule.read_xyz_string(xyz)
        new_mol.set_charge(new_charge)
        new_mol.set_multiplicity(_valid_multiplicity(new_mol, new_charge))
        return new_mol

    def deprotonate(self, mol_obj, h_idx: int, new_charge: int):
        """
        Remove hydrogen atom ``h_idx`` from the molecule.

        Parameters
        ----------
        mol_obj    : VeloxChem Molecule.
        h_idx      : int -- index of the H atom to remove.
        new_charge : int -- formal charge of the resulting species.

        Returns
        -------
        VeloxChem Molecule (deprotonated).
        """
        labels     = mol_obj.get_labels()
        coords     = mol_obj.get_coordinates_in_angstrom()
        new_labels = [labels[i] for i in range(len(labels)) if i != h_idx]
        new_coords = np.delete(coords, h_idx, axis=0)
        xyz = "\n".join(
            [str(len(new_labels)), ""]
            + [f"{s:4s} {c[0]:.8f} {c[1]:.8f} {c[2]:.8f}"
               for s, c in zip(new_labels, new_coords)]
        )
        new_mol = vlx.Molecule.read_xyz_string(xyz)
        new_mol.set_charge(new_charge)
        new_mol.set_multiplicity(_valid_multiplicity(new_mol, new_charge))
        return new_mol

    # ------------------------------------------------------------------
    # Core QC: composite Gibbs energy for one state
    # ------------------------------------------------------------------
    def compute_gibbs(
        self,
        mol_obj,
        label: str = "",
        file_tag: str = "",
        reuse_existing: bool = True,
        vertical_fallback_xyz: Optional[str] = None,
        vertical_fallback_g_corr: Optional[float] = None,
        vertical_fallback_corr_available: bool = True,
        screening: bool = False,
    ) -> Optional[GibbsResult]:
        """
        Compute the composite Gibbs free energy for one electronic state.

        With ``screening=True`` (used for protonation/deprotonation sites) only
        the geometry optimisation and the solvent single-point are run; the
        Gibbs correction and the vacuum single-point are left out
        (``g_corr = 0``, ``scf_vacuum = 0``) and added later for the
        lowest-energy site by ``_finish_screened_state``.

        Steps
        -----
        1. DFT geometry optimisation (``basis_opt`` / ``xcfun_opt``, gas-phase).

        3. MM Gibbs thermal correction (GAFF + EEM charges + numerical Hessian).
        4. DFT single-point in implicit solvent (always computed).
        5. DFT single-point in vacuum (always computed).
        6. G_total = scf_solvent + g_corr   (default, SMD-based).

        Any named solvation free energies pre-registered via
        ``register_solvation()`` are attached to the result's
        ``solvation_data`` dict so they can be used later via
        ``GibbsResult.g_total_with(name)`` or ``RedoxProfile.apply_solvation()``.

        Parameters
        ----------
        mol_obj      : VeloxChem Molecule with charge and multiplicity set.
        label        : str -- short identifier for output filenames.

        Returns
        -------
        GibbsResult on success, None on failure.

        Notes
        -----
        Fragmentation is detected by comparing the number of connected
        components in the input geometry against the optimised geometry,
        using RDKit covalent-radius bond perception.  This correctly handles
        charge/protonation states (MH+, M_deprot, etc.) whose formula
        legitimately differs from M -- they are not flagged as fragmented

        """
        charge = int(mol_obj.get_charge())
        mult = _valid_multiplicity(mol_obj, charge)
        mol_obj.set_multiplicity(mult)

        formula = _mol_formula(mol_obj)
        suffix = f"_{file_tag}" if file_tag else ""
        file_name_base = f"{formula}_q{charge}_m{mult}_{label}{suffix}"
        h5_path = os.path.join(self.output_folder, f"{file_name_base}.h5")

        existing_payload = None
        
        if reuse_existing:
            if _is_rank0() and os.path.exists(h5_path):
                try:
                    log.info("compute_gibbs skip: loading existing state from %s", h5_path)
                    existing_payload = {
                        "ok": True,
                        "result": _load_gibbs_from_h5(h5_path),
                        "error": None,
                    }
                except Exception as exc:
                    existing_payload = {
                        "ok": False,
                        "result": None,
                        "error": str(exc),
                    }
            elif _is_rank0():
                existing_payload = {"ok": True, "result": None, "error": None}

            existing_payload = _bcast_from_rank0(existing_payload)

            if existing_payload is not None and existing_payload.get("result") is not None:
                return existing_payload["result"]

            if (
                existing_payload is not None
                and not existing_payload.get("ok", True)
                and _is_rank0()
            ):
                log.warning(
                    "Existing HDF5 could not be read for %s (%s). Recomputing.",
                    h5_path,
                    existing_payload.get("error"),
                )

        log.info("compute_gibbs start: %s", file_name_base)

        # IMPORTANT FOR MPI:
        # Use one persistent shared work directory for all MPI ranks in this state.
        # No per-rank scratch directory is created anywhere in compute_gibbs.
        work_root = os.path.join(self.output_folder, "_vlx_work")
        safe_file_name_base = (
            str(file_name_base)
            .replace("/", "_")
            .replace("\\", "_")
            .replace(" ", "_")
        )
        workdir = os.path.join(work_root, safe_file_name_base)

        if _is_rank0():
            os.makedirs(workdir, exist_ok=True)
        _barrier()

        return self._compute_gibbs_in_workdir(
            mol_obj, label, file_name_base, charge, mult, workdir,
            vertical_fallback_xyz=vertical_fallback_xyz,
            vertical_fallback_g_corr=vertical_fallback_g_corr,
            vertical_fallback_corr_available=vertical_fallback_corr_available,
            screening=screening,
        )
        
    def _compute_gibbs_in_workdir(
        self, mol_obj, label, file_name_base, charge, mult, workdir,
        vertical_fallback_xyz=None, vertical_fallback_g_corr=None,
        vertical_fallback_corr_available=True, screening=False,
    ):
        """Inner implementation of compute_gibbs running inside the per-state work directory."""

        # ---- DFT geometry optimisation --------------------------------
        # ri_jk is forced off here: ScfGradientDriver (called internally by
        # OptimizationDriver) does not yet support RI-JK in VeloxChem and will
        # raise an AssertionError if it is enabled.  RI-JK is still used for
        # the single-point steps below where no gradient is needed.

        def _components_and_graph(xyz_or_mol):
                """
                Return (n_components, nx.Graph) for a geometry.
                Accepts either an XYZ string or a VeloxChem Molecule.
                """
                import networkx as nx

                if isinstance(xyz_or_mol, str):
                    tmp_mol = vlx.Molecule.read_xyz_string(xyz_or_mol)
                else:
                    tmp_mol = xyz_or_mol

                bonds = _geometry_bonds(tmp_mol)
                n     = tmp_mol.number_of_atoms()
                labels_tmp = tmp_mol.get_labels()

                G = nx.Graph()
                for i, sym in enumerate(labels_tmp):
                    G.add_node(i, element=sym)
                for i, j in bonds:
                    G.add_edge(i, j)

                return nx.number_connected_components(G), G
        
        def _heavy_graph(G):
                import networkx as nx
                H = nx.Graph()
                mapping = {}
                new_idx = 0
                for node, data in G.nodes(data=True):
                    if data["element"] != "H":
                        H.add_node(new_idx, element=data["element"])
                        mapping[node] = new_idx
                        new_idx += 1
                for u, v in G.edges():
                    if u in mapping and v in mapping:
                        H.add_edge(mapping[u], mapping[v])
                return H
        
   
        scf_opt = (
            vlx.ScfUnrestrictedDriver() if mult > 1
            else vlx.ScfRestrictedDriver()
        )

        scf_opt.xcfun       = self.xcfun_opt
        scf_opt.ri_jk       = True
        scf_opt.max_iter    = 200
        scf_opt.conv_thresh = 1e-5
        scf_opt.dispersion  = True
        scf_opt.grid_level  = 4
        scf_opt.solvation_model = 'cpcm'
        scf_opt.cpcm_epsilon = self.conformer_cpcm_epsilon
        # Do not assign a VeloxChem checkpoint/output file name to the
        # optimizer driver. On 2-node runs this can hang during finalization.
        # The final state HDF5 is written explicitly by _save_to_h5() on
        # rank 0 later, so the optimizer checkpoint file is unnecessary.
        
        
        try:
            log.info("  [%s] Step 1: reading basis %s", label, self.basis_opt)
            basis_opt            = vlx.MolecularBasis.read(mol_obj, self.basis_opt)
            log.info("  [%s] Step 2: geometry optimisation", label)
            opt_drv              = vlx.OptimizationDriver(scf_opt)
            opt_drv.max_iter     = 150
            opt_drv.conv_maxiter = True
            

            _status("  [%s] DEBUG before OptimizationDriver.compute", label)
            _print0('optimizing here')
            opt_res = _mpi_compute(
                lambda: opt_drv.compute(mol_obj, basis_opt), "geometry optimisation"
            )
            _status("  [%s] DEBUG after OptimizationDriver.compute returned", label)
            _status("###########opt is done#########")
            _status("€%€%€%€%€%€%€%€%€%€%€%€%€%€%€%€%€%€%€")
            final_xyz = _mpi_root_value(
                lambda: opt_res["final_geometry"], "optimised geometry"
            )
            log.info("  [%s] Step 2 done: geometry converged", label)

            # ---- fragmentation check ----------------------------------
            # Fragmentation = the optimised geometry has more connected
            # components than the input geometry, OR the heavy-atom graph
            # of the optimised geometry is not isomorphic to the input.
            # We use geometry-based bond perception (covalent radii) via
            # _geometry_bonds(), consistent with the bond-repair code.
            # This correctly handles protonation/deprotonation states whose
            # formula legitimately differs from M.

            n_comp_in,  g_in  = _components_and_graph(mol_obj)
            n_comp_opt, g_opt = _components_and_graph(final_xyz)

            # Check 1: more fragments after optimisation
            more_fragments = n_comp_opt > n_comp_in

            # Check 2: heavy-atom graph not isomorphic to input
            # (catches bond rearrangements / isomerisations)
            
            from networkx.algorithms import isomorphism
            nm = isomorphism.categorical_node_match("element", None)
            hg_in  = _heavy_graph(g_in)
            hg_opt = _heavy_graph(g_opt)
            rearranged = (
                len(hg_in) == len(hg_opt) and
                not isomorphism.GraphMatcher(hg_in, hg_opt, node_match=nm).is_isomorphic()
            )

            is_fragmented = more_fragments or rearranged

            vertical_fallback_reason = ""
            used_vertical_fallback = False

            if is_fragmented:
                reason = "more fragments" if more_fragments else "bond rearrangement"
                log.warning(
                    "Fragmentation/rearrangement detected for '%s' (%s): "
                    "%d component(s) in -> %d out.",
                    label, reason, n_comp_in, n_comp_opt,
                )

                if label in ("M+", "M-", "M++", "M--") and vertical_fallback_xyz:
                    vertical_fallback_reason = reason
                    used_vertical_fallback = True
                    final_xyz = vertical_fallback_xyz
                    _status(
                        "  [%s] VERTICAL FALLBACK: %s detected during charged-state "
                        "optimisation; using the optimised fallback geometry for the "
                        "charged-state single-points.",
                        label,
                        reason,
                    )
                    log.warning(
                        "  [%s] Vertical fallback active. The resulting ET potential "
                        "is vertical, not adiabatic.",
                        label,
                    )

            opt_mol = vlx.Molecule.read_xyz_string(final_xyz)
            opt_mol.set_charge(charge)
            opt_mol.set_multiplicity(mult)

            # ---- Gibbs thermal correction -----------------------------
            method = self.gibbs_correction_method
            log.info("  [%s] Step 3: %s Gibbs correction", label, method.upper())
            try:
                if used_vertical_fallback:
                    # A frequency correction for the charged state at the
                    # neutral geometry is not meaningful because that geometry
                    # is not a charged-state stationary point. Reusing the
                    # neutral correction makes it cancel exactly in the ET
                    # energy difference, leaving a true vertical SP result.
                    g_corr = float(vertical_fallback_g_corr or 0.0)
                    log.warning(
                        "  [%s] Vertical fallback: reusing neutral-state g_corr "
                        "(%.6f au), which cancels in the ET potential.",
                        label,
                        g_corr,
                    )
                elif screening:
                    log.info(
                        "  [%s] Step 3 skipped: site screening (solvent SP only); "
                        "g_corr is added later if this site is the best one",
                        label,
                    )
                    g_corr = 0.0
                elif method == "none":
                    log.info(
                        "  [%s] Step 3 skipped: gibbs_correction_method='none' "
                        "so g_corr = 0.0 au",
                        label,
                    )
                    g_corr = 0.0
                else:
                    g_corr = self._thermal_correction(opt_mol, mult)
                log.info("  [%s] Step 3 done: g_corr = %.6f au", label, g_corr)
            except Exception as corr_exc:
                log.warning(
                    "  [%s] Gibbs correction failed (%s). "
                    "Setting g_corr = 0.0 and continuing with E_SP only.",
                    label, corr_exc,
                )
                g_corr = 0.0
            if used_vertical_fallback:
                mm_corr_ok = bool(vertical_fallback_corr_available)
            else:
                mm_corr_ok = (g_corr != 0.0)

            # ---- DFT single-points --------------------------------------
            if screening:
                # Site screening: the vacuum SP is only run for the best site.
                sp_vac = {"scf_energy": 0.0}
            else:
                _print0('vac single point')
                _status("  [%s] vacuum SP starting", label)
                sp_vac = _run_sp(
                    opt_mol,
                    self.basis_sp,
                    self.xcfun_sp,
                    self.ri_jk,
                    self.sp_dispersion,
                    None,
                    mult,
                    smd_solvent=None)
                _status("  [%s] vacuum SP returned", label)
                _print0('vaccum done')
            
            
            log.info("  [%s] Step 4: solvent single-point (%s/%s)", label, self.xcfun_sp, self.basis_sp)
            _print0('single point')
            _status("  [%s] solvent SP starting", label)
            sp_solv = _run_sp(
                opt_mol,
                self.basis_sp,
                self.xcfun_sp,
                self.ri_jk,
                self.sp_dispersion,
                self.solvation_model,
                mult,
                smd_solvent=self.smd_solvent,
                return_objects=(mult != 1))
            _status("  [%s] solvent SP returned", label)

            log.info("  [%s] Step 4 done: E_solvent = %.6f au", label, sp_solv["scf_energy"])

            log.info("  [%s] Step 5: vacuum single-point", label)

            log.info("  [%s] Step 5 done: E_vacuum = %.6f au", label, sp_vac["scf_energy"])

            # Sanity check: solvation energy = E_solvent - E_vacuum should
            # always be negative (solvent stabilises the molecule).
            # A positive value means the SMD calculation failed silently --
            # most common for anions with diffuse basis sets.
            dg_solv = sp_solv["scf_energy"] - sp_vac["scf_energy"]
            if not screening:
                log.info("  [%s] Solvation energy = %.4f au", label, dg_solv)
            if not screening and dg_solv > 0.001:
                log.warning(
                    "  [%s] Solvation energy is POSITIVE (%.4f au = %.1f kJ/mol) "
                    "-- the SMD single-point likely did not converge properly. "
                    "The solvent SP energy will be replaced by the vacuum SP "
                    "energy for G_total to avoid a corrupted result. "
                    "Consider re-running with a tighter SCF threshold or a "
                    "different solvation model.",
                    label, dg_solv, dg_solv * 2625.5,
                )
                # Fall back to vacuum energy -- at least physically meaningful
                sp_solv_energy = sp_vac["scf_energy"]
                scf_solvent_stored = sp_solv["scf_energy"]  # store original for inspection
            else:
                sp_solv_energy     = sp_solv["scf_energy"]
                scf_solvent_stored = sp_solv["scf_energy"]

            # Composite energy: solvent electronic energy plus the selected
            # thermal correction (SCF/xTB: VibrationalAnalysis G - E).
            g_total = sp_solv_energy + g_corr

            atom_symbols, bond_edges = _connectivity_payload(final_xyz)

            result = GibbsResult(
                g_total           = g_total,
                charge            = charge,
                multiplicity      = mult,
                scf_solvent       = scf_solvent_stored,
                scf_vacuum        = sp_vac["scf_energy"],
                g_corr            = g_corr,
                geometry_xyz      = final_xyz,
                is_fragmented     = is_fragmented,
                used_vertical_fallback = used_vertical_fallback,
                vertical_fallback_reason = vertical_fallback_reason,
                skeleton_smiles   = _skeleton_smiles(final_xyz),
                atom_symbols      = atom_symbols,
                bond_edges        = bond_edges,
                label             = label,
                mm_corr_available = mm_corr_ok,
            )
            if result.multiplicity != 1:
                try:
                    state_name = (
                        str(result.label)
                        .replace("+", "plus")
                        .replace("-", "minus")
                        .replace("/", "_")
                        .replace("\\", "_")
                        .replace(" ", "_")
                    )

                    spin_path = self.calculate_spin_density_and_plot_from_scf(
                        result=result,
                        mol_obj=opt_mol,
                        basis=sp_solv["basis"],
                        scf_driver=sp_solv["scf_driver"],
                        file_tag=file_name_base,
                        state_name=state_name,
                    )

                    log.info("Saved spin-density image: %s", spin_path)

                except Exception as exc:
                    log.warning(
                        "Spin-density plot failed for %s: %s",
                        result.label,
                        exc,
                    )

            # Attach any pre-registered named solvation values
            base_label = label.split("_site")[0]
            for solv_name, state_map in self._solvation_registry.items():
                if base_label in state_map:
                    result.add_solvation(solv_name, state_map[base_label])
                    log.info(
                        "Attached solvation_data['%s'] = %.6f au to state '%s'.",
                        solv_name, state_map[base_label], label,
                    )

            h5_path = os.path.join(self.output_folder, f"{file_name_base}.h5")

            # Save immediately after this state is complete.
            # _save_to_h5() is rank-0-only, so all ranks may call it safely,
            # but only MPI rank 0 touches the HDF5 file.
            _status("  [%s] HDF5 write starting: %s", label, h5_path)
            _mpi_root_value(lambda: _save_to_h5(h5_path, result), "HDF5 save")
            result = _bcast_from_rank0(result if _is_rank0() else None)
            _status("  [%s] HDF5 write done: %s", label, h5_path)

            log.info("compute_gibbs done: %s  G = %.6f au", label, g_total)
            _status("  [%s] compute_gibbs returned; next ET state may start now", label)
            return result

        except BaseException as exc:
            import traceback
            msg = traceback.format_exc()
            log.error("compute_gibbs failed for '%s': %s", label, exc)
            log.error("Full traceback:\n%s", msg)
            _print0(f"\n[ERROR] compute_gibbs failed for '{label}': {exc}\n{msg}")
            if isinstance(exc, (KeyboardInterrupt, SystemExit)):
                raise
            return None


    def _thermal_correction(self, opt_mol, mult: int) -> float:
        """Gibbs thermal correction (xtb or scf) with the size sanity check."""
        method = self.gibbs_correction_method
        if method == "xtb":
            g_corr = _xtb_gibbs_correction(
                opt_mol,
                temperature=self.temperature,
            )
        elif method == "scf":
            g_corr = _scf_gibbs_correction(
                opt_mol,
                basis_name=self.scf_gibbs_basis,
                xcfun=self.scf_gibbs_xcfun,
                temperature=self.temperature,
                ri_jk=False,
                dispersion=self.sp_dispersion,
                solvation=self.scf_gibbs_solvation,
                mult=mult,
                smd_solvent=self.smd_solvent,
            )
        else:
            raise ValueError(
                f"Unsupported gibbs_correction_method {method!r}. "
                "Use 'none', 'xtb', or 'scf'."
            )

        # Sanity check: thermal correction should be small relative
        # to molecule size. A broken thermochemistry run can give
        # wildly wrong values.
        n_atoms_check = opt_mol.number_of_atoms()
        g_corr_limit = 0.05 * n_atoms_check
        if abs(g_corr) > g_corr_limit:
            raise ValueError(
                f"g_corr = {g_corr:.4f} au exceeds the plausible "
                f"limit of +/-{g_corr_limit:.3f} au for a "
                f"{n_atoms_check}-atom molecule."
            )
        return g_corr

    @staticmethod
    def _is_screened_only(result: Optional[GibbsResult]) -> bool:
        """True for a site result that still lacks g_corr and the vacuum SP."""
        return result is not None and float(result.scf_vacuum) == 0.0

    def _finish_screened_state(
        self,
        result: GibbsResult,
        file_tag: str = "",
    ) -> Optional[GibbsResult]:
        """
        Add the Gibbs correction and the vacuum single-point to a screened
        site result (optimised geometry + solvent SP), using the stored
        geometry and solvent energy, and overwrite its HDF5 file.
        """
        import copy

        label = str(result.label)
        mult = int(result.multiplicity)
        opt_mol = vlx.Molecule.read_xyz_string(result.geometry_xyz)
        opt_mol.set_charge(int(result.charge))
        opt_mol.set_multiplicity(mult)
        h5_path = self._state_h5_path(opt_mol, label, file_tag=file_tag)

        _status("  [%s] best site: adding Gibbs correction and vacuum SP", label)
        try:
            if self.gibbs_correction_method == "none":
                g_corr = 0.0
            else:
                try:
                    g_corr = self._thermal_correction(opt_mol, mult)
                    log.info("  [%s] Step 3 done: g_corr = %.6f au", label, g_corr)
                except Exception as corr_exc:
                    log.warning(
                        "  [%s] Gibbs correction failed (%s). "
                        "Setting g_corr = 0.0 and continuing with E_SP only.",
                        label, corr_exc,
                    )
                    g_corr = 0.0

            sp_vac = _run_sp(
                opt_mol,
                self.basis_sp,
                self.xcfun_sp,
                self.ri_jk,
                self.sp_dispersion,
                None,
                mult,
                smd_solvent=None,
            )
            e_solv = float(result.scf_solvent)
            e_vac = float(sp_vac["scf_energy"])
            log.info("  [%s] Step 5 done: E_vacuum = %.6f au", label, e_vac)

            dg_solv = e_solv - e_vac
            log.info("  [%s] Solvation energy = %.4f au", label, dg_solv)
            if dg_solv > 0.001:
                log.warning(
                    "  [%s] Solvation energy is POSITIVE (%.4f au = %.1f kJ/mol) "
                    "-- using the vacuum SP energy for G_total.",
                    label, dg_solv, dg_solv * 2625.5,
                )
                e_solv = e_vac

            finished = copy.deepcopy(result)
            finished.g_corr = g_corr
            finished.scf_vacuum = e_vac
            finished.g_total = e_solv + g_corr
            finished.mm_corr_available = (g_corr != 0.0)

            _mpi_root_value(lambda: _save_to_h5(h5_path, finished), "HDF5 save")
            finished = _bcast_from_rank0(finished if _is_rank0() else None)
            log.info("Finished best site %s  G = %.6f au (%s)",
                     label, finished.g_total, h5_path)
            return finished

        except BaseException as exc:
            log.error("Finishing best site '%s' failed: %s", label, exc,
                      exc_info=True)
            if isinstance(exc, (KeyboardInterrupt, SystemExit)):
                raise
            return None

    def _select_best_site(
        self,
        results: list,
        file_tag: str = "",
    ) -> Optional[GibbsResult]:
        """
        Pick the site with the lowest solvent SP energy and make sure it has
        the Gibbs correction and the vacuum SP. If finishing fails, the
        screened (SP-only) result is returned and flagged SP-ONLY.
        """
        results = [r for r in results if r is not None]
        if not results:
            return None

        best = min(results, key=lambda r: float(r.scf_solvent))
        log.info(
            "Site screening: %s has the lowest solvent SP energy (%.6f au) "
            "of %d site(s).",
            best.label, float(best.scf_solvent), len(results),
        )
        if self._is_screened_only(best):
            finished = self._finish_screened_state(best, file_tag=file_tag)
            if finished is not None:
                return finished
            log.warning(
                "Using the screened (solvent SP only) result for %s.",
                best.label,
            )
        return best

    # ------------------------------------------------------------------
    # Full thermodynamic profile
    # ------------------------------------------------------------------

    def run(
        self,
        input_data,
        file_tag: str = "",
        row_index: Optional[int] = None,
        second_oxidation: Optional[bool] = None,
        second_reduction: Optional[bool] = None,
    ) -> RedoxProfile:
        """
        Compute the complete redox / pKa profile for a molecule.

        This version:
        - uses a stable run tag (important for cluster reruns)
        - reuses existing M / M+ / M- states if already present
        - only computes missing ET states
        - does the same for protonation/deprotonation site states
        """
        if isinstance(input_data, str):
            mol_obj = _mol_from_smiles(input_data)
            mol_label = input_data
        else:
            mol_obj = input_data
            mol_label = (
                f"{_mol_formula(mol_obj)} "
                f"(q={mol_obj.get_charge()}, m={mol_obj.get_multiplicity()})"
            )

        do_second = self.second_oxidation if second_oxidation is None else second_oxidation
        do_second_red = self.second_reduction if second_reduction is None else second_reduction
        init_charge = int(mol_obj.get_charge())
        init_xyz = _xyz_block(mol_obj)
        profile = RedoxProfile()

        run_formula = _mol_formula(mol_obj)
        # Resolve the run tag on rank 0 and broadcast it so every rank uses
        # the exact same output filenames and rerun/reuse policy.
        if _is_rank0():
            run_tag = self._resolve_run_tag_for_molecule(
                mol_obj,
                file_tag=file_tag,
                row_index=row_index,
            )
        else:
            run_tag = None
        run_tag = _bcast_from_rank0(run_tag)
        log.info("Using file tag %s for formula %s", run_tag, run_formula)

        # ---- neutral, oxidised, reduced --------------------------------
        et_states = [
            ("M",    "M",  0),
            ("M_ox", "M+", 1),
            ("M_red","M-", -1),
        ]
        if do_second:
            et_states.insert(2, ("M_ox2", "M++", 2))
        if do_second_red:
            et_states.append(("M_red2", "M--", -2))
        for attr, lbl, dq in et_states:
            if attr == "M_ox2" and profile.M_ox is None:
                log.warning("Skipping second oxidation: first oxidation failed.")
                continue
            if attr == "M_red2" and profile.M_red is None:
                log.warning("Skipping second reduction: first reduction failed.")
                continue
            _status("\n========== START ET state %s (%s) ==========" , lbl, attr)
            m_tmp = vlx.Molecule.read_xyz_string(init_xyz)
            m_tmp.set_charge(init_charge + dq)
            m_tmp.set_multiplicity(_valid_multiplicity(m_tmp, init_charge + dq))

            if attr == "M_ox2":
                neutral_res = profile.M_ox
            elif attr == "M_red2":
                neutral_res = profile.M_red
            elif attr in ("M_ox", "M_red"):
                neutral_res = profile.M
            else:
                neutral_res = None
            res = self._get_or_compute_et_state(
                m_tmp,
                lbl,
                file_tag=run_tag,
                starting_xyz=profile.M.geometry_xyz if profile.M is not None else None,
                vertical_fallback_xyz=(
                    neutral_res.geometry_xyz if neutral_res is not None else None
                ),
                vertical_fallback_g_corr=(
                    neutral_res.g_corr if neutral_res is not None else None
                ),
                vertical_fallback_corr_available=(
                    neutral_res.mm_corr_available
                    if neutral_res is not None else True
                ),
            )
            setattr(profile, attr, res)
            _status("========== END ET state %s (%s): %s ==========", lbl, attr, "OK" if res is not None else "FAILED")

        # Protonated/deprotonated states start either from the input
        # geometry (each followed by its own conformer search) or, with
        # from_neutral_geometry, from the optimised neutral geometry.
        use_neutral = bool(
            self.from_neutral_geometry
            and profile.M is not None
            and profile.M.geometry_xyz
        )
        if use_neutral:
            _status("Building protonated/deprotonated states from the optimised neutral geometry")
            site_mol = vlx.Molecule.read_xyz_string(profile.M.geometry_xyz)
            site_mol.set_charge(init_charge)
            site_mol.set_multiplicity(_valid_multiplicity(site_mol, init_charge))
        else:
            site_mol = mol_obj

        acidic_H, basic_atoms = self.find_protic_sites(site_mol)
        log.info("Basic atoms found: %s", basic_atoms)
        log.info("Acidic H found: %s", acidic_H)

        # Reconstruct any previously completed protonation/deprotonation
        # branches from disk, then compute only the branches that are still
        # missing. This makes reruns fill in missing PCET/pKa states instead
        # of silently stopping after loading only the ET states.
        self._scan_missing_protonation_states(
            profile,
            site_mol,
            init_charge,
            basic_atoms,
            run_tag,
            conformer_search=not use_neutral,
        )
        self._scan_missing_deprotonation_states(
            profile,
            site_mol,
            init_charge,
            acidic_H,
            run_tag,
            conformer_search=not use_neutral,
        )

        # ---- thermal correction normalisation --------------------------
        def _normalise_pair(
            res_a: Optional[GibbsResult],
            res_b: Optional[GibbsResult],
        ) -> tuple:
            if res_a is None or res_b is None:
                return None, None
            g_a = res_a.g_total
            g_b = res_b.g_total
            stripped = []
            if res_a.mm_corr_available and not res_b.mm_corr_available:
                g_a -= res_a.g_corr
                stripped.append(res_a.label)
            elif res_b.mm_corr_available and not res_a.mm_corr_available:
                g_b -= res_b.g_corr
                stripped.append(res_b.label)
            if stripped:
                log.warning(
                    "Thermal normalisation: stripped g_corr from %s so that "
                    "both states are at the E_SP(solvent) level for a "
                    "consistent comparison. This pair is flagged SP-ONLY.",
                    ", ".join(stripped),
                )
            return g_a, g_b

        # ---- reduction potentials --------------------------------------
        if profile.M_ox2 and profile.M_ox:
            g_ox2, g_ox = _normalise_pair(profile.M_ox2, profile.M_ox)
            if g_ox2 is not None:
                profile.E_ox2 = self.reduction_potential(g_ox=g_ox2, g_red=g_ox)
        if profile.M_red and profile.M_red2:
            g_red, g_red2 = _normalise_pair(profile.M_red, profile.M_red2)
            if g_red is not None:
                profile.E_red2 = self.reduction_potential(g_ox=g_red, g_red=g_red2)
        if profile.M:
            if profile.M_ox:
                g_ox, g_M = _normalise_pair(profile.M_ox, profile.M)
                if g_ox is not None:
                    profile.E_ox = self.reduction_potential(
                        g_ox=g_ox,
                        g_red=g_M,
                    )

            if profile.M_red:
                g_M, g_red = _normalise_pair(profile.M, profile.M_red)
                if g_M is not None:
                    profile.E_red = self.reduction_potential(
                        g_ox=g_M,
                        g_red=g_red,
                    )

            if profile.MH_rad:
                g_M, g_mhr = _normalise_pair(profile.M, profile.MH_rad)
                if g_M is not None:
                    profile.E_pcet_red = self.reduction_potential(
                        g_ox=g_M,
                        g_red=g_mhr,
                        n=1,
                        m=1,
                    )

            if profile.M_deprot_rad:
                g_mdr, g_M = _normalise_pair(profile.M_deprot_rad, profile.M)
                if g_mdr is not None:
                    profile.E_pcet_ox = self.reduction_potential(
                        g_ox=g_mdr,
                        g_red=g_M,
                        n=1,
                        m=1,
                    )

        # ---- pKa values ------------------------------------------------
        if profile.MH_plus and profile.M:
            g_mhp, g_M = _normalise_pair(profile.MH_plus, profile.M)
            if g_mhp is not None:
                profile.pKa_MH_plus = self.pka(g_acid=g_mhp, g_base=g_M)

        if profile.MH_rad and profile.M_red:
            g_mhr, g_red = _normalise_pair(profile.MH_rad, profile.M_red)
            if g_mhr is not None:
                profile.pKa_MH_rad = self.pka(g_acid=g_mhr, g_base=g_red)

        if profile.M and profile.M_deprot:
            g_M, g_dep = _normalise_pair(profile.M, profile.M_deprot)
            if g_M is not None:
                profile.pKa_M = self.pka(g_acid=g_M, g_base=g_dep)

        if profile.M_ox and profile.M_deprot_rad:
            g_ox, g_mdr = _normalise_pair(profile.M_ox, profile.M_deprot_rad)
            if g_ox is not None:
                profile.pKa_M_plus = self.pka(g_acid=g_ox, g_base=g_mdr)

        # HDF5 files are written immediately at the end of each successful
        # compute_gibbs() call, so there is no deferred write queue to flush here.

        self._print_summary(profile, label=mol_label)
        return profile

    # ------------------------------------------------------------------
    # Summary output
    # ------------------------------------------------------------------

    def _print_summary(self, profile: RedoxProfile, label: str = "") -> None:
        sep = "=" * 52
        _print0(f"\n{sep}")
        if label:
            _print0(f"  MOLECULE : {label}")
        _print0(f"  THERMODYNAMIC SUMMARY  (pH {self.pH:.1f})")
        _print0(sep)

        # Build a lookup of which states have quality issues so we can
        # annotate individual values inline rather than just at the bottom.
        def _flags(state_attrs: tuple) -> str:
            """Return a compact warning tag if any involved state is suspect."""
            tags = []
            for attr in state_attrs:
                res: Optional[GibbsResult] = getattr(profile, attr)
                if res is None:
                    continue
                if res.is_fragmented:
                    tags.append(f"FRAG:{attr}")
                if res.used_vertical_fallback:
                    tags.append(f"VERTICAL:{attr}")
            missing = [
                attr for attr in state_attrs
                if getattr(profile, attr) is not None
                and not getattr(profile, attr).mm_corr_available
            ]
            if missing:
                states_str = ", ".join(missing)
                tags.append(f"SP-ONLY: Hessian failed for {states_str}")
            return f"  [!] {', '.join(tags)}" if tags else ""

        # ---- pKa values ------------------------------------------------
        # Map each pKa to the two states whose energies enter the formula
        pka_entries = [
            ("pKa_MH_plus", "MH+  ->  M   + H+",  ("MH_plus",  "M")),
            ("pKa_MH_rad",  "MH   ->  M-  + H+",  ("MH_rad",   "M_red")),
            ("pKa_M",       "M    ->  M_dep- + H+",("M",        "M_deprot")),
            ("pKa_M_plus",  "M+   ->  M_dep  + H+",("M_ox",     "M_deprot_rad")),
        ]
        any_pka = False
        for attr, lbl, states in pka_entries:
            val = getattr(profile, attr)
            if val is not None:
                if not any_pka:
                    _print0("\n  pKa values:")
                    any_pka = True
                flags = _flags(states)
                _print0(f"    {lbl:38s}  {val:7.2f}{flags}")

        # ---- reduction potentials --------------------------------------
        pot_entries = [
            ("E_ox2",      "M+ -> M++        (second ET oxidation)", ("M_ox2", "M_ox")),
            ("E_ox",       "M  ->  M+         (ET oxidation)",   ("M_ox",        "M")),
            ("E_red",      "M  ->  M-         (ET reduction)",   ("M",           "M_red")),
            ("E_red2",     "M- -> M--        (second ET reduction)", ("M_red", "M_red2")),
            ("E_pcet_red", "M  ->  MH         (PCET reduction)", ("M",           "MH_rad")),
            ("E_pcet_ox",  "M  ->  M_dep      (PCET oxidation)", ("M_deprot_rad","M")),
        ]
        any_pot = False
        for attr, lbl, states in pot_entries:
            val = getattr(profile, attr)
            if val is not None:
                if not any_pot:
                    _print0("\n  Reduction potentials (V vs SHE):")
                    any_pot = True
                flags = _flags(states)
                _print0(f"    {lbl:42s}  {val:+8.3f} V{flags}")

        # ---- per-state warnings ----------------------------------------
        _print0("")
        for attr in (
            "M", "M_ox", "M_ox2", "M_red", "M_red2", "MH_plus", "MH_rad",
            "M_deprot", "M_deprot_rad",
        ):
            res: Optional[GibbsResult] = getattr(profile, attr)
            if res and res.is_fragmented:
                if res.used_vertical_fallback:
                    _print0(
                        f"  [WARNING] {attr}: fragmentation/rearrangement "
                        f"({res.vertical_fallback_reason}) occurred during "
                        "optimisation. The reported ET potential uses a VERTICAL "
                        "FALLBACK at the optimised fallback geometry; it is not an "
                        "adiabatic potential."
                    )
                else:
                    _print0(
                        f"  [WARNING] {attr}: molecule fragmented during "
                        "optimisation -- energies are unreliable."
                    )
            if res and not res.mm_corr_available:
                _print0(
                    f"  [WARNING] {attr}: MM Gibbs correction failed -- "
                    "G_total = E_SP(solvent) only, no thermal correction."
                )

        _print0(sep + "\n")


# ---------------------------------------------------------------------------
# pKa-only convenience subclass
# ---------------------------------------------------------------------------

class pKaCalculator(RedoxCalculator):
    """
    Convenience subclass that skips the ET charge states (M+, M-) and
    evaluates only pKa-relevant states (M, MH+, M_dep-).

    Use when only acid-base properties are needed; saves approximately half
    the DFT calculations compared to the full RedoxCalculator.

    All constructor parameters are inherited from RedoxCalculator.

    Example
    -------
    ::

        calc = pKaCalculator(xcfun_opt="pbe0", xcfun_sp="m06-2x",
                             sp_dispersion=False)
        profile = calc.run("CC(=O)O")
        print(f"pKa = {profile.pKa_M:.2f}")
    """

    def run(self, input_data, file_tag: str = "",
            row_index: Optional[int] = None) -> RedoxProfile:
        """Run pKa states with identical geometry, tags and site order on all ranks."""
        def prepare_input():
            molecule = _mol_from_smiles(input_data) if isinstance(input_data, str) else input_data
            return (_xyz_block(molecule), int(molecule.get_charge()),
                    int(molecule.get_multiplicity()))

        xyz, init_charge, multiplicity = _mpi_root_value(prepare_input, "pKa input")
        mol_obj = vlx.Molecule.read_xyz_string(xyz)
        mol_obj.set_charge(init_charge)
        mol_obj.set_multiplicity(multiplicity)
        profile = RedoxProfile()
        run_formula = _mol_formula(mol_obj)
        run_tag = _mpi_root_value(
            lambda: self._resolve_run_tag_for_molecule(
                mol_obj, file_tag=file_tag, row_index=row_index
            ), "pKa run tag"
        )
        log.info("Using file tag %s for formula %s", run_tag, run_formula)

        profile.M = self._get_or_compute_state(
            mol_obj, "M", file_tag=run_tag, conformer_search=True,
        )

        if profile.M is None:
            raise RuntimeError("Parent pKa state failed; see the preceding compute_gibbs traceback.")

        use_neutral = bool(self.from_neutral_geometry and profile.M.geometry_xyz)
        if use_neutral:
            _status("Building protonated/deprotonated states from the optimised neutral geometry")
            mol_obj = vlx.Molecule.read_xyz_string(profile.M.geometry_xyz)
            mol_obj.set_charge(init_charge)
            mol_obj.set_multiplicity(_valid_multiplicity(mol_obj, init_charge))

        acidic_H, basic_atoms = _mpi_root_value(
            lambda: self.find_protic_sites(mol_obj), "pKa site detection"
        )

        if basic_atoms and profile.M:
            plus_results = []
            for idx in basic_atoms:
                plus_results.append(self._get_or_compute_state(
                    self.protonate(mol_obj, idx, init_charge + 1),
                    f"MH+_site{idx}",
                    file_tag=run_tag,
                    conformer_search=not use_neutral,
                    screening=True,
                ))
            best_plus = self._select_best_site(plus_results, file_tag=run_tag)
            if best_plus:
                profile.MH_plus = best_plus
                profile.pKa_MH_plus = self.pka(
                    g_acid=profile.MH_plus.g_total,
                    g_base=profile.M.g_total,
                )

        if acidic_H and profile.M:
            dep_results = []
            for h_idx in acidic_H:
                dep_results.append(self._get_or_compute_state(
                    self.deprotonate(mol_obj, h_idx, init_charge - 1),
                    f"M_deprot_site{h_idx}",
                    file_tag=run_tag,
                    conformer_search=not use_neutral,
                    screening=True,
                ))
            best_dep = self._select_best_site(dep_results, file_tag=run_tag)
            if best_dep:
                profile.M_deprot = best_dep
                profile.pKa_M = self.pka(
                    g_acid=profile.M.g_total,
                    g_base=profile.M_deprot.g_total,
                )

        self._print_summary(profile)
        return profile


# ---------------------------------------------------------------------------
# CSV batch processor with graph-isomorphism deduplication
# ---------------------------------------------------------------------------

def _mol_to_graph(mol_obj) -> nx.Graph:
    """
    Build a heavy-atom NetworkX graph from a VeloxChem Molecule using
    geometry-based bond perception (_geometry_bonds / covalent radii).
    """
    labels = mol_obj.get_labels()
    bonds  = _geometry_bonds(mol_obj)

    G     = nx.Graph()
    heavy = {}   # atom index -> graph node index (heavy atoms only)
    idx   = 0
    for i, sym in enumerate(labels):
        if sym != "H":
            G.add_node(idx, element=sym)
            heavy[i] = idx
            idx += 1
    for i, j in bonds:
        if i in heavy and j in heavy:
            G.add_edge(heavy[i], heavy[j])
    return G


def _smiles_to_graph(smiles: str) -> Optional[nx.Graph]:
    """
    Build a heavy-atom NetworkX graph from a SMILES string.
    Uses _mol_from_smiles (VeloxChem first, RDKit fallback) for 3D structure,
    then _geometry_bonds for connectivity.
    """
    try:
        mol = _mol_from_smiles(smiles, charge=0)
        return _mol_to_graph(mol)
    except Exception as exc:
        log.debug("_smiles_to_graph failed for %s: %s", smiles, exc)
        return None


def _load_completed_graphs(output_folder: str) -> list:
    """
    Scan ``output_folder`` for completed HDF5 files (_M.h5) and return a
    list of deduplication tuples:

        (heavy_graph, h_count, full_formula)

    This makes deduplication stricter than graph topology alone, so molecules
    such as C(C)C and C#CC no longer collapse to the same 3-carbon scaffold.

    Builds entries from the stored geometry_xyz using VeloxChem +
    _geometry_bonds -- no SMILES parsing required.
    """
    items: list = []
    if not os.path.exists(output_folder):
        return items

    log.info("Building graph database from %s ...", output_folder)

    for fname in os.listdir(output_folder):
        if not re.search(r"_M(?:_iso\d+)?\.h5$", fname):
            continue
        try:
            with h5py.File(os.path.join(output_folder, fname), "r") as f:
                if "geometry_xyz" not in f:
                    continue
                xyz = f["geometry_xyz"][()].decode("utf-8")

            mol = vlx.Molecule.read_xyz_string(xyz)
            G = _mol_to_graph(mol)
            formula = _mol_formula(mol)
            h_count = sum(1 for sym in mol.get_labels() if sym == "H")
            items.append((G, h_count, formula))

        except Exception as exc:
            log.debug("Could not read %s: %s", fname, exc)

    log.info("Graph database: %d unique scaffold(s).", len(items))
    return items


def _is_isomorphic(
    query_g: nx.Graph,
    query_h: int,
    query_formula: str,
    existing: list,
) -> bool:
    """
    True if ``query_g`` matches any completed entry by:
      1) total H count,
      2) full molecular formula,
      3) heavy-atom graph isomorphism.
    """
    nm = isomorphism.categorical_node_match("element", None)

    for target_g, target_h, target_formula in existing:
        if target_h != query_h:
            continue
        if target_formula != query_formula:
            continue
        if len(target_g) != len(query_g):
            continue
        if isomorphism.GraphMatcher(target_g, query_g, node_match=nm).is_isomorphic():
            return True
    return False


def _csv_bool(value, default: bool = False) -> bool:
    """Parse optional CSV boolean; reject misspellings rather than silently changing workflow."""
    if pd.isna(value) or str(value).strip() == "":
        return default
    token = str(value).strip().lower()
    if token in {"true", "yes", "1", "1.0", "on"}:
        return True
    if token in {"false", "no", "0", "0.0", "off"}:
        return False
    raise ValueError(f"Invalid CSV boolean: {value!r}")


def process_csv(df: pd.DataFrame, calc: RedoxCalculator) -> None:
    """
    Process a DataFrame of molecules using exact all-atom connectivity
    matching from HDF5 records.
    """
    
    records = _load_completed_records(calc.output_folder)

    for _, row in df.iterrows():
        smiles = str(row.get("smiles", "")).strip()
        if not smiles:
            continue

        charge = int(row.get("charge", 0))
        mult_raw = row.get("multiplicity", None)
        mult = int(mult_raw) if pd.notna(mult_raw) else None
        force_run = (
            str(row.get("force_run", "False")).lower() in ("true", "1", "yes")
        )

        import copy
        row_calc = copy.copy(calc)
        row_calc.second_oxidation = _csv_bool(row.get("second_oxidation"), calc.second_oxidation)
        row_calc.second_reduction = _csv_bool(row.get("second_reduction"), calc.second_reduction)
        row_calc.from_neutral_geometry = _csv_bool(row.get("from_neutral_geometry"), calc.from_neutral_geometry)
        if isinstance(calc, pKaCalculator) and (row_calc.second_oxidation or row_calc.second_reduction):
            raise ValueError("second_oxidation/second_reduction require RedoxCalculator, not pKaCalculator")
        reason = "[FORCE]" if force_run else "[NEW]"

        try:
            mol = _mol_from_smiles(smiles, charge=charge, mult=mult)
        except Exception as exc:
            log.warning("Could not build molecule for %s: %s", smiles, exc)
            continue

        # Choose one of these policies:
        # 1) Skip only if M already exists:
        # already_done = molecule_already_done(mol, records, ("M",))
        #
        # 2) Skip only if M, M+, and M- all exist:
        required = ("M", "M+", "M-")
        if row_calc.second_oxidation:
            required += ("M++",)
        if row_calc.second_reduction:
            required += ("M--",)
        # Match charge as well as connectivity; different initial charges can share a graph.
        state_map = existing_states_for_molecule(mol, records)
        offsets = {"M": 0, "M+": 1, "M-": -1, "M++": 2, "M--": -2}
        already_done = all(any(r["charge"] == charge + offsets[lbl]
                               for r in state_map.get(lbl, [])) for lbl in required)

        if already_done and not force_run:
            log.info("Skip (already completed): %.40s", smiles)
            continue

        log.info(
            "%s Processing: %s (charge=%d, mult=%s)",
            reason,
            smiles,
            charge,
            mult if mult is not None else "auto",
        )

        try:
            profile = row_calc.run(mol)
            if profile is not None and profile.M is not None:
                register_profile_records(profile, records)
            else:
                log.warning(
                    "Run returned no anchor state for %s; not adding to completed records.",
                    smiles,
                )
        except Exception as exc:
            log.error("Failed for %s: %s", smiles, exc, exc_info=True)


def monitor_csv(
    file_path: str,
    calc: RedoxCalculator,
    interval_seconds: int = 30,
    max_iterations: Optional[int] = None,
) -> None:
    """
    Poll a CSV file for changes and trigger batch processing when it changes.

    Parameters
    ----------
    file_path        : str -- path to the CSV file.
    calc             : RedoxCalculator instance to use.
    interval_seconds : int -- polling interval (default 30 s).
    max_iterations   : int or None -- stop after N polls (None = run forever).

    CSV format: must have a ``smiles`` column; optional ``charge`` (int,
    default 0), ``force_run``, ``second_oxidation``, ``second_reduction``
    and ``from_neutral_geometry`` columns. Blank optional flags inherit calculator defaults.
    """
    last_hash: Optional[str] = None
    iteration = 0
    _print0(f"Monitoring {file_path} every {interval_seconds}s. Ctrl-C to stop.")
    try:
        while max_iterations is None or iteration < max_iterations:
            if os.path.exists(file_path):
                try:
                    with open(file_path, "rb") as fh:
                        current_hash = hashlib.md5(fh.read()).hexdigest()
                    if current_hash != last_hash:
                        _print0(f"\n[!] Change detected at {time.ctime()}")
                        process_csv(pd.read_csv(file_path), calc)
                        last_hash = current_hash
                    else:
                        _print0(".", end="", flush=True)
                except Exception as exc:
                    log.error("Error reading CSV: %s", exc)
            else:
                log.warning("File not found: %s", file_path)
            time.sleep(interval_seconds)
            iteration += 1
    except KeyboardInterrupt:
        _print0("\nMonitoring stopped.")


# ---------------------------------------------------------------------------
# Demo entry point
# ---------------------------------------------------------------------------

def _demo() -> RedoxProfile:
    """
    Quick demonstration on phenol (PBE0/m06-2x).
    Run directly:  python redox_calculator.py
    """
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    calc = RedoxCalculator(
        output_folder = "demo_results",
        xcfun_opt     = "pbe0",
        xcfun_sp      = "m06-2x",
        sp_dispersion = False,
        pH            = 7.0,
    )
    _print0("Running full redox/pKa profile for phenol ...")
    profile = calc.run("c1ccccc1O")

    _print0("\nRunning pKa-only profile for acetic acid ...")
    pka_calc = pKaCalculator(
        output_folder = "demo_results",
        xcfun_opt     = "pbe0",
        xcfun_sp      = "m06-2x",
        sp_dispersion = False,
    )
    pka_calc.run("CC(=O)O")

    return profile


if __name__ == "__main__":
    _demo()

