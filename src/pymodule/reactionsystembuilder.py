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
import numpy as np
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
from networkx.algorithms.isomorphism import categorical_node_match
import typing
from pathlib import Path
import copy
import json
import math
import sys
import os
import itertools
from enum import Enum, auto

from .veloxchemlib import hartree_in_kcalpermol, bohr_in_angstrom, Point
from .veloxchemlib import mpi_master
from .outputstream import OutputStream
from .mmforcefieldgenerator import MMForceFieldGenerator
from .atomtypeidentifier import AtomTypeIdentifier
from .solvationbuilder import SolvationBuilder
from .molecule import Molecule
from .errorhandler import assert_msg_critical
from .mathutils import safe_arccos
from .waterparameters import get_water_parameters
from .gbimplicitsolvent import GBImplicitSolvent
from .openmmdynamics import OpenMMDynamics

try:
    import openmm as mm
    import openmm.app as mmapp
    import openmm.unit as mmunit
except ImportError:
    pass

# Name of the global parameter that carries lambda in a lambda-parametric
# integration system (keyword lambda_parametric).
EVB_LAMBDA = 'evb_lambda'

# OpenMM's Coulomb constant (kJ nm / (mol e^2)), as its NonbondedForce uses it
ONE_4PI_EPS0 = 138.93545764438198

# Torsion scaling modes of a lambda-parametric torsion term: linear in the
# reactant (1 - lambda) or the product (lambda), or switched (see
# ReactionSystemBuilder._get_lambda_scaling).
_TORSION_LINEAR_REACTANT = 0
_TORSION_LINEAR_PRODUCT = 1
_TORSION_SWITCH_REACTANT = 2
_TORSION_SWITCH_PRODUCT = 3


def set_evb_lambda(context, lam):
    """Move a Context of a lambda-parametric EVB system to lambda lam.

    Context.setParameter alone is not enough: OpenMM computes the dispersion
    correction of a NonbondedForce from the parameter defaults of the System,
    not from the Context, so the energy would keep the correction of the old
    lambda. The defaults of every force of the Context's System are therefore
    moved to lam as well (they must agree, or no new Context can be made from
    the System), and the NonbondedForce is updated in the Context.

    Constraints are not updated: a constraint length taken from the system at
    another lambda (EvbFepDriver.constrain_H) stays as it was.

    :param context: the OpenMM Context.
    :param lam: the new value of lambda.
    """

    context.setParameter(EVB_LAMBDA, lam)
    system = context.getSystem()
    for force in system.getForces():
        if not hasattr(force, 'getNumGlobalParameters'):
            continue
        for index in range(force.getNumGlobalParameters()):
            if force.getGlobalParameterName(index) == EVB_LAMBDA:
                force.setGlobalParameterDefaultValue(index, lam)
                if (isinstance(force, mm.NonbondedForce)
                        and force.getUseDispersionCorrection()
                        and force.getNumParticleParameterOffsets() > 0):
                    force.updateParametersInContext(context)


def fixed_lambda_system(system):
    """A copy of a lambda-parametric EVB system without NonbondedForce
    parameter offsets, for tools that read the NonbondedForce parameters
    directly (EvbTrajectoryAnalysis).

    At the lambda of the parameter defaults, the offsets are folded into the
    particle parameters, and the 1-4 exceptions of the force "Reaction 1-4
    exceptions" are put back into the NonbondedForce, with the values the
    per-lambda build gives them. The custom reaction forces keep lambda as
    their parameter default. A system without EVB_LAMBDA is returned as a
    plain copy.

    :param system: the OpenMM System.

    :return:
        The copy.
    """

    import copy

    system = copy.deepcopy(system)
    nb_forces = [
        f for f in system.getForces() if isinstance(f, mm.NonbondedForce)
    ]
    if len(nb_forces) != 1:
        return system
    nb = nb_forces[0]
    names = [
        nb.getGlobalParameterName(i)
        for i in range(nb.getNumGlobalParameters())
    ]
    if EVB_LAMBDA not in names:
        return system
    lam = nb.getGlobalParameterDefaultValue(names.index(EVB_LAMBDA))

    for i in range(nb.getNumParticleParameterOffsets()):
        name, index, dq, dsigma, depsilon = nb.getParticleParameterOffset(i)
        assert_msg_critical(name == EVB_LAMBDA,
                            f"Unexpected parameter offset of '{name}'")
        q, sigma, epsilon = nb.getParticleParameters(index)
        nb.setParticleParameters(
            index,
            q.value_in_unit(mmunit.elementary_charge) + lam * dq,
            sigma.value_in_unit(mmunit.nanometer) + lam * dsigma,
            epsilon.value_in_unit(mmunit.kilojoule_per_mole) + lam * depsilon)
        nb.setParticleParameterOffset(i, name, index, 0.0, 0.0, 0.0)
    assert_msg_critical(nb.getNumExceptionParameterOffsets() == 0,
                        "Unexpected exception parameter offsets")

    moved = [
        i for i in range(system.getNumForces())
        if system.getForce(i).getName() == "Reaction 1-4 exceptions"
    ]
    if moved:
        exception_index = {}
        for i in range(nb.getNumExceptions()):
            p1, p2 = nb.getExceptionParameters(i)[:2]
            exception_index[tuple(sorted((p1, p2)))] = i
        force = system.getForce(moved[0])
        for i in range(force.getNumBonds()):
            p1, p2, (cq, ce, q1A, q1B, q2A, q2B, s1A, s1B, s2A, s2B, e1A, e1B,
                     e2A, e2B) = force.getBondParameters(i)
            q1, q2 = q1A + lam * (q1B - q1A), q2A + lam * (q2B - q2A)
            s1, s2 = s1A + lam * (s1B - s1A), s2A + lam * (s2B - s2A)
            e1, e2 = e1A + lam * (e1B - e1A), e2A + lam * (e2B - e2A)
            index = exception_index[tuple(sorted((p1, p2)))]
            nb.setExceptionParameters(index, p1, p2, cq * q1 * q2,
                                      0.5 * (s1 + s2), ce * math.sqrt(e1 * e2))
        system.removeForce(moved[0])
    return system


def parametric_harmonic_bonds(force):
    """The harmonic bonds of a lambda-parametric bond force, evaluated at the
    lambda of the force's parameter default.

    :param force: an OpenMM Force.

    :return:
        A list of (particle1, particle2, length, force constant) for each bond
        with a positive force constant, or None if force is not a harmonic bond
        force of a lambda-parametric system.
    """

    if not isinstance(force, mm.CustomBondForce):
        return None
    names = [
        force.getPerBondParameterName(i)
        for i in range(force.getNumPerBondParameters())
    ]
    if names != ['eqA', 'eqB', 'fcA', 'fcB']:
        return None
    globals_ = {
        force.getGlobalParameterName(i):
        force.getGlobalParameterDefaultValue(i)
        for i in range(force.getNumGlobalParameters())
    }
    lam = globals_[EVB_LAMBDA]
    bonds = []
    for i in range(force.getNumBonds()):
        p1, p2, (eqA, eqB, fcA, fcB) = force.getBondParameters(i)
        eq = eqA * (1 - lam) + eqB * lam
        fc = fcA * (1 - lam) + fcB * lam
        if 'evb_bond_tightening' in globals_:
            p = globals_['evb_bond_tightening']
            gamma = globals_['evb_bond_fc_factor']
            min_eq = min(eqA, eqB)
            dif_eq = abs(eqA - eqB)
            if dif_eq > 0:
                eq = ((max(0.0, eq - min_eq) / dif_eq)**p * dif_eq) + min_eq
            fc = fc * (4 * (lam - 0.5)**2 * (1 - gamma) + gamma)
        if fc > 0:
            bonds.append((p1, p2, eq, fc))
    return bonds


class ReactionSystemBuilder():

    @staticmethod
    def assert_consistent_atom_ordering(states, context):
        """Every state of a reaction path must use one and the same atom ordering.

        Two independently built states carry the same atoms in a different
        sequence. Nothing downstream notices: the trajectory, the systems and the
        topology all index by position, so a permuted state silently scores every
        frame against the wrong physical atom instead of failing. The ordering is
        therefore verified wherever it could have diverged rather than assumed.

        Args:
            states: the state force fields, each with its molecule attached.
            context: what is being checked, quoted in the error message.
        """

        reference = states[0].molecule
        ref_elements = reference.get_element_ids()
        ref_masses = reference.get_masses()
        for k, state in enumerate(states[1:], start=1):
            molecule = state.molecule
            assert_msg_critical(
                molecule.number_of_atoms() == reference.number_of_atoms(),
                f"Atom ordering mismatch during {context}: state {k + 1} has "
                f"{molecule.number_of_atoms()} atoms but state 1 has "
                f"{reference.number_of_atoms()}")
            elements = molecule.get_element_ids()
            masses = molecule.get_masses()
            for i, (ref_element, element) in enumerate(zip(ref_elements, elements)):
                assert_msg_critical(
                    int(ref_element) == int(element),
                    f"Atom ordering mismatch during {context}: atom {i + 1} is "
                    f"element {int(ref_element)} in state 1 but element "
                    f"{int(element)} in state {k + 1}. All states of a reaction "
                    "path must share one atom ordering.")
            for i, (ref_mass, mass) in enumerate(zip(ref_masses, masses)):
                assert_msg_critical(
                    abs(ref_mass - mass) < 1e-6,
                    f"Atom ordering mismatch during {context}: atom {i + 1} has "
                    f"mass {ref_mass} in state 1 but {mass} in state {k + 1}")

    from .gbimplicitsolvent import GBImplicitSolvent

    def __init__(self, comm=None, ostream=None):
        '''
        Initialize the EVB driver class.
        '''

        if comm is None:
            comm = MPI.COMM_WORLD

        if ostream is None:
            if comm.Get_rank() == mpi_master():
                ostream = OutputStream(sys.stdout)
            else:
                ostream = OutputStream(None)

        # output stream
        self.ostream = ostream

        # MPI information
        self.comm = comm
        self.rank = comm.Get_rank()
        self.size = comm.Get_size()

        self.temperature: float = 300

        self.sc_alpha_lj: float = 0.7
        self.sc_alpha_q: float = 0.3
        self.sc_sigma_q: float = 1.0
        self.sc_power: float = 1 / 6  # The exponential power in the soft core expression
        self.morse_D_default: float = 500  # kj/mol, default dissociation energy if none is given
        self.morse_couple: float = 1  # kj/mol, scaling for the morse potential to emulate a coupling between two overlapping bonded states

        # self.centroid_k: float = 50000  # kj/mol nm, force constant for the position restraints
        # self.centroid_offset: float = -0.2 #A
        # self.centroid_complete_ligand: bool = True # If false, the centroid force will only be applied to the reacting atoms, if true, the complete ligand will be used for the centroid force

        self.frozen_k: float = 10000.0  # kJ/mol/nm², very stiff spring for frozen atoms

        self.coul14_scale: float = 0.833
        self.lj14_scale: float = 0.5
        self.nb_cutoff: float = 1.  # nm, minimal cutoff for the nonbonded force

        self.pressure: float = 1.
        self.solvent: str = None  #type: ignore
        self.padding: float = 1.5
        self.no_reactant: bool = False
        self.E_field: list[float] = [0, 0, 0]  # V/m
        self.neutralize: bool = False

        self.soft_core_coulomb_pes_static = False
        self.soft_core_lj_pes_static = False

        self.soft_core_coulomb_pes_dynamic = True
        self.soft_core_lj_pes_dynamic = True

        self.soft_core_coulomb_int = False
        self.soft_core_lj_int = False

        # self.bonded_integration: bool = True  # If the integration potential should use bonded (harmonic/morse) forces for forming/breaking bonds, instead of replacing them with nonbonded potentials
        self.bonded_integration_bond_fac: float = 0.2  # Scaling factor for the bonded integration forces.
        self.bonded_integration_angle_fac: float = 0.1  # Scaling factor for the bonded integration forces.
        self.torsion_lambda_switch: float = 0.25  # The minimum (1-maximum) lambda value at which to start turning on (have turned of) the proper torsion for the product (reactant)

        self.int_nb_const_exceptions = True  # If the exceptions for the integration nonbonded force should be kept constant over the entire simulation

        self.dynamic_bond_tightening = 3.25  # Power for tigthening breaking and forming bonds during the integration
        self.dynamic_bond_fc_factor = 0.8  # Force constant factor for the dynamic bond tightening

        self.verbose = False

        self.constraints: list[dict] = []
        self.frozen_atoms: list[int] = []

        self.k = 4.184 * hartree_in_kcalpermol() * 0.1 * bohr_in_angstrom(
        )  # Coulombic pre-factor
        F = 96485.3321233100184  # C/mol, Faraday constant
        self.E_field_factor = F * 10**-12  # Conversion factor from V/m to kJ/(e nm mol)

        self.deg_to_rad: float = np.pi / 180

        self.data_folder: str | None = None
        self.run_folder: str | None = None
        self.pdb: str | None = None
        self.pdb_active_res: list[
            dict] | None = None  # Residue ids of the residues active in the reaction in the PDB file

        # vlx reactant atom id -> real openmm Atom for the reacting atoms in the PDB
        self.reaction_atoms: dict = {}

        # Ordered system-particle indices of the solute/reaction atoms (the
        # reactant fragment), populated during build_systems. Used by the
        # nonbonded decomposition; reconstructed from the topology for a
        # post-hoc decomposition (see EvbFepDriver).
        self.reaction_atom_indices: list = []

        # When a reacting residue does not match an AMBER template (e.g. a
        # modified/reacting residue), the bonds/angles/torsions that connect it to the
        # surrounding PDB structure receive no AMBER parameters and are
        # silently dropped. When enabled, the missing boundary terms are
        # reconstructed from the reactant/product fragments (which encode the
        # junction via their capping atoms). See _match_boundary_atoms.
        self.reconstruct_boundary_bonds: bool = True
        # vlx reactant atom id -> real openmm Atom for the capping atoms that
        # were resolved onto real neighboring PDB atoms. Deliberately kept
        # separate from self.reaction_atoms (see _match_boundary_atoms).
        self.boundary_atoms: dict = {}

        # Internal bookkeeping populated by _match_boundary_atoms /
        # _classify_boundary_terms (see those methods). Kept empty by default so
        # the boundary-force / exception paths are inert when there is no
        # boundary to reconstruct.
        self._boundary_bond_keys: list = []
        self._boundary_angle_keys: list = []
        self._boundary_torsion_keys: list = []
        self._boundary_improper_keys: list = []
        self._boundary_nb_exception_keys: list = []
        self._boundary_atom_nb_params: dict = {}
        self._boundary_exception_index: dict = {}

        # Residue cuts: pdb_active_res entries with a 'cut' put only the side
        # chain beyond the cut bond into the reacting fragment (see
        # _resolve_residue_cut). Populated by _system_from_pdb, empty (and
        # inert) for whole-residue entries.
        # One dict per cut: residue, cut, host, evb_cut, evb_atoms,
        # rest_atoms, cap, shift.
        self._cuts: list = []
        # vlx id of each cut's H cap -> the openmm Atom it stands for (the
        # host). The host carries the cap's charge.
        self._cut_caps: dict = {}
        # NonbondedForce exceptions of the 1-4 pairs (PDB topology) that
        # involve an atom whose charge the builder sets, as (exception
        # index, particle 1, particle 2), with the AMBER 1-4 scale factors.
        self._pdb_14_exceptions: list = []
        self._pdb_14_pairs: set = set()
        self._pdb_coul14: float = 1.0 / 1.2
        self._pdb_lj14: float = 0.5
        self._boundary_summary: list = []
        self._boundary_crossings: list = []
        self._atom_boundary: dict = {}

        self.no_force_groups: bool = False
        self.nb_switching_function: bool = True

        self.graphene = False
        self.graphene_size_nm = 4
        self.CNT = False
        self.CNT_radius_nm = 0.5

        self.begin_index = 0
        # Parameters of water solvent molecules (waterparameters.py). None
        # takes the water solvent's own name. TIP3P ('tip3p', 'ctip3p') is
        # rigid (constrained O-H and H-H), as the force fields that use it
        # intend; with 'tip3p' the counter-ions take amber14's TIP3P ion
        # parameters. EvbDriver chooses 'tip3p' for protein configurations.
        self.water_model: str | None = None

        # Build each step's integration systems as one System in which lambda
        # is the global parameter EVB_LAMBDA (see _parametric_system), instead
        # of one System per lambda with the values built in. Not available
        # with an implicit solvent model, which falls back to the per-lambda
        # systems with a warning.
        self.lambda_parametric: bool = True

        # Multi-step bookkeeping. reactive_bonds is the union, over every step
        # of the reaction path, of the bonds that form or break anywhere along
        # it; bond_registry carries one path-global reference force constant per
        # such pair (see ReactionForceFieldBuilder._build_reactive_bond_registry).
        #
        # Both stay None for an ordinary two-state build, in which case every
        # pair set is derived from the reactant/product pair exactly as before.
        # They are only populated through build_multi_step_systems, because the
        # rules they select make each state's description depend on the whole
        # path rather than on one pair - which is what keeps E_k identical no
        # matter which step it is evaluated from, at the cost of differing in
        # detail from the legacy two-state treatment (see _reactive_pairs).
        self.reactive_bonds: set | None = None
        self.bond_registry: dict | None = None
        # All states of the path, in state order, when built multi-step.
        self.states: list | None = None

        self.implicit_solvent_model: str | None = None
        self.solute_dielectric: float = 1.0
        self.solvent_dielectric: float = 78.39

        # Conformational TS parameters.  Set by build_systems when
        # 'conformer_active_torsion' is present in the configuration dict.
        # conformer_active_torsion is handled outside the keywords loop
        # because it is a tuple rather than a plain scalar.
        self.conformer_active_torsion: tuple | None = None
        self.conformer_phi_reactant: float = 0.0
        self.conformer_phi_product: float = 0.0
        self.conformer_k: float = 200.0

        self.keywords = {
            "temperature": float,
            "nb_cutoff": float,
            # "bonded_integration": bool,
            "bonded_integration_bond_fac": float,
            "bonded_integration_angle_fac": float,
            "torsion_lambda_switch": float,
            "soft_core_coulomb_pes_static": bool,
            "soft_core_lj_pes_static": bool,
            "soft_core_coulomb_pes_dynamic": bool,
            "soft_core_lj_pes_dynamic": bool,
            "soft_core_coulomb_int": bool,
            "soft_core_lj_int": bool,
            "int_nb_const_exceptions": bool,
            "dynamic_bond_tightening": float,
            "dynamic_bond_fc_factor": float,
            "pressure": float,
            "solvent": str,
            "water_model": str,
            "padding": float,
            "no_reactant": bool,
            "E_field": list,
            "neutralize": bool,
            "morse_D_default": float,
            "morse_couple": float,
            "frozen_k": float,
            "coul14_scale": float,
            "lj14_scale": float,
            "pdb": str,
            "pdb_active_res": list,
            "no_force_groups": bool,
            "nb_switching_function": bool,
            'graphene': bool,
            'graphene_size_nm': float,
            "CNT": bool,
            "CNT_radius_nm": float,
            "implicit_solvent_model": str,
            "solute_dielectric": float,
            "solvent_dielectric": float,
            "conformer_phi_reactant": float,
            "conformer_phi_product": float,
            "conformer_k": float,
            "frozen_atoms": list,
            "reconstruct_boundary_bonds": bool,
            "lambda_parametric": bool,
        }

    def build_systems(
        self,
        reactant: MMForceFieldGenerator,
        product: MMForceFieldGenerator,
        lambda_vec: list,
        configuration: dict,
        constraints: list | None = None,
    ):
        """Build the lambda-interpolated systems for a single reactant ->
        product step, together with the two PES systems.

        A one-step reaction is just the shortest reaction path, so this is a
        wrapper over build_multi_step_systems that names the two PES systems
        'reactant' and 'product' the way two-state callers expect.
        """

        step_systems, pes_systems, topology, positions = (
            self.build_multi_step_systems(
                [reactant, product],
                lambda_vec,
                configuration,
                constraints,
            ))

        systems = dict(step_systems[0])
        systems['reactant'] = pes_systems[0]
        systems['product'] = pes_systems[1]

        self.systems = systems
        self.ostream.flush()
        return self.systems, topology, positions

    def build_multi_step_systems(
        self,
        states: list,
        lambda_vec: list,
        configuration: dict,
        constraints: list | None = None,
        reactive_bonds: set | None = None,
        bond_registry: dict | None = None,
    ):
        """Build the systems for a reaction path of arbitrary length.

        The environment (box, solvent, counterions, protein) is built exactly
        once, from state 0, so every step shares one topology and one particle
        ordering. Each step then gets its own lambda-interpolated systems, and
        each state gets exactly one PES system - which is what makes E_k the
        same quantity no matter which step it is evaluated from.

        Args:
            states: the N state force fields, all in one atom ordering.
            lambda_vec: the lambda vector, shared by every step.
            configuration: the configuration dict, as for build_systems.
            constraints: constraints applied in every frame.
            reactive_bonds: the union over all steps of the forming and breaking
                bonds. Derived from the states if not given.
            bond_registry: per reactive pair, the path-global reference force
                constant (see ReactionForceFieldBuilder).

        Returns:
            tuple: list of per-step {lambda: System} dicts, {state index: PES
            System}, the shared topology, and the initial positions.
        """

        assert_msg_critical(
            len(states) >= 2,
            f"At least two states are required, got {len(states)}")

        ReactionSystemBuilder.assert_consistent_atom_ordering(
            states, "multi-step system building")

        if reactive_bonds is None:
            reactive_bonds = set()
            for left, right in zip(states[:-1], states[1:]):
                reactive_bonds |= set(left.bonds) ^ set(right.bonds)
        self.reactive_bonds = set(reactive_bonds)
        self.bond_registry = bond_registry

        system, nb_force, E_field = self._build_base_system(
            states, configuration, constraints)

        assert_msg_critical(
            len(states) == 2 or not (self.CNT or self.graphene),
            'ReactionSystemBuilder: CNT and graphene environments are not '
            'supported for a reaction path of more than two states.')

        if self.lambda_parametric and self.implicit_solvent_model is not None:
            self.ostream.print_warning(
                "lambda_parametric is not available with an implicit solvent "
                "model: building one system per lambda instead")
            self.ostream.flush()

        step_systems = []
        for step, (left, right) in enumerate(zip(states[:-1], states[1:])):
            self.ostream.print_info(
                f"Interpolating systems for step {step + 1} "
                f"(state {step + 1} -> state {step + 2})")
            self.ostream.flush()
            self.reactant = left
            self.product = right
            if self.lambda_parametric and self.implicit_solvent_model is None:
                interpolate = self._parametric_system
            else:
                interpolate = self._interpolate_system
            step_systems.append(
                interpolate(
                    system,
                    lambda_vec,
                    nb_force,
                    E_field,
                ))

        pes_systems = self._build_state_pes_systems(system, states, nb_force,
                                                    E_field)

        self.ostream.flush()
        return step_systems, pes_systems, self.topology, self.positions

    def _build_base_system(
        self,
        states: list,
        configuration: dict,
        constraints: list | None = None,
    ):
        """Build everything that does not depend on lambda or on the step: the
        particles, the topology, the environment (box, solvent, protein) and the
        electric field.

        The solute is added from state 0, and the box is sized so that it holds
        every state, since one and the same box has to serve the whole path.
        """

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        reactant = states[0]
        product = states[-1] if len(states) > 1 else states[0]

        for keyword, val in self.keywords.items():
            if keyword in configuration:
                if (not isinstance(configuration[keyword], val)
                        and not (isinstance(configuration[keyword], int)
                                 and val == float)):
                    raise TypeError(
                        f"Configuration option {keyword} should be of type {val}, but got {type(configuration[keyword])} instead."
                    )
                else:
                    setattr(self, keyword, configuration[keyword])
                    self.ostream.print_info(
                        f"{keyword}: {getattr(self, keyword)}")

            else:
                self.ostream.print_info(
                    f"{keyword}: {getattr(self, keyword)} (default)")
        # conformer_active_torsion is a tuple, handled separately
        if 'conformer_active_torsion' in configuration:
            self.conformer_active_torsion = tuple(
                configuration['conformer_active_torsion'])
            self.ostream.print_info(
                f"conformer_active_torsion: {self.conformer_active_torsion}")
        self.ostream.flush()
        # Output folder for the detailed boundary-parameterisation log (set by
        # EvbDriver; may be absent when the builder is driven directly).
        self.data_folder = configuration.get("data_folder", self.data_folder)
        self.reactant = reactant
        self.product = product
        self.states = list(states)

        if constraints is not None:
            self.constraints = constraints

        # Per-build PDB bookkeeping; must not leak into a later build.
        self._cuts = []
        self._cut_caps = {}
        self._pdb_14_exceptions = []
        self._pdb_14_pairs = set()

        if self.pdb is None:
            system = mm.System()
            topology = mmapp.Topology()

            nb_force = mm.NonbondedForce()

            cmm_remover = mm.CMMotionRemover()
            system.addForce(nb_force)
            system.addForce(cmm_remover)
            vlx_mol = Molecule(reactant.molecule)
            self.positions = vlx_mol.get_coordinates_in_angstrom()
        else:
            system, topology, vlx_mol, self.reaction_atoms = self._system_from_pdb(
            )
            nb_force = [
                force for force in system.getForces()
                if isinstance(force, mm.NonbondedForce)
            ][0]
            cmm_remover = [
                force for force in system.getForces()
                if isinstance(force, mm.CMMotionRemover)
            ][0]

        nb_force.setName("NonbondedForce")
        if self.solvent:
            nb_force.setNonbondedMethod(mm.NonbondedForce.PME)
        else:
            nb_force.setNonbondedMethod(mm.NonbondedForce.NoCutoff)
        cmm_remover.setName("CMMotionRemover")
        if not self.no_force_groups:
            nb_force.setForceGroup(EvbForceGroup.NB_FORCE_INT.value)
            cmm_remover.setForceGroup(EvbForceGroup.CMM_REMOVER.value)

        self._add_reactant(system, topology, nb_force)

        # Set the positions and make a box for it

        box = None
        if self.CNT or self.graphene:
            box = self._add_CNT_graphene(system, nb_force, topology, vlx_mol)

        # assert False, "Rethink CNT/graphene input"

        if self.CNT or self.graphene or self.solvent:
            box = self._configure_pbc(system, topology, nb_force, box)  # A
            if self.solvent:
                if self.pdb is not None and self.neutralize:
                    # The molecule read from the PDB file has charge 0, so
                    # SolvationBuilder would add no counter-ions.
                    pdb_charge = self._pdb_total_charge(nb_force)
                    vlx_mol.set_charge(pdb_charge)
                    self.ostream.print_info(
                        f"Total charge of the PDB system: {pdb_charge:d}")
                    self.ostream.flush()
                box = self._add_solvent(system, vlx_mol, self.solvent, topology,
                                        nb_force, self.neutralize, self.padding,
                                        box)

        if self.solvent:
            barostat = self._add_barostat(system)
        else:
            assert_msg_critical(
                not configuration.get("isobaric", False),
                "Cannot use isobaric ensemble without solvent.")

        if self.implicit_solvent_model is not None:
            assert_msg_critical(
                not self.solvent,
                'EvbSystemBuilder: implicit_solvent_model and solvent (explicit) '
                'cannot be used simultaneously.')
            assert_msg_critical(
                not self.CNT and not self.graphene,
                'EvbSystemBuilder: implicit_solvent_model is not compatible '
                'with CNT or graphene environments.')
            self._add_implicit_solvent(system, topology, nb_force)

        E_field = None
        if np.any(abs(np.array(self.E_field)) > 0.001):
            E_field = self._add_E_field(system, self.E_field)

        self.topology: mmapp.Topology = topology

        self.ostream.flush()
        return system, nb_force, E_field

    def _pdb_total_charge(self, nb_force):
        """Integer total charge of a PDB-route system, before solvation.

        The fragment atoms and the cut hosts do not carry their final charges
        yet (they are set per lambda), so their NonbondedForce charges are
        replaced by the fragment's net charge: the fragment atoms keep their
        fragment charges, and each host carries its H cap's.
        """

        fragment = {atom.index for atom in self.reaction_atoms.values()}
        fragment.update(host.index for host in self._cut_caps.values())
        total = sum(
            nb_force.getParticleParameters(i)[0].value_in_unit(
                mmunit.elementary_charge)
            for i in range(nb_force.getNumParticles())
            if i not in fragment)
        if not self.no_reactant:
            total += sum(
                atom['charge'] for atom in self.reactant.atoms.values())
        assert_msg_critical(
            abs(total - round(total)) < 1e-4,
            f"ReactionSystemBuilder: the PDB system carries a total charge of "
            f"{total:.6f} e, not an integer, so it cannot be neutralized. "
            "Check the fragment charges and the charges of the residues in "
            "pdb_active_res, including the rest of any cut residue.")
        return int(round(total))

    def _system_from_pdb(self):
        if self.pdb[-4:] == '.cif':
            pdb_file = mmapp.PDBxFile(self.pdb)
            topology = pdb_file.topology
            positions = pdb_file.positions
            temp_pdb = mmapp.PDBFile.writeFile(topology, positions, 'temp.pdb')
            system_mol = Molecule.read_pdb_file('temp.pdb')
            os.unlink('temp.pdb')
        else:
            pdb_file = mmapp.PDBFile(self.pdb)
            topology = pdb_file.getTopology()
            system_mol = Molecule.read_pdb_file(self.pdb)
        # posres_atoms = [atom for atom in topology.atoms()]

        forcefield = mmapp.ForceField("amber14-all.xml",
                                      str(Path("amber14") / "tip3pfb.xml"))
        templates, residues = forcefield.generateTemplatesForUnmatchedResidues(
            topology)

        if len(templates) > len(self.pdb_active_res):
            self.ostream.print_warning(
                f"More unmatched residues found in the PDB file than specified in pdb_active_res. If this leads to problems, consider fixing your pdb"
            )
            self.ostream.flush()

        self.ostream.print_info(
            f"Found {len(templates)} unmatched residues: {residues}")
        self.ostream.flush()

        # # Guard against residues that might have standard names
        for i in range(len(templates)):
            templates[i].name = f"{templates[i].name}_evb"

        for t, template in enumerate(templates):
            for i, atom in enumerate(template.atoms):
                forcefield.registerAtomType({
                    'name':
                    f'evb_{atom.name}_{t}',
                    'class':
                    'evb_placeholder',
                    'mass':
                    atom.element.mass.value_in_unit(mmunit.dalton),
                    'element':
                    atom.element
                })
                template.atoms[i].type = f'evb_{atom.name}_{t}'
            template.overrideLevel = 1
            forcefield.registerResidueTemplate(template)

        nbforce = forcefield.getGenerators()[2]
        nbforce.registerAtom({
            'class': 'evb_placeholder',
            'charge': 0.0,
            'epsilon': 0.0,
            'sigma': 1.0,
        })
        # The 1-4 scale factors of the protein force field, used for the 1-4
        # exceptions between atoms whose charges the builder sets and the
        # protein (see _collect_pdb_14_exceptions).
        self._pdb_coul14 = float(nbforce.coulomb14scale)
        self._pdb_lj14 = float(nbforce.lj14scale)

        system = forcefield.createSystem(
            topology,
            removeCMMotion=True,
        )

        self.positions = system_mol.get_coordinates_in_angstrom()

        self._cuts = []
        self._cut_caps = {}
        self._pdb_14_exceptions = []
        self._pdb_14_pairs = set()

        reaction_atoms = {}
        if self.no_reactant:
            return system, topology, system_mol, reaction_atoms

        unmatched_residues = {residue.index for residue in residues}

        residues = []
        # The atoms that go into the reacting fragment: whole residues, or the
        # side of a cut residue beyond its cut bond.
        res_atoms = []
        # Per entry, which PDB atoms react ('reacting_atoms'; see
        # _select_mapping): entry label -> None, 'closest' or a set of atom
        # indices; and the entry label of every matched PDB atom.
        reacting_spec = {}
        entry_of_atom = {}
        for res_dict in self.pdb_active_res:
            # all atoms already exist in the topology, pdb: top, matching chain id with removed_chain
            # the pdb residue should be checked against the reactant, and an index mapping should be found out #todo
            # these should be added to the reaction_atoms
            chain = [c for c in topology.chains()
                     if c.id == res_dict['chain']][0]
            residue = [
                r for r in chain.residues() if int(r.id) == res_dict['residue']
            ][0]
            residues.append(residue)
            if res_dict.get('cut') is None:
                entry_atoms = list(residue.atoms())
            else:
                assert_msg_critical(
                    residue.index not in unmatched_residues,
                    f"ReactionSystemBuilder: residue {residue.name}"
                    f"{residue.id} (chain {residue.chain.id}) matches no "
                    "amber14 template, so it cannot be cut: the rest of the "
                    "residue would have no force field parameters.")
                cut = self._resolve_residue_cut(residue, res_dict['cut'])
                self._cuts.append(cut)
                entry_atoms = cut['evb_atoms']
            res_atoms.extend(entry_atoms)

            label = (f"{residue.name}{residue.id} "
                     f"(chain {residue.chain.id})")
            for atom in entry_atoms:
                entry_of_atom[atom.index] = label
            reacting_spec[label] = self._parse_reacting_atoms(
                res_dict.get('reacting_atoms'), entry_atoms, label)

        iterator = self._get_mapped_atom_ids_from_atoms(res_atoms)

        mapping = self._select_mapping(iterator, res_atoms, entry_of_atom,
                                       reacting_spec)

        for id in mapping.keys():
            self.reactant.atoms[id]['pdb'] = 'sys'
        for vlx_id, res_id in mapping.items():
            reaction_atoms.update({
                vlx_id: [atom for atom in res_atoms if atom.index == res_id][0]
            })

        system = self._delete_pdb_forces(system,
                                         [atom.index for atom in res_atoms])

        self.ostream.print_info(
            f"Reacting residues with {len(res_atoms)} atoms added to reaction_atoms"
        )
        self.ostream.flush()

        for id in self.reactant.atoms.keys():
            if self.reactant.atoms[id].get('pdb') != 'sys':
                self.reactant.atoms[id]['pdb'] = 'unmapped'

        # The pdb tags are written onto state 0 but are read per atom index by
        # every state (the solute is added once, and the nonbonded parameters of
        # every state are set through the same reaction_atoms mapping), so they
        # have to be mirrored onto the whole path.
        self._mirror_pdb_tags()

        # Reconstruct the bonded terms (and 1-4 nonbonded exceptions) that
        # connect the reacting residue(s) to the surrounding PDB structure but
        # were dropped because the residue did not match an AMBER template.
        if self.reconstruct_boundary_bonds:
            self._match_boundary_atoms(residues, mapping, system, res_atoms,
                                       reaction_atoms)
            self._print_boundary_summary()
            # _match_boundary_atoms retags the resolved capping atoms as
            # 'boundary' on state 0; mirror that too.
            self._mirror_pdb_tags()

        if self._cuts:
            self._resolve_cut_caps(mapping)
            self._shift_cut_rest_charges(system)
            self._warn_cut_reacting_atoms(reaction_atoms)

        self._collect_pdb_14_exceptions(system, topology, reaction_atoms)

        return system, topology, system_mol, reaction_atoms

    def _mirror_pdb_tags(self):
        """Copy state 0's pdb tags ('sys' / 'unmapped' / 'boundary') onto every
        other state of the path, by atom index."""

        if self.states is None or len(self.states) < 2:
            return

        ReactionSystemBuilder.assert_consistent_atom_ordering(
            self.states, "pdb tag mirroring")

        reference = self.states[0]
        for state in self.states[1:]:
            if state is reference:
                continue
            for atom_id, atom in reference.atoms.items():
                tag = atom.get('pdb')
                if tag is None:
                    state.atoms[atom_id].pop('pdb', None)
                else:
                    state.atoms[atom_id]['pdb'] = tag

    def _parse_reacting_atoms(self, value, entry_atoms, label):
        """Check the 'reacting_atoms' entry of a pdb_active_res dict: None,
        'closest', or a list of names of the entry's PDB atoms (the reacting
        side of a cut residue). Returns None, 'closest' or a set of atom
        indices."""

        if value is None:
            return None
        if isinstance(value, str):
            assert_msg_critical(
                value == 'closest',
                f"ReactionSystemBuilder: 'reacting_atoms' of {label} must be "
                f"'closest' or a list of atom names, got {value!r}.")
            return 'closest'
        assert_msg_critical(
            isinstance(value, (list, tuple)) and len(value) > 0 and
            all(isinstance(name, str) for name in value),
            f"ReactionSystemBuilder: 'reacting_atoms' of {label} must be "
            f"'closest' or a list of atom names, got {value!r}.")
        by_name = {atom.name: atom for atom in entry_atoms}
        for name in value:
            assert_msg_critical(
                name in by_name,
                f"ReactionSystemBuilder: 'reacting_atoms' of {label}: no atom "
                f"named {name} in the part of the residue that goes into the "
                "reacting fragment.")
        return {by_name[name].index for name in value}

    def _select_mapping(self,
                        mappings,
                        atoms,
                        entry_of_atom,
                        reacting_spec,
                        max_mappings=100000):
        """Pick one embedding of the PDB atoms into the reactant fragment.

        The graph match goes by elements and bonds only, so it cannot tell
        symmetry-equivalent atoms apart (the two oxygens of a carboxylate).
        That is harmless for atoms that do not react, but decides the reaction
        for the atoms of a forming or breaking bond. Embeddings are therefore
        grouped by where they put the reacting fragment atoms:

        - one placement only: the first embedding is taken (no input needed);
        - several: every pdb_active_res entry involved must say which of its
          atoms react, through 'reacting_atoms': a list of PDB atom names
          (only embeddings that put these atoms on reacting fragment atoms are
          kept), or 'closest' (the placement with the smallest sum of PDB
          distances over the reactive pairs). Otherwise the build stops.

        :param mappings: iterator of embeddings (fragment id -> atom index).
        :param atoms: the matched PDB atoms (openmm Atoms), for messages.
        :param entry_of_atom: atom index -> label of its pdb_active_res entry.
        :param reacting_spec: entry label -> None, 'closest' or a set of atom
            indices (see _parse_reacting_atoms).
        """

        pairs = sorted(self.reactive_bonds or ())
        reacting = sorted({i for pair in pairs for i in pair})
        required = set()
        for spec in reacting_spec.values():
            if isinstance(spec, set):
                required |= spec

        # placement of the reacting atoms -> first embedding with it
        placements = {}
        count = 0
        for mapping in mappings:
            count += 1
            placement = tuple((i, mapping[i]) for i in reacting if i in mapping)
            if required <= {atom for _, atom in placement}:
                placements.setdefault(placement, mapping)
            if count >= max_mappings:
                self.ostream.print_warning(
                    f"Stopped after {count} embeddings of the PDB atoms into "
                    "the reactant fragment; a symmetry-equivalent placement "
                    "of the reacting atoms may have been missed.")
                self.ostream.flush()
                break

        atom_label = {atom.index: self._atom_label(atom) for atom in atoms}

        def names(indices):
            return ", ".join(atom_label.get(i, str(i)) for i in sorted(indices))

        assert_msg_critical(
            len(placements) > 0,
            "ReactionSystemBuilder: no embedding of the PDB atoms into the "
            f"reactant fragment puts the 'reacting_atoms' ({names(required)}) "
            "on atoms of a forming or breaking bond.")

        if len(placements) == 1:
            return next(iter(placements.values()))

        # Which reacting fragment atoms can sit on more than one PDB atom, and
        # which entries does that involve?
        options = {}
        for placement in placements:
            for i, atom in placement:
                options.setdefault(i, set()).add(atom)
        ambiguous = {i: atoms for i, atoms in options.items() if len(atoms) > 1}
        involved = {entry_of_atom[a] for atoms in ambiguous.values() for a in atoms}
        unresolved = sorted(e for e in involved if reacting_spec.get(e) != 'closest')
        details = "; ".join(f"fragment atom {i} on {names(atoms)}"
                            for i, atoms in sorted(ambiguous.items()))
        assert_msg_critical(
            not unresolved,
            "ReactionSystemBuilder: the reacting atoms of "
            f"{', '.join(unresolved)} can be placed on symmetry-equivalent "
            f"PDB atoms ({details}). Say which atoms react with "
            "'reacting_atoms' in that pdb_active_res entry: a list of PDB "
            "atom names, or 'closest' for the placement with the shortest "
            "reacting distances.")

        positions = np.array(self.positions)

        def score(placement):
            where = dict(placement)
            return sum(
                float(np.linalg.norm(positions[where[i]] - positions[where[j]]))
                for i, j in pairs
                if i in where and j in where)

        best = None
        for placement in placements:
            if best is None or score(placement) < score(best) - 1e-6:
                best = placement
        self.ostream.print_info(
            f"Reacting atoms of {', '.join(sorted(involved))} placed by "
            f"'closest': {details}; taken: "
            f"{names(atom for i, atom in best if i in ambiguous)}.")
        self.ostream.flush()
        return placements[best]

    def _get_mapped_atom_ids_from_atoms(self, atoms):
        """Iterator over the mappings (reactant atom id -> topology atom index)
        that embed the given PDB atoms (whole residues, or the side chains of
        cut residues) into the reactant fragment."""
        # create a graph of the residue
        # if the bonds are not available, create them based on proximity from the positions

        # figure out a mapping from self.reactant.atoms to the atoms in the residue with networkx
        vlx_elements = self.reactant.molecule.get_element_ids()
        vlx_ids = list(self.reactant.atoms.keys())
        vlx_bonds = list(self.reactant.bonds.keys())
        residue_elements = [atom.element.atomic_number for atom in atoms]
        residue_ids = [atom.index for atom in atoms]

        # Depending on how the residue is stored in the PDB, the bonds might not be available.
        # In that case, the bonds are derived from the connectivity-matrix of a newly created molecule

        mol = Molecule()
        for id, element in zip(residue_ids, residue_elements):
            coord = self.positions[id]
            mol.add_atom(int(element), Point(coord), 'angstrom')
        mol.write_xyz_file('residue.xyz')
        connectivity_matrix = mol.get_connectivity_matrix()
        residue_bonds = []
        for connectivity_range in [1.3, 1.29, 1.28, 1.27, 1.26, 1.25]:
            connectivity_matrix = mol.get_connectivity_matrix(
                factor=connectivity_range)
            residue_bonds = set()
            residue_bonds_save = set()
            for i, id in enumerate(residue_ids):
                if np.all(connectivity_matrix[i] == 0):
                    # if int(residue_elements[i]) == 1:
                    # unconnected atom, connect to closest heavy atom
                    heavy_indices = [
                        j for j, elem in enumerate(residue_elements)
                        if int(elem) != 1
                    ]
                    if len(heavy_indices) == 0:
                        continue
                    distances = np.linalg.norm(
                        mol.get_coordinates_in_angstrom()[heavy_indices] -
                        mol.get_coordinates_in_angstrom()[i],
                        axis=1)

                    if i in heavy_indices:
                        distances[heavy_indices.index(i)] = 100

                    closest_heavy = heavy_indices[np.argmin(distances)]
                    connectivity_matrix[i, closest_heavy] = 1
                    connectivity_matrix[closest_heavy, i] = 1

                for j, jd in enumerate(residue_ids):
                    # if i >= j:
                    #     continue
                    if connectivity_matrix[i, j] == 1:
                        residue_bonds.add(tuple(sorted((id, jd))))
                        residue_bonds_save.add(tuple(sorted((i, j))))

            vlx_graph = nx.Graph()
            vlx_graph.add_nodes_from(vlx_ids)
            vlx_graph.add_edges_from(vlx_bonds)
            for i, elem in zip(vlx_ids, vlx_elements):
                vlx_graph.nodes[i]['elem'] = elem

            res_graph = nx.Graph()
            res_graph.add_nodes_from(residue_ids)
            res_graph.add_edges_from(residue_bonds)

            for i, elem in zip(residue_ids, residue_elements):
                res_graph.nodes[i]['elem'] = elem

            self.ostream.print_info(
                f"Created vlx graph with {len(vlx_ids)} nodes and {len(vlx_bonds)} edges"
            )
            self.ostream.print_info(
                f"Created residue graph with {len(residue_ids)} nodes and {len(residue_bonds)} edges"
            )
            self.ostream.flush()
            GM = GraphMatcher(vlx_graph, res_graph,
                              categorical_node_match('elem', ''))

            if GM.subgraph_is_isomorphic():
                return GM.subgraph_isomorphisms_iter()
            if connectivity_range > 1.25:

                self.ostream.print_info(
                    f"Could not find subgraph isomorphismfrom residue to reactant, reducing connectivity range to {connectivity_range-0.01:.2f} and trying again"
                )
                self.ostream.flush()

        mol.write_xyz_file('residue.xyz')
        np.savetxt('residue_bonds.txt', np.array(list(residue_bonds_save)))

        self.reactant.molecule.write_xyz_file('reactant.xyz')
        np.savetxt('reactant_bonds.txt', np.array(list(vlx_bonds)))
        raise ValueError(
            "The detected residue structure must be subgraph isomorphic to the reactant molecule, but it is not. "
            "You can inspect the automatically detected bonds and geometry with the following code: \n"
            "vlx.Molecule.read_xyz_file('reactant.xyz').show(bonds=np.loadtxt('reactant_bonds.txt'))\n"
            "vlx.Molecule.read_xyz_file('residue.xyz').show(bonds=np.loadtxt('residue_bonds.txt'))"
        )

    def _resolve_residue_cut(self, residue, cut):
        """Split a standard amino acid at its cut bond.

        The cut is a pair of atom names, e.g. ('CB', 'CG'), or a shorthand:
        'alpha' (CA-CB), 'beta' (CB-gamma) or 'gamma' (gamma-delta), where the
        gamma (delta) atom is the only heavy neighbor of CB (gamma) other than
        CA (CB). The reacting fragment takes the side of the bond that does not
        hold CA. Its H cap stands in for the host, the cut atom on the CA side.

        :param residue: the openmm Residue (with topology bonds).
        :param cut: the 'cut' entry of a pdb_active_res dict.

        :return: a dict with the residue, its label, the cut atom names, the
            host and evb_cut atoms, the evb_atoms and the rest_atoms (residue
            atoms outside the fragment, without the host), in residue order.
        """

        label = f"{residue.name}{residue.id} (chain {residue.chain.id})"
        atoms = list(residue.atoms())
        by_name = {atom.name: atom for atom in atoms}
        by_index = {atom.index: atom for atom in atoms}
        adjacency = {atom.index: set() for atom in atoms}
        for bond in residue.chain.topology.bonds():
            a, b = bond[0].index, bond[1].index
            if a in adjacency and b in adjacency:
                adjacency[a].add(b)
                adjacency[b].add(a)

        assert_msg_critical(
            'CA' in by_name,
            f"ReactionSystemBuilder: residue {label} has no CA atom; a cut is "
            "only supported for amino acids.")

        def is_heavy(atom):
            return (atom.element is not None and
                    atom.element.atomic_number != 1)

        def next_heavy(atom, previous, position):
            candidates = [
                by_index[i]
                for i in sorted(adjacency[atom.index])
                if is_heavy(by_index[i]) and by_index[i].name != previous
            ]
            assert_msg_critical(
                len(candidates) == 1,
                f"ReactionSystemBuilder: cut '{position}' is not defined for "
                f"residue {label}: {atom.name} has {len(candidates)} heavy "
                f"neighbors other than {previous}. Give the cut bond "
                "explicitly, for example 'cut': ('CB', 'CG').")
            return candidates[0]

        if isinstance(cut, str):
            position = cut.lower()
            assert_msg_critical(
                position in ('alpha', 'beta', 'gamma'),
                f"ReactionSystemBuilder: unknown cut '{cut}' for residue "
                f"{label}; use 'alpha', 'beta', 'gamma' or a pair of atom "
                "names.")
            assert_msg_critical(
                'CB' in by_name,
                f"ReactionSystemBuilder: residue {label} has no CB atom, so "
                f"it has no '{position}' cut.")
            if position == 'alpha':
                names = ('CA', 'CB')
            else:
                gamma = next_heavy(by_name['CB'], 'CA', position)
                if position == 'beta':
                    names = ('CB', gamma.name)
                else:
                    names = (gamma.name, next_heavy(gamma, 'CB',
                                                    position).name)
        else:
            assert_msg_critical(
                isinstance(cut, (list, tuple)) and len(cut) == 2 and
                all(isinstance(name, str) for name in cut),
                f"ReactionSystemBuilder: the cut of residue {label} must be "
                "'alpha', 'beta', 'gamma' or a pair of atom names, got "
                f"{cut!r}.")
            names = tuple(cut)
            for name in names:
                assert_msg_critical(
                    name in by_name,
                    f"ReactionSystemBuilder: residue {label} has no atom "
                    f"named {name} (cut {names}).")
            assert_msg_critical(
                by_name[names[1]].index in adjacency[by_name[names[0]].index],
                f"ReactionSystemBuilder: {names[0]} and {names[1]} of "
                f"residue {label} are not bonded, so they cannot be cut.")

        first, second = by_name[names[0]], by_name[names[1]]
        cut_pair = {first.index, second.index}

        def component(start):
            # Atoms reachable from start without crossing the cut bond.
            seen = {start}
            stack = [start]
            while stack:
                i = stack.pop()
                for j in adjacency[i]:
                    if j in seen or {i, j} == cut_pair:
                        continue
                    seen.add(j)
                    stack.append(j)
            return seen

        side_first = component(first.index)
        assert_msg_critical(
            second.index not in side_first,
            f"ReactionSystemBuilder: the bond {names[0]}-{names[1]} of "
            f"residue {label} is in a ring; cutting it does not split the "
            "residue.")
        side_second = component(second.index)
        ca_index = by_name['CA'].index
        assert_msg_critical(
            ca_index in side_first or ca_index in side_second,
            f"ReactionSystemBuilder: CA of residue {label} is on neither side "
            f"of the cut {names}; check the residue's bonds.")
        if ca_index in side_first:
            host, evb_cut, evb_side = first, second, side_second
        else:
            host, evb_cut, evb_side = second, first, side_first

        evb_atoms = [atom for atom in atoms if atom.index in evb_side]
        rest_atoms = [
            atom for atom in atoms
            if atom.index not in evb_side and atom.index != host.index
        ]

        for atom in (host, evb_cut):
            if atom.element != mmapp.element.carbon:
                self.ostream.print_warning(
                    f"Residue cut {label}: cut atom {atom.name} is not a "
                    "carbon; the H cap replaces a polar bond.")

        self.ostream.print_info(
            f"Residue cut {label}: bond {host.name}-{evb_cut.name}, reacting "
            f"side {' '.join(atom.name for atom in evb_atoms)}")
        self.ostream.flush()

        return {
            'residue': residue,
            'label': label,
            'cut': (host.name, evb_cut.name),
            'host': host,
            'evb_cut': evb_cut,
            'evb_atoms': evb_atoms,
            'rest_atoms': rest_atoms,
            'cap': None,
            'shift': 0.0,
        }

    def _resolve_cut_caps(self, mapping):
        """Find the H cap of each cut: the one unmapped fragment atom bonded
        to the fragment atom at the cut. The cap is never a particle; its
        charge is carried by the host (see _set_cut_host_charges)."""

        real_to_vlx = {real: vlx for vlx, real in mapping.items()}
        labels = self.reactant.molecule.get_labels()
        states = self.states if self.states else [self.reactant, self.product]

        for cut in self._cuts:
            label = cut['label']
            host_name, cut_name = cut['cut']
            evb_cut = real_to_vlx.get(cut['evb_cut'].index)
            assert_msg_critical(
                evb_cut is not None,
                f"ReactionSystemBuilder: residue cut {label}: {cut_name} is "
                "not mapped onto the reactant fragment.")

            neighbors = set()
            for i, j in self.reactant.bonds:
                if i == evb_cut:
                    neighbors.add(j)
                elif j == evb_cut:
                    neighbors.add(i)
            caps = [
                n for n in sorted(neighbors)
                if self.reactant.atoms[n].get('pdb') == 'unmapped'
            ]
            assert_msg_critical(
                len(caps) == 1 and labels[caps[0]] == 'H',
                f"ReactionSystemBuilder: residue cut {label}: the reacting "
                f"fragment needs exactly one H cap on {cut_name} in place of "
                f"{host_name}; found unmapped neighbor(s) "
                f"{[(n, labels[n]) for n in caps]}.")
            cap = caps[0]
            assert_msg_critical(
                cap not in self._cut_caps,
                f"ReactionSystemBuilder: residue cut {label}: fragment atom "
                f"{cap} is already the cap of another cut.")

            pair = (min(cap, evb_cut), max(cap, evb_cut))
            for index, state in enumerate(states):
                n_bonds = sum(1 for bond in state.bonds if cap in bond)
                assert_msg_critical(
                    n_bonds == 1 and pair in state.bonds,
                    f"ReactionSystemBuilder: residue cut {label}: the H cap "
                    f"(fragment atom {cap}) must be bonded to {cut_name} "
                    f"only, in every state; state {index + 1} differs.")

            cut['cap'] = cap
            self._cut_caps[cap] = cut['host']
            cap_charges = ", ".join(
                f"{state.atoms[cap]['charge']:.4f}" for state in states)
            self.ostream.print_info(
                f"Residue cut {label}: H cap (fragment atom {cap}) stands for "
                f"{host_name}, which carries its charge ({cap_charges} by "
                "state).")
        self.ostream.flush()

    def _shift_cut_rest_charges(self, system):
        """Shift the AMBER charges of the rest of each cut residue (outside
        the fragment, host excluded) uniformly, so that they sum to the
        nearest integer. The fragment atoms carry their fragment charges and
        the host the cap's, so the active site keeps the charges it has in
        any other environment, and the protein stays integer."""

        nb_force = next(f for f in system.getForces()
                        if isinstance(f, mm.NonbondedForce))
        for cut in self._cuts:
            rest = cut['rest_atoms']
            if not rest:
                cut['shift'] = 0.0
                continue
            charges = [
                nb_force.getParticleParameters(atom.index)[0].value_in_unit(
                    mmunit.elementary_charge) for atom in rest
            ]
            total = sum(charges)
            target = round(total)
            assert_msg_critical(
                abs(total - target) < 0.3,
                f"ReactionSystemBuilder: residue cut {cut['label']}: the "
                f"rest of the residue carries {total:.4f} e, too far from an "
                "integer to shift.")
            shift = (target - total) / len(rest)
            for atom, charge in zip(rest, charges):
                _, sigma, epsilon = nb_force.getParticleParameters(atom.index)
                nb_force.setParticleParameters(atom.index, charge + shift,
                                               sigma, epsilon)
            cut['shift'] = shift
            self.ostream.print_info(
                f"Residue cut {cut['label']}: rest of the residue "
                f"({len(rest)} atoms, AMBER charge {total:.4f}) shifted by "
                f"{shift:+.4f} each to {target:d}.")
        self.ostream.flush()

    def _warn_cut_reacting_atoms(self, reaction_atoms):
        """Warn when a reacting atom lies within 2 bonds of a cut's host. The
        bonded terms and 1-4 pairs that span the cut come from AMBER and do not
        follow the reaction, so the ones such an atom would need are
        missing."""

        reacting = {i for pair in (self.reactive_bonds or ()) for i in pair}
        if not reacting:
            return
        states = self.states if self.states else [self.reactant, self.product]

        for cut in self._cuts:
            cap = cut['cap']
            near = set()
            for state in states:
                adjacency = {}
                for i, j in state.bonds:
                    adjacency.setdefault(i, set()).add(j)
                    adjacency.setdefault(j, set()).add(i)
                shell = {cap}
                within = set()
                for _ in range(2):
                    shell = {
                        n for a in shell for n in adjacency.get(a, ())
                    } - within - {cap}
                    within |= shell
                near |= within & reacting
            if near:
                names = ", ".join(
                    self._atom_label(reaction_atoms[i]) if i in
                    reaction_atoms else f"fragment atom {i}"
                    for i in sorted(near))
                self.ostream.print_warning(
                    f"Residue cut {cut['label']}: reacting atom(s) {names} "
                    f"lie within 2 bonds of the host {cut['cut'][0]}. Terms "
                    "spanning the cut are kept from AMBER and do not follow "
                    "the reaction, so those these atoms would need across "
                    "the cut are missing where their bonding changes.")
        self.ostream.flush()

    def _collect_pdb_14_exceptions(self, system, topology, reaction_atoms):
        """Index the NonbondedForce exceptions of the 1-4 pairs (by the PDB
        topology) that involve an atom whose charge the builder sets (the
        fragment atoms, cut hosts and shifted cut residues), except pairs
        inside the fragment, which are handled by the reaction forces.
        createSystem baked the AMBER charges into them; they are reset from
        the current charges by _fix_pdb_14_exceptions."""

        nb_force = next(f for f in system.getForces()
                        if isinstance(f, mm.NonbondedForce))
        fragment = {atom.index for atom in reaction_atoms.values()}
        changed = set(fragment)
        for cut in self._cuts:
            changed.add(cut['host'].index)
            changed.update(atom.index for atom in cut['rest_atoms'])

        adjacency = {}
        for bond in topology.bonds():
            a, b = bond[0].index, bond[1].index
            adjacency.setdefault(a, set()).add(b)
            adjacency.setdefault(b, set()).add(a)

        distance_cache = {}

        def distances_from(start):
            # Bond distances up to 3 from start.
            if start not in distance_cache:
                dist = {start: 0}
                shell = [start]
                for depth in (1, 2, 3):
                    shell = [
                        n for a in shell for n in adjacency.get(a, ())
                        if n not in dist
                    ]
                    for n in shell:
                        dist.setdefault(n, depth)
                distance_cache[start] = dist
            return distance_cache[start]

        self._pdb_14_exceptions = []
        self._pdb_14_pairs = set()
        for index in range(nb_force.getNumExceptions()):
            p1, p2, _, _, _ = nb_force.getExceptionParameters(index)
            if p1 not in changed and p2 not in changed:
                continue
            if p1 in fragment and p2 in fragment:
                continue
            if distances_from(p1).get(p2) != 3:
                continue
            self._pdb_14_exceptions.append((index, p1, p2))
            self._pdb_14_pairs.add((min(p1, p2), max(p1, p2)))

        if self._pdb_14_exceptions:
            self.ostream.print_info(
                f"{len(self._pdb_14_exceptions)} 1-4 exceptions between the "
                "reacting fragment (or cut residues) and the protein are set "
                "from the current charges (Coulomb x "
                f"{self._pdb_coul14:.4f}, LJ x {self._pdb_lj14:.4f}).")
            self.ostream.flush()

    def _fix_pdb_14_exceptions(self, nb_force):
        """Reset the 1-4 exceptions indexed by _collect_pdb_14_exceptions from
        the current particle parameters of the shared NonbondedForce."""

        for index, p1, p2 in self._pdb_14_exceptions:
            q1, s1, e1 = nb_force.getParticleParameters(p1)
            q2, s2, e2 = nb_force.getParticleParameters(p2)
            q1 = q1.value_in_unit(mmunit.elementary_charge)
            q2 = q2.value_in_unit(mmunit.elementary_charge)
            s1 = s1.value_in_unit(mmunit.nanometer)
            s2 = s2.value_in_unit(mmunit.nanometer)
            e1 = e1.value_in_unit(mmunit.kilojoule_per_mole)
            e2 = e2.value_in_unit(mmunit.kilojoule_per_mole)
            nb_force.setExceptionParameters(index, p1, p2,
                                            self._pdb_coul14 * q1 * q2,
                                            0.5 * (s1 + s2),
                                            self._pdb_lj14 * math.sqrt(e1 * e2))

    def _set_cut_host_charges(self, nb_force, gb_force, charge_of_cap):
        """Give each cut host the charge of its H cap, charge_of_cap(cap),
        in the NonbondedForce and the GB force. Returns the charge added."""

        total = 0.0
        for cap, host in self._cut_caps.items():
            charge = charge_of_cap(cap)
            total += charge
            _, sigma, epsilon = nb_force.getParticleParameters(host.index)
            nb_force.setParticleParameters(host.index, charge, sigma, epsilon)
            if gb_force is not None:
                gb_params = list(gb_force.getParticleParameters(host.index))
                gb_params[0] = charge
                gb_force.setParticleParameters(host.index, gb_params)
        return total

    def _match_boundary_atoms(self, residues, mapping, system, res_atoms,
                              reaction_atoms):
        """Resolve the reactant fragment's capping atoms onto the real
        neighboring PDB atoms.

        The capping atoms (tagged 'unmapped') of the reactant fragment stand in
        for the real neighboring residues. They are matched onto the actual
        neighboring PDB atoms via an anchored, heavy-atom graph isomorphism that
        keeps the already-established within-residue mapping fixed. Matched atoms
        are recorded in self.boundary_atoms and tagged 'boundary' so the bonded
        terms bridging the reacting residue(s) and the surrounding structure can
        be reconstructed (see _classify_boundary_terms).

        Hydrogens are excluded from the match because a capping-group hydrogen
        environment (e.g. a methyl cap) does not structurally match the real
        neighbor it represents (e.g. a C-alpha), which would otherwise break the
        isomorphism. The backbone-junction terms only involve heavy atoms.
        """

        # Start from a clean slate for repeated build calls.
        self.boundary_atoms = {}
        self._boundary_bond_keys = []
        self._boundary_angle_keys = []
        self._boundary_torsion_keys = []
        self._boundary_improper_keys = []
        self._boundary_nb_exception_keys = []
        self._boundary_atom_nb_params = {}
        self._boundary_exception_index = {}
        self._boundary_summary = []
        self._boundary_crossings = []
        self._atom_boundary = {}

        def tag(i):
            return self.reactant.atoms[i].get('pdb')

        # Capping atoms directly bonded to a mapped ('sys') atom seed the boundary.
        boundary_seeds = set()
        for (i, j) in self.reactant.bonds:
            ti, tj = tag(i), tag(j)
            if ti == 'sys' and tj == 'unmapped':
                boundary_seeds.add(j)
            elif tj == 'sys' and ti == 'unmapped':
                boundary_seeds.add(i)

        if not boundary_seeds:
            self.ostream.print_info(
                "No capping atoms adjacent to the mapped residue(s) detected; "
                "skipping boundary bond reconstruction.")
            self.ostream.flush()
            return

        # Maximum bond distance at which an unmapped atom can still share a
        # bonded term with a mapped atom, derived from the arity of the
        # reactant's own bonded-term dictionaries (4-atom terms -> depth 3).
        term_arities = [
            len(k)
            for k in (list(self.reactant.bonds) + list(self.reactant.angles) +
                      list(self.reactant.dihedrals) +
                      list(self.reactant.impropers))
        ]
        max_term_depth = (max(term_arities) if term_arities else 2) - 1

        # Reactant adjacency (undirected).
        vlx_adj = {i: set() for i in self.reactant.atoms}
        for (i, j) in self.reactant.bonds:
            vlx_adj[i].add(j)
            vlx_adj[j].add(i)

        vlx_elements = self.reactant.molecule.get_element_ids()

        def is_heavy_elem(elem):
            return int(elem) != 1

        sys_ids = [i for i in self.reactant.atoms if tag(i) == 'sys']

        # Real topology adjacency and index -> Atom lookup.
        topology = residues[0].chain.topology
        real_atom = {atom.index: atom for atom in topology.atoms()}
        real_adj = {}
        for bond in topology.bonds():
            a, b = bond[0].index, bond[1].index
            real_adj.setdefault(a, set()).add(b)
            real_adj.setdefault(b, set()).add(a)

        res_indices = {atom.index for atom in res_atoms}
        mapped_real = {mapping[n] for n in sys_ids}

        # Anchored greedy alignment: starting from the mapped ('sys') atoms whose
        # real correspondents are known, walk outward through the fragment and
        # resolve each heavy capping atom onto a real neighbor atom of the
        # matching element. Genuine chain termini (no real neighbor, e.g. an acyl
        # tail) are simply left unresolved, and ambiguous choices are broken by
        # connectivity to already-resolved atoms. This tolerates fragments that
        # mix real junctions with true termini, unlike a full-fragment graph
        # isomorphism which would fail outright.
        from collections import deque
        resolved = {i: mapping[i] for i in sys_ids}
        used_real = set(resolved.values())
        depth_of = {i: 0 for i in sys_ids}
        queue = deque(sys_ids)
        while queue:
            a = queue.popleft()
            if depth_of[a] >= max_term_depth:
                continue
            ra = resolved[a]
            for b in vlx_adj[a]:
                if b in resolved or tag(b) != 'unmapped':
                    continue
                if not is_heavy_elem(vlx_elements[b]):
                    continue
                target_elem = int(vlx_elements[b])
                cand = [
                    rn for rn in real_adj.get(ra, ())
                    if rn not in used_real and rn not in res_indices
                    and real_atom[rn].element.atomic_number == target_elem
                ]
                if not cand:
                    continue
                if len(cand) > 1:
                    # Prefer the real atom whose neighbors best reproduce the
                    # already-resolved fragment neighbors of b.
                    def score(rn):
                        return sum(1 for bn in vlx_adj[b] if bn in resolved
                                   and resolved[bn] in real_adj.get(rn, ()))

                    cand.sort(key=score, reverse=True)
                rn = cand[0]
                resolved[b] = rn
                used_real.add(rn)
                depth_of[b] = depth_of[a] + 1
                queue.append(b)

        for vlx_id, real_idx in resolved.items():
            if tag(vlx_id) == 'unmapped':
                self.boundary_atoms[vlx_id] = real_atom[real_idx]
                self.reactant.atoms[vlx_id]['pdb'] = 'boundary'

        if self.boundary_atoms:
            self.ostream.print_info(
                f"Resolved {len(self.boundary_atoms)} capping atom(s) onto the "
                "surrounding PDB structure for boundary reconstruction.")
            self.ostream.flush()

        self._classify_boundary_terms(system, reaction_atoms)

    @staticmethod
    def _force_constant_value(k):
        """Return the plain magnitude of a possibly unit-tagged force constant."""
        try:
            return k.value_in_unit(k.unit)
        except AttributeError:
            return k

    def _classify_boundary_terms(self, system, reaction_atoms):
        """Decide which boundary bonded terms need reconstructing.

        A term that bridges the reacting fragment and the surrounding structure
        (one endpoint mapped, the other resolved onto a real neighbor via
        self.boundary_atoms) is reconstructed from the reactant/product fragment
        only if the retained AMBER 'PDB' forces do not already parametrise it.
        Also collects the 1-4 nonbonded exceptions across the junction whose
        baked-in values are wrong (they were computed from the placeholder
        residue's null nonbonded parameters).
        """

        if not self.boundary_atoms:
            return

        states = self.states if self.states else [self.reactant, self.product]

        merged = {**reaction_atoms, **self.boundary_atoms}

        # Identify each individual junction (a covalent bond crossing from the
        # reacting fragment into a resolved boundary atom) and map every
        # boundary atom to the junction it descends from. This lets the summary
        # group terms per boundary instead of per residue - a single term (e.g.
        # a torsion) can span three different residues, so the residue of a term
        # is ambiguous, whereas the junction it crosses is not.
        from collections import deque
        adj = {}
        for i, j in self.reactant.bonds:
            adj.setdefault(i, []).append(j)
            adj.setdefault(j, []).append(i)
        self._boundary_crossings = []  # list of (reacting_id, boundary_seed_id)
        self._atom_boundary = {}  # boundary vlx id -> crossing index
        for i, j in self.reactant.bonds:
            ti = self.reactant.atoms[i].get('pdb')
            tj = self.reactant.atoms[j].get('pdb')
            if (ti == 'boundary') == (tj == 'boundary'):
                continue  # not a crossing bond (both or neither are boundary)
            reacting, seed = (j, i) if ti == 'boundary' else (i, j)
            # The reacting side must be a mapped 'sys' atom (present in merged);
            # an 'unmapped'/new neighbour is not a real protein junction.
            if self.reactant.atoms[reacting].get('pdb') != 'sys':
                continue
            cidx = len(self._boundary_crossings)
            self._boundary_crossings.append((reacting, seed))
            dq = deque([seed])
            while dq:
                a = dq.popleft()
                if a in self._atom_boundary:
                    continue
                self._atom_boundary[a] = cidx
                for nb in adj.get(a, ()):
                    if (self.reactant.atoms[nb].get('pdb') == 'boundary'
                            and nb not in self._atom_boundary):
                        dq.append(nb)

        forces = system.getForces()

        # Lookups of terms already parametrised by the retained PDB forces.
        bond_force = next(
            (f for f in forces if f.getName() == 'PDB Bond Force'), None)
        angle_force = next(
            (f for f in forces if f.getName() == 'PDB Angle Force'), None)
        torsion_force = next(
            (f for f in forces if f.getName() == 'PDB Torsion Force'), None)
        nb_force = next((f for f in forces if isinstance(f, mm.NonbondedForce)),
                        None)

        pdb_bonds = set()
        if bond_force is not None:
            for i in range(bond_force.getNumBonds()):
                p1, p2, r, k = bond_force.getBondParameters(i)
                if self._force_constant_value(k) > 0:
                    pdb_bonds.add(tuple(sorted((p1, p2))))
        pdb_angles = set()
        if angle_force is not None:
            for i in range(angle_force.getNumAngles()):
                p1, p2, p3, t, k = angle_force.getAngleParameters(i)
                if self._force_constant_value(k) > 0:
                    pdb_angles.add((p1, p2, p3))
                    pdb_angles.add((p3, p2, p1))
        pdb_torsions = set()
        if torsion_force is not None:
            for i in range(torsion_force.getNumTorsions()):
                p1, p2, p3, p4, per, phase, k = \
                    torsion_force.getTorsionParameters(i)
                if self._force_constant_value(k) > 0:
                    pdb_torsions.add((p1, p2, p3, p4))
                    pdb_torsions.add((p4, p3, p2, p1))

        def classify(term_attribute, pdb_lookup, key_list, term_type):
            # A boundary term is only reconstructed if every state of the path
            # parametrises it. For two states that is the reactant and the
            # product; for a longer path every intermediate has to agree as
            # well, since one and the same boundary force is interpolated
            # through all of them.
            all_terms = [getattr(state, term_attribute) for state in states]
            union = set()
            for terms in all_terms:
                union |= set(terms)
            for key in union:
                # Fully within the reacting fragment -> handled by the regular
                # reaction forces already.
                if self._key_to_id(key, reaction_atoms) is not None:
                    continue
                atom_ids = self._key_to_id(key, merged)
                if atom_ids is None:
                    continue  # not resolvable even with the boundary atoms

                missing = [
                    index + 1 for index, terms in enumerate(all_terms)
                    if key not in terms
                ]
                if missing:
                    where = ("one side of the reaction" if len(states) == 2 else
                             f"state(s) {missing}")
                    self.ostream.print_warning(
                        f"Boundary {term_type} {key} is missing in {where}; "
                        "skipping its reconstruction. "
                        "Breaking and forming bonds should be completely contained within the reacting fragment."
                    )
                    continue
                if term_type == 'bond':
                    covered = tuple(sorted(atom_ids)) in pdb_lookup
                else:
                    covered = tuple(atom_ids) in pdb_lookup
                source = 'amber14' if covered else 'reactant_product'
                if not covered:
                    key_list.append(key)
                self._boundary_summary.append(
                    self._boundary_summary_entry(term_type, key, merged,
                                                 source))

        classify('bonds', pdb_bonds, self._boundary_bond_keys, 'bond')
        classify('angles', pdb_angles, self._boundary_angle_keys, 'angle')
        classify('dihedrals', pdb_torsions, self._boundary_torsion_keys,
                 'torsion')
        classify('impropers', pdb_torsions, self._boundary_improper_keys,
                 'improper')

        # Cache the real (AMBER) nonbonded parameters of each boundary atom and
        # index the existing nonbonded exceptions, both needed to correct the
        # 1-4 exceptions across the junction per lambda.
        if nb_force is not None:
            for vlx_id, atom in self.boundary_atoms.items():
                params = nb_force.getParticleParameters(atom.index)
                self._boundary_atom_nb_params[vlx_id] = (
                    params[0].value_in_unit(mmunit.elementary_charge),
                    params[1].value_in_unit(mmunit.nanometer),
                    params[2].value_in_unit(mmunit.kilojoule_per_mole),
                )
            for i in range(nb_force.getNumExceptions()):
                p1, p2, q, s, e = nb_force.getExceptionParameters(i)
                self._boundary_exception_index[tuple(sorted((p1, p2)))] = i

        # Collect the 1-4 pairs that cross the junction (exactly one endpoint is
        # a 'boundary' atom, the other a real system atom). 1-2/1-3 exclusions
        # are already correct (topology-driven) and both-boundary pairs keep
        # their correct AMBER values.
        rea_exc = self._create_exceptions_from_bonds(self.reactant.atoms,
                                                     self.reactant.bonds)
        for (i, j), entry in rea_exc.items():
            if entry['qq'] == 0.0 and entry['epsilon'] == 0.0:
                continue
            ti = self.reactant.atoms[i].get('pdb')
            tj = self.reactant.atoms[j].get('pdb')
            if 'boundary' not in (ti, tj) or {ti, tj} == {'boundary'}:
                continue
            if ti == 'boundary':
                bnd_id, other_id, other_tag = i, j, tj
            else:
                bnd_id, other_id, other_tag = j, i, ti
            if other_tag not in ('sys', None):
                continue
            self._boundary_nb_exception_keys.append((other_id, bnd_id))

    def _boundary_term_params_str(self, term_type, key):
        """Human-readable per-state parameter string for a boundary term, used
        in both the console summary and the detailed log.

        Two states keep the reactant / product labels; a longer reaction path
        gets one clause per state.
        """

        states = self.states if self.states else [self.reactant, self.product]
        if len(states) == 2:
            labels = ['reactant', 'product']
        else:
            labels = [f"state{index + 1}" for index in range(len(states))]

        attribute = {
            'bond': 'bonds',
            'angle': 'angles',
            'torsion': 'dihedrals',
            'improper': 'impropers',
        }[term_type]

        if term_type in ('bond', 'angle'):
            unit = 'nm' if term_type == 'bond' else 'rad'

            def fmt(d):
                return (f"eq {d['equilibrium']:.4f} {unit}, "
                        f"k {d['force_constant']:.1f}")

            separator = ") "
        else:

            def fmt(d):
                return (f"per={d.get('periodicity')}, phase={d.get('phase')}, "
                        f"barrier={d.get('barrier')}")

            separator = ") "

        rendered = separator.join(
            f"{label}({fmt(getattr(state, attribute)[key])}"
            for label, state in zip(labels, states))
        return rendered + (") " if term_type in ('bond', 'angle') else ")")

    def _atom_label(self, atom):
        return f"{atom.residue.name}{atom.residue.id}:{atom.name}"

    def _term_boundary_index(self, key):
        """Return the junction (crossing index) a boundary term belongs to."""
        for vlx_id in key:
            if vlx_id in self._atom_boundary:
                return self._atom_boundary[vlx_id]
        return None

    def _crossing_label(self, cidx, merged):
        """Human-readable label for junction cidx, e.g. SER131:CA-GLY130:C."""
        reacting, seed = self._boundary_crossings[cidx]
        return (f"{self._atom_label(merged[reacting])}"
                f"-{self._atom_label(merged[seed])}")

    def _term_residue(self, key, merged):
        """The active (reacting) residue a boundary term belongs to. Terms are
        grouped by this so each term is counted once, under the reacting residue
        it bridges - a torsion spanning several boundaries of the same residue is
        not double counted, as it would be if grouped per junction."""
        for vlx_id in key:
            if self.reactant.atoms[vlx_id].get('pdb') == 'sys':
                r = merged[vlx_id].residue
                return f"{r.name}{r.id} (chain {r.chain.id})"
        # All-boundary term: fall back to the crossing's reacting (sys) atom.
        cidx = self._term_boundary_index(key)
        if cidx is not None:
            reacting, _ = self._boundary_crossings[cidx]
            r = merged[reacting].residue
            return f"{r.name}{r.id} (chain {r.chain.id})"
        return 'unassigned'

    def _boundary_summary_entry(self, term_type, key, merged, source):
        atom_labels = [self._atom_label(merged[vlx_id]) for vlx_id in key]
        cidx = self._term_boundary_index(key)
        return {
            'residue': self._term_residue(key, merged),
            'boundary': self._crossing_label(cidx, merged)
            if cidx is not None else 'unassigned',
            'term_type': term_type,
            'atoms': atom_labels,
            'source': source,
            'params': self._boundary_term_params_str(term_type, key),
        }

    def _create_boundary_bonded_forces(self, lam):
        """Reconstruct the bonded terms bridging the reacting fragment and the
        surrounding PDB structure that AMBER left unparametrised, interpolating
        reactant/product parameters exactly like the regular reaction forces."""

        bond_force = mm.HarmonicBondForce()
        bond_force.setName("Boundary reaction harmonic bond")
        angle_force = mm.HarmonicAngleForce()
        angle_force.setName("Boundary reaction angle")
        torsion_force = mm.PeriodicTorsionForce()
        torsion_force.setName("Boundary reaction proper fourier torsion")
        improper_force = mm.PeriodicTorsionForce()
        improper_force.setName("Boundary reaction improper fourier torsion")
        if not self.no_force_groups:
            bond_force.setForceGroup(EvbForceGroup.REA_BOUNDARY_BOND.value)
            angle_force.setForceGroup(EvbForceGroup.REA_BOUNDARY_ANGLE.value)
            torsion_force.setForceGroup(
                EvbForceGroup.REA_BOUNDARY_TORSION.value)
            improper_force.setForceGroup(EvbForceGroup.REA_BOUNDARY_IMP.value)

        if not self.reconstruct_boundary_bonds or not self.boundary_atoms:
            return bond_force, angle_force, torsion_force, improper_force

        merged = {**self.reaction_atoms, **self.boundary_atoms}

        for key in self._boundary_bond_keys:
            atom_ids = self._key_to_id(key, merged)
            if atom_ids is None:
                continue
            a = self.reactant.bonds[key]
            b = self.product.bonds[key]
            eq = a['equilibrium'] * (1 - lam) + b['equilibrium'] * lam
            fc = a['force_constant'] * (1 - lam) + b['force_constant'] * lam
            self._add_bond(bond_force, atom_ids, eq, fc)

        for key in self._boundary_angle_keys:
            atom_ids = self._key_to_id(key, merged)
            if atom_ids is None:
                continue
            a = self.reactant.angles[key]
            b = self.product.angles[key]
            eq = a['equilibrium'] * (1 - lam) + b['equilibrium'] * lam
            fc = a['force_constant'] * (1 - lam) + b['force_constant'] * lam
            self._add_angle(angle_force, atom_ids, eq, fc)

        for key in self._boundary_torsion_keys:
            atom_ids = self._key_to_id(key, merged)
            if atom_ids is None:
                continue
            dihedA = self.reactant.dihedrals[key]
            dihedB = self.product.dihedrals[key]
            if dihedA['barrier'] == 0 or dihedB['barrier'] == 0:
                reascale, proscale = self._get_lambda_scaling(
                    lam, self.torsion_lambda_switch)
            else:
                reascale = 1 - lam
                proscale = lam
            self._add_torsion(torsion_force, dihedA, atom_ids, reascale)
            self._add_torsion(torsion_force, dihedB, atom_ids, proscale)

        for key in self._boundary_improper_keys:
            atom_ids = self._improper_key_to_id(key, merged)
            if atom_ids is None:
                continue
            dihedA = self.reactant.impropers[key]
            dihedB = self.product.impropers[key]
            if dihedA['barrier'] == 0 or dihedB['barrier'] == 0:
                reascale, proscale = self._get_lambda_scaling(
                    lam, self.torsion_lambda_switch)
            else:
                reascale = 1 - lam
                proscale = lam
            self._add_torsion(improper_force,
                              dihedA,
                              atom_ids,
                              reascale)
            self._add_torsion(improper_force,
                              dihedB,
                              atom_ids,
                              proscale)

        return bond_force, angle_force, torsion_force, improper_force

    def _fix_boundary_nonbonded_exceptions(self, nb_force, lam):
        """Correct the 1-4 nonbonded exceptions across each junction, whose
        values were baked from the placeholder residue's null nonbonded
        parameters. Uses the current lambda-interpolated reacting-atom
        parameters and the cached real (AMBER) boundary-atom parameters."""

        if not self._boundary_nb_exception_keys:
            return

        for other_id, bnd_id in self._boundary_nb_exception_keys:
            idx_other = self.reaction_atoms[other_id].index
            idx_bnd = self.boundary_atoms[bnd_id].index
            # A pair that is 1-4 in the PDB topology is set by
            # _fix_pdb_14_exceptions; each pair gets exactly one rule.
            if (min(idx_other, idx_bnd),
                    max(idx_other, idx_bnd)) in self._pdb_14_pairs:
                continue

            q_o, s_o, e_o = nb_force.getParticleParameters(idx_other)
            charge_o = q_o.value_in_unit(mmunit.elementary_charge)
            sigma_o = s_o.value_in_unit(mmunit.nanometer)
            eps_o = e_o.value_in_unit(mmunit.kilojoule_per_mole)
            charge_b, sigma_b, eps_b = self._boundary_atom_nb_params[bnd_id]

            qq = self.coul14_scale * charge_o * charge_b
            sigma = 0.5 * (sigma_o + sigma_b)
            eps = self.lj14_scale * math.sqrt(eps_o * eps_b)

            key = tuple(sorted((idx_other, idx_bnd)))
            if key in self._boundary_exception_index:
                nb_force.setExceptionParameters(
                    self._boundary_exception_index[key], idx_other, idx_bnd, qq,
                    sigma, eps)
            else:
                new_idx = nb_force.addException(idx_other, idx_bnd, qq, sigma,
                                                eps)
                self._boundary_exception_index[key] = new_idx

    def _print_boundary_summary(self):

        if not self._boundary_summary:
            if self.reconstruct_boundary_bonds and self.pdb is not None:
                self.ostream.print_info(
                    "Boundary reconstruction: no boundary bonded terms required "
                    "reconstruction.")
                self.ostream.flush()
            return

        # Group per reacting (active) residue, so a term is counted once under
        # the residue it bridges rather than per junction (where a torsion
        # spanning two boundaries of the same residue would be double counted).
        by_res = {}
        for e in self._boundary_summary:
            by_res.setdefault(e['residue'], []).append(e)

        # Category label for the concise counts (impropers folded in only if
        # present, so the common case stays a clean bonds/angles/dihedrals list).
        cat_of = {
            'bond': 'bonds',
            'angle': 'angles',
            'torsion': 'dihedrals',
            'improper': 'impropers',
        }

        self.ostream.print_info(
            "Boundary parameterisation summary (bonded terms bridging each "
            "reacting residue and the surrounding PDB structure):")
        for res in sorted(by_res):
            entries = by_res[res]
            self.ostream.print_info(f"  Residue {res}:")
            # counts[category] = [n_amber14, n_reconstructed]
            counts = {}
            for e in entries:
                c = counts.setdefault(cat_of[e['term_type']], [0, 0])
                c[1 if e['source'] == 'reactant_product' else 0] += 1
            for cat in ('bonds', 'angles', 'dihedrals', 'impropers'):
                if cat not in counts:
                    continue
                kept, recon = counts[cat]
                self.ostream.print_info(f"    {cat:<10}{kept} kept (AMBER14), "
                                        f"{recon} reconstructed from fragment")
            # Only bond-stretch reconstructions are called out explicitly.
            for e in entries:
                if e['term_type'] == 'bond' and e[
                        'source'] == 'reactant_product':
                    self.ostream.print_info(
                        f"    -> reconstructed bond stretch "
                        f"{'-'.join(e['atoms'])}: {e['params']}")

        # Write the full per-term breakdown to a file in the output folder.
        self._write_boundary_log(by_res)
        self.ostream.flush()

    def _write_boundary_log(self, by_res):
        import os
        folder = self.data_folder if self.data_folder else "."
        path = os.path.join(folder, "boundary_parameterisation.txt")
        try:
            lines = [
                "Boundary parameterisation - full per-term breakdown",
                "=" * 60,
                "Bonded terms bridging each reacting residue and the "
                "surrounding PDB structure.",
                "'AMBER14' terms kept the force-field parameters; "
                "'fragment' terms were",
                "reconstructed from the reactant/product molecules. The "
                "'junction' column shows",
                "which boundary bond the term crosses.",
                "",
            ]
            for res in sorted(by_res):
                lines.append(f"Residue {res}")
                lines.append("-" * 60)
                for term_type in ('bond', 'angle', 'torsion', 'improper'):
                    for e in by_res[res]:
                        if e['term_type'] != term_type:
                            continue
                        src = ('AMBER14'
                               if e['source'] == 'amber14' else 'fragment')
                        line = (f"  {e['term_type']:<9} "
                                f"{'-'.join(e['atoms']):<40} {src:<9} ")
                        if e['source'] == 'reactant_product':
                            line += f"  [{e['params']}]"
                        lines.append(line)
                lines.append("")
            with open(path, "w") as f:
                f.write("\n".join(lines))
            self.ostream.print_info(
                f"  Full boundary parameterisation written to {path}")
        except OSError as exc:
            self.ostream.print_warning(
                f"Could not write boundary parameterisation log to {path}: "
                f"{exc}")

    def _delete_pdb_forces(self, system, del_indices):
        # set the right force groups, give descriptive names to the pdb forces, and delete all contributions that solely have the given indices
        pdb_forces = system.getForces()
        bond_force = [
            force for force in pdb_forces
            if isinstance(force, mm.HarmonicBondForce)
        ][0]
        angle_force = [
            force for force in pdb_forces
            if isinstance(force, mm.HarmonicAngleForce)
        ][0]
        torsion_force = [
            force for force in pdb_forces
            if isinstance(force, mm.PeriodicTorsionForce)
        ][0]
        bond_force.setForceGroup(EvbForceGroup.PDB.value)
        angle_force.setForceGroup(EvbForceGroup.PDB.value)
        torsion_force.setForceGroup(EvbForceGroup.PDB.value)
        bond_force.setName("PDB Bond Force")
        angle_force.setName("PDB Angle Force")
        torsion_force.setName("PDB Torsion Force")

        for i in range(bond_force.getNumBonds()):
            params = bond_force.getBondParameters(i)
            if params[0] in del_indices and params[1] in del_indices:
                bond_force.setBondParameters(i, params[0], params[1], 1, 0)

        for i in range(angle_force.getNumAngles()):
            params = angle_force.getAngleParameters(i)
            if params[0] in del_indices and params[1] in del_indices and params[
                    2] in del_indices:
                angle_force.setAngleParameters(i, params[0], params[1],
                                               params[2], 1, 0)

        for i in range(torsion_force.getNumTorsions()):
            params = torsion_force.getTorsionParameters(i)
            if params[0] in del_indices and params[1] in del_indices and params[
                    2] in del_indices and params[3] in del_indices:
                torsion_force.setTorsionParameters(i, params[0], params[1],
                                                   params[2], params[3], 1, 0,
                                                   0)
        return system

    def _configure_pbc(self, system, topology, nb_force, box=None):
        if box is None:
            box = [-1., -1., -1.]
        # One box has to hold every state of the path, so the extent is taken
        # over all of them - a later state may well be more extended than the
        # first, for instance once a fragment has left.
        extents = [self.positions]
        if self.states is not None and len(self.states) > 2:
            extents = [
                state.molecule.get_coordinates_in_angstrom()
                for state in self.states
            ]
            # The solute geometries are compared among themselves; once solvent
            # has been added self.positions covers the whole box and dominates.
            extents.append(self.positions)
        minim = [
            2 * self.padding +
            0.1 * max(max(p[:, i]) - min(p[:, i]) for p in extents)
            for i in range(3)
        ]

        dims = ['x', 'y', 'z']

        for i in range(3):
            if box[i] == -1:
                box[i] = max(minim)
            else:
                self.ostream.print_info(
                    f"Box size calculation for {dims[i]}-component is being overridden by graphene or CNT with value of {box[i]}"
                )
                # if box[i]<minim[i]:
                #     self.ostream.print_warning(f"Provided {dims[i]}-component of box size {box[i]} is smaller then {minim[i]}. Consider increasing the box size (or the size of the graphene or CNT)")
        self.ostream.print_info(
            f"Size of the system: {minim[0]:.3f} x {minim[1]:.3f} x {minim[2]:.3f}, padding: {self.padding:.3f} nm."
        )
        self.ostream.print_info(
            f"Building system in box with dimensions {box[0]:.3f} x {box[1]:.3f} x {box[2]:.3f} nm"
        )
        vector_box: list[mm.Vec3] = [
            mm.Vec3(box[0], 0, 0),
            mm.Vec3(0, box[1], 0),
            mm.Vec3(0, 0, box[2])
        ]
        list_box = [[box[0], 0, 0], [0, box[1], 0], [0, 0, box[2]]]
        system.setDefaultPeriodicBoxVectors(*vector_box)
        topology.setPeriodicBoxVectors(list_box)

        nb_force.setCutoffDistance(self.nb_cutoff)
        self.ostream.print_info(
            f"Setting nonbonded cutoff to {self.nb_cutoff:.3f} nm")
        if self.nb_switching_function:
            nb_force.setUseSwitchingFunction(True)
            nb_force.setSwitchingDistance(0.9 * self.nb_cutoff)
        else:
            nb_force.setUseSwitchingFunction(False)
            nb_force.setSwitchingDistance(-1)
        box[0] *= 10
        box[1] *= 10
        box[2] *= 10
        self.ostream.flush()
        return box

    def _equilibrate_carbon(self, system, nb_force, topology,
                            initial_positions):
        initial_positions = np.array(initial_positions)
        # a graphene sheet is at z =0
        # a CNT lies along the X-axis
        # before anything, center the molecule in the x and y direction
        # rotate the molecule with the next face down
        # move the molecule as close/far away as necessary
        # check minimal z after rotation

        I = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        Rx = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
        Ry = np.array([[0, 0, 1], [0, 1, 0], [-1, 0, 0]])
        Rz = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        # Generate 6 rotations so that every 'face' of the molecule once faces down to the graphene sheet
        rotations = [[I], [Rx], [Rx, Rx], [Rx, Rx, Rx], [Ry], [Ry, Ry, Ry]]
        # In case of a CNT, you'd technically get 12 unique orientations, all of the above ones, and with Rz applied to them

        # Shift the reactant to the center
        rea_indices = [atom.index for atom in self.reaction_atoms.values()]
        rea_positions = np.array([initial_positions[i] for i in rea_indices])
        avg_x = np.mean(rea_positions[:, 0])
        avg_y = np.mean(rea_positions[:, 1])
        avg_z = np.mean(rea_positions[:, 2])
        center = np.array([avg_x, avg_y, avg_z])
        self.ostream.print_info(f"Shifting reactant with {center}")
        for i in rea_indices:
            initial_positions[i] -= center

        systems = self._interpolate_system(
            system,
            [0, 1],
            nb_force,
            E_field_force=None,
        )
        rea_system = systems[0]

        if self.CNT:
            carbon_ext_force = mm.CustomExternalForce("carbon_k*abs(z+y)")
        else:
            carbon_ext_force = mm.CustomExternalForce("carbon_k*abs(z)")
        carbon_ext_force.setName("Carbon external equilibration force")
        carbon_ext_force.addGlobalParameter("carbon_k", self.carbon_k)

        reaction_particles_indices = [
            atom.index for atom in self.reaction_atoms.values()
        ]
        for i in reaction_particles_indices:
            carbon_ext_force.addParticle(i)

        # with open("added_carbon", mode="w", encoding="utf-8") as output:
        #     output.write(mm.XmlSerializer.serialize(system))
        all_conformers = {
            'energies': [],
            'geometries': [],
            'molecules': [],
        }
        for i in range(6):
            positions = copy.copy(initial_positions)

            pdb_name = f'added_carbon.pdb'
            self.ostream.print_info(f"Rotating around {rotations[i]}")
            minz = 100
            for j in rea_indices:
                new_point = []
                for rot in rotations[i]:
                    old_point = positions[j]
                    new_point = rot @ old_point

                    positions[j] = new_point
                if new_point[2] < minz:
                    minz = new_point[2]

            if self.CNT:
                shift = np.array([0, 0, minz - self.CNT_radius_nm * 10 - 5])
            else:
                shift = np.array([0, 0, minz - 5])
            self.ostream.print_info(
                f"Shifting reactant with {shift} for rotation {i}")
            self.ostream.flush()
            for j in rea_indices:
                positions[j] -= shift

            pdb = mmapp.PDBFile.writeFile(
                topology,
                positions * mmunit.angstrom,
                pdb_name,
            )
            opm_dyn = OpenMMDynamics(ostream=self.ostream)
            opm_dyn.pdb = mmapp.PDBFile(pdb_name)
            opm_dyn.system = rea_system

            conformers_dict = opm_dyn.conformational_sampling(
                ensemble='NVT',
                # temperature=00,
                # snapshots=10
                # nsteps=self.mm_steps * snapshots,
            )
            all_conformers['energies'] += conformers_dict['energies']
            all_conformers['geometries'] += conformers_dict['geometries']
            all_conformers['molecules'] += conformers_dict['molecules']
            self.ostream.print_info(f"Saving pdbs")
            # for e,mol in zip(conformers_dict['energies'],conformers_dict['molecules']):
            #     mmapp.PDBFile.writeFile(
            #     topology,
            #     mol.get_coordinates_in_angstrom(),
            #     f"pdb/conf_{i}_{e}.pdb",
            # )
        if os.path.exists("added_carbon.pdb"):
            os.remove("added_carbon.pdb")
        min_conf_i = np.argmin(all_conformers['energies'])
        min_mol = all_conformers['molecules'][min_conf_i]
        positions = min_mol.get_coordinates_in_angstrom()
        return positions, min_mol

    def _add_reactant(self, system, topology, nb_force):
        reaction_chain = topology.addChain()
        reaction_residue = topology.addResidue(name="REA", chain=reaction_chain)
        if not self.no_reactant:
            # add atoms of the solute to the topology and the system
            elements = self.reactant.molecule.get_labels()

            for id, atom in self.reactant.atoms.items():
                # if the pdb field is sys, the atom is already in the system and added to the nbforce
                # 'boundary' atoms are capping atoms resolved onto real neighboring PDB
                # atoms; they too already exist in the system and must not be re-added.
                if atom.get('pdb') in ('sys', 'unmapped', 'boundary'):
                    continue
                mm_element = mmapp.Element.getBySymbol(elements[id])
                name = f"{elements[id]}{id}"
                mass = mm_element.mass
                system.addParticle(mass)
                nb_force.addParticle(
                    0, 1, 0
                )  #Placeholder values, actual values depend on lambda and will be set later

                # If a pdb field is defined, the atom is already in the topoolgy and hence also in the reaction_atoms
                if not atom.get('pdb') == None:
                    continue
                reaction_atom = topology.addAtom(
                    name,
                    mm_element,
                    reaction_residue,
                )
                self.reaction_atoms[id] = reaction_atom

            #Make sure the solute does not interact with itself through the default nonbonded force, as there will be another nonbonded force to take care of this
            # exception_params = [{nb_force.getExceptionParameters(i)[0],nb_force.getExceptionParameters(i)[1]} for i in range(nb_force.getNumExceptions())]
            atom_indices = [atom.index for atom in self.reaction_atoms.values()]
            set_exceptions = []
            for i in range(nb_force.getNumExceptions()):
                [atom_i, atom_j, charge, sigma,
                 epsilon] = nb_force.getExceptionParameters(i)
                if atom_i in atom_indices and atom_j in atom_indices:
                    nb_force.setExceptionParameters(i, atom_i, atom_j, 0.0, 1.0,
                                                    0.0)
                    set_exceptions.append((atom_i, atom_j))

            for atom_i in atom_indices:
                for atom_j in atom_indices:
                    # Skip any capping hydrogens, because they are not in the topology
                    if atom_i >= atom_j:
                        continue

                    if (atom_i, atom_j) in set_exceptions or (
                            atom_j, atom_i) in set_exceptions:

                        continue
                    nb_force.addException(
                        atom_i,
                        atom_j,
                        0.0,
                        1.0,
                        0.0,
                    )

            for bond in self.reactant.bonds.keys():
                if not (self.reactant.atoms[bond[0]].get('pdb') == None
                        and self.reactant.atoms[bond[1]].get('pdb') == None):
                    continue
                topology.addBond(
                    self.reaction_atoms[bond[0]],
                    self.reaction_atoms[bond[1]],
                )

        return

    def _add_frozen(self, system, lam):
        if not self.frozen_atoms:
            return

        rea_pos = self.reactant.molecule.get_coordinates_in_angstrom()
        pro_pos = self.product.molecule.get_coordinates_in_angstrom()
        frozen_force = mm.CustomExternalForce(
            "frozen_k*periodicdistance(x, y, z, x0, y0, z0)^2")
        frozen_force.setName("frozen")
        frozen_force.addGlobalParameter('frozen_k', self.frozen_k)
        frozen_force.addPerParticleParameter('x0')
        frozen_force.addPerParticleParameter('y0')
        frozen_force.addPerParticleParameter('z0')
        for atom_id in self.frozen_atoms:
            particle_index = self.reaction_atoms[atom_id].index
            interp_pos_nm = ((1 - lam) * rea_pos[atom_id] +
                             lam * pro_pos[atom_id]) * 0.1  # Å → nm
            frozen_force.addParticle(particle_index, interp_pos_nm)
        frozen_force.setForceGroup(EvbForceGroup.FROZEN.value)
        system.addForce(frozen_force)

    def _add_CNT_graphene(self, system, nb_force, topology, system_mol):

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        if self.CNT and self.graphene:
            raise ValueError(
                "CNT and Graphene cannot be used simultaneously, pick one please"
            )

        # cc_eq = 0.14080860183951827  # nm
        cc_eq = 0.1418  # nm, distance between two carbon atoms in graphene
        x_disp = 3 * cc_eq * 10  # A, size of the graphene unit cell in the x direction
        y_disp = math.sqrt(
            3
        ) * cc_eq * 10  # A, size of the graphene unit cell in the y direction
        box = [-1., -1., -1.]
        if self.graphene:
            x_minim = self.graphene_size_nm * 10  # A
            y_minim = self.graphene_size_nm * 10  # A
            M = math.ceil(x_minim / x_disp)
            N = math.ceil(y_minim / y_disp)
            X = M * x_disp  # A
            Y = N * y_disp  # A
            self.ostream.print_info(
                f"Box size x: {box[0]:.3f} y: {box[1]:.3f} nm, minimum graphene size: {self.graphene_size_nm:.3f} nm. Using largest to determine the size of the graphene sheet and size of the box"
            )
            self.ostream.print_info(
                f"Building graphene sheet with X: {X/10:.3f} nm, Y: {Y/10:.3f} nm"
            )
            box[0] = X / 10  # nm
            box[1] = Y / 10  # nm

        else:
            x_minim = 2 * self.padding * 10 + (
                max(self.positions[:, 0]) - min(self.positions[:, 0]))  # A
            y_minim = self.CNT_radius_nm * 2 * np.pi * 10  # A
            M = math.ceil(x_minim / x_disp)
            N = math.ceil(y_minim / y_disp)
            X = M * x_disp  # A
            Y = N * y_disp  # A
            R = Y / (2 * np.pi)  # A

            box[0] = X / 10
            self.ostream.print_info(
                f"Box size x: {box[0]:.3f}, minimum CNT radius: {self.CNT_radius_nm:.3f} nm."
            )
            self.ostream.print_info(
                f"Building CNT with X: {X/10:.3f} nm, R: {R/10.:3f} nm")
            self.ostream.flush()
        graphene_xyz = """4

        C        0.00000        1.21944        0.00000
        C        0.70404        0.00000        0.00000
        C        2.11212        0.00000        0.00000
        C        2.81616        1.21944        0.00000"""
        graphene_cell = Molecule.read_xyz_string(graphene_xyz)

        C_chain = topology.addChain()
        C_residue = topology.addResidue("CCC", chain=C_chain)
        CC_atoms = []

        # https://pubs.acs.org/doi/10.1021/jp011344u
        graphene_bond: dict = {
            'type': 'harmonic',
            'force_constant': 4579.87 * 100,
            'equilibrium': cc_eq,
            'comment': 'Graphene bond, cg-cg GAFF parameters'
        }

        graphene_angle: dict = {
            'type': 'harmonic',
            'force_constant': 504.75776,
            'equilibrium': 120,
            'comment': 'Graphene angle, ce-ce-ce GAFF parameters'
        }

        graphene_dihedral: dict = {
            "type": "Fourier",
            "barrier": 25,
            "phase": 180,
            "periodicity": 2,
            "comment": 'Graphene torsion, X -X -c -o GAFF parameters'
        }

        sigma = 0.3851
        epsilon = 0.4396

        bonds = {}
        angles = {}
        dihedrals = {}
        impropers = {}
        carbon_atoms = []

        def cell(_m, _n):
            return 4 * (_m % M * N + _n % N)

        index = 0

        for m in range(0, M):
            for n in range(0, N):
                for i, (atomic_number, coord) in enumerate(
                        zip(graphene_cell.get_element_ids(),
                            graphene_cell.get_coordinates_in_angstrom())):

                    coord[0] += m * x_disp
                    coord[1] += n * y_disp
                    if self.CNT:
                        phi = 2 * np.pi * coord[1] / Y
                        coord = np.array(
                            [coord[0], R * math.sin(phi), R * math.cos(phi)]
                        )  # A, X/2 factor is to center the CNT in the middle of the box. The X length is used to get the proper box size

                    mm_element = mmapp.Element.getByAtomicNumber(atomic_number)
                    name = index
                    index += 1
                    atom = topology.addAtom(f"{name}", mm_element, C_residue)
                    carbon_atoms.append(atom)
                    CC_atoms.append(atom)

                    system_mol.add_atom(int(atomic_number), Point(coord),
                                        'angstrom')
                    self.positions = np.vstack([self.positions, coord])
                    system.addParticle(mm_element.mass)
                    nb_force.addParticle(0, sigma, epsilon)

                # Obtain the starting indices for the current unit cell and all adjecent unit cells
                center = cell(m, n)
                left = cell(m - 1, n)
                right = cell(m + 1, n)
                up = cell(m, n + 1)
                upright = cell(m + 1, n + 1)
                down = cell(m, n - 1)

                # Add bonds and angles
                bonds.update({(center + 0, center + 1): graphene_bond})
                bonds.update({(center + 1, center + 2): graphene_bond})
                bonds.update({(center + 2, center + 3): graphene_bond})
                bonds.update({(center + 3, right + 0): graphene_bond})
                bonds.update({(center + 0, up + 1): graphene_bond})
                bonds.update({(center + 3, up + 2): graphene_bond})

                angles.update({
                    (center + 0, center + 1, center + 2):
                    graphene_angle
                })
                angles.update({
                    (center + 1, center + 2, center + 3):
                    graphene_angle
                })
                angles.update({
                    (up + 1, center + 0, center + 1): graphene_angle
                })
                angles.update({
                    (center + 2, center + 3, up + 2): graphene_angle
                })
                angles.update({(left + 3, center + 0, up + 1): graphene_angle})
                angles.update({
                    (left + 3, center + 0, center + 1): graphene_angle
                })
                angles.update({
                    (center + 0, center + 1, down + 0): graphene_angle
                })
                angles.update({
                    (down + 0, center + 1, center + 2): graphene_angle
                })
                angles.update({
                    (center + 1, center + 2, down + 3): graphene_angle
                })
                angles.update({
                    (center + 3, center + 2, down + 3): graphene_angle
                })
                angles.update({
                    (center + 2, center + 3, right + 0):
                    graphene_angle
                })
                angles.update({(right + 0, center + 3, up + 2): graphene_angle})

                dihedrals.update({
                    (left + 3, center + 0, center + 1, down + 0):
                    graphene_dihedral
                })
                dihedrals.update({
                    (up + 1, center + 0, center + 1, down + 0):
                    graphene_dihedral
                })
                dihedrals.update({
                    (left + 3, center + 0, center + 1, center + 2):
                    graphene_dihedral
                })
                dihedrals.update({
                    (left + 3, center + 0, center + 1, center + 2):
                    graphene_dihedral
                })

                dihedrals.update({
                    (center + 0, center + 1, center + 2, center + 3):
                    graphene_dihedral
                })
                dihedrals.update({
                    (down + 0, center + 1, center + 2, center + 3):
                    graphene_dihedral
                })
                dihedrals.update({
                    (center + 0, center + 1, center + 2, down + 3):
                    graphene_dihedral
                })
                dihedrals.update({
                    (down + 0, center + 1, center + 2, down + 3):
                    graphene_dihedral
                })

                dihedrals.update({
                    (center + 1, center + 2, center + 3, up + 2):
                    graphene_dihedral
                })
                dihedrals.update({
                    (down + 3, center + 2, center + 3, up + 2):
                    graphene_dihedral
                })
                dihedrals.update({
                    (center + 1, center + 2, center + 3, right + 0):
                    graphene_dihedral
                })
                dihedrals.update({
                    (down + 3, center + 2, center + 3, right + 0):
                    graphene_dihedral
                })

                dihedrals.update({
                    (center + 2, center + 3, right + 0, right + 1):
                    graphene_dihedral
                })
                dihedrals.update({
                    (up + 2, center + 3, right + 0, right + 1):
                    graphene_dihedral
                })
                dihedrals.update({
                    (center + 2, center + 3, right + 0, upright + 1):
                    graphene_dihedral
                })
                dihedrals.update({
                    (up + 2, center + 3, right + 0, upright + 1):
                    graphene_dihedral
                })

                dihedrals.update({
                    (left + 3, center + 0, up + 1, up + 0):
                    graphene_dihedral
                })
                dihedrals.update({
                    (center + 1, center + 0, up + 1, up + 0):
                    graphene_dihedral
                })
                dihedrals.update({
                    (left + 3, center + 0, up + 1, up + 2):
                    graphene_dihedral
                })
                dihedrals.update({
                    (center + 1, center + 0, up + 1, up + 2):
                    graphene_dihedral
                })

                dihedrals.update({
                    (center + 2, center + 3, up + 2, up + 1):
                    graphene_dihedral
                })
                dihedrals.update({
                    (center + 2, center + 3, up + 2, up + 3):
                    graphene_dihedral
                })
                dihedrals.update({
                    (right + 0, center + 3, up + 2, up + 1):
                    graphene_dihedral
                })
                dihedrals.update({
                    (right + 0, center + 3, up + 2, up + 3):
                    graphene_dihedral
                })

                impropers.update({
                    (center + 0, left + 3, center + 1, up + 2):
                    graphene_dihedral
                })
                impropers.update({
                    (center + 1, center + 0, down + 0, center + 2):
                    graphene_dihedral
                })
                impropers.update({
                    (center + 2, center + 1, down + 3, center + 3):
                    graphene_dihedral
                })
                impropers.update({
                    (center + 3, center + 2, right + 0, up + 2):
                    graphene_dihedral
                })

        carbon_harmonic_bond_force = mm.HarmonicBondForce()
        carbon_harmonic_bond_force.setName("Carbon harmonic bond")
        carbon_harmonic_bond_force.setUsesPeriodicBoundaryConditions(True)

        carbon_harmonic_angle_force = mm.HarmonicAngleForce()
        carbon_harmonic_angle_force.setName("Carbon harmonic angle")
        carbon_harmonic_angle_force.setUsesPeriodicBoundaryConditions(True)

        carbon_fourier_dihedral_force = mm.PeriodicTorsionForce()
        carbon_fourier_dihedral_force.setName("Carbon improper fourier torsion")
        carbon_fourier_dihedral_force.setUsesPeriodicBoundaryConditions(True)

        for key, bond in bonds.items():
            atom_ids = self._key_to_id(key, CC_atoms)
            self._add_bond(
                carbon_harmonic_bond_force,
                atom_ids,
                bond['equilibrium'],
                bond['force_constant'],
            )

        for key, angle in angles.items():
            atom_ids = self._key_to_id(key, CC_atoms)
            self._add_angle(
                carbon_harmonic_angle_force,
                atom_ids,
                angle['equilibrium'],
                angle['force_constant'],
            )

        for key, dihedral in dihedrals.items():
            atom_ids = self._key_to_id(key, CC_atoms)
            self._add_torsion(carbon_fourier_dihedral_force, dihedral, atom_ids)

        for key, improper in impropers.items():
            atom_ids = self._improper_key_to_id(key, CC_atoms)
            self._add_torsion(carbon_fourier_dihedral_force,
                              improper,
                              atom_ids)

        for i in range(len(carbon_atoms)):
            for j in range(len(carbon_atoms)):
                if j > i:
                    nb_force.addException(carbon_atoms[i].index,
                                          carbon_atoms[j].index, 0, 1, 0)
        if not self.no_force_groups:
            carbon_harmonic_bond_force.setForceGroup(EvbForceGroup.CARBON.value)
            carbon_harmonic_angle_force.setForceGroup(
                EvbForceGroup.CARBON.value)
            carbon_fourier_dihedral_force.setForceGroup(
                EvbForceGroup.CARBON.value)
        system.addForce(carbon_harmonic_bond_force)
        system.addForce(carbon_harmonic_angle_force)
        system.addForce(carbon_fourier_dihedral_force)

        return box

    # Water models whose force fields use rigid water molecules.
    _rigid_water_models = ('tip3p', 'ctip3p')

    # amber14/tip3p.xml residue names of the counter-ions SolvationBuilder adds.
    _amber14_ion_residues = {'Na': 'NA', 'K': 'K', 'Li': 'LI', 'Cl': 'CL'}

    def _solvent_water_model(self, solvent):
        """The water model for the water molecules of a solvent.

        It is self.water_model, or the solvent's own name when that is a water
        model and no water model was set. A protein (pdb) solvated in water
        other than TIP3P gets a warning: the amber14 protein force field is
        parameterized with TIP3P.
        """

        water_models = get_water_parameters()
        is_water = solvent.lower() in water_models
        model = self.water_model
        if model is None:
            model = solvent.lower() if is_water else 'tip3p'
        assert_msg_critical(
            model in water_models,
            f"EvbSystemBuilder: unknown water model '{model}'. Known models: "
            f"{', '.join(water_models)}.")
        if self.pdb is not None and is_water and model != 'tip3p':
            self.ostream.print_warning(
                f"The protein is solvated in {model} water. The amber14 "
                "protein force field is parameterized with TIP3P; set "
                "water_model to 'tip3p' unless another model is intended.")
            self.ostream.flush()
        return model

    @staticmethod
    def _rigid_water_distances(water_params):
        """Constrained (O-H, H-H) distances in nm of a rigid water model, from
        its O-H bond length and H-O-H angle."""

        r_oh = water_params['bonds']['equilibrium']
        theta = math.radians(water_params['angles']['equilibrium'])
        return r_oh, 2.0 * r_oh * math.sin(0.5 * theta)

    def _amber14_tip3p_ion(self, element):
        """(charge, sigma in nm, epsilon in kJ/mol) of a counter-ion from
        OpenMM's amber14/tip3p.xml, the ion set amber14 uses with TIP3P."""

        import xml.etree.ElementTree as ET

        residue = self._amber14_ion_residues.get(element)
        assert_msg_critical(
            residue is not None,
            f"EvbSystemBuilder: no amber14/tip3p.xml parameters for the "
            f"counter-ion {element}.")
        path = Path(mmapp.__file__).parent / 'data' / 'amber14' / 'tip3p.xml'
        root = ET.parse(path).getroot()
        atom = root.find(f"./Residues/Residue[@name='{residue}']/Atom")
        params = None
        if atom is not None:
            params = root.find(
                f"./NonbondedForce/Atom[@type='{atom.get('type')}']")
        assert_msg_critical(
            params is not None,
            f"EvbSystemBuilder: counter-ion {element} not found in {path}.")
        return (float(atom.get('charge')), float(params.get('sigma')),
                float(params.get('epsilon')))

    def _add_solvent(self, system, system_mol, solvent, topology, nb_force,
                     neutralize, padding, box):

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        solv_builder = SolvationBuilder(ostream=self.ostream)
        water_model = self._solvent_water_model(solvent)

        mols_per_nm3, density, smiles_code = solv_builder._solvent_properties(
            solvent)
        solv_builder.pressure = self.pressure
        solv_builder.solvate(
            solute=system_mol,
            solvent=solvent,
            padding=padding,
            neutralize=neutralize,
            target_density=density,
            box=box  # A
        )

        self.positions = solv_builder.system_molecule.get_coordinates_in_angstrom(
        )
        box = [side * 0.1 for side in solv_builder.box]

        solvents = solv_builder.solvents
        solvent_counts = solv_builder.added_solvent_counts
        resnames = ["SOL"] * len(solv_builder.added_solvent_counts)
        if hasattr(solv_builder, "added_counterions"):
            if solv_builder.added_counterions > 0:
                solvents = solvents + [solv_builder._counterion_molecules()
                                       ] * solv_builder.added_counterions
                solvent_counts = solvent_counts + [
                    solv_builder.added_counterions
                ]
                resnames = resnames + ["ION"]

        for i, (solvent_count, vlx_solvent_molecule,
                resname) in enumerate(zip(solvent_counts, solvents, resnames)):

            num_solvent_atoms_per_molecule = vlx_solvent_molecule.number_of_atoms(
            )
            elements = vlx_solvent_molecule.get_labels()

            harmonic_bond_force = mm.HarmonicBondForce()
            harmonic_bond_force.setName(f"Solvent {i} harmonic bond")
            harmonic_angle_force = mm.HarmonicAngleForce()
            harmonic_angle_force.setName(f"Solvent {i} harmonic angle")
            fourier_force = mm.PeriodicTorsionForce()
            fourier_force.setName(f"Solvent {i} proper fourier torsion")
            fourier_imp_force = mm.PeriodicTorsionForce()
            fourier_imp_force.setName(f"Solvent {i} improper fourier torsion")

            # Loop over all solvent molecules
            solvent_nb_atom_count = 0
            solvent_system_atom_count = 0
            solvent_chain = topology.addChain()
            solvent_ff = MMForceFieldGenerator(ostream=self.ostream)

            solvent_ff.create_topology(vlx_solvent_molecule,
                                       water_model=water_model)

            # Rigid water: the O-H and H-H distances are constrained and the
            # harmonic bond and angle terms are left out.
            rigid_water = None
            atom_types = [atom['type'] for atom in solvent_ff.atoms.values()]
            if 'ow' in atom_types and 'hw' in atom_types and len(
                    atom_types) == 3:
                water_params = get_water_parameters()[water_model]
                for atom_id, atom in solvent_ff.atoms.items():
                    solvent_ff.atoms[atom_id] = copy.copy(
                        water_params[atom['type']])
                    solvent_ff.atoms[atom_id]['name'] = solvent_ff.atoms[
                        atom_id]['name'][0] + str(atom_id)
                for bond_id in solvent_ff.bonds.keys():
                    solvent_ff.bonds[bond_id] = water_params['bonds']
                for ang_id in solvent_ff.angles.keys():
                    solvent_ff.angles[ang_id] = water_params['angles']
                if water_model in self._rigid_water_models:
                    rigid_water = self._rigid_water_distances(water_params)
                    self.ostream.print_info(
                        f"Rigid {water_model} water: O-H "
                        f"{rigid_water[0]:.5f} nm, H-H "
                        f"{rigid_water[1]:.5f} nm constrained")
            elif resname == "ION" and water_model == 'tip3p':
                charge, sigma, epsilon = self._amber14_tip3p_ion(elements[0])
                for atom in solvent_ff.atoms.values():
                    atom['charge'] = charge
                    atom['sigma'] = sigma
                    atom['epsilon'] = epsilon
                self.ostream.print_info(
                    f"Counter-ion {elements[0]}: amber14/tip3p.xml parameters "
                    f"(charge {charge:+.1f}, sigma {sigma:.6f} nm, "
                    f"epsilon {epsilon:.6f} kJ/mol)")

            self.solvent_atom_ids = []
            for i in range(solvent_count):

                solvent_residue = topology.addResidue(name=resname,
                                                      chain=solvent_chain)
                local_solvent_atoms = []
                # Loop over all atoms in the solvent molecule
                for j in range(num_solvent_atoms_per_molecule):
                    # Figure out the element of the atom
                    mm_element = mmapp.Element.getBySymbol(elements[j])
                    name = f"{elements[j]}{j}"
                    # add the atom to the topology
                    solvent_atom = topology.addAtom(name, mm_element,
                                                    solvent_residue)
                    local_solvent_atoms.append(solvent_atom)
                    self.solvent_atom_ids.append(solvent_atom.index)
                    # Add the atom as a particle to the system
                    system.addParticle(mm_element.mass)
                    solvent_system_atom_count += 1
                    # Add this atom to the nonbonded force

                # add all bonded interactions in this molecule
                if rigid_water is not None:
                    r_oh, r_hh = rigid_water
                    for key in solvent_ff.bonds.keys():
                        p1, p2 = self._key_to_id(key, local_solvent_atoms)
                        system.addConstraint(p1, p2, r_oh)
                    for key in solvent_ff.angles.keys():
                        p1, _, p3 = self._key_to_id(key, local_solvent_atoms)
                        system.addConstraint(p1, p3, r_hh)
                else:
                    for key, bond in solvent_ff.bonds.items():
                        atom_ids = self._key_to_id(key, local_solvent_atoms)
                        self._add_bond(
                            harmonic_bond_force,
                            atom_ids,
                            bond['equilibrium'],
                            bond['force_constant'],
                        )

                    for key, angle in solvent_ff.angles.items():
                        atom_ids = self._key_to_id(key, local_solvent_atoms)
                        self._add_angle(
                            harmonic_angle_force,
                            atom_ids,
                            angle['equilibrium'],
                            angle['force_constant'],
                        )

                for key, dihedral in solvent_ff.dihedrals.items():
                    atom_ids = self._key_to_id(key, local_solvent_atoms)
                    self._add_torsion(fourier_force, dihedral, atom_ids)
                for key, dihedral in solvent_ff.impropers.items():
                    atom_ids = self._improper_key_to_id(key,
                                                        local_solvent_atoms)
                    self._add_torsion(
                        fourier_imp_force,
                        dihedral,
                        atom_ids)

                exceptions = self._create_exceptions_from_bonds(
                    solvent_ff.atoms, solvent_ff.bonds)

                for key, atom in solvent_ff.atoms.items():

                    sigma = atom["sigma"]
                    if sigma == 0:
                        if atom["epsilon"] == 0:
                            sigma = 1
                        else:
                            raise ValueError(
                                "Sigma is 0 while epsilon is not, which will cause division by 0"
                            )
                    solvent_nb_atom_count += 1
                    nb_force.addParticle(atom["charge"], atom["sigma"],
                                         atom["epsilon"])
                # #Loop over all atoms, and check if their id's are part of any exceptions
                for i in solvent_ff.atoms.keys():
                    for j in solvent_ff.atoms.keys():
                        if i < j:
                            key = (i, j)
                            if key in exceptions.keys():
                                epsilon = exceptions[key]["epsilon"]
                                sigma = exceptions[key]["sigma"]
                                qq = exceptions[key]["qq"]

                                nb_force.addException(
                                    local_solvent_atoms[i].index,
                                    local_solvent_atoms[j].index,
                                    qq,
                                    sigma,
                                    epsilon,
                                )

            if harmonic_bond_force.getNumBonds() > 0:
                if not self.no_force_groups:
                    harmonic_bond_force.setForceGroup(
                        EvbForceGroup.SOLVENT.value)
                system.addForce(harmonic_bond_force)
            if harmonic_angle_force.getNumAngles() > 0:
                if not self.no_force_groups:
                    harmonic_angle_force.setForceGroup(
                        EvbForceGroup.SOLVENT.value)
                system.addForce(harmonic_angle_force)
            if fourier_force.getNumTorsions() > 0:
                if not self.no_force_groups:
                    fourier_force.setForceGroup(EvbForceGroup.SOLVENT.value)
                system.addForce(fourier_force)
            if fourier_imp_force.getNumTorsions() > 0:
                if not self.no_force_groups:
                    fourier_imp_force.setForceGroup(EvbForceGroup.SOLVENT.value)
                system.addForce(fourier_imp_force)
            self.ostream.print_info(
                f"Added {solvent_nb_atom_count} atoms to the nonbonded force and {solvent_system_atom_count} atoms to the system"
            )
            self.ostream.flush()
        return box

    def _add_barostat(self, system):

        if not (self.CNT or self.graphene):
            barostat = mm.MonteCarloBarostat(
                self.pressure * mmunit.bar,  # type: ignore
                self.temperature * mmunit.kelvin,  # type: ignore
            )
        else:
            barostat = mm.MonteCarloFlexibleBarostat(
                self.pressure * mmunit.bar,  # type: ignore
                self.temperature * mmunit.kelvin,  # type: ignore
            )
        if not self.no_force_groups:
            barostat.setForceGroup(EvbForceGroup.BAROSTAT.value)
        system.addForce(barostat)
        return barostat

    def _add_implicit_solvent(self, system, topology, nb_force):
        """Add a GB implicit solvent force to the system.

        :param system: the OpenMM System to add the force to.
        :param topology: the OpenMM Topology (all atoms must already be added).
        :param nb_force: the NonbondedForce already present in the system.
        """
        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        model = self.implicit_solvent_model
        assert_msg_critical(
            model.lower() in GBImplicitSolvent.get_valid_models(),
            f'EvbSystemBuilder: unknown implicit_solvent_model "{model}". '
            f'Valid options are: {list(GBImplicitSolvent.get_valid_models())}')

        gb_force = GBImplicitSolvent.build(
            model=model,
            topology=topology,
            nb_force=nb_force,
            sv_dielectric=self.solvent_dielectric,
            sl_dielectric=self.solute_dielectric,
        )

        # Required by OpenMM when GB is active: set reaction-field dielectric
        # of the NonbondedForce to 1 so it does not double-count dielectric
        # screening.
        nb_force.setReactionFieldDielectric(1)

        # implicit_solvent_model and solvent (explicit) are mutually exclusive
        # (asserted above), so reusing SOLVENT here is unambiguous.
        gb_force.setForceGroup(EvbForceGroup.SOLVENT.value)
        system.addForce(gb_force)
        self.ostream.print_info(
            f'Added implicit solvent ({model}) with '
            f'solvent_dielectric={self.solvent_dielectric}, '
            f'solute_dielectric={self.solute_dielectric}')
        self.ostream.flush()

    def _interpolate_system(self, system, lambda_vec, nb_force, E_field_force):
        """Lambda-interpolated integration systems for one step of the path.

        Only the lambda systems: the potential energy surfaces belong to states
        rather than to steps and are built by _build_state_pes_systems.
        """
        systems = {}
        rea_offset_per_atom = self._charge_offset_per_atom(
            self.reactant, "the reactant")
        pro_offset_per_atom = self._charge_offset_per_atom(
            self.product, "the product")

        # Locate the GB force once so we can keep its per-particle charges in
        # sync with the interpolated NB charges before each deepcopy.
        gb_force = None
        if self.implicit_solvent_model is not None:
            gb_candidates = [
                f for f in system.getForces()
                if isinstance(f, mm.CustomGBForce)
            ]
            if gb_candidates:
                gb_force = gb_candidates[0]

        for lam in lambda_vec:
            total_charge = 0
            if not self.no_reactant:
                # Set interpolated nonbonded parameters for the system-environment interaction
                for i, (reactant_atom, product_atom) in enumerate(
                        zip(self.reactant.atoms.values(),
                            self.product.atoms.values())):
                    # 'boundary' atoms are real neighboring PDB atoms; they keep
                    # their AMBER nonbonded parameters and are not in
                    # self.reaction_atoms, so they must be skipped here (like
                    # 'unmapped' capping atoms).
                    if reactant_atom.get('pdb') in ('unmapped', 'boundary'):
                        continue
                    rea_charge = reactant_atom["charge"] + rea_offset_per_atom
                    pro_charge = product_atom["charge"] + pro_offset_per_atom
                    charge = (1 - lam) * rea_charge + lam * pro_charge
                    total_charge += charge
                    sigma = (1 - lam) * reactant_atom[
                        "sigma"] + lam * product_atom["sigma"]
                    epsilon = (1 - lam) * reactant_atom[
                        "epsilon"] + lam * product_atom["epsilon"]
                    if sigma == 0:
                        if epsilon == 0:
                            sigma = 1
                        else:
                            raise ValueError(
                                "Sigma is 0 while epsilon is not, which will cause division by 0"
                            )

                    nb_force.setParticleParameters(self.reaction_atoms[i].index,
                                                   charge, sigma, epsilon)

                    # Mirror the interpolated charge into the GB force so each
                    # deepcopy carries the correct lambda-dependent charge.
                    if gb_force is not None:
                        atom_index = self.reaction_atoms[i].index
                        gb_params = list(
                            gb_force.getParticleParameters(atom_index))
                        gb_params[0] = charge
                        gb_force.setParticleParameters(atom_index, gb_params)

                # Each cut host carries the interpolated charge of its H cap.
                total_charge += self._set_cut_host_charges(
                    nb_force, gb_force,
                    lambda cap: ((1 - lam) * self.reactant.atoms[cap]['charge']
                                 + lam * self.product.atoms[cap]['charge']))

            # Fix the 1-4 nonbonded exceptions across the reacting-fragment /
            # PDB boundary. Must run on the shared nb_force after the reacting
            # atoms' charges have been set for this lambda and before the
            # deepcopy below, so the corrected values are captured.
            if not self.no_reactant:
                self._fix_boundary_nonbonded_exceptions(nb_force, lam)
                self._fix_pdb_14_exceptions(nb_force)

            # Add the interpolated charge to the E_field for both the system and environment
            for i in range(system.getNumParticles()):
                charge = nb_force.getParticleParameters(i)[0]
                if E_field_force is not None:
                    E_field_force.setParticleParameters(i, i, [charge])

            if not round(total_charge, 5).is_integer():
                self.ostream.print_warning(
                    f"Total charge for lambda {lam} is {total_charge} and is not a whole number"
                )

            new_system = copy.deepcopy(system)
            # Add the bonded forces for the reaction system
            if not self.no_reactant:
                self._add_reaction_forces(new_system, lam)

            self._add_frozen(new_system, lam)
            systems[lam] = new_system

        # Record the ordered solute/reaction-atom particle indices (same
        # mapping the nonbonded decomposition used to derive inline). Kept so a
        # post-hoc topology-based reconstruction can be validated against it;
        # the production post-hoc path reconstructs from the topology instead,
        # so a gap here can never break an ordinary build.
        try:
            self.reaction_atom_indices = [
                self.reaction_atoms[i].index
                for i in range(len(self.reactant.atoms))
            ]
        except (KeyError, AttributeError):
            self.reaction_atom_indices = []

        self.ostream.flush()
        return systems

    def _parametric_system(self, system, lambda_vec, nb_force, E_field_force):
        """Integration systems for one step of the path in which lambda is the
        global parameter EVB_LAMBDA, the lambda-parametric counterpart of
        _interpolate_system with the same energy at every lambda.

        - Reacting atoms and cut hosts carry their reactant parameters in the
          NonbondedForce, and parameter offsets to their product parameters.
        - The 1-4 exceptions that involve such an atom are quadratic (charge
          product) or not polynomial (epsilon mean) in lambda, so they are
          zeroed in the NonbondedForce (keeping the exclusion) and computed
          by a CustomBondForce from the per-atom parameters of both states.
        - The reaction forces are custom forces holding both end states (see
          _add_parametric_reaction_forces); terms that vanish at some lambda
          are kept and evaluate to zero there.

        Returns a dict with one copy of the System per lambda of lambda_vec,
        whose parameter defaults are that lambda, so files and callers stay as
        for _interpolate_system. Use set_evb_lambda to move a Context.
        """

        assert_msg_critical(
            self.implicit_solvent_model is None,
            'ReactionSystemBuilder: lambda_parametric is not available with an '
            'implicit solvent model.')

        no_reactant = self.no_reactant
        ends = [{}, {}]
        if not no_reactant:
            for end, state in enumerate((self.reactant, self.product)):
                offset = self._charge_offset_per_atom(
                    state, ("the reactant", "the product")[end])
                ends[end] = self._end_state_particle_params(
                    state, offset, nb_force)
            for index in ends[0]:
                ends[0][index], ends[1][index] = self._end_state_sigmas(
                    ends[0][index], ends[1][index])
            for end, lam in ((0, 0), (1, 1)):
                total_charge = sum(q for q, _, _ in ends[end].values())
                if not round(total_charge, 5).is_integer():
                    self.ostream.print_warning(
                        f"Total charge for lambda {lam} is {total_charge} and "
                        "is not a whole number")
            if not math.isclose(sum(q for q, _, _ in ends[0].values()),
                                sum(q for q, _, _ in ends[1].values()),
                                abs_tol=1e-5):
                self.ostream.print_warning(
                    "The total charge differs between the reactant and the "
                    "product, so it is not a whole number between them")

            # The shared NonbondedForce at the reactant end, with the exception
            # fixers run on it: they keep their exception indices for this
            # force, which the copy below inherits.
            for index, (q, sigma, epsilon) in ends[0].items():
                nb_force.setParticleParameters(index, q, sigma, epsilon)
            self._fix_boundary_nonbonded_exceptions(nb_force, 0)
            self._fix_pdb_14_exceptions(nb_force)

        new_system = copy.deepcopy(system)
        nb_copies = [
            f for f in new_system.getForces()
            if isinstance(f, mm.NonbondedForce)
        ]
        assert_msg_critical(
            len(nb_copies) == 1,
            'ReactionSystemBuilder: lambda_parametric needs exactly one '
            f'NonbondedForce, found {len(nb_copies)}')
        nb_copy = nb_copies[0]
        nb_copy.addGlobalParameter(EVB_LAMBDA, 0.0)

        changed = set()
        for index, params_a in ends[0].items():
            params_b = ends[1][index]
            if params_a != params_b:
                changed.add(index)
                nb_copy.addParticleParameterOffset(
                    EVB_LAMBDA, index, *(b - a
                                         for a, b in zip(params_a, params_b)))

        if not no_reactant:
            self._add_parametric_exceptions(new_system, nb_copy, ends, changed)

        if E_field_force is not None:
            self._make_E_field_parametric(new_system, nb_copy, ends)

        if not no_reactant:
            self._add_parametric_reaction_forces(new_system)
        self._add_parametric_frozen(new_system)

        systems = {}
        for lam in lambda_vec:
            lam_system = copy.deepcopy(new_system)
            self._set_lambda_defaults(lam_system, lam)
            systems[lam] = lam_system

        try:
            self.reaction_atom_indices = [
                self.reaction_atoms[i].index
                for i in range(len(self.reactant.atoms))
            ]
        except (KeyError, AttributeError):
            self.reaction_atom_indices = []

        self.ostream.flush()
        return systems

    def _end_state_particle_params(self, state, offset_per_atom, nb_force):
        """NonbondedForce parameters (charge, sigma, epsilon) of the reacting
        atoms and the cut hosts in one end state, by particle index, as
        _interpolate_system sets them at lambda 0 or 1 (before the sigma
        fallback, see _end_state_sigmas)."""

        params = {}
        for i, atom in enumerate(state.atoms.values()):
            if atom.get('pdb') in ('unmapped', 'boundary'):
                continue
            params[self.reaction_atoms[i].index] = (
                atom["charge"] + offset_per_atom,
                atom["sigma"],
                atom["epsilon"],
            )
        # A cut host keeps its own sigma and epsilon and takes the charge of
        # its H cap (the last cap wins, as in _set_cut_host_charges).
        for cap, host in self._cut_caps.items():
            _, sigma, epsilon = nb_force.getParticleParameters(host.index)
            params[host.index] = (
                state.atoms[cap]['charge'],
                sigma.value_in_unit(mmunit.nanometer),
                epsilon.value_in_unit(mmunit.kilojoule_per_mole),
            )
        return params

    @staticmethod
    def _end_state_sigmas(params_a, params_b):
        """The sigma fallback of _interpolate_system for the two end states.

        A sigma of 0 with a nonzero epsilon is refused. Sigma 0 at both ends
        (epsilon 0 at both) becomes 1, as at every lambda before. Sigma 0 at
        one end only stays 0 there: epsilon is 0 at that end, so the energy is
        the same, and between the ends sigma is interpolated as before.
        """

        for q, sigma, epsilon in (params_a, params_b):
            if sigma == 0 and epsilon != 0:
                raise ValueError(
                    "Sigma is 0 while epsilon is not, which will cause division by 0"
                )
        if params_a[1] == 0 and params_b[1] == 0:
            params_a = (params_a[0], 1, params_a[2])
            params_b = (params_b[0], 1, params_b[2])
        return params_a, params_b

    def _add_parametric_exceptions(self, system, nb_force, ends, changed):
        """Move the 1-4 exceptions of _fix_boundary_nonbonded_exceptions and
        _fix_pdb_14_exceptions that involve an atom whose parameters change
        with lambda into a CustomBondForce. The NonbondedForce keeps them as
        exceptions with zero charge product and epsilon."""

        def end_params(index):
            if index in ends[0]:
                return ends[0][index], ends[1][index]
            q, sigma, epsilon = nb_force.getParticleParameters(index)
            params = (
                q.value_in_unit(mmunit.elementary_charge),
                sigma.value_in_unit(mmunit.nanometer),
                epsilon.value_in_unit(mmunit.kilojoule_per_mole),
            )
            return params, params

        # (exception index, particle 1, particle 2, coulomb scale, LJ scale,
        # fixed parameters of particle 2 or None)
        pairs = []
        for other_id, bnd_id in self._boundary_nb_exception_keys:
            idx_other = self.reaction_atoms[other_id].index
            idx_bnd = self.boundary_atoms[bnd_id].index
            key = tuple(sorted((idx_other, idx_bnd)))
            if key in self._pdb_14_pairs:
                continue
            pairs.append((self._boundary_exception_index[key], idx_other,
                          idx_bnd, self.coul14_scale, self.lj14_scale,
                          self._boundary_atom_nb_params[bnd_id]))
        for index, p1, p2 in self._pdb_14_exceptions:
            pairs.append(
                (index, p1, p2, self._pdb_coul14, self._pdb_lj14, None))

        L = EVB_LAMBDA
        force = mm.CustomBondForce(
            f"{ONE_4PI_EPS0!r}*cq*q1*q2/r"
            " + 4*eps*((sig/r)^12 - (sig/r)^6);"
            "eps = ce*sqrt(e1*e2);"
            "sig = 0.5*(s1 + s2);"
            f"q1 = q1A + {L}*(q1B - q1A); q2 = q2A + {L}*(q2B - q2A);"
            f"s1 = s1A + {L}*(s1B - s1A); s2 = s2A + {L}*(s2B - s2A);"
            f"e1 = e1A + {L}*(e1B - e1A); e2 = e2A + {L}*(e2B - e2A)")
        force.setName("Reaction 1-4 exceptions")
        force.addGlobalParameter(L, 0.0)
        for name in ('cq', 'ce', 'q1A', 'q1B', 'q2A', 'q2B', 's1A', 's1B',
                     's2A', 's2B', 'e1A', 'e1B', 'e2A', 'e2B'):
            force.addPerBondParameter(name)
        force.setUsesPeriodicBoundaryConditions(
            nb_force.getExceptionsUsePeriodicBoundaryConditions())
        force.setForceGroup(nb_force.getForceGroup())

        for index, p1, p2, coul_scale, lj_scale, fixed in pairs:
            if p1 not in changed and p2 not in changed:
                continue
            (q1A, s1A, e1A), (q1B, s1B, e1B) = end_params(p1)
            if fixed is None:
                (q2A, s2A, e2A), (q2B, s2B, e2B) = end_params(p2)
            else:
                (q2A, s2A, e2A), (q2B, s2B, e2B) = fixed, fixed
            force.addBond(p1, p2, [
                coul_scale, lj_scale, q1A, q1B, q2A, q2B, s1A, s1B, s2A, s2B,
                e1A, e1B, e2A, e2B
            ])
            _, _, _, sigma, _ = nb_force.getExceptionParameters(index)
            nb_force.setExceptionParameters(index, p1, p2, 0.0, sigma, 0.0)

        if force.getNumBonds() > 0:
            system.addForce(force)

    @staticmethod
    def _make_E_field_parametric(system, nb_force, ends):
        """Give the electric field the charges of both end states: the
        reactant charge and its change per unit of lambda."""

        forces = [
            f for f in system.getForces()
            if isinstance(f, mm.CustomExternalForce)
            and f.getName() == "Electric field"
        ]
        assert_msg_critical(
            len(forces) == 1,
            "ReactionSystemBuilder: electric field force not found")
        force = forces[0]
        force.setEnergyFunction(
            f"-k*qq*(Ex*x+Ey*y+Ez*z); qq = q + {EVB_LAMBDA}*dq")
        force.addPerParticleParameter("dq")
        force.addGlobalParameter(EVB_LAMBDA, 0.0)
        for i in range(force.getNumParticles()):
            particle, _ = force.getParticleParameters(i)
            q = nb_force.getParticleParameters(particle)[0].value_in_unit(
                mmunit.elementary_charge)
            dq = 0.0
            if particle in ends[0]:
                dq = ends[1][particle][0] - ends[0][particle][0]
            force.setParticleParameters(i, particle, [q, dq])

    @staticmethod
    def _set_lambda_defaults(system, lam):
        """Set the default of EVB_LAMBDA in every force of the system."""

        for force in system.getForces():
            if not hasattr(force, 'getNumGlobalParameters'):
                continue
            for index in range(force.getNumGlobalParameters()):
                if force.getGlobalParameterName(index) == EVB_LAMBDA:
                    force.setGlobalParameterDefaultValue(index, lam)

    def _build_state_pes_systems(self, system, states, nb_force,
                                 E_field_force):
        """One PES system per state, each a function of that state alone.

        Because the reactive-pair set is path-global, evaluating the ordinary
        pair machinery with the same state on both sides yields exactly the
        single-state description that is wanted: every pair that reacts anywhere
        along the path is a morse bond where the state has it bonded and a
        soft-core nonbonded pair where it does not, while everything else is the
        state's own harmonic bond, angle and torsion. E_k therefore does not
        depend on the step it is evaluated from, which is the whole point.
        """

        assert_msg_critical(
            self.reactive_bonds is not None,
            "A path-global reactive bond set is required to build per-state "
            "PES systems.")

        gb_force = None
        if self.implicit_solvent_model is not None:
            gb_candidates = [
                f for f in system.getForces()
                if isinstance(f, mm.CustomGBForce)
            ]
            if gb_candidates:
                gb_force = gb_candidates[0]

        saved_reactant, saved_product = self.reactant, self.product
        pes_systems = {}
        try:
            for index, state in enumerate(states):
                self.reactant = state
                self.product = state

                offset_per_atom = self._charge_offset_per_atom(
                    state, f"state {index + 1}")

                if not self.no_reactant:
                    for i, atom in enumerate(state.atoms.values()):
                        if atom.get('pdb') in ('unmapped', 'boundary'):
                            continue
                        charge = atom["charge"] + offset_per_atom
                        sigma = atom["sigma"]
                        epsilon = atom["epsilon"]
                        if sigma == 0:
                            if epsilon == 0:
                                sigma = 1
                            else:
                                raise ValueError(
                                    "Sigma is 0 while epsilon is not, which will cause division by 0"
                                )
                        atom_index = self.reaction_atoms[i].index
                        nb_force.setParticleParameters(atom_index, charge,
                                                       sigma, epsilon)
                        if gb_force is not None:
                            gb_params = list(
                                gb_force.getParticleParameters(atom_index))
                            gb_params[0] = charge
                            gb_force.setParticleParameters(
                                atom_index, gb_params)

                    self._set_cut_host_charges(
                        nb_force, gb_force,
                        lambda cap: state.atoms[cap]['charge'])
                    self._fix_boundary_nonbonded_exceptions(nb_force, 0)
                    self._fix_pdb_14_exceptions(nb_force)

                for i in range(system.getNumParticles()):
                    charge = nb_force.getParticleParameters(i)[0]
                    if E_field_force is not None:
                        E_field_force.setParticleParameters(i, i, [charge])

                state_system = copy.deepcopy(system)
                self._add_reaction_forces(state_system, 0, pes=True)
                pes_systems[index] = state_system
        finally:
            self.reactant, self.product = saved_reactant, saved_product

        return pes_systems

    def _charge_offset_per_atom(self, state, label):
        """Per-atom charge offset that spreads the difference between a state's
        formal charge and the charge its PDB-mapped atoms carry.

        The H caps of residue cuts are not dropped: their charge sits on the
        cut hosts, so it counts as carried. A fragment whose only dropped
        atoms are cut caps therefore gets a zero offset, and its atoms keep
        exactly the charges they have in any other environment.
        """

        charges = [atom['charge'] for atom in state.atoms.values()]
        pdb_charges = [
            atom['charge'] for atom in state.atoms.values()
            if atom.get('pdb') not in ('unmapped', 'boundary')
        ]

        if len(pdb_charges) == 0:
            return 0

        if not round(sum(charges), 5).is_integer():
            self.ostream.print_warning(
                f"Total charge of {label} is {sum(charges)} and is not "
                "sufficiently close to a whole number, skipping charge offset")
            return 0

        formal_charge = int(round(sum(charges)))
        offset = formal_charge - sum(pdb_charges)
        if self._cut_caps:
            offset -= sum(state.atoms[cap]['charge'] for cap in self._cut_caps)
        offset_per_atom = offset / len(pdb_charges)
        if abs(offset) > 0.01:
            self.ostream.print_info(
                f"Total charge of {label} is {formal_charge} but charge sum of the pdb atoms is {sum(pdb_charges)}"
            )
            self.ostream.print_info(
                f"Applying an offset of {offset_per_atom:.4f} to {len(pdb_charges)} {label} pdb atoms"
            )
        return offset_per_atom

    def _add_reaction_forces(self, system, lam, pes=False):

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')
        # Static interactions are present in both the reactant and product states,
        # but can still change with lambda as they are dependent on the atomtypes which might change
        static_bonded_harmonic = self._create_static_harmonic_bond_forces(lam)

        # Dynamic interactions are from breaking or forming bonds, and either form or dissapear as the reaction progresses
        dynamic_bonded_harmonic = self._create_dynamic_harmonic_bond_forces(lam)
        morse = self._create_morse_force(lam, model_broken=False)
        angle = self._create_harmonic_angle_forces(lam, model_broken=False)

        # angle, angle_integration = self._create_angle_forces(lam)
        torsion_forces = self._create_proper_torsion_forces(lam, pes=pes)
        improper = self._create_improper_torsion_forces(lam)

        (boundary_bond, boundary_angle, boundary_torsion,
         boundary_improper) = self._create_boundary_bonded_forces(lam)

        if not pes:
            system.addForce(dynamic_bonded_harmonic)
            syslj, syscoul = self._create_nonbonded_forces(
                lam,
                lj_soft_core=self.soft_core_lj_int,
                coul_soft_core=self.soft_core_coulomb_int,
                broken_exceptions=True,
            )
            syslj.setForceGroup(EvbForceGroup.SYSLJ_STATIC.value)
            syscoul.setForceGroup(EvbForceGroup.SYSCOUL_STATIC.value)
            system.addForce(syslj)
            system.addForce(syscoul)
        else:
            system.addForce(morse)

            # static nonbonded interactions that are present in both the reactant and product states,
            # but can still change with lambda as they are dependent on the atomtypes which might change
            syslj_static, syscoul_static = self._create_nonbonded_forces(
                lam,
                lj_soft_core=self.soft_core_lj_pes_static,
                coul_soft_core=self.soft_core_coulomb_pes_static,
                exclude_changing_bonds=True,
            )
            syslj_static.setForceGroup(EvbForceGroup.SYSLJ_STATIC.value)
            syscoul_static.setForceGroup(EvbForceGroup.SYSCOUL_STATIC.value)
            syslj_static.setName('Reaction internal LJ static')
            syscoul_static.setName('Reaction internal Coul static')
            system.addForce(syslj_static)
            system.addForce(syscoul_static)

            # dynamic nonbonded interactions that are from breaking or forming bonds, and either form or dissapear as the reaction progresses
            syslj_dynamic, syscoul_dynamic = self._create_nonbonded_forces(
                lam,
                lj_soft_core=self.soft_core_lj_pes_dynamic,
                coul_soft_core=self.soft_core_coulomb_pes_dynamic,
                only_changing_bonds=True,
            )
            syslj_dynamic.setForceGroup(EvbForceGroup.SYSLJ_DYNAMIC.value)
            syscoul_dynamic.setForceGroup(EvbForceGroup.SYSCOUL_DYNAMIC.value)
            syslj_dynamic.setName('Reaction internal LJ dynamic')
            syscoul_dynamic.setName('Reaction internal Coul dynamic')
            system.addForce(syslj_dynamic)
            system.addForce(syscoul_dynamic)

        bond_constraint, constant_force, angle_constraint, torsion_constraint = self._create_constraint_forces(
            lam)

        system.addForce(static_bonded_harmonic)
        system.addForce(angle)
        for torsion_force in torsion_forces:
            system.addForce(torsion_force)
        system.addForce(improper)
        system.addForce(boundary_bond)
        system.addForce(boundary_angle)
        system.addForce(boundary_torsion)
        system.addForce(boundary_improper)
        system.addForce(bond_constraint)
        system.addForce(constant_force)
        system.addForce(angle_constraint)
        system.addForce(torsion_constraint)

        return system

    # --- lambda-parametric reaction forces ---------------------------------
    # Each _parametric_* method below mirrors the per-lambda method named in its
    # docstring term by term; keep the two in step. A term the per-lambda
    # method skips because its force constant is 0 at that lambda is kept here,
    # with energy 0 at that lambda.

    def _add_parametric_reaction_forces(self, system):
        """The integration branch (pes=False) of _add_reaction_forces with
        lambda as the global parameter EVB_LAMBDA: the same forces, names,
        force groups and order."""

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        static_bonded_harmonic = self._parametric_static_harmonic_bond_force()
        dynamic_bonded_harmonic = self._parametric_dynamic_harmonic_bond_force()
        angle = self._parametric_harmonic_angle_force()
        torsion_forces = self._parametric_proper_torsion_forces()
        improper = self._parametric_improper_torsion_force()
        (boundary_bond, boundary_angle, boundary_torsion,
         boundary_improper) = self._parametric_boundary_bonded_forces()

        system.addForce(dynamic_bonded_harmonic)
        syslj, syscoul = self._create_nonbonded_forces(
            0.0,
            lj_soft_core=self.soft_core_lj_int,
            coul_soft_core=self.soft_core_coulomb_int,
            broken_exceptions=True,
            lambda_name=EVB_LAMBDA,
        )
        syslj.setForceGroup(EvbForceGroup.SYSLJ_STATIC.value)
        syscoul.setForceGroup(EvbForceGroup.SYSCOUL_STATIC.value)
        system.addForce(syslj)
        system.addForce(syscoul)

        (bond_constraint, constant_force, angle_constraint,
         torsion_constraint) = self._parametric_constraint_forces()

        system.addForce(static_bonded_harmonic)
        system.addForce(angle)
        for torsion_force in torsion_forces:
            system.addForce(torsion_force)
        system.addForce(improper)
        system.addForce(boundary_bond)
        system.addForce(boundary_angle)
        system.addForce(boundary_torsion)
        system.addForce(boundary_improper)
        system.addForce(bond_constraint)
        system.addForce(constant_force)
        system.addForce(angle_constraint)
        system.addForce(torsion_constraint)

        return system

    def _set_group(self, force, group):
        if not self.no_force_groups:
            force.setForceGroup(group.value)

    def _parametric_bond_force(self, name, group, dynamic=False):
        """A harmonic bond force with per-bond parameters eqA, eqB, fcA, fcB
        (the read-back is parametric_harmonic_bonds). dynamic adds the bond
        tightening and force-constant scaling of the dynamic reactive
        bonds."""

        L = EVB_LAMBDA
        if dynamic:
            expression = (
                "0.5*fc*(r-eq)^2;"
                f"fc = (fcA*(1-{L}) + fcB*{L})"
                f"*(4*({L}-0.5)^2*(1-gam) + gam);"
                "eq = select(dif, (max(0, eqlin-mn)/difdiv)^pw*dif + mn, eqlin);"
                "difdiv = select(dif, dif, 1);"
                f"eqlin = eqA*(1-{L}) + eqB*{L};"
                "mn = min(eqA, eqB); dif = abs(eqA - eqB);"
                "pw = evb_bond_tightening; gam = evb_bond_fc_factor")
        else:
            expression = ("0.5*fc*(r-eq)^2;"
                          f"fc = fcA*(1-{L}) + fcB*{L};"
                          f"eq = eqA*(1-{L}) + eqB*{L}")
        force = mm.CustomBondForce(expression)
        force.setName(name)
        force.addGlobalParameter(L, 0.0)
        if dynamic:
            force.addGlobalParameter('evb_bond_tightening',
                                     float(self.dynamic_bond_tightening))
            force.addGlobalParameter('evb_bond_fc_factor',
                                     float(self.dynamic_bond_fc_factor))
        for parameter in ('eqA', 'eqB', 'fcA', 'fcB'):
            force.addPerBondParameter(parameter)
        self._set_group(force, group)
        return force

    @staticmethod
    def _add_parametric_bond(force, atom_ids, eqA, eqB, fcA, fcB):
        if fcA > 0 or fcB > 0:
            force.addBond(atom_ids[0], atom_ids[1], [eqA, eqB, fcA, fcB])

    def _parametric_angle_force(self, name, group):
        L = EVB_LAMBDA
        force = mm.CustomAngleForce("0.5*k*(theta-th0)^2;"
                                    f"k = kA*(1-{L}) + kB*{L};"
                                    f"th0 = thA*(1-{L}) + thB*{L}")
        force.setName(name)
        force.addGlobalParameter(L, 0.0)
        for parameter in ('thA', 'thB', 'kA', 'kB'):
            force.addPerAngleParameter(parameter)
        self._set_group(force, group)
        return force

    def _add_parametric_angle(self, force, atom_ids, eqA, eqB, fcA, fcB):
        """eqA and eqB in degrees, as for _add_angle."""
        if fcA > 0 or fcB > 0:
            force.addAngle(atom_ids[0], atom_ids[1], atom_ids[2], [
                eqA * self.deg_to_rad, eqB * self.deg_to_rad, fcA, fcB
            ])

    def _parametric_torsion_force(self, name, group):
        sw = self.torsion_lambda_switch
        assert_msg_critical(
            0 <= sw < 1, f"torsion_lambda_switch must be in [0, 1), got {sw}")
        L = EVB_LAMBDA
        force = mm.CustomTorsionForce(
            "s*k*(1+cos(n*theta-ph));"
            f"s = delta(m)*(1-{L}) + delta(m-1)*{L}"
            f" + delta(m-2)*max(0, 1-{L}/(1-sw))"
            f" + delta(m-3)*max(0, ({L}-sw)/(1-sw));"
            f"sw = {float(sw)!r}")
        force.setName(name)
        force.addGlobalParameter(L, 0.0)
        for parameter in ('k', 'n', 'ph', 'm'):
            force.addPerTorsionParameter(parameter)
        self._set_group(force, group)
        return force

    def _add_parametric_torsion(self, force, torsion_dict, atom_id, mode):
        """_add_torsion with the barrier scaling given as a mode
        (_TORSION_*)."""
        assert torsion_dict["type"] == "Fourier", "Unknown dihedral type"
        if torsion_dict.get("multiple", False):
            terms = [(abs(periodicity), phase, barrier)
                     for periodicity, phase, barrier in zip(
                         torsion_dict["periodicity"], torsion_dict["phase"],
                         torsion_dict["barrier"])]
        else:
            terms = [(torsion_dict["periodicity"], torsion_dict["phase"],
                      torsion_dict["barrier"])]
        for periodicity, phase, barrier in terms:
            if barrier > 0:
                parameters = [
                    barrier, periodicity, phase * self.deg_to_rad, mode
                ]
                force.addTorsion(atom_id[0], atom_id[1], atom_id[2],
                                 atom_id[3], parameters)

    @staticmethod
    def _torsion_modes(dihedA, dihedB):
        """Scaling modes of the reactant and product terms of a torsion
        present in both states (see _create_proper_torsion_forces)."""
        if dihedA['barrier'] == 0 or dihedB['barrier'] == 0:
            return _TORSION_SWITCH_REACTANT, _TORSION_SWITCH_PRODUCT
        return _TORSION_LINEAR_REACTANT, _TORSION_LINEAR_PRODUCT

    def _parametric_static_harmonic_bond_force(self):
        """Mirror of _create_static_harmonic_bond_forces."""

        force = self._parametric_bond_force(
            "Static reaction harmonic bond",
            EvbForceGroup.REA_HARM_BOND_STATIC)
        reactive_pairs = self._reactive_pairs()
        bond_keys = list(set(self.reactant.bonds) | set(self.product.bonds))
        for key in bond_keys:
            atom_ids = self._key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue
            if key in reactive_pairs:
                continue
            if key in self.reactant.bonds and key in self.product.bonds:
                bondA = self.reactant.bonds[key]
                bondB = self.product.bonds[key]
                self._add_parametric_bond(force, atom_ids,
                                          bondA['equilibrium'],
                                          bondB['equilibrium'],
                                          bondA['force_constant'],
                                          bondB['force_constant'])
        return force

    def _parametric_dynamic_harmonic_bond_force(self):
        """Mirror of _create_dynamic_harmonic_bond_forces."""

        force = self._parametric_bond_force(
            "Dynamic reaction harmonic bond",
            EvbForceGroup.REA_HARM_BOND_DYNAMIC,
            dynamic=True)
        for key in self._sorted_reactive_pairs():
            atom_ids = self._key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue
            in_reactant = key in self.reactant.bonds
            in_product = key in self.product.bonds
            if in_reactant and in_product:
                bondA = self.reactant.bonds[key]
                bondB = self.product.bonds[key]
                fcA = bondA['force_constant']
                eqA = bondA['equilibrium']
                fcB = bondB['force_constant']
                eqB = bondB['equilibrium']
            elif in_reactant and not in_product:
                bondA = self.reactant.bonds[key]
                fcA = bondA['force_constant']
                eqA = bondA['equilibrium']
                eqB = self._surrogate_bond_eq(key, self.product)
                fcB = self._surrogate_bond_fc(key, fcA)
            elif not in_reactant and in_product:
                bondB = self.product.bonds[key]
                fcB = bondB['force_constant']
                eqB = bondB['equilibrium']
                eqA = self._surrogate_bond_eq(key, self.reactant)
                fcA = self._surrogate_bond_fc(key, fcB)
            else:
                eqA = self._surrogate_bond_eq(key, self.reactant)
                eqB = self._surrogate_bond_eq(key, self.product)
                fcA = self._surrogate_bond_fc(key, 0.0)
                fcB = fcA
            self._add_parametric_bond(force, atom_ids, eqA, eqB, fcA, fcB)
        return force

    def _parametric_harmonic_angle_force(self):
        """Mirror of _create_harmonic_angle_forces with model_broken=False."""

        force = self._parametric_angle_force("Reaction angle",
                                             EvbForceGroup.REA_ANGLE)
        angle_keys = list(set(self.reactant.angles) | set(self.product.angles))
        for key in angle_keys:
            atom_ids = self._key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue
            if (key in self.reactant.angles.keys()
                    and key in self.product.angles.keys()):
                angleA = self.reactant.angles[key]
                angleB = self.product.angles[key]
                fcA = angleA['force_constant']
                eqA = angleA['equilibrium']
                fcB = angleB['force_constant']
                eqB = angleB['equilibrium']
            elif key in self.reactant.angles.keys():
                angleA = self.reactant.angles[key]
                fcA = angleA['force_constant']
                eqA = angleA['equilibrium']
                eqB = eqA
                fcB = 0
            else:
                angleB = self.product.angles[key]
                eqB = angleB['equilibrium']
                fcB = angleB['force_constant']
                eqA = eqB
                fcA = 0
            self._add_parametric_angle(force, atom_ids, eqA, eqB, fcA, fcB)
        return force

    def _parametric_proper_torsion_forces(self):
        """Mirror of _create_proper_torsion_forces with pes=False."""

        force = self._parametric_torsion_force(
            "Reaction proper fourier torsion", EvbForceGroup.REA_TORSION)

        active_torsion = self.conformer_active_torsion
        if active_torsion is not None:
            active_torsion_central = tuple(
                sorted([active_torsion[1], active_torsion[2]]))
        else:
            active_torsion_central = None

        dihedral_keys = list(
            set(self.reactant.dihedrals) | set(self.product.dihedrals))
        for key in dihedral_keys:
            if (active_torsion_central is not None and tuple(
                    sorted([key[1], key[2]])) == active_torsion_central):
                continue
            atom_ids = self._key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue
            self._add_parametric_torsion_pair(force, key, atom_ids,
                                              self.reactant.dihedrals,
                                              self.product.dihedrals)

        forces = [force]

        if active_torsion is not None:
            phi_rea_rad = self.conformer_phi_reactant * self.deg_to_rad
            phi_pro_rad = self.conformer_phi_product * self.deg_to_rad
            delta_phi_rad = phi_pro_rad - phi_rea_rad
            if delta_phi_rad > math.pi:
                delta_phi_rad -= 2 * math.pi
            elif delta_phi_rad <= -math.pi:
                delta_phi_rad += 2 * math.pi

            restraint_force = mm.CustomTorsionForce(
                "k_dih * (1 - cos(theta - theta0));"
                f"theta0 = thA + {EVB_LAMBDA}*dth")
            restraint_force.setName("Conformer dihedral restraint")
            restraint_force.addGlobalParameter("k_dih", self.conformer_k)
            restraint_force.addGlobalParameter(EVB_LAMBDA, 0.0)
            restraint_force.addPerTorsionParameter("thA")
            restraint_force.addPerTorsionParameter("dth")
            self._set_group(restraint_force, EvbForceGroup.REA_TORSION)

            active_atom_ids = self._key_to_id(active_torsion,
                                              self.reaction_atoms)
            if active_atom_ids is not None:
                restraint_force.addTorsion(
                    active_atom_ids[0],
                    active_atom_ids[1],
                    active_atom_ids[2],
                    active_atom_ids[3],
                    [phi_rea_rad, delta_phi_rad],
                )
            forces.append(restraint_force)

        return forces

    def _add_parametric_torsion_pair(self, force, key, atom_ids, terms_a,
                                     terms_b):
        """The reactant and product terms of one torsion (proper or
        improper), as _create_proper_torsion_forces adds them."""

        if key in terms_a and key in terms_b:
            dihedA = terms_a[key]
            dihedB = terms_b[key]
            mode_a, mode_b = self._torsion_modes(dihedA, dihedB)
            self._add_parametric_torsion(force, dihedA, atom_ids, mode_a)
            self._add_parametric_torsion(force, dihedB, atom_ids, mode_b)
        elif key in terms_a:
            self._add_parametric_torsion(force, terms_a[key], atom_ids,
                                         _TORSION_SWITCH_REACTANT)
        else:
            self._add_parametric_torsion(force, terms_b[key], atom_ids,
                                         _TORSION_SWITCH_PRODUCT)

    def _parametric_improper_torsion_force(self):
        """Mirror of _create_improper_torsion_forces."""

        force = self._parametric_torsion_force(
            "Reaction improper fourier torsion", EvbForceGroup.REA_IMP)
        dihedral_keys = list(
            set(self.reactant.impropers) | set(self.product.impropers))
        for key in dihedral_keys:
            atom_ids = self._improper_key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue
            self._add_parametric_torsion_pair(force, key, atom_ids,
                                              self.reactant.impropers,
                                              self.product.impropers)
        return force

    def _parametric_boundary_bonded_forces(self):
        """Mirror of _create_boundary_bonded_forces."""

        bond_force = self._parametric_bond_force(
            "Boundary reaction harmonic bond", EvbForceGroup.REA_BOUNDARY_BOND)
        angle_force = self._parametric_angle_force(
            "Boundary reaction angle", EvbForceGroup.REA_BOUNDARY_ANGLE)
        torsion_force = self._parametric_torsion_force(
            "Boundary reaction proper fourier torsion",
            EvbForceGroup.REA_BOUNDARY_TORSION)
        improper_force = self._parametric_torsion_force(
            "Boundary reaction improper fourier torsion",
            EvbForceGroup.REA_BOUNDARY_IMP)

        if not self.reconstruct_boundary_bonds or not self.boundary_atoms:
            return bond_force, angle_force, torsion_force, improper_force

        merged = {**self.reaction_atoms, **self.boundary_atoms}

        for key in self._boundary_bond_keys:
            atom_ids = self._key_to_id(key, merged)
            if atom_ids is None:
                continue
            a = self.reactant.bonds[key]
            b = self.product.bonds[key]
            self._add_parametric_bond(bond_force, atom_ids, a['equilibrium'],
                                      b['equilibrium'], a['force_constant'],
                                      b['force_constant'])

        for key in self._boundary_angle_keys:
            atom_ids = self._key_to_id(key, merged)
            if atom_ids is None:
                continue
            a = self.reactant.angles[key]
            b = self.product.angles[key]
            self._add_parametric_angle(angle_force, atom_ids,
                                       a['equilibrium'], b['equilibrium'],
                                       a['force_constant'],
                                       b['force_constant'])

        for key in self._boundary_torsion_keys:
            atom_ids = self._key_to_id(key, merged)
            if atom_ids is None:
                continue
            dihedA = self.reactant.dihedrals[key]
            dihedB = self.product.dihedrals[key]
            mode_a, mode_b = self._torsion_modes(dihedA, dihedB)
            self._add_parametric_torsion(torsion_force, dihedA, atom_ids,
                                         mode_a)
            self._add_parametric_torsion(torsion_force, dihedB, atom_ids,
                                         mode_b)

        for key in self._boundary_improper_keys:
            atom_ids = self._improper_key_to_id(key, merged)
            if atom_ids is None:
                continue
            dihedA = self.reactant.impropers[key]
            dihedB = self.product.impropers[key]
            mode_a, mode_b = self._torsion_modes(dihedA, dihedB)
            self._add_parametric_torsion(improper_force, dihedA, atom_ids,
                                         mode_a)
            self._add_parametric_torsion(improper_force, dihedB, atom_ids,
                                         mode_b)

        return bond_force, angle_force, torsion_force, improper_force

    def _parametric_constraint_forces(self):
        """Mirror of _create_constraint_forces. A lambda_couple of 1 or -1
        scales the force constant by lambda or 1 - lambda: the term holds the
        force constants of both ends."""

        L = EVB_LAMBDA
        group = EvbForceGroup.CONSTRAINT
        bond_constraint = self._parametric_bond_force("Bond constraint", group)

        constant_force = mm.CustomBondForce(f"-k*r; k = kA*(1-{L}) + kB*{L}")
        constant_force.setName("Constant bond force constraint")
        constant_force.addGlobalParameter(L, 0.0)
        constant_force.addPerBondParameter("kA")
        constant_force.addPerBondParameter("kB")
        self._set_group(constant_force, group)

        angle_constraint = self._parametric_angle_force("Angle constraint",
                                                        group)

        torsion_constraint = mm.CustomTorsionForce(
            f"0.5*k*(theta-theta0)^2; k = kA*(1-{L}) + kB*{L}")
        torsion_constraint.setName("Harmonic torsion constraint")
        torsion_constraint.addGlobalParameter(L, 0.0)
        torsion_constraint.addPerTorsionParameter("theta0")
        torsion_constraint.addPerTorsionParameter("kA")
        torsion_constraint.addPerTorsionParameter("kB")
        self._set_group(torsion_constraint, group)

        if len(self.constraints) > 0:
            if self.verbose:
                self.ostream.print_info(
                    f"Adding constraints: {self.constraints}")

        for constraint in self.constraints:
            key = list(constraint.keys())[0]
            couple = constraint[key].get("lambda_couple")
            if couple == 1:
                scale_a, scale_b = 0, 1
            elif couple == -1:
                scale_a, scale_b = 1, 0
            else:
                scale_a, scale_b = 1, 1

            atomids = self._key_to_id(key, self.reaction_atoms)
            fc = constraint[key]["force_constant"]
            if len(key) == 2:
                if constraint[key]['type'] == 'harmonic':
                    eq = constraint[key]["equilibrium"]
                    self._add_parametric_bond(bond_constraint, atomids, eq, eq,
                                              fc * scale_a, fc * scale_b)
                elif constraint[key]['type'] == 'linear':
                    constant_force.addBond(atomids[0], atomids[1],
                                           [fc * scale_a, fc * scale_b])
                else:
                    raise ValueError(
                        f"Unknown constraint bond type {constraint[key]['type']}"
                    )
            if len(key) == 3:
                eq = constraint[key]["equilibrium"]
                self._add_parametric_angle(angle_constraint, atomids, eq, eq,
                                           fc * scale_a, fc * scale_b)

            if len(key) == 4:
                torsion_constraint.addTorsion(
                    atomids[0],
                    atomids[1],
                    atomids[2],
                    atomids[3],
                    [
                        constraint[key]["equilibrium"] * self.deg_to_rad,
                        fc * scale_a,
                        fc * scale_b,
                    ],
                )
        return (bond_constraint, constant_force, angle_constraint,
                torsion_constraint)

    def _add_parametric_frozen(self, system):
        """Mirror of _add_frozen: the restraint centre moves linearly from the
        reactant to the product position."""

        if not self.frozen_atoms:
            return

        L = EVB_LAMBDA
        rea_pos = self.reactant.molecule.get_coordinates_in_angstrom()
        pro_pos = self.product.molecule.get_coordinates_in_angstrom()
        frozen_force = mm.CustomExternalForce(
            "frozen_k*periodicdistance(x, y, z, x0, y0, z0)^2;"
            f"x0 = xA*(1-{L}) + xB*{L};"
            f"y0 = yA*(1-{L}) + yB*{L};"
            f"z0 = zA*(1-{L}) + zB*{L}")
        frozen_force.setName("frozen")
        frozen_force.addGlobalParameter('frozen_k', self.frozen_k)
        frozen_force.addGlobalParameter(L, 0.0)
        for parameter in ('xA', 'yA', 'zA', 'xB', 'yB', 'zB'):
            frozen_force.addPerParticleParameter(parameter)
        for atom_id in self.frozen_atoms:
            particle_index = self.reaction_atoms[atom_id].index
            frozen_force.addParticle(
                particle_index,
                list(rea_pos[atom_id] * 0.1) + list(pro_pos[atom_id] * 0.1))
        frozen_force.setForceGroup(EvbForceGroup.FROZEN.value)
        system.addForce(frozen_force)

    # Removes all forces from the system that are not related to the reaction, and sets the remaining force constants to 0
    # The evbreporter can then be used to report the energy of each contributing force separately
    def _add_bonded_decompositions(self, system, force_group_map=None):
        system = copy.deepcopy(system)

        # Which force groups count as reaction-bonded is resolved by *name*
        # through the run's saved force_group_name.json mapping (name -> integer
        # value at build time), because EvbForceGroup's auto() values shift
        # whenever the enum is reordered/extended. Systems serialized under an
        # older enum carry integers that mean something different today, so
        # comparing against the live enum would keep/drop the wrong forces.
        # Fall back to the live enum only when no mapping was supplied.
        bonded_names = [
            "REA_HARM_BOND_STATIC",  # Bonded forces for the reaction atoms
            "REA_HARM_BOND_DYNAMIC",  # Static bonded forces for the reaction atoms
            "REA_MORSE_BOND",
            "REA_ANGLE",
            "REA_TORSION",
            "REA_IMP",
            "REA_BOUNDARY_BOND",
            "REA_BOUNDARY_ANGLE",
            "REA_BOUNDARY_TORSION",
            "REA_BOUNDARY_IMP",
        ]
        if force_group_map is None:
            force_group_map = {fg.name: fg.value for fg in EvbForceGroup}
        bonded_fgs = {
            force_group_map[name]
            for name in bonded_names if name in force_group_map
        }

        # Remove all forces that are not directly related to the reaction
        to_remove = []
        for i, force in enumerate(system.getForces()):
            if force.getForceGroup() not in bonded_fgs:
                to_remove.append(i)
        for i in reversed(to_remove):
            system.removeForce(i)

        # Set all force constants in the remaining forces to 0.
        for force in system.getForces():
            if isinstance(force, mm.CustomBondForce):  # Morse bond (D, a, r)
                for i in range(force.getNumBonds()):
                    p1, p2, (D, a, r) = force.getBondParameters(i)
                    force.setBondParameters(i, p1, p2, [0, 0, r])
            elif isinstance(force, mm.HarmonicBondForce):
                for i in range(force.getNumBonds()):
                    p1, p2, r, k = force.getBondParameters(i)
                    force.setBondParameters(i, p1, p2, r, 0)
            elif isinstance(force, mm.HarmonicAngleForce):
                for i in range(force.getNumAngles()):
                    p1, p2, p3, theta, k = force.getAngleParameters(i)
                    force.setAngleParameters(i, p1, p2, p3, theta, 0)
            elif isinstance(force, mm.PeriodicTorsionForce):
                for i in range(force.getNumTorsions()):
                    p1, p2, p3, p4, periodicity, phase, barrier = force.getTorsionParameters(
                        i)
                    force.setTorsionParameters(i, p1, p2, p3, p4, periodicity,
                                               phase, 0)

        return system

    # Decomposes the total nonbonded energy into contributions in a baseline solute LJ and Coul system, and systems for each specified reactant atom with the solvent
    # Reads self.reaction_atom_indices (ordered system-particle indices of the
    # solute/reaction atoms), self.solvent_atom_ids and self.decompose_nb. Those
    # are populated during build_systems, or reconstructed from the topology for
    # a post-hoc call (see EvbFepDriver.compute_force_group_contributions).
    def _add_nb_decompositions(self, system, state_name):
        systems = {}
        nbforce = copy.deepcopy([
            force for force in system.getForces()
            if isinstance(force, mm.NonbondedForce)
        ][0])
        nbforce.setExceptionsUsePeriodicBoundaryConditions(True)

        # forces for solvent solvent interactions
        solcoul = copy.deepcopy(nbforce)
        sollj = copy.deepcopy(nbforce)

        # remove all nonbonded parameters for the compound
        for atom_id in self.reaction_atom_indices:
            solcoul.setParticleParameters(atom_id, 0, 1, 0)
            sollj.setParticleParameters(atom_id, 0, 1, 0)

        # set the charges or epsilons of all solvent atoms to 0
        for atom_id in self.solvent_atom_ids:
            charge, sigma, epsilon = nbforce.getParticleParameters(atom_id)
            sollj.setParticleParameters(atom_id, 0, sigma, epsilon)
            solcoul.setParticleParameters(atom_id, charge, 1, 0)

        solcoul.setName('Coul solvent')
        coul_system = copy.deepcopy(system)
        self._remove_forces(coul_system)
        coul_system.addForce(solcoul)

        sollj.setName('LJ solvent')
        lj_system = copy.deepcopy(system)
        self._remove_forces(lj_system)
        lj_system.addForce(sollj)

        systems.update({
            f"decomp_{state_name}_solvent_Coul": coul_system,
            f"decomp_{state_name}_solvent_LJ": lj_system
        })

        # Remove all solvent solvent interactions in the other forces

        for to_decompose in self.decompose_nb:

            lj_dec = copy.deepcopy(nbforce)
            coul_dec = copy.deepcopy(nbforce)

            for i, atom_id in enumerate(self.reaction_atom_indices):
                charge, sigma, epsilon = nbforce.getParticleParameters(atom_id)

                if i in to_decompose:
                    # Setting all system-solvent interactions as exceptions and defaulting everything to 0 is easier
                    # than setting all solvent-solvent interactions as exceptions with original parameters
                    for solvent_atom in self.solvent_atom_ids:
                        solv_charge, solv_sigma, solv_epsilon = nbforce.getParticleParameters(
                            solvent_atom)
                        qq = charge * solv_charge
                        sig = 0.5 * (solv_sigma + sigma)
                        eps = math.sqrt((epsilon * solv_epsilon).value_in_unit(
                            mmunit.kilojoule_per_mole**2))
                        lj_dec.addException(atom_id, solvent_atom, 0, sig, eps)
                        coul_dec.addException(atom_id, solvent_atom, qq, 1, 0)

                # Everything is handeled by the exceptions, so the default parameters can be set to 0
                lj_dec.setParticleParameters(atom_id, 0, 1, 0)
                coul_dec.setParticleParameters(atom_id, 0, 1, 0)

            # Since all system-solvent interactions are added as exceptions, all the parameters can be set to 0
            for solvent_id in self.solvent_atom_ids:
                lj_dec.setParticleParameters(solvent_id, 0, 1, 0)
                coul_dec.setParticleParameters(solvent_id, 0, 1, 0)
            name = "-".join(str(x) for x in to_decompose)

            coul_system = copy.deepcopy(system)
            self._remove_forces(coul_system)
            coul_system.addForce(coul_dec)

            lj_system = copy.deepcopy(system)
            self._remove_forces(lj_system)
            lj_system.addForce(lj_dec)

            systems.update({
                f"decomp_{state_name}_{name}_Coul": coul_system,
                f"decomp_{state_name}_{name}_LJ": lj_system
            })

        return systems

    @staticmethod
    def _remove_forces(system):
        for i in range(system.getNumForces()):
            system.removeForce(0)

    def _add_E_field(self, system, E_field):

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')
        assert len(
            E_field) == 3, f"Electric field {E_field} should have 3 components"

        E_field_force = mm.CustomExternalForce("-k*q*(Ex*x+Ey*y+Ez*z)")
        E_field_force.addGlobalParameter("Ex", E_field[0])
        E_field_force.addGlobalParameter("Ey", E_field[1])
        E_field_force.addGlobalParameter("Ez", E_field[2])
        E_field_force.addPerParticleParameter("q")
        # Convert to molecular units
        E_field_force.addGlobalParameter('k', self.E_field_factor)
        E_field_force.setName("Electric field")
        system.addForce(E_field_force)
        for i in range(system.getNumParticles()):
            E_field_force.addParticle(
                i,
                [0])  # Actual charges are lambda dependent, and are set later
        if not self.no_force_groups:
            E_field_force.setForceGroup(EvbForceGroup.E_FIELD.value)
        return E_field_force

    def _sorted_reactive_pairs(self):
        """The reactive pairs in a deterministic order.

        The forces below are built by iterating this, and OpenMM keeps bonds in
        the order they were added, so iterating the set directly would make the
        serialized system depend on how that set happened to be constructed.
        """
        return sorted(self._reactive_pairs())

    def _reactive_pairs(self):
        """The atom pairs treated as reactive for the current build.

        With a path-global set supplied (multi-step), every pair that reacts
        anywhere along the path counts as reactive in every step, so a given
        state is described identically no matter which step it is seen from.
        Without one, this is the reactant/product symmetric difference, i.e.
        exactly the two-state behaviour.
        """
        if self.reactive_bonds is not None:
            return self.reactive_bonds
        return set(self.reactant.bonds) ^ set(self.product.bonds)

    def _surrogate_bond_eq(self, key, state):
        """Equilibrium length standing in for a pair that is not bonded in the
        given state: the arithmetic mean of the two atoms' sigmas.

        The sigmas are always read from the state in which the pair is
        dissociated - the product for a breaking bond, the reactant for a
        forming one. Reading both from the product (as this used to for the
        forming case) evaluates the same quantity in two different states at the
        two sides of a junction, which makes the integration Hamiltonian jump
        where two steps of a reaction path meet.
        """
        s1 = state.atoms[key[0]]['sigma']
        s2 = state.atoms[key[1]]['sigma']
        return 0.5 * (s1 + s2)

    def _surrogate_bond_fc(self, key, bonded_fc):
        """Force constant of the surrogate bonded term for a dissociated pair.

        With a registry, the path-global reference force constant is used, so
        that the surrogate is the same in every step and the integration
        Hamiltonian does not jump where two steps meet. Without one, the pair is
        bonded in exactly one of the two states and its own force constant is
        used, as before.
        """
        if self.bond_registry is not None and key in self.bond_registry:
            fc = self.bond_registry[key]['fc_ref']
        else:
            fc = bonded_fc
        return fc * self.bonded_integration_bond_fac

    def _create_static_harmonic_bond_forces(self, lam):
        """Creates the harmonic bond forces for all the bonds
        that are present in both the reactant and product states"""

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        harmonic_force = mm.HarmonicBondForce()
        harmonic_force.setName("Static reaction harmonic bond")
        if not self.no_force_groups:
            harmonic_force.setForceGroup(
                EvbForceGroup.REA_HARM_BOND_STATIC.value)

        reactive_pairs = self._reactive_pairs()
        bond_keys = list(set(self.reactant.bonds) | set(self.product.bonds))
        for key in bond_keys:
            atom_ids = self._key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue
            # A reactive pair is described by the morse force (PES) or the
            # dynamic harmonic force (integration), even in a step where it
            # happens to be bonded on both sides.
            if key in reactive_pairs:
                continue
            if key in self.reactant.bonds and key in self.product.bonds:
                bondA = self.reactant.bonds[key]
                fcA = bondA['force_constant']
                eqA = bondA['equilibrium']
                bondB = self.product.bonds[key]
                fcB = bondB['force_constant']
                eqB = bondB['equilibrium']
                eq = eqA * (1 - lam) + eqB * lam
                fc = fcA * (1 - lam) + fcB * lam
                self._add_bond(harmonic_force, atom_ids, eq, fc)
        return harmonic_force

    def _create_dynamic_harmonic_bond_forces(self, lam):

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        harmonic_force = mm.HarmonicBondForce()
        harmonic_force.setName("Dynamic reaction harmonic bond")
        # Every reactive pair is described here during integration, including
        # one that is bonded on both sides of this particular step (it is then
        # simply interpolated) and one that is bonded on neither side (it gets
        # the dissociated-pair surrogate at both ends). Both cases only arise
        # for a multi-step path, and both are needed for the integration
        # Hamiltonian to agree at the junction between two steps.
        bond_keys = self._sorted_reactive_pairs()
        if not self.no_force_groups:
            harmonic_force.setForceGroup(
                EvbForceGroup.REA_HARM_BOND_DYNAMIC.value)
        for key in bond_keys:
            atom_ids = self._key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue
            fcA = fcB = 0
            eqA = eqB = 1
            in_reactant = key in self.reactant.bonds
            in_product = key in self.product.bonds
            if in_reactant and in_product:
                bondA = self.reactant.bonds[key]
                bondB = self.product.bonds[key]
                fcA = bondA['force_constant']
                eqA = bondA['equilibrium']
                fcB = bondB['force_constant']
                eqB = bondB['equilibrium']
            elif in_reactant and not in_product:
                bondA = self.reactant.bonds[key]
                fcA = bondA['force_constant']
                eqA = bondA['equilibrium']

                eqB = self._surrogate_bond_eq(key, self.product)
                fcB = self._surrogate_bond_fc(key, fcA)
                # if model_broken:
            elif not in_reactant and in_product:
                bondB = self.product.bonds[key]
                fcB = bondB['force_constant']
                eqB = bondB['equilibrium']

                eqA = self._surrogate_bond_eq(key, self.reactant)
                fcA = self._surrogate_bond_fc(key, fcB)
            else:
                # Bonded in neither state of this step: the pair reacts
                # elsewhere along the path and stays dissociated here.
                eqA = self._surrogate_bond_eq(key, self.reactant)
                eqB = self._surrogate_bond_eq(key, self.product)
                fcA = self._surrogate_bond_fc(key, 0.0)
                fcB = fcA

            p = self.dynamic_bond_tightening
            eq = eqA * (1 - lam) + eqB * lam

            # Apply bond tightening. This causes breaking and forming bonds to be more tightly bonded for intermediate lambda values
            min_eq = min(eqA, eqB)
            dif_eq = abs(eqA - eqB)
            if dif_eq > 0:
                eq = (((eq - min_eq) / dif_eq)**p * dif_eq) + min_eq

            gamma = self.dynamic_bond_fc_factor
            fc_scaling = 4 * (lam - 0.5)**2 * (1 - gamma) + gamma

            fc = fcA * (1 - lam) + fcB * lam
            fc = fc * fc_scaling
            self._add_bond(harmonic_force, atom_ids, eq, fc)

        return harmonic_force

    def _create_morse_force(self, lam, model_broken=False):
        morse_expr = "D*(1-exp(-a*(r-re)))^2;"
        morse_force = mm.CustomBondForce(morse_expr)
        morse_force.setName("Reaction morse bond")
        morse_force.addPerBondParameter("D")
        morse_force.addPerBondParameter("a")
        morse_force.addPerBondParameter("re")
        if not self.no_force_groups:
            morse_force.setForceGroup(EvbForceGroup.REA_MORSE_BOND.value)

        bond_keys = self._sorted_reactive_pairs()

        for key in bond_keys:

            in_reactant = key in self.reactant.bonds
            in_product = key in self.product.bonds
            breaking = in_reactant and not in_product
            forming = not in_reactant and in_product
            if not (breaking or forming or (in_reactant and in_product)):
                # Reacts elsewhere along the path and is dissociated in both
                # states of this step: no bonded term, the soft-core nonbonded
                # pair interaction describes it.
                continue

            atom_ids = self._key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue

            if in_reactant and in_product:
                # Bonded on both sides of this step, but reactive elsewhere
                # along the path, so it stays a morse bond here. Interpolating
                # reproduces each state's own morse bond at the endpoints, which
                # is what makes E_k independent of the step it comes from.
                bondA = self.reactant.bonds[key]
                bondB = self.product.bonds[key]
                eq = (bondA['equilibrium'] * (1 - lam) +
                      bondB['equilibrium'] * lam)
                fc = (bondA['force_constant'] * (1 - lam) +
                      bondB['force_constant'] * lam)
                D = (self._morse_D(key, bondA) * (1 - lam) +
                     self._morse_D(key, bondB) * lam)
                self._add_morse_bond(morse_force, atom_ids, eq, fc, D)
                continue

            if breaking:
                bond = self.reactant.bonds[key]
                scaling = 1 - lam
            else:
                bond = self.product.bonds[key]
                scaling = lam

            if not model_broken:
                eq = bond['equilibrium']
                fc = bond['force_constant'] * scaling
            else:
                if breaking:
                    eqA = bond['equilibrium']
                    fcA = bond['force_constant']
                    s1 = self.product.atoms[key[0]]['sigma']
                    s2 = self.product.atoms[key[1]]['sigma']
                    eqB = 0.5 * (s1 + s2)
                    fcB = fcA

                elif forming:
                    s1 = self.product.atoms[key[0]]['sigma']
                    s2 = self.product.atoms[key[1]]['sigma']
                    eqA = 0.5 * (s1 + s2)
                    eqB = bond['equilibrium']
                    fcB = bond['force_constant']
                    fcA = fcB

                eq = eqA * (1 - lam) + eqB * lam
                fc = fcA * (1 - lam) + fcB * lam
            self.ostream.flush()
            self._add_morse_bond(morse_force, atom_ids, eq, fc,
                                 self._morse_D(key, bond))

        self.ostream.flush()
        return morse_force

    def _create_harmonic_angle_forces(self, lam: float, model_broken):

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        harmonic_force = mm.HarmonicAngleForce()
        harmonic_force.setName("Reaction angle")
        if not self.no_force_groups:
            harmonic_force.setForceGroup(EvbForceGroup.REA_ANGLE.value)

        angle_keys = list(set(self.reactant.angles) | set(self.product.angles))
        for key in angle_keys:
            atom_ids = self._key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue
            if (key in self.reactant.angles.keys()
                    and key in self.product.angles.keys()):

                angleA = self.reactant.angles[key]
                angleB = self.product.angles[key]

                fcA = angleA['force_constant']
                eqA = angleA['equilibrium']

                fcB = angleB['force_constant']
                eqB = angleB['equilibrium']

            elif key in self.reactant.angles.keys():
                # take angle from reactant, and from product structure
                angleA = self.reactant.angles[key]

                fcA = angleA['force_constant']
                eqA = angleA['equilibrium']
                if model_broken:
                    coords = self.product.molecule.get_coordinates_in_angstrom()
                    eqB = self.measure_angle(coords[key[0]],
                                             coords[key[1]],
                                             coords[key[2]],
                                             angle_unit='degree')
                    fcB = fcA * self.bonded_integration_angle_fac
                    self.ostream.print_warning(
                        f"Using product structure to determine angle {key} in reactant, with equilibrium {eqB} and force constant {fcB} for lambda {lam}. Check if this is indeed correct."
                    )
                else:
                    eqB = eqA
                    fcB = 0
            else:
                angleB = self.product.angles[key]
                eqB = angleB['equilibrium']
                fcB = angleB['force_constant']
                fcA = fcB
                if model_broken:
                    coords = self.reactant.molecule.get_coordinates_in_angstrom(
                    )
                    eqA = self.measure_angle(coords[key[0]],
                                             coords[key[1]],
                                             coords[key[2]],
                                             angle_unit='degree')
                    fcA = fcB * self.bonded_integration_angle_fac
                    self.ostream.print_warning(
                        f"Using reactant structure to determine angle {key} in reactant, with equilibrium {eqB} and force constant {fcB} for lambda {lam}. Check if this is indeed correct."
                    )
                else:
                    eqA = eqB
                    fcA = 0
            eq = eqA * (1 - lam) + eqB * lam
            fc = fcA * (1 - lam) + fcB * lam
            self._add_angle(harmonic_force, atom_ids, eq, fc)
        return harmonic_force

    def _create_proper_torsion_forces(self, lam, pes=False):
        """Build proper torsion forces for the reaction system at the given lambda.

        For conformational TS integration systems (self.conformer_active_torsion
        is set and pes=False), the Fourier terms on the active central bond are
        omitted and a periodic restraint  k*(1 - cos(theta - theta0))  is added
        instead, with theta0 shifting from phi_reactant (lam=0) to phi_product
        (lam=1) along the shortest arc.

        Returns:
            list[mm.Force]: always a list — one PeriodicTorsionForce for the
            normal case, plus a CustomTorsionForce appended for conformational
            integration systems.
        """
        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        fourier_force = mm.PeriodicTorsionForce()
        fourier_force.setName("Reaction proper fourier torsion")
        if not self.no_force_groups:
            fourier_force.setForceGroup(EvbForceGroup.REA_TORSION.value)

        # When modelling a conformational TS integration system, identify the
        # central bond to skip so the restraint below takes its place.
        active_torsion = self.conformer_active_torsion
        if active_torsion is not None and not pes:
            active_torsion_central = tuple(
                sorted([active_torsion[1], active_torsion[2]]))
        else:
            active_torsion_central = None

        dihedral_keys = list(
            set(self.reactant.dihedrals) | set(self.product.dihedrals))
        for key in dihedral_keys:
            # Skip Fourier terms on the active central bond for integration
            # systems; the periodic restraint below replaces them.
            if (active_torsion_central is not None and tuple(
                    sorted([key[1], key[2]])) == active_torsion_central):
                continue

            atom_ids = self._key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue
            if (key in self.reactant.dihedrals.keys()
                    and key in self.product.dihedrals.keys()):
                dihedA = self.reactant.dihedrals[key]
                dihedB = self.product.dihedrals[key]
                # if the torsion on one side of the reaction completely disapears, then turn of the torsion much earlier / turn it on later
                if dihedA['barrier'] == 0 or dihedB['barrier'] == 0:
                    reascale, proscale = self._get_lambda_scaling(
                        lam, self.torsion_lambda_switch)
                else:
                    reascale = 1 - lam
                    proscale = lam
                self._add_torsion(fourier_force, dihedA, atom_ids, reascale)
                self._add_torsion(fourier_force, dihedB, atom_ids, proscale)
            else:
                # if the torsion on one side of the reaction completely disapears, then turn of the torsion much earlier / turn it on later
                reascale, proscale = self._get_lambda_scaling(
                    lam, self.torsion_lambda_switch)
                if key in self.reactant.dihedrals.keys():
                    scale = reascale
                    dihed = self.reactant.dihedrals[key]
                else:
                    scale = proscale
                    dihed = self.product.dihedrals[key]
                if scale > 0:
                    self._add_torsion(fourier_force, dihed, atom_ids, scale)

        forces = [fourier_force]

        # For conformational TS integration systems, append the periodic
        # restraint whose minimum shifts from phi_reactant to phi_product.
        if active_torsion is not None and not pes:
            phi_rea_rad = self.conformer_phi_reactant * self.deg_to_rad
            phi_pro_rad = self.conformer_phi_product * self.deg_to_rad
            delta_phi_rad = phi_pro_rad - phi_rea_rad
            if delta_phi_rad > math.pi:
                delta_phi_rad -= 2 * math.pi
            elif delta_phi_rad <= -math.pi:
                delta_phi_rad += 2 * math.pi
            theta0 = phi_rea_rad + lam * delta_phi_rad

            restraint_force = mm.CustomTorsionForce(
                "k_dih * (1 - cos(theta - theta0))")
            restraint_force.setName("Conformer dihedral restraint")
            restraint_force.addGlobalParameter("k_dih", self.conformer_k)
            restraint_force.addPerTorsionParameter("theta0")
            if not self.no_force_groups:
                restraint_force.setForceGroup(EvbForceGroup.REA_TORSION.value)

            active_atom_ids = self._key_to_id(active_torsion,
                                              self.reaction_atoms)
            if active_atom_ids is not None:
                restraint_force.addTorsion(
                    active_atom_ids[0],
                    active_atom_ids[1],
                    active_atom_ids[2],
                    active_atom_ids[3],
                    [theta0],
                )
            forces.append(restraint_force)

        return forces

    # Linear switching: the reactant term is turned off by lambda = 1 - lambda_switch,
    # the product term is turned on from lambda = lambda_switch
    def _get_lambda_scaling(self, lam, lambda_switch):
        valid_switch = 0 <= lambda_switch < 1
        assert_msg_critical(
            valid_switch,
            f"torsion_lambda_switch must be in [0, 1), got {lambda_switch}")

        reascale = max(0, 1 - lam / (1 - lambda_switch))
        proscale = max(0, (lam - lambda_switch) / (1 - lambda_switch))
        return reascale, proscale

    def _create_improper_torsion_forces(self, lam):

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        fourier_force = mm.PeriodicTorsionForce()
        fourier_force.setName("Reaction improper fourier torsion")
        if not self.no_force_groups:
            fourier_force.setForceGroup(EvbForceGroup.REA_IMP.value)

        dihedral_keys = list(
            set(self.reactant.impropers) | set(self.product.impropers))
        for key in dihedral_keys:
            atom_ids = self._improper_key_to_id(key, self.reaction_atoms)
            if atom_ids is None:
                continue
            if (key in self.reactant.impropers.keys()
                    and key in self.product.impropers.keys()):
                dihedA = self.reactant.impropers[key]
                dihedB = self.product.impropers[key]

                if dihedA['barrier'] == 0 or dihedB['barrier'] == 0:
                    reascale, proscale = self._get_lambda_scaling(
                        lam, self.torsion_lambda_switch)
                else:
                    reascale = 1 - lam
                    proscale = lam

                self._add_torsion(fourier_force,
                                  dihedA,
                                  atom_ids,
                                  reascale)
                self._add_torsion(fourier_force,
                                  dihedB,
                                  atom_ids,
                                  proscale)
            else:
                reascale, proscale = self._get_lambda_scaling(
                    lam, self.torsion_lambda_switch)
                if key in self.reactant.impropers.keys():
                    scale = reascale
                    dihed = self.reactant.impropers[key]
                else:
                    scale = proscale
                    dihed = self.product.impropers[key]
                if scale > 0:
                    self._add_torsion(fourier_force,
                                      dihed,
                                      atom_ids,
                                      scale)
        return fourier_force

    def _add_bond(self, bond_force, atom_id, equil, fc):
        if fc > 0:
            bond_force.addBond(
                atom_id[0],
                atom_id[1],
                equil,
                fc,
            )

    def _morse_D(self, key, bond_dict):
        """Dissociation energy of a bond, falling back to the default."""
        if "D" not in bond_dict.keys():
            if self.verbose:
                self.ostream.print_info(
                    f"No D value associated with bond {key[0]} {key[1]}. Setting to default value {self.morse_D_default}"
                )
            return self.morse_D_default
        return bond_dict["D"]

    def _add_morse_bond(self, bond_force, atom_id, equil, fc, D):
        a = math.sqrt(fc / (2 * D))

        if fc > 0:
            bond_force.addBond(
                atom_id[0],
                atom_id[1],
                [D, a, equil],
            )

    def _add_angle(self, angle_force, atom_id, equil, fc):
        if fc > 0:
            angle_force.addAngle(
                atom_id[0],
                atom_id[1],
                atom_id[2],
                equil * self.deg_to_rad,
                fc,
            )

    def _add_torsion(self,
                     fourier_force,
                     torsion_dict,
                     atom_id,
                     barrier_scaling=1.):
        assert torsion_dict["type"] == "Fourier", "Unknown dihedral type"
        if barrier_scaling > 0:
            if torsion_dict.get("multiple", False):
                for periodicity, phase, barrier in zip(
                        torsion_dict["periodicity"], torsion_dict["phase"],
                        torsion_dict["barrier"]):
                    if barrier > 0:
                        fourier_force.addTorsion(
                            atom_id[0],
                            atom_id[1],
                            atom_id[2],
                            atom_id[3],
                            abs(periodicity),
                            phase * self.deg_to_rad,
                            barrier_scaling * barrier,
                        )
            else:
                if torsion_dict["barrier"] > 0:
                    fourier_force.addTorsion(
                        atom_id[0],
                        atom_id[1],
                        atom_id[2],
                        atom_id[3],
                        torsion_dict["periodicity"],
                        torsion_dict["phase"] * self.deg_to_rad,
                        barrier_scaling * torsion_dict["barrier"],
                    )

    def _get_couloumb_expression(self, soft_core: bool):
        soft_core_expression = (
            " (1-l) * CoultotA + l  * CoultotB; "
            "CoultotA   = step(r-rqA) * CoulA + (1-step(r-rqA)) * CoullinA;"
            "CoultotB   = step(r-rqB) * CoulB + (1-step(r-rqB)) * CoullinB;"
            "CoullinA   = k * ( ( qqA / rqAdiv^3 ) * r^2 - 3 * ( qqA / rqAdiv^2 ) * r + 3 * ( qqA / rqAdiv ) );"
            "CoullinB   = k * ( ( qqB / rqBdiv^3 ) * r^2 - 3 * ( qqB / rqBdiv^2 ) * r + 3 * ( qqB / rqBdiv ) );"
            "rqAdiv     = select(rqA,rqA,1);"
            "rqBdiv     = select(rqB,rqB,1);"
            "rqA        = alphaq * ( 1 + sigmaq * qqA );"
            "rqB        = alphaq * ( 1 + sigmaq * qqB );"
            "CoulA      = k*qqA/r; "
            "CoulB      = k*qqB/r; "
            ""
            f"k         = {self.k};"
            ""
            f"alphalj   = {self.sc_alpha_lj};"
            f"alphaq    = {self.sc_alpha_q};"
            f"sigmaq    = {self.sc_sigma_q};"
            f"pow       = {self.sc_power};")

        hard_core_expression = (" (1-l) * k*qqA/r + l * k*qqB/r; "
                                ""
                                f"k         = {self.k};")

        if soft_core:
            return soft_core_expression
        else:
            return hard_core_expression

    def _get_lj_expression(self, soft_core: bool):
        soft_core_expression = (
            " (1-l) * LjtotA + l * LjtotB; "
            ""
            "LjtotA     = (step(r - rljA) * LjA + (1 - step(r - rljA)) * LjlinA);"
            "LjtotB     = (step(r - rljB) * LjB + (1 - step(r - rljB)) * LjlinB);"
            "LjlinA     = ( (78*A12) / (rljAdiv^14) - (21*A6) / (rljAdiv^8) )*r^2 - ( (168*A12) / (rljAdiv^13) - (48*A6) / (rljAdiv^7) )*r + ( (91*A12) / (rljAdiv^12) - (28*A6) / (rljAdiv^6) );"
            "LjlinB     = ( (78*B12) / (rljBdiv^14) - (21*B6) / (rljBdiv^8) )*r^2 - ( (168*B12) / (rljBdiv^13) - (48*B6) / (rljBdiv^7) )*r + ( (91*B12) / (rljBdiv^12) - (28*B6) / (rljBdiv^6) );"
            # if rljA = 0, returns 1, otherwise returns rljA. Prevents division by 0 while the step factor is already 0
            "rljAdiv    = select(rljA,rljA,1);"
            "rljBdiv    = select(rljB,rljB,1);"
            "rljA       = alphalj * ( (26/7 ) * A6 ) ^ pow;"
            "rljB       = alphalj * ( (26/7 ) * B6 ) ^ pow;"
            "LjA        = A12 / r^12 - A6 / r^6;"
            "LjB        = B12 / r^12 - B6 / r^6;"
            "A12        = 4 * epsilonA * sigmaA ^ 12; "
            "B12        = 4 * epsilonB * sigmaB ^ 12; "
            "A6         = 4 * epsilonA * sigmaA ^ 6; "
            "B6         = 4 * epsilonB * sigmaB ^ 6; "
            ""
            f"alphalj   = {self.sc_alpha_lj};"
            f"alphaq    = {self.sc_alpha_q};"
            f"sigmaq    = {self.sc_sigma_q};"
            f"pow       = {self.sc_power};")

        hard_core_expression = (" (1-l) * LjtotA "
                                "  + l  * LjtotB; "
                                ""
                                "LjtotA     = A12 / r^12 - A6 / r^6;"
                                "LjtotB     = B12 / r^12 - B6 / r^6;"
                                "A12        = 4 * epsilonA * sigmaA ^ 12; "
                                "B12        = 4 * epsilonB * sigmaB ^ 12; "
                                "A6         = 4 * epsilonA * sigmaA ^ 6; "
                                "B6         = 4 * epsilonB * sigmaB ^ 6; ")

        if soft_core:
            return soft_core_expression
        else:
            return hard_core_expression

    # Merge exceptions takes the union of the reactant and product bonds, and bases all exceptions on that.
    # This causes all exceptdions to be constant. This will include constant 1-4 interactions between atoms that bonded in either the reactant or the product, but not in the other.

    # Broken exceptions will add exceptions for bonds that are changing between the reactant and product.
    # This is weaker then merge_exceptions, as it will not add 1-4 interactions between atoms that are not bonded, even if they are bonded on the other side of the reaction.
    # This is used to remove the nonbonded interactions that are modelled by other forces

    # Only changing bonds will only add nonbonded interactions for atom pairs that are part of changing bonds.
    # Exclude changing bonds will do the opposite

    # Turning both off gives the proper reactant or product for lam=0 or 1
    def _create_nonbonded_forces(
        self,
        lam,
        merge_exceptions=False,
        broken_exceptions=False,
        lj_soft_core=False,
        coul_soft_core=False,
        only_changing_bonds=False,
        exclude_changing_bonds=False,
        lambda_name=None,
    ):
        # lambda_name: the global parameter that carries lambda in a
        # lambda-parametric system; None keeps the global parameter 'l'.

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        def with_lambda(expression):
            if lambda_name is None:
                return expression
            return expression + f"l = {lambda_name};"

        coulomb_force = mm.CustomBondForce(
            with_lambda(self._get_couloumb_expression(coul_soft_core)))
        name = "Reaction internal coulomb"
        if coul_soft_core:
            name += " soft-core"

        coulomb_force.setName(name)
        coulomb_force.addPerBondParameter("qqA")
        coulomb_force.addPerBondParameter("qqB")
        coulomb_force.addGlobalParameter(lambda_name or "l", lam)

        lj_force = mm.CustomBondForce(
            with_lambda(self._get_lj_expression(lj_soft_core)))
        name = "Reaction internal lennard-jones"
        if lj_soft_core:
            name += " soft-core"
        lj_force.setName(name)
        lj_force.addPerBondParameter("sigmaA")
        lj_force.addPerBondParameter("sigmaB")
        lj_force.addPerBondParameter("epsilonA")
        lj_force.addPerBondParameter("epsilonB")
        lj_force.addGlobalParameter(lambda_name or "l", lam)

        # The bonded parameter forces the same exceptions across the entire reaction
        if merge_exceptions:
            bonds = list(set(self.reactant.bonds) | set(self.product.bonds))
            reactant_bonds = bonds
            product_bonds = bonds
        else:
            reactant_bonds = self.reactant.bonds
            product_bonds = self.product.bonds
        reactant_exceptions = self._create_exceptions_from_bonds(
            self.reactant.atoms, reactant_bonds)
        product_exceptions = self._create_exceptions_from_bonds(
            self.product.atoms, product_bonds)

        changing_bonds = self._reactive_pairs()

        atom_keys = self.reactant.atoms.keys()

        #Loop over all atoms, and check if their id's are part of any exceptions
        for i in atom_keys:
            for j in atom_keys:
                if i < j:
                    key = (i, j)
                    atom_ids = self._key_to_id(key, self.reaction_atoms)
                    if atom_ids is None:
                        continue

                    if only_changing_bonds and key not in changing_bonds:
                        continue
                    if exclude_changing_bonds and key in changing_bonds:
                        continue

                    if broken_exceptions:
                        if key in changing_bonds:
                            continue
                    # Remove any exception from the nonbondedforce
                    # and add it instead to the exception bond force
                    if key in reactant_exceptions.keys():
                        epsilonA = reactant_exceptions[key]["epsilon"]
                        sigmaA = reactant_exceptions[key]["sigma"]
                        qqA = reactant_exceptions[key]["qq"]

                    else:
                        atomA1 = self.reactant.atoms[key[0]]
                        atomA2 = self.reactant.atoms[key[1]]
                        epsilonA = math.sqrt(atomA1["epsilon"] *
                                             atomA2["epsilon"])
                        sigmaA = 0.5 * (atomA1["sigma"] + atomA2["sigma"])
                        qqA = atomA1["charge"] * atomA2["charge"]

                    if key in product_exceptions.keys():
                        epsilonB = product_exceptions[key]["epsilon"]
                        sigmaB = product_exceptions[key]["sigma"]
                        qqB = product_exceptions[key]["qq"]
                    else:
                        atomB1 = self.product.atoms[key[0]]
                        atomB2 = self.product.atoms[key[1]]
                        epsilonB = math.sqrt(atomB1["epsilon"] *
                                             atomB2["epsilon"])
                        sigmaB = 0.5 * (atomB1["sigma"] + atomB2["sigma"])
                        qqB = atomB1["charge"] * atomB2["charge"]

                    if sigmaA == 1.0:
                        sigmaA = sigmaB
                    elif sigmaB == 1.0:
                        sigmaB = sigmaA

                    if not (qqA == 0.0 and qqB == 0.0):
                        coulomb_force.addBond(
                            atom_ids[0],
                            atom_ids[1],
                            [qqA, qqB],
                        )
                    if not (epsilonA == 0.0 and epsilonB == 0.0):
                        lj_force.addBond(
                            atom_ids[0],
                            atom_ids[1],
                            [sigmaA, sigmaB, epsilonA, epsilonB],
                        )

        return lj_force, coulomb_force

    def _create_exceptions_from_bonds(
            self, particles, bonds) -> dict[tuple[int, int], dict[str, float]]:

        exclusions = [set() for _ in range(len(particles))]
        bonded12 = [set() for _ in range(len(particles))]
        exceptions = {}

        # Populate bonded12 with bonds.
        for bond in bonds:
            bonded12[bond[0]].add(bond[1])
            bonded12[bond[1]].add(bond[0])

        # Find particles separated by 1, 2, or 3 bonds.
        for i in range(len(particles)):
            self._add_exclusions_to_set(bonded12, exclusions[i], i, i, 2)

        # Find particles separated by 1 or 2 bonds and create exceptions.
        for i in range(len(exclusions)):
            bonded13 = set()
            self._add_exclusions_to_set(bonded12, bonded13, i, i, 1)
            for j in exclusions[i]:
                if j < i:
                    if j not in bonded13:
                        # This is a 1-4 interaction.
                        particle1 = particles[j]
                        particle2 = particles[i]
                        charge_prod = (self.coul14_scale * particle1["charge"] *
                                       particle2["charge"])
                        sigma = 0.5 * (particle1["sigma"] + particle2["sigma"])
                        epsilon = (
                            self.lj14_scale *
                            (particle1["epsilon"] * particle2["epsilon"])**0.5)
                        exceptions[tuple(sorted((i, j)))] = {
                            "qq": charge_prod,
                            "sigma": sigma,
                            "epsilon": epsilon,
                        }
                    else:
                        # This interaction should be completely excluded.
                        exceptions[tuple(sorted((i, j)))] = {
                            "qq": 0.0,
                            "sigma": 1.0,
                            "epsilon": 0.0,
                        }
        return exceptions

    @staticmethod
    def _add_exclusions_to_set(bonded12, exclusions, base_particle,
                               from_particle, current_level):
        for i in bonded12[from_particle]:
            if i != base_particle:
                exclusions.add(i)
            if current_level > 0:
                ReactionSystemBuilder._add_exclusions_to_set(
                    bonded12, exclusions, base_particle, i, current_level - 1)

    def _create_constraint_forces(self, lam):

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbSystemBuilder.')

        bond_constraint = mm.HarmonicBondForce()
        bond_constraint.setName("Bond constraint")

        constant_force = mm.CustomBondForce("-k*r")
        constant_force.setName("Constant bond force constraint")
        constant_force.addPerBondParameter("k")

        angle_constraint = mm.HarmonicAngleForce()
        angle_constraint.setName("Angle constraint")
        torsion_constraint = mm.CustomTorsionForce("0.5*k*(theta-theta0)^2")
        torsion_constraint.setName("Harmonic torsion constraint")
        torsion_constraint.addPerTorsionParameter("theta0")
        torsion_constraint.addPerTorsionParameter("k")
        if not self.no_force_groups:
            bond_constraint.setForceGroup(EvbForceGroup.CONSTRAINT.value)
            constant_force.setForceGroup(EvbForceGroup.CONSTRAINT.value)
            angle_constraint.setForceGroup(EvbForceGroup.CONSTRAINT.value)
            torsion_constraint.setForceGroup(EvbForceGroup.CONSTRAINT.value)

        if len(self.constraints) > 0:
            if self.verbose:
                self.ostream.print_info(
                    f"Adding constraints: {self.constraints}")

        for constraint in self.constraints:
            key = list(constraint.keys())[0]
            if "lambda_couple" in constraint[key].keys():
                if constraint[key]["lambda_couple"] == 1:
                    scale = lam
                elif constraint[key]["lambda_couple"] == -1:
                    scale = 1 - lam
                else:
                    scale = 1
            else:
                scale = 1

            atomids = self._key_to_id(key, self.reaction_atoms)
            if len(key) == 2:
                if constraint[key]['type'] == 'harmonic':
                    self._add_bond(
                        bond_constraint,
                        atomids,
                        constraint[key]["equilibrium"],
                        constraint[key]["force_constant"] * scale,
                    )
                elif constraint[key]['type'] == 'linear':
                    constant_force.addBond(
                        atomids[0],
                        atomids[1],
                        [constraint[key]["force_constant"] * scale],
                    )
                else:
                    raise ValueError(
                        f"Unknown constraint bond type {constraint[key]['type']}"
                    )
            if len(key) == 3:
                self._add_angle(
                    angle_constraint,
                    atomids,
                    constraint[key]["equilibrium"],
                    constraint[key]["force_constant"] * scale,
                )

            if len(key) == 4:
                torsion_constraint.addTorsion(
                    atomids[0],
                    atomids[1],
                    atomids[2],
                    atomids[3],
                    [
                        constraint[key]["equilibrium"] * self.deg_to_rad,
                        constraint[key]["force_constant"] * scale,
                    ],
                )
        return bond_constraint, constant_force, angle_constraint, torsion_constraint

    def _key_to_id(self, key: tuple[int, ...],
                   atoms: dict | list) -> list[int] | None:
        for i in key:
            if isinstance(atoms, dict):
                if i not in atoms.keys():
                    return None
            elif isinstance(atoms, list):
                if i >= len(atoms):
                    return None

        return [atoms[key[i]].index for i in range(len(key))]

    def _improper_key_to_id(self, key: tuple[int, ...],
                            atoms: dict | list) -> list[int] | None:
        """Torsion atoms of an improper stored centre first, (c, a1, a2, a3),
        in the order OpenMM's ForceField gives an ffxml <Improper> (default
        ordering): (x, y, c, a3), with {x, y} = {a1, a2} ordered by index for
        equal elements, else carbon first, else heavier first.
        """

        atom_ids = self._key_to_id(key, atoms)
        if atom_ids is None:
            return None
        c, x, y, a3 = atom_ids
        ex = atoms[key[1]].element
        ey = atoms[key[2]].element
        if ex == ey:
            swap = x > y
        else:
            swap = (ex != mmapp.element.carbon
                    and (ey == mmapp.element.carbon or ex.mass < ey.mass))
        if swap:
            x, y = y, x
        return [x, y, c, a3]

    @staticmethod
    def measure_length(v1, v2):
        """
        Calculates the distance between v1 and v2
        """

        return np.linalg.norm(np.array(v1) - np.array(v2))

    @staticmethod
    def measure_angle(v1, v2, v3, angle_unit='radian'):
        """
        Calculates the angle between v1 and v2 and v3
        """

        vector_u = (v1 - v2) / np.linalg.norm(v1 - v2)
        vector_v = (v3 - v2) / np.linalg.norm(v3 - v2)

        # Calculate the angle using the dot product
        dot_product = np.dot(vector_u, vector_v)
        angle = np.arccos(dot_product)
        angle = angle * 180 / np.pi  # Convert to degrees

        return angle

    @staticmethod
    def measure_dihedral(v1, v2, v3, v4, angle_unit='radian'):
        """
        Calculates the dihedral angle between v1, v2, v3 and v4
        """

        v21 = v2 - v1
        v32 = v3 - v2
        v43 = v4 - v3

        u21 = v21 / np.linalg.norm(v21)
        u32 = v32 / np.linalg.norm(v32)
        u43 = v43 / np.linalg.norm(v43)

        cos_theta_123 = -np.vdot(u21, u32)
        cos_theta_234 = -np.vdot(u32, u43)

        sin_theta_123 = math.sqrt(1.0 - cos_theta_123**2)
        sin_theta_234 = math.sqrt(1.0 - cos_theta_234**2)

        cos_phi = ((cos_theta_123 * cos_theta_234 - np.vdot(u21, u43)) /
                   (sin_theta_123 * sin_theta_234))
        sin_phi = -(np.vdot(u43, np.cross(u21, u32)) /
                    (sin_theta_123 * sin_theta_234))

        phi_in_radian = safe_arccos(cos_phi)
        if sin_phi < 0.0:
            phi_in_radian *= -1.0

        assert_msg_critical(angle_unit.lower() in ['degree', 'radian'],
                            'Molecule.get_dihedral: Invalid angle unit')

        if angle_unit.lower() == 'degree':
            return 180.0 * phi_in_radian / math.pi
        else:
            return phi_in_radian

    def save_systems_as_xml(self, systems: dict, folder: str, prefix: str = ""):
        """Save the systems as xml files to the given folder.

        Args:
            systems (dict): The systems to save
            folder (str): The folder relative to the current working directory to save the systems to.
            prefix (str): Prepended to every filename. Used to keep the lambda
                systems of several steps of a reaction path apart in one shared
                run folder, where the bare lambda values would collide.
        """

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbDriver.')

        path = Path.cwd() / folder
        self.ostream.print_info(f"Saving systems to {path}")
        self.ostream.flush()
        path.mkdir(parents=True, exist_ok=True)
        for name, system in systems.items():
            if isinstance(name, float) or isinstance(name, int):
                filename = f"{prefix}{name:.3f}_sys.xml"
            else:
                filename = f"{prefix}{name}_sys.xml"
            with (path / filename).open(mode="w", encoding="utf-8") as output:
                output.write(mm.XmlSerializer.serialize(system))

        # Force-group values are only meaningful together with the name they
        # meant at save time (EvbForceGroup's auto() values shift whenever the
        # enum is reordered/extended). Save that mapping alongside the systems
        # so it can always be deciphered later, regardless of how the enum has
        # since changed.
        fg_map_path = path / "force_group_name.json"
        with fg_map_path.open(mode="w", encoding="utf-8") as output:
            json.dump({fg.name: fg.value
                       for fg in EvbForceGroup},
                      output,
                      indent=2)

    def load_systems_from_xml(self,
                              folder: str,
                              prefix: str = "",
                              parse_lambda: bool = True):
        """Load the systems from xml files in the given folder.

        Args:
            folder (str): The folder relative to the current working directory to load the systems from.
            prefix (str): Only files starting with this prefix are loaded, and
                the prefix is stripped before the name is parsed. Selects one
                step's systems out of a shared run folder.
            parse_lambda (bool): Whether a name that looks like a number is
                turned into a lambda value. Set False when the stripped names
                are indices rather than lambdas ("state_0_sys.xml" leaves "0",
                which would otherwise collide with lambda 0.0).
        Returns:
            dict: The loaded systems
        """

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbDriver.')

        systems = {}
        path = Path.cwd() / folder
        self.ostream.print_info(f"Loading systems from {path}")
        self.ostream.flush()
        for file in path.iterdir():
            if file.is_file() and file.name.endswith(
                    "_sys.xml") and file.name.startswith(prefix):
                with file.open(mode="r", encoding="utf-8") as input:
                    name = file.name[len(prefix):-8]
                    if not parse_lambda:
                        lam = name
                    else:
                        try:
                            lam = float(name)
                        except ValueError:
                            self.ostream.print_info(
                                f"Could not parse lambda value from filename {file.name}. Loading system with full name"
                            )
                            lam = name
                    systems[lam] = mm.XmlSerializer.deserialize(input.read())
        return systems


# The EVB procedure uses two different potentials, one for the integration of the EOMs to explore phase space, and another one for the calculation of the PES
# The integration potential is optimized to explore all relevant areas of phase space in an efficient manner. This includes constraints and distance restraints.
# The PES potential is optimized to calculate the potential energy surface accurate. Constraints and restraints are ommitted for this.
# Soft core long range potentials provide faster convergence for averages and are thus included in the PES potential. They cause unstable integration though.
class EvbForceGroup(Enum):
    DEFAULT = auto(
    )  # Default force group, included for both integration and energy calculations
    # THERMOSTAT = auto()  # Thermostat
    SYSLJ_STATIC = auto()  # Integration lennard-jones potential
    SYSCOUL_STATIC = auto()  # Integration coulombic potential
    SYSLJ_DYNAMIC = auto()  # Dynamic lennard-jones potential
    SYSCOUL_DYNAMIC = auto()  # Dynamic coulombic potential
    CONSTRAINT = auto()

    CMM_REMOVER = auto()  # Center of mass motion remover
    NB_FORCE_INT = auto()  # Solvent-solvent and solvent-solute nb force
    BAROSTAT = auto()  # Barostat
    E_FIELD = auto()  # Electric field force
    REA_HARM_BOND_STATIC = auto()  # Bonded forces for the reaction atoms
    REA_HARM_BOND_DYNAMIC = auto(
    )  # Static bonded forces for the reaction atoms
    REA_MORSE_BOND = auto()
    REA_ANGLE = auto()
    REA_TORSION = auto()
    REA_IMP = auto()

    # Reconstructed bonded terms at the reacting-fragment / PDB boundary
    REA_BOUNDARY_BOND = auto()
    REA_BOUNDARY_ANGLE = auto()
    REA_BOUNDARY_TORSION = auto()
    REA_BOUNDARY_IMP = auto()

    # Constraints that also should be included in the PES calculations. Currently only used for the linear bond constraint
    PES_CONSTRAINT = auto()
    RESTRAINT = auto()
    SOLVENT = auto(
    )  # All solvent-solvent interactions. Does not include the solute-solvent long range interaction
    CARBON = auto()  # Graphene and CNTs
    PDB = auto()  # Bonded forces added from the PDB
    FROZEN = auto()

    @classmethod
    def pes_forcegroups(cls):
        max_ind = cls.FROZEN.value
        return set(range(1, max_ind))

    @classmethod
    #Simple method for printing a descrpitive header to be used in force group logging files
    def get_header(cls):
        header = ""
        # pes_forcegroups = cls.pes_force_groups()
        for fg in cls:
            header += f"{fg.name}({fg.value}), "
        header = header[:-2] + '\n'
        return header
