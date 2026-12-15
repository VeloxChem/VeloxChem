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
Drivers for the external electronic-structure program cusp.

cusp is called as a program: every calculation writes a keyword input file,
runs ``cusp <input> --json=<file>`` in a work directory and reads the JSON
report (schema ``cusp-output/1``). Energies are in Hartree, gradients in
Hartree/bohr (shape (natoms, 3)) and Hessians in Hartree/bohr**2 (shape
(3 natoms, 3 natoms), rows and columns 3 atom + axis), as in VeloxChem.

Energy drivers (one target state each, ``state``):
    - CuspTddftDriver: RHF/RKS/UHF/UKS ground state (state 0) and TD-DFT or
      TDA excited states (state n >= 1 of the chosen spin).
    - CuspMrsfDriver: MRSF-TDDFT from a high-spin ROKS/ROHF triplet; state 0
      is S0 (singlet spin) or T1 (triplet spin).
    - CuspCasscfDriver: CASSCF and SA-CASSCF; state k is the (k+1)-th root of
      the state average (state 0 the lowest).
    - CuspCcDriver: RI-CC2 ground state with analytic gradient and Hessian;
      RI-CCSD, RI-CCSD(T) and RI-CC3 ground-state energies only (cusp has no
      derivatives of them: with 'molecular_gradient' it would return the
      SCF gradient, so the driver refuses derivatives of these models).

Derivative drivers (the same pattern as XtbGradientDriver/XtbHessianDriver):
    - CuspGradientDriver(energy driver): analytic gradient of the state.
    - CuspHessianDriver(energy driver): analytic Hessian of the state.

Every energy driver keeps the results of its runs (attribute
result_store_size, the most recent 1000 geometries). A request at a stored
geometry (every coordinate within result_store_tolerance, 1e-10 bohr, in the
same frame), charge, multiplicity and settings with the same or a lower
derivative order is served from them without running cusp again: an energy
after a gradient, a gradient after a Hessian, or a geometry the caller
computed before (the MSI seed stage scores every scan point, whose energy
and gradient its relaxed scan computed already), costs nothing.

Consistency settings written to every input:
    - ``symmetry no``: cusp symmetrizes geometries within 1e-3 bohr of a point
      group by default (``scf_symmetry full`` for RHF/RKS/ROHF/ROKS), which
      moves the atoms by up to ~1e-3 bohr; the data must belong to the given
      geometry.
    - ``grid``: Kohn-Sham runs with a Hessian take grid 4 unless ``grid`` is
      given, the others grid 3; the grid is therefore always written (default
      4), so that energies, gradients and Hessians of one driver are on the
      same surface.

SCF start, stability and retries (needs a cusp with ``scf_guess_file``,
``scf_orbitals_out`` and the ROHF/ROKS stability analysis):
    - Every run writes its converged SCF orbitals (``scf_orbitals_out``). The
      driver keeps those of all its successful runs with their geometries
      (the orbital store, attributes orbital_store_size and
      orbital_store_separation), and every run starts its SCF from the stored
      orbitals of the geometry nearest to its own (``scf_guess_file``; cusp
      turns them with the molecule by the best rotation of the two
      geometries, and an ROHF/ROKS runs no open-shell search from them and
      holds its occupations by overlap). The SCFs of the geometries then stay
      on one solution and need fewer iterations. Why: from cusp's own start
      (SAD and, for ROHF/ROKS, the search over open-shell pairs) the SCF
      chooses its solution anew at every geometry, and for open shells it
      converges at some geometries another, higher solution than at their
      neighbours: a saddle point in orbital space, on which an MRSF
      gradient's Z-vector does not converge and whose MRSF energies lie on
      another surface (ethanol's BHHLYP/def2-SVP ROKS triplet at HOCC
      torsions near 75 degrees from trans: 65 mEh above the stable triplet,
      its S0 6 mEh below the neighbours' S0).
    - Why the nearest stored geometry, not the last one: a caller that jumps
      (the MSI seed stage from the end of one half of a scan back to its
      start, or to its scan points; the MD from the seed stage) would
      otherwise find the last orbitals too far away and start from cusp's
      own guess with its open-shell search, although orbitals of a nearby,
      already converged and stable structure exist. In an ethanol MSI
      construction, all five such restarts after the first run had a stored
      structure at the same geometry (four identical, one 0.18 bohr away).
    - The stability analysis (attribute stability, ``stability follow`` in the
      'scf' block of an open-shell reference: ROHF, ROKS, UHF, UKS) computes
      the lowest eigenvalue of the orbital Hessian (for ROHF/ROKS that of the
      MRSF Z-vector) and, if it is negative, turns the orbitals along its
      eigenvector and converges the lower solution. It runs (attribute
      stability_scope 'needed') where nothing else finds a saddle point:
        * in every run from cusp's own guess (the first run, a geometry far
          from every stored one, a retry): it replaces a saddle point of the
          open-shell search by the stable solution;
        * in a run from stored orbitals without a Z-vector that fails at a
          saddle point: an energy-only run, the SCF gradient of a ground
          state, a CC2 gradient (the driver does not see its Z-vector). From
          orbitals of a distant geometry the SCF can stay on a solution that
          has become a saddle point (ethanol thermal samples 0.6-0.7 bohr
          apart), and an energy has nothing that would fail there (2.0 and
          6.9 mEh errors without the analysis).
      Not in a run from stored orbitals with such a Z-vector (MRSF gradients
      and Hessians, TD-DFT excited-state gradients): the stored orbitals
      come from a stable solution (checked, or with a converged Z-vector),
      the SCF from them stays on that solution, and if it has become a saddle
      point the Z-vector fails and the run is repeated from cusp's own guess
      with the analysis (ethanol: the sign of the lowest eigenvalue decided
      the Z-vector's convergence at 123 of 123 geometries; 334 runs of an MSI
      construction from stored orbitals were all stable). The analysis costs
      ~0.19 s per ethanol MRSF run, 25 % of a gradient run from stored
      orbitals. stability_scope 'always' runs it in every run.
    - The orbitals of an SCF that cusp reports as unstable are not stored.
    - A run from stored orbitals that fails (cusp, SCF, excited states,
      Z-vector, an SCF left unstable, or the orbitals not used) is repeated
      once from cusp's own start (attribute retry); only a failure of that
      run stops the calculation.

States of several runs (CuspMrsfDriver only; needs a cusp with
``tddft_states_out`` and ``tddft_states_reference``; off by default):
    - Why: every cusp run numbers its MRSF roots by energy and fixes the sign
      of each state for itself, so neither the number nor the sign says which
      root of one run is which state of another. The overlaps of the states
      of two runs do.
    - states_file: the run writes its MRSF states and the orbitals they are
      expanded in to this file (``tddft_states_out``; written in the work
      directory and moved there after the run passed its checks).
    - states_reference: one or several such files of earlier runs. The run
      reports for each the overlaps O[i, j] = <state i of the file|root j of
      this run> (``tddft_states_reference``), exact overlaps of the two
      determinant expansions at the two geometries. The results get the
      entry 'state_overlaps'; get_state_overlaps returns them as the
      StateOverlaps of immanifold, which its StateTracker assigns.
    - states_alignment: 'fit' (cusp's default: the file's geometry is turned
      and moved onto the run's by the best rotation, and its orbitals with
      it) or 'none' (the fixed frame).
    - Stored results are reused only for the same files: the key of the
      result store holds the sha256 of every reference file, and results
      that wrote a states file are reused only while that file is still the
      one they wrote ('states_file_sha256'; a run of another geometry with
      the same states_file overwrites it, and the run is then repeated).
    - The driver assigns no root, flips no sign and applies no limit.

Several gradients and both spins in one run (CuspMrsfDriver only; off by
default):
    - gradient_states: the gradients of several states of the driver's spin
      from one gradient run (``tddft_gradient S0 S1 ...``; needs a cusp with
      several states there, cusp work package C2). cusp computes the SCF,
      the roots and the triplet reference's gradient once and the Z-vectors
      of all states in one multi-system CPHF; each state's gradient is the
      one a run of that state alone gives (water: to 1e-14 Eh/bohr). Why:
      the S0, S1 (and S2) gradients at one geometry cost one run instead of
      one run per state. The results get 'state_gradients' {label: array};
      stored results serve a later request only if they hold all the
      gradients it asks for.
    - both_spins: the triplet roots beside the singlets (``tddft_spin
      both``), so that the quality record has the gap T2 - T1
      (triplet_gap_12), which a singlet run leaves empty; a QualityGate
      acts on it only with a limit for its rule min_triplet_gap_12_ev
      (none is set here). Cost: the triplet solve, ~0.1 s of a 6.5 s PSB3
      energy run (8 threads).
"""

from mpi4py import MPI
from collections import OrderedDict
from pathlib import Path
import numpy as np
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time as tm

from .veloxchemlib import mpi_master
from .outputstream import OutputStream
from .gradientdriver import GradientDriver
from .hessiandriver import HessianDriver
from .errorhandler import assert_msg_critical
from .immanifold import QualityRecord, StateOverlaps


class CuspRunFailure(Exception):
    """
    A cusp run that did not give the results of the target state (the program
    failed, the SCF or the excited states or the Z-vector did not converge, a
    section is missing, or the stored orbitals were not used). Raised on the
    master rank by the run and by the checks of the report, so that the driver
    can repeat a run that started from stored orbitals (CuspDriver.retry);
    every other failure stops the calculation with assert_msg_critical.
    """


class CuspDriver:
    """
    Base class of the cusp energy drivers: writes the input, runs the cusp
    program and reads its JSON report. Use one of the subclasses
    (CuspTddftDriver, CuspMrsfDriver, CuspCasscfDriver).

    :param comm:
        The MPI communicator.
    :param ostream:
        The output stream.

    Instance variables
        - program: Path of the cusp executable. Default None: the
          environment variable CUSP, else 'cusp' on the PATH.
        - threads: OpenMP threads of cusp (-t). Default None: the value of
          OMP_NUM_THREADS, else the number of CPUs.
        - memory: Memory budget of a cusp run in GiB (-m). Default None:
          cusp's default (75 % of the usable memory).
        - basis: Basis set label of cusp's library. Default 'def2-svp'.
        - grid: Kohn-Sham grid level, written to every Kohn-Sham input.
          Default 4 (the level cusp uses for Hessians).
        - scf_gpu, ri_gpu: Write 'scf_gpu yes' / 'ri_gpu yes' (CUDA build of
          cusp; cusp refuses ri_gpu for TD-DFT and MRSF). Default False.
        - scf_settings: Keywords of cusp's 'scf' block, e.g.
          {'energy': 1e-10, 'max_iterations': 200}. Default {}.
        - extra_keywords: Further 'keyword value' lines, a dict
          {keyword: value}; written after the method's keywords. Default {}.
        - state: The target state (see the subclass). Default 0.
        - work_dir: Directory of the cusp runs. Default None: a new
          directory cusp_runs/cusp_XXXX in the current directory.
        - keep_files: Copy the input, report and JSON of every run to
          run_<n>.* in work_dir. Default False (only the last run is kept).
        - environment: Extra environment variables of the cusp process.
          OMP_PLACES=cores and OMP_PROC_BIND=close are set unless given.
        - timeout: Time limit of one cusp run in seconds. Default None.
        - orbital_guess: Start each SCF from the stored orbitals of the
          nearest geometry the driver converged before (see the module
          documentation). Default True.
        - orbital_guess_max_displacement: The largest displacement of an atom
          (bohr, after the best rotation of the stored geometry onto the new
          one) up to which stored orbitals are used; beyond it the run starts
          from cusp's own guess (with its open-shell search), which finds the
          solution of a distant geometry more reliably than orbitals of
          another conformation. None: no limit. Default 1.0.
        - orbital_store_size: The most orbital sets kept, one file each in
          work_dir (occupied orbitals per spin: n_occ x n_ao x 8 bytes; 16 kB
          for ethanol/def2-SVP); beyond it the least recently used one is
          dropped. None: no limit. Default 1000.
        - orbital_store_separation: A converged geometry within this
          displacement (bohr, after the best rotation) of a stored one
          replaces that entry instead of adding one, so that the steps of an
          optimization near its end do not fill the store. Default 0.05.
        - result_store_size: The most geometries whose results are kept for
          repeated requests (least recently used dropped; at least the last
          one). None: no limit. Default 1000.
        - result_store_tolerance: A geometry whose coordinates differ from a
          stored one by at most this (bohr, each coordinate, same frame) with
          otherwise the same input is served from its results. Default 1e-10:
          coordinates that passed through text (the scan points the MSI seed
          stage scores differ from its relaxed scan's by ~1e-12 bohr) would
          otherwise run cusp again; the energy changes by ~|gradient| x 1e-10
          Eh, far below the SCF convergence.
        - stability: The 'stability' keyword of the 'scf' block of an
          open-shell reference: 'follow' (default), 'check' or None (cusp's
          default: none for ROHF/ROKS, check for UHF/UKS from its own guess,
          none from given orbitals). A 'stability' in scf_settings takes
          precedence and is written to every run.
        - stability_scope: Which runs get the stability analysis: 'needed'
          (default; runs from cusp's own guess, and runs from stored orbitals
          without a Z-vector that fails at a saddle point, see the module
          documentation) or 'always' (every run).
        - retry: Repeat a run from stored orbitals that failed once from
          cusp's own guess. Default True.
        - failure_mode: What a run that fails for good does (after the
          retry): 'stop' (default) stops the calculation with an error, as
          every other failure; 'raise' raises CuspRunFailure with the same
          message, so that a caller can go on without the results (the
          construction on an excited state skips a geometry whose run fails
          near a crossing, imexcitedstate.py). 'raise' needs a single MPI
          rank.
        - states_file: CuspMrsfDriver only. Path of the file the run writes
          its states to (see the module documentation). Default None: no
          states file.
        - states_reference: CuspMrsfDriver only. The path, or a list of
          paths, of states files of other runs; the results then hold the
          overlaps of their states with this run's ('state_overlaps').
          Default None: no overlaps.
        - states_alignment: 'fit' (default) or 'none', as strings: how the
          geometry of a reference file is brought to the run's (written with
          states_reference only).
        - n_runs, wall_time: Number and total wall time (s) of the cusp runs.
        - n_retries: Number of runs repeated from cusp's own guess.
        - n_stability: Number of runs with the stability analysis.
        - n_reused: Number of requests served from stored results (no run).
    """

    # the orbitals a run writes (stored under _orbitals_pattern after its
    # checks passed); the stored ones, by entry number
    _orbitals_out_name = 'orbitals_next.cuspor'
    _orbitals_pattern = 'orbitals_{}.cuspor'

    # the states a run writes (moved to states_file after its checks passed), and the copies of the reference
    # files in the work directory, by position
    _states_out_name = 'states_next.cuspsta'
    _states_reference_pattern = 'states_reference_{}.cuspsta'

    # the name of the driver in the output
    _driver_name = 'CUSP Driver'

    def __init__(self, comm=None, ostream=None):
        """
        Initializes the cusp driver.
        """

        if comm is None:
            comm = MPI.COMM_WORLD

        if ostream is None:
            if comm.Get_rank() == mpi_master():
                ostream = OutputStream(sys.stdout)
            else:
                ostream = OutputStream(None)

        self.comm = comm
        self.rank = self.comm.Get_rank()
        self.nodes = self.comm.Get_size()

        self.ostream = ostream

        # program and resources
        self.program = None
        self.threads = None
        self.memory = None
        self.work_dir = None
        self.keep_files = False
        self.environment = {}
        self.timeout = None

        # common method settings
        self.basis = 'def2-svp'
        self.grid = 4
        self.scf_gpu = False
        self.ri_gpu = False
        self.scf_settings = {}
        self.extra_keywords = {}
        self.state = 0

        # SCF start: stored orbitals, stability analysis where needed, retry
        self.orbital_guess = True
        self.orbital_guess_max_displacement = 1.0
        self.orbital_store_size = 1000
        self.orbital_store_separation = 0.05
        self.result_store_size = 1000
        self.result_store_tolerance = 1e-10
        self.stability = 'follow'
        self.stability_scope = 'needed'
        self.retry = True
        # a run that fails for good: 'stop' the calculation (default) or 'raise' CuspRunFailure to the caller
        self.failure_mode = 'stop'

        # the states of the run in a file, and their overlaps with the states of other runs (MRSF; off)
        self.states_file = None
        self.states_reference = None
        self.states_alignment = 'fit'

        # bookkeeping
        self.n_runs = 0
        self.wall_time = 0.0
        self.n_retries = 0
        self.n_stability = 0
        self.n_reused = 0

        self._run_dir = None
        self._results = None

        # stored results by entry number: {'key' (_input_text without coordinates), 'coords' (bohr), 'results',
        # 'order' (the derivative order of the run)}; least recently used first
        self._result_store = OrderedDict()
        self._next_result_entry = 0

        # stored orbitals by entry number: {'file', 'signature' (_orbital_system), 'coords' (bohr)}; least recently
        # used first. Only the master rank runs cusp and keeps them.
        self._orbital_store = OrderedDict()
        self._next_orbital_entry = 0

    # ------------------------------------------------------------------
    # interface of the subclasses
    # ------------------------------------------------------------------

    def _method_lines(self, molecule, derivative):
        """
        Returns the method keywords of the input (subclass).

        :param molecule:
            The molecule.
        :param derivative:
            0 (energy), 1 (energy and gradient) or 2 (and Hessian).

        :return:
            The list of input lines.
        """

        assert_msg_critical(False, f'{type(self).__name__}: use CuspTddftDriver, CuspMrsfDriver or CuspCasscfDriver.')

    def _extract(self, report, derivative):
        """
        Reads energy, gradient and Hessian of the target state from the JSON
        report (subclass).

        :param report:
            The JSON report (dict).
        :param derivative:
            The derivative order of the run.

        :return:
            A dict with 'energy', 'gradient' (or None), 'hessian' (or None)
            and further method-specific entries.
        """

        assert_msg_critical(False, f'{type(self).__name__}: use CuspTddftDriver, CuspMrsfDriver or CuspCasscfDriver.')

    def is_ground_state(self):
        """
        Returns True if the target state is the electronic ground state.
        """

        return int(self.state) == 0

    def max_derivative(self):
        """
        Returns the highest analytic derivative order cusp provides for the
        method and state (2: energy, gradient and Hessian).
        """

        return 2

    def get_method_label(self):
        """
        Returns a short label of the method and the target state.
        """

        return f'cusp {self.basis} state {self.state}'

    def _reference_multiplicity(self, molecule):
        """
        Returns the multiplicity written to the input.

        :param molecule:
            The molecule.
        """

        return molecule.get_multiplicity()

    def _stability_reference(self):
        """
        Returns True if the SCF reference is one whose start-up stability
        analysis the driver requests (attribute stability): an open-shell
        reference (ROHF, ROKS, UHF, UKS), whose SCF can converge on more than
        one solution. A subclass whose SCF is only a start (CASSCF) returns
        False.
        """

        return str(getattr(self, 'method', '')).lower() in ('rohf', 'roks', 'uhf', 'uks')

    def _z_vector_finds_saddle(self, derivative):
        """
        Returns True if a run of this derivative order solves a Z-vector with
        the orbital Hessian of the stability analysis and the driver stops on
        its non-convergence (subclass): such a run fails when its SCF is a
        saddle point, so that from stored orbitals it needs no stability
        analysis (stability_scope 'needed'). False here: no such Z-vector.

        :param derivative:
            The derivative order of the run.
        """

        return False

    def _z_vector_by_conjugate_gradients(self):
        """
        Returns True if cusp solves the gradient Z-vectors by its default
        solver, preconditioned conjugate gradients in fp64, which stop at a
        direction of non-positive curvature (cphf.cpp), so that an orbital
        Hessian with a negative eigenvalue leaves the Z-vector unconverged.
        'cphf_precision mixed' (in extra_keywords) switches them to the
        subspace solver, which solves an indefinite system by LDL^T and can
        converge at a saddle point.
        """

        keywords = {str(k).lower(): str(v).lower() for k, v in dict(self.extra_keywords).items()}
        return keywords.get('cphf_precision', 'fp64') == 'fp64'

    # ------------------------------------------------------------------
    # public interface
    # ------------------------------------------------------------------

    def compute(self, molecule, derivative=0):
        """
        Computes the energy and, for derivative >= 1, the gradient and, for
        derivative 2, the Hessian of the target state. Served from the stored
        results if a run at the same geometry and settings gave at least this
        derivative order (attribute result_store_size).

        :param molecule:
            The molecule.
        :param derivative:
            0, 1 or 2.

        :return:
            The results dict: 'energy' (Hartree), 'gradient' ((natoms, 3)
            array or None), 'hessian' ((3 natoms, 3 natoms) array or None),
            'derivative' (the order of the run) and method-specific entries.
        """

        derivative = int(derivative)
        assert_msg_critical(derivative in (0, 1, 2), f'{type(self).__name__}: derivative must be 0, 1 or 2.')
        assert_msg_critical(
            derivative <= self.max_derivative(),
            f'{type(self).__name__}: cusp has no analytic {("gradient", "Hessian")[derivative - 1]} for '
            f'{self.get_method_label()}.')

        # without states settings the key is the input text alone, as before
        key = self._input_text(molecule, 0, coordinates=False) + self._states_key()
        coords = np.array(molecule.get_coordinates_in_bohr(), dtype=float)
        number = self._stored_results(key, coords)
        if (number is not None and self._result_store[number]['order'] >= derivative and
                self._states_file_kept(self._result_store[number]['results']) and
                self._stored_results_complete(self._result_store[number]['results'], derivative)):
            self._result_store.move_to_end(number)
            self.n_reused += 1
            self._results = self._result_store[number]['results']
            return self._results

        results = None
        if self.rank == mpi_master():
            results = self._run(molecule, derivative)
        results = self.comm.bcast(results, root=mpi_master())

        # a run of a higher order replaces the stored results of its geometry
        if number is None:
            number = self._next_result_entry
            self._next_result_entry += 1
        self._result_store[number] = {'key': key, 'coords': coords, 'results': results, 'order': derivative}
        self._result_store.move_to_end(number)
        limit = self.result_store_size
        while limit is not None and len(self._result_store) > max(1, int(limit)):
            self._result_store.popitem(last=False)

        self._results = results
        return results

    def _stored_results_complete(self, results, derivative):
        """
        Whether stored results hold everything a request of this derivative
        order asks for beyond the order itself. Always True here; a subclass
        whose settings ask a run for more (CuspMrsfDriver.gradient_states)
        overrides it.

        :param results:
            The stored results.
        :param derivative:
            The derivative order of the request.
        """

        return True

    def _stored_results(self, key, coords):
        """
        Returns the entry number of the stored results of this input (key:
        the input without coordinates) at these coordinates (each within
        result_store_tolerance, same frame), the closest one, or None.

        :param key:
            The input text without coordinates (_input_text).
        :param coords:
            The coordinates (bohr), (natoms, 3).
        """

        numbers = [number for number, entry in self._result_store.items() if entry['key'] == key]
        if not numbers:
            return None

        differences = np.max(np.abs(np.array([self._result_store[n]['coords'] for n in numbers]) - coords), axis=(1, 2))
        best = int(np.argmin(differences))
        if differences[best] > float(self.result_store_tolerance):
            return None
        return numbers[best]

    def get_energy(self):
        """
        Gets the energy of the last calculation.
        """

        return None if self._results is None else self._results['energy']

    def get_gradient(self):
        """
        Gets the gradient of the last calculation (None without one).
        """

        return None if self._results is None else self._results.get('gradient')

    def get_hessian(self):
        """
        Gets the Hessian of the last calculation (None without one).
        """

        return None if self._results is None else self._results.get('hessian')

    def get_results(self):
        """
        Gets the results dict of the last calculation.
        """

        return self._results

    def clear_cache(self):
        """
        Forgets the stored results: the next compute runs cusp.
        """

        self._results = None
        self._result_store.clear()

    def reset_orbitals(self):
        """
        Forgets the stored orbitals and deletes their files: the next run
        starts from cusp's own guess (with the stability analysis of an
        open-shell reference).
        """

        if self.rank == mpi_master() and self._run_dir is not None:
            for entry in self._orbital_store.values():
                path = self._run_dir / entry['file']
                if path.exists():
                    path.unlink()
        self._orbital_store.clear()

    # ------------------------------------------------------------------
    # input
    # ------------------------------------------------------------------

    @staticmethod
    def _yes_no(flag):

        return 'yes' if flag else 'no'

    @staticmethod
    def _format_value(value):

        if isinstance(value, bool):
            return 'yes' if value else 'no'
        if isinstance(value, (list, tuple)):
            return ' '.join(str(v) for v in value)
        return str(value)

    def _common_lines(self, molecule, coordinates=True):
        """
        Returns the system lines of the input: geometry (bohr, full
        precision), basis, charge, multiplicity, no symmetry.

        :param molecule:
            The molecule.
        :param coordinates:
            Write the coordinates (else the atom labels only: the key of the
            result store).
        """

        labels = molecule.get_labels()
        coords = molecule.get_coordinates_in_bohr()

        lines = ['title         veloxchem cusp driver', 'geometry']
        # 18 significant digits: cusp's reader (std::from_chars) recovers the doubles exactly
        for label, xyz in zip(labels, coords):
            if coordinates:
                lines.append(f'{label:<3s} {xyz[0]:25.17e} {xyz[1]:25.17e} {xyz[2]:25.17e}')
            else:
                lines.append(label)
        lines.append('end')
        lines.append('units         bohr')
        lines.append(f'basis         {self.basis}')
        lines.append(f'charge        {int(molecule.get_charge())}')
        lines.append(f'multiplicity  {int(self._reference_multiplicity(molecule))}')
        lines.append('symmetry      no')

        return lines

    def _resource_lines(self):
        """
        Returns the GPU keywords.
        """

        lines = []
        if self.scf_gpu:
            lines.append('scf_gpu       yes')
        if self.ri_gpu:
            lines.append('ri_gpu        yes')

        return lines

    def _tail_lines(self, run_lines=(), scf_extra=None):
        """
        Returns the extra keywords, the lines of the run's start and the 'scf'
        block.

        :param run_lines:
            Lines of this run only (the orbital files).
        :param scf_extra:
            Keywords of this run's 'scf' block besides scf_settings (the
            stability analysis), a dict.
        """

        lines = []
        for keyword, value in dict(self.extra_keywords).items():
            lines.append(f'{keyword} {self._format_value(value)}')
        lines.extend(run_lines)

        scf = dict(self.scf_settings)
        for keyword, value in dict(scf_extra or {}).items():
            scf.setdefault(keyword, value)
        if scf:
            lines.append('scf')
            for keyword, value in scf.items():
                lines.append(f'  {keyword} {self._format_value(value)}')
            lines.append('end')

        return lines

    def _input_text(self, molecule, derivative, run_lines=(), scf_extra=None, coordinates=True):
        """
        Returns the complete input text. Without run_lines, scf_extra and
        coordinates it is the key of the result store (with the coordinates
        compared separately): the start of the SCF (stored orbitals or the
        stability analysis) belongs to the run, not to the surface.

        :param molecule:
            The molecule.
        :param derivative:
            The derivative order.
        :param run_lines:
            Lines of this run only (the orbital files).
        :param scf_extra:
            Keywords of this run's 'scf' block besides scf_settings.
        :param coordinates:
            Write the coordinates (see _common_lines).
        """

        lines = (self._common_lines(molecule, coordinates) + self._resource_lines() +
                 self._method_lines(molecule, derivative) + self._tail_lines(run_lines, scf_extra))

        return '\n'.join(lines) + '\n'

    # ------------------------------------------------------------------
    # states file and overlaps with the states of other runs
    # ------------------------------------------------------------------

    def _has_states(self):
        """
        Returns True if cusp can write the states of this driver to a states
        file and overlap them with those of other runs (MRSF so far).
        """

        return False

    def _states_settings(self):
        """
        Returns the checked states settings: the path of the states file to
        write (or None), the list of the reference files (empty: none) and the
        alignment ('fit' or 'none'). Without states_file and states_reference
        nothing is checked: (None, [], None).
        """

        references = self.states_reference
        if references is None:
            references = []
        elif isinstance(references, (str, os.PathLike)):
            references = [references]
        references = [Path(reference).expanduser().resolve() for reference in references]

        if self.states_file is None and not references:
            return None, [], None

        name = type(self).__name__
        assert_msg_critical(
            self._has_states(), f'{name}: states_file and states_reference are settings of CuspMrsfDriver only (cusp '
            'writes and overlaps the states of MRSF-TDDFT so far).')
        alignment = self.states_alignment
        assert_msg_critical(
            isinstance(alignment, str) and alignment.lower() in ('fit', 'none'),
            f"{name}: states_alignment must be the string 'fit' or 'none' (got {alignment!r}).")

        out = None if self.states_file is None else Path(self.states_file).expanduser().resolve()
        assert_msg_critical(out is None or out not in references,
                            f'{name}: states_file {out} is also one of the files of states_reference.')
        for reference in references:
            assert_msg_critical(reference.is_file(), f'{name}: the states file {reference} of states_reference does '
                                'not exist.')

        return out, references, alignment.lower()

    def _states_key(self):
        """
        Returns the part of the key of the result store that the states
        settings add: '' without them (the key is then the input text alone);
        else the file to write and every reference file with the sha256 of
        its content, so that stored overlaps are reused only for the same
        reference states.
        """

        out, references, alignment = self._states_settings()
        if out is None and not references:
            return ''

        lines = [] if out is None else [f'states_file {out}']
        for reference in references:
            lines.append(f'states_reference {reference} {self._file_hash(reference)}')
        if references:
            lines.append(f'states_alignment {alignment}')

        return '\n'.join(lines) + '\n'

    @staticmethod
    def _file_hash(path):
        """
        Returns the sha256 of the content of a file (hexadecimal).
        """

        return hashlib.sha256(Path(path).read_bytes()).hexdigest()

    def _states_file_kept(self, results):
        """
        Returns False if the driver is to write a states file and the file at
        states_file is not the one these stored results wrote: it is missing,
        or it was overwritten since (by the run of another geometry with the
        same states_file, or by another program). The stored results are then
        not enough, and the run is repeated. True otherwise.

        :param results:
            The stored results of the geometry.
        """

        if self.states_file is None:
            return True
        path = Path(self.states_file).expanduser()

        return path.is_file() and self._file_hash(path) == results.get('states_file_sha256')

    def _states_run_lines(self, run_dir):
        """
        Returns the states keywords of a run and puts copies of the reference
        files into the work directory (cusp reads them there: its list of
        files is separated by blanks, and the copies do not change during the
        run).

        :param run_dir:
            The work directory.
        """

        stale = [run_dir / self._states_out_name] + sorted(run_dir.glob(self._states_reference_pattern.format('*')))
        for path in stale:
            if path.exists():
                path.unlink()

        out, references, alignment = self._states_settings()
        lines = []
        if out is not None:
            lines.append(f'tddft_states_out  {self._states_out_name}')
        if references:
            names = []
            for position, reference in enumerate(references):
                names.append(self._states_reference_pattern.format(position))
                shutil.copyfile(reference, run_dir / names[-1])
            lines.append('tddft_states_reference  ' + ' '.join(names))
            lines.append(f'tddft_states_alignment  {alignment}')

        return lines

    def _collect_states(self, report, results, run_dir):
        """
        Reads the overlaps with the reference states from the report of a run
        into its results ('state_overlaps') and moves the states file the run
        wrote to states_file ('states_file', with 'states_file_sha256', the
        sha256 of its content); raises CuspRunFailure if the report or the
        file is missing. Nothing without states settings.

        'state_overlaps' is a list with one dict per reference file, in the
        order of states_reference:
            - 'reference': the path of the file as given, and
              'reference_sha256': the sha256 of the copy cusp read;
            - 'used', 'reason': False and why if the file does not fit the
              run (another basis, molecule or method) or cannot be read; the
              run itself is good;
            - 'reference_method', 'reference_energy';
            - 'alignment': cusp's report of the fit of the two geometries
              (mode, angle, rotation, the displacements before and after);
            - 'orbitals': 'open_shell_singular', 'doubly_occupied_min_singular'
              and 'reference_determinant', the overlap of the two reference
              determinants;
            - 'spins': {spin: {'reference_labels', 'labels', 'overlap'
              (array, rows the file's states, columns this run's roots),
              'reference_norms', 'norms'}}.

        :param report:
            The JSON report.
        :param results:
            The results of the run.
        :param run_dir:
            The work directory.
        """

        out, references, _ = self._states_settings()
        name = type(self).__name__

        if references:
            entries = report.get('state_overlaps')
            self._require(isinstance(entries, list) and len(entries) == len(references),
                          f'{name}: the cusp report has no state_overlaps for the {len(references)} file(s) of '
                          'states_reference (a cusp without tddft_states_reference?).')
            overlaps = []
            for position, (reference, entry) in enumerate(zip(references, entries)):
                # cusp names the copy in its work directory; the user knows the file by its own path
                reason = entry.get('reason')
                if isinstance(reason, str):
                    reason = reason.replace(self._states_reference_pattern.format(position), str(reference))
                copy = run_dir / self._states_reference_pattern.format(position)
                item = {'reference': str(reference),
                        'reference_sha256': self._file_hash(copy) if copy.is_file() else None,
                        'used': bool(entry.get('used', False)),
                        'reason': reason, 'reference_method': entry.get('reference_method'),
                        'reference_energy': entry.get('reference_energy'), 'alignment': entry.get('alignment'),
                        'orbitals': entry.get('orbitals'), 'spins': {}}
                for block in entry.get('spins') or []:
                    rows = list(block['reference_labels'])
                    columns = list(block['labels'])
                    item['spins'][block['spin']] = {
                        'reference_labels': rows,
                        'labels': columns,
                        'overlap': np.array(block['overlap'], dtype=float).reshape(len(rows), len(columns)),
                        'reference_norms': np.array(block['reference_norms'], dtype=float),
                        'norms': np.array(block['norms'], dtype=float),
                    }
                overlaps.append(item)
            results['state_overlaps'] = overlaps
            for position in range(len(references)):
                copy = run_dir / self._states_reference_pattern.format(position)
                if copy.exists():
                    copy.unlink()

        if out is not None:
            written = run_dir / self._states_out_name
            self._require(report.get('states_file') is not None and written.is_file(),
                          f'{name}: cusp wrote no states file (a cusp without tddft_states_out?).')
            out.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(written), str(out))
            results['states_file'] = str(out)
            results['states_file_sha256'] = self._file_hash(out)

    # ------------------------------------------------------------------
    # running cusp
    # ------------------------------------------------------------------

    def _program_path(self):
        """
        Returns the path of the cusp executable.
        """

        program = self.program
        if program is None:
            program = os.environ.get('CUSP')
        if program is None:
            program = shutil.which('cusp')

        assert_msg_critical(
            program is not None,
            f'{type(self).__name__}: cusp program not found; set the attribute program or the environment '
            'variable CUSP to the cusp executable.')

        program = str(Path(program).expanduser())
        assert_msg_critical(
            Path(program).is_file() and os.access(program, os.X_OK),
            f'{type(self).__name__}: {program} is not an executable file.')

        return program

    def _thread_count(self):
        """
        Returns the number of OpenMP threads of cusp.
        """

        if self.threads is not None:
            return int(self.threads)

        try:
            return max(1, int(os.environ.get('OMP_NUM_THREADS', '')))
        except ValueError:
            return max(1, os.cpu_count() or 1)

    def _get_run_dir(self):
        """
        Returns the work directory of this driver (created on first use).
        """

        if self._run_dir is None:
            if self.work_dir is not None:
                run_dir = Path(self.work_dir).expanduser()
                run_dir.mkdir(parents=True, exist_ok=True)
            else:
                base = Path.cwd() / 'cusp_runs'
                base.mkdir(parents=True, exist_ok=True)
                run_dir = Path(tempfile.mkdtemp(prefix='cusp_', dir=base))
            self._run_dir = run_dir.resolve()

        return self._run_dir

    @staticmethod
    def _aligned_max_displacements(olds, new):
        """
        Returns the largest displacement of an atom (bohr) between each of
        several geometries and a new one after the best proper rotation of the
        old geometry onto the new one about their centroids (Kabsch), as cusp
        aligns the orbital file's geometry before it turns the orbitals: the
        change of shape alone. Vectorized over the old geometries (the orbital
        store is searched at every run).

        :param olds:
            The old geometries, (n, natoms, 3).
        :param new:
            The new geometry, (natoms, 3).

        :return:
            The n displacements, an array.
        """

        p = np.array(olds, dtype=float)
        q = np.array(new, dtype=float)
        p = p - p.mean(axis=1, keepdims=True)
        q = q - q.mean(axis=0)
        u, _, vt = np.linalg.svd(np.einsum('nai,aj->nij', p, q))
        v = np.swapaxes(vt, 1, 2)
        ut = np.swapaxes(u, 1, 2)
        d = np.sign(np.linalg.det(v @ ut))
        d[d == 0.0] = 1.0
        # r = v diag(1, 1, d) u^T, the rotation that takes p onto q
        r = v @ (np.stack([np.ones_like(d), np.ones_like(d), d], axis=1)[:, :, None] * ut)
        aligned = p @ np.swapaxes(r, 1, 2)
        return np.max(np.linalg.norm(q[None] - aligned, axis=2), axis=1)

    @staticmethod
    def _aligned_max_displacement(old, new):
        """
        Returns the largest displacement of an atom (bohr) between two
        geometries after the best proper rotation of the first onto the second
        (see _aligned_max_displacements).

        :param old:
            The old geometry, (natoms, 3).
        :param new:
            The new geometry, (natoms, 3).
        """

        return float(CuspDriver._aligned_max_displacements([old], new)[0])

    def _orbital_system(self, molecule):
        """
        Returns what stored orbitals must share with a run to be its guess:
        atoms in order, charge, multiplicity of the reference, basis and SCF
        method (cusp checks the atoms, basis, SCF kind and occupations again
        and reports a file it does not use).

        :param molecule:
            The molecule.
        """

        return (tuple(molecule.get_labels()), int(molecule.get_charge()), int(self._reference_multiplicity(molecule)),
                str(self.basis).lower(), str(getattr(self, 'method', '')).lower())

    def _nearest_stored_orbitals(self, molecule):
        """
        Returns the stored orbitals of this system nearest to the molecule's
        geometry: (entry number, displacement in bohr after the best
        rotation), or (None, None) if none are stored.

        :param molecule:
            The molecule.
        """

        signature = self._orbital_system(molecule)
        run_dir = self._get_run_dir()
        numbers = [number for number, entry in self._orbital_store.items()
                   if entry['signature'] == signature and (run_dir / entry['file']).exists()]
        if not numbers:
            return None, None

        shifts = self._aligned_max_displacements([self._orbital_store[number]['coords'] for number in numbers],
                                                 molecule.get_coordinates_in_bohr())
        best = int(np.argmin(shifts))
        return numbers[best], float(shifts[best])

    def _orbital_guess(self, molecule):
        """
        Returns the start of the run's SCF: (entry number of the stored
        orbitals, None) to start from them, else (None, why not; for the
        output).

        :param molecule:
            The molecule.
        """

        if not self.orbital_guess:
            return None, 'orbital_guess off'
        if not self._orbital_store:
            return None, 'no stored orbitals'

        number, shift = self._nearest_stored_orbitals(molecule)
        if number is None:
            return None, 'no stored orbitals of this system or method'
        limit = self.orbital_guess_max_displacement
        if limit is not None and shift > float(limit):
            return None, f'nearest stored geometry {shift:.3f} bohr away (limit {float(limit):.3f})'

        return number, None

    def _store_orbitals(self, molecule, path):
        """
        Stores the orbitals a run wrote (moves the file): in place of the
        nearest stored entry of the system if its geometry is within
        orbital_store_separation, else as a new entry; drops the least
        recently used entries beyond orbital_store_size.

        :param molecule:
            The molecule of the run.
        :param path:
            The orbital file the run wrote.
        """

        run_dir = self._get_run_dir()
        number, shift = self._nearest_stored_orbitals(molecule)
        if number is None or shift > float(self.orbital_store_separation):
            number = self._next_orbital_entry
            self._next_orbital_entry += 1
            self._orbital_store[number] = {'file': self._orbitals_pattern.format(number)}

        entry = self._orbital_store[number]
        os.replace(path, run_dir / entry['file'])
        entry['signature'] = self._orbital_system(molecule)
        entry['coords'] = np.array(molecule.get_coordinates_in_bohr(), dtype=float)
        self._orbital_store.move_to_end(number)

        limit = self.orbital_store_size
        while limit is not None and len(self._orbital_store) > max(1, int(limit)):
            _, dropped = self._orbital_store.popitem(last=False)
            dropped_path = run_dir / dropped['file']
            if dropped_path.exists():
                dropped_path.unlink()

    def _run(self, molecule, derivative):
        """
        Runs cusp for the results of the target state: from the nearest stored
        orbitals if they fit (see _orbital_guess), and if that run fails once
        more from cusp's own guess (attribute retry). Stops the calculation if
        the last run fails.

        :param molecule:
            The molecule.
        :param derivative:
            The derivative order.
        """

        guess, reason = self._orbital_guess(molecule)
        if guess is None and self.orbital_guess and self._orbital_store:
            self.ostream.print_info(f'{self._driver_name}: SCF from cusp\'s own guess ({reason}).')
            self.ostream.flush()

        raise_failure = self._raises_run_failure()

        try:
            return self._run_once(molecule, derivative, guess)
        except CuspRunFailure as failure:
            if raise_failure and not (guess is not None and self.retry):
                raise
            assert_msg_critical(guess is not None and self.retry, str(failure))
            first_failure = str(failure)

        self.n_retries += 1
        self.ostream.print_warning(f'{self._driver_name}: the run from stored orbitals failed '
                                   f'({first_failure.splitlines()[0]}); repeated from cusp\'s own guess'
                                   f'{self._stability_note()}.')
        self.ostream.flush()
        try:
            results = self._run_once(molecule, derivative, None)
        except CuspRunFailure as failure:
            message = f'{failure}\n(the run from stored orbitals before it failed as well: {first_failure})'
            if raise_failure:
                raise CuspRunFailure(message) from failure
            assert_msg_critical(False, message)
        # for the quality record of the run (get_quality_record)
        results['retries'] = 1

        return results

    def _raises_run_failure(self):
        """
        Returns True if a run that fails for good raises CuspRunFailure
        (failure_mode 'raise'), False if it stops the calculation ('stop').
        """

        mode = self.failure_mode
        assert_msg_critical(mode in ('stop', 'raise'),
                            f"{type(self).__name__}: failure_mode must be 'stop' or 'raise' (got {mode!r}).")
        assert_msg_critical(mode == 'stop' or self.nodes == 1,
                            f"{type(self).__name__}: failure_mode 'raise' needs a single MPI rank (the results of a "
                            'run are broadcast from the master rank).')

        return mode == 'raise'

    def _stability_note(self):
        """
        Returns ' with stability <value>' if the driver writes the stability
        analysis to runs from cusp's own guess (an open-shell reference,
        attribute stability, no 'stability' in scf_settings), else ''.
        """

        scf_keys = {str(k).lower() for k in dict(self.scf_settings)}
        if self._stability_reference() and self.stability and 'stability' not in scf_keys:
            return f' with stability {self.stability}'
        return ''

    def _stability_wanted(self, derivative, from_orbitals):
        """
        Returns True if the run gets the stability analysis (see the module
        documentation): every run from cusp's own guess, and a run from stored
        orbitals without a Z-vector that fails at a saddle point (or every run
        with stability_scope 'always').

        :param derivative:
            The derivative order of the run.
        :param from_orbitals:
            The run starts from stored orbitals.
        """

        scope = str(self.stability_scope).lower()
        assert_msg_critical(scope in ('needed', 'always'),
                            f"{type(self).__name__}: stability_scope must be 'needed' or 'always' (got "
                            f"{self.stability_scope}).")
        if not self._stability_note():
            return False

        return not from_orbitals or scope == 'always' or not self._z_vector_finds_saddle(derivative)

    def _run_once(self, molecule, derivative, guess=None):
        """
        Runs cusp once and returns the results of the target state; raises
        CuspRunFailure if the run did not give them.

        :param molecule:
            The molecule.
        :param derivative:
            The derivative order.
        :param guess:
            The entry number of the stored orbitals the SCF starts from
            (scf_guess_file), or None: from cusp's own guess. The stability
            analysis of an open-shell reference as _stability_wanted decides.
        """

        program = self._program_path()
        run_dir = self._get_run_dir()

        from_orbitals = guess is not None
        inp = run_dir / 'cusp.inp'
        out = run_dir / 'cusp.out'
        jsn = run_dir / 'cusp.json'
        orbitals_out = run_dir / self._orbitals_out_name
        for path in (out, jsn, orbitals_out):
            if path.exists():
                path.unlink()

        run_lines = []
        scf_extra = {}
        if self.orbital_guess:
            run_lines.append(f'scf_orbitals_out  {orbitals_out.name}')
        guess_shift = None
        if from_orbitals:
            entry = self._orbital_store[guess]
            self._orbital_store.move_to_end(guess)
            guess_shift = self._aligned_max_displacement(entry['coords'], molecule.get_coordinates_in_bohr())
            run_lines.append(f'scf_guess_file    {entry["file"]}')
        if self._stability_wanted(derivative, from_orbitals):
            scf_extra['stability'] = self.stability
        # no line without states settings (states files that an earlier run left in the work directory are
        # removed, as its output and report above)
        run_lines.extend(self._states_run_lines(run_dir))
        inp.write_text(self._input_text(molecule, derivative, run_lines, scf_extra))

        cmd = [program, inp.name, '-t', str(self._thread_count()), '-o', out.name, f'--json={jsn.name}']
        if self.memory is not None:
            cmd += ['-m', str(self.memory)]

        env = dict(os.environ)
        env.setdefault('OMP_PLACES', 'cores')
        env.setdefault('OMP_PROC_BIND', 'close')
        env.update({str(k): str(v) for k, v in dict(self.environment).items()})

        start = tm.time()
        try:
            proc = subprocess.run(cmd, cwd=run_dir, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  text=True, timeout=self.timeout)
            returncode = proc.returncode
            stderr = proc.stderr
        except subprocess.TimeoutExpired:
            returncode = None
            stderr = f'timeout after {self.timeout} s'
        elapsed = tm.time() - start

        self.n_runs += 1
        self.wall_time += elapsed

        if self.keep_files:
            for path in (inp, out, jsn):
                if path.exists():
                    shutil.copyfile(path, run_dir / f'run_{self.n_runs}{path.suffix}')

        report = None
        if jsn.exists():
            try:
                with jsn.open() as fh:
                    report = json.load(fh)
            except (OSError, ValueError):
                report = None

        status = None if report is None else report.get('run', {}).get('status')
        if returncode != 0 or status != 'success':
            message = None if report is None else report.get('run', {}).get('message')
            if not message:
                tail = ''
                if out.exists():
                    tail = '\n'.join(out.read_text(errors='replace').splitlines()[-15:])
                message = (stderr.strip() + '\n' + tail).strip()
            raise CuspRunFailure(f'{type(self).__name__}: cusp run failed (exit code {returncode}, status {status}) '
                                 f'in {run_dir}:\n{message}')

        scf = report.get('scf')
        self._require(scf is not None and scf.get('converged', False),
                      f'{type(self).__name__}: the SCF did not converge (see {out}).')
        if from_orbitals:
            # a file cusp did not use leaves the SCF at its own guess without
            # the stability analysis: repeated with it (retry)
            guess_file = scf.get('guess_file') or {}
            why = guess_file.get('reason', 'no guess_file in the report: a cusp without scf_guess_file')
            self._require(guess_file.get('used', False),
                          f'{type(self).__name__}: cusp did not use the stored orbitals ({why}).')

        stability = scf.get('stability') or {}
        if stability.get('eigenvalues'):
            self.n_stability += 1
        unstable = bool(stability.get('unstable', False))
        if unstable:
            lowest = min(stability.get('eigenvalues') or [float('nan')])
            # from stored orbitals: repeated from cusp's own guess (retry);
            # from that guess the Z-vector check of a gradient decides, and an
            # energy is kept with a warning (its orbitals are not stored)
            self._require(
                not from_orbitals, f'{type(self).__name__}: the SCF from stored orbitals is an unstable solution '
                f'(lowest orbital Hessian eigenvalue {lowest:.3e} Eh, stability {self.stability}).')
            self.ostream.print_warning(f'{self._driver_name}: the SCF solution is unstable (lowest orbital Hessian '
                                       f'eigenvalue {lowest:.3e} Eh); see {out}.')
            self.ostream.flush()

        results = self._extract(report, derivative)
        results['derivative'] = derivative
        results['wall_time'] = elapsed
        results['scf_start'] = 'orbitals' if from_orbitals else 'guess'
        # the final SCF's iterations and those of the open-shell search's
        # candidates before it (an ROHF/ROKS from cusp's own guess)
        results['scf_iterations'] = (len(scf.get('iterations') or []) +
                                     int((scf.get('open_shell_search') or {}).get('iterations', 0)))
        results['scf_stability'] = scf.get('stability')
        if from_orbitals:
            results['orbital_rotation_angle'] = scf['guess_file'].get('rotation_angle')
            results['orbital_displacement'] = guess_shift

        natoms = molecule.number_of_atoms()
        if results.get('gradient') is not None:
            results['gradient'] = np.array(results['gradient'], dtype=float).reshape(natoms, 3)
        if results.get('hessian') is not None:
            results['hessian'] = np.array(results['hessian'], dtype=float).reshape(3 * natoms, 3 * natoms)
        # only with CuspMrsfDriver.gradient_states
        if results.get('state_gradients') is not None:
            results['state_gradients'] = {
                label: np.array(gradient, dtype=float).reshape(natoms, 3)
                for label, gradient in results['state_gradients'].items()
            }
        self._require(derivative < 1 or results.get('gradient') is not None,
                      f'{type(self).__name__}: no gradient in the cusp report ({jsn}).')
        self._require(derivative < 2 or results.get('hessian') is not None,
                      f'{type(self).__name__}: no Hessian in the cusp report ({jsn}).')
        # nothing without states settings
        self._collect_states(report, results, run_dir)

        # the run passed every check: its orbitals are stored as the guess of
        # later runs nearby, unless cusp reported the SCF unstable (a saddle
        # point would be carried on to runs without the stability analysis)
        if self.orbital_guess and orbitals_out.exists():
            if unstable:
                orbitals_out.unlink()
            else:
                self._store_orbitals(molecule, orbitals_out)

        if not self.ostream.is_muted:
            self.print_run(molecule, results)

        return results

    @staticmethod
    def _require(condition, message):
        """
        Raises CuspRunFailure with the message unless the condition holds (the
        checks of a run and its report).
        """

        if not condition:
            raise CuspRunFailure(message)

    def print_run(self, molecule, results):
        """
        Prints one line per cusp run.

        :param molecule:
            The molecule.
        :param results:
            The results dict.
        """

        kinds = {0: 'energy', 1: 'energy, gradient', 2: 'energy, gradient, Hessian'}
        start = 'own guess'
        if results.get('scf_start') == 'orbitals':
            start = f'stored orbitals {results.get("orbital_displacement") or 0.0:.3f} bohr away'
        stability = results.get('scf_stability')
        if stability and stability.get('eigenvalues'):
            start += f', stability {min(stability["eigenvalues"]):.2e}'
            if stability.get('followed_energies'):
                start += ' followed'
        self.ostream.print_info(f'{self._driver_name}: {self.get_method_label()}; {kinds[results["derivative"]]}; '
                                f'E = {results["energy"]:.10f} Eh; SCF {results.get("scf_iterations", 0)} it. from '
                                f'{start}; {results["wall_time"]:.2f} s')
        # only runs with gradient_states (CuspMrsfDriver)
        if results.get('state_gradients'):
            self.ostream.print_info(f'{self._driver_name}: gradients of {", ".join(results["state_gradients"])} in '
                                    'this run')
        # only runs with states_reference
        for entry in results.get('state_overlaps', []):
            line = f'{self._driver_name}: states of {Path(entry["reference"]).name}: '
            if entry['used']:
                line += f'overlap of the reference determinants {entry["orbitals"]["reference_determinant"]:.6f}'
            else:
                line += f'not used ({entry["reason"]})'
            self.ostream.print_info(line)
        self.ostream.flush()

    # ------------------------------------------------------------------
    # helpers for the report
    # ------------------------------------------------------------------

    @staticmethod
    def _section(report, key, path):
        """
        Returns a required section of the JSON report.
        """

        section = report.get(key)
        CuspDriver._require(section is not None, f'CuspDriver: no section {key!r} in the cusp report ({path}).')

        return section

    @staticmethod
    def _dipole_gradient(section):
        """
        Returns the dipole derivatives (3, 3 natoms) of a Hessian section, or
        None.
        """

        if section is None or section.get('dipole_derivatives') is None:
            return None

        return np.array(section['dipole_derivatives'], dtype=float).T.copy()


class CuspTddftDriver(CuspDriver):
    """
    cusp ground state (RHF, RKS, UHF, UKS) and TD-DFT / TDA excited states.

    State 0 is the SCF ground state (no excitations are solved); state n >= 1
    is the n-th excited state of spin `spin` (analytic gradients by the
    Furche-Ahlrichs Lagrangian, analytic Hessians by the 2n+1 rule).

    Instance variables (besides those of CuspDriver)
        - method: 'rks' (default), 'rhf', 'uks' or 'uhf'.
        - functional: Libxc functional name of cusp (default 'pbe0'; ignored
          for rhf/uhf).
        - dispersion: None (default) or 'd4' (needs a cusp built with dftd4).
        - tda: Tamm-Dancoff approximation. Default True.
        - spin: 'singlet' (default) or 'triplet' (excited states).
        - nstates: Excited states solved for state >= 1 (at least state).
          Default 3.
        - state: 0 for the ground state, n >= 1 for the n-th excited state.
    """

    _driver_name = 'CUSP TD-DFT Driver'

    def __init__(self, comm=None, ostream=None):
        """
        Initializes the cusp TD-DFT driver.
        """

        super().__init__(comm, ostream)

        self.method = 'rks'
        self.functional = 'pbe0'
        self.dispersion = None
        self.tda = True
        self.spin = 'singlet'
        self.nstates = 3

    def _is_kohn_sham(self):

        return str(self.method).lower() in ('rks', 'uks')

    def get_method_label(self):

        method = str(self.method).lower()
        label = f'cusp {method}'
        if self._is_kohn_sham():
            label += f'/{self.functional}'
        if self.dispersion:
            label += f'-{self.dispersion}'
        label += f'/{self.basis}'
        if self._is_kohn_sham():
            label += f' grid {self.grid}'
        if int(self.state) == 0:
            label += ', ground state'
        else:
            label += f', {"TDA" if self.tda else "TD-DFT"} {self.spin} state {int(self.state)}'

        return label

    def _method_lines(self, molecule, derivative):

        method = str(self.method).lower()
        assert_msg_critical(method in ('rhf', 'rks', 'uhf', 'uks'),
                            f'CuspTddftDriver: method must be rhf, rks, uhf or uks (got {self.method}).')
        state = int(self.state)
        assert_msg_critical(state >= 0, 'CuspTddftDriver: state must be >= 0.')
        assert_msg_critical(self.spin in ('singlet', 'triplet'),
                            "CuspTddftDriver: spin must be 'singlet' or 'triplet'.")

        lines = [f'method        {method}']
        if self._is_kohn_sham():
            lines.append(f'functional    {self.functional}')
            if self.grid is not None:
                lines.append(f'grid          {int(self.grid)}')
        if self.dispersion:
            lines.append(f'dispersion    {self.dispersion}')

        if state == 0:
            if derivative >= 1:
                lines.append('molecular_gradient  yes')
            if derivative >= 2:
                lines.append('molecular_hessian   yes')
        else:
            lines.append(f'tddft         {self.spin}')
            lines.append(f'tddft_tda     {self._yes_no(self.tda)}')
            lines.append(f'tddft_states  {max(int(self.nstates), state)}')
            if derivative >= 1:
                lines.append(f'tddft_gradient  {state}')
            if derivative >= 2:
                lines.append('tddft_hessian   analytic')

        return lines

    def _z_vector_finds_saddle(self, derivative):

        # an excited-state gradient (and the Hessian, which contains it) solves the Z-vector of the unrestricted
        # orbital Hessian A + B, the operator of the UHF/UKS stability analysis; the ground-state SCF gradient
        # solves none (its Hessian's CPHF is not checked by the driver)
        return int(self.state) >= 1 and derivative >= 1 and self._z_vector_by_conjugate_gradients()

    def _extract(self, report, derivative):

        state = int(self.state)
        results = {'energy': None, 'gradient': None, 'hessian': None, 'dipole_gradient': None,
                   'scf_energy': float(report['scf']['energy']), 'excitation_energies': None}

        tddft = report.get('tddft')
        if tddft is not None:
            for spin in tddft.get('spins', []):
                if spin.get('spin') == self.spin:
                    self._require(spin.get('converged', True),
                                  f'CuspTddftDriver: the {self.spin} excitations did not converge.')
                    results['excitation_energies'] = [float(s['energy']) for s in spin['states']]

        if state == 0:
            results['energy'] = results['scf_energy']
            if derivative >= 1:
                results['gradient'] = self._section(report, 'gradient', 'gradient')['total']
            if derivative >= 2:
                hessian = self._section(report, 'hessian', 'hessian')
                results['hessian'] = hessian['total']
                results['dipole_gradient'] = self._dipole_gradient(hessian)
            return results

        if derivative == 0:
            excitations = results['excitation_energies']
            self._require(excitations is not None and len(excitations) >= state,
                          f'CuspTddftDriver: {self.spin} state {state} not in the cusp report.')
            results['energy'] = results['scf_energy'] + excitations[state - 1]
            return results

        grad = self._section(report, 'tddft_gradient', 'tddft_gradient')
        self._require(
            int(grad.get('state', -1)) == state and grad.get('spin') == self.spin,
            f'CuspTddftDriver: the cusp gradient is of {grad.get("spin")} state {grad.get("state")}, '
            f'not of {self.spin} state {state}.')
        self._require(grad.get('z_vector_converged', True), 'CuspTddftDriver: the Z-vector did not converge.')
        results['energy'] = float(grad['total_energy'])
        results['gradient'] = grad['total']
        if derivative >= 2:
            hessian = self._section(report, 'tddft_hessian', 'tddft_hessian')
            results['hessian'] = hessian['total']
            results['dipole_gradient'] = self._dipole_gradient(hessian)

        return results


class CuspMrsfDriver(CuspDriver):
    """
    cusp MRSF-TDDFT (mixed-reference spin-flip TD-DFT, Tamm-Dancoff) from a
    high-spin triplet ROKS (or ROHF) reference. The molecule is the closed
    shell of the target states (multiplicity 1); the input's reference has
    multiplicity 3.

    State numbering: spin 'singlet' gives S0 (state 0, the ground state),
    S1 (state 1), ...; spin 'triplet' gives T1 (state 0), T2 (state 1), ...

    Instance variables (besides those of CuspDriver)
        - method: 'roks' (default) or 'rohf'.
        - functional: Default 'bhhlyp' (ignored for rohf).
        - spin: 'singlet' (default) or 'triplet'.
        - nstates: Roots of the spin solved (S0 counts among the singlets).
          Default 3.
        - state: The state index (see above). Default 0 (S0).
        - gradient_states: State indices of the driver's spin (numbered as
          state) whose gradients a gradient run (derivative 1) computes
          besides that of state, all in one cusp run (needs a cusp with
          several states in ``tddft_gradient``; see the module
          documentation). The results then hold 'state_gradients' {label:
          (natoms, 3) array}; 'energy' and 'gradient' stay those of state.
          A Hessian run (derivative 2) computes the gradient of state only
          (cusp's Hessian is of one state): its 'state_gradients' holds that
          one. Default None: one gradient, no 'state_gradients'.
        - both_spins: Solve the singlet and the triplet roots in every run
          (``tddft_spin both``; nstates roots of each): 'state_energies',
          'state_spin_squares' and the quality record (triplet_gap_12) then
          hold both spins. The target state stays of spin. Default False:
          the roots of spin only.
    """

    _driver_name = 'CUSP MRSF Driver'

    def __init__(self, comm=None, ostream=None):
        """
        Initializes the cusp MRSF-TDDFT driver.
        """

        super().__init__(comm, ostream)

        self.method = 'roks'
        self.functional = 'bhhlyp'
        self.dispersion = None
        self.spin = 'singlet'
        self.nstates = 3
        # several gradients in one run, and both spins' roots (off)
        self.gradient_states = None
        self.both_spins = False

    def state_label(self):
        """
        Returns cusp's label of the target state ('S0', 'S1', 'T1', ...).
        """

        return self._label_of(self.state)

    def _label_of(self, state):
        """
        Returns cusp's label of a state of the driver's spin ('S0', 'S1', 'T1',
        ...; numbered as the attribute state).
        """

        state = int(state)
        if self.spin == 'singlet':
            return f'S{state}'
        return f'T{state + 1}'

    def _gradient_state_numbers(self):
        """
        Returns the states of gradient_states and the target state, each once,
        in energy order (state indices), or None without gradient_states.
        """

        if self.gradient_states is None:
            return None
        states = self.gradient_states
        if isinstance(states, (int, np.integer)):
            states = [states]
        states = list(states)
        assert_msg_critical(
            all(isinstance(k, (int, np.integer)) and int(k) >= 0 for k in states),
            f'CuspMrsfDriver: gradient_states must be state indices >= 0 of the spin {self.spin} (got '
            f'{self.gradient_states}).')

        return sorted({int(self.state)} | {int(k) for k in states})

    def _gradient_labels(self, derivative):
        """
        Returns the labels of the states whose gradients a run of this
        derivative order gives under gradient_states: of a gradient run
        (derivative 1) the target state and those of gradient_states, in
        energy order; of a Hessian run the target state only (cusp's Hessian
        is of one state). None without gradient_states or for an energy.

        :param derivative:
            The derivative order.
        """

        numbers = self._gradient_state_numbers()
        if numbers is None or derivative < 1:
            return None
        if derivative >= 2:
            return [self.state_label()]

        return [self._label_of(k) for k in numbers]

    def _stored_results_complete(self, results, derivative):

        # with gradient_states: stored results of the same input serve a request only if they hold every gradient it
        # asks for (a Hessian run holds that of the target state only)
        labels = self._gradient_labels(derivative)
        if labels is None:
            return True
        stored = results.get('state_gradients') or {}

        return all(label in stored for label in labels)

    def is_ground_state(self):

        return self.spin == 'singlet' and int(self.state) == 0

    def _has_states(self):

        return True

    def get_state_overlaps(self, reference=0):
        """
        Returns the overlaps of the roots of the last run with the states of
        one of its reference files, for the spin of the driver, as the
        StateOverlaps that immanifold.StateTracker assigns: matrix[i, j] =
        <state i of the file|root j of this run>, signed, with the overlap of
        the two reference determinants ('open_shell_singular',
        'doubly_occupied_min_singular', 'reference_determinant').

        Each run fixes the signs of its states for itself: a diagonal element
        near -1 for the same state is normal. Nothing is reordered or
        rephased here.

        :param reference:
            The position of the file in states_reference.

        :return:
            The StateOverlaps.
        """

        results = self._results
        assert_msg_critical(results is not None and 'state_overlaps' in results,
                            'CuspMrsfDriver.get_state_overlaps: the last run has no state overlaps (set '
                            'states_reference before compute).')
        entries = results['state_overlaps']
        assert_msg_critical(0 <= int(reference) < len(entries),
                            f'CuspMrsfDriver.get_state_overlaps: the last run has {len(entries)} reference file(s).')
        entry = entries[int(reference)]
        assert_msg_critical(entry['used'], f'CuspMrsfDriver.get_state_overlaps: cusp did not use the states of '
                            f'{entry["reference"]}: {entry["reason"]}.')
        assert_msg_critical(self.spin in entry['spins'],
                            f'CuspMrsfDriver.get_state_overlaps: {entry["reference"]} has no {self.spin} states (it '
                            f'has: {sorted(entry["spins"])}).')
        block = entry['spins'][self.spin]

        return StateOverlaps(entry['reference'], block['reference_labels'], block['labels'], block['overlap'],
                             reference_identity=entry['orbitals'])

    def get_quality_record(self, tracking=None, reference=0):
        """
        Returns the quality record of the last run (immanifold.QualityRecord)
        with what the run reports: the energies of all roots and their gaps,
        <S^2> of the states, the start of the SCF, the lowest eigenvalue of
        the stability analysis if it ran, the convergence flags, and with a
        reference file the overlap of the two reference determinants.

        <S^2> (s_squared): with a tracking, of the root assigned to each
        state; without one, of every root under its own label (no assignment:
        each root is the state of its label).

        The convergence flags are True because the driver requires them of
        the report: a run whose SCF, states or Z-vector did not converge
        raises and gives no results.

        :param tracking:
            The TrackingResult of immanifold.StateTracker.assign for the
            overlaps of the run, or None. With it the record gets the
            assigned roots, their overlaps, the captured norms and the flags.
        :param reference:
            The position in states_reference of the file the tracking
            belongs to.

        :return:
            The QualityRecord.
        """

        results = self._results
        assert_msg_critical(results is not None, 'CuspMrsfDriver.get_quality_record: no run yet.')

        record = QualityRecord()
        root_energies = {}
        root_labels = {}
        for spin, letter in (('singlet', 'S'), ('triplet', 'T')):
            numbered = sorted((int(label[1:]), label, energy) for label, energy in results['state_energies'].items()
                              if label.startswith(letter))
            if numbered:
                root_energies[spin] = [energy for _, _, energy in numbered]
                root_labels[spin] = [label for _, label, _ in numbered]
        record.set_root_energies(root_energies)

        record.guess_source = results.get('scf_start')
        record.orbital_displacement = results.get('orbital_displacement')
        record.retries = int(results.get('retries', 0))
        eigenvalues = (results.get('scf_stability') or {}).get('eigenvalues')
        if eigenvalues:
            record.stability_eigenvalue = float(min(eigenvalues))
        # required of the report: a run whose SCF, states or Z-vector did not converge gives no results
        # (_run_once, _extract)
        record.converged = {'scf': True, 'response': True,
                            'z_vector': True if results.get('gradient') is not None else None}

        if 'state_overlaps' in results:
            entry = results['state_overlaps'][int(reference)]
            record.reference_identity = dict(entry['orbitals'] or {})
            record.reference_point = entry['reference']
        spin_squares = results.get('state_spin_squares') or {}
        if tracking is not None:
            tracking.fill(record, record.reference_point)
            # the tracking is of the overlaps of the driver's spin: its root k is the k-th label of that spin
            labels = root_labels.get(self.spin, [])
            record.s_squared = {
                state: spin_squares[labels[root]]
                for state, root in record.roots.items()
                if root is not None and root < len(labels) and labels[root] in spin_squares
            }
        else:
            record.s_squared = dict(spin_squares)

        return record

    def _is_kohn_sham(self):

        return str(self.method).lower() == 'roks'

    def get_method_label(self):

        return self.get_level_label() + f', {self.state_label()}'

    def get_level_label(self):
        """
        Returns the label of the electronic-structure level without the target
        state ('cusp mrsf roks/bhhlyp/def2-svp grid 4'): the method label of
        the manifold of a database (immanifold.ElectronicManifold), whose
        states are named separately.
        """

        label = f'cusp mrsf {str(self.method).lower()}'
        if self._is_kohn_sham():
            label += f'/{self.functional}'
        if self.dispersion:
            label += f'-{self.dispersion}'
        label += f'/{self.basis}'
        if self._is_kohn_sham():
            label += f' grid {self.grid}'

        return label

    def _z_vector_finds_saddle(self, derivative):

        # every MRSF gradient (and Hessian, which contains it) solves the Z-vector of the ROHF orbital Hessian A, the
        # operator of the ROHF/ROKS stability analysis (ethanol: its sign decided the Z-vector at 123 of 123
        # geometries)
        return derivative >= 1 and self._z_vector_by_conjugate_gradients()

    def _reference_multiplicity(self, molecule):

        assert_msg_critical(
            molecule.get_multiplicity() == 1,
            'CuspMrsfDriver: the molecule must be a singlet (multiplicity 1); MRSF-TDDFT runs from its high-spin '
            'triplet reference.')

        return 3

    def _method_lines(self, molecule, derivative):

        method = str(self.method).lower()
        assert_msg_critical(method in ('roks', 'rohf'),
                            f'CuspMrsfDriver: method must be roks or rohf (got {self.method}).')
        assert_msg_critical(self.spin in ('singlet', 'triplet'), "CuspMrsfDriver: spin must be 'singlet' or 'triplet'.")
        state = int(self.state)
        assert_msg_critical(state >= 0, 'CuspMrsfDriver: state must be >= 0.')

        lines = [f'method        {method}']
        if self._is_kohn_sham():
            lines.append(f'functional    {self.functional}')
            if self.grid is not None:
                lines.append(f'grid          {int(self.grid)}')
        if self.dispersion:
            lines.append(f'dispersion    {self.dispersion}')

        numbers = self._gradient_state_numbers()
        highest = max(numbers) if numbers else state
        labels = self._gradient_labels(derivative)

        lines.append('tddft         mrsf')
        # both_spins: the singlets and the triplets (each nstates roots); the target state stays of spin
        lines.append(f'tddft_spin    {"both" if self.both_spins else self.spin}')
        lines.append(f'tddft_states  {max(int(self.nstates), state + 1, highest + 1)}')
        if labels is not None and len(labels) > 1:
            # gradient_states: several states of the spin in one run (cusp C2: one Z-vector of all)
            lines.append(f'tddft_gradient  {" ".join(labels)}')
        elif derivative >= 1:
            lines.append(f'tddft_gradient  {self.state_label()}')
        if derivative >= 2:
            lines.append('tddft_hessian   analytic')

        return lines

    def _extract(self, report, derivative):

        label = self.state_label()
        mrsf = self._section(report, 'mrsf', 'mrsf')

        results = {'energy': None, 'gradient': None, 'hessian': None, 'dipole_gradient': None,
                   'reference_energy': float(mrsf['reference_energy']), 'state_energies': {},
                   'state_spin_squares': {}}

        for spin in mrsf.get('spins', []):
            self._require(spin.get('converged', True),
                          f'CuspMrsfDriver: the MRSF {spin.get("spin")} states did not converge.')
            for st in spin.get('states', []):
                results['state_energies'][st['label']] = float(st['total_energy'])
                # <S^2> of the state (the MRSF singlets are not exact spin eigenfunctions), for the quality record
                if st.get('spin_square') is not None:
                    results['state_spin_squares'][st['label']] = float(st['spin_square'])

        if derivative == 0:
            self._require(label in results['state_energies'],
                          f'CuspMrsfDriver: state {label} not in the cusp report.')
            results['energy'] = results['state_energies'][label]
            return results

        labels = self._gradient_labels(derivative)
        if labels is not None and len(labels) > 1:
            # gradient_states: cusp's list 'tddft_gradients', one entry per state ('tddft_gradient' is then null)
            entries = self._section(report, 'tddft_gradients', 'tddft_gradients')
            by_label = {entry.get('label'): entry for entry in entries}
            for name in labels:
                self._require(name in by_label, f'CuspMrsfDriver: no gradient of {name} in the cusp report.')
                self._require(by_label[name].get('z_vector_converged', True),
                              f'CuspMrsfDriver: the Z-vector of {name} did not converge.')
            grad = by_label[label]
            results['state_gradients'] = {name: by_label[name]['total'] for name in labels}
        else:
            grad = self._section(report, 'tddft_gradient', 'tddft_gradient')
            self._require(grad.get('label') == label,
                          f'CuspMrsfDriver: the cusp gradient is of {grad.get("label")}, not of {label}.')
            self._require(grad.get('z_vector_converged', True), 'CuspMrsfDriver: the Z-vector did not converge.')
            if labels is not None:
                results['state_gradients'] = {label: grad['total']}
        results['energy'] = float(grad['total_energy'])
        results['gradient'] = grad['total']
        if derivative >= 2:
            hessian = self._section(report, 'tddft_hessian', 'tddft_hessian')
            results['hessian'] = hessian['total']
            results['dipole_gradient'] = self._dipole_gradient(hessian)

        return results


class CuspCasscfDriver(CuspDriver):
    """
    cusp CASSCF and state-averaged CASSCF (RI-JK), analytic gradients and
    Hessians of one state of the average (Z-vector of the SA-CASSCF Hessian).

    The SCF of a run starts from the stored SCF orbitals of the nearest
    earlier geometry (attribute orbital_guess), which keeps the RHF/ROHF
    solution the same along the
    geometries and saves SCF iterations; the CASSCF itself still starts from
    that SCF's orbitals (its own orbitals are not carried over), and the
    active orbitals are chosen anew at every geometry (by number with
    `orbitals`, else the highest occupied and lowest virtual ones). Check that
    the active space stays the same along the sampled geometries. No
    stability analysis is requested for the SCF (it is only the start).

    Instance variables (besides those of CuspDriver)
        - method: 'rhf' (default) or 'rohf', the start orbitals.
        - active: (electrons, orbitals) of the active space. Required.
        - orbitals: 1-based numbers of the active orbitals (mcscf_orbitals),
          or None (default).
        - nstates: Roots in the state average (mcscf_states). Default 1.
        - weights: Weights of the average (mcscf_weights), or None (equal).
        - multiplicity: Spin multiplicity of the CASSCF states
          (mcscf_multiplicity), or None (that of the molecule).
        - hessian_type: 'analytic' (default) or 'numerical' (mcscf_hessian).
        - state: 0-based root of the average (0: the lowest).
    """

    _driver_name = 'CUSP CASSCF Driver'

    def __init__(self, comm=None, ostream=None):
        """
        Initializes the cusp CASSCF driver.
        """

        super().__init__(comm, ostream)

        self.method = 'rhf'
        self.active = None
        self.orbitals = None
        self.nstates = 1
        self.weights = None
        self.multiplicity = None
        self.hessian_type = 'analytic'

    def _stability_reference(self):

        # the SCF is only the start of the CASSCF
        return False

    def get_method_label(self):

        ne, no = (self.active if self.active is not None else ('?', '?'))
        label = f'cusp casscf({ne},{no})'
        if int(self.nstates) > 1:
            label = f'cusp sa{int(self.nstates)}-casscf({ne},{no})'

        return label + f'/{self.basis}, root {int(self.state)}'

    def _method_lines(self, molecule, derivative):

        method = str(self.method).lower()
        assert_msg_critical(method in ('rhf', 'rohf'),
                            f'CuspCasscfDriver: method must be rhf or rohf (got {self.method}).')
        assert_msg_critical(self.active is not None and len(self.active) == 2,
                            'CuspCasscfDriver: set active = (electrons, orbitals).')
        nstates = int(self.nstates)
        state = int(self.state)
        assert_msg_critical(0 <= state < nstates,
                            f'CuspCasscfDriver: state {state} is not a root of the average of {nstates} states.')
        assert_msg_critical(self.hessian_type in ('analytic', 'numerical'),
                            "CuspCasscfDriver: hessian_type must be 'analytic' or 'numerical'.")

        lines = [f'method        {method}']
        lines.append('mcscf         casscf')
        lines.append(f'mcscf_active  {int(self.active[0])} {int(self.active[1])}')
        if self.orbitals is not None:
            lines.append(f'mcscf_orbitals  {self._format_value(list(self.orbitals))}')
        if self.multiplicity is not None:
            lines.append(f'mcscf_multiplicity  {int(self.multiplicity)}')
        lines.append(f'mcscf_states  {nstates}')
        if self.weights is not None:
            lines.append(f'mcscf_weights  {self._format_value(list(self.weights))}')
        lines.append('mcscf_symmetry  none')
        if derivative >= 1:
            if nstates > 1:
                lines.append(f'mcscf_gradient_state  {state + 1}')
            lines.append('molecular_gradient  yes')
        if derivative >= 2:
            lines.append('molecular_hessian   yes')
            lines.append(f'mcscf_hessian       {self.hessian_type}')

        return lines

    def _extract(self, report, derivative):

        state = int(self.state)
        nstates = int(self.nstates)
        mcscf = self._section(report, 'mcscf', 'mcscf')
        self._require(mcscf.get('converged', False), 'CuspCasscfDriver: the CASSCF did not converge.')

        state_energies = [float(s['energy']) for s in mcscf['states']]
        self._require(len(state_energies) > state, f'CuspCasscfDriver: root {state} not in the cusp report.')

        results = {'energy': state_energies[state], 'gradient': None, 'hessian': None, 'dipole_gradient': None,
                   'state_energies': state_energies, 'average_energy': float(mcscf['energy']),
                   'natural_occupations': mcscf.get('natural_occupations')}

        if derivative >= 1:
            grad = self._section(report, 'gradient', 'gradient')
            self._require(
                str(grad.get('wave_function', '')).upper().startswith('CASSCF'),
                f'CuspCasscfDriver: the cusp gradient is of {grad.get("wave_function")}, not of the CASSCF.')
            if nstates > 1:
                self._require(
                    int(grad.get('state', 0)) == state + 1,
                    f'CuspCasscfDriver: the cusp gradient is of state {grad.get("state")} (1-based), not of root '
                    f'{state}.')
            results['gradient'] = grad['total']
        if derivative >= 2:
            hessian = self._section(report, 'hessian', 'hessian')
            results['hessian'] = hessian['total']
            results['dipole_gradient'] = self._dipole_gradient(hessian)

        return results


class CuspCcDriver(CuspDriver):
    """
    cusp coupled-cluster ground state with density-fitted integrals, from
    RHF (UHF for CC2).

    - model 'cc2' (RI-CC2): energy, analytic gradient (relaxed density,
      Z-vector) and Hessian (analytic for RHF, cc2_hessian; 'numerical':
      central differences of the analytic gradient, also for UHF).
    - models 'ccsd', 'ccsd(t)', 'cc3' (RI-CCSD, RI-CCSD(T), RI-CC3): energies
      only. cusp has no derivatives of them; this driver refuses gradient and
      Hessian requests (cusp itself would return the SCF gradient), and so
      the MSI construction cannot use them as its QM driver.

    Instance variables (besides those of CuspDriver)
        - model: 'cc2' (default), 'ccsd', 'ccsd(t)' or 'cc3'.
        - method: 'rhf' (default) or 'uhf' (CC2 only).
        - frozen_core: Leave out the core orbitals. Default True.
        - hessian_type: 'analytic' (default, RHF) or 'numerical' (CC2).
        - state: 0 (the ground state; cusp has no CC2 excited-state
          gradients).
    """

    _driver_name = 'CUSP CC Driver'

    _models = ('cc2', 'ccsd', 'ccsd(t)', 'cc3')

    def __init__(self, comm=None, ostream=None):
        """
        Initializes the cusp coupled-cluster driver.
        """

        super().__init__(comm, ostream)

        self.model = 'cc2'
        self.method = 'rhf'
        self.frozen_core = True
        self.hessian_type = 'analytic'

    def max_derivative(self):

        return 2 if str(self.model).lower() == 'cc2' else 0

    def get_method_label(self):

        model = str(self.model).lower()
        label = f'cusp ri-{model}'
        if self.frozen_core:
            label += ' (fc)'
        label += f'/{self.basis} from {str(self.method).lower()}, ground state'

        return label

    def _method_lines(self, molecule, derivative):

        model = str(self.model).lower()
        method = str(self.method).lower()
        assert_msg_critical(model in self._models,
                            f'CuspCcDriver: model must be one of {", ".join(self._models)} (got {self.model}).')
        assert_msg_critical(method == 'rhf' or (method == 'uhf' and model == 'cc2'),
                            f'CuspCcDriver: method must be rhf (or uhf for cc2), got {self.method}.')
        assert_msg_critical(int(self.state) == 0, 'CuspCcDriver: only the ground state (state 0) is supported.')
        assert_msg_critical(self.hessian_type in ('analytic', 'numerical'),
                            "CuspCcDriver: hessian_type must be 'analytic' or 'numerical'.")

        lines = [f'method        {method}']
        if model == 'cc2':
            lines.append('cc2           ri')
        else:
            lines.append('cc            ri')
            lines.append(f'cc_model      {model}')
        lines.append(f'frozen_core   {self._yes_no(self.frozen_core)}')
        if derivative >= 1:
            lines.append('molecular_gradient  yes')
        if derivative >= 2:
            lines.append('molecular_hessian   yes')
            lines.append(f'cc2_hessian         {self.hessian_type}')

        return lines

    def _extract(self, report, derivative):

        model = str(self.model).lower()
        if model == 'cc2':
            cc = self._section(report, 'cc2', 'cc2')
        else:
            cc = self._section(report, 'cc', 'cc')
            self._require(str(cc.get('model', '')).lower() == model,
                          f'CuspCcDriver: the cusp report is of {cc.get("model")}, not of {model}.')
        self._require(cc.get('converged', False), f'CuspCcDriver: the {model} amplitudes did not converge.')

        results = {'energy': float(cc['total_energy']), 'gradient': None, 'hessian': None, 'dipole_gradient': None,
                   'reference_energy': float(cc['reference_energy']),
                   'correlation_energy': cc.get('correlation_energy'), 't1_diagnostic': cc.get('t1_diagnostic')}

        if derivative >= 1:
            grad = self._section(report, 'gradient', 'gradient')
            correlation = grad.get('correlation')
            # without its correlation part the gradient is the SCF's
            self._require(
                correlation is not None and 'CC2' in str(correlation.get('method', '')).upper(),
                'CuspCcDriver: the cusp gradient has no CC2 correlation part (the SCF gradient).')
            results['gradient'] = grad['total']
        if derivative >= 2:
            hessian = self._section(report, 'hessian', 'hessian')
            self._require('cc2' in str(hessian.get('method', '')).lower(),
                          f'CuspCcDriver: the cusp Hessian is of {hessian.get("method")}, not of CC2.')
            results['hessian'] = hessian['total']
            results['dipole_gradient'] = self._dipole_gradient(hessian)

        return results


class CuspGradientDriver(GradientDriver):
    """
    Analytic gradient of the target state of a cusp energy driver.

    :param cusp_drv:
        The cusp energy driver (CuspTddftDriver, CuspMrsfDriver or
        CuspCasscfDriver).

    Instance variables
        - flag: The driver flag.
    """

    def __init__(self, cusp_drv):
        """
        Initializes the cusp gradient driver.
        """

        super().__init__(cusp_drv.comm, cusp_drv.ostream)

        self.cusp_driver = cusp_drv
        self.flag = 'CUSP Gradient Driver'

    def compute(self, molecule, *args):
        """
        Computes the gradient (one cusp run with the energy, or the last run
        at this geometry).

        :param molecule:
            The molecule.
        :param args:
            Not used (the arguments of SCF gradient drivers).
        """

        self.print_header()

        results = self.cusp_driver.compute(molecule, derivative=1)
        self.gradient = np.array(results['gradient'], dtype=float)

        self.print_geometry(molecule)
        self.print_gradient(molecule)

        self.ostream.print_blank()
        self.ostream.flush()

    def compute_energy(self, molecule, *args):
        """
        Computes the energy. The gradient is computed in the same run, so
        that the gradient call that follows in an optimization step needs no
        second cusp run.

        :param molecule:
            The molecule.
        :param args:
            Not used.

        :return:
            The energy.
        """

        return self.cusp_driver.compute(molecule, derivative=1)['energy']


class CuspHessianDriver(HessianDriver):
    """
    Analytic Hessian of the target state of a cusp energy driver.

    :param cusp_drv:
        The cusp energy driver.

    Instance variables
        - flag: The driver flag.
        - elec_energy: The energy of the state at the Hessian's geometry.
    """

    def __init__(self, cusp_drv):
        """
        Initializes the cusp Hessian driver.
        """

        super().__init__(cusp_drv.comm, cusp_drv.ostream)

        self.cusp_driver = cusp_drv
        self.flag = 'CUSP Hessian Driver'
        self.numerical = False
        self.elec_energy = None

    def update_settings(self, method_dict, hess_dict=None, cphf_dict=None):
        """
        Updates settings (the cusp settings are attributes of the energy
        driver).

        :param method_dict:
            The input dictionary of method settings group.
        :param hess_dict:
            The input dictionary of Hessian settings group.
        :param cphf_dict:
            Not used.
        """

        super().update_settings(method_dict, hess_dict)

    def compute(self, molecule, *args):
        """
        Computes the Hessian (one cusp run with energy and gradient).

        :param molecule:
            The molecule.
        :param args:
            Not used (the arguments of SCF Hessian drivers).
        """

        self.print_header()

        start_time = tm.time()

        results = self.cusp_driver.compute(molecule, derivative=2)
        self.hessian = np.array(results['hessian'], dtype=float)
        self.elec_energy = results['energy']
        if results.get('dipole_gradient') is not None:
            self.dipole_gradient = np.array(results['dipole_gradient'], dtype=float)

        if self.do_print_hessian:
            self.print_geometry(molecule)
            self.ostream.print_blank()
            self.print_hessian(molecule)

        valstr = '*** Time spent in Hessian calculation: '
        valstr += '{:.2f} sec ***'.format(tm.time() - start_time)
        self.ostream.print_header(valstr)
        self.ostream.print_blank()
        self.ostream.flush()
