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

from mpi4py import MPI
from contextlib import contextmanager
from pathlib import Path
import numpy as np
import time
import sys
import gc
import copy
import warnings
import json

from .veloxchemlib import mpi_master
from .outputstream import OutputStream
from .evbreporter import (EvbReporter, EvbReporterClient, EvbReporterServer,
                          EvbRecalculator)
from .reactionsystembuilder import ReactionSystemBuilder
from .errorhandler import assert_msg_critical, print_exception_if_debug
from .reactionsystembuilder import EvbForceGroup
from .reactionsystembuilder import parametric_harmonic_bonds

try:
    import openmm as mm
    import openmm.app as mmapp
    import openmm.unit as mmunit
except ImportError:
    pass

try:
    import MDAnalysis
    from MDAnalysis.coordinates.DCD import DCDReader
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    from MDAnalysis.lib.mdamath import triclinic_vectors
except ImportError:
    pass


class EvbFepDriver:

    def __init__(self, comm=None, ostream=None):
        '''
        Initialize the EVB driver class.
        '''

        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbFepDriver.')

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

        self.systems: dict = None
        self.topology: mmapp.Topology = None
        self.Lambda: list = None

        self.isothermal: bool = True
        self.isobaric: bool = False

        self.temperature = -1
        self.pressure = -1

        # Nose hoover options
        # a default of tau = 1000*dt is on the safe side, See discussion on Tdam: https://docs.lammps.org/fix_nh.html
        self.nhc_frequency = 1.0  # 1/ps,
        self.nhc_small_length = 3
        self.nhc_bulk_length = 1

        self.langevin_friction = 1.0  # 1/ps
        # See https://docs.openmm.org/latest/api-python/generated/openmm.openmm.VariableLangevinIntegrator.html
        self.langevin_tolerance = 0.001

        self.NVT_integrator = "Langevin"

        self.sample_steps = 250000
        self.write_step = 1000
        self.equil_NVT_steps = 50000
        self.equil_NPT_steps = 50000
        self.initial_equil_NVT_steps = 150000
        self.initial_equil_NPT_steps = 150000
        self.skip_initial_equil = False
        self.n_replicas = 1
        self.warmup_NVT_steps = -1
        self.warmup_NPT_steps = -1
        self.step_size = 0.001  # ps
        self.equil_step_size = 0.001  # ps
        self.minimize_every_lambda: bool = False

        self.crash_reporting_interval: int = 1
        self.constrain_H: bool = False
        self.report_forces: bool = False
        self.report_velocities: bool = False

        # Recalculation mode selects how per-frame EVB energies are produced:
        #   "auto"     - offload to a reporter worker if >1 rank, else in-process
        #   "inline"   - always in-process on the CPU (blocks GPU sampling)
        #   "offload"  - always use the 2-rank async CPU reporter worker
        #   "deferred" - sample without recalculation, then re-score each window's
        #                frames in one batched GPU pass read back from the trajectory
        self.recalc_mode: str = "auto"

        # On a multi-step reaction path, whether every frame is scored on all
        # of the path's potential energy surfaces ("all") or only on the two
        # states flanking the step being sampled ("adjacent"). Scoring all of
        # them costs one extra GPU context per state per batch and is what makes
        # a later analysis over the whole path possible. Ignored for an ordinary
        # two-state run.
        self.pes_states_to_report: str = "all"

        # File format of the sampling trajectory that the frames are re-scored
        # from: "dcd" (trajectory.dcd, float32) or "xtc" (trajectory.xtc,
        # positions rounded to 0.001 nm).
        self.trajectory_format: str = "dcd"

        # Whether every frame is also scored in the integration system of every
        # lambda of the ladder, written to IntegrationEnergies.csv. These cross
        # energies let the analysis reweight from the sampled integration
        # systems to the potential energy surfaces. Costs one extra energy
        # evaluation per frame per lambda (about +7 % of the sampling time at
        # write_step 1000 and 31 lambda).
        self.report_integration_energies: bool = True

        self.debug: bool = False
        self.save_frames: int = 1000
        self.save_crash_pdb: bool = True
        self.save_crash_xml: bool = True
        self.save_equil_traj: bool = False
        self.save_equil_pdb: bool = False
        self.save_equil_data: bool = False
        self.xml_crash_save_interval: int = 50
        self.pdb_crash_save_interval: int = 1
        self.pdb_equil_start_temp = 10  # kelvin
        self.pdb_equil_temp_step = 50  # kelvin
        self.pdb_temperatures = []

        self.pdb = None
        self.safe_step: bool = False
        self._safe_step_batch = 10

        self.keywords = {
            "langevin_friction": {
                "type": float
            },
            "langevin_tolerance": {
                "type": float
            },
            "nhc_frequency": {
                "type": float
            },
            "nhc_small_length": {
                "type": int
            },
            "nhc_bulk_length": {
                "type": int
            },
            "temperature": {
                "type": float
            },
            "pressure": {
                "type": float
            },
            "equil_NVT_steps": {
                "type": int
            },
            "equil_NPT_steps": {
                "type": int
            },
            "initial_equil_NVT_steps": {
                "type": int
            },
            "initial_equil_NPT_steps": {
                "type": int
            },
            "skip_initial_equil": {
                "type": bool
            },
            "n_replicas": {
                "type": int
            },
            "warmup_NVT_steps": {
                "type": int
            },
            "warmup_NPT_steps": {
                "type": int
            },
            "sample_steps": {
                "type": int
            },
            "write_step": {
                "type": int
            },
            "step_size": {
                "type": float
            },
            "equil_step_size": {
                "type": float
            },
            "minimize_every_lambda": {
                "type": bool
            },
            "crash_reporting_interval": {
                "type": int
            },
            "constrain_H": {
                "type": bool
            },
            "report_forces": {
                "type": bool
            },
            "report_velocities": {
                "type": bool
            },
            "recalc_mode": {
                "type": str
            },
            "pes_states_to_report": {
                "type": str
            },
            "trajectory_format": {
                "type": str
            },
            "report_integration_energies": {
                "type": bool
            },
            "debug": {
                "type": bool
            },
            "save_frames": {
                "type": int
            },
            "save_crash_pdb": {
                "type": bool
            },
            "save_crash_xml": {
                "type": bool
            },
            "save_equil_traj": {
                "type": bool
            },
            "save_equil_pdb": {
                "type": bool
            },
            "save_equil_data": {
                "type": bool
            },
            "xml_crash_save_interval": {
                "type": int
            },
            "pdb_crash_save_interval": {
                "type": int
            },
            "NVT_integrator": {
                "type": str
            },
            "pdb": {
                "type": str
            },
            "pdb_temperatures": {
                "type": list
            },
            "isobaric": {
                "type": bool
            },
            "isothermal": {
                "type": bool
            },
            "pdb_equil_temp_step": {
                "type": int
            },
            "pdb_equil_start_temp": {
                "type": int
            },
            "safe_step": {
                "type": bool
            },
        }

    def _apply_configuration_keywords(self, configuration, platform,
                                      platform_properties):
        """Apply platform selection, every recognised keyword in
        self.keywords, and forming/breaking bonds from a configuration dict
        onto self. Shared by run_replicas and
        compute_force_group_contributions so both set up identically
        (integrator temperature, friction, etc. are keyword-driven and
        _get_simulation depends on them)."""
        self.platform = platform
        self.platform_properties = platform_properties
        if self.platform is None and self.platform_properties is not None:
            self.ostream.print_warning(
                "Platform properties are set, but no platform is specified. Platform properties will be ignored."
            )
            self.platform_properties = None

        for keyword, value in self.keywords.items():
            if keyword in configuration:
                if (not isinstance(configuration[keyword], value["type"])
                        and not ((isinstance(configuration[keyword], int)
                                  and value["type"] == float))):
                    raise ValueError(
                        f"Configuration option {keyword} should be of type {value['type']}"
                    )
                else:
                    setattr(self, keyword, configuration[keyword])
                    self.ostream.print_info(
                        f"{keyword}: {getattr(self, keyword)}")
            else:
                self.ostream.print_info(
                    f"{keyword}: {getattr(self, keyword)} (default)")
        known_format = self.trajectory_format in ("xtc", "dcd")
        assert_msg_critical(
            known_format,
            f"Unknown trajectory_format '{self.trajectory_format}'. Expected "
            "'xtc' or 'dcd'.")
        self.forming_bonds = configuration.get("forming_bonds")
        self.breaking_bonds = configuration.get("breaking_bonds")

    def run_replicas(
        self,
        Lambda,
        configuration,
        platform,
        platform_properties,
    ):
        # todo add this to the configuration keywords

        self._apply_configuration_keywords(configuration, platform,
                                           platform_properties)

        self.ostream.flush()
        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbFepDriver.')

        cwd = Path.cwd()
        self.run_folder = cwd / configuration["run_folder"]
        self.data_folder = cwd / configuration["data_folder"]
        self.Lambda = Lambda
        # systems / topology are present on the master (built in-process) and on
        # the async reporter worker (loaded from disk in EvbDriver.run_FEP).
        # Ranks that only synchronise never touch them. initial_positions is
        # read later, on the master path only.
        self.systems = configuration.get("systems")
        self.topology = configuration.get("topology")

        if self.pdb is not None:
            if len(self.pdb_temperatures) == 0:
                self.pdb_temperatures = list(
                    np.arange(self.pdb_equil_start_temp, self.temperature,
                              self.pdb_equil_temp_step))

            if self.pdb_temperatures[-1] != self.temperature:
                self.pdb_temperatures.append(self.temperature)
            self.ostream.print_info(
                f"Set PDB equilibration temperatures to {self.pdb_temperatures}"
            )

        self.ostream.flush()

        assert (
            self.sample_steps %
            self.write_step == 0), "write_step must be a factor of sample_steps"
        assert (self.sample_steps >= 2 *
                self.write_step), "sample_steps must be at least 2*write_step"
        assert self.n_replicas >= 1, "n_replicas must be at least 1"

        # Each replica performs a forward (l: 0->1) and a backward (l: 1->0)
        # sweep, hence the factor 2 * n_replicas.
        self.passes_per_replica = 2
        n_passes = self.passes_per_replica * self.n_replicas
        n_lambda = len(self.Lambda)
        snapshots_per_lambda = self.sample_steps / self.write_step
        self.total_snapshots = snapshots_per_lambda * n_lambda * n_passes

        # Simulated system time (ps) at various granularities.
        time_per_snapshot = self.step_size * self.write_step
        time_per_lambda = self.step_size * self.sample_steps
        time_per_sweep = time_per_lambda * n_lambda
        total_time = time_per_sweep * n_passes

        self.ostream.print_info(f"Lambda: {np.array(self.Lambda)}")
        info = "\n".join([
            f"Replicas: {self.n_replicas} (forward + backward each)",
            f"Total lambda sweeps: {n_passes}",
            f"Total lambda points: {n_lambda}",
            f"NVT equilibration steps: {self.equil_NVT_steps}",
            f"NPT equilibration steps: {self.equil_NPT_steps}",
            f"Total sample steps: {self.sample_steps}",
            f"Write step: {self.write_step}",
            f"Step size: {self.step_size} ps",
            f"Snapshots per lambda-frame: {snapshots_per_lambda}",
            f"Snapshots to be recorded: {self.total_snapshots}",
            f"System time per snapshot: {time_per_snapshot} ps",
            f"System time per lambda-frame: {time_per_lambda} ps",
            f"System time per lambda sweep: {time_per_sweep} ps",
            f"total system time: {total_time} ps",
        ])

        self.ostream.print_info(info)
        self.ostream.flush()

        # Ensemble of the lambda windows (equilibration and sampling alike):
        # NPT when isobaric is set, NVT otherwise. The systems of a solvated
        # build carry a MonteCarloBarostat whatever the ensemble; every stage
        # sets its frequency (see _barostat_frequency), so NPT needs one.
        has_barostat = self._systems_have_barostat()
        if self.systems is not None and self.isobaric:
            pressures = [
                barostat.getDefaultPressure().value_in_unit(mmunit.bar)
                for barostat in self._barostats(next(iter(
                    self.systems.values())))
            ]
            assert_msg_critical(
                has_barostat and min(pressures) > 0,
                "isobaric is set, but the systems have no barostat with a "
                f"positive pressure (pressures in bar: {pressures})")

        self.total_steps = 0
        self.run_steps = 0
        # Per-lambda equilibration + sampling, summed over every lambda window in
        # a single sweep, then scaled by the number of sweeps.
        self.pass_steps = (self._window_equil_steps() +
                           self.sample_steps) * len(self.Lambda)
        self.total_steps += self.pass_steps * n_passes

        # Initial equilibration / PDB warm-up. This is only executed once, for
        # the l == 0 window and only when skip_initial_equil is not set, so
        # mirror exactly the step counts that _initial_equilibrate will run:
        # the NVT stage(s), then one NPT stage whenever the systems have a
        # barostat (the windows then start at the equilibrated density).
        if not self.skip_initial_equil and 0 in self.Lambda:
            if self.pdb is None:
                self.total_steps += self.initial_equil_NVT_steps
            else:
                for T in self.pdb_temperatures:
                    if T == self.temperature or self.warmup_NVT_steps <= 0:
                        self.total_steps += self.initial_equil_NVT_steps
                    else:
                        self.total_steps += self.warmup_NVT_steps
            if has_barostat:
                self.total_steps += self.initial_equil_NPT_steps

        # Resolve the recalculation mode. Deferred - sample a whole window, then
        # re-score its frames in one batched GPU pass - is the only supported
        # mode; 'inline' and 'offload' are deprecated and refused here. Their
        # implementations are still present but unreachable, see EvbReporter and
        # the _async branches below.
        assert_msg_critical(
            self.recalc_mode in ("auto", "inline", "offload", "deferred"),
            f"Unknown recalc_mode '{self.recalc_mode}'. Expected one of "
            "'auto', 'inline', 'offload', 'deferred'.")

        assert_msg_critical(
            self.recalc_mode in ("auto", "deferred"),
            f"recalc_mode='{self.recalc_mode}' is deprecated and no longer "
            "supported. Only 'deferred' recalculation is maintained; use "
            "recalc_mode='deferred' (or 'auto', which resolves to it).")

        # 'auto' resolves to deferred unconditionally, including under debug and
        # with more than one rank, both of which used to select a different
        # mode.
        self._deferred = True
        self._async = False

        # Asynchronous reporting: with >=2 MPI ranks on the node, rank
        # (master+1) becomes a dedicated CPU reporter worker that owns the
        # Energies/Forces/Velocities files, while the master drives the GPU and
        # offloads each frame to it. With a single rank the reporting stays
        # synchronous and in-process (unchanged behaviour).
        # self._async = (self.nodes > 1 and not self._deferred
        #                and self.recalc_mode in ("auto", "offload"))

        if self._deferred:
            assert_msg_critical('MDAnalysis' in sys.modules,
                                "MDAnalysis is required for deferred mode.")
            # Guard combinations that a positions-only trajectory cannot serve.
            assert_msg_critical(
                not (self.report_velocities or self.debug),
                "Velocities cannot be reported: they are not stored in the "
                "trajectory that the frames are re-scored from. Set "
                "report_velocities and debug to False.")
            if self.rank == mpi_master():
                self.ostream.print_info(
                    "Running in deferred mode: sampling without recalculation, "
                    "then re-scoring each window on the GPU from the trajectory."
                )
                if self.nodes > 1:
                    self.ostream.print_warning(
                        f"{self.nodes} MPI ranks present but recalc_mode="
                        "'deferred' uses only the master; the rest will idle.")
        elif self._async and self.rank == mpi_master():
            self.ostream.print_info(
                f"Running in asynchronous mode with {self.nodes} MPI ranks.")
            if self.nodes > 2:
                self.ostream.print_warning(
                    "More than 2 MPI ranks are present. Only the master and one reporter worker are used; the rest will idle."
                )
        if not self._async and not self._deferred:
            self.ostream.print_info(
                "Running in synchronous mode (single rank or no MPI).")
        self.ostream.flush()

        self._reporter_worker = mpi_master() + 1
        # Allocate the shared-memory ring buffer (collective over COMM_WORLD via
        # the Split below) before the master and reporter worker diverge. The
        # bulk per-frame payload travels through this window; only tiny control
        # messages stay on the point-to-point channel.
        if self._async:
            self._setup_shared_ring()
        if self._async and self.rank != mpi_master():
            # The reporter worker (rank master + 1) did not build the systems;
            # reconstruct the systems and topology it needs to evaluate energies
            # from the shared folder the master wrote. Deferred mode has no
            # reporter worker (it runs entirely on the master), so skip this.

            sysbuilder = ReactionSystemBuilder(ostream=self.ostream)
            configuration["systems"] = sysbuilder.load_systems_from_xml(
                configuration["run_folder"])
            pdb = mmapp.PDBxFile(
                str(Path(configuration["data_folder"]) / "topology.cif"))
            configuration["topology"] = pdb.getTopology()

            if self.rank == self._reporter_worker:
                self._serve_reporter()
                self._free_shared_ring()
            # The master signals completion with a matching Barrier.
            self.comm.Barrier()
            return
        # Deferred mode runs entirely on the master; any extra ranks idle here
        # and rejoin at the closing Barrier below.
        if self._deferred and self.rank != mpi_master():
            self.comm.Barrier()
            return

        # Master path only: the initial positions are needed to seed the GPU
        # sampling (the reporter worker returned above and never uses them).
        #
        # A step of a longer reaction path starts from the serialized state the
        # previous step ended its forward sweep on, which carries velocities and
        # box vectors as well as positions - the box matters after an NPT
        # equilibration, and bare positions would lose it.
        self._initial_state_file = configuration.get("initial_state")
        initial_positions = configuration.get("initial_positions")
        assert_msg_critical(
            initial_positions is not None or self._initial_state_file
            is not None,
            "Neither initial positions nor an initial state were provided.")

        # Global timer spanning all replicas / sweeps for total-progress ETA.
        self.timer = Timer(self.total_steps)

        # Single trajectory file, appended across all sweeps. Frames stay
        # row-aligned with Energies.csv (each row tagged with replica/direction).
        # Created once and reused for every window, deferred and non-deferred
        # alike: XTCReporter lazily builds its XTCFile on the first report()
        # call, and opening in append mode pays an O(existing frame count) scan
        # (openmm/app/xtcfile.py) exactly once per XTCFile. Recreating the
        # reporter every window would pay that scan again each time against an
        # ever-growing file. DCDReporter opens (and truncates) its file here and
        # appends every frame after that.
        #
        # Every output file starts afresh here, so files an earlier run left in
        # this folder that this run does not rewrite would later be read as
        # its own: the trajectory in the other format, and the cross energies
        # when this run does not record them.
        other_format = "xtc" if self.trajectory_format == "dcd" else "dcd"
        stale = [self.data_folder / f"trajectory.{other_format}"]
        if not self.report_integration_energies:
            stale.append(self.data_folder / "IntegrationEnergies.csv")
        for path in stale:
            if path.is_file():
                self.ostream.print_info(
                    f"Removing {path.name}, left by an earlier run")
                path.unlink()
        if self.trajectory_format == "dcd":
            self.traj_roporter = mmapp.DCDReporter(
                str(self._trajectory_path()),
                self.write_step,
            )
        else:
            self.traj_roporter = mmapp.XTCReporter(
                str(self._trajectory_path()),
                self.write_step,
            )
        # Only the very first written window truncates the output files and
        # writes their headers; everything afterwards appends.
        self._first_write = True

        # Deferred mode: a single recalculator owns the Energies/Forces/NB
        # outputs across all windows and re-scores each window on the GPU after
        # its sampling context has been released.
        self._recalc = None
        if self._deferred:
            n_states = configuration.get("n_states", 2)
            self._recalc = EvbRecalculator(
                self.data_folder,
                self.systems,
                self.topology,
                lambda system: self._get_simulation(system, self.step_size),
                report_forces=self.report_forces,
                # A one-step reaction keeps the two-state naming and the
                # Energies.csv layout it has always had; only a longer path
                # switches to per-state columns tagged with the step.
                n_states=(n_states if n_states > 2 else None),
                step=(configuration.get("step") if n_states > 2 else None),
                state_left=configuration.get("state_left", 0),
                pes_states_to_report=self.pes_states_to_report,
                integration_lambdas=(self.Lambda
                                     if self.report_integration_energies else
                                     None),
            )
        self.timer.start()

        self._final_state_written = False
        if self._initial_state_file is not None:
            with open(self._initial_state_file, encoding="utf-8") as state_file:
                seed_state = mm.XmlSerializer.deserialize(state_file.read())
            positions = seed_state.getPositions(asNumpy=True).value_in_unit(
                mmunit.nanometer)
            velocities = seed_state.getVelocities(asNumpy=True).value_in_unit(
                mmunit.nanometer / mmunit.picosecond)
            box = seed_state.getPeriodicBoxVectors()
            self.ostream.print_info(
                f"Starting from the state in {self._initial_state_file}")
            self.ostream.flush()
        else:
            positions = initial_positions * 0.1
            velocities = None
            # The topology's cell: the built box, or the cell of the cif a
            # restart was loaded from (load_initialisation restart_pdb).
            box = self.topology.getPeriodicBoxVectors()

        # Positions, velocities and the periodic box travel together from
        # every stage to the next (initial equilibration -> windows -> sweeps
        # -> replicas): a context built from a system starts in the system's
        # default box, and positions from an NPT-changed box set into it
        # overlap at the faces (defect E3-2).

        # Initial equilibration, performed once on the l == 0 system. The
        # resulting state seeds the first forward sweep.
        if not self.skip_initial_equil and 0 in self.Lambda:
            system = self.systems[0]
            n_constraints = system.getNumConstraints()
            if self.constrain_H:
                self.ostream.print_info(
                    "Constraining all bonds involving H atoms")
                system = self._constrain_H_bonds(system)
            with self._barostat_frequency(system, npt=False):
                state = self._initial_equilibrate(system, positions, box)
            positions = state.getPositions()
            velocities = state.getVelocities()
            box = state.getPeriodicBoxVectors()
            if self.constrain_H:
                self.ostream.print_info(
                    "Removing constraints involving H atoms")
                self._remove_added_constraints(system, n_constraints)
        elif self.skip_initial_equil:
            self.ostream.print_info(
                "Skipping initial equilibration because skip_initial_equil is set to True."
            )

        # Crude profiling accumulators over all sampled lambda windows. Each
        # sampling window's wall time is split into pure GPU sampling and the
        # master->reporter communication that happens inside the sampling loop,
        # so that gpu + communication == window (checked below).
        self._t_window_total = 0.0
        self._t_gpu_total = 0.0
        self._t_comm_total = 0.0
        self._t_stall_total = 0.0
        self._t_send_total = 0.0
        self._n_windows = 0
        # Deferred mode: separate accumulator for the post-sampling GPU
        # recalculation (runs once per replica, after that replica's sampling).
        self._t_recalc_total = 0.0
        # Windows sampled but not yet re-scored (flushed per replica), and the
        # truncate-vs-append flag for the recalculator's own output files.
        self._pending_windows = []
        self._first_recalc_write = True

        forward_order = list(self.Lambda)
        backward_order = list(reversed(self.Lambda))
        for replica in range(self.n_replicas):
            # Forward sweep (l: 0 -> 1), direction = 0.
            positions, velocities, box = self.run_FEP(forward_order, replica,
                                                      0, positions, velocities,
                                                      box)

            # Save the lambda=1 endpoint of the first replica's forward sweep,
            # so that the next step of a reaction path can start from an
            # equilibrated configuration of the state the two steps share.
            # Replica 0 is used so the choice is deterministic and available
            # whatever n_replicas is. Only written for a reaction path: a
            # serialized state of a solvated system is megabytes, and an
            # ordinary two-state run has nothing to hand it to.
            if (replica == 0 and forward_order[-1] == 1
                    and configuration.get("n_states", 2) > 2):
                self._save_final_state()
            # Backward sweep (l: 1 -> 0), direction = 1, seeded by the final
            # state of the forward sweep.
            positions, velocities, box = self.run_FEP(backward_order, replica,
                                                      1, positions, velocities,
                                                      box)
            # Deferred mode: re-score this replica's frames in one batched GPU
            # pass now that all of its sampling contexts have been released.
            if self._deferred:
                self._recalc_replica(replica)

        # Tear down the reporter worker and synchronise all ranks.
        reporter_timing = None
        if self._async:
            EvbReporterClient.send_terminate(self.comm, self._reporter_worker)
            # Collect the reporter-side timing sent back after TERMINATE.
            reporter_timing = np.empty(5, dtype=np.float64)
            self.comm.Recv([reporter_timing, MPI.DOUBLE],
                           source=self._reporter_worker,
                           tag=EvbReporterClient._TAG)
            self._free_shared_ring()
            self.comm.Barrier()
        elif self._deferred and self.nodes > 1:
            # Release the idle ranks that returned early in deferred mode.
            self.comm.Barrier()

        if self._recalc is not None:
            self._recalc.close()

        self._print_timing_summary(reporter_timing)
        self.ostream.flush()

    def _setup_shared_ring(self, queue_depth=3):
        # DEPRECATED - unreachable, kept for reference, do not add features
        # here. Only deferred recalculation is supported, so _async is never
        # true and this is never called.
        """Allocate the master<->reporter shared-memory ring buffer.

        Collective over COMM_WORLD (all ranks call the Split). Only the master
        and the reporter worker actually map the window; any extra idle ranks
        get COMM_NULL and skip it. The two participants are assumed to be on the
        same node (single-node async reporting), so MPI.Win.Allocate_shared maps
        one physical buffer into both processes.
        """
        self._shm_win = None
        self._shm_comm = None
        self._pair_comm = None
        color = (0 if self.rank in (mpi_master(),
                                    self._reporter_worker) else MPI.UNDEFINED)
        pair_comm = self.comm.Split(color, self.rank)
        if pair_comm == MPI.COMM_NULL:
            return
        shm_comm = pair_comm.Split_type(MPI.COMM_TYPE_SHARED)
        # Map each shm member's world rank to its shm-local rank so we can query
        # the master's (the producer's) segment.
        world_ranks = shm_comm.allgather(self.rank)
        assert_msg_critical(
            mpi_master() in world_ranks,
            "EVB async reporter requires the master and reporter worker to share "
            "a node for shared-memory reporting.")
        producer_shm = world_ranks.index(mpi_master())

        num_atoms = self.topology.getNumAtoms()
        # header(3) + box(9) + positions/velocities/forces (9N), fixed layout.
        max_len = 3 + 9 + 9 * num_atoms
        itemsize = MPI.DOUBLE.Get_size()
        nbytes = (queue_depth * max_len *
                  itemsize) if self.rank == mpi_master() else 0
        win = MPI.Win.Allocate_shared(nbytes, itemsize, comm=shm_comm)
        buf, _ = win.Shared_query(producer_shm)
        ring = np.frombuffer(buf,
                             dtype=np.float64).reshape(queue_depth, max_len)
        win.Lock_all()

        self._pair_comm = pair_comm
        self._shm_comm = shm_comm
        self._shm_win = win
        self._shm_ring = ring
        self._queue_depth = queue_depth

    def _free_shared_ring(self):
        # DEPRECATED - unreachable, kept for reference, do not add features
        # here. Only deferred recalculation is supported, so _async is never
        # true and this is never called.
        """Tear down the shared-memory window (participants only)."""
        if getattr(self, "_shm_win", None) is None:
            return
        self._shm_win.Unlock_all()
        self._shm_win.Free()
        self._shm_comm.Free()
        self._pair_comm.Free()
        self._shm_win = None

    def _serve_reporter(self):
        # DEPRECATED - unreachable, kept for reference, do not add features
        # here. Only deferred recalculation is supported, so _async is never
        # true and this is never called.
        """Reporter-worker entry point (non-master rank, async mode).

        Builds the CPU energy sims once and serves frames from the master until
        TERMINATE. Mirrors the file selection of _get_evb_reporter so the worker
        writes exactly the files the synchronous path would.
        """
        force_file = (str(self.data_folder / "Forces.csv")
                      if self.report_forces or self.debug else None)
        velocity_file = (str(self.data_folder / "Velocities.csv")
                         if self.report_velocities or self.debug else None)

        server = EvbReporterServer(
            self.comm,
            mpi_master(),
            str(self.data_folder / "Energies.csv"),
            self.write_step,
            self.systems,
            self.topology,
            self.ostream,
            self._shm_ring,
            self._shm_win,
            force_file=force_file,
            velocity_file=velocity_file,
        )
        server.serve()

    def run_FEP(self,
                lambda_order,
                replica,
                direction,
                positions,
                velocities,
                box=None):
        """Run a single lambda sweep (one replica, one direction).

        Equilibrates then samples each lambda window in ``lambda_order``,
        carrying positions, velocities and the periodic box forward, and
        returns the final positions, velocities and box so the caller can
        chain the next sweep. box None keeps the system's default box.
        """
        dir_label = "forward" if direction == 0 else "backward"
        self.ostream.print_info(
            f"Replica {replica} {dir_label} sweep (lambda {lambda_order[0]} -> {lambda_order[-1]})"
        )
        self.ostream.flush()

        # Per-sweep timer for the ETA within this replica's FEP.
        pass_timer = Timer(self.pass_steps)
        pass_timer.start()
        pass_run_steps = 0
        window_steps = self._window_equil_steps() + self.sample_steps

        for l in lambda_order:
            system = self.systems[l]

            n_constraints = system.getNumConstraints()
            if self.constrain_H:
                self.ostream.print_info(
                    "Constraining all bonds involving H atoms")
                system = self._constrain_H_bonds(system)

            # One ensemble for equilibration and sampling at every lambda:
            # NPT if isobaric, else NVT (defect E3-3).
            with self._barostat_frequency(system, npt=self.isobaric):
                equil_state = self._equilibrate(
                    system, f"r{replica}_d{direction}_l{l:.3}", positions,
                    velocities, box)

            if self.constrain_H:
                self.ostream.print_info(
                    "Removing constraints involving H atoms")
                self._remove_added_constraints(system, n_constraints)

            with self._barostat_frequency(system, npt=self.isobaric):
                state = self._sample(system, l, equil_state, replica,
                                     direction)
            positions = state.getPositions()
            velocities = state.getVelocities()
            box = state.getPeriodicBoxVectors()
            self._last_state = state

            pass_run_steps += window_steps
            self._print_progress(pass_timer, pass_run_steps, replica, dir_label,
                                 l)

        return positions, velocities, box

    def _save_final_state(self):
        """Serialize the last sampled state to final_state.xml.

        Written at the lambda=1 end of the forward sweep, so that a following
        step of a reaction path can be seeded with positions, velocities and box
        vectors of the state the two steps have in common.
        """

        if getattr(self, "_last_state", None) is None:
            self.ostream.print_warning(
                "No sampled state available to save as the final state.")
            return

        path = self.data_folder / "final_state.xml"
        with path.open("w", encoding="utf-8") as output:
            output.write(mm.XmlSerializer.serialize(self._last_state))
        self._final_state_written = True
        self.ostream.print_info(f"Saved the lambda=1 configuration to {path}")
        self.ostream.flush()

    def _print_progress(self, pass_timer, pass_run_steps, replica, dir_label,
                        l):
        # Per-sweep ETA (this replica/direction) and global ETA (all sweeps).
        pass_remaining, _ = pass_timer.calculate_remaining(pass_run_steps)
        total_remaining, _ = self.timer.calculate_remaining(self.run_steps)
        pass_str = pass_timer.get_time_str(pass_remaining)
        total_str = self.timer.get_time_str(total_remaining)
        msg = (
            f"Replica {replica} {dir_label} l={l}: "
            f"sweep {pass_run_steps}/{self.pass_steps} steps, ETA {pass_str} | "
            f"total {self.run_steps}/{self.total_steps} steps, ETA {total_str}")
        self.ostream.print_info(msg)
        self.ostream.flush()

    def _initial_equilibrate(self, system, positions, box=None):
        """NVT stage(s) - the PDB warm-up ramp for a PDB system - then one NPT
        stage at the target temperature when the system has a barostat.

        The caller runs this with the barostat off (_barostat_frequency); the
        NPT stage switches it on in the running context (the context reads the
        frequency from the System's Force at every step).
        """
        simulation = self._get_simulation(system, self.equil_step_size)
        if box is not None:
            simulation.context.setPeriodicBoxVectors(*box)
        simulation.context.setPositions(positions)

        platformname = simulation.context.getPlatform()
        self.ostream.print_info(
            f"Running FEP on platform: {platformname.getName()}")
        self.ostream.flush()

        self._minimize(simulation)
        if self.save_equil_traj:
            equil_traj_reporter = mmapp.XTCReporter(
                str(self.run_folder / "initial_equil_traj.xtc"),
                self.write_step,
                enforcePeriodicBox=True,
            )
            simulation.reporters.append(equil_traj_reporter)

        if self.save_equil_data:
            equil_data_reporter = self._get_data_reporter(
                self.data_folder, 'initial_equil_data.csv')
            simulation.reporters.append(equil_data_reporter)
        if self.pdb is None:
            self._safe_step(simulation, self.initial_equil_NVT_steps,
                            "initial NVT equilibration")
            npt_name = "initial NPT equilibration"
        else:
            self.ostream.print_info(
                f"Perfoming PDB warmup with T-vector {np.array(self.pdb_temperatures)}"
            )
            self.ostream.flush()
            for T in self.pdb_temperatures:
                simulation.integrator.setTemperature(T)
                if T == self.temperature:
                    NVT_steps = self.initial_equil_NVT_steps
                else:
                    if self.warmup_NVT_steps > 0:
                        NVT_steps = self.warmup_NVT_steps
                    else:
                        NVT_steps = self.initial_equil_NVT_steps

                self._safe_step(simulation, NVT_steps,
                                f"PDB warmup NVT equilibration T = {T}")
                if self.debug:
                    self._save_state(
                        simulation,
                        f"warmup_equil_state_{T:.1f}K",
                        xml=False,
                        chk=False,
                        cif=True,
                    )

            npt_name = ("NPT equilibration at target temperature "
                        f"T = {self.temperature}")

        if self._barostats(simulation.system):
            self._set_npt(simulation.system, True)
            self._safe_step(simulation, self.initial_equil_NPT_steps, npt_name)
            self._set_npt(simulation.system, False)

        equil_state = simulation.context.getState(
            getPositions=True,
            getVelocities=True,
            getEnergy=True,
            # getParameters=True,
            # getParameterDerivatives=True,
            # getIntegratorParameters=True,
            enforcePeriodicBox=True,
        )
        self._save_state(
            simulation,
            "equil_state_initial",
            xml=False,
            chk=True,
            cif=False,
        )

        # Release the initial-equilibration GPU context deterministically so it
        # does not linger for the whole run (same rationale as _equilibrate).
        simulation.reporters.clear()

        return equil_state

    def _equilibrate(self,
                     system,
                     name,
                     positions,
                     velocities=None,
                     box=None):
        """Window equilibration: equil_NPT_steps if isobaric, else
        equil_NVT_steps. The caller sets the barostat (_barostat_frequency).
        """
        simulation = self._get_simulation(system, self.equil_step_size)
        # The box goes in before the positions: they only make sense in the box
        # the previous stage ended in, which an NPT stage has moved away from
        # the system's default (defect E3-2).
        if box is not None:
            simulation.context.setPeriodicBoxVectors(*box)
        simulation.context.setPositions(positions)
        if velocities is not None:
            simulation.context.setVelocities(velocities)
        if self.minimize_every_lambda:
            self._minimize(simulation)

        if self.debug:
            self._save_state(simulation, f"pre_equil_{name}")
            simulation.reporters.append(
                mmapp.PDBReporter(
                    str(self.run_folder / f"traj_equil_{name}.pdb"),
                    self.write_step,
                    enforcePeriodicBox=True,
                ))
            f_file = str(self.run_folder / f"forces_equil_{name}.csv")
            v_file = str(self.run_folder / f"velocities_equil_{name}.csv")
            simulation.reporters.append(
                EvbReporter(
                    str(self.run_folder / f"energies_equil_{name}.csv"),
                    self.write_step,
                    self.systems,
                    self.topology,
                    name,
                    self.ostream,
                    force_file=f_file,
                    velocity_file=v_file,
                    append=False,
                ))

        sz = self.equil_step_size * mmunit.picoseconds
        simulation.integrator.setStepSize(sz)
        # self.ostream.print_info(f"Equilibration with step size {sz}")

        if self.save_equil_traj:
            equil_traj_reporter = mmapp.XTCReporter(
                str(self.run_folder / f"equil_traj_{name}.xtc"),
                self.write_step,
                enforcePeriodicBox=True,
            )
            simulation.reporters.append(equil_traj_reporter)

        if self.isobaric:
            self._safe_step(simulation, self.equil_NPT_steps,
                            "NPT equilibration")
        else:
            self._safe_step(simulation, self.equil_NVT_steps,
                            "NVT equilibration")

        equil_state = simulation.context.getState(
            getPositions=True,
            getVelocities=True,
            # getForces=True,
            getEnergy=True,
            # getParameters=True,
            # getParameterDerivatives=True,
            # getIntegratorParameters=True,
            enforcePeriodicBox=True,
        )
        if self.save_equil_pdb:

            self._save_state(
                simulation,
                f"equil_state_{name}",
                chk=False,
                xml=False,
                cif=True,
            )

        # Release the equilibration GPU context deterministically. equil_state
        # is a detached snapshot from context.getState(...) and survives this
        # teardown; leaving the Simulation/Context to fall out of scope leaks the
        # CUDA context (reference cycles defer collection), so GPU memory grows
        # window-over-window and slows sampling. Mirror _sample_deferred.
        simulation.reporters.clear()

        return equil_state

    def _minimize(self, simulation, filename=None):
        self.ostream.print_info("Minimizing energy")
        self.ostream.flush()
        simulation.minimizeEnergy()
        state = simulation.context.getState(getPositions=True,
                                            enforcePeriodicBox=True)
        positions = state.getPositions()
        if filename is not None:
            mmapp.PDBxFile.writeFile(
                self._topology_in_box(state),
                np.array(positions.value_in_unit(mm.unit.angstrom)),
                open(self.run_folder / f"minim_{filename}.cif", "w"),
            )

    # Attempt frequency (steps) of the MonteCarloBarostat in an NPT stage.
    _npt_barostat_frequency = 25

    @staticmethod
    def _barostats(system):
        return [
            force for force in system.getForces()
            if isinstance(force, (mm.MonteCarloBarostat,
                                  mm.MonteCarloFlexibleBarostat))
        ]

    def _systems_have_barostat(self):
        """Whether the systems carry a barostat (all are built alike)."""
        if not self.systems:
            return False
        system = next(iter(self.systems.values()))
        return len(self._barostats(system)) > 0

    def _window_equil_steps(self):
        return self.equil_NPT_steps if self.isobaric else self.equil_NVT_steps

    def _set_npt(self, system, npt):
        """Switch the system's barostat on (NPT) or off (NVT). A context built
        from the system follows at its next step."""
        for barostat in self._barostats(system):
            barostat.setFrequency(self._npt_barostat_frequency if npt else 0)

    @contextmanager
    def _barostat_frequency(self, system, npt):
        """Run a block with the barostat on (npt) or off, then give the system
        back the frequency it was built with.

        The systems are shared by every stage, so a frequency left behind by
        one stage would set the ensemble of the next one built from the same
        system (defect E3-3: the lambda 0 window ran NVT, every other window
        NPT, whatever isobaric said).
        """
        barostats = self._barostats(system)
        built = [barostat.getFrequency() for barostat in barostats]
        try:
            self._set_npt(system, npt)
            yield
        finally:
            for barostat, frequency in zip(barostats, built):
                barostat.setFrequency(frequency)

    def _topology_in_box(self, state):
        """The topology with the cell of state, for structure files.

        self.topology keeps the built cell; a file written with it would give a
        restart from that file the wrong box. A shallow copy carries the
        state's cell and leaves self.topology as it is.
        """
        if self.topology.getPeriodicBoxVectors() is None:
            return self.topology
        topology = copy.copy(self.topology)
        topology.setPeriodicBoxVectors(state.getPeriodicBoxVectors())
        return topology

    def _sample(self, system, l, initial_state, replica=0, direction=0):
        if self._deferred:
            return self._sample_deferred(system, l, initial_state, replica,
                                         direction)
        simulation = self._get_simulation(system, self.equil_step_size)
        simulation.reporters.append(self.traj_roporter)

        sz = self.step_size * mmunit.picoseconds
        simulation.integrator.setStepSize(sz)
        simulation.context.setState(initial_state)
        # Truncate + write headers only on the very first sampled window across
        # all replicas/sweeps; append for every window afterwards.
        append = not self._first_write
        self._first_write = False
        state_reporter = self._get_data_reporter(
            self.data_folder,
            "Data_combined.csv",
            append,
        )

        evb_reporters = self._make_evb_reporters(l, append, replica, direction)
        simulation.reporters.append(state_reporter)
        for reporter in evb_reporters:
            simulation.reporters.append(reporter)
        self.ostream.flush()

        # Snapshot the client's communication clock before sampling; the BEGIN
        # control message it already sent should not count against this window's
        # in-loop communication.
        client = next(
            (r for r in evb_reporters if isinstance(r, EvbReporterClient)),
            None)
        comm_before = client.comm_time if client is not None else 0.0
        stall_before = client.stall_time if client is not None else 0.0
        send_before = client.send_time if client is not None else 0.0

        # Time the sampling window. The communication done inside the sampling
        # loop (client.report -> MPI send) is a subset of this wall time, so
        # gpu_time = window - comm_during and gpu + comm == window exactly.
        t_window_start = time.perf_counter()
        states = self._safe_step(simulation, self.sample_steps, "sampling")
        t_window = time.perf_counter() - t_window_start

        # Break communication into: stall (blocked on the reporter freeing a
        # slot), transfer (shared-memory fence + control Send), and the derived
        # remainder extract+pack (pulling the state and filling the ring).
        comm_during = (client.comm_time -
                       comm_before) if client is not None else 0.0
        stall_during = (client.stall_time -
                        stall_before) if client is not None else 0.0
        send_during = (client.send_time -
                       send_before) if client is not None else 0.0

        # Close out the async window (wait for in-flight sends, signal END).
        for reporter in evb_reporters:
            if isinstance(reporter, EvbReporterClient):
                reporter.finalize()

        self._accumulate_window_timing(l, replica, direction, t_window,
                                       comm_during, stall_during, send_during)
        return states[-1]

    def _sample_deferred(self,
                         system,
                         l,
                         initial_state,
                         replica=0,
                         direction=0):
        """Sample one window without recalculation.

        In deferred mode the energy re-scoring is batched per replica (see
        _recalc_replica), so this only runs the GPU sampling, appends the
        trajectory, and records the window so its frames can be re-scored once
        the whole replica has been sampled. No EVB energy evaluation happens
        here, so the GPU is never stalled during sampling.
        """
        simulation = self._get_simulation(system, self.equil_step_size)

        append = not self._first_write
        self._first_write = False

        # Trajectory frames go to the single shared reporter created once in
        # run_replicas (self.traj_roporter) and reused across every window; see
        # the comment there for why per-window recreation must be avoided.
        simulation.reporters.append(self.traj_roporter)

        sz = self.step_size * mmunit.picoseconds
        simulation.integrator.setStepSize(sz)
        simulation.context.setState(initial_state)

        state_reporter = self._get_data_reporter(
            self.data_folder,
            "Data_combined.csv",
            append,
        )
        simulation.reporters.append(state_reporter)
        self.ostream.flush()

        t_window_start = time.perf_counter()
        states = self._safe_step(simulation, self.sample_steps, "sampling")
        t_window = time.perf_counter() - t_window_start

        # Detached snapshot to seed the next window; survives context teardown.
        final_state = states[-1]

        # Release the sampling GPU context. The trajectory reporter is shared
        # across windows and outlives this call, so it is not torn down here.
        simulation.reporters.clear()

        # Record this window's frames for the per-replica batched recalculation.
        n_frames = int(self.sample_steps // self.write_step)
        self._pending_windows.append((replica, direction, l, n_frames))

        self._accumulate_deferred_sampling_timing(l, replica, direction,
                                                  t_window)
        return final_state

    def _recalc_replica(self, replica):
        """Re-score every frame this replica sampled in one batched GPU pass.

        Reads the replica's trajectory frames back from the trajectory and
        hands them, tagged with their per-frame lambda/replica/direction, to the
        recalculator. Each energy system builds a single GPU context that is
        reused across all of the replica's frames (not rebuilt per window), and
        because recalculation only runs after the replica's sampling is done, no
        recalc context ever coexists with the sampling context.
        """
        if not self._pending_windows:
            return

        windows = self._pending_windows
        total_frames = sum(w[3] for w in windows)

        # None for a non-periodic (vacuum) trajectory; a (3,3) box for a
        # periodic (solvated) one.
        periodic = self.topology.getPeriodicBoxVectors() is not None
        with self._open_trajectory(self._trajectory_path(),
                                   periodic) as (n_frames, read):
            start = max(0, n_frames - total_frames)
            frames = list(read(start, total_frames))

        assert_msg_critical(
            len(frames) == total_frames,
            f"Deferred recalculation expected {total_frames} trajectory frames "
            f"for replica {replica} but read {len(frames)}.")

        # Per-frame (lambda, replica, direction) tags, in trajectory order.
        frame_meta = []
        for rep, direction, lam, n_frames in windows:
            frame_meta.extend([(lam, rep, direction)] * n_frames)

        append = not self._first_recalc_write
        self._first_recalc_write = False

        t_recalc_start = time.perf_counter()
        self._recalc.recalc_batch(frame_meta, frames, append)
        t_recalc = time.perf_counter() - t_recalc_start

        self._pending_windows = []
        self._accumulate_deferred_recalc_timing(replica, len(frames), t_recalc)

    def _trajectory_path(self):
        """The sampling trajectory, trajectory.xtc or trajectory.dcd."""
        return self.data_folder / f"trajectory.{self.trajectory_format}"

    @staticmethod
    @contextmanager
    def _open_trajectory(traj_file, periodic):
        """Open a sampling trajectory (.xtc or .dcd, by its suffix) for the
        replay paths: _recalc_replica, _iter_trajectory_frames and
        compute_force_groups.

        Yields (n_frames, read). read(start, count) iterates up to count frames
        from frame start as (positions_nm, box_nm): float64 (N, 3) positions in
        nm, and the (3, 3) box vectors in nm, or None when not periodic. A DCD
        file stores Angstrom and the box as lengths and angles; both are
        converted here.
        """
        if Path(traj_file).suffix == ".dcd":
            # Every frame is copied out below, so the timestep copying that
            # this MDAnalysis warning is about does not matter here.
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore",
                                        message="DCDReader currently makes",
                                        category=DeprecationWarning)
                reader = DCDReader(str(traj_file))

            def read(start, count):
                for ts in reader[start:start + count]:
                    pos_nm = np.array(ts.positions, dtype=np.float64) * 0.1
                    box_nm = (triclinic_vectors(ts.dimensions,
                                                dtype=np.float64) *
                              0.1 if periodic else None)
                    yield pos_nm, box_nm
        else:
            reader = XTCFile(str(traj_file), mode='r')

            def read(start, count):
                reader.seek(start)
                for _ in range(count):
                    frame = reader.read()
                    pos_nm = np.array(frame.x, dtype=np.float64)
                    box_nm = np.array(frame.box,
                                      dtype=np.float64) if periodic else None
                    yield pos_nm, box_nm

        try:
            yield len(reader), read
        finally:
            reader.close()

    def _iter_trajectory_frames(self, traj_file, periodic, n_frames):
        """Stream (positions_nm, box_nm) frames from the trajectory from the
        start, one at a time. Deliberately does not accumulate frames into a
        list: the trajectory can be tens of GB for a full run (every replica /
        direction / lambda window), so unlike _recalc_replica (which reads one
        replica's frames into memory - bounded by construction), this must
        keep memory flat regardless of how many frames the trajectory holds.
        """

        with self._open_trajectory(traj_file, periodic) as (_, read):
            yield from read(0, n_frames)

    def _write_force_group_csv(self, traj_file, periodic, n_frames, system,
                               out_path, force_group_map, progress_interval,
                               label):
        """Build one CPU/GPU Simulation for ``system``, stream every frame of
        the trajectory against it, and write one force-group-energy row per
        frame.

        force_group_map: dict[name -> group value] describing what this
        specific system's forces were actually tagged with (loaded from the
        run's own force_group_name.json, not necessarily the live
        EvbForceGroup enum - see compute_force_group_contributions).
        """
        sim = self._get_simulation(system, self.step_size)
        platformname = sim.context.getPlatform()
        self.ostream.print_info(
            f"Performing recalculation on platform: {platformname.getName()}")
        self.ostream.flush()

        header = ", ".join(f"{name}({value})"
                           for name, value in force_group_map.items())
        with out_path.open('w') as out:
            out.write(header + '\n')
            for i, (pos_nm, box_nm) in enumerate(
                    self._iter_trajectory_frames(traj_file, periodic,
                                                 n_frames)):
                EvbReporter._apply_positions(sim, pos_nm, box_nm)
                line = ""
                for name, value in force_group_map.items():
                    e = sim.context.getState(
                        getEnergy=True,
                        groups={value},
                    ).getPotentialEnergy().value_in_unit(
                        mm.unit.kilojoules_per_mole)
                    line += f"{e}, "
                out.write(line[:-2] + '\n')
                if (i + 1) % progress_interval == 0:
                    self.ostream.print_info(
                        f"Force groups ({label}): {i + 1}/{n_frames} frames")
                    self.ostream.flush()

    def _write_bonded_decomp_csv(self, traj_file, periodic, n_frames, system,
                                 params, out_path, header, progress_interval,
                                 label):
        """Same single-context-at-a-time discipline as
        _write_force_group_csv, but for the per-bonded-term decomposition."""
        sim = self._get_simulation(system, self.step_size)

        with out_path.open('w') as out:
            out.write(header)
            for i, (pos_nm, box_nm) in enumerate(
                    self._iter_trajectory_frames(traj_file, periodic,
                                                 n_frames)):
                EvbReporter._apply_positions(sim, pos_nm, box_nm)
                E = EvbReporter._get_bonded_decomp_energy(sim, params)
                out.write(", ".join(f"{e:.10e}" for e in E) + '\n')
                if (i + 1) % progress_interval == 0:
                    self.ostream.print_info(
                        f"Bonded decomposition ({label}): {i + 1}/{n_frames} "
                        "frames")
                    self.ostream.flush()

    def _write_bonded_params_csv(self, traj_file, periodic, n_frames,
                                 measure_params, out_path, header,
                                 progress_interval):
        """Geometry measurements (bond lengths / angles / dihedrals) for the
        atoms probed by bonded decomposition. Needs no Simulation, only
        positions, so this is a lightweight streaming pass on its own."""
        with out_path.open('w') as out:
            out.write(header)
            for i, (pos_nm, _box_nm) in enumerate(
                    self._iter_trajectory_frames(traj_file, periodic,
                                                 n_frames)):
                line = ""
                for param in measure_params:
                    if len(param) == 2:
                        val = ReactionSystemBuilder.measure_length(
                            pos_nm[param[0]], pos_nm[param[1]])
                    elif len(param) == 3:
                        val = ReactionSystemBuilder.measure_angle(
                            pos_nm[param[0]], pos_nm[param[1]],
                            pos_nm[param[2]])
                    else:
                        val = ReactionSystemBuilder.measure_dihedral(
                            pos_nm[param[0]], pos_nm[param[1]],
                            pos_nm[param[2]], pos_nm[param[3]])
                    line += f"{val:.10e}, "
                out.write(line[:-2] + '\n')
                if (i + 1) % progress_interval == 0:
                    self.ostream.print_info(
                        f"Bonded params: {i + 1}/{n_frames} frames")
                    self.ostream.flush()

    def _write_nb_decomp_csv(self, traj_file, periodic, n_frames, named_systems,
                             out_path, progress_interval):
        """Stream the trajectory once per nonbonded-decomposition system,
        writing NB_decompositions.csv (one column per system, total potential
        energy per frame). named_systems is an ordered list of (name, system)
        with all reactant systems first and all product systems second, so the
        midpoint split EvbDriver._load_output_files performs stays valid. One
        OpenMM context is alive at a time, same discipline as the other writers.
        """
        columns = []
        for name, system in named_systems:
            sim = self._get_simulation(system, self.step_size)
            try:
                energies = []
                for i, (pos_nm, box_nm) in enumerate(
                        self._iter_trajectory_frames(traj_file, periodic,
                                                     n_frames)):
                    EvbReporter._apply_positions(sim, pos_nm, box_nm)
                    energies.append(
                        sim.context.getState(
                            getEnergy=True).getPotentialEnergy().value_in_unit(
                                mm.unit.kilojoules_per_mole))
                    if (i + 1) % progress_interval == 0:
                        self.ostream.print_info(
                            f"NB decomposition ({name}): {i + 1}/{n_frames} "
                            "frames")
                        self.ostream.flush()
            finally:
                # Release the GPU context deterministically
                del sim
                gc.collect()
            columns.append(energies)

        header = ", ".join(name for name, _ in named_systems)
        with out_path.open('w') as out:
            out.write(header + '\n')
            for i in range(n_frames):
                out.write(", ".join(f"{col[i]:.10e}" for col in columns) + '\n')

    def _reconstruct_decomp_atom_indices(self, topology):
        """Recover the ordered solute/reaction-atom particle indices and the
        solvent atom indices from a (reloaded) topology, for post-hoc nonbonded
        decomposition. The builder tags solvent residues SOL / ION
        (ReactionSystemBuilder._add_solvent); everything else is solute."""
        solvent_resnames = ("SOL", "ION")
        reaction_atom_indices = []
        solvent_atom_ids = []
        for atom in topology.atoms():
            if atom.residue.name in solvent_resnames:
                solvent_atom_ids.append(atom.index)
            else:
                reaction_atom_indices.append(atom.index)
        reaction_atom_indices.sort()
        solvent_atom_ids.sort()
        return reaction_atom_indices, solvent_atom_ids

    def _save_regenerated_systems(self, new_systems):
        """Serialize freshly regenerated decomposition systems to the run folder
        as {name}_sys.xml so load_initialisation(load_systems=True) reloads them.
        Deliberately does not touch force_group_name.json: pre-existing systems
        may have been serialized under an older enum, and rewriting that sidecar
        with the current enum would mislabel them."""
        for name, system in new_systems.items():
            out_path = self.run_folder / f"{name}_sys.xml"
            with out_path.open("w", encoding="utf-8") as f:
                f.write(mm.XmlSerializer.serialize(system))
            self.ostream.print_info(f"Saved regenerated system to {out_path}")
        self.ostream.flush()

    def _prepare_decomposition_systems(self,
                                       decompose_nb,
                                       decompose_bonded,
                                       force_group_map=None):
        """Ensure the requested decomposition systems exist on self.systems,
        regenerating (and persisting) any that are missing. Returns the ordered
        list of nonbonded decomposition system names (reactant systems first,
        product systems second), or None when NB decomposition isn't requested.

        force_group_map (name -> integer value at build time, from this run's
        force_group_name.json) is used to identify the reaction-bonded force
        groups correctly even for systems serialized under an older enum.
        """
        newly_generated = {}

        if decompose_bonded and 'reactant_bonded_decomp' not in self.systems:
            builder = ReactionSystemBuilder(ostream=self.ostream)
            rea_bonded = builder._add_bonded_decompositions(
                self.systems['reactant'], force_group_map)
            pro_bonded = builder._add_bonded_decompositions(
                self.systems['product'], force_group_map)
            self.systems['reactant_bonded_decomp'] = rea_bonded
            self.systems['product_bonded_decomp'] = pro_bonded
            newly_generated['reactant_bonded_decomp'] = rea_bonded
            newly_generated['product_bonded_decomp'] = pro_bonded

        nb_decomp_names = None
        if decompose_nb is not None:
            has_nb = any(str(n).startswith('decomp_') for n in self.systems)
            if not has_nb:
                rea_idx, solv_idx = self._reconstruct_decomp_atom_indices(
                    self.topology)
                assert_msg_critical(
                    len(solv_idx) > 0,
                    "decompose_nb requires a solvated configuration, but no "
                    "solvent atoms (residues SOL / ION) were found in the "
                    "topology.")
                builder = ReactionSystemBuilder(ostream=self.ostream)
                builder.reaction_atom_indices = rea_idx
                builder.solvent_atom_ids = solv_idx
                builder.decompose_nb = decompose_nb
                rea_nb = builder._add_nb_decompositions(
                    self.systems['reactant'], 'rea')
                pro_nb = builder._add_nb_decompositions(self.systems['product'],
                                                        'pro')
                self.systems.update(rea_nb)
                self.systems.update(pro_nb)
                newly_generated.update(rea_nb)
                newly_generated.update(pro_nb)
            # (Re)derive the ordered names from whatever is now present, keeping
            # reactant and product halves aligned so the loader's midpoint split
            # matches columns up correctly.
            nb_rea = sorted(
                (n for n in self.systems if str(n).startswith('decomp_rea_')),
                key=lambda n: str(n)[len('decomp_rea_'):])
            nb_pro = sorted(
                (n for n in self.systems if str(n).startswith('decomp_pro_')),
                key=lambda n: str(n)[len('decomp_pro_'):])
            nb_decomp_names = nb_rea + nb_pro

        if newly_generated:
            self._save_regenerated_systems(newly_generated)

        return nb_decomp_names

    def compute_force_group_contributions(self,
                                          configuration,
                                          platform=None,
                                          platform_properties=None,
                                          decompose_nb=None,
                                          decompose_bonded=False,
                                          progress_interval=1000):
        """Compute reactant/product OpenMM force-group energy decompositions
        from a trajectory already sampled by run_replicas(), by replaying
        trajectory.xtc or trajectory.dcd (per trajectory_format).

        Writes ForceGroups_rea.csv / ForceGroups_pro.csv (one row per
        trajectory frame, one column per force group named in this run's own
        force_group_name.json - saved by save_systems_as_xml alongside the
        systems, and preferred over the live EvbForceGroup enum so results
        stay correct even if the enum has since been reordered/extended -
        matching the format EvbDriver._load_output_files already expects)
        into configuration["data_folder"].

        The two finer decompositions are regenerated on demand: if the required
        decomposition systems are not already present in configuration['systems']
        they are built from the reactant/product systems, saved to the run folder
        as unique {name}_sys.xml files (without touching force_group_name.json,
        so pre-existing systems built under an older enum stay correctly
        labelled), and then evaluated against the trajectory:

        - decompose_nb (list of reactant-atom-index groups): writes
          NB_decompositions.csv (solute-solvent Coulomb / LJ contributions). The
          reaction/solvent atom indices needed to build these systems are
          reconstructed from the reloaded topology (solvent residues are named
          SOL / ION). Requires a solvated configuration.
        - decompose_bonded (bool): writes bonded_E1_decomp.csv /
          bonded_E2_decomp.csv (per-bonded-term energies) and bonded_params.csv
          (the corresponding bond length / angle / dihedral values), which uses
          forming_bonds/breaking_bonds.

        Uses the GPU when available (via _get_simulation, same as sampling)
        and only ever holds one system's context alive at a time: builds a
        system, streams the whole trajectory against it from disk, tears it
        down, then builds the next.
        """
        if self.rank != mpi_master():
            return
        assert_msg_critical('openmm' in sys.modules,
                            'openmm is required for EvbFepDriver.')
        assert_msg_critical(
            'MDAnalysis' in sys.modules,
            'MDAnalysis is required for force group decomposition.')

        # Populates temperature / integrator / platform settings that
        # _get_simulation depends on, exactly as run_replicas does (they are
        # not otherwise set outside of an actual sampling run).
        self._apply_configuration_keywords(configuration, platform,
                                           platform_properties)

        cwd = Path.cwd()
        self.data_folder = cwd / configuration["data_folder"]
        self.run_folder = cwd / configuration["run_folder"]
        self.systems = configuration.get("systems")
        self.topology = configuration.get("topology")

        assert_msg_critical(
            self.systems is not None and self.topology is not None,
            "compute_force_group_contributions requires configuration"
            "['systems']/['topology'] to be populated, e.g. via "
            "build_systems() or load_initialisation(..., load_systems=True, "
            "load_top=True).")

        # Force-group values are only meaningful together with the name they
        # meant when these systems were built (EvbForceGroup's auto() values
        # shift whenever the enum is reordered/extended). Prefer the mapping
        # recorded alongside the systems at save time over the live enum, so
        # results stay correct even for systems built under an older
        # EvbForceGroup definition.
        fg_map_path = self.run_folder / "force_group_name.json"
        if fg_map_path.is_file():
            with fg_map_path.open("r", encoding="utf-8") as f:
                force_group_map = json.load(f)
        else:
            self.ostream.print_warning(
                f"No force_group_name.json found in {self.run_folder}; "
                "falling back to the current EvbForceGroup definition, which "
                "may not match how this run's systems were originally built.")
            force_group_map = {fg.name: fg.value for fg in EvbForceGroup}

        traj_file = self._trajectory_path()
        energies_file = self.data_folder / "Energies.csv"
        with open(energies_file) as f:
            n_energy_rows = sum(1 for _ in f) - 1

        trajectory_found = traj_file.is_file()
        assert_msg_critical(
            trajectory_found,
            f"No {traj_file.name} in {self.data_folder} (trajectory_format " +
            f"'{self.trajectory_format}').")
        with self._open_trajectory(traj_file, False) as (n_frames, _):
            pass
        assert_msg_critical(
            n_frames == n_energy_rows,
            f"{traj_file} has {n_frames} frames but {energies_file} has "
            f"{n_energy_rows} rows; they must be row-aligned to compute "
            "force-group contributions.")

        if decompose_bonded:
            assert_msg_critical(
                self.forming_bonds is not None
                and self.breaking_bonds is not None,
                "decompose_bonded=True requires forming_bonds/breaking_bonds "
                "to be set on the configuration.")

        # Regenerate any requested decomposition systems that aren't already
        # present, and persist them to the run folder so a later
        # load_initialisation picks them up. nb_decomp_names is the ordered
        # (all-reactant-then-all-product) list of nonbonded decomposition system
        # names, or None when NB decomposition isn't requested.
        nb_decomp_names = self._prepare_decomposition_systems(
            decompose_nb, decompose_bonded, force_group_map)

        periodic = self.topology.getPeriodicBoxVectors() is not None

        self.ostream.print_info(
            f"Computing force-group contributions from {traj_file} "
            f"({n_frames} frames)")
        self.ostream.flush()

        self._write_force_group_csv(traj_file, periodic, n_frames,
                                    self.systems['reactant'],
                                    self.data_folder / "ForceGroups_rea.csv",
                                    force_group_map, progress_interval,
                                    "reactant")
        self._write_force_group_csv(traj_file, periodic, n_frames,
                                    self.systems['product'],
                                    self.data_folder / "ForceGroups_pro.csv",
                                    force_group_map, progress_interval,
                                    "product")

        if nb_decomp_names is not None:
            self._write_nb_decomp_csv(
                traj_file, periodic, n_frames,
                [(name, self.systems[name]) for name in nb_decomp_names],
                self.data_folder / "NB_decompositions.csv", progress_interval)

        if decompose_bonded:
            # active_atoms must be full-system particle indices, because
            # _get_bonded_decomp_params filters bonded terms by particle index.
            # forming_bonds/breaking_bonds are stored in reactant-fragment-local
            # numbering (0..N of the reactant molecule) and the local->global map
            # (builder's self.reaction_atoms) is not persisted, so they cannot be
            # used here directly. Instead recover the reacting atoms from the EVB
            # Morse bonds, which already hold global indices
            morse_fg = force_group_map.get("REA_MORSE_BOND")
            active = set()
            for state in ("reactant", "product"):
                for force in self.systems[state].getForces():
                    if (force.getForceGroup() == morse_fg
                            and isinstance(force, mm.CustomBondForce)):
                        for i in range(force.getNumBonds()):
                            p1, p2, _ = force.getBondParameters(i)
                            active.add(p1)
                            active.add(p2)
            active_atoms = sorted(active)

            # Sanity check against the fragment-local forming/breaking bonds: the
            # number of distinct reacting atoms should agree. They are per-step
            # collections of pairs (lists of lists after options.json), or
            # flat pairs.
            local_active = set()
            for entry in self.forming_bonds + self.breaking_bonds:
                for item in entry:
                    if isinstance(item, (int, np.integer)):
                        local_active.add(int(item))
                    else:
                        local_active.update(int(a) for a in item)
            if len(active_atoms) != len(local_active):
                self.ostream.print_warning(
                    f"Bonded decomposition: recovered {len(active_atoms)} reacting "
                    f"atoms from the Morse bonds but forming_bonds/breaking_bonds "
                    f"list {len(local_active)} distinct atoms; the per-term "
                    "decomposition may be incomplete.")
                self.ostream.flush()

            reactant_params = EvbReporter._get_bonded_decomp_params(
                self.systems['reactant'], active_atoms)
            product_params = EvbReporter._get_bonded_decomp_params(
                self.systems['product'], active_atoms)
            measure_params = set()
            for force in list(reactant_params.values()) + list(
                    product_params.values()):
                for params in force.values():
                    measure_params.add(params[0])
            measure_params = sorted(measure_params, key=lambda x: (len(x), x))

            rea_header = ", ".join(
                str(param[0]) for force in reactant_params.values()
                for param in force.values()) + '\n'
            pro_header = ", ".join(
                str(param[0]) for force in product_params.values()
                for param in force.values()) + '\n'
            params_header = ", ".join(str(p) for p in measure_params) + '\n'

            self._write_bonded_decomp_csv(
                traj_file, periodic, n_frames,
                self.systems['reactant_bonded_decomp'], reactant_params,
                self.data_folder / "bonded_E1_decomp.csv", rea_header,
                progress_interval, "reactant")
            self._write_bonded_decomp_csv(
                traj_file, periodic, n_frames,
                self.systems['product_bonded_decomp'], product_params,
                self.data_folder / "bonded_E2_decomp.csv", pro_header,
                progress_interval, "product")
            self._write_bonded_params_csv(
                traj_file, periodic, n_frames, measure_params,
                self.data_folder / "bonded_params.csv", params_header,
                progress_interval)

        self.ostream.print_info(
            f"Force-group contributions written to {self.data_folder}")
        self.ostream.flush()

    def _accumulate_deferred_sampling_timing(self, l, replica, direction,
                                             t_window):
        """Record and print one window's sampling time in deferred mode (recalc
        is deferred to the end of the replica)."""
        self._t_window_total += t_window
        self._t_gpu_total += t_window
        self._n_windows += 1
        self.ostream.print_info(
            f"[timing] window l={l} rep={replica} dir={direction} (deferred): "
            f"sampling(GPU) {t_window:.3f}s (recalc batched at end of replica)")
        self.ostream.flush()

    def _accumulate_deferred_recalc_timing(self, replica, n_frames, t_recalc):
        """Record and print one replica's batched recalculation time."""
        self._t_recalc_total += t_recalc
        per_frame = t_recalc / n_frames if n_frames else 0.0
        self.ostream.print_info(
            f"[timing] replica {replica} recalculation(GPU): {t_recalc:.3f}s "
            f"over {n_frames} frames ({per_frame * 1e3:.1f} ms/frame, one GPU "
            "context per system reused across the whole replica)")
        self.ostream.flush()

    def _accumulate_window_timing(self, l, replica, direction, t_window,
                                  comm_during, stall_during, send_during):
        """Record and print the timing breakdown for one sampling window."""
        gpu_time = t_window - comm_during
        extract_during = comm_during - stall_during - send_during
        self._t_window_total += t_window
        self._t_gpu_total += gpu_time
        self._t_comm_total += comm_during
        self._t_stall_total += stall_during
        self._t_send_total += send_during
        self._n_windows += 1
        mode = "async" if self._async else "sync"
        self.ostream.print_info(
            f"[timing] window l={l} rep={replica} dir={direction} ({mode}): "
            f"total={t_window:.3f}s = sampling(GPU) {gpu_time:.3f}s "
            f"+ communication {comm_during:.3f}s "
            f"(stall {stall_during:.3f}s + transfer {send_during:.3f}s "
            f"+ extract {extract_during:.3f}s) "
            f"(check gpu+comm={gpu_time + comm_during:.3f}s)")
        self.ostream.flush()

    def _print_timing_summary(self, reporter_timing):
        """Print the aggregate profiling summary and consistency checks."""
        n = self._n_windows
        if n == 0:
            return
        if self._deferred:
            recalc = self._t_recalc_total
            sampling = self._t_gpu_total
            total = sampling + recalc
            self.ostream.print_info(
                f"[timing] Totals (deferred): sampling(GPU)={sampling:.3f}s over "
                f"{n} windows + recalculation(GPU)={recalc:.3f}s batched per "
                f"replica = {total:.3f}s. Sampling ran without in-loop "
                "recalculation; each replica's frames were re-scored together on "
                "the GPU, reusing one context per system across all the replica's "
                "frames.")
            self.ostream.flush()
            return
        summed = self._t_gpu_total + self._t_comm_total
        extract_total = (self._t_comm_total - self._t_stall_total -
                         self._t_send_total)
        self.ostream.print_info(f"[timing] Totals over {n} sampling windows: "
                                f"window={self._t_window_total:.3f}s, "
                                f"sampling(GPU)={self._t_gpu_total:.3f}s, "
                                f"communication={self._t_comm_total:.3f}s")
        self.ostream.print_info(
            f"[timing] Communication breakdown: "
            f"stall(reporter backpressure)={self._t_stall_total:.3f}s + "
            f"transfer(fence+send)={self._t_send_total:.3f}s + "
            f"extract+pack={extract_total:.3f}s")
        self.ostream.print_info(
            f"[timing] Consistency: sampling+communication={summed:.3f}s vs "
            f"summed window total={self._t_window_total:.3f}s "
            f"(diff {summed - self._t_window_total:+.3e}s)")
        if reporter_timing is not None:
            (energy_time, recv_time, n_frames, n_sims,
             energy_time_max) = reporter_timing
            per_frame = energy_time / n_frames if n_frames > 0 else 0.0
            self.ostream.print_info(
                f"[timing] Reporter rank: energy calculation={energy_time:.3f}s "
                f"over {int(n_frames)} frames "
                f"({per_frame * 1e3:.1f} ms/frame avg, "
                f"{energy_time_max * 1e3:.1f} ms/frame max, "
                f"{int(n_sims)} CPU sims/frame), "
                f"idle in Recv={recv_time:.3f}s")
            self.ostream.print_info(
                "[timing] MPI benefit: the "
                f"{energy_time:.3f}s of energy evaluation ran in parallel with "
                f"the {self._t_gpu_total:.3f}s of GPU sampling at a cost of "
                f"{self._t_comm_total:.3f}s communication; synchronous "
                "reporting would have added the energy time to every window.")
            # Verdict: what actually gates the pipeline. Stall dominating the
            # communication total means the reporter (CPU energy eval) cannot
            # keep up with GPU sampling; transfer dominating would mean the data
            # movement itself is the cost.
            if self._t_comm_total > 0:
                if self._t_stall_total >= self._t_send_total + extract_total:
                    verdict = (
                        "reporter-bound: the CPU energy evaluation is the "
                        "bottleneck (backpressure stall dominates); "
                        "communication/transfer is not the problem")
                else:
                    verdict = ("transfer-bound: data movement dominates the "
                               "communication cost")
                self.ostream.print_info(f"[timing] Verdict: {verdict}.")
        self.ostream.flush()

    def _make_evb_reporters(self, l, append, replica, direction):
        """Build the EVB reporters for one sampling window.

        Synchronous mode returns a single in-process EvbReporter. Async mode
        returns an EvbReporterClient that offloads the core energies to the
        worker.
        """
        if not self._async:
            return [
                self._get_evb_reporter(self.data_folder,
                                       l,
                                       append=append,
                                       replica=replica,
                                       direction=direction)
            ]

        client = EvbReporterClient(
            self.comm,
            self._reporter_worker,
            self.write_step,
            self.topology.getNumAtoms(),
            l,
            replica,
            direction,
            append,
            self.report_forces or self.debug,
            self.report_velocities or self.debug,
            self._shm_ring,
            self._shm_win,
        )
        return [client]

    def _get_simulation(self, system, step_size):
        if self.isothermal:
            if self.NVT_integrator == "variable Langevin":
                integrator = mm.VariableLangevinIntegrator(
                    self.temperature * mmunit.kelvin,  #type: ignore
                    self.langevin_friction / mmunit.picosecond,  #type: ignore
                    self.langevin_tolerance,
                )
            elif self.NVT_integrator == "Langevin":
                integrator = mm.LangevinMiddleIntegrator(
                    self.temperature * mmunit.kelvin,  # type: ignore
                    self.langevin_friction / mmunit.picosecond,  # type: ignore
                    step_size * mmunit.picoseconds,
                )
            elif self.NVT_integrator == "Nose-Hoover":
                if system.getNumParticles() > 100:
                    chain_length = self.nhc_bulk_length
                else:
                    chain_length = self.nhc_small_length

                integrator = mm.NoseHooverIntegrator(
                    self.temperature * mmunit.kelvin,
                    self.nhc_frequency / mmunit.picosecond,
                    step_size * mmunit.picoseconds,
                    chain_length,
                )
            else:
                assert False, "NVT-integrator should be either 'variable Langevin', 'Langevin' or 'Nose-Hoover'"
        else:
            integrator = mm.VerletIntegrator(step_size)

        if self.platform is not None:
            simulation = mmapp.Simulation(
                self.topology,
                system,
                integrator,
                platform=mm.Platform.getPlatformByName(self.platform),
                platformProperties=self.platform_properties,
            )
        else:
            simulation = mmapp.Simulation(
                self.topology,
                system,
                integrator,
            )

        return simulation

    def _get_data_reporter(
        self,
        folder,
        name,
        append=False,
        write_step=-1,
    ):
        if write_step == -1:
            write_step = self.write_step
        state_reporter = mmapp.StateDataReporter(
            str(folder / name),
            self.write_step,
            step=True,
            potentialEnergy=True,
            kineticEnergy=True,
            temperature=True,
            volume=True,
            density=True,
            append=append,
        )
        return state_reporter

    def _get_evb_reporter(
        self,
        folder,
        l,
        name_suffix="",
        append=False,
        write_step=-1,
        replica=0,
        direction=0,
    ):
        if self.report_forces or self.debug:
            f_file = str(folder / f"Forces{name_suffix}.csv")
        else:
            f_file = None
        if self.report_velocities or self.debug:
            v_file = str(folder / f"Velocities{name_suffix}.csv")
        else:
            v_file = None

        evb_reporter = EvbReporter(
            str(folder / f"Energies{name_suffix}.csv"),
            self.write_step,
            self.systems,
            self.topology,
            l,
            self.ostream,
            velocity_file=v_file,
            force_file=f_file,
            append=append,
            replica=replica,
            direction=direction,
        )
        return evb_reporter

    @staticmethod
    def _remove_added_constraints(system, n_keep):
        """Removes the constraints after the first n_keep: those that
        _constrain_H_bonds appended for an equilibration. The system's own
        constraints (rigid water) stay."""
        while system.getNumConstraints() > n_keep:
            system.removeConstraint(system.getNumConstraints() - 1)

    def _constrain_H_bonds(self, system):
        # The harmonic bonds of the system: HarmonicBondForce terms, and the
        # bonds of a lambda-parametric system at its default lambda.
        bonds = []
        for force in system.getForces():
            if isinstance(force, mm.HarmonicBondForce):
                bonds.extend(
                    force.getBondParameters(i)
                    for i in range(force.getNumBonds()))
            else:
                parametric = parametric_harmonic_bonds(force)
                if parametric is not None:
                    bonds.extend(parametric)
        # Pairs constrained already (rigid water) are not constrained twice.
        constrained_H_bonds = {
            tuple(sorted(system.getConstraintParameters(i)[:2]))
            for i in range(system.getNumConstraints())
        }
        count = 0
        for particle1, particle2, length, k in bonds:
            if (system.getParticleMass(particle1).value_in_unit(
                    mmunit.dalton) - 1.007947 < 0.01
                    or system.getParticleMass(particle2).value_in_unit(
                        mmunit.dalton) - 1.007947 < 0.01):
                H_bond = tuple(sorted((particle1, particle2)))
                if H_bond not in constrained_H_bonds:
                    constrained_H_bonds.add(H_bond)
                    system.addConstraint(particle1, particle2, length)
                    count += 1
        self.ostream.print_info(f"Constrained {count} bonds involving H atoms")
        return system

    def _save_state(self,
                    simulation,
                    name,
                    xml=True,
                    chk=True,
                    cif=True,
                    pdb=False):
        if xml:
            chk_file = str(self.run_folder / f"{name}.chk")
            simulation.saveCheckpoint(chk_file)
        if chk:
            xml_file = str(self.run_folder / f"{name}.xml")
            simulation.saveState(xml_file)
        if cif or pdb:
            state = simulation.context.getState(getPositions=True,
                                                enforcePeriodicBox=True)
            positions = np.array(state.getPositions().value_in_unit(
                mm.unit.angstrom))
            topology = self._topology_in_box(state)
            if pdb:
                mmapp.PDBFile.writeFile(
                    topology,
                    positions,
                    open(self.run_folder / f"{name}.pdb", "w"),
                )
            if cif:
                mmapp.PDBxFile.writeFile(
                    topology,
                    positions,
                    open(self.run_folder / f"{name}.cif", "w"),
                )

    def _safe_step(self, simulation, steps, name=""):
        self.ostream.print_info(
            f"Running {name} for {steps} steps for total time: {steps*self.step_size} ps with step size {self.step_size} ps"
        )

        self.ostream.flush()
        if not self.safe_step:
            self.run_steps += steps
            simulation.step(steps)
            state = simulation.context.getState(
                getPositions=True,
                getVelocities=True,
                getForces=self.report_forces or self.debug,
                getEnergy=True,
                enforcePeriodicBox=True,
            )
            return [state]

        states = []
        # potwarning = False
        if steps % self._safe_step_batch != 0:
            self.ostream.print_warning(
                f"Steps {steps} is not a multiple of safe step batch {self._safe_step_batch}, rounding down to {steps - steps % self._safe_step_batch}"
            )
            steps -= steps % self._safe_step_batch
        for i in range(steps // self._safe_step_batch):
            try:
                self.run_steps += self._safe_step_batch
                simulation.step(self._safe_step_batch)
            except Exception as e:
                self.ostream.print_warning(
                    f"Error during simulation step {i}: {e}")
                self.ostream.flush()
                self._save_states(states, simulation, i)
                raise

            #todo only querry velocities and forces if reporting them or debugging
            state = simulation.context.getState(
                getPositions=True,
                getVelocities=True,
                getForces=self.report_forces or self.debug,
                getEnergy=True,
                enforcePeriodicBox=True,
            )
            kin = state.getKineticEnergy()
            kin = kin.value_in_unit(mmunit.kilojoule_per_mole)
            pot = state.getPotentialEnergy()
            pot = pot.value_in_unit(mmunit.kilojoule_per_mole)

            states.append(state)
            if len(states) > self.save_frames:
                states.pop(0)
        return states

    def _save_states(self, states, simulation, step):
        self.ostream.print_info(f"Saving last {len(states)} states")
        self.ostream.flush()
        cwd = Path.cwd()
        path = cwd / self.run_folder

        energies = np.zeros((len(states), len(EvbForceGroup) + 4))

        for j, state in enumerate(states):
            step_num = step - len(states) + j

            if self.save_crash_xml and j % self.xml_crash_save_interval == 0:
                xml_name = f"state_step_{j}_{step_num}"
                with (path / f"{xml_name}.xml").open("w") as f:
                    f.write(mm.XmlSerializer.serialize(state))

            if self.save_crash_pdb and j % self.pdb_crash_save_interval == 0:
                pdb_name = f"state_step_{step_num}"
                positions = np.array(state.getPositions().value_in_unit(
                    mm.unit.angstrom))

                # Make sure that openmm PDB writing doesn't crash when encountering too large values
                positions = np.clip(positions, -9999998, 99999998)
                positions[positions == np.inf] = 99999998
                positions[positions == -np.inf] = -9999998
                positions[positions == np.nan] = 0
                positions = np.nan_to_num(positions,
                                          posinf=99999998,
                                          neginf=-9999998)

                mmapp.PDBFile.writeFile(
                    self._topology_in_box(state),
                    positions,
                    open(self.run_folder / f"{pdb_name}.pdb", "w"),
                )

            kin = state.getKineticEnergy()
            kin = kin.value_in_unit(mmunit.kilojoule_per_mole)
            pot = state.getPotentialEnergy()
            pot = pot.value_in_unit(mmunit.kilojoule_per_mole)
            vol = state.getPeriodicBoxVolume()
            vol = vol.value_in_unit(mmunit.nanometer**3)

            energies[j, 0] = step_num
            energies[j, 1] = kin
            energies[j, 2] = pot
            energies[j, 3] = vol
            try:
                simulation.context.setState(state)
                for k, fg in enumerate(EvbForceGroup):
                    fg_state = simulation.context.getState(
                        getEnergy=True,
                        groups=set([fg.value]),
                    )
                    energy = fg_state.getPotentialEnergy()
                    energy = energy.value_in_unit(mmunit.kilojoule_per_mole)
                    energies[j, k + 4] = energy
            except Exception:
                self.ostream.print_warning(
                    "Encountered error while saving forcegroups, continuing without forcegroups"
                )

        # Combine all saved PDB files into one and remove the sigle ones
        if self.save_crash_pdb:

            output_file = "combined_crash.pdb"
            pdb_pattern = "state_step_*.pdb"
            pdb_files = sorted(self.run_folder.glob(pdb_pattern))
            with (self.data_folder / output_file).open("w") as outfile:
                for model_number, pdb_file in enumerate(pdb_files, start=1):
                    outfile.write(f"MODEL     {model_number}\n")
                    with pdb_file.open("r") as infile:
                        for line in infile:
                            if line.startswith(
                                ('ATOM', 'HETATM', 'TER',
                                 'END')) or (model_number == 1
                                             and line.startswith("CRYST1")
                                             ):  # Skip headers/footers
                                outfile.write(line)
                    outfile.write("ENDMDL\n")
                    pdb_file.unlink()

        header = "step, kinetic, potential, volume,"
        header += EvbForceGroup.get_header()
        np.savetxt(
            self.data_folder / "crash_energies.csv",
            energies,
            delimiter=",",
            header=header,
            fmt="%.5e",
        )


class Timer:

    def __init__(self, total_steps):
        self.start_time = time.time()
        self.total_steps = total_steps
        self.times = []
        self.step = 0

    def start(self):
        self.start_time = time.time()

    def print_time_str(self, step, ostream, message=""):
        time_remaining, elapsed_time = self.calculate_remaining(step)
        total_time = sum(self.times)
        remain_str = self.get_time_str(time_remaining)
        elapsed_str = self.get_time_str(elapsed_time)
        total_elapsed_str = self.get_time_str(total_time)
        print_str = f"Estimated remaining time: {remain_str}, elapsed time since last timing: {elapsed_str}, total elapsed time: {total_elapsed_str}"
        if message:
            print_str = f"{message} {print_str}"
        print_str += f" (step {step} of {self.total_steps} total steps)"
        ostream.print_info(print_str)
        ostream.flush()

    def calculate_remaining(self, step):
        end_time = time.time()
        self.step = step
        elapsed_time = end_time - self.start_time

        self.times.append(elapsed_time)

        if step > 0:
            avg_time_per_step = sum(self.times) / step
        else:
            avg_time_per_step = 0.0
        remaining_steps = max(self.total_steps - self.step, 0)
        estimated_time_remaining = avg_time_per_step * remaining_steps

        self.start_time = time.time()  # reset start time for next step
        return estimated_time_remaining, elapsed_time

    def get_time_str(self, time):

        hours, minutes, seconds = self.convert_seconds(time)
        time_str = f"{hours:02}:{minutes:02}:{seconds:02}"
        return time_str

    @staticmethod
    def convert_seconds(seconds):
        hours = seconds // 3600  # calculate hours
        seconds %= 3600  # update seconds remaining
        minutes = seconds // 60  # calculate minutes
        seconds %= 60  # update seconds remaining
        return int(hours), int(minutes), int(seconds)
