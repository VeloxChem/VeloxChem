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

# C++ classes
from .veloxchemlib import AtomBasis
from .veloxchemlib import BasisFunction
from .veloxchemlib import GtoBlock
from .veloxchemlib import GtoPairBlock
from .veloxchemlib import BlockedGtoPairBlock
from .veloxchemlib import BaseCorePotential
from .veloxchemlib import AtomCorePotential
from .veloxchemlib import T3FlatBuffer
from .veloxchemlib import OverlapDriver
from .veloxchemlib import KineticEnergyDriver
from .veloxchemlib import NuclearPotentialDriver
from .veloxchemlib import NuclearPotentialErfDriver
from .veloxchemlib import ElectricDipoleMomentDriver
from .veloxchemlib import OverlapGeom100Driver
from .veloxchemlib import OverlapGeom200Driver
from .veloxchemlib import OverlapGeom101Driver
from .veloxchemlib import KineticEnergyGeom100Driver
from .veloxchemlib import KineticEnergyGeom200Driver
from .veloxchemlib import KineticEnergyGeom101Driver
from .veloxchemlib import NuclearPotentialGeom010Driver
from .veloxchemlib import NuclearPotentialGeom100Driver
from .veloxchemlib import NuclearPotentialGeom200Driver
from .veloxchemlib import NuclearPotentialGeom110Driver
from .veloxchemlib import NuclearPotentialGeom101Driver
from .veloxchemlib import NuclearPotentialErfGeom100Driver
from .veloxchemlib import NuclearPotentialErfGeom010Driver
from .veloxchemlib import ElectricDipoleMomentGeom100Driver
from .veloxchemlib import ThreeCenterOverlapDriver
from .veloxchemlib import ThreeCenterElectronRepulsionDriver
from .veloxchemlib import ThreeCenterElectronRepulsionGeom100Driver
from .veloxchemlib import ThreeCenterElectronRepulsionGeom010Driver
from .veloxchemlib import TwoCenterElectronRepulsionDriver
from .veloxchemlib import TwoCenterElectronRepulsionGeom100Driver
from .veloxchemlib import EcpDriver
from .veloxchemlib import T4CScreener
from .veloxchemlib import FockGeom1000Driver
from .veloxchemlib import FockGeom2000Driver
from .veloxchemlib import FockGeom1100Driver
from .veloxchemlib import FockGeom1010Driver
from .veloxchemlib import RIFockGradDriver
from .veloxchemlib import XCIntegrator
from .veloxchemlib import XCFunctional
from .veloxchemlib import XCMolecularGradient
from .veloxchemlib import SubMatrix

# for backward compatibility only
from .veloxchemlib import ElectricDipoleIntegralsDriver

# C++ functions
from .veloxchemlib import is_chemical_element
from .veloxchemlib import chemical_element_name
from .veloxchemlib import chemical_element_label
from .veloxchemlib import chemical_element_identifier
from .veloxchemlib import chemical_element_mass
from .veloxchemlib import chemical_element_max_angular_momentum
from .veloxchemlib import available_functionals
from .veloxchemlib import available_pdft_functionals
from .veloxchemlib import mpi_master
from .veloxchemlib import bohr_in_angstrom
from .veloxchemlib import hartree_in_ev
from .veloxchemlib import hartree_in_kcalpermol, hartree_in_kjpermol
from .veloxchemlib import hartree_in_wavenumber, hartree_in_wavenumbers
from .veloxchemlib import dipole_in_debye
from .veloxchemlib import rotatory_strength_in_cgs
from .veloxchemlib import extinction_coefficient_from_beta
from .veloxchemlib import fine_structure_constant
from .veloxchemlib import parse_xc_func
from .veloxchemlib import make_matrix
from .veloxchemlib import make_matrices
from .veloxchemlib import partition_atoms

# C++ enums
from .veloxchemlib import mat_t
from .veloxchemlib import denmat

# Python enums
from .molecularorbitals import molorb

# Python classes
from .atomtypeidentifier import AtomTypeIdentifier
from .seminario import Seminario
from .inputparser import InputParser
from .outputstream import OutputStream
from .matrix import Matrix
from .matrices import Matrices
from .molecule import Molecule
from .molecularbasis import MolecularBasis
from .aodensitymatrix import AODensityMatrix
from .molecularorbitals import MolecularOrbitals
from .rifockdriver import RIFockDriver
from .rijkfockdriver import RIJKFockDriver
from .fockdriver import FockDriver
from .griddriver import GridDriver
from .scfrestdriver import ScfRestrictedDriver
from .scfunrestdriver import ScfUnrestrictedDriver
from .scfrestopendriver import ScfRestrictedOpenDriver
from .gradientdriver import GradientDriver
from .scfgradientdriver import ScfGradientDriver
from .dispersionmodel import DispersionModel
from .xtbdriver import XtbDriver
from .xtbgradientdriver import XtbGradientDriver
from .xtbhessiandriver import XtbHessianDriver
from .optimizationdriver import OptimizationDriver
from .scanplotter import (collect_scan_data, check_scan, plot_scan,
                          save_scan_data, load_scan_data,
                          write_scan_trajectory, pyramidalization)
from .mointsdriver import MOIntegralsDriver
from .mp2driver import Mp2Driver
from .cpcmdriver import CpcmDriver
from .cubicgrid import CubicGrid
from .visualizationdriver import VisualizationDriver
from .excitondriver import ExcitonModelDriver
from .tdaeigensolver import TdaEigenSolver
from .tdaeigensolverunrest import TdaUnrestrictedEigenSolver
from .blockdavidson import BlockDavidsonSolver
from .lreigensolver import LinearResponseEigenSolver
from .lreigensolverunrest import LinearResponseUnrestrictedEigenSolver
from .lrsolver import LinearResponseSolver
from .lrsolverunrest import LinearResponseUnrestrictedSolver
from .cppsolver import ComplexResponseSolver
from .cppsolverunrest import ComplexResponseUnrestrictedSolver
from .tdacppsolver import ComplexResponseTdaSolver
from .c6driver import C6Driver
from .quadraticresponsedriver import QuadraticResponseDriver
from .cubicresponsedriver import CubicResponseDriver
from .shgdriver import ShgDriver
from .tpatransitiondriver import TpaTransitionDriver
from .threepatransitiondriver import ThreePATransitionDriver
from .tpafulldriver import TpaFullDriver
from .tpareddriver import TpaReducedDriver
from .tpareddriver import TpaReducedDriver as TpaDriver
from .espchargesdriver import EspChargesDriver
from .respchargesdriver import RespChargesDriver
from .rspproperty import ResponseProperty
from .rsplinabscross import LinearAbsorptionCrossSection
from .rspcdspec import CircularDichroismSpectrum
from .rspordspec import OpticalRotatoryDispersionSpectrum
from .rsppolarizability import Polarizability
from .rspabsorption import Absorption
from .rspc6 import C6
from .rspshg import SHG
from .rsptpa import TPA
from .rspthg import THG
from .rspthgred import ThgReduced
from .rixsdriver import RixsDriver
from .xpsdriver import XPSDriver
from .localizationdriver import LocalizationDriver
from .mpitask import MpiTask
from .subcommunicators import SubCommunicators
from .peforcefieldgenerator import PEForceFieldGenerator
from .firstorderpropdriver import FirstOrderPropertyDriver
from .firstorderprop import FirstOrderProperties
from .excitedstatemomentdriver import ExcitedStateMomentDriver
from .tddftorbitalresponse import TddftOrbitalResponse
from .tddftgradientdriver import TddftGradientDriver
from .hessiandriver import HessianDriver
from .scfhessiandriver import ScfHessianDriver
from .tddfthessiandriver import TddftHessianDriver
from .cphfsolver import CphfSolver
from .hessianorbitalresponse import HessianOrbitalResponse
from .hessianorbitalresponseunrest import UnrestrictedHessianOrbitalResponse
from .polorbitalresponse import PolOrbitalResponse
from .polarizabilitygradient import PolarizabilityGradient
from .vibrationalanalysis import VibrationalAnalysis
from .mmforcefieldgenerator import MMForceFieldGenerator
from .openmmdriver import OpenMMDriver
from .openmmgradientdriver import OpenMMGradientDriver
from .orbitalviewer import OrbitalViewer
from .densityviewer import DensityViewer
from .numerovdriver import NumerovDriver
from .mmdriver import MMDriver
from .mmgradientdriver import MMGradientDriver
from .symmetryanalyzer import SymmetryAnalyzer
from .solvationbuilder import SolvationBuilder
from .solvationfepdriver import SolvationFepDriver
from .openmmdynamics import OpenMMDynamics
from .excitedstateanalysisdriver import ExcitedStateAnalysisDriver
from .valetanalyzer import ValetAnalyzer
from .evbdriver import EvbDriver
from .reaffbuilder import ReactionForceFieldBuilder
from .evbsystembuilder import EvbSystemBuilder
from .evbsystembuilder import EvbForceGroup
from .evbfepdriver import EvbFepDriver
from .evbdataprocessing import EvbDataProcessing
from .evbreporter import EvbReporter
from .imforcefieldgenerator import IMForceFieldGenerator
from .imdatabasepointcollecter import IMDatabasePointCollecter
from .openmmimdynamics import OpenMMIMDynamics
from .interpolationdriver import InterpolationDriver
from .interpolationdatapoint import InterpolationDatapoint
from .mofbuilder.core.builder import MetalOrganicFrameworkBuilder as MofBuilder
from .imtrustradiusoptimizer import IMTrustRadiusOptimizer
from .conformergenerator import ConformerGenerator
from .tsguesser import TransitionStateGuesser
from .reactionmatcher import ReactionMatcher
from .smddriver import SmdDriver
from .atombdedriver import AtomBdeDriver
from .orbitallocalization import OrbitalLocalizationDriver
from .ensembleparser import EnsembleParser
from .ensembledriver import EnsembleDriver
from .spectrumaverager import SpectrumAverager
# for backward compatibility only
from .cppsolver import ComplexResponseSolver as ComplexResponse
from .tdacppsolver import ComplexResponseTdaSolver as ComplexResponseTDA
from .peforcefieldgenerator import PEForceFieldGenerator as LoPropDriver

from .serenityscfdriver import SerenityScfDriver
from .serenitygradientdriver import SerenityGradientDriver
from .serenitylrrspeigensolver import SerenityLinearResponseSolver
from .serenityexcitedstategradientdriver import SerenityExcitedStateGradientDriver
from .serenityexcitedstategradientdriver import select_adiabatic_manifold_root
from .serenityscfdriver import (SerenityCalculationError,
                                AdiabaticStateSelectionError)
from .openqpscfdriver import OpenQPScfDriver
from .openqpgradientdriver import OpenQPGradientDriver
from .openqpexcitedstatesdriver import OpenQPExcitedStatesDriver
from .openqpexcitedstategradientdriver import OpenQPExcitedStateGradientDriver
from .openqpstatetracker import (OpenQPMRSFStateTracker,
                                 OpenQPStateTrackingResult)
from .transitiondensitytracker import (StateTrackingError,
                                       StateTrackingResult,
                                       StateTrackingStatus,
                                       TransitionDensityTracker)

# Landau-Zener surface hopping
from .wignersampling import WignerSamplingDriver
from .landauzener import (LandauZenerEventDetector, LandauZenerEvent,
                          ThreePointGapFitter, FivePointGapFitter,
                          create_gap_fitter, landau_zener_probability)
from .singletladder import (SingletLadder, SingletLadderError,
                            SingletLadderOptions, build_singlet_ladder)
from .surfacehoppingsettings import SurfaceHoppingSettings
from .surfacehoppingtracker import (StateDescriptors, DescriptorStateTracker,
                                    OverlapStateTracker,
                                    BackendOverlapStateTracker,
                                    IdentityStateTracker,
                                    create_state_tracker,
                                    is_production_tracker,
                                    PRODUCTION_TRACKERS, UNSAFE_TRACKERS)
from .surfacehoppingbackends import (ElectronicSnapshot,
                                     ElectronicBackendAdapter,
                                     OpenQPMRSFAdapter, SerenitySFAdapter,
                                     BackendCapabilityError,
                                     assignment_similarity,
                                     create_backend_adapter,
                                     create_backend_provider,
                                     BACKEND_ADAPTERS)
from .surfacehoppingprovider import (ElectronicStateProvider,
                                     ElectronicStateResult,
                                     VeloxChemStateProvider,
                                     ExternalDriverStateProvider,
                                     BackendStateProvider,
                                     StateIndexConverter)
from .surfacehoppingrescaler import SurfaceHopMomentumRescaler
from .surfacehoppingdynamics import (LandauZenerSurfaceHoppingDynamics,
                                     SurfaceHoppingError)

# Python functions
from .errorhandler import assert_msg_critical
from .features import print_features
from .oneeints import compute_overlap_integrals
from .oneeints import compute_kinetic_energy_integrals
from .oneeints import compute_nuclear_potential_integrals
from .oneeints import compute_electric_dipole_integrals
from .oneeints import compute_linear_momentum_integrals
from .oneeints import compute_angular_momentum_integrals
from .resultsio import read_molecule_and_basis, read_results

# Version
from ._version import __version__

# Environment variable: basis set path, number of OpenMP threads
from .environment import (set_vlxbasispath, get_basis_path, set_vlxdatapath,
                          get_data_path, set_omp_num_threads)

set_vlxbasispath()
set_vlxdatapath()
set_omp_num_threads()
