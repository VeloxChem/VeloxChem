=======
History
=======

1.0.0 (2026-12-09)
------------------

VeloxChem was presented in 2020
`[1] <https://doi.org/10.1002/wcms.1457>`__ as a program for real and complex linear
response functions at the Hartree–Fock and Kohn–Sham DFT levels, built for
spectroscopy simulations in high-performance computing environments. Since
then, the program has grown well beyond linear response. This release adds
analytical geometric derivatives up to second order, nonlinear response up to
cubic order, solvation models, and a set of workflow tools that connect
quantum chemistry with molecular mechanics and molecular dynamics. The new
features since the 2020 paper are summarized below.

Integrals, SCF and DFT
~~~~~~~~~~~~~~~~~~~~~~

- **Integral engine.** The electron repulsion integral code has been rewritten
  with automatic C++ code generation and SIMD-optimized recursions
  `[2] <https://doi.org/10.1021/acs.jpca.5c04510>`__.
  Integrals over basis functions up to f-type are substantially faster.
- **Effective core potentials (ECPs).** Basis sets with ECPs can now be used
  for heavy elements, together with the geometric derivatives of the ECP
  integrals. All ECP integrals are computed analytically. Currently, def2-ECP
  is supported.
- **DFT numerical integration.** The performance of the numerical integration
  of the exchange–correlation contributions has been greatly improved.
- **Meta-GGA and range-separated functionals.** Exchange–correlation
  functionals are provided through `Libxc`_, now including meta-GGA functionals
  (for example TPSS, SCAN, r2SCAN, M06-L and MN15) and range-separated hybrids
  (for example CAM-B3LYP, LRC-wPBEh, wB97X-D4 and wB97M-D4).
- **Resolution of the identity (RI).** RI-J for pure functionals and RI-JK
  for hybrid functionals and Hartree–Fock speed up the construction of Fock
  matrices. RI is enabled by default when applicable.

Response theory and excited states
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Nonlinear response.** Real and complex quadratic and cubic response
  functions are implemented, with functional support up to meta-GGA. This
  enables simulations of, for example, second-harmonic generation, two-photon
  absorption, three-photon absorption and third-harmonic generation. An
  isotropic tensor-average formulation evaluates the isotropic average of a
  response tensor directly, with far fewer auxiliary Fock matrices than a
  component-by-component evaluation
  `[3] <https://doi.org/10.1063/5.0031851>`__.
- **Excited-state properties.** Excited-state dipole moments are obtained as
  double residues of the quadratic response function, and analytical
  excited-state gradients are available for TDDFT with and without the
  Tamm–Dancoff approximation.

Geometric derivatives and potential energy surfaces
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Gradients.** Analytical nuclear gradients are available for Hartree–Fock
  and DFT in electronic ground and excited states.
- **Hessians and vibrational spectroscopy.** Analytical Hessians are available
  at the Hartree–Fock and DFT levels, giving harmonic vibrational frequencies,
  IR intensities and Raman activities
  `[2] <https://doi.org/10.1021/acs.jpca.5c04510>`__.
- **Geometry optimization.** Structures can be optimized for the ground state
  and for excited states, using the `geomeTRIC`_ optimizer.
- **Transition states.** Transition-state optimization uses `geomeTRIC`_ with
  the analytical Hessian, and the reaction path can be followed with intrinsic
  reaction coordinate (IRC) calculations.
- **Transition-state guesser.** Given reactants and products, the TS-guesser
  builds force fields for both, interpolates between them along the reaction
  coordinate, and predicts a starting structure for the transition-state
  optimization `[4] <https://doi.org/10.1002/jcc.70454>`__.

Environment models
~~~~~~~~~~~~~~~~~~

- **Implicit solvation.** The conductor-like polarizable continuum model
  (CPCM) is available with analytical gradients. The solvation model based on
  density (SMD) is available for energies.
- **Hydrostatic pressure.** The GOSTSHYP method applies hydrostatic pressure to
  a molecular system through Gaussian functions placed on a discretized
  surface around the molecule.
- **Polarizable embedding.** The performance of polarizable embedding has been
  improved. It can be combined with snapshots from molecular dynamics
  trajectories to obtain averaged spectra in an automatized fashion.

Classical methods and workflows
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- **Solvation builder.** Solvates a molecule in a box of explicit solvent with
  or without equilibration. Counterions are added for charged solutes, and
  input files can be generated for `GROMACS`_ and `OpenMM`_ simulations
  `[5] <https://doi.org/10.1021/acs.jpca.5c03187>`__.
- **MOF builder.** Builds molecular dynamics-ready models of metal–organic
  frameworks, including defective and multivariate systems, from topology
  identifiers and linker structures, and generates the force field topologies
  for simulation `[6] <https://doi.org/10.1038/s41524-026-02086-x>`__.
- **Force field generators.** Builds molecular mechanics (MM) force fields
  automatically, with dihedral parameters that can be refitted against QM
  scans. Builds interpolation mechanics (IM) force fields from QM energies,
  gradients and Hessians.
- **Conformer generator.** Enumerates conformers over the combinations of
  dihedral minima of the rotatable bonds and optimizes them with a force
  field. For larger molecules, conformers can instead be sampled from
  high-temperature molecular dynamics.
- **Solvation free energies.** Computes free energies of solvation with free
  energy perturbation in explicit solvent.
- **Empirical valence bond.** Automates EVB calculations of reaction free
  energy profiles across different environments from reactant and product
  structures, with parameters fitted to a reference reaction barrier and
  reaction energy.

References
~~~~~~~~~~

1. Z. Rinkevicius, X. Li, O. Vahtras, K. Ahmadzadeh, M. Brand,
   M. Ringholm, N. H. List, M. Scheurer, M. Scott, A. Dreuw, P. Norman,
   VeloxChem: A Python-driven density-functional theory program for
   spectroscopy simulations in high-performance computing environments,
   *WIREs Comput. Mol. Sci.* **10**, e1457 (2020).
   https://doi.org/10.1002/wcms.1457
2. J. H. Andersen, I. E. Brumboiu, M. Hodecker, X. Li, P. Norman,
   Z. Rinkevicius, VeloxChem: Large-scale DFT calculations of geometric
   derivatives up to second order for simulation of IR spectra, *J. Phys.
   Chem. A* **130**, 569–580 (2026). https://doi.org/10.1021/acs.jpca.5c04510
3. K. Ahmadzadeh, M. Scott, M. Brand, O. Vahtras, X. Li, Z. Rinkevicius,
   P. Norman, Efficient implementation of isotropic cubic response functions
   for two-photon absorption cross sections within the self-consistent field
   approximation, *J. Chem. Phys.* **154**, 024111 (2021).
   https://doi.org/10.1063/5.0031851
4. B. van Hoorn, P. Norman, M. S. G. Ahlquist, From SMILES codes for
   reactants and products to transition states with VeloxChem, *J. Comput.
   Chem.* **47**, e70454 (2026). https://doi.org/10.1002/jcc.70454
5. J. A. de Gracia Triviño, I. E. Brumboiu, D. Carrasco-Busturia, X. Li,
   C. Li, M. Linares, V. Lindfeld, Y. M. Rhee, J. Rune, B. van Hoorn,
   P. Norman, M. S. G. Ahlquist, VeloxChem quantum–classical interoperability
   for modeling of complex molecular systems, *J. Phys. Chem. A* **129**,
   7575–7587 (2025). https://doi.org/10.1021/acs.jpca.5c03187
6. C. Li, M. S. G. Ahlquist, MOFBuilder: automated end-to-end modeling of
   MOF dynamics for high-throughput screening, *npj Comput. Mater.* **12**,
   156 (2026). https://doi.org/10.1038/s41524-026-02086-x

.. _Libxc: https://gitlab.com/libxc/libxc
.. _geomeTRIC: https://github.com/leeping/geomeTRIC
.. _GROMACS: https://gitlab.com/gromacs/gromacs
.. _OpenMM: https://github.com/openmm/openmm
