# DFT software for heterogeneous catalysis

This survey covers widely used periodic, molecular and electrochemical
packages. The links point to the underlying projects or manuals. The
right column distinguishes working Q-Robot features from proposed work.
The comparison concerns research workflows. Q-Robot does not ship these
solvers. Geometry import does not transfer electronic settings.

## Periodic materials and surfaces

| Software | Useful capability | Q-Robot application |
| --- | --- | --- |
| [VASP](https://vasp.at/wiki/index.php/POSCAR) | Per-atom mobility flags and common input/output structure conventions | Available. Inspect constraints, compare adsorption geometry and read optional HDF5 quantities. |
| [Quantum ESPRESSO](https://www.quantum-espresso.org/Doc/INPUT_PW.html) | Explicit lattice, position and species cards | Available. Read pw.x input geometry via ASE with .pwi or CLI --format espresso-in. |
| [GPAW](https://gpaw.readthedocs.io/documentation/basic.html) | Python workflows with several basis representations | Available. Reuse ASE geometry independently of the calculator. Future reports should record basis and grid convergence. |
| [CP2K](https://www.cp2k.org/) | Mixed Gaussian and plane waves, dynamics and path searches | Proposed. Compare adsorbate height distributions in explicit-solvent trajectories. |
| [FHI-aims](https://fhi-aims.org/) | All-electron numerical atom-centered orbitals | Available. Inspect geometry.in through the CLI. Record basis tiers separately in future comparisons. |
| [CASTEP](https://www.castep.org/) | Solid-state vibrational and spectroscopic properties | Available. Read .cell geometry. Proposed. Compare adsorbed CO vibrational shifts with experimental spectra. |
| [ABINIT](https://www.abinit.org/) | Perturbation theory and vibrational response | Proposed. Track displacement, mesh and force-constant provenance per phonon calculation. |
| [SIESTA](https://www.siesta-project.org/SIESTA_MATERIAL/Docs/Manuals/siesta-MaX-1.0-3.pdf) | Localized atomic orbitals | Proposed. Compare basis convergence for large supported clusters. |
| [OpenMX](https://www.openmx-square.org/whatisopenmx.html) | Localized pseudoatomic orbitals | Proposed. Preserve element and basis labels in site-resolved comparisons. |
| [WIEN2k](https://susi.theochem.tuwien.ac.at/) | Full-potential augmented plane waves | Proposed. Track all-electron benchmark geometries and magnetic moments. |
| [CRYSTAL](https://www.crystal.unito.it/include/manuals/crystal23.pdf) | Periodic Gaussian basis calculations | Proposed. Distinguish surface and bulk periodicity in oxide benchmarks. |
| [BAND](https://www.scm.com/doc.2026/BAND/General/Introduction.html) | Periodic DFT including surfaces | Available. Slab measurements explicitly limit periodic images to the surface plane. No BAND file parser. |
| [JDFTx](https://jdftx.org/FixedPotential.html) | Fixed-potential electrochemistry | Proposed. Store potential reference, electrolyte and charge convention with each energy. |
| [QuantumATK](https://docs.quantumatk.com/manual/NEGFDevice.html) | Device calculations with open boundaries | Proposed. Label transport and surface directions independently. |
| [Octopus](https://www.octopus-code.org/17/about/index.html) | Real-space electron dynamics | Proposed. Compare time-dependent charge response around adsorbates. |

## Molecular references and cluster benchmarks

| Software | Useful capability | Q-Robot application |
| --- | --- | --- |
| [ORCA](https://www.faccts.de/docs/orca/6.0/tutorials/react/nebts.html) | NEB-TS transition-state searches | Proposed. Connect path maxima to a separate saddle search and mode verification. |
| [Gaussian](https://gaussian.com/g16/gpus.pdf) | Accelerated molecular DFT calculations | Proposed. Track gas reference geometry, spin, functional and basis together. |
| [NWChem](https://nwchemgit.github.io/Capabilities.html) | Molecular and plane-wave methods | Proposed. Compare finite-cluster and periodic boundary assumptions side by side. |
| [PySCF](https://pyscf.org/) | Scriptable electronic structure calculations | Available. Importable report functions with explicit arguments for automated workflows. No PySCF calculation backend. |
| [ADF](https://www.scm.com/doc.2026/Tutorials/Analysis/EDA.html) | Fragment energy decomposition | Proposed. Define adsorbate and support fragments with explicit charge and spin. |
| [Q-Chem](https://manual.q-chem.com/4.4/sect-DFT.html) | Molecular density functionals | Proposed. Compare gas-phase reference sensitivity to functional choice. |
| [TURBOMOLE](https://www.turbomole.org/downloads/doc/Turbomole_Manual_751.pdf) | Basis and functional choices for molecular DFT | Proposed. Store basis metadata with supported-cluster calculations. |

## Shared tools and next priorities

1. **Available now.** [ASE](https://docs.ase-lib.org/_modules/ase/build/surface.html)
   supplies the example slab and structure conversion. [py4vasp](https://vasp.at/py4vasp/latest/)
   reads VASP HDF5. The [cross-platform guide](catalysis.md) gives working examples.
2. **Next.** Use [pymatgen adsorption transformations](https://pymatgen.org/pymatgen.transformations.html)
   to propose symmetry-distinct sites. Validate terrace, step and alloy cases
   independently before assigning site types automatically.
3. **Next.** Use [AiiDA's provenance model](https://aiida.net/feature/data-provenance/)
   as a reference for linking slab, gas, adsorbed and transition-state runs.
   Require atom balance, matched energy definitions, compatible methods and
   convergence evidence before reporting reaction or adsorption energies.
