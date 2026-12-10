<p align="center">
  <h1 align="center">MOSE</h1>
  <p align="center"><b>Multipurpose Open Solver for ideal-gas Equations</b></p>
</p>

<p align="center">
  <img src="https://zenodo.org/badge/1239594391.svg" alt="DOI: https://doi.org/10.5281/zenodo.20201352">
  <a href="https://open-hydra.github.io/MOSE/"><img src="https://img.shields.io/badge/docs-online-brightgreen.svg" alt="Documentation"></a>
  <img src="https://img.shields.io/badge/language-Fortran-734f96.svg" alt="Language: Fortran">
  <a href="https://github.com/open-hydra/MOSE/blob/main/LICENSE"><img src="https://img.shields.io/badge/license-GPLv3-blue.svg" alt="License: GPLv3"></a>
</p>

---

MOSE is an open-source compressible flow solver for the Euler and Navier–Stokes equations on multi-block structured grids. Written in modern Fortran, it targets a wide range of inviscid and viscous compressible flow problems — from classical shock-tube benchmarks to turbulent reacting flows with finite-rate chemistry and soot formation.

## Features

- **Compressible Euler & Navier–Stokes**: steady and time-accurate computations on multi-block structured grids, with
  block connections, chimera faces, periodicity and axisymmetric wedges.
- **Numerics**: MUSCL reconstruction with five limiters, fifteen Riemann solvers, low-Mach preconditioning.
- **Time integration**: explicit Runge–Kutta, local time stepping, a multirate integrator for time-accurate runs, and
  an FAS multigrid cycle for steady runs.
- **Turbulence**: RANS closures Spalart–Allmaras (with rotation/curvature corrections), Menter SST, Wilcox k-ω 2006,
  SSG/LRR-ω, QCR2000.
- **Reacting gases**: multi-species gases with mixture-averaged diffusion, finite-rate kinetics or chemical
  equilibrium.
- **Boundaries**: inlets and outlets, a choked nozzle, a manifold, ablating and pyrolysing walls, SRM grains, walls in a
  rotating frame.
- **Parallel execution**: OpenMP and MPI, alone or together.
- **Input and output**: Tecplot (ASCII and binary) and VTK solutions, wall files, probes, exact restarts.

## Quick Start

### Prerequisites

| Requirement | Details |
|---|---|
| **CMake** | ≥ 3.23 |
| **Fortran compiler** | GNU (`gfortran`) or Intel/oneAPI (`ifort` / `ifx`) |
| **C/C++ compiler** | Required, whatever the options: the CMake project of MOSE enables C and C++ |

### Build

```bash
git clone --recurse-submodules https://github.com/open-hydra/MOSE.git
cd MOSE

# Build with GNU compilers and OpenMP
./install.sh build --compilers=gnu --use-openmp

# — or with Intel compilers and full feature set —
./install.sh build --compilers=intel --use-openmp --use-mpi --use-tecio --use-sundials --use-cantera
```

The executable is placed in `bin/MOSE`.

See the [Installation Guide](https://open-hydra.github.io/MOSE/getting-started/installation/) for all build options, CMake presets, and troubleshooting.

### Run the Sod Shock Tube

```bash
cd test/1D/Sod79
./MOSE.sh test
```

See the [Quick Start](https://open-hydra.github.io/MOSE/getting-started/quick-start/) for a full walkthrough.


## Dependencies

MOSE is built on top of several companion libraries:

| Library | Role |
|---|---|
| [FLINT](https://github.com/MarcoGrossi92/FLINT) | Thermodynamic and chemical kinetics database |
| [ORION](https://github.com/MarcoGrossi92/ORION) | Multi-format I/O (Tecplot, VTK, Plot3D) |
| [OSLO](https://github.com/MarcoGrossi92/OSLO) | ODE solver library (stiff chemistry integration) |
| [FiNeR](https://github.com/szaghi/FiNeR) | INI configuration file parser |

Optional external libraries: **OpenMP**, **MPI**, **SUNDIALS**, **Cantera**, **TecIO**.

## Project Structure

```
MOSE/
├── src/
│   ├── app/           # Main application
│   └── lib/           # Solver library sources
├── lib/               # Dependencies (ORION, OSLO, FLINT releases; FiNeR submodule)
├── test/              # Test suite (CTest) and verification & validation cases
│   ├── 1D/ 2D/ 3D/    #   cases by dimension
│   ├── checks/        #   checks of the boundaries, connections, inputs and outputs
│   ├── unit/          #   unit tests
│   ├── multirate/     #   multirate integrator
│   └── mpi/           #   MPI tests
├── docs/              # documentation source (Zensical, mkdocs.yml)
├── cmake/             # CMake modules
├── install.sh         # Build helper script
└── CMakeLists.txt
```

## Documentation

Full documentation is available at **[open-hydra.github.io/MOSE](https://open-hydra.github.io/MOSE/)**, covering:

- Installation & quick start
- User guide & input file reference
- Verification & validation results
- Theory guide (governing equations, numerical methods, turbulence models)

## License

MOSE is free and open-source software released under the [GNU General Public License v3.0](LICENSE).
