CellRDA-LS — mechanochemical cell motility simulations (C11)
============================================================

CellRDA-LS is a research code for simulating amoeboid cell motility by coupling
reaction–diffusion–advection (RDA) dynamics with a diffuse-interface level-set (LS)
description of cell shape and cytoplasmic flow. The repository contains the exact code
used for our manuscript; we aim for easy, reproducible builds on Linux clusters and
Windows (MinGW-w64).

License: MIT © 2023–2025 Blaž Ivšić — see LICENSE
How to cite: See CITATION.cff.

--------------------------------------------------------------------
Table of contents
--------------------------------------------------------------------
1. Cite
2. Requirements
3. Quick start
4. Build instructions
   4.1 Linux / HPC cluster
   4.2 Windows (MinGW-w64)
   4.3 Custom NetCDF/HDF5 prefix
5. Run
6. Inputs and outputs
7. Reproducibility
8. Performance & options
9. Repository layout
10. Troubleshooting
11. License and third-party notices
12. Contact

--------------------------------------------------------------------
1) Cite
--------------------------------------------------------------------
If you use this software, please cite both the article and this software release.

• Article: Diversity in emergent cell locomotion from the coupling cytosolic and cortical Marangoni flows with reaction–diffusion dynamics, <Journal or preprint>, <Year>. DOI: <paper DOI>. %%Fill
• Software: Use the CITATION.cff metadata.

--------------------------------------------------------------------
2) Requirements
--------------------------------------------------------------------
• Language/standard: C11
• Compilers (tested): GCC ≥ 12, Clang ≥ 16
• Libraries:
  - NetCDF ≥ 4.9 (built with HDF5)
  - HDF5 (brought in by NetCDF)
  - libm (-lm)
• Bundled (vendored): cJSON (MIT) in third_party/cJSON/
• OS (tested): Linux x86_64 (HPC cluster), Windows 10 (MinGW-w64)

--------------------------------------------------------------------
3) Quick start
--------------------------------------------------------------------
Linux / cluster:
    gcc -O3 -std=c11 -fopenmp -Ithird_party/cJSON         src/*.c third_party/cJSON/cJSON.c         -lnetcdf -lhdf5 -lm -o program

    ./program SimulationParameters_1.json InitialConditions_1.nc

--------------------------------------------------------------------
4) Build instructions
--------------------------------------------------------------------

4.1 Linux / HPC cluster
    gcc -O3 -std=c11 -fopenmp -Ithird_party/cJSON         src/*.c third_party/cJSON/cJSON.c         -lnetcdf -lhdf5 -lm -o program

Notes:
• Ensure your NetCDF install is the C library (not only the Fortran bindings).
• If your system NetCDF/HDF5 are not in default search paths, add -I<inc> and -L<lib>
  accordingly or set CPATH / LIBRARY_PATH / LD_LIBRARY_PATH.

4.2 Windows (MinGW-w64)
    gcc -O3 -std=c11 -Ithird_party/cJSON ^
        src\*.c third_party\cJSON\cJSON.c ^
        -lnetcdf -lhdf5 -lhdf5_hl -lm -o program.exe

Notes:
• Some Windows NetCDF builds require -lhdf5_hl explicitly.
• If using prebuilt NetCDF/HDF5, ensure their bin folder is on your PATH at runtime.

4.3 Custom NetCDF/HDF5 prefix
If you installed NetCDF/HDF5 in a non-default location (e.g., %HOME%/apps or $HOME/apps):

Linux:
    INC=$HOME/apps/netcdf/include
    LIB=$HOME/apps/netcdf/lib
    gcc -O3 -std=c11 -fopenmp         -Ithird_party/cJSON -I"$INC"         src/*.c third_party/cJSON/cJSON.c         -L"$LIB" -lnetcdf -lhdf5 -lm -o program
    export LD_LIBRARY_PATH="$LIB:${LD_LIBRARY_PATH}"

Windows (PowerShell example):
    $INC="C:\path\to\netcdf\include"
    $LIB="C:\path\to\netcdf\lib"
    gcc -O3 -std=c11 -Ithird_party/cJSON -I"$INC" `
        src\*.c third_party\cJSON\cJSON.c `
        -L"$LIB" -lnetcdf -lhdf5 -lhdf5_hl -lm -o program.exe
    $env:PATH="$LIB;$env:PATH"

--------------------------------------------------------------------
5) Run
--------------------------------------------------------------------
Basic usage:
    ./program <parameters.json> <initial_conditions.nc>

Example:
    ./program SimulationParameters_1.json InitialConditions_1.nc

Outputs are created per simulation under Solution_X.nc...

--------------------------------------------------------------------
6) Inputs and outputs
--------------------------------------------------------------------
Inputs
• SimulationParameters_X.json — simulation parameters (UTF-8). Parsed via cJSON.
• InitialConditions_X.nc — initial fields in NetCDF (double precision).
  Example input files given under ExampleInputFiles/

Outputs
• *.nc — simulation state and diagnostics in NetCDF.
• Optional .bin / .txt exports (if enabled in parameters).

--------------------------------------------------------------------
7) Reproducibility
--------------------------------------------------------------------
• Release mapping: tag v1.0.0 corresponds to the manuscript results.
• Determinism: set a fixed random seed (if stochastic tracer components are enabled).
  If supported by your build, use e.g. an environment variable Seed=<int> (see main.c).
  This referes only to tracer positions and does not affect the motility simulation results.

--------------------------------------------------------------------
8) Performance & options
--------------------------------------------------------------------
• If parameter Cluster is set to 1 in the SimulationParametersX.json the program runs
  in cluster setting with only ETA printed.

--------------------------------------------------------------------
9) Repository layout
--------------------------------------------------------------------
.
├── CITATION.cff
├── LICENSE
├── NOTICE
├── README.MD
├── src/
│   ├── main.c
│   ├── simulation.c
│   └── simulation.h
├── third_party/
│   └── cJSON/
│       ├── cJSON.c
│       ├── cJSON.h
│       └── LICENSE
└── ExampleInputFiles/
    ├── InitialConditions_1.nc
    └── SimulationParameters_1.json

Note: Filenames above are illustrative—align with your actual structure.

--------------------------------------------------------------------
10) Troubleshooting
--------------------------------------------------------------------
• Link errors for NetCDF/HDF5: ensure correct library order and paths (-L, -I,
  LD_LIBRARY_PATH). On Windows, add -lhdf5_hl if your NetCDF build needs it.
• Runtime “library not found”: add the NetCDF/HDF5 lib (Linux) or bin (Windows)
  directory to your runtime search path.
• Multiple cJSON objects: compile exactly one cJSON.c into your target.
• Different compilers: cross-check -std=c11 support and math flags (-lm on UNIX).

--------------------------------------------------------------------
11) License and third-party notices
--------------------------------------------------------------------
• License: MIT © 2023–2025 Blaž Ivšić. See LICENSE.
• Third-party components (vendored):
  - cJSON — MIT. See third_party/cJSON/LICENSE Also listed in NOTICE.

--------------------------------------------------------------------
12) Contact
--------------------------------------------------------------------
Maintainer: Blaž Ivšić
E-mail: bivsic@irb.hr
Affiliations: Division of Physical Chemistry, Ruđer Bošković Institute, Zagreb;
