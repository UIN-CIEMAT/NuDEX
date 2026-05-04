# NuDEX AI Assistant Instructions

## Project Overview
NuDEX (Nuclear DE-eXcitation code) is a C++ toolkit for generating de-excitation cascades of atomic nuclei. The project follows a modular architecture with core components in `src/` and `include/` directories, plus specific applications in `applications/`.

## Key Components

### Core Classes
- `NuDEXStatisticalNucleus`: Central class managing nuclear level schemes and transitions
- `NuDEXLevelDensity`: Handles nuclear level density calculations
- `NuDEXInternalConversion`: Manages internal conversion coefficients
- `NuDEXPSF`: Photon strength function calculations
- `NuDEXRandom`: Random number generation utilities

### Application Structure
- Source files (.cc) in `src/` with corresponding headers (.hh) in `include/`
- Applications are standalone executables built using the core library
- Two main applications: `NuDEX_NCaptureCascadeGenerator01` and `NuDEX_DecayCascadeGenerator01`

## Development Workflow

### Build Process
- Requires ROOT (CERN) framework integration
- Compile from `applications/` directory using g++
- Standard command pattern:
```sh
g++ -std=c++11 ../src/*.cc <application>.cc `root-config --libs --cflags` -I../include/ -o <application>
```

### Data Dependencies
- Requires NuDEX data library from https://github.com/UIN-CIEMAT/NuDEXlib
- Library contains nuclear data for ~3000 nuclei
- Data sources: RIPL-3 and ENSDF databases

## Code Patterns

### Data Structures
- Nuclear levels represented by `Level` struct with energy, spin, parity properties
- Known nuclear levels use `KnownLevel` struct with additional decay information
- Energy units consistently in MeV, time units in seconds

### Memory Management
- Uses standard C++ containers (std::vector) for dynamic collections
- Manual memory management for arrays in some components

## Best Practices
- Follow existing error handling patterns using conditional checks
- Maintain unit consistency (MeV for energy, seconds for time)
- Document physical parameters and algorithms in code comments
- Use ROOT framework idioms for I/O and data analysis

## Working with the Code
1. Always verify ROOT framework compatibility
2. Test modifications with both application types
3. Reference the user manual in `docs/` for detailed algorithms
4. Pay attention to numerical precision in physics calculations