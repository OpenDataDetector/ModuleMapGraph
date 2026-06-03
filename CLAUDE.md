# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

**ModuleMapGraph (MMG)** is a C++20/CUDA library for track reconstruction in High Energy Physics (HEP). It implements two main algorithms:
1. **Module Map construction** — builds a geometric lookup table (doublet/triplet module pairs) from simulated hit data
2. **Graph Builder** — uses the Module Map to construct a graph of candidate track segments from detector hits

The library targets the ATLAS ITk detector and integrates with [ACTS](https://github.com/acts-project/acts) as a GNN4ITk plugin.

## Build System

The LCG environment is provided by `~/actsdev/main/run_in_env.sh`. Use a plain CMake workflow:

```bash
# Configure
~/actsdev/main/run_in_env.sh cmake -S . -B build -DMMG_USE_CUDA=ON

# Build
~/actsdev/main/run_in_env.sh cmake --build build -j8

# Install
~/actsdev/main/run_in_env.sh cmake --install build
```

The environment script sources `~/actsdev/setup_lcg.sh`, which sets up LCG 107 / gcc13 / el9 along with CUDA, PyTorch, ONNX Runtime, and ccache.

### CMake Options

| Option | Default | Purpose |
|--------|---------|---------|
| `MMG_USE_CUDA` | OFF | Build GPU/CUDA components |
| `MMG_USE_MPI` | OFF | Build MPI distributed version |
| `MMG_WITH_NUMPY_EXPORT` | ON | Export graphs to `.npz` |
| `MMG_WITH_PYTORCH_EXPORT` | OFF | Export graphs to `.pyg` |
| `MMG_ENABLE_TIMING` | OFF | Enable timing instrumentation |
| `MMG_ENABLE_DEBUG` | OFF | Enable debug output |
| `MMG_BUILD_EXECUTABLES` | ON | Build standalone executables |

## Code Architecture

### Directory Layout

```
CPU/          — Core C++ library and executables
  include/MMG/  — Public headers (both .hpp and extension-less)
  src/          — Implementation files
  utils/        — Standalone executable entry points (main() files)
GPU/          — CUDA library (requires MMG_USE_CUDA=ON)
  include/MMG/  — CUDA headers (.cuh + extension-less)
  src/          — CUDA implementation (.cu files)
  utils/        — GPU executable entry points
MPI/          — MPI distributed execution scripts
python/       — Python wrappers and scripts (via Boost.Python)
CI/           — Continuous integration test scripts
  CPU/scripts/  — CPU CI runner scripts
  GPU/scripts/  — GPU CI runner scripts
  acts_integration/ — ACTS/GNN4ITk integration test setup
```

### CPU Library Components

The CPU library is split into four shared libraries linked via the aggregate `ModuleMapGraph::CPU` target:

- **`ModuleMapGraphMMG`** — base utilities: colors, common CLI options, string utils, `parameters` header (defines `data_type1/2` as `double`, epsilon values)
- **`ModuleMapGraphHits`** — hit/spacepoint data model: `Hit`, `Hits`, `SpacePoint`, `TTree_hits`, `TTree_dump`
- **`ModuleMapGraphParticles`** — truth particle data: `Particle`, `Particles`, `TTree_particles`
- **`ModuleMapGraphModuleMap`** — module map data structures: `ModuleDoublet`, `ModuleTriplet`, `ModuleMapTriplet`
- **`ModuleMapGraphGraph`** — graph construction: `Edge`, `Graph`, `GraphCreator`, `GeometricCuts`, strip detector support

### GPU Library

Single shared library `ModuleMapGraph::GPU` (`ModuleMapGraphGPU`) providing CUDA graph construction. Depends on `CPU_deps`. Key CUDA sources: `graph_creator.cu`, `edges.cu`, `quick_sort.cu`, `stream_compaction.cu`, `prescan.cu`.

### Key Data Flow

1. Input: detector hits (CSV or ROOT dump files) + truth particles
2. `ModuleMapCreator.exe` → produces `*.triplets.root` + `*.doublets.root` module map files
3. `GraphBuilder.exe` (CPU) or GPU equivalent → uses module map to build graph from new events
4. Output: graphs as `.npz` (numpy), `.pyg` (PyTorch), or ROOT format

### Header Convention

Headers exist in two forms: `foo.hpp` (standard) and an extension-less `foo` include alongside it. Both are installed. The extension-less files are identical to the `.hpp` files — this is the project's include style.

## Running CI Tests

CI tests require EOS access (ATLAS computing environment). To run locally (requires `$Tracking_path` set to the repo root):

```bash
export Tracking_path=$(pwd)
$Tracking_path/CI/CPU/scripts/run.CI.cpu.sh
```

This runs Module Map tests on CTD2023 and 2024 datasets, then Graph Builder tests. Reference data lives on EOS at `/eos/atlas/atlascerngroupdisk/perf-idtracking/GNN4ITk/`.

## Key Executables

All built to `build/CPU/` (or `build/GPU/`):

| Executable | Purpose |
|------------|---------|
| `ModuleMapCreator.exe` | Build module map from CSV hits/particles |
| `ModuleMapCreatorDouble.exe` | Double-precision variant |
| `ModuleMapFileMergerDouble.exe` | Merge multiple small module maps |
| `GraphBuilder.exe` | Build graphs from hits + module map (CPU) |
| `ModuleMapCyclesCleaner.exe` | Remove cycles from module map |
| `converter.exe` | Convert CSV to ROOT format |

## ACTS Integration

The `CI/acts_integration/` directory contains setup for using MMG as a system library within ACTS (`ACTS_USE_SYSTEM_MODULEMAPGRAPH=ON`). The `CMakeUserPresets.json` there inherits from an ACTS preset (`gitlab-ci-gnn`) and enables CUDA/GNN support.

## Dependencies

- **ROOT** ≥ 6.28 (Core, Geom, GenVector, Hist, Tree, TreePlayer)
- **Boost** ≥ 1.75 (program_options, unit_test_framework, graph, regex; optionally python, numpy)
- **Python + NumPy** (when `MMG_WITH_NUMPY_EXPORT=ON`)
- **CUDA toolkit** (when `MMG_USE_CUDA=ON`)
- **PyTorch/LibTorch** (when `MMG_WITH_PYTORCH_EXPORT=ON`)

All dependencies are provided by the LCG environment sourced via `~/actsdev/main/run_in_env.sh`.
