# Complexity-Driven Pruning for Implicit Constructive Solid Geometry

Reference implementation for the paper *"Complexity-Driven Pruning for Implicit
Constructive Solid Geometry"*.

This is a single-threaded CPU reference that builds complexity-driven spatial
hierarchies for implicit CSG models: the global CSG expression is pruned per
voxel using guaranteed range bounds (interval / affine / revised-affine
arithmetic), and octree subdivision is terminated once the *local complexity* of
the pruned expression drops below a user-defined threshold `L_t`. It implements
the three pruning criteria compared in the paper — Boolean (sign-preserving),
Keeter, and Lipschitz (value-preserving) — behind a single criterion-agnostic
pruning pass, plus first-hit ray-casting for visualization.

## Repository layout

```
src/
  arithmetic/        interval (ia), affine (aa), revised-affine (revaa) range models
  geometry_kernel/
    frep/            F-rep primitives and CSG expression representation (RPN)
    spatial/         per-voxel pruning + complexity-driven octree construction
  renderer/          camera, rays, shading for first-hit ray-casting
  util/              bitsets, metaprogramming, serialization helpers
  container/         octree (orthtree) data structure used by the spatial hierarchy
benchmarks/          results_benchmark (Table 2 reproduction) + scene definitions
test/unit/           unit tests (arithmetic and F-rep)
data/                benchmark outputs: Table 2 CSVs + reference renders (see data/README.md)
cmake/               build helper modules
LipschitzPruning/    third-party benchmark scene inputs (see its NOTICE.md)
```

The benchmark scenes from the paper (Gears, Molecule, Trees, ManySpheres,
ManyGears, Monument) are defined in code under `benchmarks/scenes.hpp`; the
Trees/Molecule/Monument scene data is loaded from `LipschitzPruning/scenes/`.

## Requirements

Toolchain and system libraries (install these yourself):

- A C++20 compiler (gcc >= 12 or clang >= 16)
- CMake >= 3.18
- Boost >= 1.81 (header-only components: container, core, math, numeric,
  property_tree)

Project libraries — Eigen 3, fmt, range-v3, yaml-cpp, and GoogleTest for the
tests — are pulled in automatically by [Conan](https://conan.io/); see
[Building](#building). Note that the Conan recipe (`conanfile.py`) does **not**
manage Boost, so Boost must be present on the system.

Installing the toolchain and Boost:

```
# Debian / Ubuntu
sudo apt install build-essential cmake libboost-dev

# macOS (Homebrew)
brew install cmake boost

# Fedora
sudo dnf install gcc-c++ cmake boost-devel
```

Install Conan separately if you use it for the project libraries, e.g.
`pipx install conan` or `pip install conan`.

## Building

With Conan (builds dependencies as needed and runs the unit tests):

```
conan build . --build=missing
```

Without Conan (dependencies must be installed manually):

```
mkdir build && cd build && cmake .. && cmake --build . -j
```

With Docker (a self-contained build on a pinned toolchain; no local Conan, Boost,
or compiler needed — the image bundles them and runs the unit tests during the
build):

```
docker build -t csgp .
docker run --rm csgp             # runs all scenes
docker run --rm csgp Gears       # run a subset (scenes matching "Gears")
```

The full six-scene sweep is memory-hungry (the ManySpheres scene needs well over
8 GB), so give the container enough RAM — e.g. `docker run --memory=16g csgp` —
or run a subset by naming scenes.

## Running the benchmarks

`results_benchmark` runs the pipeline and prints its results table to the
console. It is built under the `benchmarks` target.

With Conan, configure once, then build and run the target. Conan places the
build tree under `build/<build_type>` (e.g. `build/Release`):

```
conan install . --build=missing -s build_type=Release
cmake --preset conan-release
cmake --build build/Release --target benchmarks -j
./build/Release/benchmarks/results_benchmark
```

Without Conan, the manual build tree is used instead:

```
cmake --build build --target benchmarks -j
./build/benchmarks/results_benchmark
```

`results_benchmark` reproduces the paper's Table 2: for each scene it sweeps the
complexity threshold `L_t` at a fixed maximum depth. Run it with no arguments to
run all six scenes, or name one or more scenes (matched case-insensitively as a
substring) to run a subset:

```
./build/Release/benchmarks/results_benchmark                 # all scenes
./build/Release/benchmarks/results_benchmark ManySpheres     # one scene
./build/Release/benchmarks/results_benchmark Gears Molecule  # several scenes
./build/Release/benchmarks/results_benchmark --list          # list scene names
./build/Release/benchmarks/results_benchmark --help          # usage
```

Results are printed and written to `data/` (see [Reproducing the
results](#reproducing-the-results)); each run also saves one render per scene.
`Scene_ManySpheres` is the most memory-hungry (well over 8 GB), so run scenes
individually if you are memory-constrained. The render shading is set via
`CSGP_RENDER_SHADING` — `evaluation` (default; surface normals) or `presentation`
(ambient occlusion) — and drives both the saved image and the reported render
time:

```
CSGP_RENDER_SHADING=presentation ./build/Release/benchmarks/results_benchmark
```

## Reproducing the results

Running `results_benchmark` regenerates the committed data:

- `data/table2/Scene_*.csv` — the per-scene Table 2 measurements (threshold
  sweep at fixed maximum depth: residual complexity, index storage, leaf count,
  construction time, average query time, average render time per pixel).
- `data/renders/Scene_*_<shading>.ppm` — one reference render per scene, in the
  selected shading (the committed set is `evaluation`).

See `data/README.md` for the exact CSV schema. Timings are machine-dependent, so
re-running reproduces the trends rather than the absolute numbers; the octree
structure columns are deterministic. Larger raw per-voxel/per-pixel dumps are not
committed.

## License

Released under the MIT License. See [LICENSE](LICENSE).
