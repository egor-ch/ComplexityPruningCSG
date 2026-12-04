# Complexity-Driven Construction of Sparse Hierarchies for Implicit Constructive Solid Geometry

Reference implementation for the paper *"Complexity-Driven Construction of Sparse Hierarchies for Implicit
Constructive Solid Geometry"*.

This is a single-threaded CPU reference that builds complexity-driven spatial
hierarchies for implicit CSG models: the global CSG expression is pruned per
voxel using guaranteed range bounds (interval / affine / revised-affine
arithmetic), and octree subdivision is terminated once the *local complexity* of
the pruned expression drops below a user-defined threshold `L_t`. It implements
the three pruning criteria compared in the paper — Boolean (sign-preserving),
and tape (Keeter [[2020]](https://doi.org/10.1145/3386569.3392429)) and Lipschitz
(Barbier et al. [[2025]](https://doi.org/10.1111/cgf.70057)), both value-preserving —
behind a single criterion-agnostic pruning pass, plus first-hit ray-casting for visualization.


## Scenes

The benchmark comprises six CSG scenes of increasing complexity — the models from
the paper's Fig. 7 and Table 2. `N` is the global complexity: the number of tokens
(primitives and operators) in the CSG expression. The renders below use the
`presentation` shading (see [Running the benchmarks](#running-the-benchmarks)).

| Scene | Preview | Primitives | `N` | Description |
| :-- | :-: | --: | --: | :-- |
| **Gears** | <img src="doc/images/gears.png" width="120" alt="Gears render"> | 252 | 506 | CSG gear assembly, inspired by the gears example of Keeter [[2020]](https://doi.org/10.1145/3386569.3392429). |
| **Molecule** | <img src="doc/images/molecule.png" width="120" alt="Molecule render"> | 1,001 | 2,001 | Molecular surface from Galin et al. [[2020]](https://doi.org/10.1111/cgf.13951). |
| **Trees** | <img src="doc/images/trees.png" width="120" alt="Trees render"> | 1,116 | 2,231 | Procedural trees, in the sharp-Boolean setup of Barbier et al. [[2025]](https://doi.org/10.1111/cgf.70057). |
| **ManySpheres** | <img src="doc/images/manyspheres.png" width="120" alt="ManySpheres render"> | 2,744 | 5,487 | Stress test of thousands of spheres; local complexity collapses to a single sphere. |
| **ManyGears** | <img src="doc/images/manygears.png" width="120" alt="ManyGears render"> | 15,004 | 30,128 | Stress test that repeats the Gears motif many times. |
| **Monument** | <img src="doc/images/monument.png" width="120" alt="Monument render"> | 18,800 | 38,039 | Architectural monument, in the sharp-Boolean setup of Barbier et al. [[2025]](https://doi.org/10.1111/cgf.70057). |

Full per-scene measurements are in the [Results](#results) section below.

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
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

Pass `-DCMAKE_BUILD_TYPE=Release` explicitly: in a git checkout the build type
otherwise defaults to `Debug`, which is unoptimized and makes the benchmarks
far slower than the reported timings.

With Docker (a self-contained build on a pinned toolchain; no local Conan, Boost,
or compiler needed — the image bundles them and runs the unit tests during the
build):

```
docker build -t csgp .
docker run --rm csgp             # runs all scenes
docker run --rm csgp Gears       # run a single scene
```

Memory-heavy runs need more RAM than Docker's default; raise it with `--memory`,
e.g. `docker run --memory=16g csgp` (see [Running the
benchmarks](#running-the-benchmarks) for which scenes are heavy).

## Running the benchmarks

`results_benchmark` reproduces the paper's Table 2: for each scene it sweeps the
complexity threshold `L_t` at a fixed maximum depth, printing a results table and
writing it to `data/` (see [Results](#results)). It is built under the
`benchmarks` target.

With Conan, configure once, then build and run the target. Conan places the
build tree under `build/<build_type>` (e.g. `build/Release`):

```
conan install . --build=missing -s build_type=Release
cmake --preset conan-release
cmake --build build/Release --target benchmarks -j
./build/Release/benchmarks/results_benchmark
```

Without Conan, the manual build tree is used instead (configured as Release, as
shown in [Building](#building)):

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target benchmarks -j
./build/benchmarks/results_benchmark
```

Run it with no arguments to run all six scenes, or name one or more scenes
(exact names, case-insensitive, `Scene_` prefix optional) to run a subset:

```
./build/Release/benchmarks/results_benchmark                 # all scenes
./build/Release/benchmarks/results_benchmark ManySpheres     # one scene
./build/Release/benchmarks/results_benchmark Gears Molecule  # several scenes
./build/Release/benchmarks/results_benchmark --list          # list scene names
./build/Release/benchmarks/results_benchmark --help          # usage
```

The pruning criterion defaults to `boolean`, the criterion used for Table 2.
Select another with `-c` / `--criterion` (`boolean`, `tape`, or `lipschitz`);
non-Boolean runs write their CSV and render with a `_<criterion>` suffix (e.g.
`Scene_Gears_lipschitz.csv`), so they do not overwrite the Table 2 outputs:

```
./build/Release/benchmarks/results_benchmark --criterion lipschitz Gears
./build/Release/benchmarks/results_benchmark -c tape                 # all scenes
```

Each run also saves one render per scene.
`Scene_ManySpheres` is the most memory-hungry (well over 8 GB), so run scenes
individually if you are memory-constrained. The render shading is set via
`CSGP_RENDER_SHADING` — `evaluation` (default; surface normals) or `presentation`
(ambient occlusion) — and drives both the saved image and the reported render
time:

```
CSGP_RENDER_SHADING=presentation ./build/Release/benchmarks/results_benchmark
```

## Results

The paper's Table 2 — the effect of the complexity threshold `L_t` on hierarchy
size and runtime at a fixed maximum depth `K_max = 10`. For each scene, `L̃` is the
maximum residual complexity, `M` the index storage, and `T_c`, `T̄`, `T̄_r` the
construction, average query, and average per-pixel render times; `L_t = ∞` is the
unpruned baseline. These are the paper's reported numbers on its hardware, so the
timings are machine-specific; the structural columns (`L̃`, `M`, `# Leaves`) are
deterministic and reproduce exactly.

<details><summary><b>Gears</b></summary>

| L_t | L̃ | M (MB) | # Leaves | T_c (ms) | T̄ (ns) | T̄_r (µs) |
| --: | --: | --: | --: | --: | --: | --: |
| 64 | 64 | 0.01 | 148 | 1.93 | 253.14 | 16.90 |
| 32 | 32 | 0.01 | 442 | 2.86 | 120.10 | 8.81 |
| 16 | 16 | 0.03 | 1,471 | 5.05 | 61.41 | 3.53 |
| 8 | 8 | 0.05 | 6,000 | 10.16 | 45.29 | 2.30 |
| 4 | 5 | 0.32 | 85,338 | 67.49 | 42.49 | 1.80 |
| 2 | 5 | 1.79 | 598,137 | 348.62 | 44.29 | 1.77 |
| 0 | 5 | 7.70 | 3,874,172 | 1848.58 | 46.49 | 2.03 |
| ∞ | – | – | – | – | 11599.10 | 220.74 |

</details>

<details><summary><b>Molecule</b></summary>

| L_t | L̃ | M (MB) | # Leaves | T_c (ms) | T̄ (ns) | T̄_r (µs) |
| --: | --: | --: | --: | --: | --: | --: |
| 64 | 63 | 0.05 | 841 | 18.43 | 430.88 | 32.33 |
| 32 | 31 | 0.06 | 1,849 | 22.27 | 218.77 | 19.70 |
| 16 | 15 | 0.06 | 3,991 | 26.07 | 119.88 | 10.68 |
| 8 | 7 | 0.08 | 9,528 | 32.14 | 86.79 | 7.23 |
| 4 | 5 | 0.16 | 32,145 | 51.19 | 74.13 | 5.26 |
| 2 | 5 | 1.74 | 539,120 | 334.58 | 70.16 | 4.64 |
| 0 | 5 | 15.68 | 9,122,485 | 4209.32 | 72.55 | 6.35 |
| ∞ | – | – | – | – | 39370.60 | 2420.74 |

</details>

<details><summary><b>Trees</b></summary>

| L_t | L̃ | M (MB) | # Leaves | T_c (ms) | T̄ (ns) | T̄_r (µs) |
| --: | --: | --: | --: | --: | --: | --: |
| 64 | 61 | 0.04 | 631 | 8.26 | 322.54 | 12.00 |
| 32 | 31 | 0.05 | 1,793 | 13.32 | 197.18 | 6.43 |
| 16 | 15 | 0.07 | 5,559 | 20.47 | 124.53 | 4.01 |
| 8 | 11 | 0.15 | 22,723 | 40.93 | 95.39 | 2.73 |
| 4 | 11 | 0.63 | 155,492 | 130.49 | 63.83 | 2.39 |
| 2 | 11 | 2.85 | 943,916 | 551.81 | 65.21 | 1.78 |
| 0 | 11 | 16.04 | 9,017,338 | 3741.05 | 72.98 | 2.41 |
| ∞ | – | – | – | – | 48837.20 | 944.47 |

</details>

<details><summary><b>ManySpheres</b></summary>

| L_t | L̃ | M (MB) | # Leaves | T_c (ms) | T̄ (ns) | T̄_r (µs) |
| --: | --: | --: | --: | --: | --: | --: |
| 64 | 61 | 0.16 | 2,696 | 44.32 | 618.95 | 44.85 |
| 32 | 31 | 0.15 | 3,669 | 47.55 | 403.89 | 29.53 |
| 16 | 15 | 0.15 | 3,942 | 46.99 | 359.76 | 19.09 |
| 8 | 7 | 0.18 | 19,468 | 69.88 | 199.68 | 11.32 |
| 4 | 3 | 0.20 | 34,070 | 79.64 | 173.48 | 7.97 |
| 2 | 1 | 0.30 | 126,491 | 136.48 | 179.63 | 6.37 |
| 0 | 1 | 107.04 | 65,688,288 | 30175.66 | 331.79 | 8.02 |
| ∞ | – | – | – | – | 109000.00 | 9709.60 |

</details>

<details><summary><b>ManyGears</b></summary>

| L_t | L̃ | M (MB) | # Leaves | T_c (ms) | T̄ (ns) | T̄_r (µs) |
| --: | --: | --: | --: | --: | --: | --: |
| 64 | 63 | 0.36 | 9,136 | 209.00 | 57.91 | 27.27 |
| 32 | 31 | 0.61 | 25,068 | 258.71 | 49.13 | 17.04 |
| 16 | 15 | 0.93 | 69,672 | 339.98 | 46.63 | 7.95 |
| 8 | 11 | 1.54 | 196,736 | 480.72 | 44.65 | 6.61 |
| 4 | 11 | 2.04 | 289,864 | 556.13 | 44.34 | 6.38 |
| 2 | 11 | 2.18 | 323,828 | 577.73 | 44.85 | 6.36 |
| 0 | 11 | 2.39 | 453,160 | 626.95 | 44.50 | 6.40 |
| ∞ | – | – | – | – | 871698.00 | 35693.20 |

</details>

<details><summary><b>Monument</b></summary>

| L_t | L̃ | M (MB) | # Leaves | T_c (ms) | T̄ (ns) | T̄_r (µs) |
| --: | --: | --: | --: | --: | --: | --: |
| 64 | 75 | 1.19 | 16,304 | 293.20 | 276.12 | 26.26 |
| 32 | 75 | 2.57 | 66,375 | 447.51 | 152.58 | 16.28 |
| 16 | 75 | 6.02 | 289,794 | 845.19 | 112.03 | 11.22 |
| 8 | 75 | 11.22 | 879,397 | 1496.32 | 88.27 | 8.90 |
| 4 | 75 | 18.03 | 2,433,131 | 2617.62 | 82.04 | 8.07 |
| 2 | 75 | 31.37 | 6,109,678 | 4677.62 | 79.50 | 7.98 |
| 0 | 75 | 50.06 | 15,905,870 | 8811.33 | 82.64 | 8.71 |
| ∞ | – | – | – | – | 1337820.00 | 50513.60 |

</details>

Running `results_benchmark` regenerates this data locally — `data/table2/*.csv`
(one CSV per scene) and one reference render per scene in `data/renders/*.ppm` —
neither of which is committed (see `data/README.md`). Your timings will differ
from the paper's; the structural columns should match.

## License

Released under the MIT License. See [LICENSE](LICENSE).
