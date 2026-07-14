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
benchmarks/          paper experiments (query/render/complexity/2D-gears) + scenes
test/unit/           unit tests (arithmetic and F-rep)
data/                aggregate benchmark measurements, plotting scripts, figures
cmake/, tools/       build helpers and developer tooling
LipschitzPruning/    third-party benchmark scene inputs (see its NOTICE.md)
```

The benchmark scenes from the paper (Gears, Molecule, Trees, ManySpheres,
ManyGears, Monument) are defined in code under `benchmarks/scenes.hpp`; the
Trees/Molecule/Monument scene data is loaded from `LipschitzPruning/scenes/`.

## Requirements

- A C++20 compiler (gcc >= 12 or clang >= 16)
- CMake >= 3.18
- Boost >= 1.81
- Eigen 3, fmt, range-v3, yaml-cpp; GoogleTest for the tests

Optional: [Conan](https://conan.io/) or [vcpkg](https://vcpkg.io/) for dependency
management.

## Building

With Conan (builds dependencies as needed and runs the unit tests):

```
conan build . --build=missing
```

Without Conan (dependencies must be installed manually):

```
mkdir build && cd build && cmake .. && cmake --build . -j
```

## Running the benchmarks

The benchmarks are separate executables (one per experiment) built under the
`benchmarks` target. Each is a GoogleTest program that runs the pipeline and
writes CSV measurements:

```
cmake --build build --target benchmarks
./build/benchmarks/query_benchmark
```

## Reproducing the results

The `data/` directory contains the aggregate measurements behind the tables and
figures, together with the Python plotting scripts and notebooks used to produce
them (see `data/data_processing/`). Raw per-voxel and per-pixel dumps are not
included because of their size; they can be regenerated from the benchmarks.

## License

Released under the MIT License. See [LICENSE](LICENSE).
