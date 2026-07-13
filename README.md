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
  wlt/               N^3-tree / forest container utilities
test/                unit tests and benchmark scenes (test/unit/.../scenes.hpp)
data/                aggregate benchmark measurements, plotting scripts, figures
cmake/, tools/       build helpers and developer tooling
```

The six benchmark scenes from the paper (Gears, Molecule, Trees, ManySpheres,
ManyGears, Monument) are defined in code under
`test/unit/geometry_kernel/spatial/scenes.hpp` and `test/unit/research/`.

## Requirements

- A C++20 compiler (gcc >= 12 or clang >= 16)
- CMake >= 3.18
- Boost >= 1.81
- An MPI implementation

Optional: [Conan](https://conan.io/) or [vcpkg](https://vcpkg.io/) for dependency
management.

## Building

With Conan (builds dependencies as needed and runs tests by default):

```
conan build . --build=missing
```

Without Conan (dependencies must be installed manually):

```
mkdir build && cd build && cmake .. && make -j
```

## Reproducing the results

The `data/` directory contains the aggregate measurements behind the tables and
figures, together with the Python plotting scripts and notebooks used to produce
them (see `data/data_processing/`). Raw per-voxel and per-pixel dumps are not
included because of their size; they can be regenerated from the benchmark tests.

## License

Released under the MIT License. See [LICENSE](LICENSE).
