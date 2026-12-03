# Third-party benchmark scenes

The scene files in `scenes/` (`trees.json`, `molecule.json`, `monument.json`)
are inputs to the benchmark suite and originate from the
**Lipschitz Pruning** project (https://github.com/wbrbr/LipschitzPruning):

> Barbier et al. 2025. *Lipschitz Pruning: Hierarchical Simplification of
> Primitive-Based SDFs.* Computer Graphics Forum 44(2). doi:10.1111/cgf.70057

They are redistributed here only as test inputs.
The benchmark tests load them via `PROJECT_SOURCE_DIR / "LipschitzPruning/scenes/<name>.json"`.
Only the scene data is included — none of the third-party renderer source.

## Licenses and attribution

- `trees.json`, `monument.json`: courtesy of Élie Michel, licensed under
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- `molecule.json`: from Galin et al. 2020, *Segment Tracing Using Local
  Lipschitz Bounds*, Computer Graphics Forum 39(2), as distributed with the
  Lipschitz Pruning project under the MIT License, Copyright 2025 Wilhem
  Barbier (see [`LICENCE`](LICENCE) in this folder).

The scene files are unmodified; smooth CSG operators are replaced by hard
ones at load time.
