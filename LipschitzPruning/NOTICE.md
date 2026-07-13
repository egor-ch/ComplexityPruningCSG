# Third-party benchmark scenes

The scene files in `scenes/` (`trees.json`, `molecule.json`, `monument.json`,
`test.json`) are inputs to the benchmark suite and originate from the
**Lipschitz Pruning** project:

> Barbier et al. 2025. *Lipschitz Pruning: Hierarchical Simplification of
> Primitive-Based SDFs.* Computer Graphics Forum 44(2). doi:10.1111/cgf.70057

They are redistributed here only as test inputs, under their original license.
The benchmark tests load them via `PROJECT_SOURCE_DIR / "LipschitzPruning/scenes/<name>.json"`.
Only the scene data is included — none of the third-party renderer source.
