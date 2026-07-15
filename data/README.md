# Benchmark data

Everything under `table2/` and `renders/` is generated locally by
`results_benchmark` (see the repository README) and is **not committed** — it is
gitignored, and re-running the benchmark overwrites it. The paper's Table 2 is
reproduced in the top-level `README.md`, and the scene renders are committed as
PNGs under `doc/images/`. This file documents the schema of the generated output.

## `table2/Scene_*.csv`

One CSV per benchmark scene, reproducing the paper's Table 2: a sweep of the
complexity threshold `L_t` at a fixed maximum octree depth. Columns:

| Column       | Meaning                                                       |
|--------------|---------------------------------------------------------------|
| `L_t`        | complexity threshold (the last row is the unpruned baseline)  |
| `L_tilde`    | maximum residual complexity over the leaves                   |
| `M (MB)`     | index storage (size of all active index lists)                |
| `#leaves`    | number of leaf voxels                                         |
| `T_c (ms)`   | octree construction time                                      |
| `T_avg (ns)` | average field-query time per point                            |
| `T_r (us)`   | average first-hit render time per pixel (in the selected shading) |

Absolute timings are machine-dependent; the structural columns (`L_tilde`,
`M (MB)`, `#leaves`) are deterministic.

## `renders/Scene_*_<shading>.ppm`

One reference render per scene, from the scene's fixed viewpoint (P3 PPM). The
Boolean pruning criterion preserves the surface exactly, so the image is
independent of the threshold. The shading is selected at run time via
`CSGP_RENDER_SHADING` and matches the `T_r` column:

- `evaluation` (default) — surface normals as color.
- `presentation` — shaded with materials and ambient occlusion; running with
  this also makes `T_r` reflect the shading cost.
