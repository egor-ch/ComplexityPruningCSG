import re
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

from revision_heatmaps import decode_complexity, read_p3_ppm

RENDER_DIR  = Path(__file__).parent.parent / "nerpa" / "render_test" / "SimpleIA" / "level_max_10"
IMAGES_DIR  = RENDER_DIR / "images" / "revision"
OUTPUT_DIR  = Path(__file__).parent / "figs" / "render_vs_threshold"
SCENES_JSON = Path(__file__).parent / "scenes_nerpa.json"

with open(SCENES_JSON) as f:
    scenes_data = {entry["name"]: entry for entry in json.load(f)}

render_pattern = re.compile(
    r"Scene_(?P<scene>.+?)_Indices_useKeeter_0_shadows_\d+"
    r"(?:_root_\w+_hitMethod_(?P<hitMethod>\w+))?\.csv"
)
ppm_pattern = re.compile(
    r"Scene_(?P<scene>.+?)_Indices_useKeeter_0_threshold_(?P<threshold>\d+)_shadows_\d+_root_\w+_hitMethod_\w+\.ppm"
)

render_index: dict[str, Path] = {}
for path in RENDER_DIR.glob("*.csv"):
    m = render_pattern.match(path.name)
    if m is None:
        continue
    scene = m["scene"]
    if scene == "Gears2D":
        continue
    if scene not in render_index or m["hitMethod"] == "RootFinding":
        render_index[scene] = path

ppm_index: dict[tuple, Path] = {}
for path in IMAGES_DIR.glob("*.ppm"):
    m = ppm_pattern.match(path.name)
    if m:
        ppm_index[(m["scene"], int(m["threshold"]))] = path

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

COLORS  = ["tab:blue", "tab:orange", "tab:green", "tab:red", "tab:purple", "tab:brown"]
MARKERS = ["o", "s", "^", "D", "v", "x"]
scene_styles = {
    scene: (COLORS[i % len(COLORS)], MARKERS[i % len(MARKERS)])
    for i, scene in enumerate(sorted(render_index))
}

fig_all, ax_all = plt.subplots(figsize=(11, 6))
ax_all.set_xlabel("threshold")
ax_all.set_ylabel("ratio")
ax_all.set_yscale("log")
ax_all.grid(True, linestyle="--", alpha=0.4)

for scene in sorted(render_index):
    if scene not in scenes_data:
        print(f"Skipping {scene}: no entry in scenes_nerpa.json")
        continue

    bisection_us = scenes_data[scene]["render_Bisection, us"]
    rpn_length   = scenes_data[scene]["rpn_length"]

    df = pd.read_csv(render_index[scene], usecols=["threshold", "avg_us_render_per_pixel"])
    df = df.sort_values("threshold")

    ppm_thresholds, ppm_ratios, ppm_speedups = [], [], []
    for threshold in df["threshold"]:
        ppm_path = ppm_index.get((scene, int(threshold)))
        if ppm_path is None:
            continue
        raw = read_p3_ppm(ppm_path)
        hit_mask     = decode_complexity(raw[:, :, 0]) > 0
        n_total      = hit_mask.size
        n_hit        = int(hit_mask.sum())
        if n_hit == 0:
            continue
        pixel_ratio  = n_total / n_hit
        rpn_ray_vals = decode_complexity(raw[:, :, 2])[hit_mask].astype(np.float64)
        mean_rpn_ray = float(rpn_ray_vals.mean()) if rpn_ray_vals.size else 0.0
        if mean_rpn_ray > 0:
            ppm_thresholds.append(threshold)
            ppm_ratios.append(rpn_length / mean_rpn_ray)
            row = df[df["threshold"] == threshold]
            avg_render = float(row["avg_us_render_per_pixel"].iloc[0])
            ppm_speedups.append((bisection_us / avg_render) / pixel_ratio)

    color, marker = scene_styles[scene]

    fig, ax = plt.subplots(figsize=(8, 5))
    if ppm_speedups:
        ax.plot(ppm_thresholds, ppm_speedups, marker=marker, linewidth=1.5, markersize=5,
                color=color, label="speedup / (total / hit pixels)")
    if ppm_thresholds:
        ax.plot(ppm_thresholds, ppm_ratios, linestyle="--", linewidth=1.5, marker=marker,
                markersize=5, color=color, label="rpn_length / mean_rpn_per_ray")
    ax.set_xlabel("threshold")
    ax.set_ylabel("ratio")
    ax.set_title(scene)
    ax.set_yscale("log")
    ax.legend()
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    out = OUTPUT_DIR / f"{scene}.png"
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")

    if ppm_speedups:
        ax_all.plot(ppm_thresholds, ppm_speedups, marker=marker, linewidth=1.5, markersize=5,
                    color=color, label=scene)
    if ppm_thresholds:
        ax_all.plot(ppm_thresholds, ppm_ratios, linestyle="--", linewidth=1.5, marker=marker,
                    markersize=5, color=color)

ax_all.legend()
fig_all.tight_layout()
out_all = OUTPUT_DIR / "all_scenes.png"
fig_all.savefig(out_all, dpi=150, bbox_inches="tight")
plt.close(fig_all)
print(f"Saved: {out_all}")
