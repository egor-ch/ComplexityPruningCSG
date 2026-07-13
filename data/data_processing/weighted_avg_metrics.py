import os
import re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from collections import defaultdict
from pathlib import Path

from revision_heatmaps import decode_complexity, read_p3_ppm
from fit_render_complexity import G_0_PER_SCENE

BOLD    = "\033[1m"
CYAN    = "\033[96m"
YELLOW  = "\033[93m"
GREEN   = "\033[92m"
MAGENTA = "\033[95m"
BLUE    = "\033[94m"
WHITE   = "\033[97m"
DIM     = "\033[2m"
RESET   = "\033[0m"

DOMAINS_DIR = os.path.join(
    os.path.dirname(__file__),
    "../nerpa/voxel_tree_test/SimpleIA/level_max_10/domains"
)
RENDER_DIR  = Path(__file__).parent.parent / "nerpa" / "render_test" / "SimpleIA" / "level_max_10"
IMAGES_DIR  = RENDER_DIR / "images" / "revision"

domain_pattern = re.compile(
    r"Scene_(?P<scene>.+?)_Indices_useKeeter_0_isLipschitz_0_threshold_(?P<threshold>\d+)\.csv"
)
ppm_pattern = re.compile(
    r"Scene_(?P<scene>.+?)_Indices_useKeeter_0_threshold_(?P<threshold>\d+)_shadows_\d+_root_\w+_hitMethod_\w+\.ppm"
)
render_pattern = re.compile(
    r"Scene_(?P<scene>.+?)_Indices_useKeeter_0_shadows_\d+_root_\w+_hitMethod_(?P<hitMethod>\w+)\.csv"
)

files = defaultdict(dict)
ppm_index:    dict[tuple, Path] = {}
render_index: dict[str,   Path] = {}

for fname in os.listdir(DOMAINS_DIR):
    m = domain_pattern.match(fname)
    if m is None:
        continue
    scene = m.group("scene")
    if scene == "Gears2D":
        continue
    threshold = int(m.group("threshold"))
    files[scene][threshold] = os.path.join(DOMAINS_DIR, fname)

for path in IMAGES_DIR.glob("*.ppm"):
    m = ppm_pattern.match(path.name)
    if m:
        ppm_index[(m["scene"], int(m["threshold"]))] = path

for path in RENDER_DIR.glob("*.csv"):
    m = render_pattern.match(path.name)
    if m:
        scene = m["scene"]
        if scene not in render_index or m["hitMethod"] == "RootFinding":
            render_index[scene] = path

render_data: dict[str, pd.DataFrame] = {
    scene: pd.read_csv(path, usecols=["threshold", "avg_iters"])
    for scene, path in render_index.items()
}

RED        = "\033[91m"
PLOT_DIR   = Path(__file__).parent / "figs" / "ray_complexity_ratio"
PLOT_DIR.mkdir(parents=True, exist_ok=True)

C = {
    "threshold":          (YELLOW,  8),
    "w_avg_level":        (GREEN,  12),
    "w_avg_rpn(8)":       (MAGENTA, 12),
    "w_avg_rpn(2)":       (BLUE,   12),
    "mean_rpn_per_ray":   (WHITE,  16),
    "mean_ray_complexity":(WHITE,  20),
    "avg_iters":          (WHITE,  12),
    "G_0-G_avg":          (RED,    12),
}

for scene in sorted(files):
    has_ppm    = any((scene, t) in ppm_index for t in files[scene])
    has_render = scene in render_data
    g0         = G_0_PER_SCENE.get(scene)

    base_cols   = list(C.keys())[:4]
    ppm_cols    = list(C.keys())[4:6]
    extra_cols  = list(C.keys())[6:]
    cols = base_cols + (ppm_cols if has_ppm else []) + (extra_cols if (has_render and g0 is not None) else [])

    scene_thresholds: list[int]   = []
    scene_ratios:     list[float] = []

    g0_str = f"  {DIM}G_0={RESET}{RED}{g0:.4f}{RESET}" if g0 is not None else ""
    print(f"\n{BOLD}{CYAN}Scene: {scene}{RESET}{g0_str}", flush=True)
    header = "  " + "  ".join(
        f"{DIM}{name:<{C[name][1]}}{RESET}" for name in cols
    )
    print(header, flush=True)

    for threshold in sorted(files[scene], reverse=True):
        df = pd.read_csv(files[scene][threshold])
        levels = df["level"].values
        rpn = df["rpn_length"].values
        weights8 = 1.0 / (8.0 ** levels)
        weights2 = 1.0 / (2.0 ** levels)
        avg_level = (levels * weights8).sum()
        avg_rpn8  = (rpn * weights8).sum()
        mask = rpn != 0
        avg_rpn2  = (rpn[mask] * weights2[mask]).sum() / weights2[mask].sum()

        values = [
            f"{YELLOW}{threshold:<{C['threshold'][1]}}{RESET}",
            f"{GREEN}{avg_level:<{C['w_avg_level'][1]}.6f}{RESET}",
            f"{MAGENTA}{avg_rpn8:<{C['w_avg_rpn(8)'][1]}.6f}{RESET}",
            f"{BLUE}{avg_rpn2:<{C['w_avg_rpn(2)'][1]}.6f}{RESET}",
        ]

        if has_ppm:
            ppm_path = ppm_index.get((scene, threshold))
            if ppm_path is not None:
                raw = read_p3_ppm(ppm_path)
                ray_complexity = decode_complexity(raw[:, :, 0])
                hit_mask = ray_complexity > 0
                hit_vals = ray_complexity[hit_mask].astype(np.float64)
                mean_ray = float(hit_vals.mean()) if hit_vals.size else float("nan")
                rpn_ray  = decode_complexity(raw[:, :, 2])[hit_mask].astype(np.float64)
                mean_rpn_ray = float(rpn_ray.mean()) if rpn_ray.size else float("nan")
                if mean_rpn_ray > 0:
                    scene_thresholds.append(threshold)
                    scene_ratios.append(mean_ray / mean_rpn_ray)
            else:
                mean_rpn_ray = float("nan")
                mean_ray     = float("nan")
            values += [
                f"{WHITE}{mean_rpn_ray:<{C['mean_rpn_per_ray'][1]}.4f}{RESET}",
                f"{WHITE}{mean_ray:<{C['mean_ray_complexity'][1]}.4f}{RESET}",
            ]

        if has_render and g0 is not None:
            df_r = render_data[scene]
            row  = df_r[df_r["threshold"] == threshold]
            avg_iters = float(row["avg_iters"].iloc[0]) if not row.empty else float("nan")
            g_avg = (levels[mask] * weights2[mask]).sum() / weights2[mask].sum()
            g0_minus_gavg = g0 - g_avg
            values += [
                f"{WHITE}{avg_iters:<{C['avg_iters'][1]}.4f}{RESET}",
                f"{RED}{g0_minus_gavg:<{C['G_0-G_avg'][1]}.4f}{RESET}",
            ]

        print("  " + "  ".join(values), flush=True)

    if scene_thresholds:
        order = np.argsort(scene_thresholds)
        xs = np.array(scene_thresholds)[order]
        ys = np.array(scene_ratios)[order]

        fig, ax = plt.subplots(figsize=(8, 5))
        ax.plot(xs, ys, marker="o", linewidth=1.5, markersize=4)
        ax.set_xlabel("threshold")
        ax.set_ylabel("mean_ray_complexity / mean_rpn_per_ray")
        ax.set_title(scene)
        ax.grid(True, linestyle="--", alpha=0.4)
        fig.tight_layout()
        out = PLOT_DIR / f"{scene}.png"
        fig.savefig(out, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved: {out}", flush=True)
