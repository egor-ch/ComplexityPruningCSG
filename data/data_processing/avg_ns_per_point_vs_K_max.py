#!/usr/bin/env python
# coding: utf-8
"""Figure: paper_figs/review/avg_ns_per_point_vs_K_max.

Two panels: avg_ns_per_point and memory (MB) vs K_max (level_max) at L_t = 0
for a single scene, comparing Ours / Keeter / Lipschitz. Data from
dirac_june_12/voxel_tree_test/SimpleIA for different level_max.

Run from the results/data_processing directory.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import matplotlib as mpl
import logging
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

mpl.use("pgf")

mpl.rcParams.update({
    # --- System Config ---
    "pgf.texsystem": "pdflatex",
    "text.usetex": True,

    # --- Font Setup ---
    "font.family": "sans-serif",

    # Clear these lists to ensure Matplotlib relies wholly on the LaTeX preamble
    "font.serif": [],
    "font.sans-serif": [],
    "font.monospace": [],

    # --- Font Sizes (Critical for TOG) ---
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 9,
    "legend.fontsize": 8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,

    # --- The Preamble ---
    "pgf.preamble": "\n".join([
        r"\usepackage[utf8]{inputenc}",
        r"\usepackage[T1]{fontenc}",
        r"\usepackage{libertine}",
        r"\usepackage[libertine]{newtxmath}",
    ])
})


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
SCENE_NAME = "LipschitzMonument"
SCENE_LABEL = "Monument"

RetT = "SimpleIA"
server_name = "dirac_june_12"
levels_max = [3, 4, 5, 6, 7, 8, 9, 10]

L_T = 0  # filter: threshold == L_T

PANEL_ASPECT = 0.75

panels = [
    {"y_col": "avg_ns_per_point", "ylabel": "Average query time, ns"},
    {"y_col": "true_octree_size_mb", "ylabel": "Memory, MB"},
]

methods = [
    {
        "name": "Boolean (IA)",
        "suffix": "Ours",
        "color": "#0072B2",
        "marker": "o",
        "linestyle": "-",
    },
    {
        "name": "Keeter",
        "suffix": "Keeter",
        "color": "#D55E00",
        "marker": "s",
        "linestyle": "--",
    },
    {
        "name": "Lipschitz",
        "suffix": "Lipschitz",
        "color": "#009E73",
        "marker": "^",
        "linestyle": "-.",
    },
]


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------
def load_point(scene_name, method_suffix, lvl, y_col):
    path = (
        f"../{server_name}/voxel_tree_test/{RetT}"
        f"/level_max_{lvl}/Scene_{scene_name}_Indices_pruning_{method_suffix}.csv"
    )
    df = pd.read_csv(path)
    row = df[df["threshold"] == L_T]
    if row.empty:
        return np.nan
    return float(row[y_col].values[0])


# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(7.25 / 3 * 2, 7.25 * 0.3))

for ax, panel in zip(axes, panels):
    y_col = panel["y_col"]

    for method in methods:
        ys = [load_point(SCENE_NAME, method["suffix"], lvl, y_col) for lvl in levels_max]
        ax.plot(
            levels_max,
            ys,
            label=method["name"],
            color=method["color"],
            linestyle=method["linestyle"],
            # marker=method["marker"],
            # markersize=5,
            linewidth=1.3,
        )

    ax.set_xlabel(r'\sffamily Maximum depth $K_{\text{max}}$')
    ax.set_ylabel(r'\sffamily ' + panel["ylabel"])
    # ax.set_title(SCENE_LABEL, fontsize=12)
    ax.set_xticks(levels_max)
    ax.set_yscale("log")
    ax.grid(True, which="major", linewidth=0.6, alpha=0.5)
    # ax.grid(True, which="minor", linewidth=0.25, alpha=0.2)
    ax.set_axisbelow(True)
    ax.set_box_aspect(PANEL_ASPECT)

legend_handles = [
    Line2D(
        [0], [0],
        color=m["color"],
        linestyle=m["linestyle"],
        # marker=m["marker"],
        # markersize=5,
        linewidth=1.3,
        label=m["name"],
    )
    for m in methods
]

axes[0].legend(
    handles=legend_handles,
    loc="upper right",
    fontsize=8,
    frameon=True,
)

plt.tight_layout()

out_path = f"paper_figs/review/avg_ns_per_point_vs_K_max_{SCENE_NAME}_Lt{L_T}.pdf"
plt.savefig(out_path, bbox_inches="tight")
print(f"Saved: {out_path}")
