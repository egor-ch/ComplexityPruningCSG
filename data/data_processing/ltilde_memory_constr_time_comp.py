#!/usr/bin/env python
# coding: utf-8
"""Figure: paper_figs/review/ltilde_memory_constr_time_comp.

Three rows (L_tilde, memory, construction time) vs L_avg, one column per
scene, comparing Ours / Keeter / Lipschitz. Based on memory_and_constr_time_comp.py.

Run from the results/data_processing directory.
"""

import json

import numpy as np
from matplotlib.ticker import LogLocator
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
    "font.size": 12,
    "axes.labelsize": 12,
    "axes.titlesize": 12,
    "legend.fontsize": 11,
    "xtick.labelsize": 11,
    "ytick.labelsize": 11,

    # --- The Preamble ---
    "pgf.preamble": "\n".join([
        r"\usepackage[utf8]{inputenc}",
        r"\usepackage[T1]{fontenc}",
        r"\usepackage{libertine}",
        r"\usepackage[libertine]{newtxmath}",
    ])
})


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------
RetT = "SimpleIA"
server_name = "dirac_june_12"
levels_max = [3, 4, 5, 6, 7, 8, 9, 10]
is_Lipschitz = 0
use_Keeter = 0

with open(f'scenes_{server_name}.json', 'r') as j:
    scenes = json.loads(j.read())

df = []
df_Lipschitz = []
df_Keeter = []
for i in range(len(scenes)):
    df.append([pd.read_csv(f'../{server_name}/voxel_tree_test/{RetT}/level_max_{lvl}/Scene_{scenes[i]["name"]}_Indices_pruning_Ours.csv') for lvl in levels_max])
    df_render = [pd.read_csv(f'../{server_name}/render_test/{RetT}/level_max_{lvl}/Scene_{scenes[i]["name"]}_Indices_pruning_Ours_shadows_0_root_Bisection_hitMethod_RootFinding.csv') for lvl in levels_max]
    df_Keeter.append([pd.read_csv(f'../{server_name}/voxel_tree_test/{RetT}/level_max_{lvl}/Scene_{scenes[i]["name"]}_Indices_pruning_Keeter.csv') for lvl in levels_max])
    df_Lipschitz.append([pd.read_csv(f'../{server_name}/voxel_tree_test/{RetT}/level_max_{lvl}/Scene_{scenes[i]["name"]}_Indices_pruning_Lipschitz.csv') for lvl in levels_max])
    df[i][-1]["avg_us_render_per_pixel"] = 0.
    for threshold in [32, 16, 8, 4, 2, 0]:
        value = df_render[-1].loc[
            df_render[-1]['threshold'] == threshold,
            'avg_us_render_per_pixel'
        ].values[0]

        df[i][-1].loc[
            df[i][-1]['threshold'] == threshold,
            'avg_us_render_per_pixel'
        ] = value
    for lvl in range(len(levels_max) - 1):
        df[i][lvl]["avg_us_render_per_pixel"] = 0.
        value = df_render[lvl].loc[
            df_render[lvl]['threshold'] == 0,
            'avg_us_render_per_pixel'
        ].values[0]

        df[i][lvl].loc[
            df[i][lvl]['threshold'] == 0,
            'avg_us_render_per_pixel'
        ] = value


# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------
lvl = 7

# Use only points with rpn_length_w_avg <= MAX_RPN_LENGTH_W_AVG.
# Set to None to use all points.
MAX_RPN_LENGTH_W_AVG = 100

X_COL = "rpn_length_w_avg"

USE_LOG_X = True
USE_LOG_Y = True

scenes_to_plot = [0, 1, 2, 3, 4, 5]

# One entry per row of the figure.
# Row 0: L_tilde, Row 1: memory, Row 2: construction time.
rows = [
    {
        "y_col": "rpn_length_max",
        "ylabel": r"$\tilde{L}$",
    },
    {
        "y_col": "true_octree_size_mb",
        "ylabel": r"Memory, MB",
    },
    {
        "y_col": "voxel_tree_constr (us)",
        "ylabel": r"Construction time, $\mu s$",
    },
]

methods = [
    {
        "name": "Boolean (IA)",
        "dfs": df,
        "color": "#0072B2",
        "marker": "o",
        "linestyle": "-",
    },
    {
        "name": "Keeter",
        "dfs": df_Keeter,
        "color": "#D55E00",
        "marker": "s",
        "linestyle": "--",
    },
    {
        "name": "Lipschitz",
        "dfs": df_Lipschitz,
        "color": "#009E73",
        "marker": "^",
        "linestyle": "-.",
    },
]


def get_xy_table(method_dfs, scene_id, lvl, y_col, max_rpn_length_w_avg=None):
    """
    Extracts data for one method, one scene and one y column.

    x = rpn_length_w_avg
    y = y_col

    If max_rpn_length_w_avg is not None, only rows with
    rpn_length_w_avg <= max_rpn_length_w_avg are used.
    """
    tab = method_dfs[scene_id][lvl].copy()

    needed_cols = ["threshold", X_COL, y_col]
    tab = tab[needed_cols].copy()

    tab = tab.replace([np.inf, -np.inf], np.nan)
    tab = tab.dropna(subset=[X_COL, y_col])

    if max_rpn_length_w_avg is not None:
        tab = tab[tab[X_COL] <= max_rpn_length_w_avg].copy()

    if USE_LOG_X:
        tab = tab[tab[X_COL] > 0]
    if USE_LOG_Y:
        tab = tab[tab[y_col] > 0]

    # Draw curve from smaller to larger L_avg.
    tab = tab.sort_values(X_COL)

    return tab


n_scenes = len(scenes_to_plot)
ncols = n_scenes
nrows = len(rows)

fig_width = 7.25 / 3 * len(scenes_to_plot)
fig_height = 6.3

# Subplot height/width, shared across all generated figures for a uniform look.
PANEL_ASPECT = 0.75

# sharex="col"  -> x-axis limits shared within each column
# sharey="row"  -> y-axis limits shared within each row
fig, axes = plt.subplots(
    nrows,
    ncols,
    sharex="col",
    sharey="row",
    figsize=(fig_width, fig_height),
)

axes = np.asarray(axes).reshape(nrows, ncols)

# ---- plot row by row, scene by scene ----
for row_idx, row_cfg in enumerate(rows):
    y_col = row_cfg["y_col"]

    for col_idx, scene_id in enumerate(scenes_to_plot):
        ax = axes[row_idx, col_idx]

        for method in methods:
            tab = get_xy_table(
                method["dfs"],
                scene_id,
                lvl,
                y_col,
                max_rpn_length_w_avg=MAX_RPN_LENGTH_W_AVG,
            )

            if tab.empty:
                continue

            ax.plot(
                tab[X_COL],
                tab[y_col],
                label=method["name"],
                color=method["color"],
                linestyle=method["linestyle"],
                linewidth=1.3,
            )

        # Scene titles only on the top row.
        if row_idx == 0:
            ax.set_title(scenes[scene_id]["legend_name"], fontsize=12)

        # x-label only on the bottom row.
        if row_idx == nrows - 1:
            ax.set_xlabel(r"$L_{\mathrm{avg}}$", fontsize=11)

        if USE_LOG_X:
            ax.set_xscale("log")
        if USE_LOG_Y:
            ax.set_yscale("log")

        ax.grid(True, which="major", linewidth=0.5, alpha=0.45)
        # ax.grid(True, which="minor", linewidth=0.25, alpha=0.2)
        ax.set_axisbelow(True)
        ax.set_box_aspect(PANEL_ASPECT)

    # y-label on the first column of each row.
    axes[row_idx, 0].set_ylabel(row_cfg["ylabel"], fontsize=11)

for ax in axes.flat:
    if USE_LOG_X:
        ax.xaxis.set_minor_locator(LogLocator(subs="all", numticks=999))
    if USE_LOG_Y:
        ax.yaxis.set_minor_locator(LogLocator(subs="all", numticks=999))

legend_handles = [
    Line2D(
        [0], [0],
        color=method["color"],
        linestyle=method["linestyle"],
        linewidth=1.3,
        label=method["name"],
    )
    for method in methods
]

fig.legend(
    handles=legend_handles,
    loc="lower center",
    ncol=3,
    fontsize=11,
    frameon=True,
    columnspacing=1.4,
    handletextpad=0.7,
    bbox_to_anchor=(0.5, 0.01),
)

plt.tight_layout(rect=[0, 0.06, 1, 1])

plt.savefig(
    f"paper_figs/review/ltilde_memory_constr_time_comp.pdf",
    bbox_inches="tight",
)
