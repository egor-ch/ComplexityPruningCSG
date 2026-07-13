#!/usr/bin/env python
# coding: utf-8
"""Figure: paper_figs/review/construction_time_vs_rpn_length_per_scene_max_Lavg_{suffix}.

Construction time vs L_avg, one panel per scene, comparing Ours / Keeter /
Lipschitz. Extracted from sota.ipynb.

Run from the results/data_processing directory.
"""

import math
import json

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
    "font.family": "sans-serif",  # Use serif for main text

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
Y_COL = "voxel_tree_constr (us)"

USE_LOG_X = True
USE_LOG_Y = True

scenes_to_plot = [0, 1, 2, 3, 4, 5]

methods = [
    {
        "name": "Ours",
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


def get_xy_table(method_dfs, scene_id, lvl, max_rpn_length_w_avg=None):
    """
    Extracts data for one method and one scene.

    x = rpn_length_w_avg
    y = voxel_tree_constr (us)

    If max_rpn_length_w_avg is not None, only rows with
    rpn_length_w_avg <= max_rpn_length_w_avg are used.
    """
    tab = method_dfs[scene_id][lvl].copy()

    needed_cols = ["threshold", X_COL, Y_COL]
    tab = tab[needed_cols].copy()

    tab = tab.replace([np.inf, -np.inf], np.nan)
    tab = tab.dropna(subset=[X_COL, Y_COL])

    if max_rpn_length_w_avg is not None:
        tab = tab[tab[X_COL] <= max_rpn_length_w_avg].copy()

    if USE_LOG_X:
        tab = tab[tab[X_COL] > 0]
    if USE_LOG_Y:
        tab = tab[tab[Y_COL] > 0]

    # Draw curve from smaller to larger L_avg.
    tab = tab.sort_values(X_COL)

    return tab


n_scenes = len(scenes_to_plot)
ncols = 3
nrows = math.ceil(n_scenes / ncols)

fig_width = 7.25
fig_height = 4.6 / 2 * 2

# Subplot height/width, shared across all generated figures for a uniform look.
PANEL_ASPECT = 0.75

fig, axes = plt.subplots(
    nrows,
    ncols,
    sharey=False,
    figsize=(fig_width, fig_height),
)

axes = np.asarray(axes).reshape(-1)

# ---- global axis ranges after filtering ----
all_x_values = []
all_y_values = []

for scene_id in scenes_to_plot:
    for method in methods:
        tab = get_xy_table(
            method["dfs"],
            scene_id,
            lvl,
            max_rpn_length_w_avg=MAX_RPN_LENGTH_W_AVG,
        )
        all_x_values.extend(tab[X_COL].values)
        all_y_values.extend(tab[Y_COL].values)

all_x_values = np.array(all_x_values)
all_y_values = np.array(all_y_values)

all_x_values = all_x_values[np.isfinite(all_x_values)]
all_y_values = all_y_values[np.isfinite(all_y_values)]

if USE_LOG_X:
    all_x_values = all_x_values[all_x_values > 0]
if USE_LOG_Y:
    all_y_values = all_y_values[all_y_values > 0]

if len(all_x_values) == 0 or len(all_y_values) == 0:
    raise ValueError(
        "No valid data points remain after filtering. "
        "Increase MAX_RPN_LENGTH_W_AVG or set it to None."
    )

if USE_LOG_X:
    x_bottom = 10 ** np.floor(np.log10(np.nanmin(all_x_values)) - 0.1)
    x_top = 10 ** np.ceil(np.log10(np.nanmax(all_x_values)) + 0.1)
else:
    x_min = np.nanmin(all_x_values)
    x_max = np.nanmax(all_x_values)
    x_pad = 0.05 * (x_max - x_min) if x_max > x_min else 1.0
    x_bottom = x_min - x_pad
    x_top = x_max + x_pad

if USE_LOG_Y:
    y_bottom = 10 ** np.floor(np.log10(np.nanmin(all_y_values)) - 0.1)
    y_top = 10 ** np.ceil(np.log10(np.nanmax(all_y_values)) + 0.1)
else:
    y_min = np.nanmin(all_y_values)
    y_max = np.nanmax(all_y_values)
    y_pad = 0.05 * (y_max - y_min) if y_max > y_min else 1.0
    y_bottom = y_min - y_pad
    y_top = y_max + y_pad


# ---- plot scene by scene ----
for scene_id, ax in enumerate(axes[:n_scenes]):

    for method in methods:
        tab = get_xy_table(
            method["dfs"],
            scenes_to_plot[scene_id],
            lvl,
            max_rpn_length_w_avg=MAX_RPN_LENGTH_W_AVG,
        )

        if tab.empty:
            continue

        ax.plot(
            tab[X_COL],
            tab[Y_COL],
            label=method["name"],
            color=method["color"],
            linestyle=method["linestyle"],
            linewidth=1.3,
        )

    ax.set_title(scenes[scenes_to_plot[scene_id]]["legend_name"], fontsize=9)

    ax.set_xlabel(r"$L_{\mathrm{avg}}$", fontsize=8)

    if USE_LOG_X:
        ax.set_xscale("log")
    if USE_LOG_Y:
        ax.set_yscale("log")

    ax.grid(True, which="major", linewidth=0.5, alpha=0.45)
    ax.grid(True, which="minor", linewidth=0.25, alpha=0.2)
    ax.set_axisbelow(True)
    ax.set_box_aspect(PANEL_ASPECT)

for ax in axes[n_scenes:]:
    ax.axis("off")

axes[0].set_ylabel(r"Construction time, $\mu$s", fontsize=8)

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
    fontsize=8,
    frameon=True,
    columnspacing=1.4,
    handletextpad=0.7,
    bbox_to_anchor=(0.5, -0.02),
)

plt.tight_layout(rect=[0, 0.08, 1, 1])

suffix = "all" if MAX_RPN_LENGTH_W_AVG is None else str(MAX_RPN_LENGTH_W_AVG).replace(".", "p")

plt.savefig(
    f"paper_figs/review/construction_time_vs_rpn_length_per_scene_max_Lavg_{suffix}.pdf",
    bbox_inches="tight",
)
