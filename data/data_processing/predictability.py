#!/usr/bin/env python
# coding: utf-8
"""Figure: paper_figs/review/rpn_length_comp_line_per_scene_{USE_NORMALIZED}.

L_avg (optionally normalized by tilde L) vs L_t, one panel per scene, comparing
Ours / Keeter / Lipschitz. Extracted from sota.ipynb.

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

# Select the L_t values you want to show
LT_VALUES = [0, 2, 4, 8, 16, 32, 64, 128]

# True  -> plot rpn_length_w_avg / max(threshold, rpn_length_max)
# False -> plot raw rpn_length_w_avg
USE_NORMALIZED = True

scenes_to_plot = [3, 4, 5]

methods = [
    {
        "name": "Ours",
        "dfs": df,
        "color": "#0072B2",   # blue
        "marker": "o",
        "linestyle": "-",
    },
    {
        "name": "Keeter",
        "dfs": df_Keeter,
        "color": "#D55E00",   # orange/red
        "marker": "s",
        "linestyle": "--",
    },
    {
        "name": "Lipschitz",
        "dfs": df_Lipschitz,
        "color": "#009E73",   # green
        "marker": "^",
        "linestyle": "-.",
    },
]


def get_metric_table(method_dfs, scene_id, lvl, lt_values, use_normalized=True):
    tab = method_dfs[scene_id][lvl].copy()
    tab = tab[tab["threshold"].isin(lt_values)].copy()

    if use_normalized:
        denom = tab[["threshold", "rpn_length_max"]].max(axis=1)
        tab["metric"] = tab["rpn_length_w_avg"] / denom
    else:
        tab["metric"] = tab["rpn_length_w_avg"]

    return tab.set_index("threshold")["metric"]


n_scenes = len(scenes_to_plot)
ncols = 3
nrows = math.ceil(n_scenes / ncols)

fig_width = 7.25
fig_height = 4.6 / 2 * 1.05

# Subplot height/width, shared across all generated figures for a uniform look.
PANEL_ASPECT = 0.75

fig, axes = plt.subplots(
    nrows,
    ncols,
    figsize=(fig_width, fig_height),
)

axes = np.asarray(axes).reshape(-1)

# ---- global y-range ----
all_positive_values = []

for scene_id in scenes_to_plot:
    for method in methods:
        values = get_metric_table(
            method["dfs"],
            scene_id,
            lvl,
            LT_VALUES,
            use_normalized=USE_NORMALIZED,
        )
        vals = values.values
        vals = vals[np.isfinite(vals) & (vals > 0)]
        all_positive_values.extend(vals)

all_positive_values = np.array(all_positive_values)

y_min = np.nanmin(all_positive_values)
y_max = np.nanmax(all_positive_values)

# nice logarithmic margins
y_bottom = 10 ** np.floor(np.log10(y_min) - 0.2)
y_top = 10 ** np.ceil(np.log10(y_max) + 0.15)

if USE_NORMALIZED:
    y_top = max(y_top, 1.0)

# ---- plot scene by scene ----
for scene_id, ax in enumerate(axes[:n_scenes]):

    # Find thresholds available for all methods in this scene
    method_values = []
    for method in methods:
        values = get_metric_table(
            method["dfs"],
            scenes_to_plot[scene_id],
            lvl,
            LT_VALUES,
            use_normalized=USE_NORMALIZED,
        )
        method_values.append(values)

    common_lts = LT_VALUES.copy()
    for values in method_values:
        common_lts = [lt for lt in common_lts if lt in values.index]

    x = np.arange(len(common_lts))

    for method_id, method in enumerate(methods):
        y = np.array([method_values[method_id].loc[lt] for lt in common_lts], dtype=float)
        y = np.where((y > 0) & np.isfinite(y), y, np.nan)

        ax.plot(
            x,
            y,
            label=method["name"],
            color=method["color"],
            linestyle=method["linestyle"],
            linewidth=1.3,
        )

    ax.set_title(scenes[scenes_to_plot[scene_id]]["legend_name"], fontsize=9)

    ax.set_xticks(x)
    ax.set_xticklabels([str(lt) for lt in common_lts], fontsize=8)
    ax.set_xlabel(r"$L_t$", fontsize=8)

    ax.set_yscale("log")

    ax.grid(True, which="major", linewidth=0.5, alpha=0.45)
    # ax.grid(True, which="minor", linewidth=0.25, alpha=0.2)
    ax.set_axisbelow(True)
    ax.set_box_aspect(PANEL_ASPECT)

# Hide unused axes if any
for ax in axes[n_scenes:]:
    ax.axis("off")

ylabel = r"$L_{\mathrm{avg}} / \tilde{L}$" if USE_NORMALIZED else r"$L_{\mathrm{avg}}$"
axes[0].set_ylabel(ylabel, fontsize=8)

legend_handles = [
    Line2D(
        [0], [0],
        color=method["color"],
        linestyle=method["linestyle"],
        marker=method["marker"],
        linewidth=1.3,
        markersize=4,
        markerfacecolor="white",
        markeredgewidth=0.9,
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
    bbox_to_anchor=(0.5, -0.04),
)

plt.tight_layout(rect=[0, 0.08, 1, 1])
plt.savefig(f"paper_figs/review/predictability.pdf", bbox_inches="tight")
