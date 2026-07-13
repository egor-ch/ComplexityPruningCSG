#!/usr/bin/env python
# coding: utf-8
"""Figure: paper_figs/review/fig_2_three_plots.

Three side-by-side plots vs maximum depth K_max for "Ours": (a) memory,
(b) average evaluation time, (c) average rendering time. Extracted from
sota.ipynb.

Run from the results/data_processing directory.
"""

import json

import pandas as pd
import matplotlib.pyplot as plt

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
markers = ['o', 's', '^', 'D', 'v', 'x']
xvals = levels_max

# Subplot height/width, shared across all generated figures for a uniform look.
PANEL_ASPECT = 0.75

fig, axes = plt.subplots(
    1, 3,
    figsize=(7.25, 7.25 * 0.3),
    sharex=True
)

# -------------------------
# (a) Leaf count
# -------------------------
ax = axes[0]

for i in range(len(scenes)):
    y = [
        df[i][k - levels_max[0]]['true_octree_size_mb'].to_numpy()[-1]
        for k in xvals
    ]

    ax.plot(
        xvals, y,
        label=r'\sffamily ' + scenes[i]["legend_name"],
        linestyle='-',
        linewidth=1.3,
        # marker=markers[i % len(markers)],
        # markersize=3,
        # markerfacecolor='white',
        # markeredgewidth=0.9,
        # markevery=2
    )

ax.set_xlabel(r'\sffamily Maximum depth $K_{\text{max}}$')
ax.set_ylabel(r'\sffamily Memory, MB')
ax.set_yscale('log')
ax.grid(True, which='major', linewidth=0.6, alpha=0.5)
# ax.grid(True, which='minor', linewidth=0.3, alpha=0.25)

# -------------------------
# (b) Average evaluation time
# -------------------------
ax = axes[1]

for i in range(len(scenes)):
    y = [
        df[i][k - levels_max[0]]['avg_ns_per_point'].to_numpy()[-1]
        for k in xvals
    ]

    ax.plot(
        xvals, y,
        label=r'\sffamily ' + scenes[i]["legend_name"],
        linestyle='-',
        linewidth=1.3,
        # marker=markers[i % len(markers)],
        # markersize=3,
        # markerfacecolor='white',
        # markeredgewidth=0.9,
        # markevery=2
    )

ax.set_xticks(xvals)
ax.set_yscale('log')
ax.set_xlabel(r'\sffamily Maximum depth $K_{\text{max}}$')
ax.set_ylabel(r'\sffamily Average query time, ns')
ax.grid(True, which='major', linewidth=0.6, alpha=0.5)

# -------------------------
# (c) Average rendering time
# -------------------------
ax = axes[2]

for i in range(len(scenes)):
    y = [
        df[i][k - levels_max[0]]['avg_us_render_per_pixel'].to_numpy()[-1]
        for k in xvals
    ]

    ax.plot(
        xvals, y,
        label=r'\sffamily ' + scenes[i]["legend_name"],
        linestyle='-',
        linewidth=1.3,
        # marker=markers[i % len(markers)],
        # markersize=3,
        # markerfacecolor='white',
        # markeredgewidth=0.9,
        # markevery=2
    )

ax.set_xticks(xvals)
ax.set_yscale('log')
ax.set_xlabel(r'\sffamily Maximum depth $K_{\text{max}}$')
ax.set_ylabel(r'\sffamily Average rendering time, $\mu$s')
ax.grid(True, which='major', linewidth=0.6, alpha=0.5)

for ax in axes:
    ax.set_box_aspect(PANEL_ASPECT)

# -------------------------
# Shared legend below both plots
# -------------------------
handles, labels = axes[0].get_legend_handles_labels()

fig.legend(
    handles,
    labels,
    loc='lower center',
    bbox_to_anchor=(0.5, -0.12),
    ncol=3,
    fontsize=8,
    frameon=True
)

fig.tight_layout(
    rect=[0, 0.18, 1, 1],
    pad=0.1,
    w_pad=1.0
)

fig.savefig(
    "paper_figs/review/fig_2_three_plots.pdf",
    bbox_inches='tight'
)

plt.close(fig)
