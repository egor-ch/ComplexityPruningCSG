#!/usr/bin/env python
# coding: utf-8
"""Export measurements.tex.

Builds the per-scene measurements table (effect of the complexity threshold
$L_t$ on hierarchy size and runtime at fixed maximum depth $K_{\\max}=10$) and
writes it as a LaTeX table*. Extracted from pruning_data.ipynb.

Run from the results/data_processing directory.
"""

import json

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------
RetT = "SimpleIA"
server_name = "dirac_june_12"
levels_max = [3, 4, 5, 6, 7, 8, 9, 10]

# Level index used for the per-scene octree memory footprint.
# 7 == level_max_10, matching the K_max=10 data used for the rest of the table.
OCTREE_SIZE_LVL = 7

BYTES_PER_INDEX = 4
BYTES_TO_MB = 1024 ** 2
NA_REPL = "--"

SCENES_JSON_PATH = f"scenes_{server_name}.json"
LATEX_PATH_MEASUREMENTS = "measurements.tex"

LABEL = "tab:results"
CAPTION_TABLE_MEASUREMENTS = r"Effect of the complexity threshold $L_t$ on hierarchy size and runtime at fixed maximum depth $K_{\max}=10$. For each scene, the table reports the resulting maximum residual complexity $\tilde{L}$, index storage $M$, number of leaves, construction time $T_c$, average query time $\bar{T}$, and average rendering time per pixel $\bar{T}_r$. The case $L_t=\infty$ denotes the original unpruned evaluation, for which hierarchy-dependent quantities are not reported. Bold values mark the best runtime within each scene."

thresholds = [0, 2, 4, 8, 16, 32, 64]
threshold_order = {
    64: 0,
    32: 1,
    16: 2,
    8: 3,
    4: 4,
    2: 5,
    0: 6,
    np.inf: 7,
}


# ---------------------------------------------------------------------------
# Data loading (Ours, with rendering time merged in from the render CSVs)
# ---------------------------------------------------------------------------
with open(SCENES_JSON_PATH, "r", encoding="utf-8") as j:
    scenes = json.loads(j.read())

df = []
for i in range(len(scenes)):
    df.append([pd.read_csv(f'../{server_name}/voxel_tree_test/{RetT}/level_max_{lvl}/Scene_{scenes[i]["name"]}_Indices_pruning_Ours.csv') for lvl in levels_max])
    df_render = [pd.read_csv(f'../{server_name}/render_test/{RetT}/level_max_{lvl}/Scene_{scenes[i]["name"]}_Indices_pruning_Ours_shadows_0_root_Bisection_hitMethod_RootFinding.csv') for lvl in levels_max]
    df[i][-1]["avg_us_render_per_pixel"] = 0.
    for threshold in [64, 32, 16, 8, 4, 2, 0]:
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
# Per-scene octree memory footprint table
# ---------------------------------------------------------------------------
THRESHOLDS = [64, 32, 16, 8, 4, 2, 0]

octree_size_tables = []

for scene_i in range(len(scenes)):
    rows = []

    for threshold in THRESHOLDS:
        rows.append({
            "scene": scenes[scene_i]["name"],
            "threshold": threshold,
            "octree_size_mb": df[scene_i][OCTREE_SIZE_LVL].loc[
                df[scene_i][OCTREE_SIZE_LVL]['threshold'] == threshold,
                'true_octree_size_mb'
            ].values[0]
        })

    octree_size_tables.append(pd.DataFrame(rows))


# ---------------------------------------------------------------------------
# Build per-scene measurement tables
# ---------------------------------------------------------------------------
measur_table = [
    df[i][-1][[
        "threshold",
        "rpn_length_max",
        "rpn_length_w_avg",
        "leaves_num",
        "voxel_tree_constr (us)",
        "avg_ns_per_point",
        "avg_us_render_per_pixel",
    ]].copy()
    for i in range(len(scenes))
]

measur_table = [
    measur_table[i][measur_table[i]["threshold"].isin(thresholds)].copy()
    for i in range(len(scenes))
]

for i in range(len(scenes)):
    measur_table[i]["true_memory_footprint_mb"] = octree_size_tables[i]["octree_size_mb"].values
    measur_table[i]["cons_memory_footprint_mb"] = (
        measur_table[i]["leaves_num"]
        * measur_table[i]["rpn_length_max"]
        * 4
        / BYTES_TO_MB
    )

    measur_table[i]["L^tilde"] = measur_table[i]["rpn_length_max"]

    measur_table[i].drop(
        columns=["rpn_length_max", "rpn_length_w_avg"],
        inplace=True,
    )

    measur_table[i] = measur_table[i][[
        "threshold",
        "L^tilde",
        "voxel_tree_constr (us)",
        "cons_memory_footprint_mb",
        "true_memory_footprint_mb",
        "leaves_num",
        "avg_ns_per_point",
        "avg_us_render_per_pixel",
    ]]

    # Add unpruned baseline row: L_t = infinity.
    inf_row = pd.DataFrame([{
        "threshold": np.inf,
        "voxel_tree_constr (us)": np.nan,
        "L^tilde": np.nan,
        "cons_memory_footprint_mb": np.nan,
        "true_memory_footprint_mb": np.nan,
        "leaves_num": np.nan,
        "avg_ns_per_point": scenes[i]["eval, ns"],
        "avg_us_render_per_pixel": scenes[i]["render_Bisection, us"],
    }])

    measur_table[i] = pd.concat(
        [measur_table[i], inf_row],
        ignore_index=True,
    )

    # Force order: 32, 16, 8, 4, 2, 0, infinity.
    measur_table[i]["threshold_order"] = measur_table[i]["threshold"].map(
        threshold_order
    )

    measur_table[i] = (
        measur_table[i]
        .sort_values("threshold_order")
        .drop(columns="threshold_order")
        .reset_index(drop=True)
    )

# --- make one combined table from already prepared measur_table ---
rows = []

for i, tab in enumerate(measur_table):
    tab = tab.copy()

    # Add scene name
    tab.insert(0, "scene", scenes[i]["legend_name"])
    tab.insert(0, "scene_id", i)  # helper column for splitting/blocking

    rows.append(tab)

combined_measur_table = pd.concat(rows, ignore_index=True)

# Optional: show scene name only once per scene block
combined_measur_table.loc[
    combined_measur_table["scene"].duplicated(),
    "scene"
] = ""


# ---------------------------------------------------------------------------
# LaTeX export
# ---------------------------------------------------------------------------
def fmt_threshold(value):
    if pd.isna(value):
        return NA_REPL

    if np.isinf(value):
        return r"$\infty$"

    return f"{int(value)}"


def fmt_bold_min(value, min_value, ndigits=2):
    if pd.isna(value):
        return NA_REPL

    formatted = f"{value:.{ndigits}f}"

    if np.isclose(value, min_value, rtol=1e-9, atol=1e-12):
        return rf"\textbf{{{formatted}}}"

    return formatted


def latex_escape(s):
    if pd.isna(s):
        return ""

    s = str(s)

    replacements = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "_": r"\_",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }

    for old, new in replacements.items():
        s = s.replace(old, new)

    return s


def make_latex_rows(combined_table, scene_ids):
    block = combined_table[combined_table["scene_id"].isin(scene_ids)].copy()

    # Show scene name only once inside each scene block
    block["scene_print"] = block["scene"]
    block.loc[block["scene_id"].duplicated(), "scene_print"] = ""

    block["scene_print"] = block["scene_print"].map(latex_escape)

    # Minimum values per scene
    min_T = block.groupby("scene_id")["avg_ns_per_point"].transform("min")
    min_Tr = block.groupby("scene_id")["avg_us_render_per_pixel"].transform("min")

    rows = []

    for idx, row in block.iterrows():
        scene_name = row["scene_print"]

        rows.append(
            [
                rf"\textit{{{scene_name}}}",
                fmt_threshold(row["threshold"]),
                NA_REPL if pd.isna(row["L^tilde"]) else f"{int(row['L^tilde'])}",
                NA_REPL if pd.isna(row["true_memory_footprint_mb"]) else f"{row['true_memory_footprint_mb']:.2f}",
                NA_REPL if pd.isna(row["leaves_num"]) else f"{int(row['leaves_num']):,}",
                NA_REPL if pd.isna(row["voxel_tree_constr (us)"]) else f"{row['voxel_tree_constr (us)'] / 1e3:.2f}",

                fmt_bold_min(
                    row["avg_ns_per_point"],
                    min_T.loc[idx],
                    ndigits=2,
                ),

                fmt_bold_min(
                    row["avg_us_render_per_pixel"],
                    min_Tr.loc[idx],
                    ndigits=2,
                ),
            ]
        )

    return rows


left_scene_ids = [0, 1, 2]
right_scene_ids = [3, 4, 5]

left_rows = make_latex_rows(combined_measur_table, left_scene_ids)
right_rows = make_latex_rows(combined_measur_table, right_scene_ids)

rows_per_scene = len(measur_table[0])

inner_header = "\n".join([
    r"{\boldmath\bfseries Scene} &",
    r"{\boldmath\bfseries $L_t$} &",
    r"{\boldmath\bfseries $\tilde{L}$} &",
    r"{\boldmath\bfseries $M$, MB} &",
    r"{\boldmath\bfseries \# Leaves} &",
    r"{\boldmath\bfseries $T_c$, ms} &",
    r"{\boldmath\bfseries $\bar{T}$, ns} &",
    r"{\boldmath\bfseries $\bar{T}_r$, $\mu$s} \\",
])


def make_inner_tabular(rows_list, n_scenes):
    lines = [
        r"\begin{minipage}[t]{\linewidth}",
        r"\centering",
        r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrrr@{}}",
        r"\hline",
        inner_header,
        r"\hline",
    ]

    for scene_idx in range(n_scenes):
        start = scene_idx * rows_per_scene
        end = start + rows_per_scene

        for row in rows_list[start:end]:
            lines.append(" & ".join(row) + r" \\")

        lines.append(r"\hline")

    lines += [
        r"\end{tabular*}",
        r"\end{minipage}",
    ]

    return "\n".join(lines)


left_tabular = make_inner_tabular(left_rows, len(left_scene_ids))
right_tabular = make_inner_tabular(right_rows, len(right_scene_ids))

outer_tabular = "\n".join([
    r"\begin{tabular}{@{}p{\halfresultwidth}@{\hspace{\midgap}}|@{\hspace{\midgap}}p{\halfresultwidth}@{}}",
    "",
    left_tabular,
    "",
    r"&",
    "",
    right_tabular,
    "",
    r"\end{tabular}",
])

length_defs = "\n".join([
    r"\newlength{\midgap}",
    r"\setlength{\midgap}{0.5em}",
    "",
    r"\newlength{\halfresultwidth}",
    r"\setlength{\halfresultwidth}{%",
    r"  \dimexpr(\textwidth-\arrayrulewidth-2\midgap)/2\relax%",
    r"}",
])

latex_str = "\n".join([
    length_defs,
    "",
    r"\begin{table*}[t]",
    r"\centering",
    r"\small",
    r"\setlength{\tabcolsep}{3pt}",
    r"\renewcommand{\arraystretch}{1.1}",
    rf"\caption{{\added{{{CAPTION_TABLE_MEASUREMENTS}}}}}",
    rf"\label{{{LABEL}}}",
    "",
    outer_tabular,
    r"\end{table*}",
])

with open(LATEX_PATH_MEASUREMENTS, "w", encoding="utf-8") as f:
    f.write(latex_str)

print(f"Wrote LaTeX table to: {LATEX_PATH_MEASUREMENTS}")
