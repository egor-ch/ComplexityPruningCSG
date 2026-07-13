"""
Standalone script: combined leaf_rpn_length / traversed_voxels heatmap.

Same layout as combined_ray_complexity.py but the upper-left triangle shows
leaf_rpn_length (raw, not normalised) and the lower-right shows traversed_voxels.
Rows = scenes (SCENES_FOR_COMBINED), columns = thresholds. Each row gets its
own log colour scale.
"""

import json
import re
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

mpl.rcParams.update({
    "pgf.texsystem": "pdflatex",
    "text.usetex": True,
    "font.family": "serif",
    "font.serif": [],
    "font.sans-serif": [],
    "font.monospace": [],
    "font.size": 12,
    "axes.labelsize": 12,
    "axes.titlesize": 12,
    "legend.fontsize": 12,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "pgf.preamble": "\n".join([
        r"\usepackage[utf8]{inputenc}",
        r"\usepackage[T1]{fontenc}",
        r"\usepackage{libertine}",
        r"\usepackage[libertine]{newtxmath}",
    ]),
    "text.latex.preamble": "\n".join([
        r"\usepackage[utf8]{inputenc}",
        r"\usepackage[T1]{fontenc}",
        r"\usepackage{libertine}",
        r"\usepackage[libertine]{newtxmath}",
    ]),
})

# ---------------------------------------------------------------------------
# Configuration — edit these to match your data layout
# ---------------------------------------------------------------------------
SERVER_NAME = "nerpa_may_20"
RET_NAME = "SimpleIA"
LEVEL_MAX = 10

BASE = Path("..")
CSV_DIR = BASE / SERVER_NAME / "render_test" / RET_NAME / f"level_max_{LEVEL_MAX}" / "ray_complexity"
SCENES_JSON = Path("scenes_nerpa_may_20.json")
OUTPUT_DIR = Path("figs") / "ray_complexity_heatmaps" / f"level_max_{LEVEL_MAX}"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

assert CSV_DIR.exists(), f"CSV folder not found: {CSV_DIR.resolve()}"
assert SCENES_JSON.exists(), f"Scenes JSON not found: {SCENES_JSON.resolve()}"

with open(SCENES_JSON, "r") as f:
    SCENES = {s["name"]: s for s in json.load(f)}
RPN_LENGTHS = {name: int(s["rpn_length"]) for name, s in SCENES.items()}

# Scenes to include as rows, in the desired order.
SCENES_FOR_COMBINED = ["Gears", "ManySpheres", "LipschitzMonument"]
# Use legend_name from scenes JSON for row labels (falls back to the key).
SCENE_LABELS = {name: SCENES.get(name, {}).get("legend_name", name) for name in SCENES_FOR_COMBINED}

COLORBAR_TICK_FONTSIZE = 13

# ---------------------------------------------------------------------------
# Constants shared with the other notebook plots
# ---------------------------------------------------------------------------
METRICS = ["ray_complexity", "traversed_voxels", "leaf_rpn_length"]
NORMALIZE_BY_RPN = {"ray_complexity"}
HIT_ONLY = {"leaf_rpn_length"}

CMAP_START = 0.219


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
FILENAME_RE = re.compile(
    r"(?P<scene>.+?)_(?P<compression>Indices|Bitmask)"
    r"_useKeeter_(?P<keeter>\d+)"
    r"_threshold_(?P<threshold>\d+)"
    r"_root_(?P<root>\w+?)"
    r"_hitMethod_(?P<hit_method>\w+)\.csv$"
)


def normalize_scene_name(name: str) -> str:
    for prefix in ("Scene_", "Scene"):
        if name.startswith(prefix):
            return name[len(prefix):]
    return name


def parse_filename(name: str):
    m = FILENAME_RE.match(name)
    if not m:
        return None
    d = m.groupdict()
    d["scene"] = normalize_scene_name(d["scene"])
    d["threshold"] = int(d["threshold"])
    d["keeter"] = int(d["keeter"])
    return d


def load_csv(path: Path):
    """Return (W, H, dict of HxW int arrays keyed by metric name)."""
    with open(path, "r") as f:
        header = f.readline().strip().split(",")
    width = int(header[1])
    height = int(header[3])
    df = pd.read_csv(path, skiprows=1)
    assert len(df) == width * height, f"row count mismatch in {path}"
    df = df.sort_values(["j", "i"]).reset_index(drop=True)
    grids = {
        col: df[col].to_numpy().reshape(height, width)
        for col in ("hit", "ray_complexity", "traversed_voxels", "leaf_rpn_length")
    }
    return width, height, grids


def make_cmap(start: float = CMAP_START) -> mpl.colors.LinearSegmentedColormap:
    base = plt.cm.magma
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "magma_trunc", base(np.linspace(start, 1.0, 256))
    )
    cmap.set_bad(alpha=0.0)  # transparent so the axes facecolor shows through
    return cmap


def make_cmap_tv(start: float = 0.15) -> mpl.colors.LinearSegmentedColormap:
    base = plt.cm.viridis
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "viridis_trunc", base(np.linspace(start, 1.0, 256))
    )
    cmap.set_bad(alpha=0.0)  # transparent so the layer below shows through
    return cmap


def metric_grid(grids: dict, metric: str, rpn_length: int) -> np.ndarray:
    arr = grids[metric].astype(np.float64)
    if metric in NORMALIZE_BY_RPN:
        arr = arr / rpn_length
    return arr


def metric_mask(grids: dict, metric: str, data: np.ndarray) -> np.ndarray:
    """True for pixels that should be drawn as background."""
    invalid = data <= 0
    if metric in HIT_ONLY:
        invalid |= grids["hit"] == 0
    return invalid


def _plain_log_formatter(x, _pos):
    """Format log-axis ticks as plain decimals (0.1 instead of 10^{-1})."""
    if x <= 0:
        return ""
    if x >= 1:
        return f"{x:g}"
    decimals = max(0, int(-np.floor(np.log10(x))))
    return f"{x:.{decimals}f}"


# ---------------------------------------------------------------------------
# Build groups: scene -> {threshold: path}  (keeter=0 only)
# ---------------------------------------------------------------------------
groups: dict[str, dict[int, Path]] = defaultdict(dict)
for path in sorted(CSV_DIR.glob("*.csv")):
    meta = parse_filename(path.name)
    if meta is None:
        print(f"skip (unrecognised): {path.name}")
        continue
    if meta["keeter"] != 0:
        continue
    groups[meta["scene"]][meta["threshold"]] = path


# ---------------------------------------------------------------------------
# Main plot
# ---------------------------------------------------------------------------
def plot_combined_leaf_rpn_length(scenes: list[str], save_name: str = "combined_leaf_rpn_length.pdf"):
    metric_rc = "leaf_rpn_length"
    metric_tv = "traversed_voxels"

    # Collect a common set of thresholds present for every requested scene.
    per_scene_thresholds = []
    for scene in scenes:
        if scene not in groups:
            raise KeyError(f"No CSVs found for scene {scene!r}")
        if scene not in RPN_LENGTHS:
            raise KeyError(f"Scene {scene!r} missing in {SCENES_JSON.name}")
        per_scene_thresholds.append(set(groups[scene].keys()))
    thresholds = sorted(set.intersection(*per_scene_thresholds))
    if not thresholds:
        raise RuntimeError("No common thresholds across the selected scenes")

    # Load all grids and compute per-row log colour ranges for both metrics.
    loaded = {}
    bounds_rc = {}
    bounds_tv = {}
    for scene in scenes:
        rpn_length = RPN_LENGTHS[scene]
        loaded[scene] = {}
        pos_rc, pos_tv = [], []
        for t in thresholds:
            _, _, grids = load_csv(groups[scene][t])
            data_rc = metric_grid(grids, metric_rc, rpn_length)
            mask_rc = metric_mask(grids, metric_rc, data_rc)
            data_tv = metric_grid(grids, metric_tv, rpn_length)
            mask_tv = metric_mask(grids, metric_tv, data_tv)
            loaded[scene][t] = (data_rc, mask_rc, data_tv, mask_tv)
            v = data_rc[~mask_rc]
            if v.size:
                pos_rc.append(v)
            v = data_tv[~mask_tv]
            if v.size:
                pos_tv.append(v)

        if pos_rc:
            all_v = np.concatenate(pos_rc)
            bounds_rc[scene] = (float(all_v.min()), float(all_v.max()))
        else:
            bounds_rc[scene] = (0.0, 1.0)

        if pos_tv:
            all_v = np.concatenate(pos_tv)
            vmin, vmax = float(all_v.min()), float(all_v.max())
            if vmin <= 0:
                vmin = max(vmax * 1e-4, 1e-12)
            bounds_tv[scene] = (vmin, max(vmax, vmin * 1.001))
        else:
            bounds_tv[scene] = (1e-3, 1.0)

    cmap_rc = make_cmap()     # truncated magma  — upper-left triangle
    cmap_tv = make_cmap_tv()  # truncated viridis — lower-right triangle
    tick_formatter = mpl.ticker.FuncFormatter(_plain_log_formatter)

    n_rows = len(scenes)
    n_cols = len(thresholds)
    fig, axes = plt.subplots(
        n_rows, n_cols,
        figsize=(2.4 * n_cols, 2.4 * n_rows),
        constrained_layout=True, squeeze=False,
    )
    fig.set_constrained_layout_pads(w_pad=0.02, h_pad=0.02, wspace=0.02, hspace=0.02)

    for r, scene in enumerate(scenes):
        norm_rc = mpl.colors.Normalize(*bounds_rc[scene])
        norm_tv = LogNorm(*bounds_tv[scene])
        row_im_rc = row_im_tv = None

        for c, t in enumerate(thresholds):
            data_rc, mask_rc, data_tv, mask_tv = loaded[scene][t]
            H, W = data_rc.shape

            # Anti-diagonal (top-right → bottom-left) triangle masks.
            # Pixel at (row r, col c) is in the upper-left triangle when
            # c/(W-1) + r/(H-1) < 1, i.e. the line through the top-right and
            # bottom-left pixel centres.
            rows_idx = np.arange(H)[:, None]
            cols_idx = np.arange(W)[None, :]
            upper_left = (cols_idx * (H - 1) + rows_idx * (W - 1)) < (H - 1) * (W - 1)

            masked_rc = np.ma.array(data_rc, mask=mask_rc | ~upper_left)
            masked_tv = np.ma.array(data_tv, mask=mask_tv | upper_left)

            avg_rc = data_rc[~mask_rc].mean() if np.any(~mask_rc) else float("nan")
            avg_tv = data_tv[~mask_tv].mean() if np.any(~mask_tv) else float("nan")

            ax = axes[r][c]
            ax.set_facecolor("#230540")  # background for both transparent layers
            row_im_rc = ax.imshow(masked_rc, cmap=cmap_rc, norm=norm_rc, interpolation="nearest")
            row_im_tv = ax.imshow(masked_tv, cmap=cmap_tv, norm=norm_tv, interpolation="nearest")

            # White divider along the anti-diagonal (pixel-edge coordinates).
            ax.plot([W - 0.5, -0.5], [-0.5, H - 0.5], color="white", linewidth=0.8)

            bbox_kw = dict(boxstyle="square,pad=0.15", facecolor="black",
                           edgecolor="none", alpha=0.6)
            text_kw = dict(transform=ax.transAxes, color="white",
                           fontsize=11, clip_on=True, bbox=bbox_kw)
            ax.text(0.03, 0.97, f"{avg_rc:.2f}", va="top",    ha="left",  **text_kw)
            ax.text(0.97, 0.03, f"{avg_tv:.2f}", va="bottom", ha="right", **text_kw)

            if r == 0:
                ax.set_title(rf"$L_t = {t}$")
            if c == 0:
                ax.set_ylabel(SCENE_LABELS[scene])
            ax.set_xticks([])
            ax.set_yticks([])

        def _add_colorbar_linear(im, location):
            cb = fig.colorbar(
                im, ax=axes[r].tolist(), location=location,
                shrink=0.9, fraction=0.035, pad=0.01,
            )
            cb.ax.tick_params(labelsize=COLORBAR_TICK_FONTSIZE)
            return cb

        def _add_colorbar_log(im, location):
            cb = fig.colorbar(
                im, ax=axes[r].tolist(), location=location,
                shrink=0.9, fraction=0.035, pad=0.01,
            )
            cb.ax.yaxis.set_major_locator(mpl.ticker.LogLocator(base=10.0, subs=(1.0,)))
            cb.ax.yaxis.set_minor_locator(
                mpl.ticker.LogLocator(base=10.0, subs=tuple(range(2, 10)), numticks=12))
            cb.ax.yaxis.set_major_formatter(tick_formatter)
            cb.ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
            cb.ax.tick_params(labelsize=COLORBAR_TICK_FONTSIZE)
            return cb

        # Left bar = leaf_rpn_length (upper-left triangle, linear scale).
        # Right bar = traversed_voxels (lower-right triangle, log scale).
        _add_colorbar_linear(row_im_rc, "left")
        _add_colorbar_log(row_im_tv, "right")

    out = OUTPUT_DIR / save_name
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.02)
    print(f"saved {out}")
    plt.show()


if __name__ == "__main__":
    plot_combined_leaf_rpn_length(SCENES_FOR_COMBINED)
