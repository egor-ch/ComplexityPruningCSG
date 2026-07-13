"""
Compare ray complexity heatmaps across 3 rendering cases per (scene, threshold):
  - useKeeter=0  (useKeeter_0, hitMethod=RootFinding)
  - useKeeter=1  (useKeeter_1, hitMethod=RootFinding)
  - isLipschitz=1 (useKeeter_0, hitMethod=LipschitzTracing)

For each scene and threshold, a single PNG is produced containing three
subplots that share a common color scale (vmin/vmax computed across all 3).

PPM channel encoding: pixel_value = int(255.999 * metric_value)
Decoding: metric_value = (pixel_value + 1) // 256
Channel 0 (R): ray_complexity
Channel 1 (G): ray_traversed_voxels
"""

import json
import re
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, Normalize

IMAGES_DIR = Path(__file__).parent.parent / "nerpa_may_20" / "render_test" / "SimpleIA" / "level_max_10" / "images" / "revision"
OUTPUT_DIR = Path(__file__).parent / "figs" / "revision_heatmaps_compare"
SCENES_JSON = Path(__file__).parent / "scenes_nerpa.json"

THRESHOLDS = [0, 2, 4, 8, 16, 32]

# (label, useKeeter, hitMethod)
CASES = [
    ("useKeeter=0",   0, "RootFinding"),
    ("useKeeter=1",   1, "RootFinding"),
    ("isLipschitz=1", 0, "LipschitzTracing"),
]


def load_rpn_lengths(path: Path) -> dict[str, int]:
    with open(path, "r") as f:
        scenes = json.load(f)
    return {s["name"]: s["rpn_length"] for s in scenes}


def read_p3_ppm(path: Path) -> np.ndarray:
    """Read a P3 PPM file and return raw integer values as (H, W, 3) array."""
    with open(path, "r") as f:
        tokens = []
        for line in f:
            line = line.strip()
            if line.startswith("#"):
                continue
            tokens.extend(line.split())

    assert tokens[0] == "P3", f"Expected P3 format, got {tokens[0]}"
    width = int(tokens[1])
    height = int(tokens[2])
    values = np.array(tokens[4:], dtype=np.int32)
    return values.reshape(height, width, 3)


def decode_complexity(raw: np.ndarray) -> np.ndarray:
    """raw = int(255.999 * complexity) → complexity = (raw + 1) // 256."""
    return (raw.astype(np.int64) + 1) // 256


def parse_filename(name: str) -> dict | None:
    pattern = (
        r"Scene_(?P<scene>.+?)_Indices_useKeeter_(?P<keeter>\d+)"
        r"_threshold_(?P<threshold>\d+)"
        r"_shadows_(?P<shadows>\d+)"
        r"_root_(?P<root>\w+)"
        r"_hitMethod_(?P<hitMethod>\w+)\.ppm"
    )
    m = re.match(pattern, name)
    if not m:
        return None
    d = m.groupdict()
    d["threshold"] = int(d["threshold"])
    d["keeter"] = int(d["keeter"])
    return d


def make_heatmap(values: np.ndarray, mask: np.ndarray, title: str, ax: plt.Axes,
                 vmin: float, vmax: float, background: str = "black",
                 scale: str = "log"):
    masked = np.ma.array(values, mask=mask)
    cmap = plt.cm.inferno.copy()
    cmap.set_bad(color=background)
    if scale == "log":
        norm = LogNorm(vmin=vmin, vmax=vmax)
    elif scale == "linear":
        norm = Normalize(vmin=vmin, vmax=vmax)
    else:
        raise ValueError(f"Unknown scale {scale!r}; expected 'log' or 'linear'")
    im = ax.imshow(masked, cmap=cmap, interpolation="nearest", norm=norm)
    ax.set_title(title, fontsize=10)
    ax.axis("off")
    return im


def run(channel: int, colorbar_label: str, output_dir: Path, background: str = "black",
        scale: str = "log", normalize: bool = True) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    rpn_lengths = load_rpn_lengths(SCENES_JSON)

    ppm_files = sorted(IMAGES_DIR.glob("*.ppm"))
    if not ppm_files:
        raise FileNotFoundError(f"No PPM files found in {IMAGES_DIR}")

    # groups[scene][threshold][(keeter, hitMethod)] = path
    groups: dict[str, dict[int, dict[tuple[int, str], Path]]] = defaultdict(
        lambda: defaultdict(dict)
    )
    for path in ppm_files:
        meta = parse_filename(path.name)
        if meta is None:
            print(f"Skipping unrecognised filename: {path.name}")
            continue
        if meta["threshold"] not in THRESHOLDS:
            continue
        key = (meta["keeter"], meta["hitMethod"])
        groups[meta["scene"]][meta["threshold"]][key] = path

    case_keys = [(k, h) for (_, k, h) in CASES]

    for scene, threshold_map in sorted(groups.items()):
        if scene not in rpn_lengths:
            print(f"Skipping {scene}: no rpn_length entry in {SCENES_JSON.name}")
            continue
        rpn_length = rpn_lengths[scene]

        for t in THRESHOLDS:
            case_paths = threshold_map.get(t, {})
            missing = [label for (label, k, h) in CASES if (k, h) not in case_paths]
            if missing:
                print(f"Skipping {scene} threshold={t}: missing cases {missing}")
                continue

            ratios = []
            masks = []
            stats = []
            for label, k, h in CASES:
                path = case_paths[(k, h)]
                c = decode_complexity(read_p3_ppm(path)[:, :, channel])
                bg = c == 0
                ratio = c.astype(np.float64)
                if normalize:
                    ratio /= rpn_length
                hit = ratio[~bg]
                mean = float(hit.mean()) if hit.size else 0.0
                std = float(hit.std()) if hit.size else 0.0
                cv = std / mean * 100 if mean > 0 else 0.0
                ratios.append(ratio)
                masks.append(bg)
                stats.append((mean, std, cv))

            # Shared color scale across the 3 cases (over hit pixels only).
            hit_vals = np.concatenate(
                [r[~m].ravel() for r, m in zip(ratios, masks) if (~m).any()]
            ) if any((~m).any() for m in masks) else np.array([1.0, 10.0])
            if scale == "log":
                positive = hit_vals[hit_vals > 0]
                if positive.size == 0:
                    vmin, vmax = 1e-6, 1.0
                else:
                    vmin = float(positive.min())
                    vmax = float(positive.max())
                    if vmax <= vmin:
                        vmax = vmin * 10.0
            else:
                vmin = float(hit_vals.min()) if hit_vals.size else 0.0
                vmax = float(hit_vals.max()) if hit_vals.size else 1.0
                if vmax <= vmin:
                    vmax = vmin + 1.0

            fig, axes = plt.subplots(1, 3, figsize=(16, 5.5), constrained_layout=True)
            fig.suptitle(
                f"Scene: {scene}   threshold={t}   (rpn_length={rpn_length})",
                fontsize=12,
            )

            im = None
            for ax, (label, _, _), ratio, mask, (mean, std, cv) in zip(
                axes, CASES, ratios, masks, stats
            ):
                im = make_heatmap(ratio, mask, label, ax, vmin, vmax, background, scale)
                ax.text(
                    0.5, -0.04,
                    f"mean = {mean:.4g},  std = {std:.4g},  cv = {cv:.1f}%",
                    ha="center", va="top", transform=ax.transAxes, fontsize=9,
                )

            fig.colorbar(im, ax=axes, label=colorbar_label, shrink=0.85)
            out_path = output_dir / f"{scene}_threshold_{t}.png"
            fig.savefig(out_path, dpi=150, bbox_inches="tight")
            plt.close(fig)
            print(f"Saved: {out_path}")

    print(f"\nAll heatmaps written to {output_dir}")


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", choices=["log", "linear"], default="log",
                        help="Color scale for the shared norm (default: log)")
    parser.add_argument("--no-normalize", action="store_true",
                        help="Plot raw ray complexity instead of dividing by rpn_length")
    args = parser.parse_args()
    normalize = not args.no_normalize
    label = "ray complexity / rpn_length" if normalize else "ray complexity"
    run(channel=0, colorbar_label=label,
        output_dir=OUTPUT_DIR, scale=args.scale, normalize=normalize)


if __name__ == "__main__":
    main()
