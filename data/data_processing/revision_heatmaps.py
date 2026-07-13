"""
Visualize ray complexity heatmaps from revision PPM images (channel 0 = ray_complexity).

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

IMAGES_DIR = Path(__file__).parent.parent / "nerpa" / "render_test" / "SimpleIA" / "level_max_10" / "images" / "revision"
OUTPUT_DIR = Path(__file__).parent / "figs" / "revision_heatmaps"
SCENES_JSON = Path(__file__).parent / "scenes_nerpa.json"

THRESHOLDS = [0, 2, 4, 8, 16, 32]


def load_rpn_lengths(path: Path) -> dict[str, int]:
    with open(path, "r") as f:
        scenes = json.load(f)
    return {s["name"]: s["rpn_length"] for s in scenes}


def read_p3_ppm(path: Path) -> np.ndarray:
    """Read a P3 PPM file and return raw integer values as (H, W, 3) array.
    PIL clamps values to [0, maxval], so we parse the ASCII manually to get
    true complexity values that exceed 255."""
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
    # tokens[3] is maxval (255 in our files, but actual values may exceed it)

    values = np.array(tokens[4:], dtype=np.int32)
    # Each pixel is 3 values (R G B), all equal to the same raw complexity encoding
    pixels = values.reshape(height, width, 3)
    return pixels


def decode_complexity(raw: np.ndarray) -> np.ndarray:
    """Convert raw PPM channel values back to integer ray complexities.
    Encoding: raw = int(255.999 * complexity), so complexity = (raw + 1) // 256.
    Background (no hit) pixels have raw=0 → complexity=0."""
    return (raw.astype(np.int64) + 1) // 256


def parse_filename(name: str) -> dict | None:
    """Extract metadata from a revision PPM filename."""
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


def make_heatmap(values: np.ndarray, mask: np.ndarray, title: str, ax: plt.Axes, vmin: float, vmax: float, background: str = "black") -> plt.cm.ScalarMappable:
    """Plot a heatmap on the given axes. `mask` is True for background pixels."""
    masked = np.ma.array(values, mask=mask)
    cmap = plt.cm.inferno.copy()
    cmap.set_bad(color=background)
    im = ax.imshow(masked, cmap=cmap, interpolation="nearest", vmin=vmin, vmax=vmax)
    ax.set_title(title, fontsize=10)
    ax.axis("off")
    return im


def run(channel: int, colorbar_label: str, output_dir: Path, background: str = "black") -> None:
    output_dir.mkdir(parents=True, exist_ok=True)

    rpn_lengths = load_rpn_lengths(SCENES_JSON)

    ppm_files = sorted(IMAGES_DIR.glob("*.ppm"))
    if not ppm_files:
        raise FileNotFoundError(f"No PPM files found in {IMAGES_DIR}")

    # Group by scene → {threshold: path} for useKeeter=0 only
    groups: dict[str, dict[int, Path]] = defaultdict(dict)
    for path in ppm_files:
        meta = parse_filename(path.name)
        if meta is None:
            print(f"Skipping unrecognised filename: {path.name}")
            continue
        if meta["keeter"] != 0:
            continue
        if meta["threshold"] not in THRESHOLDS:
            continue
        groups[meta["scene"]][meta["threshold"]] = path

    for scene, threshold_paths in sorted(groups.items()):
        missing = [t for t in THRESHOLDS if t not in threshold_paths]
        if missing:
            print(f"Skipping {scene}: missing thresholds {missing}")
            continue

        if scene not in rpn_lengths:
            print(f"Skipping {scene}: no rpn_length entry in {SCENES_JSON.name}")
            continue
        rpn_length = rpn_lengths[scene]

        for t in THRESHOLDS:
            c = decode_complexity(read_p3_ppm(threshold_paths[t])[:, :, channel])
            background_mask = c == 0
            ratio = c.astype(np.float64) / rpn_length
            hit = ratio[~background_mask]
            vmin = float(hit.min()) if hit.size else 0.0
            vmax = float(hit.max()) if hit.size else 1.0
            mean = float(hit.mean()) if hit.size else 0.0
            std = float(hit.std()) if hit.size else 0.0
            rel = std / mean * 100 if mean > 0 else 0.0

            fig, ax = plt.subplots(figsize=(6, 5), constrained_layout=True)
            fig.suptitle(
                f"Scene: {scene}   useKeeter=0   threshold={t}   (rpn_length={rpn_length})",
                fontsize=12,
            )
            im = make_heatmap(ratio, background_mask, f"threshold={t}", ax, vmin, vmax, background)
            ax.text(0.5, -0.04, f"mean = {mean:.4g},  std = {std:.4g},  cv = {rel:.1f}%",
                    ha="center", va="top", transform=ax.transAxes, fontsize=9)

            cb = fig.colorbar(im, ax=ax, label=colorbar_label, shrink=0.8)
            out_path = output_dir / f"{scene}_useKeeter_0_threshold_{t}.png"
            fig.savefig(out_path, dpi=150, bbox_inches="tight")
            plt.close(fig)
            print(f"Saved: {out_path}")

    print(f"\nAll heatmaps written to {output_dir}")


def main() -> None:
    run(channel=0, colorbar_label="ray complexity / rpn_length", output_dir=OUTPUT_DIR)


if __name__ == "__main__":
    main()
