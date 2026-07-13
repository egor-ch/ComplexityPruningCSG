"""
Scatter plots: x = mean channel value per image (excluding background),
               y = leaves_num from CSV.
Each point is one threshold; two series per plot (useKeeter=0 and useKeeter=1).
One PNG per scene.
"""

import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from revision_heatmaps import decode_complexity, read_p3_ppm

DATA_DIR = Path(__file__).parent.parent / "nerpa" / "render_test" / "SimpleIA" / "level_max_10"
IMAGES_DIR = DATA_DIR / "images" / "revision"
OUTPUT_DIR = Path(__file__).parent / "figs" / "revision_scatter"

CSV_PATTERN = re.compile(
    r"Scene_(?P<scene>.+?)_Indices_useKeeter_(?P<keeter>\d+)"
    r"_shadows_(?P<shadows>\d+)_root_(?P<root>\w+)_hitMethod_(?P<hitMethod>\w+)\.csv"
)
PPM_PATTERN = re.compile(
    r"Scene_(?P<scene>.+?)_Indices_useKeeter_(?P<keeter>\d+)"
    r"_threshold_(?P<threshold>\d+)"
    r"_shadows_(?P<shadows>\d+)_root_(?P<root>\w+)_hitMethod_(?P<hitMethod>\w+)\.ppm"
)


def image_stats(path: Path, channel: int) -> tuple[float, float, int, int]:
    """Return (mean_channel, mean_rpn_ch2, N total pixels, K background pixels).
    Background is determined by channel 0 (ray_complexity == 0)."""
    raw = read_p3_ppm(path)
    hit_mask = decode_complexity(raw[:, :, 0]) > 0
    n = raw[:, :, 0].size
    k = int((~hit_mask).sum())
    ch_vals = decode_complexity(raw[:, :, channel])[hit_mask].astype(np.float64)
    rpn_vals = decode_complexity(raw[:, :, 2])[hit_mask].astype(np.float64)
    mean_ch = float(ch_vals.mean()) if ch_vals.size else 0.0
    mean_rpn = float(rpn_vals.mean()) if rpn_vals.size else 0.0
    return mean_ch, mean_rpn, n, k


def load_csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, usecols=["threshold", "leaves_num", "avg_us_render_per_pixel"])


def main(channel: int = 0, channel_label: str = "ray complexity", max_threshold: int | None = None) -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # Index PPM files: (scene, keeter, threshold, root, hitMethod) → path
    ppm_index: dict[tuple, Path] = {}
    for path in IMAGES_DIR.glob("*.ppm"):
        m = PPM_PATTERN.match(path.name)
        if m:
            key = (m["scene"], int(m["keeter"]), int(m["threshold"]), m["root"], m["hitMethod"])
            ppm_index[key] = path

    # Index CSV files: (scene, keeter, root, hitMethod) → path
    csv_index: dict[tuple, Path] = {}
    for path in DATA_DIR.glob("*.csv"):
        m = CSV_PATTERN.match(path.name)
        if m:
            key = (m["scene"], int(m["keeter"]), m["root"], m["hitMethod"])
            csv_index[key] = path

    # Collect all scenes present in both indexes
    scenes = sorted({k[0] for k in csv_index})

    for scene in scenes:
        fig, (ax, ax2, ax3) = plt.subplots(1, 3, figsize=(18, 5))
        fig.suptitle(scene, fontsize=11)
        ax.set_xlabel(f"mean {channel_label} (non-background pixels)")
        ax.set_ylabel("leaves_num")
        ax2.set_xlabel(f"mean {channel_label} (non-background pixels)")
        ax2.set_ylabel("avg render per pixel (µs)")
        ax3.set_xlabel("threshold")
        ax3.set_ylabel(f"mean {channel_label} (non-background pixels)")

        plotted = False
        for keeter, color, marker in [(0, "tab:blue", "o"), (1, "tab:orange", "s")]:
            # Find a matching CSV (prefer RootFinding, fall back to any)
            csv_key = next(
                (k for k in csv_index if k[0] == scene and k[1] == keeter and k[3] == "RootFinding"),
                next((k for k in csv_index if k[0] == scene and k[1] == keeter), None),
            )
            if csv_key is None:
                continue

            df = load_csv(csv_index[csv_key])
            root, hit_method = csv_key[2], csv_key[3]

            xs, ys_leaves, ys_render, labels = [], [], [], []
            for _, row in df.iterrows():
                threshold = int(row["threshold"])
                if max_threshold is not None and threshold > max_threshold:
                    continue
                ppm_key = (scene, keeter, threshold, root, hit_method)
                if ppm_key not in ppm_index:
                    continue
                mean, _, _, _ = image_stats(ppm_index[ppm_key], channel)
                xs.append(mean)
                ys_leaves.append(row["leaves_num"])
                ys_render.append(row["avg_us_render_per_pixel"])
                labels.append(str(threshold))

            if not xs:
                continue

            label = f"useKeeter={keeter}"
            ax.scatter(xs, ys_leaves, color=color, marker=marker, label=label, zorder=3)
            ax2.scatter(xs, ys_render, color=color, marker=marker, label=label, zorder=3)
            ax3.scatter([int(l) for l in labels], xs, color=color, marker=marker, label=label, zorder=3)
            for x, yl, yr, lbl in zip(xs, ys_leaves, ys_render, labels):
                ax.annotate(lbl, (x, yl), textcoords="offset points", xytext=(4, 4), fontsize=7)
                ax2.annotate(lbl, (x, yr), textcoords="offset points", xytext=(4, 4), fontsize=7)
                ax3.annotate(lbl, (int(lbl), x), textcoords="offset points", xytext=(4, 4), fontsize=7)
            plotted = True

        if not plotted:
            plt.close(fig)
            continue

        for a in (ax, ax2, ax3):
            a.set_xscale("log")
            a.set_yscale("log")
            a.legend()
            a.grid(True, linestyle="--", alpha=0.4, which="both")
        fig.tight_layout()
        out_path = OUTPUT_DIR / f"{scene}.png"
        fig.savefig(out_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"Saved: {out_path}")

    print(f"\nAll scatter plots written to {OUTPUT_DIR}")


if __name__ == "__main__":
    main(channel=0, channel_label="ray complexity", max_threshold=200)
