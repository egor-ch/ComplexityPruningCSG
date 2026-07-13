"""
Compare traversed-voxels heatmaps across 3 rendering cases per (scene, threshold)
using channel 1 = ray_traversed_voxels. One figure per (scene, threshold) with 3
subplots sharing a single color scale (log or linear, normalized or raw).
"""

import argparse
from pathlib import Path

from revision_heatmaps_compare import run

OUTPUT_DIR = Path(__file__).parent / "figs" / "revision_heatmaps_voxels_compare"

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scale", choices=["log", "linear"], default="log",
                        help="Color scale for the shared norm (default: log)")
    parser.add_argument("--no-normalize", action="store_true",
                        help="Plot raw traversed voxels instead of dividing by rpn_length")
    args = parser.parse_args()
    normalize = not args.no_normalize
    label = "traversed voxels / rpn_length" if normalize else "traversed voxels"
    run(channel=1, colorbar_label=label,
        output_dir=OUTPUT_DIR, background="black",
        scale=args.scale, normalize=normalize)
