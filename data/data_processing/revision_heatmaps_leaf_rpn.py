"""
Visualize leaf RPN length heatmaps from revision PPM images (channel 2 = leaf_rpn_length).
"""

from pathlib import Path

from revision_heatmaps import run

OUTPUT_DIR = Path(__file__).parent / "figs" / "revision_heatmaps_leaf_rpn"

if __name__ == "__main__":
    run(channel=2, colorbar_label="leaf RPN length / rpn_length", output_dir=OUTPUT_DIR, background="lightgray")
