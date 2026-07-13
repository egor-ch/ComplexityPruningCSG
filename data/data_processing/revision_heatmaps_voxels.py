"""
Visualize traversed-voxels heatmaps from revision PPM images (channel 1 = ray_traversed_voxels).
"""

from pathlib import Path

from revision_heatmaps import run

OUTPUT_DIR = Path(__file__).parent / "figs" / "revision_heatmaps_voxels"

if __name__ == "__main__":
    run(channel=1, colorbar_label="traversed voxels", output_dir=OUTPUT_DIR, background="black")
