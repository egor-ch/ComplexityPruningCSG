"""
Fit avg_render_per_pixel = A * G_avg + B * [(G_0 - 1) * L_avg - (L*G)_avg]

where:
  G_avg     = true_level_w_avg        (from voxel_tree_test/test_ray_complexity)
  L_avg     = rpn_length_w_avg        (from voxel_tree_test/test_ray_complexity)
  (L*G)_avg = rpn*level_w_avg         (from voxel_tree_test/test_ray_complexity)
  G_0       = user-defined constant (set below)
  A, B      = fitted coefficients

Data source (keeter=0):
  voxel_tree_test/test_ray_complexity  →  G_avg, L_avg, (L*G)_avg
  render_test                          →  avg_us_render_per_pixel
Both joined on threshold per scene.
"""

import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import nnls

from revision_heatmaps import decode_complexity, read_p3_ppm

# ── Terminal colours ─────────────────────────────────────────────────────────
_RESET  = "\033[0m"
_BOLD   = "\033[1m"
_CYAN   = "\033[36m"
_YELLOW = "\033[33m"
_GREEN  = "\033[32m"
_DIM    = "\033[2m"

# ── User-defined constants ───────────────────────────────────────────────────

# G_0 per scene. Add or remove scenes as needed.
# Used as: G_0 = log2(delta_X / eps) with scene-specific parameters.
eps = 1e-4 / 2.
G_0_PER_SCENE: dict[str, float] = {
    "Gears":             np.log2(2. / eps),
    "LipschitzMolecule": np.log2(2. / eps),
    "LipschitzTrees":    np.log2(2. / eps),
    "ManySpheres":       np.log2(42. / eps),
    "ManyGears":         np.log2(44. / eps),
    "LipschitzMonument": np.log2(2.8 / eps)
}

# Scene to fit. Set to None to pool all available scenes.
SCENE = None

# If False, drop the (L*G)_avg term: x2 = (G_0 - 1) * L_avg
USE_LG_AVG = True

# If True, fit an intercept: f = A*x1 + B*x2 + C
FIT_INTERCEPT = True

# Only use rows with threshold <= MAX_THRESHOLD. Set to None to use all.
MAX_THRESHOLD: int | None = 200

# ── Paths ────────────────────────────────────────────────────────────────────
BASE = Path(__file__).parent.parent
COMPLEXITY_DIR = BASE / "nerpa" / "voxel_tree_test" / "SimpleIA" / "level_max_10" / "test_ray_complexity"
RENDER_DIR     = BASE / "nerpa" / "render_test"    / "SimpleIA" / "level_max_10"
OUTPUT_DIR     = Path(__file__).parent / "figs" / "fit_render_complexity"

IMAGES_DIR = RENDER_DIR / "images" / "revision"

COMPLEXITY_PATTERN = re.compile(
    r"Scene_(?P<scene>.+?)_Indices_useKeeter_(?P<keeter>\d+)_isLipschitz_(?P<lipschitz>\d+)\.csv"
)
RENDER_PATTERN = re.compile(
    r"Scene_(?P<scene>.+?)_Indices_useKeeter_(?P<keeter>\d+)"
    r"_shadows_\d+_root_\w+_hitMethod_(?P<hitMethod>\w+)\.csv"
)
PPM_PATTERN = re.compile(
    r"Scene_(?P<scene>.+?)_Indices_useKeeter_(?P<keeter>\d+)"
    r"_threshold_(?P<threshold>\d+)"
    r"_shadows_\d+_root_\w+_hitMethod_\w+\.ppm"
)


def mean_leaf_rpn(path: Path) -> float:
    """Mean channel-2 (leaf_rpn_length) over non-background pixels."""
    raw = read_p3_ppm(path)
    hit_mask = decode_complexity(raw[:, :, 0]) > 0
    vals = decode_complexity(raw[:, :, 2])[hit_mask].astype(np.float64)
    return float(vals.mean()) if vals.size else 0.0


def build_ppm_index() -> dict[tuple[str, int], Path]:
    """Index PPM files as (scene, threshold) → path  (keeter=0, any root/hitMethod)."""
    index: dict[tuple[str, int], Path] = {}
    for path in IMAGES_DIR.glob("*.ppm"):
        m = PPM_PATTERN.match(path.name)
        if m and int(m["keeter"]) == 0:
            key = (m["scene"], int(m["threshold"]))
            index.setdefault(key, path)
    return index


def load_complexity(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, usecols=["threshold", "true_level_w_avg",
                                      "rpn_length_w_avg", "rpn*level_w_avg"])


def load_render(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, usecols=["threshold", "avg_us_render_per_pixel",
                                      "avg_iters", "avg_trav_voxels"])


def build_dataset(scene_filter: str | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[str]]:
    """Return (X1, X2, y, labels) where:
      X1: design matrix for  A*G + B*[(G0-1)*L - LG] (+ C)
      X2: design matrix for  A*V + B*Ll*M           (+ C)  V = avg_trav_voxels, Ll = mean leaf RPN (PPM ch2)
      y:  avg_us_render_per_pixel
    """
    complexity_index: dict[str, Path] = {}
    for path in COMPLEXITY_DIR.glob("*.csv"):
        m = COMPLEXITY_PATTERN.match(path.name)
        if m and int(m["keeter"]) == 0:
            complexity_index[m["scene"]] = path

    render_index: dict[str, Path] = {}
    for path in RENDER_DIR.glob("*.csv"):
        m = RENDER_PATTERN.match(path.name)
        if m and int(m["keeter"]) == 0:
            scene = m["scene"]
            if scene not in render_index or m["hitMethod"] == "RootFinding":
                render_index[scene] = path

    ppm_index = build_ppm_index()

    X1_rows, X2_rows, y_rows, labels = [], [], [], []
    for scene in sorted(complexity_index):
        if scene_filter is not None and scene != scene_filter:
            continue
        if scene not in render_index:
            print(f"No render CSV for scene '{scene}', skipping.")
            continue
        if scene not in G_0_PER_SCENE:
            print(f"No G_0 defined for scene '{scene}', skipping.")
            continue

        g0 = G_0_PER_SCENE[scene]
        df_c = load_complexity(complexity_index[scene])
        df_r = load_render(render_index[scene])
        df = df_c.merge(df_r, on="threshold", how="inner").dropna()
        if MAX_THRESHOLD is not None:
            df = df[df["threshold"] <= MAX_THRESHOLD]

        g_avg  = df["true_level_w_avg"].to_numpy()
        l_avg  = df["rpn_length_w_avg"].to_numpy()
        lg_avg = df["rpn*level_w_avg"].to_numpy()
        m_avg  = df["avg_iters"].to_numpy()
        v_avg  = df["avg_trav_voxels"].to_numpy()
        f      = df["avg_us_render_per_pixel"].to_numpy()

        x1_b = (g0 - 1) * l_avg - lg_avg if USE_LG_AVG else (g0 - 1) * l_avg

        for i, t in enumerate(df["threshold"]):
            ppm_key = (scene, int(t))
            if ppm_key not in ppm_index:
                continue
            leaf_rpn = mean_leaf_rpn(ppm_index[ppm_key])
            tail = [1.0] if FIT_INTERCEPT else []
            X1_rows.append([g_avg[i], x1_b[i]] + tail)
            X2_rows.append([v_avg[i], leaf_rpn * m_avg[i]] + tail)
            y_rows.append(f[i])
            labels.append(f"{scene}  thr={t}")

    return np.array(X1_rows), np.array(X2_rows), np.array(y_rows), labels


def fit(X: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Non-negative least-squares fit (all coefficients >= 0).
    Returns [A, B] or [A, B, C] depending on FIT_INTERCEPT."""
    coeffs, _ = nnls(X, y)
    return coeffs


def r_squared(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    ss_res = np.sum((y_true - y_pred) ** 2)
    ss_tot = np.sum((y_true - y_true.mean()) ** 2)
    return 1.0 - ss_res / ss_tot


def plot_scene(scene: str, y: np.ndarray, y_pred: np.ndarray,
               coeffs: np.ndarray, r2: float, formula: str, suffix: str,
               show_g0: bool = False) -> None:
    A, B = coeffs[0], coeffs[1]
    C = coeffs[2] if FIT_INTERCEPT else None
    residuals = y - y_pred

    fig, (ax, ax_res) = plt.subplots(1, 2, figsize=(13, 5))
    fig.suptitle(f"{scene}  —  {formula}", fontsize=11)

    lo, hi = min(y.min(), y_pred.min()), max(y.max(), y_pred.max())
    ax.scatter(y, y_pred, alpha=0.7, zorder=3)
    ax.plot([lo, hi], [lo, hi], "k--", linewidth=1, label="ideal")
    ax.set_xlabel("measured (µs)")
    ax.set_ylabel("predicted (µs)")
    coeff_str = f"A={A:.4f},  B={B:.4f}" + (f",  C={C:.4f}" if C is not None else "")
    g0_str = f",  G₀={G_0_PER_SCENE[scene]:.3f}" if show_g0 else ""
    ax.set_title(f"{coeff_str}{g0_str},  R²={r2:.4f}")
    ax.legend()
    ax.grid(True, linestyle="--", alpha=0.4)

    ax_res.axhline(0, color="k", linewidth=1, linestyle="--")
    ax_res.scatter(y_pred, residuals, alpha=0.7, zorder=3)
    ax_res.set_xlabel("predicted (µs)")
    ax_res.set_ylabel("residual (µs)")
    ax_res.set_title("Residuals")
    ax_res.grid(True, linestyle="--", alpha=0.4)

    fig.tight_layout()
    out_path = OUTPUT_DIR / f"{scene}_{suffix}.png"
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    formula1 = "A·G + B·[(G₀−1)·L − LG]" if USE_LG_AVG else "A·G + B·(G₀−1)·L"
    formula2 = "A·V + B·Lₗ·M"
    if FIT_INTERCEPT:
        formula1 += " + C"
        formula2 += " + C"

    scenes = [SCENE] if SCENE is not None else sorted(G_0_PER_SCENE.keys())

    for scene in scenes:
        X1, X2, y, _ = build_dataset(scene_filter=scene)

        if X1.size == 0:
            print(f"No data for scene '{scene}', skipping.")
            continue

        coeffs1 = fit(X1, y)
        y_pred1 = X1 @ coeffs1
        r2_1 = r_squared(y, y_pred1)

        coeffs2 = fit(X2, y)
        y_pred2 = X2 @ coeffs2
        r2_2 = r_squared(y, y_pred2)

        def fmt_coeffs(c: np.ndarray) -> str:
            s = f"A={_GREEN}{c[0]:.6f}{_RESET}  B={_GREEN}{c[1]:.6f}{_RESET}"
            if FIT_INTERCEPT:
                s += f"  C={_GREEN}{c[2]:.6f}{_RESET}"
            return s

        print(f"\n{_BOLD}{_CYAN}Scene: {scene}{_RESET}"
              f"  {_DIM}G₀ = {G_0_PER_SCENE[scene]:.4f}{_RESET}")
        print(f"  {_BOLD}{_YELLOW}Model 1{_RESET}  {_DIM}({formula1}){_RESET}")
        print(f"    {fmt_coeffs(coeffs1)}")
        print(f"    R² = {_BOLD}{r2_1:.4f}{_RESET}")
        print(f"  {_BOLD}{_YELLOW}Model 2{_RESET}  {_DIM}({formula2}){_RESET}")
        print(f"    {fmt_coeffs(coeffs2)}")
        print(f"    R² = {_BOLD}{r2_2:.4f}{_RESET}")

        plot_scene(scene, y, y_pred1, coeffs1, r2_1, formula1, "model1", show_g0=True)
        plot_scene(scene, y, y_pred2, coeffs2, r2_2, formula2, "model2")


if __name__ == "__main__":
    main()
