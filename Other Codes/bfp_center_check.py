# -*- coding: utf-8 -*-
"""
bfp_center_check.py
Check whether the BFP circle in a LightField CSV image is centered at a target pixel
(default 512, 512) and report how far / which way to move it.

Usage:
    python bfp_center_check.py image.csv
    python bfp_center_check.py image.csv --target 512 512 --no-plot
    python bfp_center_check.py image.csv --tol 2 --one-based

Pixel convention: (x, y) = (column, row), 0-based, row 0 at the top as LightField
displays it. Use --one-based if your (512, 512) is counted from 1.

CSV formats handled (LightField "Export to CSV" matrix layout, or a plain matrix):
    Begin Frame 1 / Begin Region ...      <- skipped
    ,x0,x1,x2,...                         <- header row with x labels (optional)
    y0,v,v,v,...                          <- row label + intensities
"""

import argparse
import glob
import os
import sys

import numpy as np
from scipy import ndimage

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
LOG_PREFIXES = ("bfp_sweep_", "mirror_calibration_", "momentum_sweep")
MAX_LISTED = 20

DEFAULT_TARGET = (512.0, 512.0)
DEFAULT_TOL_PX = 2.0     # applied separately to x and y
DEFAULT_THRESH = 0.25     # fraction of (peak - background) that counts as 'inside the disk'
STABILITY_THRESHES = (0.15, 0.25, 0.35)


def list_csv_files(folder):
    """Image CSVs in folder, newest first (sweep/calibration logs excluded)."""
    files = [p for p in glob.glob(os.path.join(folder, "*.csv"))
             if not os.path.basename(p).startswith(LOG_PREFIXES)]
    return sorted(files, key=os.path.getmtime, reverse=True)


def pick_csv(folder):
    """Show the CSV files in folder and return the one the user selects."""
    files = list_csv_files(folder)
    if not files:
        sys.exit(f"[ERROR] No image CSV files found in {folder}")
    shown = files[:MAX_LISTED]
    print(f"\nCSV files in {folder} (newest first):")
    for i, p in enumerate(shown, 1):
        tag = "  (newest — press Enter)" if i == 1 else ""
        print(f"  [{i}] {os.path.basename(p)}{tag}")
    if len(files) > len(shown):
        print(f"  ... {len(files) - len(shown)} older file(s) not listed")
    while True:
        ans = input("Select a file number (or paste a path): ").strip().strip('"\'')
        if not ans:
            return shown[0]
        if ans.isdigit() and 1 <= int(ans) <= len(shown):
            return shown[int(ans) - 1]
        if os.path.isfile(ans):
            return ans
        print("  Not a valid choice — try again.")


def load_image(path):
    """Read a LightField CSV into a 2-D float array (rows = y, cols = x)."""
    rows = []
    with open(path, newline="") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(("Begin", "End")):
                continue
            cells = line.split(",")
            try:
                rows.append([float(c) if c.strip() else np.nan for c in cells])
            except ValueError:
                continue  # text header line
    if not rows:
        raise ValueError(f"No numeric data found in {path}")

    width = max(len(r) for r in rows)
    data = np.full((len(rows), width), np.nan)
    for i, r in enumerate(rows):
        data[i, :len(r)] = r

    # Header row of x labels: first cell empty, rest numeric.
    if np.isnan(data[0, 0]) and not np.isnan(data[0, 1:]).any():
        data = data[1:]
    # Row-label column: monotonic and not intensity-like (first column of every row).
    first = data[:, 0]
    if not np.isnan(first).any() and data.shape[1] > 2 and np.all(np.diff(first) > 0):
        if abs(np.diff(first)).std() < 1e-6 * max(abs(first).max(), 1):
            data = data[:, 1:]
    return np.nan_to_num(data, nan=0.0)


def find_circle(img, thresh=DEFAULT_THRESH):
    """Return (cx, cy, radius, mask) of the bright BFP disk, 0-based pixel coords.

    A low threshold is used on purpose: the BFP intensity falls off toward the rim,
    and a high threshold clips the dim side of the disk and biases the center.
    """
    smooth = ndimage.gaussian_filter(img, 3)
    bg = np.percentile(smooth, 5)
    peak = np.percentile(smooth, 99.5)
    if peak - bg <= 0:
        raise ValueError("Image has no contrast — is the lamp/laser on?")
    mask = smooth > bg + thresh * (peak - bg)

    labels, n = ndimage.label(mask)
    if n == 0:
        raise ValueError("No bright region found.")
    sizes = ndimage.sum(mask, labels, range(1, n + 1))
    mask = ndimage.binary_fill_holes(labels == (np.argmax(sizes) + 1))

    edge = mask & ~ndimage.binary_erosion(mask)
    ys, xs = np.nonzero(edge)
    if len(xs) < 20:
        raise ValueError("Bright region too small to fit a circle.")

    # Algebraic (Kasa) least-squares circle fit on the boundary.
    A = np.column_stack([2 * xs, 2 * ys, np.ones_like(xs)])
    b = xs.astype(float) ** 2 + ys.astype(float) ** 2
    (cx, cy, c), *_ = np.linalg.lstsq(A, b, rcond=None)
    r = np.sqrt(c + cx ** 2 + cy ** 2)
    return cx, cy, r, mask


def describe_move(dx, dy):
    """Human-readable move for the circle to reach the target (image view)."""
    parts = []
    if abs(dx) >= 0.05:
        parts.append(f"{abs(dx):.1f} px {'RIGHT (+x)' if dx > 0 else 'LEFT (-x)'}")
    if abs(dy) >= 0.05:
        parts.append(f"{abs(dy):.1f} px {'DOWN (+y)' if dy > 0 else 'UP (-y)'}")
    return " and ".join(parts) if parts else "no move needed"


def edge_pixels(mask, cx, cy):
    """Disk edge pixels along the row and column through the circle center.

    Returns (x_minus, x_plus, y_minus, y_plus), 0-based: the first/last disk pixel
    on row round(cy) (left/right) and on column round(cx) (top/bottom).
    """
    row = np.nonzero(mask[int(round(cy)), :])[0]
    col = np.nonzero(mask[:, int(round(cx))])[0]
    if len(row) == 0 or len(col) == 0:
        raise ValueError("Circle center lies outside the detected disk.")
    return int(row[0]), int(row[-1]), int(col[0]), int(col[-1])


def save_plot(img, mask, cx, cy, r, target, out_path, edges=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(7, 7))
    ax.imshow(img, cmap="gray", origin="upper")
    ax.contour(mask, levels=[0.5], colors="yellow", linewidths=0.8)
    ax.add_patch(plt.Circle((cx, cy), r, fill=False, color="cyan", lw=1.5, label="fitted circle"))
    ax.plot(cx, cy, "c+", ms=14, label=f"circle center ({cx:.1f}, {cy:.1f})")
    ax.plot(*target, "rx", ms=12, label=f"target ({target[0]:.0f}, {target[1]:.0f})")
    if edges is not None:
        x_minus, x_plus, y_minus, y_plus = edges
        ax.plot([x_minus, x_plus, cx, cx], [cy, cy, y_minus, y_plus], "o", color="orange",
                ms=6, label="edge pixels (x-, x+, y-, y+)")
    ax.legend(loc="upper right", fontsize=8)
    ax.set_xlabel("x (px)")
    ax.set_ylabel("y (px)")
    fig.tight_layout()
    fig.savefig(out_path, dpi=120)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", nargs="?", help="LightField CSV export of the BFP image "
                    "(prompted for if omitted)")
    ap.add_argument("--target", type=float, nargs=2, default=DEFAULT_TARGET, metavar=("X", "Y"),
                    help="target center pixel (default 512 512)")
    ap.add_argument("--tol", type=float, default=DEFAULT_TOL_PX,
                    help=f"centered if |dx| and |dy| are each within this many px (default {DEFAULT_TOL_PX})")
    ap.add_argument("--thresh", type=float, default=DEFAULT_THRESH,
                    help=f"disk threshold as a fraction of peak-background (default {DEFAULT_THRESH})")
    ap.add_argument("--one-based", action="store_true",
                    help="treat --target and the printed coordinates as 1-based pixels")
    ap.add_argument("--no-plot", action="store_true",
                    help="skip saving the overlay PNG (saved next to the CSV by default)")
    args = ap.parse_args()

    if not args.csv:
        args.csv = pick_csv(SCRIPT_DIR)

    img = load_image(args.csv)
    print(f"Loaded {os.path.basename(args.csv)}: {img.shape[1]} x {img.shape[0]} px (x by y)")

    cx, cy, r, mask = find_circle(img, args.thresh)
    shift = 1.0 if args.one_based else 0.0
    tx, ty = args.target[0] - shift, args.target[1] - shift
    dx, dy = tx - cx, ty - cy
    off = float(np.hypot(dx, dy))

    print(f"BFP circle center : ({cx + shift:.1f}, {cy + shift:.1f}) px   radius {r:.1f} px")
    edges = edge_pixels(mask, cx, cy)
    x_minus, x_plus, y_minus, y_plus = edges
    print(f"Edge pixels at the center row/column (y = {int(round(cy)) + shift:.0f}, "
          f"x = {int(round(cx)) + shift:.0f}):")
    print(f"  -x edge : x = {x_minus + shift:.0f}     +x edge : x = {x_plus + shift:.0f}     "
          f"(diameter {x_plus - x_minus + 1} px, midpoint x = {(x_minus + x_plus) / 2 + shift:.1f})")
    print(f"  -y edge : y = {y_minus + shift:.0f}     +y edge : y = {y_plus + shift:.0f}     "
          f"(diameter {y_plus - y_minus + 1} px, midpoint y = {(y_minus + y_plus) / 2 + shift:.1f})")
    print(f"Target            : ({args.target[0]:.1f}, {args.target[1]:.1f}) px")
    print(f"Offset to target  : dx = {dx:+.1f} px, dy = {dy:+.1f} px  ({off:.1f} px total)")

    spread = []
    for t in STABILITY_THRESHES:
        try:
            sx, sy, _, _ = find_circle(img, t)
            spread.append((sx, sy))
        except ValueError:
            pass
    if len(spread) > 1:
        sp = np.array(spread)
        wobble = float(np.max(np.ptp(sp, axis=0)))
        print(f"Threshold stability ({STABILITY_THRESHES[0]}-{STABILITY_THRESHES[-1]}): "
              f"center moves by {wobble:.1f} px")
        if wobble > args.tol:
            print("[WARNING] Center depends on the threshold — the disk edge is uneven "
                  "(vignetting/clipping). Treat the offset as approximate.")

    edge_gap = min(cx - r, cy - r, img.shape[1] - 1 - (cx + r), img.shape[0] - 1 - (cy + r))
    if edge_gap < 0:
        print("[WARNING] Circle touches/exceeds the image edge — the fit may be biased. "
              "Check the circle is fully on the sensor.")

    if abs(dx) <= args.tol and abs(dy) <= args.tol:
        print(f"\nCENTERED (|dx| and |dy| both within {args.tol:.1f} px).")
    else:
        print(f"\nNOT centered. Move the circle {describe_move(dx, dy)}.")

    if not args.no_plot:
        out = os.path.splitext(args.csv)[0] + "_bfp_center.png"
        save_plot(img, mask, cx, cy, r, (tx, ty), out, edges)
        print(f"Overlay saved: {out}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(f"[ERROR] {exc}")
