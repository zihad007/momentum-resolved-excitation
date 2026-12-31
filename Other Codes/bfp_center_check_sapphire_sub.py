# -*- coding: utf-8 -*-
"""
bfp_center_check_sapphire_sub.py
Check whether the BFP is centered at a target pixel (default 512, 512) using the FULL
objective pupil, k|| = -NA to +NA (2.6 wide for NA 1.3), for samples on sapphire.

Difference from bfp_center_check.py: that script thresholds the image and fits the
bright disk, whose edge is k|| = +/-1 for a sample on glass. This one fits the outer
pupil edge at k|| = +/-NA.

How it works:
  1. Coarse search for a circular intensity drop near the expected radius.
  2. Along 360 rays, fit a blurred step on a sloping background. This separates the real
     edge from lamp light that fades gradually toward the rim.
  3. Fit center and radius of the rim, leaving out arcs that are vignetted or do not
     follow the rest of it. The imaging stretches the BFP by ~1%, so the rim is slightly
     elliptical; its shape is held fixed so a vignetted arc cannot distort the fit.
  4. If the k|| = +/-1 disk is visible inside the pupil, its shape replaces the default
     stretch, and its center is reported as an independent check. The result itself
     always comes from the outer rim.

Usage (CSV files are looked up in the folder you run the script FROM):
    python bfp_center_check_sapphire_sub.py                  (pick a CSV from a list)
    python bfp_center_check_sapphire_sub.py image.csv
    python bfp_center_check_sapphire_sub.py image.csv --target 512 512 --tol 2 --no-plot
    python bfp_center_check_sapphire_sub.py image.csv --na 1.3 --px-per-k 313

Pixel convention: (x, y) = (column, row), 0-based, row 0 at the top as LightField
displays it. Use --one-based if your (512, 512) is counted from 1.
"""

import argparse
import os
import sys

import numpy as np
from scipy import ndimage
from scipy.special import erfc

from bfp_center_check import (DEFAULT_TARGET, DEFAULT_TOL_PX,
                              describe_move, load_image, pick_csv)

DEFAULT_NA = 1.3
DEFAULT_PX_PER_K = 313.0      # pixels per unit k||, from the k|| = +/-1 lamp calibration
RADIUS_RANGE = 0.08           # pupil radius searched within +/- this fraction of expected
CENTER_RANGE_PX = 100         # pupil center searched within +/- this of the image center
N_RAYS = 360
PROFILE_HALF_PX = 32          # each ray is fitted within +/- this of the current rim
EDGE_WINDOW_PX = 18           # edge position allowed within +/- this of the current rim
EDGE_STEP_PX = 0.5
BLUR_WIDTHS_PX = (1.5, 2.0, 3.0, 4.0, 6.0, 8.0)   # Gaussian sigma of the edge blur
MIN_COVERAGE = 0.5            # fraction of the rim that must be usable
MIN_EDGE_DROP = 0.25          # fractional intensity drop across the rim
MAX_RMS_PX = 2.5
DEFAULT_SHAPE = (-0.0065, 0.0)       # BFP stretch (cos 2t, sin 2t) as a fraction of the radius
MAX_ELLIPTICITY = 0.04        # larger distortion than this is not a real disk
INNER_AGREE_PX = 5.0          # warn if the k|| = 1 disk center differs by more than this

ANGLES = np.linspace(0, 2 * np.pi, N_RAYS, endpoint=False)
OFFSETS = np.arange(-PROFILE_HALF_PX, PROFILE_HALF_PX + 0.25, 0.5)
SHIFTS = np.arange(-EDGE_WINDOW_PX, EDGE_WINDOW_PX + 0.01, EDGE_STEP_PX)


def coarse_search(img, r_expected):
    """Coarse (cx, cy, r): the circle with the strongest outward drop around its rim."""
    step = 8
    small = ndimage.uniform_filter(img, step)[::step, ::step]
    bg = np.percentile(small, 1)
    span = np.percentile(small, 99.5) - bg
    if span <= 0:
        raise ValueError("Image has no contrast — is the lamp/laser on?")
    # Log scale: the dim outer ring counts as much as the bright center.
    logi = np.log(np.clip(small - bg, 0, None) + 0.02 * span)
    gy, gx = np.gradient(logi)

    ang = ANGLES[::4]
    cos, sin = np.cos(ang), np.sin(ang)
    h, w = small.shape
    x0, y0 = (w - 1) / 2, (h - 1) / 2
    r0 = r_expected / step

    def score(cx, cy, r):
        x = np.rint(cx + r * cos).astype(int)
        y = np.rint(cy + r * sin).astype(int)
        ok = (x >= 0) & (x < w) & (y >= 0) & (y < h)
        if ok.mean() < MIN_COVERAGE:
            return -np.inf
        drop = -(gx[y[ok], x[ok]] * cos[ok] + gy[y[ok], x[ok]] * sin[ok])
        # Capped mean: a few very steep points cannot outvote a complete rim.
        return np.mean(np.clip(drop, -0.2, 0.2)) + np.median(drop)

    n = int(CENTER_RANGE_PX / step)
    best = (-np.inf, x0, y0, r0)
    for r in np.arange(r0 * (1 - RADIUS_RANGE), r0 * (1 + RADIUS_RANGE) + 0.5, 1.0):
        for ox in range(-n, n + 1):
            for oy in range(-n, n + 1):
                s = score(x0 + ox, y0 + oy, r)
                if s > best[0]:
                    best = (s, x0 + ox, y0 + oy, r)
    _, bx, by, br = best
    for r in br + np.arange(-1, 1.1, 0.5):
        for ox in np.arange(-2, 2.1, 0.5):
            for oy in np.arange(-2, 2.1, 0.5):
                s = score(bx + ox, by + oy, r)
                if s > best[0]:
                    best = (s, bx + ox, by + oy, r)
    return tuple(step * v for v in best[1:])


def _edge_bases():
    """Orthonormal fit bases for every (blur, edge shift): sloping background plus a
    blurred step whose bright side also slopes."""
    bases = {}
    x = OFFSETS / PROFILE_HALF_PX
    for w in BLUR_WIDTHS_PX:
        qs = []
        for s in SHIFTS:
            step = 0.5 * erfc((OFFSETS - s) / (np.sqrt(2) * w))
            q, _ = np.linalg.qr(np.column_stack([np.ones_like(x), x, step, step * x]))
            qs.append(q)
        bases[w] = np.array(qs)            # (shift, offset, 4)
    return bases


EDGE_BASES = _edge_bases()


def rim_radius(rim, angles=ANGLES):
    """Rim radius seen from its center: r0 + a*cos(2t) + b*sin(2t)."""
    return rim["r"] + rim["a"] * np.cos(2 * angles) + rim["b"] * np.sin(2 * angles)


def ray_edges(img, bg, rim):
    """Edge radius along each ray, and which rays show a usable edge."""
    radii = rim_radius(rim)[:, None] + OFFSETS
    cos, sin = np.cos(ANGLES)[:, None], np.sin(ANGLES)[:, None]
    x, y = rim["cx"] + radii * cos, rim["cy"] + radii * sin
    h, w = img.shape
    on_sensor = ((x >= 0) & (x <= w - 1) & (y >= 0) & (y <= h - 1)).all(axis=1)
    prof = ndimage.map_coordinates(img, [y, x], order=1, mode="nearest") - bg

    total = (prof ** 2).sum(axis=1)
    variance = ((prof - prof.mean(axis=1, keepdims=True)) ** 2).sum(axis=1) + 1e-9
    best = None
    for q in EDGE_BASES.values():
        # Residual of each ray for every edge shift, by projection: (shift, ray).
        err = total - (np.matmul(prof, q) ** 2).sum(axis=2)
        cost = np.mean(err.min(axis=0) / variance)
        if best is None or cost < best[0]:
            best = (cost, err)
    err = best[1]
    idx = err.argmin(axis=0)
    rays = np.arange(N_RAYS)
    interior = (idx > 0) & (idx < len(SHIFTS) - 1)
    i = np.clip(idx, 1, len(SHIFTS) - 2)
    a, b, c = err[i - 1, rays], err[i, rays], err[i + 1, rays]
    den = a - 2 * b + c
    frac = np.where(den > 0, 0.5 * (a - c) / np.where(den > 0, den, 1), 0.0)
    shift = SHIFTS[i] + EDGE_STEP_PX * np.clip(frac, -0.5, 0.5)

    # Mean level just inside and just outside the edge.
    rel = OFFSETS - shift[:, None]
    def level(sel):
        return (prof * sel).sum(axis=1) / np.maximum(sel.sum(axis=1), 1)
    inside, outside = level((rel > -14) & (rel < -6)), level((rel > 6) & (rel < 14))
    good = on_sensor & interior & (inside > 0) & (inside - outside > MIN_EDGE_DROP * inside)
    return rim_radius(rim) + shift, good


def fit_rim(edge_r, good, rim, shape):
    """Robust fit of the rim to the ray edges. Returns (new_rim, keep, rms).

    shape = (ea, eb) holds the ellipticity fixed (as a fraction of the radius) and fits
    center and radius only; shape = None fits the ellipticity too. Outlying arcs are
    down-weighted, then dropped.
    """
    x, y = rim["cx"] + edge_r * np.cos(ANGLES), rim["cy"] + edge_r * np.sin(ANGLES)
    cx, cy = rim["cx"], rim["cy"]
    weight = good.astype(float)
    for _ in range(60):
        t = np.arctan2(y - cy, x - cx)
        dist = np.hypot(x - cx, y - cy)
        c2, s2 = np.cos(2 * t), np.sin(2 * t)
        if shape is None:
            basis = np.column_stack([np.ones_like(t), np.cos(t), np.sin(t), c2, s2])
        else:
            basis = np.column_stack([1 + shape[0] * c2 + shape[1] * s2, np.cos(t), np.sin(t)])
        sw = np.sqrt(weight)
        coef, *_ = np.linalg.lstsq(basis * sw[:, None], dist * sw, rcond=None)
        res = dist - basis @ coef
        scale = max(1.4826 * np.median(np.abs(res[good])), 0.3)
        u = np.clip(np.abs(res) / (4 * scale), 0, 1)
        weight = good * (1 - u ** 2) ** 2           # Tukey biweight
        cx, cy = cx + coef[1], cy + coef[2]
        if max(abs(coef[1]), abs(coef[2])) < 1e-3:
            break
    keep = good & (np.abs(res) < 2.5 * scale)
    rms = float(np.sqrt(np.mean(res[keep] ** 2))) if keep.any() else np.inf
    r = coef[0]
    a, b = coef[3:5] if shape is None else (shape[0] * r, shape[1] * r)
    return dict(cx=cx, cy=cy, r=r, a=a, b=b), keep, rms


def refine_rim(img, bg, start, shape):
    """Iterate ray edges + rim fit from a starting (cx, cy, r). Returns None if no rim."""
    ea, eb = shape or DEFAULT_SHAPE
    rim = dict(cx=start[0], cy=start[1], r=start[2], a=ea * start[2], b=eb * start[2])
    for _ in range(8):
        edge_r, good = ray_edges(img, bg, rim)
        if good.mean() < MIN_COVERAGE:
            return None
        new, keep, rms = fit_rim(edge_r, good, rim, shape)
        x, y = rim["cx"] + edge_r * np.cos(ANGLES), rim["cy"] + edge_r * np.sin(ANGLES)
        moved = max(abs(new[k] - rim[k]) for k in ("cx", "cy", "r"))
        if moved > 60:
            return None
        previous, rim = rim, new
        if moved < 0.05:
            break
    if (keep.mean() < MIN_COVERAGE or rms > MAX_RMS_PX
            or np.hypot(rim["a"], rim["b"]) > MAX_ELLIPTICITY * rim["r"]):
        return None

    # Center uncertainty: refit with each 60-degree sector of the rim left out.
    centers = []
    for s in range(6):
        sel = good & (np.arange(N_RAYS) // (N_RAYS // 6) != s)
        part, _, _ = fit_rim(edge_r, sel, previous, shape)
        centers.append((part["cx"], part["cy"]))
    wobble = np.max(np.abs(np.array(centers) - (rim["cx"], rim["cy"])), axis=0)
    return dict(rim, rms=rms, coverage=float(keep.mean()), xs=x, ys=y, keep=keep, wobble=wobble)


def find_pupil(img, na, px_per_k):
    """Fit the outer pupil rim. Returns (pupil, inner_disk or None).

    Raises ValueError if there is no pupil rim near the expected radius.
    """
    r_expected = na * px_per_k
    bg = np.percentile(img, 1)
    start = coarse_search(img, r_expected)
    fit = refine_rim(img, bg, start, DEFAULT_SHAPE)

    inner = None
    guess = (fit["cx"], fit["cy"], fit["r"]) if fit else start
    disk = refine_rim(img, bg, (guess[0], guess[1], guess[2] / na), None)
    if disk is not None and abs(disk["r"] * na / guess[2] - 1) < 0.05:
        inner = disk
        shape = (disk["a"] / disk["r"], disk["b"] / disk["r"])
        fit = refine_rim(img, bg, guess, shape) or fit

    if fit is None or abs(fit["r"] / r_expected - 1) > RADIUS_RANGE + 0.02:
        raise ValueError(
            f"No pupil edge found near radius {r_expected:.0f} px. The image may show only "
            "the k|| = +/-1 disk (glass substrate): use bfp_center_check.py for that. "
            "Otherwise check --na and --px-per-k.")
    return fit, inner


def half_widths(fit):
    """Half-width of the rim along x and along y."""
    return fit["r"] + fit["a"], fit["r"] - fit["a"]


def save_plot(img, fit, inner, na, target, out_path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cx, cy = fit["cx"], fit["cy"]
    t = np.linspace(0, 2 * np.pi, 721)
    lo, hi = np.percentile(img, [1, 99.5])
    fig, ax = plt.subplots(figsize=(7, 7))
    # Square-root scale so the dim outer ring is visible.
    ax.imshow(np.sqrt(np.clip((img - lo) / (hi - lo), 0, 1)), cmap="gray", origin="upper")
    keep = fit["keep"]
    ax.plot(fit["xs"][keep], fit["ys"][keep], ".", color="yellow", ms=3, label="edge used")
    ax.plot(fit["xs"][~keep], fit["ys"][~keep], ".", color="red", ms=3, label="edge ignored")
    r = rim_radius(fit, t)
    ax.plot(cx + r * np.cos(t), cy + r * np.sin(t), color="cyan", lw=1,
            label=f"pupil edge, k = {na:g} (r = {fit['r']:.1f} px)")
    if inner is not None:
        r = rim_radius(inner, t)
        ax.plot(inner["cx"] + r * np.cos(t), inner["cy"] + r * np.sin(t), color="orange",
                lw=1, ls="--", label=f"k = 1 disk, check only (r = {inner['r']:.1f} px)")
    ax.plot(cx, cy, "c+", ms=14, label=f"pupil center ({cx:.1f}, {cy:.1f})")
    ax.plot(*target, "rx", ms=12, label=f"target ({target[0]:.0f}, {target[1]:.0f})")
    ax.set_xlim(-0.5, img.shape[1] - 0.5)
    ax.set_ylim(img.shape[0] - 0.5, -0.5)
    ax.legend(loc="upper right", fontsize=8)
    ax.set_xlabel("x (px)")
    ax.set_ylabel("y (px)")
    fig.tight_layout()
    fig.savefig(out_path, dpi=120)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", nargs="?", help="LightField CSV export of the BFP image "
                    "(prompted for if omitted)")
    ap.add_argument("--target", type=float, nargs=2, default=DEFAULT_TARGET, metavar=("X", "Y"),
                    help="target center pixel (default 512 512)")
    ap.add_argument("--tol", type=float, default=DEFAULT_TOL_PX,
                    help=f"centered if |dx| and |dy| are each within this many px (default {DEFAULT_TOL_PX})")
    ap.add_argument("--na", type=float, default=DEFAULT_NA,
                    help=f"objective NA (default {DEFAULT_NA})")
    ap.add_argument("--px-per-k", type=float, default=DEFAULT_PX_PER_K,
                    help=f"pixels per unit k|| (default {DEFAULT_PX_PER_K:.0f})")
    ap.add_argument("--one-based", action="store_true",
                    help="treat --target and the printed coordinates as 1-based pixels")
    ap.add_argument("--no-plot", action="store_true",
                    help="skip saving the overlay PNG (saved next to the CSV by default)")
    args = ap.parse_args()

    if not args.csv:
        args.csv = pick_csv(os.getcwd())

    img = load_image(args.csv)
    print(f"Loaded {os.path.basename(args.csv)}: {img.shape[1]} x {img.shape[0]} px (x by y)")

    fit, inner = find_pupil(img, args.na, args.px_per_k)
    cx, cy = fit["cx"], fit["cy"]
    shift = 1.0 if args.one_based else 0.0
    tx, ty = args.target[0] - shift, args.target[1] - shift
    dx, dy = tx - cx, ty - cy
    rx, ry = half_widths(fit)
    kx, ky = rx / args.na, ry / args.na

    print(f"Pupil center      : ({cx + shift:.1f}, {cy + shift:.1f}) px   "
          f"+/- ({fit['wobble'][0]:.1f}, {fit['wobble'][1]:.1f}) px")
    print(f"Full {2 * args.na:g} NA width : {2 * rx:.1f} px along x, {2 * ry:.1f} px along y")
    print(f"Fit quality       : rms {fit['rms']:.2f} px, {100 * fit['coverage']:.0f}% of the rim used")
    print(f"Pupil edges       : x = {cx - rx + shift:.1f} / {cx + rx + shift:.1f}     "
          f"y = {cy - ry + shift:.1f} / {cy + ry + shift:.1f}")
    print(f"Implied k|| = +/-1 : x = {cx - kx + shift:.1f} / {cx + kx + shift:.1f}     "
          f"y = {cy - ky + shift:.1f} / {cy + ky + shift:.1f}     "
          f"({ky:.1f} px per unit k|| along y)")
    if inner is not None:
        ix, iy = inner["cx"], inner["cy"]
        _, iry = half_widths(inner)
        print(f"k|| = 1 disk check : center ({ix + shift:.1f}, {iy + shift:.1f}) px, "
              f"y = {iy - iry + shift:.1f} / {iy + iry + shift:.1f}")
        if max(abs(ix - cx), abs(iy - cy)) > INNER_AGREE_PX:
            print("[WARNING] The k|| = 1 disk and the pupil have different centers. "
                  "Check the overlay (pupil clipped, or sample tilted?).")
    print(f"Target            : ({args.target[0]:.1f}, {args.target[1]:.1f}) px")
    print(f"Offset to target  : dx = {dx:+.1f} px, dy = {dy:+.1f} px  "
          f"({np.hypot(dx, dy):.1f} px total)")
    if max(fit["wobble"]) > args.tol:
        print("[WARNING] The center depends on which part of the rim is used. "
              "Treat the offset as approximate.")
    if fit["coverage"] < 0.7:
        print("[WARNING] A large part of the rim was ignored (dim, clipped or off the sensor). "
              "Check the overlay before moving anything.")

    if abs(dx) <= args.tol and abs(dy) <= args.tol:
        print(f"\nCENTERED (|dx| and |dy| both within {args.tol:.1f} px).")
    else:
        print(f"\nNOT centered. Move the pupil {describe_move(dx, dy)}.")

    if not args.no_plot:
        out = os.path.splitext(args.csv)[0] + "_bfp_center_sapphire.png"
        save_plot(img, fit, inner, args.na, (tx, ty), out)
        print(f"Overlay saved: {out}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        sys.exit(f"[ERROR] {exc}")
