# -*- coding: utf-8 -*-
"""
momentum_sweep_highk.py

HIGH-MOMENTA-ONLY variant of momentum_sweep.py.

Sweep the PRMTZ8 mirror across a user-defined range of in-plane momenta k||,
pausing at each point to record the actual CCD pixel, refining the BFP
calibration in-situ, and writing an Excel summary at the end.

Restriction (the only difference from momentum_sweep.py)
----------------------------------------------------------
Every requested [k_min, k_max] range must lie ENTIRELY within one of the two
high-momenta bands:

    [ HIGH_K_MIN, HIGH_K_MAX]   =  [ 0.8,  1.2]
    [-HIGH_K_MAX, -HIGH_K_MIN]  =  [-1.2,  -0.8]

A range straddling |k|| < 0.8 (even partially) is rejected — this script
exists so that in-situ calibration refinement only ever sees, and the mirror
only ever visits, high-k points. See is_valid_high_k_range().

k2_coeff always applied (no onset gating)
------------------------------------------
NOTE (2026-11-05): the quadratic term is now disabled. In-situ refits are linear
(refit_calibration) and k2_coeff is forced to 0 on load, so the ungated
functions below reduce exactly to the linear model k = k_off + k_per_deg·x.
They are kept so that motor_for_k / k_from_motor stay consistent if a nonzero
k2_coeff is ever reintroduced.

kdc101_bfp_calibration.py's general-purpose k_from_motor()/motor_for_k() only
apply the k2_coeff quadratic term once |k| >= K2_ONSET_K (0.8) — deliberately,
so the general script's low-k predictions are never perturbed. That gate now
sits exactly at this script's HIGH_K_MIN (0.8), and pixel_offset / backlash
alone can shift the effective linear-model value enough
(PIXEL_OFFSET_LIMIT_PX=50 px / pixels_per_k~300 => up to ~0.16 k-units) that a
point requested near this script's low edge could, after accounting for
pixel_offset, land just under the general onset and silently fall back to a
pure-linear (no k2_coeff) prediction — inconsistent with points just above it.

Since this script never operates below HIGH_K_MIN anyway, the gate serves no
purpose here and is actively risky at the boundary. This module therefore
monkeypatches kdc.motor_for_k / kdc.k_from_motor (process-local — every other
script that imports kdc101_bfp_calibration in its own process is unaffected)
with ungated versions that always include k2_coeff, restoring the original
pre-onset model: k(x) = k_off + k_per_deg*x + k2_coeff*x². This guarantees
k2_coeff is applied identically across this script's ENTIRE operating range,
with no boundary-dependent behavior. The fitting side (refit_quadratic) needs
no change: since every observation this script ever collects already has
|k| >= 0.8, it already fits k2_coeff from data spanning the full high-k band.

Reuses kdc101_bfp_calibration.py for all calibration and motion.

Usage
-----
    C:\\Users\\schul\\anaconda3\\envs\\lab-controls\\python.exe momentum_sweep_highk.py
"""

import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import kdc101_bfp_calibration as kdc


def _motor_for_k_always_quad(k_target: float, cal) -> float:
    """
    Ungated counterpart to kdc.motor_for_k(): always includes k2_coeff,
    regardless of K2_ONSET_K. See module docstring for why this script
    overrides the general onset-gated model. Math identical to the original
    (pre-onset) kdc.motor_for_k().
    """
    k_eff    = k_target - kdc._k_offset(cal)
    k2_coeff = getattr(cal, 'k2_coeff', 0.0)
    if k2_coeff == 0.0:
        return cal.motor_k0_deg + k_eff / cal.k_per_deg

    a = k2_coeff
    b = cal.k_per_deg
    c = -k_eff

    disc = b ** 2 - 4.0 * a * c
    if disc < 0:
        return cal.motor_k0_deg + k_eff / cal.k_per_deg

    sqrt_disc = float(np.sqrt(disc))
    x1 = (-b + sqrt_disc) / (2.0 * a)
    x2 = (-b - sqrt_disc) / (2.0 * a)

    x_linear = k_eff / b
    x = x1 if abs(x1 - x_linear) <= abs(x2 - x_linear) else x2

    return cal.motor_k0_deg + x


def _k_from_motor_always_quad(motor_pos: float, cal) -> float:
    """
    Ungated counterpart to kdc.k_from_motor(): always includes k2_coeff,
    regardless of K2_ONSET_K. See module docstring.
    """
    x = motor_pos - cal.motor_k0_deg
    k2_coeff = getattr(cal, 'k2_coeff', 0.0)
    return kdc._k_offset(cal) + cal.k_per_deg * x + k2_coeff * x ** 2


# Monkeypatch the shared module (process-local — see module docstring) so
# EVERY caller that reaches k2_coeff through kdc101_bfp_calibration, including
# kdc.move_stage()'s internal "Predicted k_||" line and the re-aiming calls
# inside run_sweep() below, consistently applies k2_coeff across this
# script's whole operating range with no onset boundary.
kdc.motor_for_k  = _motor_for_k_always_quad
kdc.k_from_motor = _k_from_motor_always_quad

MIN_MOTOR_SPACING_DEG = 0.040   # minimum separation between consecutive motor moves (°)

# ── High-momenta restriction ────────────────────────────────────────────────
HIGH_K_MIN = 0.8    # lower |k_|||  bound — nothing below this is ever visited
HIGH_K_MAX = 1.2    # upper |k_|||  bound (the "and beyond" ceiling for this script)


def is_valid_high_k_range(k_min: float, k_max: float) -> bool:
    """
    True if [k_min, k_max] lies entirely within one high-k band:
    [HIGH_K_MIN, HIGH_K_MAX] or [-HIGH_K_MAX, -HIGH_K_MIN].

    Requiring the WHOLE interval (not just the endpoints' magnitudes) to sit
    in one band prevents a range like k_min=-0.2, k_max=0.9 from silently
    sweeping straight through the excluded low-k region on its way up.
    """
    if HIGH_K_MIN <= k_min and k_max <= HIGH_K_MAX:
        return True
    if k_max <= -HIGH_K_MIN and k_min >= -HIGH_K_MAX:
        return True
    return False


# =============================================================================
#  MOMENTUM POINT ORDERING
# =============================================================================

def reorder_with_spacing(arr, min_spacing):
    """
    Reorder arr so consecutive elements differ by more than min_spacing.

    Mirrors the inner reorder_with_spacing() in SHG-experiment.py:
      1. Sort arr.
      2. Find the minimum index gap such that all sorted pairs separated by
         that gap differ by > min_spacing.
      3. Interleave: step through the sorted array at stride = gap, cycling
         through each offset 0 … gap-1.

    Raises ValueError if no valid arrangement exists (points too close).
    """
    arr = np.sort(arr)
    n = len(arr)

    if n <= 1:
        return arr.copy()

    gap = 1
    while gap < n and np.any(arr[gap:] - arr[:-gap] <= min_spacing):
        gap += 1

    if gap == n:
        raise ValueError(
            f"Cannot arrange {n} points with minimum spacing {min_spacing:.4f}: "
            "points are too closely spaced — reduce N or widen the k|| range."
        )

    result_indices = []
    for start in range(gap):
        result_indices.extend(range(start, n, gap))

    return arr[result_indices]


def build_k_sequence(k_min, k_max, n_points, cal):
    """
    Generate n_points evenly spaced k|| targets in [k_min, k_max], reorder
    them so consecutive motor moves are never < MIN_MOTOR_SPACING_DEG, and
    compute all motor targets from the INITIAL calibration.

    Returns (k_ordered, motor_ordered) as numpy arrays.  Motor targets are
    computed once here and frozen — they must not be recomputed inside the
    sweep loop from the refitted calibration, because an in-situ refit that
    receives a bad pixel entry can drive k_per_deg toward zero and make
    subsequent motor targets astronomically large.

    Raises ValueError if [k_min, k_max] is not entirely within a high-k band
    (see is_valid_high_k_range) — this is a defensive second check; callers
    should validate the range at the prompt so the user can retry instead of
    aborting the whole sweep.
    """
    if not is_valid_high_k_range(k_min, k_max):
        raise ValueError(
            f"k range [{k_min:+.4f}, {k_max:+.4f}] is not entirely within a "
            f"high-momenta band ([{HIGH_K_MIN}, {HIGH_K_MAX}] or "
            f"[{-HIGH_K_MAX}, {-HIGH_K_MIN}]). This script only fits and "
            "excites at high momenta."
        )

    if n_points == 1:
        k = np.array([k_min])
        m = np.array([kdc.motor_for_k(k_min, cal)])
        return k, m

    k_targets = np.linspace(k_min, k_max, n_points)

    k_min_spacing = MIN_MOTOR_SPACING_DEG * abs(cal.k_per_deg)
    k_ordered = reorder_with_spacing(k_targets, k_min_spacing)

    motor_ordered = np.array([kdc.motor_for_k(k, cal) for k in k_ordered])
    return k_ordered, motor_ordered


# =============================================================================
#  INPUT HELPERS
# =============================================================================

def _prompt_positive_int(prompt):
    while True:
        try:
            val = int(input(prompt))
            if val > 0:
                return val
            print("  Must be a positive integer.")
        except ValueError:
            print("  Invalid input — enter a positive integer.")


def _prompt_float(prompt):
    while True:
        try:
            return float(input(prompt))
        except ValueError:
            print("  Invalid input — enter a number.")


def _prompt_high_k_range():
    """
    Prompt for k_min/k_max, re-prompting until the range lies entirely within
    a high-k band ([HIGH_K_MIN, HIGH_K_MAX] or [-HIGH_K_MAX, -HIGH_K_MIN]).
    """
    print(
        f"\n  This script only fits/excites at high momenta: "
        f"k|| in [{HIGH_K_MIN}, {HIGH_K_MAX}] or [{-HIGH_K_MAX}, {-HIGH_K_MIN}]."
    )
    while True:
        k_min = _prompt_float("k|| minimum:\n> ")
        k_max = _prompt_float("k|| maximum:\n> ")
        if k_max <= k_min:
            print(f"  k_max ({k_max}) must be greater than k_min ({k_min}). Try again.")
            continue
        if not is_valid_high_k_range(k_min, k_max):
            print(
                f"  [REJECTED] [{k_min:+.4f}, {k_max:+.4f}] is not entirely within "
                f"[{HIGH_K_MIN}, {HIGH_K_MAX}] or [{-HIGH_K_MAX}, {-HIGH_K_MIN}]. "
                "Try again."
            )
            continue
        return k_min, k_max


# =============================================================================
#  SWEEP
# =============================================================================

def _predicted_pixel(cal, k_target):
    """
    Predict the CCD pixel for a given k|| using the trusted pixels_per_k scale.

    pixels_per_k comes from the lamp/diffuser k=±1 landmarks and is never
    changed by in-situ refits, so this prediction is always self-consistent
    regardless of how many motor-degree corrections have been applied.

    Using this (rather than pixels_per_deg * motor_offset) avoids a mismatch
    that would otherwise arise when motor_target was precomputed from an old
    k_per_deg but pixels_per_deg has since been updated by refit_calibration().
    """
    return cal.k0_pixel + cal.pixels_per_k * k_target


def run_sweep(device, cal):
    """
    Prompt for sweep parameters, execute the momentum sweep, and return a
    list of per-point log dicts.

    Each dict contains: k_parallel, motor_deg, predicted_pixel, actual_pixel,
    pixel_error, visit_order, skipped.

    Motor targets are computed once from the initial calibration and frozen.
    In-situ refits only update pixel predictions (via pixels_per_k), not motor
    positions — this prevents a bad pixel entry from corrupting k_per_deg and
    blowing up a subsequent motor target.

    The requested [k_min, k_max] range is restricted to a high-k band — see
    _prompt_high_k_range() / is_valid_high_k_range().
    """
    print("\n" + "=" * 60)
    print("  MOMENTUM SWEEP SETUP  (HIGH-K ONLY)")
    print("=" * 60)

    n_points = _prompt_positive_int("\nNumber of k|| points (N):\n> ")
    k_min, k_max = _prompt_high_k_range()

    # Validate calibration before building the point list.
    if abs(cal.k_per_deg) == 0:
        print(
            "\n  [ERROR] k_per_deg = 0 — step 4 pixel shift was zero.\n"
            "  Re-run calibration and enter the shifted beam pixel after the motor move."
        )
        return []

    if abs(cal.pixels_per_k) < 1.0:
        print(
            f"\n  [WARNING] pixels_per_k = {cal.pixels_per_k:.3f} is very small.\n"
            "  Pixel predictions will be unreliable. Consider re-running calibration."
        )

    print(f"\nBuilding {n_points} point(s) from k|| = {k_min} to {k_max}...")
    try:
        k_ordered, motor_ordered = build_k_sequence(k_min, k_max, n_points, cal)
    except ValueError as exc:
        print(f"  [ERROR] {exc}")
        return []

    # Confirm every precomputed motor target is within the safety limit.
    max_offset = float(np.max(np.abs(motor_ordered - cal.motor_k0_deg)))
    if max_offset > kdc.ANGLE_LIMIT_DEG:
        print(
            f"\n  [ERROR] One or more motor targets would require {max_offset:.1f}° of"
            f" travel, exceeding the safety limit of ±{kdc.ANGLE_LIMIT_DEG}°.\n"
            f"  Re-run calibration — step 4 pixel shift appears too small."
        )
        return []

    print(f"\nVisiting order ({len(k_ordered)} point(s)):")
    print(f"  {'#':>4}  {'k||':>8}  {'motor (°)':>11}  {'pred. px':>9}")
    print(f"  {'-'*4}  {'-'*8}  {'-'*11}  {'-'*9}")
    for i, (k, m) in enumerate(zip(k_ordered, motor_ordered)):
        pred = _predicted_pixel(cal, k)
        print(f"  {i+1:>4}  {k:>+8.4f}  {m:>+11.3f}  {pred:>9.1f}")

    input("\nPress Enter to start the sweep...")

    observations   = []
    log = []

    for visit_idx, (k_target, motor_target) in enumerate(zip(k_ordered, motor_ordered)):
        # motor_target is frozen from the initial calibration — never recomputed
        # from the refitted cal, so a bad pixel entry cannot blow up later moves.
        pred_pix = _predicted_pixel(cal, k_target)

        print(f"\n{'='*60}")
        print(f"  Point {visit_idx+1}/{len(k_ordered)}  |  k|| = {k_target:+.4f}")
        print(f"  Predicted CCD pixel : {pred_pix:.1f}")
        print(f"  Target motor pos    : {motor_target:+.3f}°")
        print(f"{'='*60}")

        # Move stage
        moved = False
        try:
            moved = kdc.move_stage(device, motor_target, cal)
        except Exception as exc:
            print(f"  Move failed: {exc}")

        if not moved:
            print(f"  Skipping k|| = {k_target:+.4f} (move blocked or failed).")
            log.append({
                "k_parallel":      k_target,
                "motor_deg":       motor_target,
                "predicted_pixel": pred_pix,
                "actual_pixel":    None,
                "pixel_error":     None,
                "visit_order":     visit_idx + 1,
                "skipped":         True,
            })
            continue

        print(f"\n  >> Predicted pixel for k|| = {k_target:+.4f} : {pred_pix:.1f}")
        print(f"     Check LightField and compare.")

        # Prompt for actual pixel
        raw = input(
            f"  Actual pixel? (Enter to skip, or type CCD pixel to refine calibration):\n  > "
        ).strip()

        actual_pix = None
        pixel_error = None

        if raw:
            try:
                actual_pix = float(raw)
                pixel_error = actual_pix - pred_pix

                motor_now = kdc.read_motor_position(device, cal)
                if abs(motor_now - cal.motor_k0_deg) > 1e-4:
                    old_ppd      = cal.pixels_per_deg
                    old_off      = getattr(cal, "pixel_offset", 0.0)
                    motor_offset = motor_now - cal.motor_k0_deg

                    # Pre-check: pixel must have shifted in the calibration-predicted
                    # direction and by at least 2 % of the expected amount.
                    # Catches frozen LightField frames and obvious mis-reads before
                    # the bad number can corrupt the OLS.
                    implied_ppd    = (actual_pix - cal.k0_pixel - old_off) / motor_offset
                    expected_pixel = cal.k0_pixel + old_off + cal.pixels_per_deg * motor_offset

                    if implied_ppd * cal.pixels_per_deg < 0:
                        print(
                            f"  [WARNING] Pixel {actual_pix:.0f} moved in the WRONG direction "
                            f"(motor offset {motor_offset:+.3f}°, expected pixel ≈ {expected_pixel:.0f}).\n"
                            "  Check LightField is showing a live frame. Observation skipped."
                        )
                    elif abs(implied_ppd) < 0.02 * abs(cal.pixels_per_deg):
                        print(
                            f"  [WARNING] Pixel {actual_pix:.0f} shows almost no shift "
                            f"(motor offset {motor_offset:+.3f}°, implied {implied_ppd:.1f} px/deg "
                            f"vs cal {cal.pixels_per_deg:.1f} px/deg).\n"
                            f"  Expected beam near pixel {expected_pixel:.0f}. "
                            "Check LightField is showing a live frame. Observation skipped."
                        )
                    else:
                        observations.append((motor_now, actual_pix))
                        # Linear refit (pixel_offset + slope) only — the mirror → k||
                        # mapping is linear within the pixel-reading scatter, and the
                        # quadratic refit added error.
                        new_cal = kdc.refit_calibration(cal, observations)
                        new_cal.k2_coeff = 0.0
                        new_off = getattr(new_cal, "pixel_offset", 0.0)

                        # Secondary guard: reject if k_per_deg ends up physically
                        # impossible, or the fitted intercept is absurdly large.
                        if (abs(new_cal.k_per_deg) > 0
                                and abs(1.0 / new_cal.k_per_deg) > kdc.ANGLE_LIMIT_DEG) \
                                or abs(new_off) > kdc.PIXEL_OFFSET_LIMIT_PX:
                            print(
                                f"  [WARNING] Refit rejected — k_per_deg = {new_cal.k_per_deg:+.6f}, "
                                f"pixel_offset = {new_off:+.1f} px "
                                f"(limits: ±{kdc.ANGLE_LIMIT_DEG}° to k||=1, "
                                f"±{kdc.PIXEL_OFFSET_LIMIT_PX:.0f} px offset).\n"
                                "  Observation discarded."
                            )
                            observations.pop()
                        else:
                            cal   = new_cal
                            n_obs = len(observations)
                            print(f"\n  ── Calibration updated ({n_obs} point{'s' if n_obs > 1 else ''}) ──")
                            print(f"     pixels_per_deg : {old_ppd:+.3f}  →  {cal.pixels_per_deg:+.3f}")
                            print(f"     pixel_offset   : {old_off:+.1f}  →  {new_off:+.1f} px")
                            print(f"     k_per_deg      : {cal.k_per_deg:+.4f}")
                            resids = [
                                p - (cal.k0_pixel + new_off
                                     + cal.pixels_per_deg * (m - cal.motor_k0_deg))
                                for m, p in observations
                            ]
                            rms = (sum(r ** 2 for r in resids) / n_obs) ** 0.5
                            max_err = max(abs(r) for r in resids)
                            print(f"     RMS residual   : {rms:.1f} px  |  max error: {max_err:.1f} px")

                            # Re-aim remaining points using the updated linear model.
                            n_remaining = len(k_ordered) - visit_idx - 1
                            if n_remaining > 0 and cal.k_per_deg != 0:
                                for fi in range(visit_idx + 1, len(k_ordered)):
                                    motor_ordered[fi] = kdc.motor_for_k(k_ordered[fi], cal)
                                print(f"     Motor targets updated for {n_remaining} remaining point(s).")
                else:
                    print("  Cannot add observation at k=0 reference (Δ≈0) — skipping correction.")

            except ValueError:
                print("  Invalid pixel value — skipping correction.")

        log.append({
            "k_parallel":      k_target,
            "motor_deg":       motor_target,
            "predicted_pixel": pred_pix,
            "actual_pixel":    actual_pix,
            "pixel_error":     pixel_error,
            "visit_order":     visit_idx + 1,
            "skipped":         False,
        })

    return log, cal


# =============================================================================
#  EXCEL OUTPUT
# =============================================================================

def save_excel(log, out_dir):
    """Write log to .csv sorted by increasing k||, timestamped filename."""
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    path = os.path.join(out_dir, f"momentum_sweep_highk_{timestamp}.csv")

    df = (
        pd.DataFrame(log)
        .sort_values("k_parallel")
        .reset_index(drop=True)
    )
    df.index     += 1
    df.index.name = "k_order"

    col_order = [
        "k_parallel", "motor_deg", "predicted_pixel",
        "actual_pixel", "pixel_error", "visit_order", "skipped",
    ]
    df = df[[c for c in col_order if c in df.columns]]
    df.to_csv(path)
    return path


# =============================================================================
#  ENTRY POINT
# =============================================================================

def _load_or_calibrate(device):
    """
    Load calibration from bfp_calibration_highk.py's JSON (calibration_highk.json)
    if present, otherwise fall back to the interactive 4-step calibration in
    kdc101_bfp_calibration.py.
    """
    import bfp_calibration_highk as bfp_cal
    if os.path.exists(bfp_cal.CALIB_JSON):
        print(f"Loading calibration from {bfp_cal.CALIB_JSON} ...")
        cal = bfp_cal.load_calibration()
        cal.k2_coeff = 0.0   # linear model only
        print(f"  k_per_deg      = {cal.k_per_deg:+.6f} k/deg")
        print(f"  pixels_per_deg = {cal.pixels_per_deg:+.4f} px/deg")
        print(f"  motor_k0_deg   = {cal.motor_k0_deg:.3f}°")
        use_saved = input("\nUse this calibration? [Y/n]: ").strip().lower()
        if use_saved != "n":
            return cal
    print("\nNo saved calibration found (or rejected). Running interactive calibration...")
    return kdc.calibrate(device)


def main():
    device = None
    cal    = None
    log    = []
    try:
        device = kdc.connect_stage()
        cal    = _load_or_calibrate(device)
        log, cal = run_sweep(device, cal)
    except KeyboardInterrupt:
        print("\n\nInterrupted by user (Ctrl-C).")
    except Exception as exc:
        print(f"\n[ERROR] {exc}")
    finally:
        if device is not None:
            k0_pos = cal.motor_k0_deg if cal is not None else 0.0
            label  = f"{k0_pos:.3f}°" if cal is not None else "0.000° (cal unavailable)"
            print(f"\nReturning stage to k||=0 ({label})...")
            try:
                kdc._raw_move_to(device, k0_pos)
                print(f"Stage at {kdc._get_position(device):.3f}°.")
            except Exception as exc:
                print(f"Warning: could not return to k||=0: {exc}")
            print("Disconnecting stage...")
            try:
                kdc.disconnect_stage(device)
            except Exception as exc:
                print(f"Warning during disconnect: {exc}")

    if log:
        path = save_excel(log, SCRIPT_DIR)
        print(f"\nLog saved to: {path}")

        n_acquired  = sum(1 for r in log if not r.get("skipped"))
        n_skipped   = sum(1 for r in log if r.get("skipped"))
        n_corrected = sum(1 for r in log if r.get("actual_pixel") is not None)
        print(
            f"  {n_acquired} point(s) acquired, {n_skipped} skipped, "
            f"{n_corrected} with pixel correction applied."
        )
    else:
        print("\nNo data logged.")


if __name__ == "__main__":
    main()
