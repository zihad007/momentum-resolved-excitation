# -*- coding: utf-8 -*-
"""
momentum_resolved_excitation_highk.py

HIGH-MOMENTA-ONLY variant of momentum_resolved_excitation.py.

Every k|| range accepted anywhere in this script (Option A's pixel-verification
sweep and Option B's excitation sweep) must lie entirely within one of the two
high-momenta bands:

    [ HIGH_K_MIN, HIGH_K_MAX]   =  [ 0.8,  1.2]
    [-HIGH_K_MAX, -HIGH_K_MIN]  =  [-1.2,  -0.8]

so the mirror only ever visits, and in-situ calibration refinement only ever
sees, high-k points — low-k operation is out of scope for this script. See
momentum_sweep_highk.is_valid_high_k_range().

Menu-driven script for momentum-resolved excitation experiments.

Menu
----
  A — Mirror calibration  : calibrate pixel <-> k|| <-> motor-degree mapping
  B — Momentum sweep      : full automated k|| sweep with LightField acquisition
  Q — Quit

Usage
-----
    C:\\Users\\schul\\anaconda3\\envs\\lab-controls\\python.exe momentum_resolved_excitation_highk.py
"""

# LightField .NET assemblies must be loaded before any other local imports
import clr
import glob
import os
import sys

LIGHTFIELD_DIR  = r"C:\Program Files\Princeton Instruments\LightField"
ADDIN_VIEWS_DIR = os.path.join(LIGHTFIELD_DIR, "AddInViews")
SCRIPT_DIR      = os.path.dirname(os.path.abspath(__file__))

if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
sys.path.append(LIGHTFIELD_DIR)
sys.path.append(ADDIN_VIEWS_DIR)

clr.AddReference("PrincetonInstruments.LightField.AutomationV4")
clr.AddReference("PrincetonInstruments.LightFieldAddInSupportServices")
clr.AddReference("PrincetonInstruments.LightFieldViewV4")

from System.Collections.Generic import List
from System import String
from PrincetonInstruments.LightField.Automation import Automation
from PrincetonInstruments.LightField.AddIns import (
    CameraSettings,
    ExperimentSettings,
    SensorTemperatureStatus,
)

import csv
import serial
import time
from datetime import datetime
import numpy as np

import pm100d
import k10cr2
import sc30
import mff101
import kdc101_bfp_calibration as kdc
import bfp_calibration_highk as bfp
from momentum_sweep_highk import (
    build_k_sequence, is_valid_high_k_range, HIGH_K_MIN, HIGH_K_MAX,
)
from power_convergence import converge_power, TOLERANCE_MW


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

PORT            = "COM6"      # Coherent laser serial port (same as sweep-ple.py)
BAUD            = 19200
TARGET_TEMP_C   = -70.0
TEMP_TOLERANCE  = 2.0         # degrees C

HWP_DEFAULT_DEG = 66.0
GLP_DEFAULT_DEG = 75.0
POL_P_DEG       = 133.0       # P-pol
POL_S_DEG       = 43.0        # S-pol

WL_TOLERANCE_NM  = 0.5
WL_POLL_INTERVAL = 1.0
WL_MAX_WAIT_S    = 20


# ---------------------------------------------------------------------------
# Laser helpers  (identical to sweep-ple.py)
# ---------------------------------------------------------------------------

def get_wavelength(ser):
    ser.write(b"?VW\r")
    response = ser.readline().decode("ascii", errors="replace").strip()
    try:
        return float(response.split()[-1])
    except (ValueError, IndexError):
        print(f"  Unexpected wavelength response: {response!r}")
        return None


def set_wavelength(ser, wavelength_nm):
    ser.write(f"VW= {int(wavelength_nm)}\r".encode("ascii"))
    return ser.readline().decode("ascii", errors="replace").strip()


def set_shutter(ser, open_shutter):
    ser.write(b"S=1\r" if open_shutter else b"S=0\r")
    return ser.readline().decode("ascii", errors="replace").strip()


def set_alignment(ser, enable):
    ser.write(b"ALIGN=1\r" if enable else b"ALIGN=0\r")
    return ser.readline().decode("ascii", errors="replace").strip()


# ---------------------------------------------------------------------------
# Alignment check  (mirrors do_alignment_check() in sweep-ple.py)
# ---------------------------------------------------------------------------

def do_alignment_check(ser, sc30_ser):
    print(f"\n{'*'*65}")
    print("  ALIGNMENT CHECK")
    print(f"{'*'*65}")

    print("  Turning on alignment mode...")
    ack = set_alignment(ser, True)
    print(f"  Laser response: {ack!r}")

    print("  Waiting 5 seconds...")
    time.sleep(5)

    print("  Closing SC30 beam shutter...")
    sc30.close_shutter(sc30_ser)

    print("  Opening laser shutter...")
    ack = set_shutter(ser, True)
    print(f"  Laser response: {ack!r}")

    print("\n  Put on ND filter on the laser path before checking focus. "
          "Take out ND filter before clicking enter")
    input("  Press Enter to continue...")

    print("  Closing laser shutter...")
    ack = set_shutter(ser, False)
    print(f"  Laser response: {ack!r}")

    print("  Turning off alignment mode...")
    ack = set_alignment(ser, False)
    print(f"  Laser response: {ack!r}")

    print("  Waiting 5 s before resuming...")
    time.sleep(5)

    print("  Opening laser shutter...")
    set_shutter(ser, True)

    print("  Resuming sweep...\n")


# ---------------------------------------------------------------------------
# LightField acquisition helper  (k||-based naming)
# ---------------------------------------------------------------------------

def lf_acquire_k(experiment, k_val, k_idx, n_total, wl_nm, folder_path):
    """Acquire one LightField frame. File name sorts by k|| via zero-padded index."""
    n_digits  = len(str(n_total))
    base_name = f"k{k_idx:0{n_digits}d}_{k_val:+.4f}_{int(wl_nm)}nm"
    experiment.SetValue(ExperimentSettings.FileNameGenerationBaseFileName, base_name)
    experiment.Acquire()
    while experiment.IsRunning:
        time.sleep(0.2)
    result_path = experiment.GetValue(ExperimentSettings.AcquisitionOutputFilesResult)
    return result_path or folder_path


# ---------------------------------------------------------------------------
# Log helper
# ---------------------------------------------------------------------------

def save_log(log, out_dir):
    """Write sweep log sorted by k|| to a timestamped CSV."""
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    path      = os.path.join(out_dir, f"momentum_excitation_{timestamp}.csv")
    fields    = [
        "k_parallel", "k_parallel_predicted", "motor_deg", "wavelength_nm", "power_mw",
        "glp_deg", "hwp_deg", "input_pol_label", "output_pol_label", "integration_s",
        "file_index", "lf_file", "skipped",
    ]
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(sorted(log, key=lambda r: r["k_parallel"]))
    print(f"\nLog saved: {path}")
    return path


# ---------------------------------------------------------------------------
# Menu option A — Mirror calibration
# ---------------------------------------------------------------------------

def _verification_row(cal, k_target, pred_pix, actual_pix, motor_deg=None,
                      actual_x_pix=None):
    """
    Build one row for the mirror-calibration CSV.

    motor_deg is the motor position read back after the move (None if the move
    failed).  It is logged together with motor_k0_deg so (motor, pixel) pairs
    can be used to score calibrations and re-fitted offline.

    predicted_k_parallel is the k|| inferred from the observed pixel through the
    trusted lamp mapping ((actual_pixel - k0_pixel) / pixels_per_k) — i.e. the
    k|| the beam actually landed at, to compare against the requested target.
    Both k0_pixel and pixels_per_k are never altered by in-situ refits, so this
    is self-consistent regardless of how the sweep refined the calibration.
    """
    pred_k = None
    if actual_pix is not None and cal.pixels_per_k != 0:
        pred_k = (actual_pix - cal.k0_pixel) / cal.pixels_per_k
    return {
        "target_k_parallel":    k_target,
        "predicted_k_parallel": pred_k,
        "predicted_pixel":      pred_pix,
        "actual_pixel":         actual_pix,
        "motor_deg":            motor_deg,
        "motor_k0_deg":         cal.motor_k0_deg,
        "actual_x_pixel":       actual_x_pix,
    }


def _save_verification_csv(log):
    """
    Write the pixel-verification sweep results to a timestamped CSV in SCRIPT_DIR,
    sorted by ascending target k||.  Returns the path, or None if log is empty.
    """
    if not log:
        return None

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    path = os.path.join(SCRIPT_DIR, f"mirror_calibration_{timestamp}.csv")

    rows = sorted(log, key=lambda r: r["target_k_parallel"])
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            ["target_k_parallel", "predicted_k_parallel", "predicted_pixel", "actual_pixel",
             "motor_deg", "motor_k0_deg", "motor_offset_deg", "actual_x_pixel"]
        )
        for r in rows:
            pk = r["predicted_k_parallel"]
            ap = r["actual_pixel"]
            md = r.get("motor_deg")
            m0 = r.get("motor_k0_deg")
            writer.writerow([
                f"{r['target_k_parallel']:+.4f}",
                "" if pk is None else f"{pk:+.4f}",
                f"{r['predicted_pixel']:.1f}",
                "" if ap is None else f"{ap:.1f}",
                "" if md is None else f"{md:+.5f}",
                "" if m0 is None else f"{m0:+.5f}",
                "" if md is None or m0 is None else f"{md - m0:+.5f}",
                "" if r.get("actual_x_pixel") is None else f"{r['actual_x_pixel']:.1f}",
            ])
    return path


PIXEL_ERROR_OK_THRESHOLD_PX = 6.0


def _average_abs_pixel_error(log):
    """
    Mean |actual_pixel - predicted_pixel| over the verification-sweep log rows
    that recorded an actual pixel. Returns None if no row has one (e.g. every
    point was skipped or the user never entered a pixel value).
    """
    errors = [
        abs(r["actual_pixel"] - r["predicted_pixel"])
        for r in log
        if r.get("actual_pixel") is not None
    ]
    if not errors:
        return None
    return sum(errors) / len(errors)


BEST_CALIB_JSON = os.path.join(SCRIPT_DIR, "calibration_highk_best.json")


def _print_x_walkoff(log, cal):
    """
    Fit x-pixel vs k|| (from the trusted lamp mapping of the y-pixel) over the
    rows where both were entered, and print the walk-off across the slit and
    the scan-line rotation angle.  Silent if fewer than 2 such rows.
    """
    pts = [((r["actual_pixel"] - cal.k0_pixel) / cal.pixels_per_k, r["actual_x_pixel"])
           for r in log
           if r.get("actual_x_pixel") is not None and r.get("actual_pixel") is not None]
    if len(pts) < 2 or cal.pixels_per_k == 0:
        return
    k = np.array([p[0] for p in pts]); x = np.array([p[1] for p in pts])
    if np.ptp(k) == 0:
        return
    slope, x0 = np.polyfit(k, x, 1)
    angle = np.degrees(np.arctan2(slope, abs(cal.pixels_per_k)))
    k_hi = float(k[np.argmax(np.abs(k))])
    print("\nX walk-off across the slit (linear fit of x-pixel vs k||):")
    print(f"  x at k|| = 0        : {x0:.1f} px")
    print(f"  x at k|| = {k_hi:+.2f}   : {x0 + slope * k_hi:.1f} px  "
          f"(walk {slope * k_hi:+.1f} px)")
    print(f"  slope               : {slope:+.2f} px per unit k||")
    print(f"  scan-line rotation  : {angle:+.2f} deg relative to the slit-normal axis")


def _cal_pixel_error_on_log(cal, log):
    """
    (mean |error|, max |error|) in px of `cal`'s forward model
    pixel = k0_pixel + pixels_per_k * k_from_motor(motor) against every logged
    row that has both a motor read-back and an actual pixel.  None if no row has.
    """
    errors = [
        abs(r["actual_pixel"]
            - (cal.k0_pixel + cal.pixels_per_k * kdc.k_from_motor(r["motor_deg"], cal)))
        for r in log
        if r.get("actual_pixel") is not None and r.get("motor_deg") is not None
    ]
    if not errors:
        return None
    return sum(errors) / len(errors), max(errors)


def _list_calibration_files():
    """
    Sorted list of calibration_highk*.json files in SCRIPT_DIR, for the user
    to pick a starting calibration from in Options A and B.
    """
    return sorted(glob.glob(os.path.join(SCRIPT_DIR, "calibration_highk*.json")))


def _load_calibration_checked(path):
    """
    Load a calibration from `path` and run the corrupt-calibration sanity
    check (k_per_deg implying more than ANGLE_LIMIT_DEG of travel to reach
    k||=1). Returns the CalibrationData, or None if the user declines to use
    a calibration that failed the check.
    """
    cal = bfp.load_calibration(path)
    print(f"Loaded calibration from {path}")

    # The quadratic term is disabled: a real 0–1.1 sweep (2026-11-05) showed
    # the mirror→k mapping is linear within the ~2 px reading scatter, and a
    # nonzero k2_coeff only ever increased the error.  Linear
    # (pixel_offset + slope) is used everywhere.
    old_k2 = getattr(cal, "k2_coeff", 0.0)
    if old_k2 != 0.0:
        print(
            f"  [NOTE] k2_coeff = {old_k2:+.6f} in this file is ignored (set to 0 — "
            "linear model only).\n"
            "         pixel_offset and k_per_deg were fitted together with it, so run an\n"
            "         Option A verification sweep to refit them linearly."
        )
    cal.k2_coeff = 0.0

    if abs(cal.k_per_deg) > 0:
        deg_per_k = abs(1.0 / cal.k_per_deg)
        if deg_per_k > kdc.ANGLE_LIMIT_DEG:
            print(
                f"\n  [WARNING] This calibration is likely corrupt.\n"
                f"  k_per_deg = {cal.k_per_deg:+.6f} implies {deg_per_k:.1f}°"
                f" of motor travel to reach k||=1 (limit ±{kdc.ANGLE_LIMIT_DEG}°)."
            )
            confirm = input("  Use it anyway? [y/N]: ").strip().lower()
            if confirm != "y":
                print("  Rejected.")
                return None

    return cal


def _prompt_calibration_source(default_path=None):
    """
    List every calibration_highk*.json file found in SCRIPT_DIR (see
    _list_calibration_files) and let the user pick one to load.

    If `default_path` is given and present among the listed files, pressing
    Enter with no input loads it directly instead of re-prompting.

    Returns the loaded CalibrationData, or None if no calibration files exist
    (or the chosen one failed the corrupt-calibration sanity check and the
    user declined to use it anyway) — callers fall back to their normal
    "no calibration" handling (a fresh 4-step calibration).
    """
    files = _list_calibration_files()
    if not files:
        return None

    default_active = default_path is not None and default_path in files

    print("\n" + "─" * 60)
    print("  CALIBRATION SOURCE")
    print("─" * 60)
    for i, path in enumerate(files, start=1):
        tag = "  (default — press Enter)" if default_active and path == default_path else ""
        print(f"  [{i}] {os.path.basename(path)}{tag}")

    if len(files) == 1:
        print("  Only one calibration file found — using it.")
        return _load_calibration_checked(files[0])

    prompt = f"Select 1-{len(files)}" + (" [Enter = default]: " if default_active else ": ")
    while True:
        raw = input(prompt).strip()
        if raw == "" and default_active:
            return _load_calibration_checked(default_path)
        try:
            idx = int(raw)
        except ValueError:
            idx = None
        if idx is not None and 1 <= idx <= len(files):
            return _load_calibration_checked(files[idx - 1])
        print(f"  Enter a number between 1 and {len(files)}.")


def _pixel_verification_sweep(device, cal):
    """
    Move through N k|| points, compare predicted vs actual CCD pixel,
    and refit the calibration in-situ.  Mirrors run_sweep() in momentum_sweep.py
    but without LightField acquisition.

    Returns
    -------
    (cal, log) : the (possibly refined) CalibrationData and a list of per-point
        dicts with keys target_k_parallel, predicted_k_parallel,
        predicted_pixel, actual_pixel — used to write the calibration CSV.
    """
    print("\n" + "─" * 60)
    print("  PIXEL VERIFICATION SWEEP")
    print("─" * 60)

    while True:
        try:
            n_points = int(input("\nNumber of k|| points (N):\n> ").strip())
            if n_points > 0:
                break
            print("  Must be a positive integer.")
        except ValueError:
            print("  Invalid input.")

    print(
        f"\n  This script only fits/excites at high momenta: "
        f"k|| in [{HIGH_K_MIN}, {HIGH_K_MAX}] or [{-HIGH_K_MAX}, {-HIGH_K_MIN}]."
    )
    while True:
        try:
            k_min = float(input("k|| minimum:\n> ").strip())
            k_max = float(input("k|| maximum:\n> ").strip())
            if k_max <= k_min:
                print(f"  k_max ({k_max}) must be greater than k_min ({k_min}).")
                continue
            if not is_valid_high_k_range(k_min, k_max):
                print(
                    f"  [REJECTED] [{k_min:+.4f}, {k_max:+.4f}] is not entirely within "
                    f"[{HIGH_K_MIN}, {HIGH_K_MAX}] or [{-HIGH_K_MAX}, {-HIGH_K_MIN}]. "
                    "Try again."
                )
                continue
            break
        except ValueError:
            print("  Invalid input.")

    if abs(cal.k_per_deg) == 0:
        print("  [ERROR] k_per_deg = 0 — cannot build point list. Re-run calibration.")
        return cal, []

    # Sanity-check k_per_deg before building the point list.
    # A refit gone wrong (bad pixel entry) can shrink k_per_deg to near-zero,
    # which would require thousands of degrees of motor travel.
    deg_per_k = abs(1.0 / cal.k_per_deg)
    if deg_per_k > kdc.ANGLE_LIMIT_DEG:
        print(
            f"\n  [ERROR] Calibration is corrupt — k_per_deg = {cal.k_per_deg:+.6f}\n"
            f"  Reaching k||=1 would require {deg_per_k:.1f}° of motor travel "
            f"(safety limit ±{kdc.ANGLE_LIMIT_DEG}°).\n"
            "  The calibration.json was likely overwritten by a bad in-situ refit.\n"
            "  Fix: run Option A → decline to import → perform fresh full calibration."
        )
        return cal, []

    try:
        k_ordered, motor_ordered = build_k_sequence(k_min, k_max, n_points, cal)
    except ValueError as exc:
        print(f"  [ERROR] {exc}")
        return cal, []

    max_offset = float(np.max(np.abs(motor_ordered - cal.motor_k0_deg)))
    if max_offset > kdc.ANGLE_LIMIT_DEG:
        print(
            f"  [ERROR] Motor targets require {max_offset:.1f}° of travel, "
            f"exceeding the safety limit of ±{kdc.ANGLE_LIMIT_DEG}°.\n"
            f"  k_per_deg = {cal.k_per_deg:+.6f}  (deg/k unit: {deg_per_k:.2f}°)\n"
            "  Narrow the k|| range, or re-run full calibration if this looks wrong."
        )
        return cal, []

    print(f"\nVisiting order ({len(k_ordered)} point(s)):")
    print(f"  {'#':>4}  {'k||':>8}  {'motor (°)':>11}  {'pred. px':>9}")
    print(f"  {'-'*4}  {'-'*8}  {'-'*11}  {'-'*9}")
    for i, (k, m) in enumerate(zip(k_ordered, motor_ordered)):
        pred = cal.k0_pixel + cal.pixels_per_k * k
        print(f"  {i+1:>4}  {k:>+8.4f}  {m:>+11.3f}  {pred:>9.1f}")

    input("\nPress Enter to start the sweep...")

    observations = []
    log = []

    for visit_idx, (k_target, motor_target) in enumerate(zip(k_ordered, motor_ordered)):
        pred_pix   = cal.k0_pixel + cal.pixels_per_k * k_target
        actual_pix = None

        print(f"\n{'='*60}")
        print(f"  Point {visit_idx+1}/{len(k_ordered)}  |  k|| = {k_target:+.4f}")
        print(f"  Predicted CCD pixel : {pred_pix:.1f}")
        print(f"  Target motor pos    : {motor_target:+.3f}°")
        print(f"{'='*60}")

        moved = False
        try:
            moved = kdc.move_stage(device, motor_target, cal)
        except Exception as exc:
            print(f"  Move failed: {exc}")

        if not moved:
            print(f"  Skipping k|| = {k_target:+.4f} (move blocked or failed).")
            log.append(_verification_row(cal, k_target, pred_pix, None))
            continue

        motor_now = kdc.read_motor_position(device, cal)

        # Optional x (slit-direction) pixel — logged only, never fitted.
        # Used to measure the diagonal walk-off of the beam across the slit.
        actual_x_pix = None
        raw_x = input("  Actual x-pixel? (Enter to skip):\n  > ").strip()
        if raw_x:
            try:
                actual_x_pix = float(raw_x)
            except ValueError:
                print("  Invalid x-pixel — not logged.")

        raw = input(
            "  Actual pixel? (Enter to skip, or type CCD pixel to refine calibration):\n  > "
        ).strip()

        if raw:
            try:
                actual_pix  = float(raw)
                pixel_error = actual_pix - pred_pix

                if abs(motor_now - cal.motor_k0_deg) > 1e-4:
                    old_ppd      = cal.pixels_per_deg
                    old_kpd      = cal.k_per_deg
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
                        # Linear refit (pixel_offset + slope) only — see the
                        # k2_coeff note in _load_calibration_checked().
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
                            print(f"     k_per_deg      : {old_kpd:+.4f}  →  {cal.k_per_deg:+.4f}")
                            print(f"     pixel error    : {pixel_error:+.1f} px")
                            resids = [
                                p - (cal.k0_pixel + new_off
                                     + cal.pixels_per_deg * (m - cal.motor_k0_deg))
                                for m, p in observations
                            ]
                            rms     = (sum(r**2 for r in resids) / n_obs) ** 0.5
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
                print("  Invalid pixel value — skipping.")
                actual_pix = None

        log.append(_verification_row(cal, k_target, pred_pix, actual_pix, motor_now,
                                     actual_x_pix))

    return cal, log


def option_a_calibrate():
    """Load or run BFP calibration, optionally refine via pixel sweep, save to JSON."""
    print("\n" + "=" * 60)
    print("  OPTION A — MIRROR CALIBRATION")
    print("=" * 60)

    # ── Step 1: obtain a starting calibration ─────────────────────────────
    device = None

    fresh = input(
        "\nRun a fresh calibration from scratch, ignoring any saved calibration "
        "files (calibration_highk_best.json / calibration_highk.json)? [y/N]: "
    ).strip().lower() == "y"

    cal = None if fresh else _prompt_calibration_source()

    try:
        if cal is None:
            # Fresh interactive calibration — needs the stage
            device = kdc.connect_stage()
            cal    = bfp.run_calibration(device)
            if cal is None:
                print("\nCalibration failed or was aborted.")
                return None
            bfp.save_calibration(cal)
            print(f"\nCalibration saved to {bfp.CALIB_JSON}")

        # ── Step 2: optional pixel verification sweep ──────────────────────
        do_sweep = input(
            "\nRun pixel verification sweep to refine calibration? [Y/n]: "
        ).strip().lower()

        if do_sweep != "n":
            if device is None:
                device = kdc.connect_stage()
            cal_before_sweep = cal
            cal, sweep_log = _pixel_verification_sweep(device, cal)

            # Score BOTH calibrations against the logged (motor, pixel) pairs.
            # The sweep's own predicted-vs-actual error is not a fair test of
            # the starting calibration: in-sweep refits re-aim later points,
            # which hides how far off the starting calibration really is.
            err_before = _cal_pixel_error_on_log(cal_before_sweep, sweep_log)
            err_after  = _cal_pixel_error_on_log(cal, sweep_log)

            if err_before is None or err_after is None:
                print("\nNo pixel readings logged — calibration left unchanged.")
                cal = cal_before_sweep
            else:
                print("\nPixel error over the sweep  (mean |actual - model| / max):")
                print(f"  starting calibration : {err_before[0]:5.2f} px / {err_before[1]:5.1f} px")
                print(f"  refined calibration  : {err_after[0]:5.2f} px / {err_after[1]:5.1f} px")
                if err_after[0] < err_before[0]:
                    bfp.save_calibration(cal)
                    print(f"\nRefined calibration saved to {bfp.CALIB_JSON}")
                else:
                    print("Starting calibration is as good or better — kept, nothing saved.")
                    cal = cal_before_sweep
                if min(err_before[0], err_after[0]) < PIXEL_ERROR_OK_THRESHOLD_PX:
                    print("Calibration is damn near perfect")

            _print_x_walkoff(sweep_log, cal)

            csv_path = _save_verification_csv(sweep_log)
            if csv_path:
                print(f"Calibration table saved to: {csv_path}")

        print("\nClose LightField if it is open before running Option B.")
        input("Press Enter to return to the menu...")
        return cal

    except Exception as exc:
        print(f"\n[ERROR] {exc}")
        return None

    finally:
        if device is not None:
            if cal is not None:
                try:
                    kdc._raw_move_to(device, cal.motor_k0_deg)
                except Exception:
                    pass
            kdc.disconnect_stage(device)


# ---------------------------------------------------------------------------
# Menu option B — Momentum-resolved excitation sweep
# ---------------------------------------------------------------------------

def option_b_sweep(cal):
    """Full momentum-resolved excitation sweep."""
    print("\n" + "=" * 60)
    print("  OPTION B — MOMENTUM-RESOLVED EXCITATION SWEEP")
    print("=" * 60)

    chosen_cal = _prompt_calibration_source(default_path=BEST_CALIB_JSON)
    if chosen_cal is not None:
        cal = chosen_cal
    elif cal is None:
        print(
            "\nNo calibration found (calibration_highk_best.json or "
            "calibration_highk.json). Run Option A first."
        )
        return
    print(f"Using calibration: k_per_deg = {cal.k_per_deg:+.6f}")

    print("\nHoming mirror stage (PRMTZ8) to 0.000° for beam-centering check...")
    try:
        home_device = kdc.connect_stage()
    except Exception as exc:
        print(f"\n[ERROR] Could not home mirror stage: {exc}")
        return
    kdc.disconnect_stage(home_device)

    while True:
        ans = input("Is the beam spot centered in k-space? [y/n]: ").strip().lower()
        if ans in ("y", "yes"):
            break
        if ans in ("n", "no"):
            print("  Adjust the beam alignment, then check again.")
            continue
        print("  Please answer y or n.")

    print("""
  Before proceeding, confirm the following:

    1. Make sure LightField is closed
    2. Put a Short-pass ND filter in the collection path
    3. Move ND filter wheel away from the excitation path
    4. Make sure the slit is engaged.
    5. Make sure the 900 short-pass dichroic beam-splitter is in position
""")
    input("Press Enter to confirm and continue...")

    # All resource handles initialised to None so the finally block can clean
    # up whatever subset was successfully opened.
    sc30_ser  = None
    flipper   = None
    rm        = None
    instr     = None
    auto      = None
    glp_stage = None
    hwp_stage = None
    pol_stage = None
    device    = None
    log       = []
    folder_path = SCRIPT_DIR   # fallback until the real folder is created

    try:
        # ── 1. Beam shutter ────────────────────────────────────────────────
        sc30_ser = sc30.open_controller()
        sc30.close_shutter(sc30_ser)
        print("SC30 connected and closed.\n")

        # ── 2. Power meter ─────────────────────────────────────────────────
        rm, instr = pm100d.open_meter()
        test_p = pm100d.get_power(instr)
        if test_p is None:
            raise RuntimeError("PM100D test reading returned None — check USB connection.")
        print(f"PM100D OK — test reading: {test_p * 1e3:.4f} mW\n")

        # ── 2b. MFF101 flipper (power meter mount) ─────────────────────────
        flipper = mff101.open_flipper()
        mff101.move_to_position(flipper, 1)
        print("MFF101 connected — Position 1 (horizontal).\n")

        # ── 2c. Laser shutter ──────────────────────────────────────────────
        with serial.Serial(PORT, BAUD, timeout=2) as pre_ser:
            ack = set_shutter(pre_ser, False)
        print(f"Laser shutter closed.  Response: {ack!r}\n")

        # ── 3. LightField ──────────────────────────────────────────────────
        print("Starting LightField in background...")
        auto       = Automation(False, List[String]())
        app        = auto.LightFieldApplication
        experiment = app.Experiment
        print("LightField ready.\n")

        temp   = experiment.GetValue(CameraSettings.SensorTemperatureReading)
        status = experiment.GetValue(CameraSettings.SensorTemperatureStatus)
        print(f"Sensor temperature: {temp:.1f} °C  |  Status: {status}")

        if not (status == SensorTemperatureStatus.Locked
                and abs(temp - TARGET_TEMP_C) <= TEMP_TOLERANCE):
            raise RuntimeError(
                f"Sensor not locked at {TARGET_TEMP_C} °C "
                f"(current: {temp:.1f} °C, status: {status}). "
                "Wait for the sensor to stabilize before running Option B."
            )
        print("Sensor OK.\n")

        # Output folder — user-named, with date/timestamp appended, created before Load()
        folder_label = input("\nOutput folder name: ").strip() or "Zihad-momentum-resolved-excitation"
        timestamp    = datetime.now().strftime("%Y%m%d_%H%M%S")
        folder_name  = f"{folder_label}_{timestamp}"
        folder_path  = os.path.join(SCRIPT_DIR, folder_name)
        os.makedirs(folder_path, exist_ok=True)
        print(f"Output folder: {folder_path}\n")

        # Excitation (input) polarization label
        while True:
            input_pol_choice = input(
                "Excitation input polarization — [p] P-pol  [s] S-pol: "
            ).strip().lower()
            if input_pol_choice == "p":
                input_pol_label = "P-pol"
                break
            elif input_pol_choice == "s":
                input_pol_label = "S-pol"
                break
            print("  Enter p or s.")
        print(f"Input polarization: {input_pol_label}\n")

        # List saved experiments and let user pick one
        saved = list(experiment.GetSavedExperiments())
        if not saved:
            raise RuntimeError("No saved experiments found in LightField.")
        print("Saved experiments:")
        for i, name in enumerate(saved):
            print(f"  [{i + 1}] {name}")
        while True:
            try:
                choice = int(input("\nSelect experiment number: ").strip()) - 1
                if 0 <= choice < len(saved):
                    break
                print(f"  Enter a number between 1 and {len(saved)}.")
            except ValueError:
                print("  Invalid input.")

        experiment.Load(saved[choice])
        print(f"Loaded: {saved[choice]}")
        print("Waiting 10 s for grating...")
        time.sleep(10)

        # File-name and directory settings MUST come after Load() — loading
        # an experiment resets LightField's file settings to whatever was
        # saved inside it.
        experiment.SetValue(ExperimentSettings.FileNameGenerationDirectory, folder_path)
        experiment.SetValue(ExperimentSettings.FileNameGenerationBaseFileName, "data")
        experiment.SetValue(ExperimentSettings.FileNameGenerationAttachDate, False)
        experiment.SetValue(ExperimentSettings.FileNameGenerationAttachIncrement, True)
        print(f"Save directory set.\n")

        # Integration time (user enters seconds; LightField wants ms)
        while True:
            try:
                int_time_s = float(input("Integration time (seconds): ").strip())
                if int_time_s > 0:
                    break
                print("  Must be positive.")
            except ValueError:
                print("  Invalid input.")
        experiment.SetValue(CameraSettings.ShutterTimingExposureTime, int_time_s * 1000.0)
        print(f"Integration time: {int_time_s} s\n")

        # ── 4. K10CR2 setup ────────────────────────────────────────────────
        k10cr2_devs = k10cr2.list_k10cr2_devices()
        print("\nNaming convention:  GLP = Glan calcite polarizer  |  "
              "HWP = Half-wave plate  |  POL = Output polarizer")

        if not k10cr2_devs:
            print("No K10CR2 devices found. Enter serial numbers manually.")
            glp_sn = input("GLP serial: ").strip()
            hwp_sn = input("HWP serial: ").strip()
            pol_sn = input("POL serial: ").strip()
        else:
            print("Connected K10CR2 devices:")
            for sn, desc in k10cr2_devs:
                print(f"  Serial: {sn}  |  {desc}")
            print("Assign a name to each K10CR2 (type GLP, HWP, or POL):")
            names = {}
            for sn, desc in k10cr2_devs:
                raw = input(f"  Serial {sn}  ({desc})  -> name: ").strip().upper()
                if raw:
                    names[raw] = str(sn)
            if not all(k in names for k in ("GLP", "HWP", "POL")):
                raise RuntimeError(
                    f"GLP, HWP, and POL must all be named. Named so far: {names}"
                )
            glp_sn, hwp_sn, pol_sn = names["GLP"], names["HWP"], names["POL"]

        glp_stage = k10cr2.open_stage(glp_sn)
        hwp_stage = k10cr2.open_stage(hwp_sn)
        pol_stage = k10cr2.open_stage(pol_sn)

        print("\nHoming all K10CR2 stages...")
        k10cr2.home_stage(glp_stage)
        k10cr2.home_stage(hwp_stage)
        k10cr2.home_stage(pol_stage)
        print("All stages homed.\n")

        glp_in    = input(f"GLP starting angle (deg) [Enter = {GLP_DEFAULT_DEG}°]: ").strip()
        hwp_in    = input(f"HWP starting angle (deg) [Enter = {HWP_DEFAULT_DEG}°]: ").strip()
        glp_start = float(glp_in) if glp_in else GLP_DEFAULT_DEG
        hwp_start = float(hwp_in) if hwp_in else HWP_DEFAULT_DEG
        amin_in   = input(f"GLP angle_min for power convergence (deg) [Enter = {GLP_DEFAULT_DEG}]: ").strip()
        amax_in   = input(f"GLP angle_max for power convergence (deg) [Enter = 90.0]: ").strip()
        angle_min = float(amin_in) if amin_in else GLP_DEFAULT_DEG
        angle_max = float(amax_in) if amax_in else 90.0
        k10cr2.set_angle(glp_stage, glp_start)
        k10cr2.set_angle(hwp_stage, hwp_start)
        print(f"GLP: {k10cr2.get_angle(glp_stage):.4f}°  |  "
              f"HWP: {k10cr2.get_angle(hwp_stage):.4f}°")
        print(f"GLP convergence range: [{angle_min}°, {angle_max}°]\n")

        # ── 5. Polarization ────────────────────────────────────────────────
        print(f"Output polarization:  [1] P-pol ({POL_P_DEG}°)  "
              f"[2] S-pol ({POL_S_DEG}°)")
        while True:
            pol_choice = input("Enter 1 or 2: ").strip()
            if pol_choice == "1":
                pol_deg, pol_label = POL_P_DEG, "P-pol"
                break
            elif pol_choice == "2":
                pol_deg, pol_label = POL_S_DEG, "S-pol"
                break
            print("  Enter 1 or 2.")
        k10cr2.set_angle(pol_stage, pol_deg)
        print(f"POL at {k10cr2.get_angle(pol_stage):.4f}° ({pol_label})\n")

        # ── 6. Targets ─────────────────────────────────────────────────────
        print("--- Experiment targets ---")
        while True:
            try:
                target_wl_nm = float(input("Target wavelength (nm): ").strip())
                break
            except ValueError:
                print("  Invalid input.")
        while True:
            try:
                target_mw = float(input("Target power (mW): ").strip())
                break
            except ValueError:
                print("  Invalid input.")
        tol_in      = input(f"Power tolerance (mW) [Enter = {TOLERANCE_MW}]: ").strip()
        tolerance_mw = float(tol_in) if tol_in else TOLERANCE_MW
        print()

        # ── 7. Momentum points ─────────────────────────────────────────────
        print("--- Momentum sweep parameters ---")
        while True:
            try:
                n_points = int(input("Number of k|| points (N): ").strip())
                if n_points > 0:
                    break
                print("  Must be a positive integer.")
            except ValueError:
                print("  Invalid input.")
        print(
            f"\n  This script only fits/excites at high momenta: "
            f"k|| in [{HIGH_K_MIN}, {HIGH_K_MAX}] or [{-HIGH_K_MAX}, {-HIGH_K_MIN}]."
        )
        while True:
            try:
                k_min = float(input("k|| minimum: ").strip())
                k_max = float(input("k|| maximum: ").strip())
                if k_max <= k_min:
                    print("  k_max must be greater than k_min.")
                    continue
                if not is_valid_high_k_range(k_min, k_max):
                    print(
                        f"  [REJECTED] [{k_min:+.4f}, {k_max:+.4f}] is not entirely within "
                        f"[{HIGH_K_MIN}, {HIGH_K_MAX}] or [{-HIGH_K_MAX}, {-HIGH_K_MIN}]. "
                        "Try again."
                    )
                    continue
                break
            except ValueError:
                print("  Invalid input.")

        if abs(cal.k_per_deg) == 0:
            raise RuntimeError("k_per_deg = 0 — run Option A to calibrate first.")

        k_ordered, motor_ordered = build_k_sequence(k_min, k_max, n_points, cal)
        n_total = len(k_ordered)

        max_offset = float(np.max(np.abs(motor_ordered - cal.motor_k0_deg)))
        if max_offset > kdc.ANGLE_LIMIT_DEG:
            raise RuntimeError(
                f"Motor targets require {max_offset:.1f}° of travel, "
                f"exceeding the safety limit of ±{kdc.ANGLE_LIMIT_DEG}°. "
                "Re-run calibration."
            )

        # Assign a k||-sorted file index to each visit point so that filenames
        # sort in ascending k|| order regardless of the visit order.
        sorted_pos = np.argsort(k_ordered)
        k_indices  = np.empty(n_total, dtype=int)
        for rank, orig in enumerate(sorted_pos):
            k_indices[orig] = rank + 1

        print(f"\nVisiting order ({n_total} point(s)):")
        print(f"  {'#':>4}  {'k||':>8}  {'motor (°)':>11}  {'file idx':>8}")
        print(f"  {'-'*4}  {'-'*8}  {'-'*11}  {'-'*8}")
        for i, (k, m, ki) in enumerate(zip(k_ordered, motor_ordered, k_indices)):
            print(f"  {i+1:>4}  {k:>+8.4f}  {m:>+11.3f}  {ki:>8}")

        # ── 8. Alignment mode ──────────────────────────────────────────────
        print("\n--- Alignment mode ---")
        align_in       = input("Enable alignment mode? [y/N]: ").strip().lower()
        alignment_mode = align_in == "y"
        alignment_interval = 2
        if alignment_mode:
            interval_in        = input("k|| iterations between alignment checks [default 2]: ").strip()
            alignment_interval = int(interval_in) if interval_in else 2
            print(f"Alignment check every {alignment_interval} iteration(s).")
        else:
            print("Alignment mode disabled.")

        input("\nPress Enter to start the sweep...")

        # ── 9. Tune wavelength + 10. Per-point loop ────────────────────────
        device = kdc.connect_stage()

        with serial.Serial(PORT, BAUD, timeout=2) as ser:
            ser.reset_input_buffer()
            ser.reset_output_buffer()
            time.sleep(0.5)

            # Prime serial — the first read prevents the Chameleon from
            # ignoring the very first set command (same workaround as sweep-ple.py).
            print("Priming laser serial connection...")
            current_wl = get_wavelength(ser)
            if current_wl is not None:
                print(f"  Laser at: {current_wl:.1f} nm")
            time.sleep(0.2)

            # Tune to target wavelength
            print(f"\nSetting laser to {target_wl_nm:.1f} nm...")
            ack = set_wavelength(ser, target_wl_nm)
            print(f"  Response: {ack!r}")
            pm100d.set_wavelength(instr, target_wl_nm)

            confirmed = None
            for poll_n in range(int(WL_MAX_WAIT_S / WL_POLL_INTERVAL)):
                time.sleep(WL_POLL_INTERVAL)
                confirmed = get_wavelength(ser)
                if confirmed is not None and abs(confirmed - target_wl_nm) <= WL_TOLERANCE_NM:
                    print(f"  Confirmed: {confirmed:.1f} nm")
                    break
                if confirmed is not None:
                    print(f"  Waiting... {confirmed:.1f} nm (target {target_wl_nm:.1f} nm)")
                if (poll_n == 4 and confirmed is not None
                        and abs(confirmed - target_wl_nm) > 1.0):
                    print("  No movement — resending wavelength command...")
                    set_wavelength(ser, target_wl_nm)
            else:
                print(f"  WARNING: wavelength not confirmed (last: {confirmed}). Continuing.")

            print("Waiting 5 s for laser to stabilize...")
            time.sleep(5)

            # Flip the power meter into the beam for the power reads
            mff101.move_to_position(flipper, 2)
            print("MFF101 -> Position 2 (vertical, power meter in beam).")

            # Per-point loop
            try:
                for visit_idx, (k_target, motor_target, k_idx) in enumerate(
                    zip(k_ordered, motor_ordered, k_indices)
                ):
                    if visit_idx > 0:
                        mff101.move_to_position(flipper, 2)

                    # Alignment check — never before the first point
                    if alignment_mode and visit_idx > 0 and visit_idx % alignment_interval == 0:
                        do_alignment_check(ser, sc30_ser)

                    print(f"\n{'='*60}")
                    print(f"  Point {visit_idx+1}/{n_total}  |  "
                          f"k|| = {k_target:+.4f}  |  file idx {k_idx}")
                    print(f"{'='*60}")

                    # Open laser shutter, wait for power to stabilize, then read
                    set_shutter(ser, True)
                    time.sleep(4)
                    p_mw = pm100d.get_power(instr) * 1e3
                    print(f"  Laser shutter open.  Power: {p_mw:.3f} mW  "
                          f"(target {target_mw:.3f} mW, tol ±{tolerance_mw:.3f} mW)")
                    if abs(p_mw - target_mw) > tolerance_mw:
                        print("  Outside tolerance — running power convergence...")
                        try:
                            _, p_mw = converge_power(
                                glp_stage, hwp_stage, instr,
                                target_mw=target_mw,
                                tolerance_mw=tolerance_mw,
                                angle_min=angle_min,
                                angle_max=angle_max,
                            )
                        except (ValueError, RuntimeError) as exc:
                            print(f"  WARNING: {exc}. Logging current power.")
                            p_mw = pm100d.get_power(instr) * 1e3
                    else:
                        print("  Already within tolerance.")

                    glp_deg = k10cr2.get_angle(glp_stage)
                    hwp_deg = k10cr2.get_angle(hwp_stage)

                    # Move mirror to this k|| target
                    moved = kdc.move_stage(device, motor_target, cal)
                    if not moved:
                        print(f"  [SKIPPED] k|| = {k_target:+.4f} blocked by safety limit.")
                        set_shutter(ser, False)
                        log.append({
                            "k_parallel":           k_target,
                            "k_parallel_predicted": "",
                            "motor_deg":            motor_target,
                            "wavelength_nm":        target_wl_nm,
                            "power_mw":             round(p_mw, 4),
                            "glp_deg":              round(glp_deg, 4),
                            "hwp_deg":              round(hwp_deg, 4),
                            "input_pol_label":      input_pol_label,
                            "output_pol_label":     pol_label,
                            "integration_s":        int_time_s,
                            "file_index":           k_idx,
                            "lf_file":              "",
                            "skipped":              True,
                        })
                        continue

                    # Infer the k|| the beam actually landed at from the
                    # motor's settled position (forward model, same cal as
                    # motor_for_k but in the other direction).
                    actual_pos = kdc.read_motor_position(device, cal)
                    pred_k     = kdc.k_from_motor(actual_pos, cal)
                    print(f"  Motor at {actual_pos:+.4f}°  →  k|| predicted: {pred_k:+.4f}")

                    # Register power at this momentum (flipper still in Position 2),
                    # then flip the power meter out of the beam
                    p_mw = pm100d.get_power(instr) * 1e3
                    print(f"  Power at k|| = {pred_k:+.4f}: {p_mw:.3f} mW")
                    mff101.move_to_position(flipper, 1)
                    time.sleep(0.5)

                    # Open SC30, acquire LightField frame, close SC30
                    sc30.open_shutter(sc30_ser)
                    print("  Acquiring LightField frame...")
                    saved_path = lf_acquire_k(
                        experiment, pred_k, k_idx, n_total,
                        target_wl_nm, folder_path,
                    )
                    print(f"  Saved: {saved_path}")
                    sc30.close_shutter(sc30_ser)
                    ack = set_shutter(ser, False)
                    print(f"  Shutters closed: {ack!r}")

                    log.append({
                        "k_parallel":           k_target,
                        "k_parallel_predicted": round(pred_k, 6),
                        "motor_deg":            motor_target,
                        "wavelength_nm":        target_wl_nm,
                        "power_mw":             round(p_mw, 4),
                        "glp_deg":              round(glp_deg, 4),
                        "hwp_deg":              round(hwp_deg, 4),
                        "input_pol_label":      input_pol_label,
                        "output_pol_label":     pol_label,
                        "integration_s":        int_time_s,
                        "file_index":           k_idx,
                        "lf_file":              saved_path,
                        "skipped":              False,
                    })

            except KeyboardInterrupt:
                print(f"\n\nSweep interrupted by user — {len(log)} point(s) logged.")

    except KeyboardInterrupt:
        print("\n\nInterrupted during setup.")
    except Exception as exc:
        print(f"\n[ERROR] {exc}")

    finally:
        # ── 10. Shutdown — always runs even on Ctrl-C or error ─────────────

        # Return mirror to k||=0
        if device is not None:
            k0_pos = cal.motor_k0_deg
            print(f"\nReturning mirror to k||=0 ({k0_pos:.3f}°)...")
            try:
                kdc._raw_move_to(device, k0_pos)
                print(f"  Stage at {kdc._get_position(device):.3f}°.")
            except Exception as e:
                print(f"  Warning: {e}")
            kdc.disconnect_stage(device)

        # Close LightField
        if auto is not None:
            try:
                auto.Dispose()
                print("LightField closed.")
            except Exception:
                pass

        # Close laser shutter — open a fresh serial port because the with-block
        # above may have already closed the previous one.
        try:
            with serial.Serial(PORT, BAUD, timeout=2) as ser:
                set_shutter(ser, False)
                set_alignment(ser, False)
                print("Laser shutter closed.")
        except Exception:
            pass

        # Close SC30
        if sc30_ser is not None:
            try:
                sc30.close_shutter(sc30_ser)
                sc30.close_controller(sc30_ser)
                print("SC30 closed.")
            except Exception:
                pass

        # Offer to return GLP/HWP to defaults
        if glp_stage is not None and hwp_stage is not None:
            reset = input(
                f"\nReturn GLP to {GLP_DEFAULT_DEG}° and "
                f"HWP to {HWP_DEFAULT_DEG}°? [Y/n]: "
            ).strip().lower()
            if reset != "n":
                k10cr2.set_angle(glp_stage, GLP_DEFAULT_DEG)
                k10cr2.set_angle(hwp_stage, HWP_DEFAULT_DEG)
                print(f"  GLP: {k10cr2.get_angle(glp_stage):.4f}°  |  "
                      f"HWP: {k10cr2.get_angle(hwp_stage):.4f}°")

        for stage in (glp_stage, hwp_stage, pol_stage):
            if stage is not None:
                k10cr2.close_stage(stage)

        if rm is not None and instr is not None:
            pm100d.close_meter(rm, instr)

        if flipper is not None:
            try:
                mff101.close_flipper(flipper)
                print("MFF101 closed.")
            except Exception:
                pass

        print("All connections closed.")

        # Offer laser standby
        standby = input("\nReturn laser to 700 nm and activate standby? [Y/n]: ").strip().lower()
        if standby != "n":
            try:
                with serial.Serial(PORT, BAUD, timeout=2) as ser:
                    print("Setting laser to 700 nm...")
                    ack = set_wavelength(ser, 700)
                    print(f"  Response: {ack!r}")
                    print("Waiting 10 s...")
                    time.sleep(10)
                    ser.write(b"L=0\r")
                    ack = ser.readline().decode("ascii", errors="replace").strip()
                    print(f"  Standby (L=0): {ack!r}")
            except Exception as e:
                print(f"  Warning: {e}")

        # Save CSV log
        if log:
            save_log(log, folder_path)


# ---------------------------------------------------------------------------
# Main menu
# ---------------------------------------------------------------------------

def main():
    # Load any existing calibration at startup so Option B can use it
    # immediately without requiring Option A to be run first.
    cal = None
    if os.path.exists(bfp.CALIB_JSON):
        cal = bfp.load_calibration()
        cal.k2_coeff = 0.0   # linear model only (see _load_calibration_checked)
        print(f"Loaded calibration from {bfp.CALIB_JSON}  "
              f"(k_per_deg = {cal.k_per_deg:+.6f})")

    while True:
        print("\n" + "=" * 60)
        print(f"  MOMENTUM-RESOLVED EXCITATION — HIGH-K ONLY "
              f"(k|| in [{HIGH_K_MIN},{HIGH_K_MAX}] or [{-HIGH_K_MAX},{-HIGH_K_MIN}])")
        print("=" * 60)
        print("  A — Mirror calibration")
        print("  B — Momentum-resolved excitation sweep")
        print("  Q — Quit")
        if cal is not None:
            print(f"  [Calibration: k_per_deg = {cal.k_per_deg:+.6f}]")
        print("=" * 60)
        choice = input("Select option: ").strip().upper()

        if choice == "A":
            result = option_a_calibrate()
            if result is not None:
                cal = result
        elif choice == "B":
            option_b_sweep(cal)
        elif choice == "Q":
            print("Exiting.")
            break
        else:
            print("  Enter A, B, or Q.")


if __name__ == "__main__":
    main()
