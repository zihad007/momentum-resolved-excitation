# -*- coding: utf-8 -*-
"""
bfp_sweep.py

Combined BFP calibration + momentum sweep in one sequential workflow.

Workflow
--------
1.  Connect to the KDC101/PRMTZ8 stage.
2.  Run the BFP pixel/degree/k calibration (or load a saved calibration.json).
3.  Prompt for N k|| points and the sweep range [k_min, k_max].
4.  Move through each k|| in non-overlapping order, pausing at each point to
    print the predicted CCD pixel and read the actual pixel from LightField.
5.  Write a CSV log sorted by increasing k||.
6.  If any points were blocked by the safety limit, offer a manual recovery
    pass (see "Out-of-range recovery" below).
7.  Return the stage to k||=0 and disconnect.

Out-of-range recovery
---------------------
When a k|| target requires more motor travel than ANGLE_LIMIT_DEG, the stage
cannot reach it automatically.  At the end of the sweep those points are listed.
Two options are offered:

  a) Manual recovery (offered interactively):
     Move the mirror yourself in the Kinesis GUI to the target k||, then type
     the actual CCD pixel you observe — the entry is recorded in the CSV without
     the script commanding a move.

  b) Increase ANGLE_LIMIT_DEG:
     Edit ANGLE_LIMIT_DEG in kdc101_bfp_calibration.py and re-run the sweep.
     Use this if your calibration is good but the range just exceeds 10°.

Usage
-----
    C:\\Users\\schul\\anaconda3\\envs\\lab-controls\\python.exe bfp_sweep.py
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
import bfp_calibration as bfp
from momentum_sweep import build_k_sequence, _predicted_pixel, run_sweep


# =============================================================================
#  OUT-OF-RANGE RECOVERY
# =============================================================================

def recovery_pass(log):
    """
    For each point skipped because it exceeded ANGLE_LIMIT_DEG, let the user
    manually position the mirror in the Kinesis GUI and enter the observed pixel.

    Updates the log list in-place and returns it.
    """
    skipped = [e for e in log if e.get("skipped")]
    if not skipped:
        return log

    print(f"\n{'='*60}")
    print(f"  OUT-OF-RANGE RECOVERY  —  {len(skipped)} skipped point(s)")
    print(f"{'='*60}")
    print(
        "\n  The following k|| values could not be reached automatically:\n"
    )
    print(f"  {'k||':>8}  {'pred. pixel':>12}  {'motor target (°)':>18}")
    print(f"  {'-'*8}  {'-'*12}  {'-'*18}")
    for e in skipped:
        print(f"  {e['k_parallel']:>+8.4f}  {e['predicted_pixel']:>12.1f}  "
              f"  {e['motor_deg']:>+16.3f}")

    print(
        "\n  To record these points:"
        "\n    Manually move the mirror in the Kinesis GUI to each target k||,"
        "\n    observe the beam pixel in LightField, then enter it below."
        "\n  To skip recovery entirely, press Enter at the first prompt."
        "\n\n  Alternatively, increase ANGLE_LIMIT_DEG in kdc101_bfp_calibration.py"
        "\n  and re-run this script to reach these points automatically.\n"
    )

    ans = input("  Attempt manual recovery now? [y/N]: ").strip().lower()
    if ans != "y":
        print("  Recovery skipped — skipped points will appear in the CSV with no pixel data.")
        return log

    for entry in skipped:
        k    = entry["k_parallel"]
        pred = entry["predicted_pixel"]
        print(f"\n  k|| = {k:+.4f}  |  predicted pixel: {pred:.1f}")
        print(f"  Motor target was {entry['motor_deg']:+.3f}°  "
              f"(exceeded ±{kdc.ANGLE_LIMIT_DEG}° safety limit).")
        print("  Manually position the mirror to this k|| value, then:")
        raw = input("  Enter actual pixel (or press Enter to skip):\n  > ").strip()
        if raw:
            try:
                actual_pix            = float(raw)
                entry["actual_pixel"] = actual_pix
                entry["pixel_error"]  = actual_pix - pred
                entry["skipped"]      = False
                print(f"     Recorded.  Error: {entry['pixel_error']:+.1f} px")
            except ValueError:
                print("  Invalid pixel value — leaving this point unrecorded.")

    return log


# =============================================================================
#  CSV OUTPUT
# =============================================================================

def save_csv(log, out_dir):
    """Write the sweep log to a timestamped CSV sorted by increasing k||."""
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    path = os.path.join(out_dir, f"bfp_sweep_{timestamp}.csv")

    df = (
        pd.DataFrame(log)
        .sort_values("k_parallel")
        .reset_index(drop=True)
    )
    df.index      += 1
    df.index.name  = "k_order"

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

def main():
    device = None
    cal    = None
    log    = []

    try:
        device = kdc.connect_stage()

        # ── Step 1: Calibration ───────────────────────────────────────────────
        if os.path.exists(bfp.CALIB_JSON):
            print(f"\nFound saved calibration: {bfp.CALIB_JSON}")
            saved = bfp.load_calibration()
            saved.k2_coeff = 0.0   # linear model only (refits are linear too)
            print(f"  k_per_deg    = {saved.k_per_deg:+.6f} k/deg")
            print(f"  motor_k0_deg = {saved.motor_k0_deg:.3f}°")
            use = input("Use this calibration? [Y/n]: ").strip().lower()
            if use != "n":
                cal = saved

        if cal is None:
            cal = bfp.run_calibration(device)
            if cal is None:
                print("\nCalibration failed or was aborted — exiting.")
                return
            bfp.save_calibration(cal)

        # ── Step 2: Sweep loop — repeat until user is satisfied ──────────────
        round_num = 0
        while True:
            round_num += 1
            if round_num > 1:
                print(f"\n{'─'*60}")
                print(f"  ROUND {round_num}")
                print(f"{'─'*60}")

            round_log, cal = run_sweep(device, cal)
            log.extend(round_log)

            # Save the refined calibration after every round so it is never lost.
            bfp.save_calibration(cal)
            print(f"\nCalibration saved to {bfp.CALIB_JSON}")
            print(f"  pixels_per_deg = {cal.pixels_per_deg:+.3f}")
            print(f"  k_per_deg      = {cal.k_per_deg:+.6f}")

            another = input("\nRun another calibration sweep round? [y/N]: ").strip().lower()
            if another != "y":
                break

        # ── Step 3: Recovery for out-of-range points ─────────────────────────
        if any(e.get("skipped") for e in log):
            log = recovery_pass(log)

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
            try:
                kdc.disconnect_stage(device)
            except Exception as exc:
                print(f"Warning during disconnect: {exc}")

    # ── Step 4: CSV ───────────────────────────────────────────────────────────
    if log:
        path = save_csv(log, SCRIPT_DIR)
        print(f"\nCSV saved to: {path}")
        n_ok      = sum(1 for e in log if not e.get("skipped"))
        n_skipped = sum(1 for e in log if e.get("skipped"))
        n_pixels  = sum(1 for e in log if e.get("actual_pixel") is not None)
        print(f"  {n_ok} point(s) acquired  |  "
              f"{n_skipped} skipped  |  "
              f"{n_pixels} actual pixel(s) recorded")
    else:
        print("\nNo data logged.")


if __name__ == "__main__":
    main()
