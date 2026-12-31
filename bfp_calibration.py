# -*- coding: utf-8 -*-
"""
bfp_calibration.py

Standalone BFP pixel / degree / k calibration script, extracted directly
from pixel_deg_calibration() in SHG-experiment.py.

Produces a CalibrationData JSON file (calibration.json) in the same directory
that momentum_sweep.py loads automatically.

Steps
-----
1. Lamp + diffuser  : enter the pixel at k|| = +1 (top edge of disk)
                      and the pixel at k|| = -1 (bottom edge of disk)
2. Laser, k||=0     : position beam at k||=0, enter that pixel,
                      then the script moves the mirror +0.200° (relative),
                      enter the new pixel, mirror returns to k||=0
3. Results printed and saved to calibration.json

Usage
-----
    C:\\Users\\schul\\anaconda3\\envs\\lab-controls\\python.exe bfp_calibration.py
"""

import json
import os
import sys
from dataclasses import asdict
from datetime import datetime

import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import kdc101_bfp_calibration as kdc

CALIB_JSON      = os.path.join(SCRIPT_DIR, "calibration.json")
CALIB_DELTA_DEG = 0.200   # relative motor step used in step 2 (same as SHG-experiment.py)
NA              = kdc.NA  # pull from the shared config


# =============================================================================
#  CALIBRATION
# =============================================================================

def run_calibration(device):
    """
    Interactive calibration following pixel_deg_calibration() in SHG-experiment.py.

    Returns a CalibrationData on success, or None if the calibration is invalid.
    """
    print("\n" + "=" * 60)
    print("  BFP PIXEL / DEGREE / k CALIBRATION")
    print("  (extracted from SHG-experiment.py)")
    print("=" * 60)

    # ── Step 1 ── k=+1 and k=-1 landmarks (lamp + diffuser) ──────────────────
    print("\n[Step 1]  Shut the laser, place the diffuser film and turn on the lamp.")
    print("          Bring the BFP into focus.")
    k_pos1_pix = _prompt_int(
        "Enter the pixel at k|| = +1  (top edge of the illumination disk):\n> "
    )
    k_neg1_pix = _prompt_int(
        "Enter the pixel at k|| = -1  (bottom edge of the illumination disk):\n> "
    )

    pixels_per_k = (k_pos1_pix - k_neg1_pix) / 2.0   # signed: negative when k+1 < k-1 in pixel space

    if pixels_per_k == 0.0:
        print("\n  [ERROR] k=+1 and k=-1 pixels are identical — re-enter.")
        return None

    # ── Step 2 ── k=0 reference + relative 0.200° move ────────────────────────
    print("\n[Step 2]  Remove the diffuser film and turn off the lamp.")
    print("          Turn on the laser and position the beam at k|| = 0.")
    input("Press [Enter] when the beam is centred at k|| = 0.\n> ")

    motor_k0_deg = kdc._get_position(device)
    print(f"  Motor reference position recorded: {motor_k0_deg:.3f}°")

    k_0_pix = _prompt_int(
        'Enter the pixel at k|| = 0  (use "One Look" in LightField):\n> '
    )

    # Consistency check: the k||=0 anchor must sit at the lamp-disk midpoint,
    # otherwise every high-k prediction inherits a constant pixel error
    # (this was the dominant source of the apparent overshoot at k||=1–1.2).
    # The laser is on right now, so the beam can be re-steered immediately.
    k_0_pix = kdc.check_k0_midpoint(k_0_pix, k_pos1_pix, k_neg1_pix)

    # Relative +0.200° move — matches devices['mirror'].move_relative(0.200)
    print(f"\n  Moving mirror by +{CALIB_DELTA_DEG}° ...")
    pos_after_step = motor_k0_deg + CALIB_DELTA_DEG
    kdc._raw_move_to(device, pos_after_step)
    print(f"  Motor at {kdc._get_position(device):.3f}°.  Observe the beam shift.")

    k_200mdeg_pix = _prompt_int(
        f'Enter the new pixel after the +{CALIB_DELTA_DEG}° move  (use "One Look"):\n> '
    )

    # Return to k||=0
    print(f"\n  Returning mirror to k||=0 ({motor_k0_deg:.3f}°) ...")
    kdc._raw_move_to(device, motor_k0_deg)
    print(f"  Motor at {kdc._get_position(device):.3f}°.")

    # ── Compute calibration quantities (faithful to SHG-experiment.py) ────────
    pixels_per_200mdeg = abs(k_0_pix - k_200mdeg_pix)

    if pixels_per_200mdeg == 0:
        print(
            "\n  [ERROR] No pixel shift detected for the 0.200° move."
            "\n  Check the beam is visible and the mirror actually moved, then re-run."
        )
        return None

    # Sign convention: positive pixels_per_deg means motor+ → pixel+
    # Matches kdc101_bfp_calibration.py: pixels_per_deg = (k_delta_pix - k0_pix) / delta
    pixels_per_deg = (k_200mdeg_pix - k_0_pix) / CALIB_DELTA_DEG
    k_per_deg      = pixels_per_deg / pixels_per_k

    cal = kdc.CalibrationData(
        k0_pixel      = float(k_0_pix),
        k_pos1_pixel  = float(k_pos1_pix),
        k_neg1_pixel  = float(k_neg1_pix),
        pixels_per_k  = pixels_per_k,
        pixels_per_deg= pixels_per_deg,
        k_per_deg     = k_per_deg,
        motor_k0_deg  = motor_k0_deg,
    )

    _print_summary(cal, pixels_per_200mdeg)
    return cal


# =============================================================================
#  SUMMARY / VALIDATION
# =============================================================================

def _print_summary(cal, pixels_per_200mdeg):
    print("\n── Calibration Summary ─────────────────────────────────────")
    print(f"  k|| = 0   at pixel {cal.k0_pixel:.0f}  "
          f"(motor reference: {cal.motor_k0_deg:.3f}°)")
    print(f"  k|| = +1  at pixel {cal.k_pos1_pixel:.0f}")
    print(f"  k|| = -1  at pixel {cal.k_neg1_pixel:.0f}")
    print()
    print(f"  Pixel shift for 0.200° move : {pixels_per_200mdeg} px")
    print(f"  {cal.pixels_per_k:+.2f}    pixels / k_unit")
    print(f"  {cal.pixels_per_deg:+.4f}   pixels / motor-degree")
    print(f"  {cal.k_per_deg:+.6f}  k_units / motor-degree")

    if abs(cal.k_per_deg) > 0:
        deg_to_k1 = abs(1.0 / cal.k_per_deg)
        print(f"\n  Motor travel to reach k|| = 1 : {deg_to_k1:.3f}°")
        if deg_to_k1 > kdc.ANGLE_LIMIT_DEG:
            print(
                f"\n  [WARNING] {deg_to_k1:.1f}° exceeds the safety limit"
                f" of ±{kdc.ANGLE_LIMIT_DEG}°."
                "\n  The 0.200° pixel shift was too small. Re-run calibration."
            )
        else:
            print(f"  (within the ±{kdc.ANGLE_LIMIT_DEG}° safety limit  ✓)")
    print("─" * 60)


# =============================================================================
#  PERSISTENCE
# =============================================================================

CALIB_HISTORY_DIR = os.path.join(SCRIPT_DIR, "calibration_history")


def save_calibration(cal, path=CALIB_JSON):
    """
    Update the calibration JSON in place — never destroy the prior file.

    The previous file (if any) is first copied to calibration_history/ with a
    timestamp, then the new field values are MERGED onto the existing contents
    (read-modify-write) so nothing already in the file is silently dropped.
    """
    # 1. Read whatever is already on disk so we update rather than overwrite.
    existing = {}
    if os.path.exists(path):
        try:
            with open(path) as f:
                existing = json.load(f)
        except (json.JSONDecodeError, OSError):
            existing = {}

        # 2. Archive the prior version before we touch it.
        prev_stamp = existing.get("timestamp", datetime.now().isoformat())
        safe_stamp = prev_stamp.replace(":", "").replace(".", "_")
        os.makedirs(CALIB_HISTORY_DIR, exist_ok=True)
        backup_path = os.path.join(CALIB_HISTORY_DIR, f"calibration_{safe_stamp}.json")
        try:
            with open(backup_path, "w") as f:
                json.dump(existing, f, indent=2)
            print(f"  Previous calibration archived to: {backup_path}")
        except OSError as exc:
            print(f"  [WARNING] Could not archive previous calibration: {exc}")

    # 3. Merge the new field values onto the existing dict and write back.
    existing.update(asdict(cal))
    # Always persist k2_coeff / pixel_offset explicitly — asdict() omits them if
    # the dataclass was loaded from stale bytecode that predates the fields.
    existing["k2_coeff"]     = getattr(cal, "k2_coeff", 0.0)
    existing["pixel_offset"] = getattr(cal, "pixel_offset", 0.0)
    existing["timestamp"] = datetime.now().isoformat()
    # Write to a temp file then atomically replace — avoids a truncated/partial
    # calibration.json if a concurrent reader opens the file mid-write.
    tmp_path = path + ".tmp"
    with open(tmp_path, "w") as f:
        json.dump(existing, f, indent=2)
    os.replace(tmp_path, path)
    print(f"Calibration updated: {path}  (k2_coeff = {existing['k2_coeff']:+.6f}, "
          f"pixel_offset = {existing['pixel_offset']:+.1f} px)")
    return path


def load_calibration(path=CALIB_JSON):
    """Load CalibrationData from JSON produced by save_calibration()."""
    from dataclasses import fields as dc_fields
    with open(path) as f:
        try:
            data = json.load(f)
        except json.JSONDecodeError as exc:
            raise RuntimeError(
                f"{path} is corrupt ({exc}). This usually means it was read while "
                "another process was mid-write. Check calibration_history/ for "
                "the most recent valid backup, or run Option A and start a fresh "
                "calibration from scratch."
            ) from exc
    data.pop("timestamp", None)

    # Extract k2_coeff / pixel_offset before filtering — they may not be declared
    # dataclass fields if the class was compiled from stale bytecode, but we
    # still want to restore them.
    k2_from_json  = float(data.get("k2_coeff", 0.0))
    off_from_json = float(data.get("pixel_offset", 0.0))

    valid = {f.name for f in dc_fields(kdc.CalibrationData)}
    cal = kdc.CalibrationData(**{k: v for k, v in data.items() if k in valid})

    # If declared fields, they were already passed above.  If not, attach as
    # plain attributes so motor_for_k's getattr() picks them up.
    for name, value in (("k2_coeff", k2_from_json), ("pixel_offset", off_from_json)):
        if name not in valid:
            try:
                setattr(cal, name, value)
            except (AttributeError, TypeError):
                pass  # frozen dataclass or other edge case — getattr falls back to 0.0

    print(f"  k_per_deg    = {cal.k_per_deg:+.6f}")
    print(f"  k2_coeff     = {getattr(cal, 'k2_coeff', 0.0):+.6f}  (from JSON: {k2_from_json:+.6f})")
    print(f"  pixel_offset = {getattr(cal, 'pixel_offset', 0.0):+.1f} px")
    return cal


# =============================================================================
#  INPUT HELPER
# =============================================================================

def _prompt_int(prompt):
    while True:
        try:
            return int(input(prompt))
        except ValueError:
            print("  Invalid input — enter an integer pixel value.")


# =============================================================================
#  ENTRY POINT
# =============================================================================

def main():
    device = None
    try:
        device = kdc.connect_stage()
        cal = run_calibration(device)
        if cal is not None:
            save_calibration(cal)
    except KeyboardInterrupt:
        print("\n\nCalibration interrupted.")
    except Exception as exc:
        print(f"\n[ERROR] {exc}")
    finally:
        if device is not None:
            try:
                kdc.disconnect_stage(device)
            except Exception as exc:
                print(f"Warning during disconnect: {exc}")


if __name__ == "__main__":
    main()
