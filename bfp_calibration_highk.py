# -*- coding: utf-8 -*-
"""
bfp_calibration_highk.py

HIGH-MOMENTA-ONLY variant of bfp_calibration.py.

Only difference from bfp_calibration.py: the calibration JSON and its archive
history are kept completely separate from the standard calibration.json /
calibration_history/, so refining a calibration through the high-k-only
scripts (momentum_resolved_excitation_highk.py, momentum_sweep_highk.py)
never touches or is affected by the general-purpose calibration file.

    CALIB_JSON        -> calibration_highk.json
    CALIB_HISTORY_DIR -> calibration_history_highk/

Standalone BFP pixel / degree / k calibration script, extracted directly
from pixel_deg_calibration() in SHG-experiment.py.

Produces a CalibrationData JSON file (calibration_highk.json) in the same
directory that momentum_sweep_highk.py loads automatically.

Steps
-----
1. Lamp + diffuser  : enter the pixel at k|| = +1 (top edge of disk)
                      and the pixel at k|| = -1 (bottom edge of disk)
2. Laser, k||=0     : position beam at k||=0, enter that pixel,
                      then the script moves the mirror +0.200° and -0.200°
                      (relative), enter the new pixel each time, mirror
                      returns to k||=0. The two spots must land on opposite
                      sides of k||=0, otherwise the readings are rejected.
3. Results printed and saved to calibration_highk.json

Usage
-----
    C:\\Users\\schul\\anaconda3\\envs\\lab-controls\\python.exe bfp_calibration_highk.py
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

CALIB_JSON      = os.path.join(SCRIPT_DIR, "calibration_highk.json")
CALIB_DELTA_DEG = 0.200   # relative motor step used in step 2, applied both ways
STEP_ASYMMETRY_TOL = 0.20 # max fractional difference between the + and - pixel shifts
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

    # Step the mirror both ways. A single step cannot reveal a reading taken from
    # the wrong spot (reflection, stale frame): it just gives a calibration whose
    # sweep then goes to the wrong side of the BFP.
    while True:
        k_plus_pix  = _step_and_read(device, motor_k0_deg, +CALIB_DELTA_DEG)
        k_minus_pix = _step_and_read(device, motor_k0_deg, -CALIB_DELTA_DEG)
        print(f"\n  Returning mirror to k||=0 ({motor_k0_deg:.3f}°) ...")
        kdc._raw_move_to(device, motor_k0_deg)

        problem = _check_two_sided(k_0_pix, k_plus_pix, k_minus_pix)
        if problem is None:
            break
        print(f"\n  [ERROR] {problem}")
        if input("  Repeat the two steps? [Y/n]: ").strip().lower() == "n":
            return None

    # Sign convention: positive pixels_per_deg means motor+ → pixel+
    pixels_per_deg = (k_plus_pix - k_minus_pix) / (2.0 * CALIB_DELTA_DEG)
    pixels_per_200mdeg = abs(pixels_per_deg) * CALIB_DELTA_DEG

    if not _confirm_direction(pixels_per_deg):
        return None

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


def _step_and_read(device, motor_k0_deg, delta_deg):
    """Move to motor_k0_deg + delta_deg and return the pixel the user reads there."""
    print(f"\n  Moving mirror to {delta_deg:+.3f}° from k||=0 ...")
    kdc._raw_move_to(device, motor_k0_deg + delta_deg)
    now = kdc._unwrap_angle(kdc._get_position(device), motor_k0_deg)
    print(f"  Motor at {now:+.3f}°.  Observe the beam shift.")
    return _prompt_int(
        f'Enter the new pixel at {delta_deg:+.3f}°  (use "One Look"):\n> '
    )


def _check_two_sided(k0_pix, plus_pix, minus_pix):
    """Return a problem description if the ±step readings cannot both be right."""
    up, down = plus_pix - k0_pix, minus_pix - k0_pix
    if up == 0 or down == 0:
        return ("No pixel shift for one of the steps. Check the beam is visible, the mirror "
                "moved and LightField shows a live frame.")
    if up * down > 0:
        return (f"Both steps moved the spot to the SAME side of k||=0 ({up:+.0f} px and "
                f"{down:+.0f} px). Opposite tilts must move it to opposite sides, so at least "
                "one reading is not the pump beam (reflection or stale frame), or was mistyped.")
    if abs(abs(up) - abs(down)) > STEP_ASYMMETRY_TOL * max(abs(up), abs(down)):
        return (f"The two steps are too uneven ({up:+.0f} px and {down:+.0f} px). "
                "Check that both readings are the same spot.")
    return None


def _confirm_direction(pixels_per_deg):
    """Ask before accepting a motor direction opposite to the saved calibration."""
    try:
        with open(CALIB_JSON) as f:
            previous = float(json.load(f)["pixels_per_deg"])
    except (OSError, ValueError, KeyError, TypeError):
        return True
    if previous * pixels_per_deg > 0:
        return True
    print(f"\n  [WARNING] The beam now moves OPPOSITE to the saved calibration "
          f"({previous:+.0f} -> {pixels_per_deg:+.0f} px/deg).")
    print("  This is only right if the optical path or the image orientation has changed.")
    return input("  Accept the new direction? [y/N]: ").strip().lower() == "y"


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

CALIB_HISTORY_DIR = os.path.join(SCRIPT_DIR, "calibration_history_highk")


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
        backup_path = os.path.join(CALIB_HISTORY_DIR, f"calibration_highk_{safe_stamp}.json")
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
    # calibration_highk.json if a concurrent reader (another process, or this
    # one after a crash) opens the file mid-write.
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
                "another process was mid-write. Check calibration_history_highk/ for "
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
