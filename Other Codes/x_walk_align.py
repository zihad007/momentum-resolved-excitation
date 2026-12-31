"""
x_walk_align.py — interactive helper for removing the diagonal x walk-off of
the excitation beam across the spectrometer slit.

Loop:
  1. Move the motorized mirror to k|| = 0      -> you re-centre and type x0
  2. Move the motorized mirror to k|| = K_HI   -> you type x1
  3. Prints the walk (x1 - x0), the scan-line rotation angle, and whether the
     last hardware adjustment made it better or worse.
Repeat after each small hardware adjustment until |walk| <= TOL_PX.

Uses calibration.json (linear model) only to reach k|| ~ K_HI; the exact k is
not critical here.  Re-run Option A (fresh + sweep) when you are done, because
the adjustment changes pixels_per_deg slightly.
"""

import math
import os
import sys

# Make the sibling modules importable no matter how or from where the script
# is launched (IDE "run file", another working directory, etc.).
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import bfp_calibration as bfp
import kdc101_bfp_calibration as kdc

K_HI_DEFAULT = 1.1
TOL_PX = 1.0
X_CENTRE = 512.0       # slit centre (x-pixel)


def prompt_float(msg, default=None):
    while True:
        raw = input(msg).strip()
        if not raw and default is not None:
            return default
        try:
            if "/" in raw:                      # allow fractions like 1/16 or -1/32
                sign = -1.0 if raw.startswith("-") else 1.0
                num, den = raw.lstrip("+-").split("/")
                return sign * float(num) / float(den)
            return float(raw)
        except (ValueError, ZeroDivisionError):
            print("  Please enter a number.")


def _return_to_centre(device, cal):
    """
    Move the mirror to k|| = 0 and confirm the spot sits at the slit centre
    (x = X_CENTRE) and the k|| = 0 pixel (y = k0_pixel).  The motor only sets
    k||; the spot's x/y at k|| = 0 is set with the FIXED mirror, so the user
    re-centres by hand and the script checks the reading.
    """
    kdc._raw_move_to(device, cal.motor_k0_deg)
    print(f"\n{'=' * 60}\n  Returning beam to centre\n{'=' * 60}")
    print(f"  Mirror at k|| = 0  (motor {kdc._get_position(device):+.4f} deg).")
    while True:
        print(f"  Target: x = {X_CENTRE:.0f} (slit centre), y = {cal.k0_pixel:.0f} (k|| = 0).")
        x = prompt_float("  x-pixel now (Enter = skip check):\n  > ", default=float("nan"))
        if math.isnan(x):
            print("  Centre check skipped.")
            return
        y = prompt_float("  y-pixel now:\n  > ")
        dx, dy = x - X_CENTRE, y - cal.k0_pixel
        if abs(dx) <= TOL_PX and abs(dy) <= TOL_PX:
            print(f"  CENTRED: dx = {dx:+.1f} px, dy = {dy:+.1f} px.")
            return
        print(f"  Off centre: dx = {dx:+.1f} px, dy = {dy:+.1f} px — "
              "re-centre with the FIXED mirror (do not touch the aligned knob), "
              "then re-read.")


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else bfp.CALIB_JSON
    cal = bfp.load_calibration(path)
    cal.k2_coeff = 0.0
    print(f"Using {path}")

    k_hi = prompt_float(f"High k|| to test at [Enter = {K_HI_DEFAULT}]:\n> ", K_HI_DEFAULT)
    m_hi = kdc.motor_for_k(k_hi, cal)
    if abs(m_hi - cal.motor_k0_deg) > kdc.ANGLE_LIMIT_DEG:
        print(f"[ERROR] k|| = {k_hi} needs {m_hi:+.3f} deg — beyond the safety limit.")
        return

    device = kdc.connect_stage()
    prev_walk = None
    turns = 0.0
    cum_turns = 0.0
    history = []          # (cumulative turns, walk) for every round
    try:
        it = 0
        while True:
            it += 1
            print(f"\n{'=' * 60}\n  Iteration {it}\n{'=' * 60}")

            kdc._raw_move_to(device, cal.motor_k0_deg)
            print(f"  Mirror at k|| = 0  ({cal.motor_k0_deg:+.4f} deg).")
            print("  Re-centre the beam with the FIXED mirror: x = 512 (slit centre)")
            print(f"  and y = {cal.k0_pixel:.0f} (k|| = 0), then read x.")
            x0 = prompt_float("  x-pixel at k|| = 0:\n  > ")

            kdc._raw_move_to(device, m_hi)
            print(f"\n  Mirror at k|| ~ {k_hi:+.2f}  ({m_hi:+.4f} deg). Do NOT touch any knob.")
            x1 = prompt_float(f"  x-pixel at k|| = {k_hi:+.2f}:\n  > ")

            walk = x1 - x0
            y_span = abs(cal.pixels_per_k * k_hi)
            angle = math.degrees(math.atan2(walk, y_span))
            print(f"\n  walk = {walk:+.1f} px   (scan-line rotation {angle:+.2f} deg)")

            if abs(walk) <= TOL_PX:
                print(f"  ALIGNED: |walk| <= {TOL_PX:.0f} px.")
                done = input("  Alignment complete — finish and return the beam to "
                             "centre? [Y/n]: ").strip().lower()
                if done != "n":
                    break
            cum_turns += turns
            history.append((cum_turns, walk))

            # The walk changes ~linearly with the knob.  Small steps give a
            # change buried in the ~1 px reading noise, so the rate is fitted
            # over ALL rounds, and only reported once the knob has moved
            # far enough for the expected change to beat the noise.
            t = [h[0] for h in history]
            w = [h[1] for h in history]
            span = max(t) - min(t)
            if len(history) >= 2 and span > 0:
                tm, wm = sum(t) / len(t), sum(w) / len(w)
                rate = (sum((a - tm) * (b - wm) for a, b in zip(t, w))
                        / sum((a - tm) ** 2 for a in t))
                print(f"  knob moved {cum_turns:+.3f} turn in total "
                      f"(span {span:.3f} turn over {len(history)} rounds)")
                if abs(rate) * span < 2.0:
                    print("  Total walk change still within reading noise — keep "
                          "stepping the same way.")
                else:
                    need = -walk / rate
                    sense = "clockwise" if need > 0 else "counter-clockwise"
                    print(f"  rate = {rate:+.2f} px of walk per turn (+ = clockwise)")
                    print(f"  -> about {abs(need):.3f} turn {sense} still needed "
                          f"(~{abs(need) * 360:.0f} deg of knob rotation)")
            if prev_walk is not None:
                if abs(walk) < abs(prev_walk) - 0.5:
                    print("  Better than last time — keep turning the same way.")
                elif abs(walk) > abs(prev_walk) + 0.5:
                    print("  WORSE — reverse the direction of the last adjustment.")
                else:
                    print("  No clear change yet (within reading noise).")
                if walk * prev_walk < 0:
                    print("  Sign flipped — you overshot; go back about half way.")
            prev_walk = walk

            again = input("\n  Adjust the knob now, then Enter to measure again "
                          "(q = quit): ").strip().lower()
            if again == "q":
                break
            turns = prompt_float("  Turns applied, viewed from behind the knob "
                                 "(+ = clockwise; e.g. 1/32, -1/64, 0.01):\n  > ")
        # ── Return the beam to the centre (k|| = 0, slit centre) ──────────────
        _return_to_centre(device, cal)
    finally:
        # Always park the mirror at k|| = 0, also after an error or Ctrl+C.
        try:
            kdc._raw_move_to(device, cal.motor_k0_deg)
            pos = kdc._get_position(device)
            print(f"\nMirror parked at k|| = 0  (motor {pos:+.4f} deg, "
                  f"target {cal.motor_k0_deg:+.4f} deg).")
        finally:
            kdc.disconnect_stage(device)
    print("Done. Re-run Option A (fresh calibration + verification sweep) now.")


if __name__ == "__main__":
    main()
