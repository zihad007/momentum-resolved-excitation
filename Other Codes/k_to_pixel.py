"""
k_to_pixel.py — print the BFP pixel for each k|| in a sweep, using the
Option A calibration of momentum_resolved_excitation.py (no hardware needed).

Calibration (same as bfp_calibration.run_calibration):
  pixels_per_k = (pix(+1) - pix(-1)) / 2      (signed)
  k0_pixel     = (pix(+1) + pix(-1)) / 2      (lamp-disk midpoint)
  pixel(k)     = k0_pixel + pixels_per_k * k
"""

import csv
import os
from datetime import datetime

import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def prompt_float(msg):
    while True:
        try:
            return float(input(msg).strip())
        except ValueError:
            print("  Please enter a number.")


def prompt_int(msg, minimum=1):
    while True:
        try:
            n = int(input(msg).strip())
            if n >= minimum:
                return n
        except ValueError:
            pass
        print(f"  Please enter an integer >= {minimum}.")


def main():
    k_pos1_pix = prompt_float("Pixel at k|| = +1:\n> ")
    k_neg1_pix = prompt_float("Pixel at k|| = -1:\n> ")

    pixels_per_k = (k_pos1_pix - k_neg1_pix) / 2.0
    if pixels_per_k == 0.0:
        print("[ERROR] k=+1 and k=-1 pixels are identical.")
        return
    k0_pixel = (k_pos1_pix + k_neg1_pix) / 2.0

    k_min = prompt_float("Minimum k||:\n> ")
    k_max = prompt_float("Maximum k||:\n> ")
    n_pts = prompt_int("Number of k|| points:\n> ")

    k_vals = np.linspace(k_min, k_max, n_pts) if n_pts > 1 else np.array([k_min])

    print(f"\n  {'#':>4}  {'k||':>8}  {'pixel':>8}")
    rows = []
    for i, k in enumerate(k_vals):
        pix = k0_pixel + pixels_per_k * k
        rows.append((i + 1, k, pix))
        print(f"  {i+1:>4}  {k:>+8.4f}  {pix:>8.1f}")

    stamp = datetime.now().strftime("%H_%M_%S")
    csv_path = os.path.join(SCRIPT_DIR, f"k_to_pixel_{stamp}.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["index", "k_parallel", "pixel"])
        for i, k, pix in rows:
            w.writerow([i, f"{k:.4f}", f"{pix:.1f}"])
    print(f"\n  Saved: {csv_path}")


if __name__ == "__main__":
    main()
