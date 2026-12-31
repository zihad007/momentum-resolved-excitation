# Momentum-Resolved Excitation

Menu-driven Python automation for **momentum-resolved excitation spectroscopy** on an
inverted-microscope setup with back-focal-plane (BFP) beam steering. A motorized mirror
scans the pump laser across in-plane momenta k∥ while a Princeton Instruments camera
(controlled through LightField) acquires a spectrum at every momentum point, with
closed-loop laser power stabilization at each step.

Developed at the Schuller Lab, UC Santa Barbara.

---

## How it works (physics overview)

The back focal plane of a high-NA objective is the Fourier plane of the sample: each
position in the BFP corresponds to a unique in-plane wavevector

```
k∥ = n · sin(θ_in)        (in units of k₀ = 2π/λ)
```

where n = 1.515 is the immersion index and θ_in is the angle of incidence in the glass/oil.
k∥ = ±1 is the glass–air critical angle (the edge of the lamp/diffuser disk), not the edge
of the objective pupil, which lies at k∥ = ±NA = ±1.3. Sweeps can therefore go beyond
k∥ = 1, where the excitation is evanescent in air.

Tilting a motorized mirror (Thorlabs PRMTZ8 on a KDC101 controller) translates the pump
beam across the BFP, i.e. changes the excitation angle θ_in and therefore k∥. Because the
BFP maps *linearly* to k∥, a short calibration establishes the three-way correspondence

```
CCD pixel  ↔  k∥  ↔  motor degrees
```

after which the software can command the mirror to any target k∥ and predict exactly
which pixel the beam spot will occupy on the BFP image.

### Calibration model

The calibration is stored in `calibration.json` (see [Calibration files](#calibration-files)
below) and consists of:

| Quantity | Source | Refitted in-situ? |
|---|---|---|
| `k0_pixel` | pixel of the beam at k∥ = 0 | no (trusted anchor) |
| `k_pos1_pixel`, `k_neg1_pixel` | lamp/diffuser illumination-disk edges at k∥ = ±1 | no (trusted landmarks) |
| `pixels_per_k` | `(k_pos1_pixel − k_neg1_pixel) / 2` (signed) | no (trusted) |
| `pixels_per_deg` | pixel shift for a 0.200° motor step (high-k scripts: average of a +0.200° and a −0.200° step) | **yes** |
| `k_per_deg` | `pixels_per_deg / pixels_per_k` | **yes** |
| `pixel_offset` | constant displacement of the moving-beam line from the k0 anchor (backlash + anchor error) | **yes** |
| `k2_coeff` | legacy quadratic term — **disabled** in all tools (forced to 0 whenever a calibration is loaded, and kept at 0 by every refit) | no |
| `motor_k0_deg` | motor angle at k∥ = 0 | no |

Forward model, with `x = motor_deg − motor_k0_deg` and `k_off = pixel_offset/pixels_per_k`:

```
k(x)     = k_off + k_per_deg·x
pixel(x) = k0_pixel + pixels_per_k · k(x)
```

**Why linear only.** The older quadratic refit fitted `k2_coeff` with a global `x²` model
but applied it as a gated `(x − x_edge)²` term beyond |k∥| = 0.8, so any nonzero value
added error, and the error grew with `k2_coeff`. A verification sweep over k∥ = 0 – 1.1
then showed that the mirror → k∥ mapping is linear to within the ~2 px pixel-reading
scatter: adding an `x²` or `x³` term improved the leave-one-out error by only ~0.1 px.
Every tool in this repository — both menu scripts and the standalone sweeps — therefore refits linearly and sets `k2_coeff` to 0 when it loads a
calibration. (`refit_quadratic()` is still defined in `kdc101_bfp_calibration.py` but is
no longer called.)

During a sweep, the operator can type the *actually observed* CCD pixel at each point.
Each `(motor_deg, actual_pixel)` observation feeds a free-intercept linear least-squares
refit that refines `pixels_per_deg`, `pixel_offset` and `k_per_deg` on the fly, and the
motor targets for the remaining points are re-aimed with the improved model. The trusted
lamp landmarks (`pixels_per_k`, `k0_pixel`) are **never** altered by refits.

**A fresh calibration alone is not enough.** The single 0.200° calibration step
consistently reads ~6 % low (640–665 px/deg against ~681 px/deg from sweeps, reproducible
between sweeps to 0.01 %), which is ~20 px of error at k∥ ≈ 1.1. Always follow a fresh
calibration with a verification sweep; its refit is what makes the calibration accurate.

The free intercept matters: mechanical backlash and small k∥=0 anchor errors displace the
whole pixel-vs-motor line by a constant few pixels. A fit forced through the anchor cannot
represent that displacement and instead tilts the slope, producing systematic pixel error
that grows with k∥ (apparent "overshoot" at k∥ ≈ 1). The intercept absorbs it.

---

## Hardware

| Device | Role | Interface |
|---|---|---|
| Thorlabs KDC101 + PRMTZ8 | motorized mirror — k∥ scanning | Kinesis .NET DLLs (pythonnet) |
| 3 × Thorlabs K10CR2 | GLP (Glan polarizer), HWP (half-wave plate), POL (output polarizer) | pylablib |
| Thorlabs PM100D | laser power meter | PyVISA (USB) |
| Thorlabs MFF101 | motorized flipper carrying the PM100D — Position 2 puts the meter in the beam, Position 1 clears it for acquisition | pylablib |
| Thorlabs SC30 (SC10-style controller) | mechanical beam shutter | serial (COM port) |
| Coherent Chameleon (or compatible) | tunable pump laser | serial (COM port, 19200 baud) |
| Princeton Instruments camera + spectrometer | spectrum acquisition | LightField Automation SDK (.NET) |

## Software prerequisites

- **Windows** (the .NET automation interfaces are Windows-only)
- **Python 3.8+** (a conda environment is recommended)
- [Thorlabs Kinesis](https://www.thorlabs.com/newgrouppage9.cfm?objectgroup_id=10285)
  installed at `C:\Program Files\Thorlabs\Kinesis`
- [Princeton Instruments LightField](https://www.princetoninstruments.com/products/software-family/lightfield)
  **with the Automation add-on**, installed at `C:\Program Files\Princeton Instruments\LightField`
- A VISA runtime (NI-VISA or equivalent) for the PM100D
- Python packages:

```
pip install pythonnet numpy pandas pyserial pyvisa pylablib scipy matplotlib
```

(`scipy` and `matplotlib` are needed only by `bfp_center_check.py` and
`bfp_center_check_sapphire_sub.py`.)

---

## Repository layout

| File | Purpose |
|---|---|
| `momentum_resolved_excitation.py` | **Main entry point.** Menu-driven experiment control (Options A/B below). |
| `momentum_resolved_excitation_highk.py` | High-momenta-only version of the main script: accepts only k∥ ranges inside [0.8, 1.2] or [−1.2, −0.8] and keeps its own calibration files. See [High-k-only scripts](#high-k-only-scripts). |
| `kdc101_bfp_calibration.py` | KDC101/PRMTZ8 stage control, `CalibrationData`, calibration math, in-situ refits, safety limits. Also runnable standalone (calibrate + interactive control loop). |
| `bfp_calibration.py` | Standalone BFP pixel/degree/k calibration; `calibration.json` persistence (with automatic history archiving). |
| `bfp_calibration_highk.py` | High-k counterpart of `bfp_calibration.py`: steps the mirror both ways and cross-checks the two readings; saves to `calibration_highk.json`. |
| `momentum_sweep.py` | k∥ point-list construction (minimum-motor-spacing interleaving), standalone pixel-verification sweep. |
| `momentum_sweep_highk.py` | High-k counterpart of `momentum_sweep.py`; enforces the high-k range limits. |
| `bfp_sweep.py` | Combined calibrate + sweep + recovery pass + CSV output (no LightField needed). |
| `pm100d.py` | PM100D power meter helpers (`get_power()` returns **watts**). |
| `k10cr2.py` | K10CR2 rotation stage helpers (open/home/set angle, GLP+HWP coupled moves). |
| `sc30.py` | SC30 beam-shutter helpers. |
| `mff101.py` | MFF101 flipper helpers (`open_flipper()`, `move_to_position()`, `close_flipper()`). |
| `power_convergence.py` | Bisection on the GLP angle (HWP tracks at half the delta) until the measured power reaches the target within tolerance. |
| `bfp_center_check.py` | Alignment utility: fits the BFP illumination disk in a LightField CSV image export and reports how far, and in which direction, to move it to centre it on pixel (512, 512). No hardware needed. |
| `bfp_center_check_sapphire_sub.py` | Same check for samples on sapphire: fits the full objective pupil (k∥ = ±NA) instead of the k∥ = ±1 disk. Needs `bfp_center_check.py` beside it. No hardware needed. |
| `x_walk_align.py` | Alignment utility: removes the diagonal walk of the beam across the spectrometer slit as k∥ changes, by stepping the mirror between k∥ = 0 and a high k∥ while you adjust the mirror mount. Uses the KDC101 only. |
| `k_to_pixel.py` | Converts a list of k∥ values to BFP pixels from the k∥ = ±1 disk-edge pixels; prints the table and saves it as CSV. No hardware needed. |

### Calibration files

- `calibration.json` is created at first calibration and updated after sweeps; prior
  versions are archived to `calibration_history/` before every save, and new values are
  merged onto the existing file rather than replacing it.
- Writes are **atomic** (written to a temporary file, then swapped in with `os.replace`),
  so a reader can never see a half-written file. If a `calibration*.json` is nevertheless
  unreadable, loading fails with a clear message pointing to `calibration_history/`.
- You can keep any number of calibration files in the script folder (e.g. a hand-picked
  `calibration_best.json` from a trusted run). Options A and B list every
  `calibration*.json` and let you choose; in Option B pressing Enter selects
  `calibration_best.json`. Sweeps always save to `calibration.json`, never overwriting
  `calibration_best.json`.
- The high-k scripts use a separate set: `calibration_highk.json`,
  `calibration_highk_best.json` and `calibration_history_highk/`. Each menu script lists
  only its own files, so the two sets never mix.
- None of these files should be committed; the included `.gitignore` excludes them all.

---

## Configuration

Every hardware address lives in a config block at the top of its module. **Edit these to
match your setup before running.** The two menu scripts (`momentum_resolved_excitation.py` and
`momentum_resolved_excitation_highk.py`) each have their own config block, so change shared
values in both:

| Constant | File | Default | Meaning |
|---|---|---|---|
| `MIRROR_SERIAL` | `kdc101_bfp_calibration.py` | `"27270898"` | KDC101 serial number |
| `KINESIS_PATH` | `kdc101_bfp_calibration.py` | `C:\Program Files\Thorlabs\Kinesis` | Kinesis install dir |
| `NA` / `N_MEDIUM` | `kdc101_bfp_calibration.py` | `1.3` / `1.515` | objective NA, immersion index |
| `ANGLE_LIMIT_DEG` | `kdc101_bfp_calibration.py` | `10.0` | hard safety ceiling on \|Δangle\| from k∥=0 |
| `BFP_CENTER_PIXEL` | `kdc101_bfp_calibration.py` | `512` | expected k∥=0 pixel (camera-dependent) |
| `CALIB_DELTA_DEG` | `kdc101_bfp_calibration.py` | `0.200` | motor step used during calibration |
| `CALIB_DELTA_DEG` / `STEP_ASYMMETRY_TOL` | `bfp_calibration_highk.py` | `0.200` / `0.20` | motor step applied in both directions; largest allowed fractional difference between the two pixel shifts |
| `K0_MIDPOINT_TOL_PX` | `kdc101_bfp_calibration.py` | `3.0` | max allowed k0-anchor vs. disk-midpoint disagreement before warning |
| `PIXEL_OFFSET_LIMIT_PX` | `kdc101_bfp_calibration.py` | `50.0` | refits producing a larger intercept are rejected |
| `K2_ONSET_K` | `kdc101_bfp_calibration.py` | `0.8` | onset of the legacy quadratic term — has no effect while `k2_coeff` is 0 (all tools) |
| `PIXEL_ERROR_OK_THRESHOLD_PX` | both menu scripts | `6.0` | Option A prints "damn near perfect" when the better calibration's mean pixel error is below this (does not affect what is saved) |
| `DEFAULT_TARGET` / `DEFAULT_TOL_PX` / `DEFAULT_THRESH` | `bfp_center_check.py` | `(512, 512)` / `2.0` / `0.25` | BFP-disk target centre, centring tolerance (each of x and y), disk threshold as a fraction of peak − background (also `--target`, `--tol`, `--thresh`) |
| `DEFAULT_NA` / `DEFAULT_PX_PER_K` | `bfp_center_check_sapphire_sub.py` | `1.3` / `313` | pupil-edge k∥ and pixels per unit k∥, which set the expected pupil radius (also `--na`, `--px-per-k`) |
| `K_HI_DEFAULT` / `TOL_PX` / `X_CENTRE` | `x_walk_align.py` | `1.1` / `1.0` / `512` | high k∥ test point, walk / centring tolerance (px), slit-centre x-pixel |
| `VISA_ADDRESS` | `pm100d.py` | `USB0::0x1313::0x8078::…` | PM100D VISA resource string |
| `COM_PORT` / `BAUD_RATE` | `sc30.py` | `COM7` / `115200` | SC30 shutter serial port |
| `MFF_SERIAL` | `mff101.py` | `"37011769"` | MFF101 flipper serial number |
| `PORT` / `BAUD` | both menu scripts | `COM6` / `19200` | pump laser serial port |
| `LIGHTFIELD_DIR` | both menu scripts | `C:\Program Files\Princeton Instruments\LightField` | LightField install dir |
| `TARGET_TEMP_C` / `TEMP_TOLERANCE` | both menu scripts | `−70.0` / `2.0` | required locked sensor temperature |
| `HWP_DEFAULT_DEG` / `GLP_DEFAULT_DEG` | both menu scripts | `66.0` / `75.0` | waveplate/polarizer defaults |
| `POL_P_DEG` / `POL_S_DEG` | both menu scripts | `133.0` / `43.0` | output-polarizer angles for P/S |
| `MIN_MOTOR_SPACING_DEG` | `momentum_sweep.py`, `momentum_sweep_highk.py` | `0.040` | minimum gap between consecutive motor moves |
| `HIGH_K_MIN` / `HIGH_K_MAX` | `momentum_sweep_highk.py` | `0.8` / `1.2` | \|k∥\| limits accepted by the high-k scripts |

---

## Usage

```
python momentum_resolved_excitation.py
```

A menu appears:

```
  A — Mirror calibration
  B — Momentum-resolved excitation sweep
  Q — Quit
```

### Option A — Mirror calibration

Establishes (or refines) the pixel ↔ k∥ ↔ motor-degree mapping. Run this first, and again
whenever the optical alignment changes.

1. You are first asked whether to run a fresh calibration from scratch. If not, the
   `calibration*.json` files in the script folder are listed and you pick one (corrupt
   calibrations — ones implying more motor travel to k∥=1 than the safety limit — are
   flagged with a warning).
2. If you chose a fresh calibration (or no file exists), a 2-step interactive calibration runs:
   - **Lamp + diffuser:** with the BFP imaged, enter the pixels of the illumination-disk
     edges at k∥ = +1 and k∥ = −1.
   - **Laser at k∥ = 0:** center the beam, enter its pixel (the software warns if it is
     more than `K0_MIDPOINT_TOL_PX` from the disk midpoint — re-center and re-enter, or
     knowingly accept the offset), then the mirror moves +0.200° and you enter the shifted
     pixel.
3. Optionally run a **pixel verification sweep** (recommended after every fresh
   calibration). The mirror visits N k∥ points. At each one the motor position is read
   back and you are asked for:
   - the **x-pixel** of the spot (across the slit) — optional, logged only, never fitted;
   - the observed **pixel along the k∥ direction** — used to refine the calibration in-situ.

   Results are written to a timestamped `mirror_calibration_*.csv` with the columns
   `target_k_parallel`, `predicted_k_parallel`, `predicted_pixel`, `actual_pixel`,
   `motor_deg`, `motor_k0_deg`, `motor_offset_deg`, `actual_x_pixel`. If x-pixels were
   entered, an **x walk-off summary** is printed after the sweep: x at k∥ = 0 and at the
   highest k∥, the slope in px per unit k∥, and the scan-line rotation angle relative to
   the slit (see [`x_walk_align.py`](#x_walk_alignpy--slit-walk-off-alignment)).
4. **Which calibration is saved:** both the starting and the refined calibration are scored
   against the logged `(motor_deg, actual_pixel)` pairs, and both mean / max errors are
   printed. The refined one is saved to `calibration.json` (previous version archived) only
   if it fits better; otherwise the starting calibration is kept. (The sweep's own
   predicted-vs-actual error is *not* used for this decision: the in-situ refits re-aim
   later points, which hides how far off the starting calibration really is.)

### Option B — Momentum-resolved excitation sweep

The full automated experiment. Sequence:

1. You choose which calibration file to load (the list of `calibration*.json` files is
   shown; Enter selects `calibration_best.json`).
2. The mirror stage homes to 0° and you confirm the beam is centered in k-space.
3. A pre-run checklist is shown (LightField closed, ND filters, slit, dichroic).
4. Hardware is brought up in order, aborting with a clear message on any failure:
   SC30 shutter (closed) → PM100D (test reading) → MFF101 flipper (Position 1) →
   laser shutter (closed) → LightField in background
   (sensor must be **Locked at −70 °C**) → output folder (you type a name; a timestamp is
   appended, blank = default name) → excitation polarization label (P/S — set by hand in
   the excitation path and typed in for the log) →
   saved-experiment selection and `Load()` → integration time → K10CR2 discovery,
   naming (GLP/HWP/POL), homing, and starting angles → output polarization (P/S).
5. You enter targets: wavelength (nm), power (mW), power tolerance (mW), then the
   momentum grid: N points over [k_min, k_max]. Points are interleaved so consecutive
   motor moves are never smaller than `MIN_MOTOR_SPACING_DEG` (avoids overlapping k∥
   points), and every target is checked against `ANGLE_LIMIT_DEG` before starting.
6. Optional **alignment mode**: pause every M points (default 2) to check laser focus —
   the sweep enables the laser's alignment mode, closes the beam shutter, and waits for
   Enter before resuming.
7. The laser tunes to the target wavelength (with a confirmation/resend poll loop), the
   MFF101 flips to Position 2 (power meter in the beam), then for each k∥ point:
   flipper to Position 2 (after the first point) → laser shutter opens → 4 s settle →
   power read → if outside tolerance, `converge_power()` bisects the GLP angle (HWP
   tracking) until the target is met → mirror moves to the point's k∥ → power read at
   that momentum (this value is logged) → flipper to Position 1 → 0.5 s wait → SC30 opens →
   LightField acquires one frame → SC30 closes → laser shutter closes.
8. Frames are named `k{index}_{k∥:+.4f}_{wavelength}nm…`, zero-padded by *ascending k∥*
   so files sort in momentum order regardless of visit order. The k∥ in the filename is
   the value inferred from the settled motor position (forward model), not just the
   commanded target.
9. **Shutdown always runs** (`try/finally`, including on Ctrl-C): mirror returns to
   k∥ = 0, LightField is disposed, laser and beam shutters close, optional GLP/HWP reset
   to defaults, K10CR2 stages close, PM100D closes, MFF101 closes, optional laser standby
   (700 nm → 10 s → `L=0`), and a CSV log of all points (k∥ target, k∥ from motor,
   wavelength, power, angles, excitation polarization `input_pol_label`, output-polarizer
   setting `output_pol_label`, integration time, file path) sorted by k∥ is saved.

### High-k-only scripts

```
python momentum_resolved_excitation_highk.py
```

Same menu and same Option A / Option B sequences as the main script, for work around and
beyond the critical angle (k∥ = 1). The differences:

- **Range limit.** Every sweep range must lie entirely inside [0.8, 1.2] or [−1.2, −0.8];
  anything else is rejected at the prompt. In-situ refits therefore only use high-k points.
- **Separate calibration files.** `calibration_highk.json` is read and written instead of
  `calibration.json`, and Enter in the Option B picker selects `calibration_highk_best.json`.
- **Two-sided fresh calibration.** The mirror steps +0.200° *and* −0.200° from k∥ = 0, and
  you enter the pixel each time. The slope is the average of the two steps. The readings are
  rejected, with an offer to repeat, if either step gives no shift, if both land on the same
  side of k∥ = 0, or if the two shifts differ by more than 20 %. These cases point to a
  reflection, a stale camera frame or a typing error, which a single step cannot reveal.
  If the beam moves opposite to the saved `calibration_highk.json`, you must confirm the new
  direction before it is accepted.

As with the main script, follow a fresh calibration with a verification sweep.

`bfp_calibration_highk.py` (calibration only) and `momentum_sweep_highk.py` (verification
sweep without LightField) can also be run directly.

### Standalone modules

`kdc101_bfp_calibration.py`, `bfp_calibration.py`, `momentum_sweep.py`, and
`bfp_sweep.py` each have their own `main()` and can be run directly for calibration or
sweep work without the full experiment stack. In particular, `bfp_sweep.py` is a
calibration + pixel-verification sweep **without LightField** (it used to be menu
Option C): it loads or creates a calibration, sweeps the requested k∥ points while you
report observed pixels, refits in-situ, offers a recovery pass for any skipped points,
saves the updated calibration and a timestamped CSV, and can loop for multiple rounds.

### Alignment utilities

#### `bfp_center_check.py` — BFP centring check

```
python bfp_center_check.py                 # pick a CSV from a list (Enter = newest)
python bfp_center_check.py "bfp-1.csv"     # or give the file directly
```

Takes a LightField CSV export of the BFP image (lamp + diffuser, objective BFP imaged),
fits the illumination disk, and reports its centre and radius against the target pixel
(512, 512). It prints whether the disk is **CENTERED** (|dx| and |dy| each within
`--tol`, default 2 px) or how many pixels to move it, and in which direction. It also
prints the ±x and ±y disk-edge pixels on the row and column through the fitted centre.

How the fit works: Gaussian smoothing → threshold at
`background + thresh·(peak − background)` → largest connected region, holes filled →
least-squares (Kasa) circle fit to its boundary. The fit is repeated at thresholds
0.15 / 0.25 / 0.35 as a stability check; a large spread means the disk edge is soft or
unevenly lit. A PNG of the image with the fitted circle, centre and edge points is always
saved next to the CSV as `<csv>_bfp_center.png` (`--no-plot` skips it). Options:
`--target X Y`, `--tol`, `--thresh`, `--one-based` (report 1-based pixel indices).

#### `bfp_center_check_sapphire_sub.py` — BFP centring check on sapphire

```
python bfp_center_check_sapphire_sub.py                # pick a CSV from the current folder
python bfp_center_check_sapphire_sub.py "bfp-1.csv"
```

On sapphire the lamp light fills the whole objective pupil, so this script centres on the
pupil edge at k∥ = ±NA (±1.3) instead of the k∥ = ±1 disk. It finds the edge along 360 rays,
ignores arcs that are vignetted, and reports the pupil centre, its offset from the target
and the direction to move it. If the k∥ = ±1 disk is visible inside the pupil, its centre is
reported as an independent check. An overlay is saved as `<csv>_bfp_center_sapphire.png`.
Images that show only the k∥ = ±1 disk (glass) are rejected; use `bfp_center_check.py` for
those. Without an argument, CSVs are listed from the folder you run the script *from*.
Options: `--target X Y`, `--tol`, `--na`, `--px-per-k`, `--one-based`, `--no-plot`.

**When calibrating on sapphire,** Option A still needs the k∥ = ±1 pixels. Enter the
y-values from the script's `Implied k|| = +/-1` line, not the pupil edges; using the pupil
edges would make every k∥ wrong by 30 %.

#### `k_to_pixel.py` — k∥ to pixel table

```
python k_to_pixel.py
```

Enter the pixels at k∥ = +1 and −1, a k∥ range and the number of points. The script prints
the expected BFP pixel for each k∥ and saves the table as `k_to_pixel_HH_MM_SS.csv`. It takes
k∥ = 0 as the midpoint of the two edges and does not read a calibration file, so
`pixel_offset` is not included.

#### `x_walk_align.py` — slit walk-off alignment

With a two-mirror periscope feeding the back port, a small tilt of the motorized mirror
relative to its scan axis makes the beam walk *across* the slit (x) as it scans in k∥
(e.g. x = 512 at k∥ = 0 → 503 at k∥ = 1.1, a ~1.4° rotation of the scan line). The walk is
linear in k∥ and is removed by hand with the motorized mirror mount's x-tilt adjuster.

```
python x_walk_align.py                     # uses calibration.json
python x_walk_align.py calibration_best.json
```

Each round:

1. The mirror moves to k∥ = 0. Re-centre the spot with the **fixed** mirror (x = 512,
   y = k∥ = 0 pixel) and type its x-pixel.
2. The mirror moves to the high k∥ (default 1.1). Type the x-pixel without touching anything.
3. The script prints the walk (x_high − x_0) and the scan-line rotation. From the second
   round on, it reports whether the last adjustment helped or made things worse, and
   whether you overshot.
4. Adjust the x-tilt adjuster of the motorized mirror's mount by a small amount and type
   the turns applied (`+` = clockwise viewed from behind the knob; fractions such as
   `1/32` or `-1/64` are accepted). The walk-per-turn rate is fitted over **all** rounds,
   so very small steps work; once the total change is above the reading noise, the script
   prints how many turns (and knob degrees) are still needed.

When the walk is within `TOL_PX` (1 px) the script reports **ALIGNED** and offers to
finish. It then returns the mirror to k∥ = 0 and asks for the spot's x and y until it is
centred (within 1 px of x = 512 and the k∥ = 0 pixel); the spot is re-centred with the
fixed mirror only. The mirror is always parked at k∥ = 0 and the stage disconnected on
exit, including after an error or Ctrl-C. **Re-run Option A (fresh calibration +
verification sweep, with x-pixels) afterwards**, because the adjustment changes
`pixels_per_deg` slightly.

`x_walk_align.py` only checks the two ends of the range. To see the full x-vs-k∥ curve,
enter x-pixels during the Option A verification sweep. A non-linear x curve (for example
a step on the first move away from k∥ = 0 that then relaxes) points to mechanical
settling of the mount after adjustment or to direction reversal of the motor, not to
alignment geometry. Let the mount settle (~20–30 min) and repeat the sweep before
adjusting further.

---

## Data-quality guards

Bad pixel entries are the main way a calibration gets corrupted, so every in-situ refit
is defended:

- **Direction check** — an observation whose pixel moved opposite to the calibrated
  direction is rejected (frozen LightField frame / mis-read).
- **Magnitude check** — a pixel shift under 2 % of the expected amount is rejected.
- **Physicality check** — a refit is discarded if the new `k_per_deg` would require more
  than `ANGLE_LIMIT_DEG` of travel to reach k∥ = 1, or if `|pixel_offset|` exceeds
  `PIXEL_OFFSET_LIMIT_PX`.
- **Hard motor limit** — `move_stage()` refuses any move beyond `ANGLE_LIMIT_DEG` from
  the k∥ = 0 reference; sweeps log and skip such points instead of crashing.
- **Anchor consistency** — at calibration time, the k∥ = 0 pixel is checked against the
  lamp-disk midpoint (see `check_k0_midpoint`).

## Simulation mode

If the Kinesis DLLs are not found, `kdc101_bfp_calibration.py` falls back to a software
stub (`_SimStage`) so the mirror-calibration logic can be exercised on any machine with
no hardware attached. The full Option B additionally requires LightField and the other
instruments and will not run in simulation.

## Troubleshooting

- **`Could not create KCubeDCServo`** — wrong `MIRROR_SERIAL`, the device is open in the
  Kinesis GUI (close it), or USB is disconnected.
- **Sensor not locked** — wait for the camera to reach −70 °C before Option B.
- **Laser ignores the first wavelength command** — expected; the code primes the serial
  connection with a read first and re-sends inside a confirmation poll loop.
- **Calibration flagged corrupt** (`k_per_deg` near zero) — a bad pixel entry slipped
  through in an old session. Run Option A, answer `y` to "run a fresh calibration from
  scratch", or restore a recent file from `calibration_history/`.
- **`... is corrupt (Expecting value ...)` when loading a calibration** — the JSON file is
  damaged (e.g. from an interrupted write in an older version). Restore the latest file
  from `calibration_history/` or calibrate fresh.
- **`MFF101 did not reach position N`** — flipper timeout (2 s). Check the USB connection,
  the `MFF_SERIAL` value, and that the flipper isn't open in another program (Kinesis GUI).
- **`pkg_resources is deprecated` warning** — comes from `pylablib`, not this code; it is
  filtered in `k10cr2.py` and `mff101.py`. If a future setuptools (≥ 81) removes
  `pkg_resources` and `pylablib` fails to import, pin `setuptools<81`.
- **Predictions systematically off by a constant number of pixels at high k∥** — the
  k∥ = 0 anchor disagrees with the lamp-disk midpoint or backlash is shifting the moving
  beam; provide observed pixels during a sweep so the free-intercept refit can absorb it,
  and heed the midpoint warning during calibration.
- **Predictions off by ~10–20 px at high k∥ right after a fresh calibration** — expected;
  the single 0.200° step reads the slope ~6 % low. Run the verification sweep and let it
  save the refit (see [Calibration model](#calibration-model)).
- **`[NOTE] k2_coeff = … in this file is ignored`** — the calibration was saved by an older
  version with the quadratic term. It is used linearly, but its `pixel_offset` and
  `k_per_deg` were fitted together with `k2_coeff`; run an Option A verification sweep to
  refit them.
- **Beam lands on the wrong side of the BFP** — a calibration step was probably read from
  the wrong spot (a reflection or a stale frame), or the optical path has changed. Run a
  fresh calibration; the high-k version checks both step directions. If a spot looks
  suspicious, block the beam and see which spot disappears.
- **`[REJECTED] ... is not entirely within ...`** — the high-k scripts only accept ranges
  inside [0.8, 1.2] or [−1.2, −0.8]. Use `momentum_resolved_excitation.py` for anything else.
- **Beam walks across the slit (x) as k∥ changes** — the motorized mirror is tilted
  relative to its scan axis. Enter x-pixels in an Option A sweep to measure it, then
  correct it with `x_walk_align.py`.

## Publishing notes

Calibration files (`calibration*.json`, `calibration_history*/`), CSV logs, BFP overlay
images and acquisition output folders are machine- and session-specific and are excluded by
the included `.gitignore`.

## License

Released under the [MIT License](LICENSE).
