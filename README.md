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
k∥ = sin(θ_in) / NA        (normalized: k∥ = ±1 at the NA edge)
```

Tilting a motorized mirror (Thorlabs PRMTZ8 on a KDC101 controller) translates the pump
beam across the BFP, i.e. changes the excitation angle θ_in and therefore k∥. Because the
BFP maps *linearly* to k∥, a short calibration establishes the three-way correspondence

```
CCD pixel  ↔  k∥  ↔  motor degrees
```

after which the software can command the mirror to any target k∥ and predict exactly
which pixel the beam spot will occupy on the BFP image.

### Calibration model

The calibration is stored in `calibration.json` and consists of:

| Quantity | Source | Refitted in-situ? |
|---|---|---|
| `k0_pixel` | pixel of the beam at k∥ = 0 | no (trusted anchor) |
| `k_pos1_pixel`, `k_neg1_pixel` | lamp/diffuser illumination-disk edges at k∥ = ±1 | no (trusted landmarks) |
| `pixels_per_k` | `(k_pos1_pixel − k_neg1_pixel) / 2` (signed) | no (trusted) |
| `pixels_per_deg` | pixel shift for a 0.200° motor step | **yes** |
| `k_per_deg` | `pixels_per_deg / pixels_per_k` | **yes** |
| `pixel_offset` | constant displacement of the moving-beam line from the k0 anchor (backlash + anchor error) | **yes** |
| `k2_coeff` | quadratic correction term | **yes** (4+ observations) |
| `motor_k0_deg` | motor angle at k∥ = 0 | no |

Full forward model, with `x = motor_deg − motor_k0_deg`:

```
k(x)     = pixel_offset/pixels_per_k + k_per_deg·x + k2_coeff·x²
pixel(x) = k0_pixel + pixels_per_k · k(x)
```

During any sweep, the operator can type the *actually observed* CCD pixel at each point.
Each `(motor_deg, actual_pixel)` observation feeds a least-squares refit
(free-intercept linear for 1–3 points, free-intercept quadratic for 4+) that refines
`pixels_per_deg`, `pixel_offset`, `k_per_deg`, and `k2_coeff` on the fly, and the motor
targets for the remaining points are re-aimed with the improved model. The trusted lamp
landmarks (`pixels_per_k`, `k0_pixel`) are **never** altered by refits.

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
pip install pythonnet numpy pandas pyserial pyvisa pylablib
```

---

## Repository layout

| File | Purpose |
|---|---|
| `momentum_resolved_excitation.py` | **Main entry point.** Menu-driven experiment control (Options A/B/C below). |
| `kdc101_bfp_calibration.py` | KDC101/PRMTZ8 stage control, `CalibrationData`, calibration math, in-situ refits, safety limits. Also runnable standalone (calibrate + interactive control loop). |
| `bfp_calibration.py` | Standalone BFP pixel/degree/k calibration; `calibration.json` persistence (with automatic history archiving). |
| `momentum_sweep.py` | k∥ point-list construction (minimum-motor-spacing interleaving), standalone pixel-verification sweep. |
| `bfp_sweep.py` | Combined calibrate + sweep + recovery pass + CSV output (no LightField needed). |
| `pm100d.py` | PM100D power meter helpers (`get_power()` returns **watts**). |
| `k10cr2.py` | K10CR2 rotation stage helpers (open/home/set angle, GLP+HWP coupled moves). |
| `sc30.py` | SC30 beam-shutter helpers. |
| `power_convergence.py` | Bisection on the GLP angle (HWP tracks at half the delta) until the measured power reaches the target within tolerance. |

`calibration.json` is created at first calibration and updated after every sweep; prior
versions are archived to `calibration_history/`. Neither should be committed — see
`.gitignore`.

---

## Configuration

Every hardware address lives in a config block at the top of its module. **Edit these to
match your setup before running:**

| Constant | File | Default | Meaning |
|---|---|---|---|
| `MIRROR_SERIAL` | `kdc101_bfp_calibration.py` | `"27270898"` | KDC101 serial number |
| `KINESIS_PATH` | `kdc101_bfp_calibration.py` | `C:\Program Files\Thorlabs\Kinesis` | Kinesis install dir |
| `NA` / `N_MEDIUM` | `kdc101_bfp_calibration.py` | `1.3` / `1.515` | objective NA, immersion index |
| `ANGLE_LIMIT_DEG` | `kdc101_bfp_calibration.py` | `10.0` | hard safety ceiling on \|Δangle\| from k∥=0 |
| `BFP_CENTER_PIXEL` | `kdc101_bfp_calibration.py` | `512` | expected k∥=0 pixel (camera-dependent) |
| `CALIB_DELTA_DEG` | `kdc101_bfp_calibration.py` | `0.200` | motor step used during calibration |
| `K0_MIDPOINT_TOL_PX` | `kdc101_bfp_calibration.py` | `3.0` | max allowed k0-anchor vs. disk-midpoint disagreement before warning |
| `PIXEL_OFFSET_LIMIT_PX` | `kdc101_bfp_calibration.py` | `50.0` | refits producing a larger intercept are rejected |
| `VISA_ADDRESS` | `pm100d.py` | `USB0::0x1313::0x8078::…` | PM100D VISA resource string |
| `COM_PORT` / `BAUD_RATE` | `sc30.py` | `COM7` / `115200` | SC30 shutter serial port |
| `PORT` / `BAUD` | `momentum_resolved_excitation.py` | `COM6` / `19200` | pump laser serial port |
| `LIGHTFIELD_DIR` | `momentum_resolved_excitation.py` | `C:\Program Files\Princeton Instruments\LightField` | LightField install dir |
| `TARGET_TEMP_C` / `TEMP_TOLERANCE` | `momentum_resolved_excitation.py` | `−70.0` / `2.0` | required locked sensor temperature |
| `HWP_DEFAULT_DEG` / `GLP_DEFAULT_DEG` | `momentum_resolved_excitation.py` | `6.0` / `86.0` | waveplate/polarizer defaults |
| `POL_P_DEG` / `POL_S_DEG` | `momentum_resolved_excitation.py` | `112.0` / `22.0` | output-polarizer angles for P/S |
| `MIN_MOTOR_SPACING_DEG` | `momentum_sweep.py` | `0.040` | minimum gap between consecutive motor moves |

---

## Usage

```
python momentum_resolved_excitation.py
```

A menu appears:

```
  A — Mirror calibration
  B — Momentum-resolved excitation sweep
  C — BFP sweep (pixel verification, no LightField)
  Q — Quit
```

### Option A — Mirror calibration

Establishes (or refines) the pixel ↔ k∥ ↔ motor-degree mapping. Run this first, and again
whenever the optical alignment changes.

1. If a `calibration.json` exists you can import it (corrupt calibrations — ones implying
   more motor travel to k∥=1 than the safety limit — are flagged with a warning).
2. Otherwise a fresh 2-step interactive calibration runs:
   - **Lamp + diffuser:** with the BFP imaged, enter the pixels of the illumination-disk
     edges at k∥ = +1 and k∥ = −1.
   - **Laser at k∥ = 0:** center the beam, enter its pixel (the software warns if it is
     more than `K0_MIDPOINT_TOL_PX` from the disk midpoint — re-center and re-enter, or
     knowingly accept the offset), then the mirror moves +0.200° and you enter the shifted
     pixel.
3. Optionally run a **pixel verification sweep**: the mirror visits N k∥ points, you type
   the observed pixel at each, and the calibration is refined in-situ. Results are written
   to a timestamped `mirror_calibration_*.csv`.
4. The refined calibration is saved to `calibration.json` (previous version archived).

### Option B — Momentum-resolved excitation sweep

The full automated experiment. Sequence:

1. The mirror stage homes to 0° and you confirm the beam is centered in k-space.
2. A pre-run checklist is shown (LightField closed, ND filters, slit, dichroic).
3. Hardware is brought up in order, aborting with a clear message on any failure:
   SC30 shutter (closed) → PM100D (test reading) → LightField in background
   (sensor must be **Locked at −70 °C**) → output folder (your label + timestamp) →
   saved-experiment selection and `Load()` → integration time → K10CR2 discovery,
   naming (GLP/HWP/POL), homing, and starting angles → output polarization (P/S).
4. You enter targets: wavelength (nm), power (mW), power tolerance (mW), then the
   momentum grid: N points over [k_min, k_max]. Points are interleaved so consecutive
   motor moves are never smaller than `MIN_MOTOR_SPACING_DEG` (avoids overlapping k∥
   points), and every target is checked against `ANGLE_LIMIT_DEG` before starting.
5. Optional **alignment mode**: pause every M points (default 2) to check laser focus —
   the sweep enables the laser's alignment mode, closes the beam shutter, and waits for
   Enter before resuming.
6. The laser tunes to the target wavelength (with a confirmation/resend poll loop), then
   for each k∥ point:
   laser shutter opens → 4 s settle → power read → if outside tolerance,
   `converge_power()` bisects the GLP angle (HWP tracking) until the target is met →
   mirror moves to the point's k∥ → SC30 opens → power read (this value is logged) →
   LightField acquires one frame → SC30 closes → laser shutter closes.
7. Frames are named `k{index}_{k∥:+.4f}_{wavelength}nm…`, zero-padded by *ascending k∥*
   so files sort in momentum order regardless of visit order. The k∥ in the filename is
   the value inferred from the settled motor position (forward model), not just the
   commanded target.
8. **Shutdown always runs** (`try/finally`, including on Ctrl-C): mirror returns to
   k∥ = 0, LightField is disposed, laser and beam shutters close, optional GLP/HWP reset
   to defaults, K10CR2 stages close, PM100D closes, optional laser standby
   (700 nm → 10 s → `L=0`), and a CSV log of all points (k∥ target, k∥ from motor,
   wavelength, power, angles, integration time, file path) sorted by k∥ is saved.

### Option C — BFP sweep

Calibration + pixel-verification sweep **without LightField** — useful for testing the
mirror mapping on its own. Loads or creates a calibration, sweeps the requested k∥
points while you report observed pixels, refits in-situ, offers a recovery pass for any
skipped points, saves the updated calibration and a timestamped CSV, and can loop for
multiple rounds.

### Standalone modules

`kdc101_bfp_calibration.py`, `bfp_calibration.py`, `momentum_sweep.py`, and
`bfp_sweep.py` each have their own `main()` and can be run directly for calibration or
sweep work without the full experiment stack.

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
  through in an old session. Run Option A, decline the import, and calibrate fresh.
- **Predictions systematically off by a constant number of pixels at high k∥** — the
  k∥ = 0 anchor disagrees with the lamp-disk midpoint or backlash is shifting the moving
  beam; provide observed pixels during a sweep so the free-intercept refit can absorb it,
  and heed the midpoint warning during calibration.

## Publishing notes

`calibration.json`, `calibration_history/`, sweep CSVs, and acquisition output folders
are machine- and session-specific and are excluded by the included `.gitignore`.

## License

Released under the [MIT License](LICENSE).
