#!/usr/bin/env python3
"""
kdc101_bfp_calibration.py

Standalone calibration and control script for a Thorlabs KDC101-driven
PRMTZ8 rotation stage, based on back-focal-plane (BFP) image landmarks.

Physical context
----------------
A motorized mirror (PRMTZ8 on KDC101) steers the pump beam angle.
The objective back focal plane maps each in-plane wavevector k_|| to a
unique pixel on the CCD.  Because the BFP is the Fourier plane of the
objective, pixel position maps LINEARLY to k_||:

    k_|| = n * sin(θ_in)       (in units of k0 = 2π/λ; n = immersion index,
                                θ_in = angle in the glass/oil; k_|| = ±1 is the
                                glass-air critical angle, k_|| = ±NA the pupil edge)

Four calibration steps establish the complete three-way correspondence:

    pixel  <-->  k_||  <-->  motor degrees

Workflow
--------
1. Run:  python kdc101_bfp_calibration.py
2. Follow the on-screen prompts to calibrate.
3. Enter target motor angles in the interactive control loop.
"""

import sys
import time
from dataclasses import dataclass

import numpy as np

# =============================================================================

#  HARDWARE / EXPERIMENT CONFIGURATION  —  edit this block before running
# =============================================================================

KINESIS_PATH     = r"C:\Program Files\Thorlabs\Kinesis"   # Kinesis install dir
MIRROR_SERIAL    = "27270898"   # Serial number on the KDC101 unit
HOME_ON_CONNECT  = True         # True → home stage on connect; False → skip
BFP_CENTER_PIXEL = 512          # Expected CCD pixel for k_|| = 0 (BFP centre)
CALIB_DELTA_DEG  = 0.200        # Motor step used in Step 4 calibration (degrees)
ANGLE_LIMIT_DEG  = 10.0         # |Δangle from k=0| hard safety ceiling (degrees)
K0_MIDPOINT_TOL_PX = 3.0        # max |k0_pixel − lamp-disk midpoint| before warning (px)
PIXEL_OFFSET_LIMIT_PX = 50.0    # |pixel_offset| above this → refit considered corrupt (px)
K2_ONSET_K       = 0.8          # |k_|| below which the k2_coeff quadratic term is disabled
NA               = 1.3          # Objective numerical aperture
N_MEDIUM         = 1.515        # Refractive index of immersion medium (1.515 oil, 1.33 water, 1.0 air)
POLLING_MS       = 250          # Kinesis polling interval (ms)
TIMEOUT_MS       = 60_000       # Kinesis move timeout (ms)

# =============================================================================
#  Load Thorlabs Kinesis .NET DLLs via pythonnet (clr)
#  Falls back to a simulation stub so the script is testable without hardware.
# =============================================================================

sys.path.insert(0, KINESIS_PATH)

_KINESIS_AVAILABLE = False
try:
    import clr                          # pip install pythonnet
    from System import Decimal
    clr.AddReference(KINESIS_PATH + r"\Thorlabs.MotionControl.DeviceManagerCLI.dll")
    clr.AddReference(KINESIS_PATH + r"\Thorlabs.MotionControl.GenericMotorCLI.dll")
    clr.AddReference(KINESIS_PATH + r"\Thorlabs.MotionControl.KCube.DCServoCLI.dll")
    from Thorlabs.MotionControl.DeviceManagerCLI import DeviceManagerCLI, DeviceConfiguration
    from Thorlabs.MotionControl.KCube.DCServoCLI import KCubeDCServo
    _KINESIS_AVAILABLE = True
except ImportError as _e:
    print(f"[WARNING] Kinesis DLLs not found ({_e}).")
    print("          Running in SIMULATION mode — no hardware will move.\n")


# =============================================================================
#  DATA STRUCTURE
# =============================================================================

@dataclass
class CalibrationData:
    """
    All quantities needed to convert between CCD pixels, k_||, and motor degrees.

    Attributes
    ----------
    k0_pixel       : CCD pixel at k_|| = 0 (beam centre at calibration time)
    k_pos1_pixel   : CCD pixel at k_|| = +1
    k_neg1_pixel   : CCD pixel at k_|| = -1
    pixels_per_k   : pixels / k_unit  (signed; from lamp/diffuser, never refitted)
    pixels_per_deg : pixels / motor-degree at x=0  (signed; = k_per_deg * pixels_per_k)
    k_per_deg      : linear k/motor-degree term  (a1 in quadratic model)
    motor_k0_deg   : Motor position (°) when beam was centred at k_|| = 0
    k2_coeff       : quadratic correction, active only once |k_||| >= K2_ONSET_K
                     (0.0 = pure linear model everywhere). See k_from_motor() /
                     motor_for_k() for the piecewise onset model.
    pixel_offset   : constant pixel shift of the MOVING beam relative to the
                     k0_pixel anchor (px).  Absorbs backlash on the sweep
                     approach direction and small k0-anchor error, which an
                     origin-forced fit would otherwise smear into the slope.

    Full forward model (x = motor_deg - motor_k0_deg, k_off = pixel_offset/pixels_per_k):

        |k_lin(x)| < K2_ONSET_K :  k(x) = k_off + k_per_deg*x                       (pure linear)
        |k_lin(x)| >= K2_ONSET_K:  k(x) = k_off + k_per_deg*x + k2_coeff*(x - x_edge)²

    where k_lin(x) = k_off + k_per_deg*x is the linear-only prediction, and x_edge is
    the motor offset at which k_lin(x_edge) = ±K2_ONSET_K (whichever side x is beyond).
    Referencing the quadratic term to x_edge keeps the model continuous in both value
    and slope at the onset, so k2_coeff reshapes only the high-|k| tails and never
    perturbs predictions below K2_ONSET_K.  See _k2_onset_edges().

        pixel(x) = k0_pixel + pixels_per_k * k(x)
    """
    k0_pixel: float
    k_pos1_pixel: float
    k_neg1_pixel: float
    pixels_per_k: float
    pixels_per_deg: float
    k_per_deg: float
    motor_k0_deg: float
    k2_coeff: float = 0.0
    pixel_offset: float = 0.0


# =============================================================================
#  SIMULATION STUB  (used when Kinesis DLLs are absent)
# =============================================================================

class _SimStage:
    """Minimal software stub that mimics the KCubeDCServo interface."""
    _pos: float = 0.0

    def Home(self, timeout):
        self._pos = 0.0
        print("[SIM] Homed to 0.000°.")

    def MoveTo(self, angle, timeout):
        self._pos = float(str(angle))
        print(f"[SIM] Moved to {self._pos:.3f}°.")

    def StopPolling(self): pass
    def Disconnect(self): pass

    @property
    def Position(self):
        return self._pos


# =============================================================================
#  HARDWARE HELPERS
# =============================================================================

def connect_stage():
    """
    Connect to the KDC101 / PRMTZ8 and return the device handle.

    Raises
    ------
    RuntimeError
        If the device cannot be created (wrong serial number, Kinesis GUI open,
        USB disconnected, etc.).
    """
    if not _KINESIS_AVAILABLE:
        print("[SIM] connect_stage() → returning simulation stub.")
        stub = _SimStage()
        if HOME_ON_CONNECT:
            stub.Home(TIMEOUT_MS)
        return stub

    print("Building Kinesis device list...")
    DeviceManagerCLI.BuildDeviceList()

    try:
        device = KCubeDCServo.CreateKCubeDCServo(MIRROR_SERIAL)
    except Exception as exc:
        raise RuntimeError(
            f"Could not create KCubeDCServo for S/N {MIRROR_SERIAL}.\n"
            "  Check: correct serial number, device is NOT open in the Kinesis GUI,\n"
            f"  and the USB cable is connected.\n  Original error: {exc}"
        ) from exc

    print(f"Connecting to KDC101 (S/N {MIRROR_SERIAL})...")
    device.Connect(MIRROR_SERIAL)

    if not device.IsSettingsInitialized():
        device.WaitForSettingsInitialized(10_000)

    device.StartPolling(POLLING_MS)
    time.sleep(0.5)
    device.EnableDevice()
    time.sleep(0.5)
    device.LoadMotorConfiguration(
        MIRROR_SERIAL,
        DeviceConfiguration.DeviceSettingsUseOptionType.UseDeviceSettings,
    )

    print("KDC101 connected.")

    if HOME_ON_CONNECT:
        print("Homing stage (this may take ~30 s)...")
        device.Home(TIMEOUT_MS)
        device.MoveTo(Decimal(0.0), TIMEOUT_MS)
        print("Homing complete.  Stage at 0.000°.")

    return device


def disconnect_stage(device) -> None:
    """Stop polling and cleanly disconnect from the KDC101."""
    device.StopPolling()
    device.Disconnect()
    print("Stage disconnected.")


def _get_position(device) -> float:
    """Return the current motor angle as a Python float (degrees)."""
    return float(str(device.Position))


def _unwrap_angle(angle_deg: float, reference_deg: float) -> float:
    """
    Shift angle_deg by whole turns so it lands within ±180° of reference_deg.

    The KDC101 firmware reports rotation-stage positions in [0, 360), and
    _raw_move_to() maps negative commands into that range (-0.5° → 359.5°).
    The calibration math, however, works in a CONTINUOUS coordinate centred on
    motor_k0_deg, where a small negative move must read back as a small negative
    offset — not ~359°.  Differencing a wrapped 359.5° against motor_k0_deg = 0
    yields a huge bogus x and collapses pixels_per_deg / k_per_deg toward zero.
    This collapses the wrap so the offset is physically meaningful.
    """
    return reference_deg + ((angle_deg - reference_deg + 180.0) % 360.0) - 180.0


def read_motor_position(device, cal: "CalibrationData") -> float:
    """
    Current motor position (degrees), unwrapped to the continuous branch
    nearest cal.motor_k0_deg so it can be differenced against motor_k0_deg
    directly in the calibration / refit math.

    Use this — never the raw _get_position() — wherever a read-back position
    feeds an observation (motor_deg, actual_pixel) for refitting.
    """
    return _unwrap_angle(_get_position(device), cal.motor_k0_deg)


def _raw_move_to(device, angle_deg: float) -> None:
    """
    Execute an absolute move to `angle_deg`.

    Accepts angles in [-360, 360].  Negative values are mapped to
    [0, 360) because the Kinesis firmware requires non-negative positions.

    Raises
    ------
    ValueError  if the angle is outside the [-360, 360] hardware range.
    """
    if not -360.0 <= angle_deg <= 360.0:
        raise ValueError(
            f"Angle {angle_deg:.3f}° is outside the hardware range [-360, 360]."
        )
    if angle_deg < 0.0:
        angle_deg += 360.0

    if _KINESIS_AVAILABLE:
        device.MoveTo(Decimal(angle_deg), TIMEOUT_MS)
    else:
        device.MoveTo(angle_deg, TIMEOUT_MS)


# =============================================================================
#  INPUT HELPERS
# =============================================================================

def _prompt_int(prompt: str) -> int:
    """Prompt the user until they enter a valid integer."""
    while True:
        try:
            return int(input(prompt))
        except ValueError:
            print("  Invalid input — please enter an integer pixel value.")


def _prompt_float(prompt: str) -> float:
    """Prompt the user until they enter a valid float."""
    while True:
        try:
            return float(input(prompt))
        except ValueError:
            print("  Invalid input — please enter a number.")


def _prompt_int_or_default(prompt: str, default: int) -> int:
    """Prompt for an integer; pressing Enter alone returns `default`."""
    while True:
        raw = input(prompt).strip()
        if raw == "":
            return default
        try:
            return int(raw)
        except ValueError:
            print(f"  Invalid input — enter an integer or press Enter for {default}.")


# =============================================================================
#  CALIBRATION
# =============================================================================

def check_k0_midpoint(k0_pix: float, k_pos1_pix: float, k_neg1_pix: float) -> float:
    """
    Consistency check between the two pixel anchors of the calibration.

    The prediction  pixel(k) = k0_pixel + pixels_per_k*k  only passes through
    the measured k=±1 lamp landmarks when k0_pixel sits at the disk midpoint
    (k_pos1_pix + k_neg1_pix)/2.  An off-midpoint anchor bakes a constant
    pixel error into every high-k prediction (4.5 px in the 2026-08-04 data,
    showing up as apparent overshoot at k|| = 1–1.2).

    Warns when the disagreement exceeds K0_MIDPOINT_TOL_PX and lets the user
    re-centre the beam and re-enter the pixel (or accept the offset knowingly).
    Returns the (possibly corrected) k0 pixel.
    """
    mid = (k_pos1_pix + k_neg1_pix) / 2.0
    while abs(k0_pix - mid) > K0_MIDPOINT_TOL_PX:
        print(
            f"\n  [WARNING] k||=0 pixel ({k0_pix:.0f}) is {k0_pix - mid:+.1f} px away from"
            f" the lamp-disk midpoint ({mid:.1f})."
            f"\n  Every prediction at k||=±1 will be off by that amount: the pixel model"
            f"\n  through this anchor does not pass through the measured k=±1 landmarks."
            f"\n  Fix: steer the beam to pixel ~{mid:.0f} and re-enter the pixel below."
        )
        raw = input(
            "  New k||=0 pixel after re-centring (or press Enter to accept the offset):\n  > "
        ).strip()
        if raw == "":
            print("  Offset accepted — predictions will carry this constant error.")
            break
        try:
            k0_pix = float(raw)
        except ValueError:
            print("  Invalid input — enter an integer pixel value.")
    return k0_pix


def calibrate(device) -> CalibrationData:
    """
    Four-step interactive BFP calibration routine.

    Steps 1–3  (lamp + diffuser)  establish the pixel <--> k_|| mapping.
    Step  4    (laser + motor)    establishes the pixel <--> motor-degree mapping.

    Parameters
    ----------
    device : KCubeDCServo or _SimStage
        Connected stage handle returned by connect_stage().

    Returns
    -------
    CalibrationData
        Fully populated calibration object.
    """
    print("\n" + "=" * 60)
    print("  BFP CALIBRATION  (4 steps)")
    print("=" * 60)

    # ── Step 1 ── Locate k_|| = 0 pixel ───────────────────────────────────────
    print("\n[Step 1/4]  Centre the pump beam at k_|| = 0.")
    print("  Action : With the laser on (no diffuser), steer the beam so its")
    print(f"           spot sits at the BFP centre (~pixel {BFP_CENTER_PIXEL}).")
    input("  Press [Enter] when the beam is centred.\n  > ")

    # Record the motor position that corresponds to k_|| = 0
    motor_k0_deg = _get_position(device)
    print(f"  Motor position recorded as k_|| = 0 reference: {motor_k0_deg:.3f}°")

    k0_pix = _prompt_int_or_default(
        f"  Enter the centre pixel (press Enter for default = {BFP_CENTER_PIXEL}): \n  > ",
        default=BFP_CENTER_PIXEL,
    )

    # ── Step 2 ── Mark k_|| = +1 ──────────────────────────────────────────────
    print("\n[Step 2/4]  Mark k_|| = +1.")
    print("  Action : Insert the diffuser film and switch on the lamp.")
    print("           The BFP should display the full illumination disk.")
    print("           Identify the pixel at the k_|| = +1 edge (top / high-k side).")
    k_pos1_pix = _prompt_int("  Pixel at k_|| = +1: \n  > ")

    # ── Step 3 ── Mark k_|| = -1 ──────────────────────────────────────────────
    print("\n[Step 3/4]  Mark k_|| = -1.")
    print("  Identify the pixel at the k_|| = -1 edge (bottom / low-k side).")
    k_neg1_pix = _prompt_int("  Pixel at k_|| = -1: \n  > ")

    # The k0 anchor must agree with the lamp-disk midpoint or every high-k
    # prediction inherits a constant pixel error (see check_k0_midpoint).
    k0_pix = check_k0_midpoint(k0_pix, k_pos1_pix, k_neg1_pix)

    # ── Step 4 ── Pin the pixel / motor-degree scale factor ────────────────────
    print(f"\n[Step 4/4]  Motor calibration.")
    print(f"  Action : Remove the diffuser and switch the laser back on.")
    print(f"           The script will move the mirror by +{CALIB_DELTA_DEG:.3f}° so you")
    print(f"           can measure how many pixels the beam spot shifts per degree.")
    input("  Press [Enter] when ready.\n  > ")

    target_calib = motor_k0_deg + CALIB_DELTA_DEG
    print(f"  Moving mirror to {target_calib:.3f}° (+{CALIB_DELTA_DEG:.3f}° from k=0)...")
    _raw_move_to(device, target_calib)
    print(f"  Motor is now at {_get_position(device):.3f}°.  Observe the beam shift.")

    k_delta_pix = _prompt_int(
        f"  Enter the NEW pixel position of the beam after the {CALIB_DELTA_DEG}° move: \n  > "
    )

    print(f"\n  Returning mirror to k_|| = 0 ({motor_k0_deg:.3f}°)...")
    _raw_move_to(device, motor_k0_deg)
    print("  Done.")

    cal = calculate_mapping(k0_pix, k_pos1_pix, k_neg1_pix, k_delta_pix, motor_k0_deg)
    _print_calibration_summary(cal)
    return cal


def calculate_mapping(
    k0_pix: float,
    k_pos1_pix: float,
    k_neg1_pix: float,
    k_delta_pix: float,
    motor_k0_deg: float,
) -> CalibrationData:
    """
    Compute all pixel <-> k_|| <-> motor-degree scale factors from raw inputs.

    Coordinate convention
    ---------------------
    - k_|| increases with CCD pixel number (swap k_pos1_pix / k_neg1_pix if opposite).
    - Positive motor rotation shifts the beam toward higher k_|| (higher pixel).
      If your setup is inverted, negate CALIB_DELTA_DEG in the config block.

    Math
    ----
    pixels_per_k  : The k=+1 and k=-1 edges span 2 k-units over the pixel range
                    [k_neg1_pix, k_pos1_pix], so:

                        pixels_per_k = (k_pos1_pix - k_neg1_pix) / 2

    pixels_per_deg: After moving the motor by CALIB_DELTA_DEG the spot shifts
                    (k_delta_pix - k0_pix) pixels, so:

                        pixels_per_deg = (k_delta_pix - k0_pix) / CALIB_DELTA_DEG

    k_per_deg     : Chain rule  →  k/deg = (pixels/deg) / (pixels/k)

    For any target motor position θ_target (degrees):
        Δdeg          = θ_target − motor_k0_deg
        predicted k   = k_per_deg   × Δdeg
        predicted pix = k0_pix + pixels_per_deg × Δdeg

    Parameters
    ----------
    k0_pix       : Pixel at k_|| = 0
    k_pos1_pix   : Pixel at k_|| = +1
    k_neg1_pix   : Pixel at k_|| = -1
    k_delta_pix  : Pixel after motor moved by +CALIB_DELTA_DEG from k0
    motor_k0_deg : Motor angle (°) at the k_|| = 0 reference

    Returns
    -------
    CalibrationData
    """
    # Pixels per unit k_||  (signed)
    pixels_per_k = (k_pos1_pix - k_neg1_pix) / 2.0

    # Pixels per motor degree  (signed)
    pixels_per_deg = (k_delta_pix - k0_pix) / CALIB_DELTA_DEG

    # k_|| units per motor degree  (chain rule)
    k_per_deg = pixels_per_deg / pixels_per_k

    # Sanity-check: motor degrees needed to reach k_|| = 1 (one unit of k0).
    # If this exceeds the safety limit the step-4 pixel entry was likely wrong.
    if abs(k_per_deg) > 0:
        deg_to_k1 = abs(1.0 / k_per_deg)
        if deg_to_k1 > ANGLE_LIMIT_DEG:
            print(
                f"\n  [WARNING] Calibration implies {deg_to_k1:.1f}° of motor travel to reach"
                f" k_|| = 1, which exceeds the safety limit of ±{ANGLE_LIMIT_DEG}°."
                f"\n  Likely cause: step 4 pixel entry was the same (or nearly the same) as"
                f" the k_||=0 pixel, giving pixels_per_deg ≈ 0."
                f"\n  pixels_per_deg = {pixels_per_deg:+.4f}  (expect ~tens to hundreds)"
                f"\n  Re-run calibration and enter the SHIFTED pixel position after the"
                f" {CALIB_DELTA_DEG}° motor move."
            )
    else:
        print(
            "\n  [WARNING] k_per_deg = 0 — step 4 pixel shift was exactly zero."
            "\n  Motor targets cannot be computed. Re-run calibration."
        )

    return CalibrationData(
        k0_pixel=k0_pix,
        k_pos1_pixel=k_pos1_pix,
        k_neg1_pixel=k_neg1_pix,
        pixels_per_k=pixels_per_k,
        pixels_per_deg=pixels_per_deg,
        k_per_deg=k_per_deg,
        motor_k0_deg=motor_k0_deg,
    )


def _print_calibration_summary(cal: CalibrationData) -> None:
    """Pretty-print the calibration results to the console."""
    print("\n── Calibration Summary ─────────────────────────────")
    print(f"  k_|| = 0  at pixel {cal.k0_pixel:.0f}  "
          f"(motor reference: {cal.motor_k0_deg:.3f}°)")
    print(f"  k_|| = +1 at pixel {cal.k_pos1_pixel:.0f}")
    print(f"  k_|| = -1 at pixel {cal.k_neg1_pixel:.0f}")
    print()
    print(f"  {cal.pixels_per_k:+.2f}   pixels / k_unit")
    print(f"  {cal.pixels_per_deg:+.3f}  pixels / motor-degree")
    print(f"  {cal.k_per_deg:+.4f}  k_units / motor-degree")
    print("─" * 50)


def refit_calibration(
    cal: CalibrationData,
    observations: list,
) -> CalibrationData:
    """
    Refine pixels_per_deg AND pixel_offset from in-situ (motor_deg,
    actual_pixel) observations.

    Why pixels_per_k is trusted and pixels_per_deg is refitted
    ----------------------------------------------------------
    pixels_per_k comes from the lamp/diffuser k=±1 landmarks — physical
    reference points set by the glass-air critical angle — and does not drift with
    day-to-day alignment.

    pixels_per_deg comes from a single 0.200° motor step.  A 1-pixel read
    error on that move propagates as ~5 px/deg across the whole range, which
    compounds to tens of pixels at moderate k values.  This is the number we
    need to correct in-situ.

    Why the fit has a free intercept (pixel_offset)
    -----------------------------------------------
    The 2026-08-04 sweep data showed the moving beam follows an almost
    perfectly straight pixel-vs-motor line (±1.4 px), but that line does NOT
    pass through the (motor_k0_deg, k0_pixel) anchor — it is displaced by a
    constant ~5 px (backlash on the sweep approach direction plus a small k0
    anchor error).  An origin-forced fit cannot represent that displacement:
    it tilts the slope instead, producing systematic pixel error that grows
    with k.  Fitting the intercept removes it.

    Mathematical approach
    ---------------------
    Model (k0_pixel and motor_k0_deg fixed as trusted anchors):

        (actual_pixel − k0_pixel) = pixel_offset + pixels_per_deg × (motor_deg − motor_k0_deg)

    N ≥ 2 : ordinary least-squares for (pixel_offset, pixels_per_deg).
    N = 1 : slope-only fit through the CURRENT pixel_offset (one observation
            cannot determine two parameters).

    Parameters
    ----------
    cal          : Current CalibrationData (k0_pixel and pixels_per_k are fixed)
    observations : List of (motor_deg, actual_pixel) tuples collected in-situ

    Returns
    -------
    Updated CalibrationData with refined pixels_per_deg, k_per_deg, pixel_offset.
    """
    x = np.array([m - cal.motor_k0_deg for m, _ in observations])
    y = np.array([p - cal.k0_pixel      for _, p in observations])

    new_offset = None
    if len(observations) >= 2:
        A = np.column_stack([np.ones_like(x), x])
        coef, _, rank, _ = np.linalg.lstsq(A, y, rcond=None)
        if rank == 2:                       # degenerate sets fall through to slope-only
            new_offset = float(coef[0])
            new_ppd    = float(coef[1])

    if new_offset is None:
        denom = float(np.dot(x, x))
        if denom == 0.0:
            print("  Cannot refit: all observations are at the k=0 reference — move first.")
            return cal
        new_offset = getattr(cal, "pixel_offset", 0.0)
        new_ppd    = float(np.dot(x, y - new_offset) / denom)

    new_k_per_deg = new_ppd / cal.pixels_per_k

    # copy.copy (local import — robust against stale module globals when the
    # module is hot-reloaded in a persistent kernel) preserves every attribute,
    # including any dynamic k2_coeff, so the quadratic term carries through a
    # linear refit automatically.
    import copy
    result = copy.copy(cal)
    result.pixels_per_deg = new_ppd
    result.k_per_deg      = new_k_per_deg
    result.pixel_offset   = new_offset
    return result


def refit_quadratic(
    cal: CalibrationData,
    observations: list,
) -> CalibrationData:
    """
    Fit k(x) = k_off + a1·x + a2·x²  from (motor_deg, actual_pixel)
    observations, where x = motor_deg − motor_k0_deg and k_off is the
    constant offset (stored in pixel space as pixel_offset = k_off·pixels_per_k).

    The free intercept absorbs constant displacement of the moving-beam line
    (backlash, k0 anchor error) so the quadratic term only has to model
    genuine curvature — see refit_calibration() for why this matters.

    Falls back to refit_calibration() (intercept + slope, a2=0) when fewer
    than 4 observations are available or the 3-D solve is degenerate.

    Updates k_per_deg (=a1), k2_coeff (=a2), pixel_offset (=k_off·pixels_per_k),
    and pixels_per_deg (=a1·pixels_per_k).
    pixels_per_k and k0_pixel are never changed.
    """
    if len(observations) < 4:
        return refit_calibration(cal, observations)

    x = np.array([m - cal.motor_k0_deg for m, _ in observations])
    k = np.array([(p - cal.k0_pixel) / cal.pixels_per_k for _, p in observations])

    # 3-parameter OLS: k = k_off + a1·x + a2·x²
    X   = np.column_stack([np.ones_like(x), x, x ** 2])
    XTX = X.T @ X
    XTk = X.T @ k

    try:
        coeffs = np.linalg.solve(XTX, XTk)
    except np.linalg.LinAlgError:
        return refit_calibration(cal, observations)

    k_off, a1, a2 = float(coeffs[0]), float(coeffs[1]), float(coeffs[2])

    # Always print raw OLS values so the user can see what was fitted
    # and distinguish a genuine rejection from a near-zero quadratic term.
    print(f"  [quadratic OLS N={len(observations)}]  k_off={k_off:+.5f}  a1={a1:+.4f}  a2={a2:+.6f}")

    # Reject if a1 flipped sign or is near-zero (bad pixel entries or
    # ill-conditioned solve when x values are too small / collinear)
    if a1 * cal.k_per_deg <= 0 or abs(a1) < 0.01:
        print(f"  [quadratic refit rejected] a1={a1:+.4f} disagrees with "
              f"k_per_deg={cal.k_per_deg:+.4f} — using linear fit.")
        return refit_calibration(cal, observations)

    # Reject if quadratic term dominates the linear term at k=1
    # (k2_coeff*x² >> k_per_deg*x would destabilise the inversion)
    x_at_k1 = 1.0 / a1   # approx motor offset to reach k=1
    quad_frac = abs(a2 * x_at_k1 ** 2) / max(abs(a1 * x_at_k1), 1e-9)
    if quad_frac > 0.5:
        print(f"  [quadratic refit rejected] quadratic fraction={quad_frac:.3f} > 0.50 "
              f"(a2={a2:+.6f}) — using linear fit.")
        return refit_calibration(cal, observations)

    new_ppd    = a1 * cal.pixels_per_k
    new_offset = k_off * cal.pixels_per_k

    resids = [float(k[i] - (k_off + a1 * x[i] + a2 * x[i] ** 2)) for i in range(len(x))]
    rms    = (sum(r ** 2 for r in resids) / len(resids)) ** 0.5

    old_k2  = getattr(cal, 'k2_coeff', 0.0)
    old_off = getattr(cal, 'pixel_offset', 0.0)
    print(f"\n  ── Quadratic calibration updated ({len(observations)} points) ──")
    print(f"     k_per_deg (a1) : {cal.k_per_deg:+.4f}  →  {a1:+.4f}")
    print(f"     k2_coeff  (a2) : {old_k2:+.6f}  →  {a2:+.6f}")
    print(f"     pixel_offset   : {old_off:+.1f}  →  {new_offset:+.1f} px")
    print(f"     RMS residual   : {rms:.3f} k-units")

    # copy.copy (local import — robust against stale module globals when the
    # module is hot-reloaded in a persistent kernel).  Setting k2_coeff as an
    # attribute works whether or not it is a declared field on a non-slotted
    # dataclass, so motor_for_k() / save_calibration() can read it via getattr().
    import copy
    result = copy.copy(cal)
    result.pixels_per_deg = new_ppd
    result.k_per_deg      = a1
    result.k2_coeff       = a2
    result.pixel_offset   = new_offset
    return result


def _k_offset(cal: CalibrationData) -> float:
    """pixel_offset expressed in k units (0.0 when pixels_per_k is unset)."""
    if cal.pixels_per_k == 0.0:
        return 0.0
    return getattr(cal, 'pixel_offset', 0.0) / cal.pixels_per_k


def _k2_onset_edges(cal: CalibrationData) -> tuple:
    """
    Motor offsets x (relative to motor_k0_deg) at which the pure-linear model
    k_lin(x) = k_off + k_per_deg*x reaches k|| = +K2_ONSET_K and k|| = -K2_ONSET_K.

    Returns (x_pos, x_neg) — the edges for the positive- and negative-k branches
    respectively.  Which one is numerically larger depends on the sign of
    k_per_deg, so callers that need "beyond the band" (k_from_motor) should sort
    them, while callers that need "the edge matching this target's sign"
    (motor_for_k) should index by sign directly.
    """
    k_off = _k_offset(cal)
    x_pos = (K2_ONSET_K - k_off) / cal.k_per_deg
    x_neg = (-K2_ONSET_K - k_off) / cal.k_per_deg
    return x_pos, x_neg


def motor_for_k(k_target: float, cal: CalibrationData) -> float:
    """
    Motor position (degrees) needed to reach k_target.

    Below K2_ONSET_K (default 0.8) the model is pure linear:
        x = (k_target - k_off) / k_per_deg   (k_off = pixel_offset/pixels_per_k)

    At or beyond K2_ONSET_K, the quadratic correction engages, referenced to the
    onset edge x_edge so the model stays continuous there:
        k_target = k_edge + k_per_deg·u + k2_coeff·u²   where u = x - x_edge
    Solved for u (picking the root closest to the linear estimate), then
    x = x_edge + u.  See CalibrationData docstring and _k2_onset_edges().

    Returns motor_k0_deg + x.
    """
    k_off    = _k_offset(cal)
    k2_coeff = getattr(cal, 'k2_coeff', 0.0)

    if k2_coeff == 0.0 or abs(k_target) < K2_ONSET_K:
        return cal.motor_k0_deg + (k_target - k_off) / cal.k_per_deg

    x_pos, x_neg = _k2_onset_edges(cal)
    edge   = x_pos if k_target > 0 else x_neg
    k_edge = K2_ONSET_K if k_target > 0 else -K2_ONSET_K

    a = k2_coeff
    b = cal.k_per_deg
    c = -(k_target - k_edge)

    disc = b ** 2 - 4.0 * a * c
    if disc < 0:
        # No real solution — fall back to linear
        return cal.motor_k0_deg + (k_target - k_off) / cal.k_per_deg

    sqrt_disc = float(np.sqrt(disc))
    u1 = (-b + sqrt_disc) / (2.0 * a)
    u2 = (-b - sqrt_disc) / (2.0 * a)

    u_linear = (k_target - k_edge) / b     # linear estimate as tie-breaker
    u = u1 if abs(u1 - u_linear) <= abs(u2 - u_linear) else u2

    return cal.motor_k0_deg + edge + u


def k_from_motor(motor_pos: float, cal: CalibrationData) -> float:
    """
    k|| reached at a given motor position.

    Below K2_ONSET_K (default 0.8) the model is pure linear:
        k(x) = k_off + k_per_deg * x   (k_off = pixel_offset/pixels_per_k)

    At or beyond K2_ONSET_K, the quadratic correction engages, referenced to the
    onset edge x_edge so the model stays continuous there:
        k(x) = k_off + k_per_deg*x + k2_coeff*(x - x_edge)²
    See CalibrationData docstring and _k2_onset_edges().
    """
    x = motor_pos - cal.motor_k0_deg
    k_off    = _k_offset(cal)
    k2_coeff = getattr(cal, 'k2_coeff', 0.0)

    if k2_coeff == 0.0:
        return k_off + cal.k_per_deg * x

    x_pos, x_neg = _k2_onset_edges(cal)
    x_lo, x_hi = (x_pos, x_neg) if x_pos <= x_neg else (x_neg, x_pos)
    if x_lo <= x <= x_hi:
        return k_off + cal.k_per_deg * x

    edge = x_hi if x > x_hi else x_lo
    return k_off + cal.k_per_deg * x + k2_coeff * (x - edge) ** 2


def _apply_pixel_feedback(
    device,
    cal: CalibrationData,
    observations: list,
) -> CalibrationData:
    """
    Prompt for the observed CCD pixel, add it to observations, refit, and
    print diagnostics.  Returns updated CalibrationData (or original if skipped).

    Called after every successful move in the control loop.
    """
    raw = input(
        "  Observed pixel? (Enter to skip, or type CCD pixel to refine calibration): "
    ).strip()
    if not raw:
        return cal

    try:
        actual_pixel = float(raw)
    except ValueError:
        print("  Invalid pixel value — skipping correction.")
        return cal

    motor_now = read_motor_position(device, cal)
    if abs(motor_now - cal.motor_k0_deg) < 1e-4:
        print("  Cannot add observation at k=0 reference (Δ≈0) — skipping.")
        return cal

    observations.append((motor_now, actual_pixel))
    old_ppd = cal.pixels_per_deg
    old_off = getattr(cal, "pixel_offset", 0.0)
    cal = refit_calibration(cal, observations)

    n = len(observations)
    print(f"\n  ── Calibration updated ({n} in-situ point{'s' if n > 1 else ''}) ──")
    print(f"     pixels_per_deg : {old_ppd:+.3f}  →  {cal.pixels_per_deg:+.3f}")
    print(f"     pixel_offset   : {old_off:+.1f}  →  {getattr(cal, 'pixel_offset', 0.0):+.1f} px")
    print(f"     k_per_deg      : {cal.k_per_deg:+.4f}")

    # Residuals across all accumulated observations with the updated model
    resids = [
        p - (cal.k0_pixel + getattr(cal, "pixel_offset", 0.0)
             + cal.pixels_per_deg * (m - cal.motor_k0_deg))
        for m, p in observations
    ]
    rms     = (sum(r ** 2 for r in resids) / n) ** 0.5
    max_err = max(abs(r) for r in resids)
    print(f"     RMS residual   : {rms:.1f} px  |  max error: {max_err:.1f} px")

    return cal


# =============================================================================
#  STAGE CONTROL
# =============================================================================

def move_stage(device, target_deg: float, cal: CalibrationData) -> bool:
    """
    Validate and execute an absolute move to `target_deg` (motor degrees).

    Before commanding the hardware, the function prints the predicted k_|| and
    CCD pixel so the operator can confirm the physical meaning of the move.

    Parameters
    ----------
    device     : KCubeDCServo or _SimStage handle
    target_deg : Requested absolute motor position (degrees)
    cal        : CalibrationData from calibrate()

    Returns
    -------
    bool
        True if the move was executed; False if it was blocked by the safety limit.

    Raises
    ------
    ValueError
        If `target_deg` is outside the hardware range [-360, 360].
    """
    # Displacement from the k_|| = 0 reference point
    delta_deg = target_deg - cal.motor_k0_deg

    # Project into pixel and k_|| space using the full calibrated model
    # (pixel_offset and quadratic term included via k_from_motor)
    predicted_k   = k_from_motor(target_deg, cal)
    predicted_pix = cal.k0_pixel + cal.pixels_per_k * predicted_k

    print(f"\n  Target motor position : {target_deg:+.3f}°")
    print(f"  Δ from k_||=0 ref     : {delta_deg:+.3f}°")
    print(f"  Predicted k_||        : {predicted_k:+.4f}")
    print(f"  Predicted CCD pixel   : {predicted_pix:.1f}")

    # Hard safety limit: refuse moves that take the stage too far from k=0
    if abs(delta_deg) > ANGLE_LIMIT_DEG:
        print(
            f"\n  [BLOCKED] |Δangle| = {abs(delta_deg):.3f}° exceeds the safety limit "
            f"of ±{ANGLE_LIMIT_DEG:.1f}°.\n"
            f"  Increase ANGLE_LIMIT_DEG in the config block to override."
        )
        return False

    print(f"\n  Moving to {target_deg:+.3f}°...", end=" ", flush=True)
    _raw_move_to(device, target_deg)
    actual = _get_position(device)
    print(f"done.  Actual position: {actual:.3f}°")
    return True


# =============================================================================
#  INTERACTIVE CONTROL LOOP
# =============================================================================

def control_loop(device, cal: CalibrationData) -> None:
    """
    Interactive REPL for commanding the stage.

    Accepted commands
    -----------------
    <number>  → Move to that absolute motor angle (degrees).
    k <num>   → Move to the motor angle corresponding to k_|| = <num>.
    home      → Return to the k_|| = 0 reference position.
    status    → Print the current motor position and predicted k_||.
    recal     → Print the current calibration summary.
    q         → Quit the loop (stage returns to k_|| = 0 before exit).

    In-situ calibration correction
    --------------------------------
    After every successful move, the script prompts for the actual observed
    CCD pixel.  Providing it adds a data point to an in-situ least-squares
    fit that refines pixels_per_deg — the scale factor most sensitive to
    optical alignment drift.  Pressing Enter skips; accuracy improves
    monotonically with the number of observations provided.
    """
    print("\n" + "=" * 60)
    print("  CONTROL MODE")
    print(f"  Safety limit : ±{ANGLE_LIMIT_DEG:.1f}° from k_||=0 reference "
          f"({cal.motor_k0_deg:.3f}°)")
    print()
    print("  Commands:")
    print("    <angle>   — move to absolute motor angle in degrees")
    print("    k <val>   — move to the angle for k_|| = <val>")
    print("    home      — return to k_|| = 0")
    print("    status    — show current position")
    print("    recal     — show current calibration")
    print("    q         — quit")
    print()
    print("  After each move, optionally report the actual CCD pixel to")
    print("  refine the calibration via in-situ least-squares correction.")
    print("=" * 60)

    # Accumulates (motor_deg, actual_pixel) pairs provided by the user.
    # The refit uses all points simultaneously — more points → better accuracy.
    observations: list = []

    while True:
        raw = input("\nCommand: ").strip()

        if not raw:
            continue

        if raw.lower() == "q":
            break

        if raw.lower() == "home":
            print(f"  Returning to k_|| = 0 ({cal.motor_k0_deg:.3f}°)...")
            try:
                _raw_move_to(device, cal.motor_k0_deg)
                print(f"  Done.  Position: {_get_position(device):.3f}°")
            except Exception as exc:
                print(f"  Move failed: {exc}")
            continue

        if raw.lower() == "status":
            pos = read_motor_position(device, cal)
            k_now   = k_from_motor(pos, cal)
            pix_now = cal.k0_pixel + cal.pixels_per_k * k_now
            print(f"  Motor position : {pos:.3f}°")
            print(f"  k_||           : {k_now:+.4f}")
            print(f"  CCD pixel      : {pix_now:.1f}")
            continue

        if raw.lower() == "recal":
            _print_calibration_summary(cal)
            if observations:
                print(f"  ({len(observations)} in-situ correction point(s) applied)")
            continue

        # "k <value>" — convert k_|| target to motor degrees then move
        if raw.lower().startswith("k "):
            try:
                k_target = float(raw[2:].strip())
            except ValueError:
                print("  Usage: k <number>  e.g. 'k 0.5' or 'k -1'")
                continue
            if cal.k_per_deg == 0.0:
                print("  Cannot convert k to degrees: k_per_deg is zero.")
                continue
            target_deg = motor_for_k(k_target, cal)
            try:
                moved = move_stage(device, target_deg, cal)
                if moved:
                    cal = _apply_pixel_feedback(device, cal, observations)
            except Exception as exc:
                print(f"  Move rejected: {exc}")
            continue

        # Plain numeric → treat as absolute motor angle in degrees
        try:
            target_deg = float(raw)
        except ValueError:
            print("  Unrecognised command.  Type 'q' to quit or see usage above.")
            continue

        try:
            moved = move_stage(device, target_deg, cal)
            if moved:
                cal = _apply_pixel_feedback(device, cal, observations)
        except Exception as exc:
            print(f"  Move rejected: {exc}")

    print("\nExiting control loop.")


# =============================================================================
#  ENTRY POINT
# =============================================================================

def main() -> None:
    """Connect to hardware, run calibration, then enter the control loop."""
    device = None
    cal = None  # hoisted so the finally block can read motor_k0_deg under any exit path
    try:
        device = connect_stage()
        cal = calibrate(device)
        control_loop(device, cal)
    except KeyboardInterrupt:
        print("\n\nInterrupted by user (Ctrl-C).")
    except Exception as exc:
        print(f"\n[ERROR] {exc}")
    finally:
        if device is not None:
            # Move to k_||=0 before disconnecting, regardless of how execution got here
            # (normal quit, KeyboardInterrupt mid-move, unhandled exception, etc.)
            k0_pos = cal.motor_k0_deg if cal is not None else 0.0
            label  = f"{k0_pos:.3f}°" if cal is not None else "0.000° (home, cal unavailable)"
            print(f"\nReturning stage to k_||=0 ({label})...")
            try:
                _raw_move_to(device, k0_pos)
                print(f"Stage at {_get_position(device):.3f}°.")
            except Exception as exc:
                print(f"Warning: could not return to k_||=0: {exc}")
            print("Disconnecting stage...")
            try:
                disconnect_stage(device)
            except Exception as exc:
                print(f"Warning during disconnect: {exc}")


if __name__ == "__main__":
    main()
