# kbo_occultation/config.py

from dataclasses import dataclass
from typing import Tuple

import numpy as np

# ── Noise-removal constants (single source of truth) ──────────────────────
# Butterworth high-pass cutoff of the "highpass" correction. No longer a default anywhere (2026-12-15): the searches
# default to PSD whitening ("whitened" in search.search_observation, "veto_fast+whitened" in mimic.CORRECTIONS).
HIGHPASS_CUTOFF_HZ = 3.0
# Slow DC report cadence is 1 s (Nyquist 0.5 Hz). The FFT swap must cross
# over well below it: centre <= 0.8 x DC Nyquist and the whole raised-cosine
# transition (centre +- DC_TRANSITION_FRAC * centre) below Nyquist. The old
# 1.0 Hz crossover was above the DC Nyquist, i.e. it imported aliased noise.
# DC cadence: MAGIC 1 s (Nyquist 0.5 Hz), LST-1 ~2 s (Nyquist 0.25 Hz).
DC_CUT_HZ = {"m1": 0.3, "m2": 0.3, "lst1": 0.15}
DC_TRANSITION_FRAC = 0.5
# Rolling-median window of the smoothed-DC trend (detrend correction).
DC_DETREND_WINDOW_S = 10.0

# Timing allowance of the coincidence window (coincidence.coincidence_tolerance_s), on top of the shadow
# travel time between telescopes (148.3 m / 25.07 km/s = 5.9 ms for ORM_ARRAY: total window 35.9 ms).
# Set 2026-12-16 (was 75 ms) from examples/studies/coincidence_window_scan.py, which reprocesses the min-size
# calibration injections (7 three-telescope runs, 25 km/s) and the real candidate lists: at a fixed false-alarm
# rate a narrower window lowers the 2-of-3 threshold, and real coincidences are only lost below a total window
# of ~15 ms. Whitened 2-of-3 R50 at 1 / h: 65.3 m (20 ms total), 66.4 m (30 ms), 67.1 m (35.9 ms), 69.0 m
# (80.9 ms); butter_1: 70.1 / 70.5 / 71.1 / 76.6 m. 30 ms keeps margin over the 15-20 ms optimum for larger
# delays (up to ~10 ms on off-ecliptic fields) and slower events. The per-channel timing scatter is a few ms
# (95 % within 6-19 ms at SNR 4.5-6, larger for bigger stars, ~1/SNR). It is a constant in seconds, valid at
# the opposition speed of every current search: see pending-fixes.md item 19 for scaling it with the event
# time scale. History: half the template span (0.4 s) until 2026-12-04, then 75 ms (the gap between real
# pairs and noise candidates in the calibration).
COINCIDENCE_JITTER_S = 0.030

@dataclass
class KBOConfig:
    radius_m: float
    distance_au: float
    impact_parameter_m: float = 0.0

@dataclass
class StarConfig:
    temperature_K: float
    angular_radius_mas: float

@dataclass
class BandpassConfig:
    lam_min_nm: float
    lam_max_nm: float
    n_lambda: int

@dataclass
class GridConfig:
    x_max_m: float
    n_x: int

@dataclass
class NumericalConfig:
    n_int: int = 40
    n_r_grid: int = 3000
    n_star_side: int = 32
    n_threads: int = 8          # threads for the per-wavelength Fresnel profiles (scipy's jn releases the GIL); <= 1: serial

standard_sampling = 262144 # 2**18
standard_sample_duration = 2 #ns
lightcurve_sampling = 70 # [Hz]. >= 2 * f99 of the most compact star (r_* = 0.01 mas: f99 = 32 Hz at 25 km/s). See README "Signal band"


# ───────────────────────────────────────────────────────────
# Telescope array (single source of truth for the channel <->
# telescope mapping and telescope positions)
# ───────────────────────────────────────────────────────────

@dataclass(frozen=True)
class TelescopeConfig:
    """
    One telescope of the array.

    channel : DAQ channel of the fast (stat-binary) data ("A"/"B"/"C").
    dc_key  : telescope key used by dc_combine.load_dc_series
              ("m1"/"m2"/"lst1").
    east_m, north_m, up_m : local ENU position (m) relative to the
        array reference point (ArrayConfig.latitude_deg / longitude_deg).
    """
    name: str
    channel: str
    dc_key: str
    east_m: float
    north_m: float
    up_m: float = 0.0


@dataclass(frozen=True)
class ArrayConfig:
    """
    The telescope array. Geodetic coordinates anchor the local ENU
    frame the telescope positions are expressed in.
    """
    telescopes: Tuple[TelescopeConfig, ...]
    latitude_deg: float
    longitude_deg: float
    height_m: float

    def by_channel(self, channel: str) -> TelescopeConfig:
        for tel in self.telescopes:
            if tel.channel == channel:
                return tel
        raise KeyError(f"No telescope with channel {channel!r} in this array")

    def channels(self) -> Tuple[str, ...]:
        return tuple(tel.channel for tel in self.telescopes)

    def position_enu_m(self, channel: str) -> np.ndarray:
        tel = self.by_channel(channel)
        return np.array([tel.east_m, tel.north_m, tel.up_m])

    def baseline_enu_m(self, channel_a: str, channel_b: str) -> np.ndarray:
        """ENU vector from telescope channel_a to telescope channel_b."""
        return self.position_enu_m(channel_b) - self.position_enu_m(channel_a)

    def max_baseline_m(self) -> float:
        """Largest pairwise telescope separation (m)."""
        chans = self.channels()
        return max(
            float(np.linalg.norm(self.baseline_enu_m(a, b)))
            for i, a in enumerate(chans) for b in chans[i + 1:]
        )


# MAGIC-1 / MAGIC-2 / LST-1 at the Roque de los Muchachos Observatory.
# Channel mapping (2026 benchmark-star campaign): C = MAGIC-1,
# A = MAGIC-2, B = LST-1.
#
# ENU positions (m) are the surveyed telescope_locations of MAGIC-LST.yml (x = East, y = North, z = up,
# in the frame of MAGIC-2, so MAGIC-2 is the origin; LST-1 as optimised by I. Jimenez).
ORM_ARRAY = ArrayConfig(
    telescopes=(
        TelescopeConfig("MAGIC-1", channel="C", dc_key="m1", east_m=48.1869, north_m=70.6576, up_m=-1.1920),
        TelescopeConfig("MAGIC-2", channel="A", dc_key="m2", east_m=0.0, north_m=0.0, up_m=0.0),
        TelescopeConfig("LST-1", channel="B", dc_key="lst1", east_m=-92.3461, north_m=23.3121, up_m=2.4279),
    ),
    latitude_deg=28.7619,
    longitude_deg=-17.8900,
    height_m=2200.0,
)

# The four LSTs (channels L1..L4), for the synthetic 4-LST studies (no data exist). ENU positions (m) in the frame of
# MAGIC-2, from magic_spysii/data/telescope_layouts/MAGIC-4LST.yml (same frame as ORM_ARRAY; that file's LST-1 differs
# from ORM_ARRAY's by ~2 m, ORM_ARRAY is left as it is). dc_key is unused: no DC series exist for LST-2..4.
LST_ARRAY = ArrayConfig(
    telescopes=(
        TelescopeConfig("LST-1", channel="L1", dc_key="lst1", east_m=-92.34216, north_m=25.2424, up_m=0.0),
        TelescopeConfig("LST-2", channel="L2", dc_key="lst2", east_m=-79.7838, north_m=127.1841, up_m=0.0),
        TelescopeConfig("LST-3", channel="L3", dc_key="lst3", east_m=-209.3672, north_m=61.3956, up_m=0.0),
        TelescopeConfig("LST-4", channel="L4", dc_key="lst4", east_m=-193.6738, north_m=171.3456, up_m=0.0),
    ),
    latitude_deg=28.7619,
    longitude_deg=-17.8900,
    height_m=2200.0,
)
