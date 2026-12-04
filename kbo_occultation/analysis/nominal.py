# kbo_occultation/analysis/nominal.py
"""
Nominal LST-1 noise: what the instrument should deliver with the star centred in the pixel and the mirrors
focused at infinity, reconstructed from runs taken in worse conditions (star off the pixel, focus at 12 km).

The pieces:

- a pixel model (Gaussian core + optional halo, convolved with the defocus disc, on the hexagonal pixel):
  how much of the star's light a pixel gets for a given offset and focus, and how fast that changes with the
  offset (``PixelModel``);
- photon transfer of the fast channel (``photon_transfer_fit``): the variance between adjacent frames against
  the mean level gives the conversion from the flux proxy to photoelectrons, the additive white term and the
  variance-estimator floor, hence the star's photoelectrons without knowing the NSB or where its light went;
- the slow DC channel of the two powered pixels (``dc_levels``, ``dc_star_table``);
- the cross-spectral part of the noise shared by the three telescopes (``common_noise_psd``).

All spectra are of the fractional flux, one-sided, in 1/Hz, as ``analysis.spectra``.
"""

from dataclasses import dataclass, field, replace
from functools import lru_cache
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.optimize import brentq, nnls
from scipy.signal import csd, fftconvolve, welch

from ..observations.photometry import LightCurve
from ..stats import robust_sigma

STEP_MM = 0.25                    # grid of the light image
HALF_MM = 120.0                   # half-width of the light image (light beyond it counts as outside the pixel)


# ───────────────────────────── pixel model ──────────────────────────────────

@dataclass(frozen=True)
class LSTGeometry:
    flat_mm: float                # pixel size, flat to flat (camera plane)
    focal_mm: float
    dish_diameter_m: float        # aperture of the defocus disc

    @property
    def mm_per_deg(self) -> float:
        return self.focal_mm * np.deg2rad(1.0)


def lst_geometry() -> LSTGeometry:
    """Pixel size and focal length of the package's LST, and the dish diameter (the scintillation aperture)."""
    from ..simulation.instruments import Instrument

    instr = Instrument("LST", site="LaPalma")
    f = instr.focal_length_mm_per_telescope["LST"]
    return LSTGeometry(flat_mm=instr.pixel_FoV_per_telescope["LST"] * np.deg2rad(1.0) * f, focal_mm=f,
                       dish_diameter_m=float(instr.aperture_diameter_m_per_telescope["LST"]))


def defocus_blur_radius_mm(focus_m: Optional[float], geometry: Optional[LSTGeometry] = None) -> float:
    """
    Radius of the image of a star at infinity (a disc of uniform light) when the camera is focused at ``focus_m``
    metres: the camera sits ``f^2 / (s - f)`` behind the focal plane, where the cone of the dish is
    ``(D / 2) * delta / f`` wide. 0 for ``None`` or infinity.
    """
    if focus_m is None or not np.isfinite(focus_m):
        return 0.0
    g = geometry or lst_geometry()
    f_m = g.focal_mm * 1e-3
    delta_mm = f_m ** 2 / (focus_m - f_m) * 1e3
    return 0.5 * g.dish_diameter_m * 1e3 * delta_mm / g.focal_mm


@lru_cache(maxsize=64)
def _light_image(sigma_mm: float, blur_mm: float, halo_fraction: float, halo_sigma_mm: float) -> np.ndarray:
    """Mass (sums to <= 1) per cell of the star's image centred at the origin: (core * disc) plus halo."""
    x = np.arange(-HALF_MM, HALF_MM + STEP_MM / 2, STEP_MM)
    X, Y = np.meshgrid(x, x)
    r2 = X ** 2 + Y ** 2
    img = np.exp(-r2 / (2 * sigma_mm ** 2)) / (2 * np.pi * sigma_mm ** 2) * STEP_MM ** 2
    if blur_mm > 0:
        disc = (r2 <= blur_mm ** 2).astype(float)
        img = fftconvolve(img, disc / disc.sum(), mode="same")
    img = (1.0 - halo_fraction) * img
    if halo_fraction > 0:
        img = img + halo_fraction * np.exp(-r2 / (2 * halo_sigma_mm ** 2)) / (2 * np.pi * halo_sigma_mm ** 2) * STEP_MM ** 2
    return img


@dataclass(frozen=True)
class PixelModel:
    """
    Fraction of a star's light that falls in a hexagonal pixel when the star's image is offset by ``r_mm`` from
    the pixel centre: a Gaussian core (``psf_sigma_mm``) convolved with a uniform disc of radius ``blur_mm``
    (the defocus image, see ``defocus_blur_radius_mm``), plus a Gaussian halo with a fraction of the light.
    ``flat_mm`` is the flat-to-flat size of the pixel; the hexagon has flats at 0, 60 and 120 degrees, as
    ``instruments.pixel_containment``.
    """
    psf_sigma_mm: float
    flat_mm: float
    blur_mm: float = 0.0
    halo_fraction: float = 0.0
    halo_sigma_mm: float = 60.0

    def with_blur(self, blur_mm: float) -> "PixelModel":
        return PixelModel(self.psf_sigma_mm, self.flat_mm, blur_mm, self.halo_fraction, self.halo_sigma_mm)

    def containment(self, r_mm: float, angle_rad: float = 0.0) -> float:
        img = _light_image(self.psf_sigma_mm, self.blur_mm, self.halo_fraction, self.halo_sigma_mm)
        x = np.arange(-HALF_MM, HALF_MM + STEP_MM / 2, STEP_MM)
        X, Y = np.meshgrid(x - r_mm * np.cos(angle_rad), x - r_mm * np.sin(angle_rad))
        inside = np.ones_like(X, dtype=bool)
        for ang in np.deg2rad([0.0, 60.0, 120.0]):
            inside &= np.abs(X * np.cos(ang) + Y * np.sin(ang)) <= self.flat_mm / 2.0
        return float(img[inside].sum())

    def dlnc_dr(self, r_mm: float, step_mm: float = 0.5, angle_rad: float = 0.0) -> float:
        """d ln(containment) / dr [1/mm] (central difference; 0 at the centre by symmetry)."""
        r = abs(float(r_mm))
        lo, hi = max(r - step_mm, 0.0), r + step_mm
        c_lo, c_hi = self.containment(lo, angle_rad), self.containment(hi, angle_rad)
        if min(c_lo, c_hi) <= 0:
            return np.nan
        return float((np.log(c_hi) - np.log(c_lo)) / (hi - lo))


def lst_pixel_model(psf_d80_mm: float = 38.0, focus_m: Optional[float] = None, halo_fraction: float = 0.0,
                    halo_sigma_mm: float = 60.0, geometry: Optional[LSTGeometry] = None) -> PixelModel:
    """The pixel model of the LST: core from the D80 (as ``Instrument.psf_containment``), defocus disc from the focus."""
    from ..simulation.instruments import R80_OVER_SIGMA

    g = geometry or lst_geometry()
    return PixelModel(psf_d80_mm / (2.0 * R80_OVER_SIGMA), g.flat_mm, defocus_blur_radius_mm(focus_m, g),
                      halo_fraction, halo_sigma_mm)


def offsets_for_ratio(model_a: PixelModel, model_b: PixelModel, ratio: float,
                      r_max_mm: float = 80.0, n: int = 161) -> List[float]:
    """
    Offsets r at which ``containment_a(r) / containment_b(r) = ratio`` (e.g. a = infinity focus, b = 12 km: the
    focus gain). The ratio is not monotonic in r, so every crossing is returned, smallest first.
    """
    r = np.linspace(0.0, r_max_mm, n)
    cb = np.array([model_b.containment(x) for x in r])
    ca = np.array([model_a.containment(x) for x in r])
    with np.errstate(divide="ignore", invalid="ignore"):
        g = np.where(cb > 1e-12, ca / cb, np.nan) - ratio
    out = []
    for i in range(len(r) - 1):
        if np.isfinite(g[i]) and np.isfinite(g[i + 1]) and (g[i] < 0 <= g[i + 1] or g[i] > 0 >= g[i + 1]):
            f = lambda x: model_a.containment(x) / model_b.containment(x) - ratio
            out.append(float(brentq(f, r[i], r[i + 1], xtol=1e-3)))
    return out


def offset_for_containment(model: PixelModel, c_target: float, r_max_mm: float = 80.0) -> float:
    """Smallest offset at which the containment drops to ``c_target`` (nan if it never gets that low)."""
    if model.containment(0.0) < c_target:
        return float("nan")
    if model.containment(r_max_mm) > c_target:
        return float("nan")
    return float(brentq(lambda x: model.containment(x) - c_target, 0.0, r_max_mm, xtol=1e-3))


# ───────────────────────────── photon transfer ──────────────────────────────

def frame_windows(lc: LightCurve, window_s: float = 1.0, min_frames: int = 200) -> Tuple[np.ndarray, np.ndarray]:
    """
    Mean level and frame-to-frame variance of consecutive windows of ``window_s`` seconds (not straddling gaps):
    the variance is that of the difference of adjacent frames over 2 (``snr_measurement.frame_noise``, in
    variance rather than fractional terms), robust to bursts. Returns (level, variance) per window.
    """
    time, sig = np.asarray(lc.time), np.asarray(lc.signal, dtype=float)
    n_w = max(int(round(window_s / lc.dt)), min_frames)
    breaks = np.where(np.diff(time) > 1.5 * lc.dt)[0] + 1
    bounds = np.concatenate([[0], breaks, [len(time)]])
    level, var = [], []
    for a, b in zip(bounds[:-1], bounds[1:]):
        for s in range(a, b - n_w + 1, n_w):
            w = sig[s:s + n_w]
            level.append(float(np.mean(w)))
            var.append(float(robust_sigma(np.diff(w)) ** 2 / 2.0))
    return np.array(level), np.array(var)


@dataclass
class PhotonTransfer:
    """var(L) = a L + b + c L^2 per frame, L the mean flux proxy; errors are bootstrap standard deviations."""
    a: float
    b: float
    c: float
    a_err: float
    b_err: float
    c_err: float
    n_windows: int

    def variance(self, level) -> np.ndarray:
        level = np.asarray(level, dtype=float)
        return self.a * level + self.b + self.c * level ** 2

    @property
    def floor(self) -> float:
        """Fractional floor sqrt(c): the relative error of the variance estimate that does not shrink with light."""
        return float(np.sqrt(max(self.c, 0.0)))


def _ptc_solve(level: np.ndarray, var: np.ndarray) -> np.ndarray:
    # relative least squares (each window has the same relative error), coefficients >= 0
    design = np.stack([level, np.ones_like(level), level ** 2], axis=1) / var[:, None]
    scale = np.linalg.norm(design, axis=0)                                  # the columns differ by orders of magnitude
    coef, _ = nnls(design / scale, np.ones_like(var), maxiter=1000)
    return coef / scale


def photon_transfer_fit(level: np.ndarray, var: np.ndarray, n_boot: int = 200, seed: int = 0) -> PhotonTransfer:
    """
    Fit var = a L + b + c L^2 to windows pooled over runs of different brightness (stars of different B, dark
    patches), with non-negative coefficients and equal relative weights. ``a`` is the Poisson term (g F_eff^2 in
    the notation of the plan), ``b`` an additive white variance (electronics), ``c`` the floor squared.
    """
    level, var = np.asarray(level, float), np.asarray(var, float)
    ok = np.isfinite(level) & np.isfinite(var) & (var > 0) & (level > 0)
    level, var = level[ok], var[ok]
    if len(level) < 8:
        raise ValueError("photon transfer needs at least 8 windows")
    coef = _ptc_solve(level, var)
    rng = np.random.default_rng(seed)
    boots = np.array([_ptc_solve(level[i], var[i]) for i in (rng.integers(0, len(level), len(level)) for _ in range(n_boot))])
    err = boots.std(axis=0)
    return PhotonTransfer(*coef, *err, n_windows=int(len(level)))


# ───────────────────────────── DC channel ───────────────────────────────────

def dc_levels(dc_report: str, dc_key: str, windows_unix: Sequence[Tuple[float, float]], pixel: int = 0) -> float:
    """Median DC of ``pixel`` over the union of the (start, stop) windows (unix seconds); nan if no sample falls in them."""
    from ..observations.dc_combine import load_dc_series

    t, v = load_dc_series(dc_report, dc_key, pixel)
    mask = np.zeros(len(t), dtype=bool)
    for a, b in windows_unix:
        mask |= (t >= a) & (t <= b)
    return float(np.median(v[mask])) if mask.any() else float("nan")


def dc_gap_windows(dc_report: str, dc_key: str, t_start: float, t_stop: float, threshold: float,
                   min_samples: int = 20) -> List[Tuple[float, float]]:
    """
    Stretches of the DC series between ``t_start`` and ``t_stop`` (unix) that stay below ``threshold``: the gaps
    between runs where the pixel is off the star. Stretches with fewer than ``min_samples`` points are dropped.
    """
    from ..observations.dc_combine import load_dc_series

    t, v = load_dc_series(dc_report, dc_key, 0)
    sel = (t >= t_start) & (t <= t_stop)
    t, below = t[sel], v[sel] < threshold
    out, start = [], None
    for i, flag in enumerate(below):
        if flag and start is None:
            start = i
        if (not flag or i == len(below) - 1) and start is not None:
            stop = i if not flag else i + 1
            if stop - start >= min_samples:
                out.append((float(t[start]), float(t[stop - 1])))
            start = None
    return out


# ───────────────────────────── shared noise ─────────────────────────────────

def _aligned(lcs: Mapping[str, LightCurve], channels: Sequence[str],
             star_fractions: Optional[Mapping[str, float]] = None) -> Tuple[np.ndarray, Dict[str, np.ndarray], float]:
    """
    Fractional flux of the channels on the frames they all have (index on the first channel's grid), divided by the
    channel's star fraction when given (the noise in star units).
    """
    dt = lcs[channels[0]].dt
    t0 = min(float(lcs[c].time[0]) for c in channels)
    idx = {c: np.rint((np.asarray(lcs[c].time) - t0) / dt).astype(np.int64) for c in channels}
    common = idx[channels[0]]
    for c in channels[1:]:
        common = np.intersect1d(common, idx[c], assume_unique=False)
    out = {}
    for c in channels:
        sig = np.asarray(lcs[c].signal, dtype=float)
        pos = np.searchsorted(idx[c], common)
        x = sig[pos]
        out[c] = (x / np.mean(x) - 1.0) / (1.0 if star_fractions is None else float(star_fractions[c]))
    return common.astype(float) * dt, out, dt


def common_noise_psd(lcs: Mapping[str, LightCurve], target: str, others: Tuple[str, str], nperseg: int = 1024,
                     star_fractions: Optional[Mapping[str, float]] = None) -> Dict[str, np.ndarray]:
    """
    Part of the noise of ``target`` that the other two channels share ("three-cornered hat"):
    S_common = |P_t,a| |P_t,b| / |P_a,b|, from the cross-spectra of the three fractional-flux series
    (equal coupling to the shared noise is assumed; with ``star_fractions`` the series are in star units, which is
    where noise of the atmosphere couples equally to the telescopes). Each |P| is corrected for the bias of a
    finite average, E|P_hat|^2 = |P|^2 + P_ii P_jj / N, and the result is clipped to [0, P_tt]. Returns freq,
    S_common, P_target and the number of averages.
    """
    chans = [target, *others]
    time, x, dt = _aligned(lcs, chans, star_fractions)
    fs = 1.0 / dt
    nperseg = int(min(nperseg, len(time) // 4))
    kw = dict(fs=fs, window="hann", nperseg=nperseg, noverlap=nperseg // 2, scaling="density")
    f, p_tt = welch(x[target], **kw)
    p = {c: welch(x[c], **kw)[1] for c in chans}
    n_avg = max(1.0, 0.9 * (2.0 * len(time) / nperseg - 1.0))

    def cross(i, j):
        pij = csd(x[i], x[j], **kw)[1]
        a2 = np.abs(pij) ** 2 - p[i] * p[j] / n_avg
        return np.sqrt(np.clip(a2, 0.0, None))

    a, b = others
    with np.errstate(divide="ignore", invalid="ignore"):
        common = cross(target, a) * cross(target, b) / cross(a, b)
    common = np.where(np.isfinite(common), common, 0.0)
    return {"freq": f, "S_common": np.clip(common, 0.0, p_tt), "P_target": p_tt, "n_avg": n_avg}


# ───────────────────────────── configuration ────────────────────────────────

@dataclass
class NominalLSTConfig:
    """
    The nominal LST-1 (star centred, focus at infinity) and the state of the measured runs.

    ``nominal_d80_mm``: PSF of the Monte Carlo (D80). ``nominal_offset_mm``: residual offset of the star under
    nominal pointing (assumed). ``measured_focus_m``: focus of the measured runs, only used to model their degraded
    image. ``focus_window`` / ``focus_reference``: UTC window in which LST-1 was refocused to infinity on the star of
    ``focus_reference`` ("night/observation", the run of that star at 12 km); their DC levels give the focus gain.
    ``nsb_factor``: measured / model NSB (None: solved from the focus test). ``dark_mode``: how the dark patches are
    combined into the additive noise (``mean`` or ``min``). ``variance_floor``: keep the model's variance-estimator
    floor in the nominal white level (the data show none on LST-1). ``specific_mode``: what becomes of the noise that
    is specific to LST-1 once the common and additive parts are taken out: ``pointing`` scales it by
    ``pointing_sensitivity_ratio`` (it is the star's jitter on the pixel edge), ``keep`` leaves it as measured
    (pessimistic), ``zero`` drops it (optimistic). ``additive_scale`` scales the dark-patch noise (the VCSEL / electronics
    of LST-1's fast photometry chain and the sky): 1 keeps it, 0 assumes the future telescopes do not have it.
    """
    nominal_d80_mm: float = 38.0
    nominal_offset_mm: float = 4.9
    measured_focus_m: float = 12000.0
    focus_window: Tuple[str, str] = ("2026-03-08T22:20:40", "2026-03-08T22:23:00")
    focus_reference: str = "2026-03-08/HD-40626"
    halo_fraction: float = 0.0
    halo_sigma_mm: float = 60.0
    nsb_factor: Optional[float] = None
    nperseg: int = 1024
    dark_mode: str = "mean"
    variance_floor: bool = True
    specific_mode: str = "pointing"          # LST-1's own noise in the nominal state: pointing (x kappa) | keep (x 1) | zero
    additive_scale: float = 1.0              # factor on the dark-patch (additive) noise: 1 as measured, 0 none
    gap_factor: float = 2.5                  # a DC gap is below gap_factor x the 3rd percentile of the DC around the runs


# ───────────────────────────── DC star light ────────────────────────────────

def _unix(iso: str) -> float:
    return float(Time(iso, format="isot", scale="utc").unix)


def _off_star_windows(night, dc_key: str, cfg: NominalLSTConfig) -> Tuple[List[Tuple[float, float]], str]:
    """Windows where the target pixel is off the star: the dark patches of the night, else the gaps between runs."""
    patches = [o for o in night.observations.values() if o.has_cache and o.mag_B is None]
    if patches:
        return [tuple(float(x) for x in o.time_span()) for o in patches], "dark patches"
    from ..observations.dc_combine import load_dc_series

    spans = [o.time_span() for o in night.stars.values() if o.has_cache]
    a, b = min(s[0] for s in spans) - 600.0, max(s[1] for s in spans) + 600.0
    t, v = load_dc_series(night.dc_report, dc_key, 0)
    sel = (t >= a) & (t <= b)
    thr = cfg.gap_factor * float(np.percentile(v[sel], 3))
    return dc_gap_windows(night.dc_report, dc_key, a, b, thr), "gaps between runs"


def dc_run_table(log, nights, profiles: Sequence, cfg: NominalLSTConfig) -> pd.DataFrame:
    """
    One row per (night, run, channel) of ``profiles``: the median DC of the target pixel in the run's good time
    (``dc_on``) and off the star (``dc_off``, see ``_off_star_windows``; ``dc_off_lo/hi`` span the patches), the
    measured star/NSB of the DC ``dc_on / dc_off - 1``, the model's star/NSB at containment 1 (``model_star_over_nsb``,
    the run's airmass, throughput and colour), and ``ratio = measured / model = c x NSB_model / NSB_measured``.
    """
    from .min_size import model_budget

    by_key = {(p.night, p.observation, p.channel): p for p in profiles}
    rows = []
    for night in log.select(list(nights)):
        if night.dc_report is None:
            continue
        for ch in night.channels:
            tel = night.telescope(ch)
            wins, source = _off_star_windows(night, tel.dc_key, cfg)
            per_patch = [dc_levels(night.dc_report, tel.dc_key, [w]) for w in wins]
            off = float(np.nanmean(per_patch))
            for name, obs in night.stars.items():
                p = by_key.get((night.name, name, ch))
                if p is None or not obs.has_cache:
                    continue
                t0 = obs.time_span()[0]
                gt = obs.good_time
                win = (t0 + gt[0], t0 + gt[1]) if gt else tuple(obs.time_span())
                on = dc_levels(night.dc_report, tel.dc_key, [win])
                b = model_budget(replace(p, psf_containment=1.0), p.mag_B, p.teff_K)
                model = float(b["star_photons"] / b["nsb_photons"])
                rows.append(dict(night=night.name, observation=name, channel=ch, telescope=tel.name, mag_B=p.mag_B,
                                 dc_on=on, dc_off=off, dc_off_lo=float(np.nanmin(per_patch)),
                                 dc_off_hi=float(np.nanmax(per_patch)), off_source=source,
                                 star_over_nsb_dc=on / off - 1.0, model_star_over_nsb=model,
                                 ratio=(on / off - 1.0) / model))
    return pd.DataFrame(rows)


def focus_gain(night, dc_key: str, cfg: NominalLSTConfig, dc_on_reference: float, dc_off: float) -> float:
    """(infinity-focus DC - off) / (reference run DC - off) on the same star: the gain of refocusing to infinity."""
    inf = dc_levels(night.dc_report, dc_key, [(_unix(cfg.focus_window[0]), _unix(cfg.focus_window[1]))])
    return float((inf - dc_off) / (dc_on_reference - dc_off))


@dataclass
class ContainmentSolution:
    """Star offset and containment of the measured LST-1 runs, from the focus test and the DC ratios."""
    focus_gain: float
    r_reference_mm: float
    c_reference: float
    nsb_factor: float
    table: pd.DataFrame             # LST-1 rows of dc_run_table + c_run, r_run_mm


def solve_containments(table: pd.DataFrame, gain: float, cfg: NominalLSTConfig, channel: str = "B",
                       geometry: Optional[LSTGeometry] = None) -> ContainmentSolution:
    """
    The focus gain ``gain`` fixes the offset of the star in the reference run (smallest root of
    c_inf(r) / c_12km(r) = gain), hence its containment c_ref; the NSB factor is then c_ref / ratio_ref, and every
    LST-1 run has c_run = nsb_factor x ratio_run (the DC ratio is c x NSB_model / NSB_measured) and the offset r_run
    where the 12 km image has that containment.
    """
    g = geometry or lst_geometry()
    inf = lst_pixel_model(cfg.nominal_d80_mm, None, cfg.halo_fraction, cfg.halo_sigma_mm, g)
    f12 = lst_pixel_model(cfg.nominal_d80_mm, cfg.measured_focus_m, cfg.halo_fraction, cfg.halo_sigma_mm, g)
    lst = table[table["channel"] == channel].copy()
    night, obs = cfg.focus_reference.split("/")
    ref = lst[(lst["night"] == night) & (lst["observation"] == obs)]
    roots = offsets_for_ratio(inf, f12, gain)
    r_ref = roots[0] if roots else float("nan")
    c_ref = f12.containment(r_ref) if roots else float("nan")
    if cfg.nsb_factor is not None:
        factor = float(cfg.nsb_factor)
    elif roots and len(ref):
        factor = float(c_ref / ref["ratio"].iloc[0])
    else:
        factor = 1.0
    lst["c_run"] = factor * lst["ratio"]
    lst["r_run_mm"] = [offset_for_containment(f12, c) for c in lst["c_run"]]
    return ContainmentSolution(float(gain), float(r_ref), float(c_ref), factor, lst)


# ───────────────────────────── additive (sky-linked) noise ──────────────────

def nsb_white_level(profile) -> float:
    """White level [1/Hz] of the fractional PSD of the sky light alone (shot noise with F and the variance floor)."""
    import astropy.units as u
    from .min_size import FRAME_S
    from .snr import instrument_for

    instr = instrument_for(profile.telescope, profile.k_B)
    b = instr.noise_budget(profile.mag_B, profile.dt * u.s, airmass=profile.airmass, extinction=True,
                           throughput_factor=profile.throughput, psf_containment=1.0, scintillation=False,
                           variance_floor=False)
    F = instr.excess_noise_factor_per_telescope[instr.telescope_type]
    var = F ** 2 / float(b["nsb_photons"])
    if profile.variance_floor:
        k = instr.variance_estimator_k_per_telescope[instr.telescope_type]
        var += 2.0 * k / instr.variance_estimator_n_samples / max(1.0, profile.dt / FRAME_S)
    return 2.0 * var / profile.fs


def dark_additive_psd(dark_lcs: Sequence[LightCurve], profile, nperseg_target: int = 4096,
                      mode: str = "mean") -> Dict[str, np.ndarray]:
    """
    Fractional PSD (relative to the sky level) of dark-patch light curves, already binned to the profile's cadence,
    minus the white level of the noise model of the sky alone: the noise that is there without any star
    (VCSEL, electronics, sky variations). ``mode``: ``mean`` or ``min`` of the patches. Returns freq, S (>= 0),
    and the PSD of each patch.
    """
    from .spectra import lightcurve_psd

    psds = []
    for lc in dark_lcs:
        f, p = lightcurve_psd(lc, nperseg_target)
        psds.append(p)
    stack = np.array(psds)
    combined = stack.mean(axis=0) if mode == "mean" else stack.min(axis=0)
    if mode not in ("mean", "min"):
        raise ValueError(f"unknown dark_mode {mode!r} (mean | min)")
    return {"freq": f, "S": np.clip(combined - nsb_white_level(profile), 0.0, None), "patches": stack}


# ───────────────────────────── decomposition and nominal profiles ───────────

@dataclass
class RunDecomposition:
    """
    The noise PSD of one measured LST-1 run in star units on ``freq``, split into the parts that move differently
    to the nominal state: ``white`` (shot, scintillation and floor of the model at the run's actual containment),
    ``additive`` (the dark-patch noise referred to the star, D x ((1 - sf) / sf)^2), ``common`` (shared with the other
    telescopes, three-cornered hat) and ``specific`` (the rest, LST-1's own).
    """
    night: str
    observation: str
    freq: np.ndarray
    total: np.ndarray
    white: np.ndarray
    additive: np.ndarray
    common: np.ndarray
    specific: np.ndarray
    star_fraction: float
    c_run: float
    r_run_mm: float


def on_grid(freq: np.ndarray, spectrum: Mapping[str, np.ndarray]) -> np.ndarray:
    """A spectrum {"freq", "S"} (``dark_additive_psd``) on ``freq``; the runs' grids differ by ~1e-4 (their cadence)."""
    return np.interp(freq, spectrum["freq"], spectrum["S"])


def decompose_lst_run(profile, lcs: Mapping[str, LightCurve], star_fractions: Mapping[str, float],
                      dark: Mapping[str, np.ndarray], c_run: float, r_run_mm: float, cfg: NominalLSTConfig,
                      channel: str = "B", others: Tuple[str, str] = ("A", "C")) -> RunDecomposition:
    """
    Split the measured noise of one LST-1 run (``profile``; ``lcs``: its three binned, good-time light curves by
    channel; ``star_fractions``: the three measured star fractions) into the parts of ``RunDecomposition``.
    ``dark``: the net dark-patch PSD (``dark_additive_psd``).
    """
    from .min_size import MinSizeConfig, TargetStar, model_budget, noise_psd

    star = TargetStar("run", profile.mag_B, 0.03, profile.teff_K or 10000.0)
    star_fractions = {**star_fractions, channel: float(profile.star_fraction)}      # the run's own, as its excess was made
    total = noise_psd(profile, star, MinSizeConfig(excess_scaling="star"))
    actual = model_budget(replace(profile, psf_containment=float(c_run)), profile.mag_B, profile.teff_K)
    white = np.full_like(total, 2.0 * float(actual["sigma_total"]) ** 2 / profile.fs)
    sf = float(profile.star_fraction)
    additive = on_grid(profile.freq, dark) * ((1.0 - sf) / sf) ** 2
    hat = common_noise_psd(lcs, channel, others, cfg.nperseg, star_fractions)
    common = np.interp(profile.freq, hat["freq"], hat["S_common"])
    specific = np.clip(total - white - additive - common, 0.0, None)
    return RunDecomposition(profile.night, profile.observation, profile.freq, total, white, additive, common,
                            specific, sf, float(c_run), float(r_run_mm))


def pointing_sensitivity_ratio(r_run_mm: float, cfg: NominalLSTConfig, geometry: Optional[LSTGeometry] = None) -> float:
    """
    kappa = (d ln c / dr at infinity focus, r_nom)^2 / (d ln c / dr at the measured focus, r_run)^2: the factor by
    which a noise that is the star's jitter on the pixel edge is smaller in the nominal state.
    """
    g = geometry or lst_geometry()
    inf = lst_pixel_model(cfg.nominal_d80_mm, None, cfg.halo_fraction, cfg.halo_sigma_mm, g)
    f12 = lst_pixel_model(cfg.nominal_d80_mm, cfg.measured_focus_m, cfg.halo_fraction, cfg.halo_sigma_mm, g)
    s_nom, s_run = inf.dlnc_dr(cfg.nominal_offset_mm), f12.dlnc_dr(r_run_mm)
    return float((s_nom / s_run) ** 2) if np.isfinite(s_run) and s_run != 0 else float("nan")


def nominal_lst_profile(profile, decomposition: RunDecomposition, nsb_factor: float, dark: Mapping[str, np.ndarray],
                        cfg: NominalLSTConfig, geometry: Optional[LSTGeometry] = None):
    """
    The NoiseProfile of the same run under nominal conditions: containment of a Gaussian PSF (D80) at the residual
    offset, throughput and airmass of the run, the model's white level (with the floor if ``cfg.variance_floor``),
    ``S_excess`` = common + kappa x specific, and ``S_additive`` = nsb_factor^2 x the dark-patch PSD (``noise_psd``
    scales it with the model's sky/star ratio of the target star, and nsb_factor turns the model's sky into the
    measured one).
    """
    from .min_size import _star_fraction, model_budget

    g = geometry or lst_geometry()
    inf = lst_pixel_model(cfg.nominal_d80_mm, None, cfg.halo_fraction, cfg.halo_sigma_mm, g)
    if cfg.specific_mode not in ("pointing", "keep", "zero"):
        raise ValueError(f"unknown specific_mode {cfg.specific_mode!r} (pointing | keep | zero)")
    kappa = {"keep": 1.0, "zero": 0.0}.get(cfg.specific_mode)
    if kappa is None:
        kappa = pointing_sensitivity_ratio(decomposition.r_run_mm, cfg, g)
        kappa = 0.0 if not np.isfinite(kappa) else kappa
    nominal = replace(profile, psf_containment=float(inf.containment(cfg.nominal_offset_mm)), variance_floor=cfg.variance_floor,
                      S_excess=np.clip(decomposition.common + kappa * decomposition.specific, 0.0, None),
                      S_additive=float(cfg.additive_scale) * float(nsb_factor) ** 2 * on_grid(profile.freq, dark),
                      S_excess_blocks=None, block_freq=None, white_sigma=None, sf_source="model")
    sf_model = _star_fraction(model_budget(nominal, nominal.mag_B, nominal.teff_K))
    return replace(nominal, star_fraction_model=sf_model, star_fraction=sf_model)


@dataclass
class NominalLSTResult:
    """Everything ``build_nominal_lst`` measures, for the report: tables, the dark-patch noise, the decompositions."""
    table: pd.DataFrame                       # dc_run_table of every channel
    solution: ContainmentSolution
    dark: Dict[str, np.ndarray]               # {"freq", "S", "patches"} of ``dark_additive_psd``
    decompositions: List[RunDecomposition]
    profiles: List                            # nominal LST-1 NoiseProfiles, one per measured LST-1 run


def build_nominal_lst(log, nights: Sequence[str], profiles: Sequence, cfg: Optional[NominalLSTConfig] = None, *,
                      bin_samples: int = 10, progress=None) -> NominalLSTResult:
    """
    The nominal LST-1 profile of every LST-1 run among ``profiles`` (measured, ``min_size.measure_noise_profiles``):

    1. DC table of the runs and the focus gain of the infinity-focus test -> containment of each run and the NSB factor;
    2. noise of the dark patches (the additive part, from the first night that has any) on LST-1;
    3. per run, the decomposition into white / additive / common / specific, and the nominal profile.

    Needs the observation data (light curves and DC reports), so it is slow-ish; the result is
    ``min_size.save_profiles(result.profiles, path)`` material.
    """
    from ..observations.photometry import good_time_lightcurve
    from .mimic import bin_lightcurve

    cfg = cfg or NominalLSTConfig()
    say = progress or (lambda m: None)
    by_key = {(p.night, p.observation, p.channel): p for p in profiles}
    table = dc_run_table(log, nights, profiles, cfg)
    ref_night, ref_obs = cfg.focus_reference.split("/")
    night_ref = next(n for n in log.select([ref_night]))
    row = table[(table["channel"] == "B") & (table["night"] == ref_night) & (table["observation"] == ref_obs)].iloc[0]
    gain = focus_gain(night_ref, night_ref.telescope("B").dc_key, cfg, row["dc_on"], row["dc_off"])
    solution = solve_containments(table, gain, cfg)
    say(f"focus gain {gain:.3f}: reference offset {solution.r_reference_mm:.1f} mm, NSB factor {solution.nsb_factor:.2f}")

    dark = None
    for night in log.select(list(nights)):
        patches = [o for o in night.observations.values() if o.has_cache and o.mag_B is None]
        lst_profile = next((p for p in profiles if p.night == night.name and p.channel == "B"), None)
        if patches and lst_profile is not None:
            lcs = [bin_lightcurve(o.lightcurve("B"), bin_samples) for o in patches]
            dark = dark_additive_psd(lcs, lst_profile, mode=cfg.dark_mode)
            say(f"dark patches of {night.name}: {[o.name for o in patches]}")
            break
    if dark is None:
        raise ValueError("no dark patch among the nights: the additive noise cannot be measured")

    decomps, nominal = [], []
    for night in log.select(list(nights)):
        for name, obs in night.stars.items():
            p = by_key.get((night.name, name, "B"))
            run = solution.table[(solution.table["night"] == night.name) & (solution.table["observation"] == name)]
            if p is None or not obs.has_cache or run.empty:
                continue
            lcs = {ch: bin_lightcurve(good_time_lightcurve(obs.lightcurve(ch), obs.good_time), bin_samples)
                   for ch in ("A", "B", "C")}
            sfs = {ch: by_key[(night.name, name, ch)].star_fraction for ch in ("A", "B", "C")}
            d = decompose_lst_run(p, lcs, sfs, dark, float(run["c_run"].iloc[0]), float(run["r_run_mm"].iloc[0]), cfg)
            decomps.append(d)
            nominal.append(nominal_lst_profile(p, d, solution.nsb_factor, dark, cfg))
            say(f"{night.name} {name}: c_run {d.c_run:.2f}, r {d.r_run_mm:.1f} mm")
    return NominalLSTResult(table, solution, dark, decomps, nominal)
