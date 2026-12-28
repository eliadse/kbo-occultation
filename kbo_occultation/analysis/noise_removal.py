# kbo_occultation/analysis/noise_removal.py
"""
Which noise-removal method loses the least detection power?

Superseded for the method ranking by notebooks/noise_removal_full_run.ipynb: the full-run section at the end of this module
(``build_methods_full``, ``full_run_tables``, ``summarize_full_run``, ``rank_methods``). The good-time comparison below
(``run_comparison``) still produces the real-candidate list the minimum-size scripts read.

Figure of merit: the detection efficiency eps(R, mag) at a fixed real-data
false-alarm rate. For every method:

1. correct the real run, blind-search it (the same search and empirical
   normalisation as analysis.mimic) and read off the SNR threshold whose
   *real-data* single-telescope FAR equals ``far_per_hr``;
2. inject the star-only occultation (no dimming of the sky background and
   pedestal) at random times into the raw run, apply the method, search with
   the template as the method reshapes it, and count the injections
   recovered above that threshold.

Methods (``build_methods``): Butterworth cutoff scan, PSD-whitened matched
filter, DC detrend window scan, DC FFT swap (crossover <= 0.8 x DC Nyquist,
raised-cosine transition, tapered ends), and the DC despike used as a veto
rather than a correction. Cross-telescope common-mode subtraction is not
offered on purpose: a real event is itself common-mode within <= 8 ms.

Speed trick, exact for every method here: each correction is affine in the
signal (Butterworth, fixed-response whitening, division by a fixed DC trend,
the DC swap). The injected run is therefore
``C(real) + [C(seg * template) - C(seg)]`` on a +-``segment_s`` window, and
only that window needs to be re-corrected and re-searched.
"""

from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy.ndimage import uniform_filter1d

from ..config import DC_CUT_HZ, ORM_ARRAY, ArrayConfig
from ..observations.dc_combine import (combine_fast_and_dc, combine_lightcurve_with_dc, detrend_lightcurve_with_dc,
                                       flag_dc_excursions, interpolate_dc_to_fast, load_dc_series,
                                       mask_near_times)
from ..observations.filtering import highpass_lightcurve
from ..observations.photometry import LightCurve, good_time_lightcurve
from ..simulation.kinematics import EARTH_SEMIMAJOR_AXIS_AU, shadow_velocity_opposition
from .excursions import dc_excursion_intervals, fill_intervals, flag_excursions, interval_fraction, intervals_mask
from .injection import inject_occultation
from .matched_filter import MAX_DURATION_RATIO
from .mimic import (MimicConfig, _template_duration, bin_lightcurve, search_lightcurve,
                    search_templates, star_bank, star_mas_for)
from .spectra import lightcurve_psd
from ..simulation.instruments import instrument_for

BUTTERWORTH_CUTOFFS_HZ = (0.3, 0.5, 1.0, 2.0, 3.0)
DC_DETREND_WINDOWS_S = (2.0, 5.0, 10.0)
SWAP_DETREND_WINDOWS_S = (2.0, 3.0, 5.0, 10.0)   # swap first, then DC detrend


@dataclass
class Method:
    """
    A named correction. ``veto_times`` (unix s) reject candidates within ``veto_pad_s``; ``veto_intervals``
    ((n, 2) unix s) reject those inside. ``template_correct`` is the correction the template bank is reshaped with
    (default: ``correct``; the excursion cleaners reshape with their base correction alone, see
    ``build_methods_full``). ``clean_intervals``: the stretches ``correct`` interpolates over (reported only).
    ``search_as``: the name of a method with the same correction, whose search this one reuses (only the veto differs).
    """
    name: str
    correct: Callable[[LightCurve], LightCurve]
    veto_times: Optional[np.ndarray] = None
    veto_pad_s: float = 1.0
    needs_dc: bool = False
    template_correct: Optional[Callable[[LightCurve], LightCurve]] = None
    veto_intervals: Optional[np.ndarray] = None
    clean_intervals: Optional[np.ndarray] = None
    search_as: Optional[str] = None


# ───────────────────────────── whitening ────────────────────────────────────

def whitening_response(lc: LightCurve, n_fft: int, nperseg_target: int = 2 ** 16,
                       smooth_bins: int = 5) -> np.ndarray:
    """
    Gain H(f) (length n_fft//2+1) of the filter that whitens ``lc``'s noise:
    H = sqrt(S_white / S(f)), S_white the median PSD above 100 Hz (or above
    the upper third of the band if the Nyquist is lower), H <= 1 so that the
    white floor passes unchanged and the red noise is suppressed. H(0) = 0
    (the mean is handled by the caller).
    """
    return _gain_on_grid(*_whitening_spectrum(lc, nperseg_target, smooth_bins), n_fft, lc.dt)


def _whitening_spectrum(lc: LightCurve, nperseg_target: int = 2 ** 16, smooth_bins: int = 5):
    """(f, smoothed PSD, white level) of ``lc``: what ``whitening_response`` needs, before the FFT grid."""
    f, psd = lightcurve_psd(lc, nperseg_target)
    psd = np.convolve(psd, np.ones(smooth_bins) / smooth_bins, mode="same") if smooth_bins > 1 else psd
    fs = 1.0 / lc.dt
    floor_sel = f >= min(100.0, 0.66 * fs / 2.0)
    s_white = float(np.median(psd[floor_sel])) if floor_sel.any() else float(np.min(psd[psd > 0]))
    return f, psd, s_white


def _gain_on_grid(f: np.ndarray, psd: np.ndarray, s_white: float, n_fft: int, dt: float) -> np.ndarray:
    grid = np.fft.rfftfreq(n_fft, d=dt)
    s_grid = np.interp(grid, f, np.maximum(psd, 1e-300))
    h = np.sqrt(np.minimum(1.0, s_white / s_grid))
    h[0] = 0.0
    return h


def make_whitener(reference: LightCurve) -> Callable[[LightCurve], LightCurve]:
    """
    LightCurve -> LightCurve applying the whitening response measured on
    ``reference`` (the real run) to any series on the same cadence. The mean
    is kept, so the result is still a flux near the original level.
    """
    cache: Dict[int, np.ndarray] = {}

    def apply(lc: LightCurve) -> LightCurve:
        n = len(lc.signal)
        if n not in cache:
            cache[n] = whitening_response(reference, n)
        x = np.asarray(lc.signal, dtype=float)
        mean = x.mean()
        y = np.fft.irfft(np.fft.rfft(x - mean) * cache[n], n=n) + mean
        return LightCurve(lc.time, y, meta=dict(lc.meta, correction="psd_whitened"))

    return apply


def swap_then_detrend(lc: LightCurve, dc_report: str, dc_key: str, window_s: float,
                      cut_hz: Optional[float] = None) -> LightCurve:
    """
    DC FFT swap, then division by the smoothed DC trend. ``cut_hz=None`` puts the
    crossover at the Nyquist frequency of this DC series (0.5 / median cadence), bypassing the
    library's 0.8 x Nyquist check on purpose; otherwise it is the given crossover.
    """
    dc_time, dc_value = load_dc_series(dc_report, telescope=dc_key)
    cut = 0.5 / float(np.median(np.diff(dc_time))) if cut_hz is None else cut_hz
    combined = combine_fast_and_dc(lc.time, lc.signal, interpolate_dc_to_fast(lc.time, dc_time, dc_value), cut)
    swapped = LightCurve(lc.time, combined, meta=dict(lc.meta))
    return detrend_lightcurve_with_dc(swapped, dc_report, telescope=dc_key, smooth_window_s=window_s)


# ───────────────────────────── method registry ──────────────────────────────

def build_methods(reference: LightCurve, dc_report: Optional[str], dc_key: str,
                  include: Optional[Sequence[str]] = None) -> Dict[str, Method]:
    """
    All comparison methods for one telescope's run. ``include`` filters by
    name. DC methods are left out when there is no DC report.
    """
    methods: Dict[str, Method] = {"raw": Method("raw", lambda lc: lc)}
    for fc in BUTTERWORTH_CUTOFFS_HZ:
        methods[f"butter_{fc:g}Hz"] = Method(
            f"butter_{fc:g}Hz", lambda lc, fc=fc: highpass_lightcurve(lc, fc))
    methods["whitened"] = Method("whitened", make_whitener(reference))
    if dc_report:
        for w in DC_DETREND_WINDOWS_S:
            methods[f"dc_detrend_{w:g}s"] = Method(
                f"dc_detrend_{w:g}s",
                lambda lc, w=w: detrend_lightcurve_with_dc(lc, dc_report, telescope=dc_key, smooth_window_s=w),
                needs_dc=True)
        for w in SWAP_DETREND_WINDOWS_S:
            methods[f"swapnyq_detrend_{w:g}s"] = Method(
                f"swapnyq_detrend_{w:g}s",
                lambda lc, w=w: swap_then_detrend(lc, dc_report, dc_key, w), needs_dc=True)
        for w in (2.0, 5.0):
            methods[f"swapcfg_detrend_{w:g}s"] = Method(
                f"swapcfg_detrend_{w:g}s",
                lambda lc, w=w: swap_then_detrend(lc, dc_report, dc_key, w, DC_CUT_HZ[dc_key]), needs_dc=True)
        methods["dc_swap"] = Method(
            "dc_swap", lambda lc: combine_lightcurve_with_dc(lc, dc_report, DC_CUT_HZ[dc_key], telescope=dc_key),
            needs_dc=True)
        try:
            t, v = load_dc_series(dc_report, telescope=dc_key, pixel=0)
            sel = (t >= reference.time[0] - 120) & (t <= reference.time[-1] + 120)
            t, v = t[sel], v[sel]
            flagged = t[flag_dc_excursions(t, v)] if len(t) >= 5 else np.array([])
            methods["dc_despike_veto"] = Method("dc_despike_veto", lambda lc: lc, veto_times=flagged,
                                                needs_dc=True)
        except (ValueError, KeyError, IndexError):
            pass
    if include is not None:
        methods = {k: m for k, m in methods.items() if k in include}
    return methods


# ───────────────────────────── core computations ────────────────────────────

@dataclass
class ComparisonConfig:
    mimic: MimicConfig = field(default_factory=MimicConfig)
    far_per_hr: float = 1.0            # real-data single-telescope false alarms per hour
    n_trials: int = 20                 # injections per (run, channel, radius, method)
    segment_s: float = 60.0            # half-width of the re-corrected / re-searched window
    snr_floor: float = 3.0             # candidates below this are never listed
    edge_margin_s: float = 1.0         # array injections stay this far (plus the pattern) inside the good time
    peak_window_s: float = 0.05        # array injections: window around t0 for the peak SNR
    seed: int = 0
    methods: Optional[Sequence[str]] = None


def _crop(lc: LightCurve, a: int, b: int) -> LightCurve:
    return LightCurve(lc.time[a:b], lc.signal[a:b], meta=dict(lc.meta))


def _vetoed(times: np.ndarray, method: Method) -> np.ndarray:
    times = np.atleast_1d(np.asarray(times, dtype=float))
    out = np.zeros(len(times), dtype=bool)
    if method.veto_times is not None and len(method.veto_times):
        out |= mask_near_times(times, method.veto_times, method.veto_pad_s)
    if method.veto_intervals is not None and len(method.veto_intervals):
        out |= intervals_mask(times, method.veto_intervals)
    return out


def reshaped_templates(lc: LightCurve, method: Method, templates, v_mps: float, cfg: ComparisonConfig):
    """
    {radius: (t, intensity)} as the method reshapes it: the template is
    injected into a flat record, corrected, and the correction of the flat
    record alone is subtracted (so an additive DC trend does not leak in).
    Uses ``method.template_correct`` when set (the excursion cleaners: their
    base correction alone, since the cleaner is the identity outside its
    intervals and could erase a template that happens to sit in one).
    """
    correct = method.template_correct or method.correct
    n_half = int(cfg.segment_s / lc.dt)
    mid = len(lc.time) // 2
    seg = _crop(lc, max(0, mid - n_half), min(len(lc.time), mid + n_half))
    flat = LightCurve(seg.time, np.ones_like(seg.signal, dtype=float), meta=dict(lc.meta))
    base = correct(flat).signal
    t0 = float(seg.time[len(seg.time) // 2])
    out = {}
    for radius, (tt, ti) in templates.items():
        inj = inject_occultation(flat.time, flat.signal, tt * v_mps, ti, v_mps, t0_s=t0)
        corr = correct(LightCurve(inj.time, inj.injected_signal, meta=dict(lc.meta))).signal
        shape = 1.0 + (corr - base) / np.mean(base)
        half = max(abs(tt.min()), abs(tt.max())) + 1.5   # keep the filter's ringing, stay a compact template
        sel = np.abs(flat.time - t0) <= half
        out[radius] = (flat.time[sel] - t0, shape[sel])
    return out


def real_candidates(lc_full: LightCurve, method: Method, templates_m, dur: float, good_time,
                    cfg: ComparisonConfig):
    """Blind search of the corrected, good-time-cropped, binned real run."""
    corrected = bin_lightcurve(good_time_lightcurve(method.correct(lc_full), good_time), cfg.mimic.bin_samples)
    rows, _, _ = search_lightcurve(corrected, templates_m, cfg.snr_floor, dur, cfg.mimic.sigma_window_s,
                                   sigma_method=cfg.mimic.sigma_method,
                                   baseline_method=cfg.mimic.baseline_method)
    rows = [r for r in rows if not _vetoed([r["time_s"]], method)[0]]
    return rows, len(corrected.time) * corrected.dt


def threshold_for_far(snrs: np.ndarray, hours: float, far_per_hr: float, floor: float) -> float:
    """Smallest SNR (>= floor) whose real-data rate is <= far_per_hr."""
    if hours <= 0:
        return float("nan")
    s = np.sort(np.asarray(snrs, dtype=float))
    allowed = int(np.floor(far_per_hr * hours))
    if len(s) <= allowed:
        return floor
    # the (allowed+1)-th largest candidate must lie below the threshold
    return float(np.nextafter(s[len(s) - allowed - 1], np.inf))


def injection_efficiency(lc_full: LightCurve, method: Method, corrected_full: LightCurve, templates_raw,
                         templates_m, v_mps: float, star_fraction: float, good_time,
                         threshold: float, cfg: ComparisonConfig, rng: np.random.Generator,
                         radii: Sequence[float]) -> Dict[float, float]:
    """eps(R): fraction of star-only injections recovered above ``threshold``. Superseded for the method ranking by notebooks/noise_removal_full_run.ipynb."""
    dur = _template_duration(templates_raw)
    tol = max(dur, 2.0 * cfg.mimic.bin_samples * lc_full.dt)
    t_lo, t_hi = lc_full.time[0], lc_full.time[-1]
    if good_time is not None:
        t_lo, t_hi = lc_full.time[0] + good_time[0], lc_full.time[0] + good_time[1]
    lo, hi = t_lo + cfg.segment_s, t_hi - cfg.segment_s
    if hi <= lo:
        return {r: float("nan") for r in radii}
    n_half = int(cfg.segment_s / lc_full.dt)
    t0s = rng.uniform(lo, hi, cfg.n_trials)
    hits = {r: 0 for r in radii}
    for t0 in t0s:
        c = int(round((t0 - lc_full.time[0]) / lc_full.dt))
        a, b = max(0, c - n_half), min(len(lc_full.time), c + n_half)
        seg = _crop(lc_full, a, b)
        clean = method.correct(seg).signal
        base_seg = corrected_full.signal[a:b]
        veto = bool(_vetoed([t0], method)[0])
        for radius in radii:
            tt, ti = templates_raw[radius]
            inj = inject_occultation(seg.time, seg.signal, tt * v_mps, ti, v_mps, t0_s=float(t0),
                                     star_fraction=star_fraction)
            corr = method.correct(LightCurve(seg.time, inj.injected_signal, meta=dict(seg.meta))).signal
            window = LightCurve(seg.time, base_seg + (corr - clean), meta=dict(seg.meta))
            window = bin_lightcurve(window, cfg.mimic.bin_samples)
            rows, _, _ = search_lightcurve(window, {radius: templates_m[radius]}, threshold, dur,
                                           cfg.mimic.sigma_window_s, sigma_method=cfg.mimic.sigma_method,
                                           baseline_method=cfg.mimic.baseline_method)
            ok = any(abs(r["time_s"] - t0) <= tol and r["snr"] >= threshold for r in rows)
            hits[radius] += int(ok and not veto)
    return {r: hits[r] / len(t0s) for r in radii}


# ───────────────────────────── array injections ─────────────────────────────

def shadow_direction_enu(ra_deg: Optional[float], dec_deg: Optional[float], t_unix: float,
                         distance_au: float = 39.0) -> Optional[np.ndarray]:
    """
    Unit ENU vector of the shadow's drift at the site (Earth-reflex convention, the one used for
    coincidence timing), or None when the star's coordinates are unknown.
    """
    if ra_deg is None or dec_deg is None:
        return None
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    from ..observations.cc_reports import site_location
    from ..simulation.kinematics import shadow_velocity_from_target
    kin = shadow_velocity_from_target(SkyCoord(ra_deg * u.deg, dec_deg * u.deg), Time(t_unix, format="unix"),
                                      distance_au, include_kbo_orbit=False, location=site_location())
    return kin.direction_enu


def shadow_offsets_s(direction_enu: Optional[np.ndarray], channels: Sequence[str], v_mps: float,
                     rng: Optional[np.random.Generator] = None, array: ArrayConfig = ORM_ARRAY) -> Dict[str, float]:
    """
    Time at which the shadow reaches each telescope relative to the first of ``channels``:
    baseline . v_hat / v. With an unknown direction (None) a horizontal azimuth is drawn from
    ``rng`` (isotropic), as the coincidence tolerance assumes.
    """
    if direction_enu is None:
        az = (rng or np.random.default_rng()).uniform(0.0, 2.0 * np.pi)
        v_hat = np.array([np.sin(az), np.cos(az), 0.0])
    else:
        v_hat = np.asarray(direction_enu, dtype=float)
        v_hat = v_hat / np.linalg.norm(v_hat)
    ref = channels[0]
    return {ch: float(np.dot(array.baseline_enu_m(ref, ch), v_hat)) / v_mps for ch in channels}


def injection_efficiency_array(lcs_full: Dict[str, LightCurve], methods: Dict[str, Method],
                               patterns: Dict[str, Dict[float, Tuple[np.ndarray, np.ndarray]]],
                               templates_m: Dict[str, dict], dur: float, v_mps: float,
                               star_fractions, good_time, cfg: ComparisonConfig,
                               rng: np.random.Generator, radii: Sequence[float], *,
                               direction_enu: Optional[np.ndarray] = None,
                               corrected_full: Optional[Dict[str, LightCurve]] = None,
                               array: ArrayConfig = ORM_ARRAY, matched: bool = False,
                               max_chi2_reduced: Optional[float] = None,
                               candidate_window_s: Optional[float] = None) -> Tuple[List[dict], List[dict]]:
    """
    Star-only injections of the same event into every channel of one run, searched as the real
    data are (``real_candidates``: corrected, good-time cropped, binned, blind search with the
    reshaped template bank), so any threshold and any k-of-n coincidence can be read off afterwards.

    All arguments but ``dur``, ``v_mps``, ``good_time``, ``cfg``, ``rng``, ``radii`` and
    ``direction_enu`` are dicts keyed by channel. ``patterns[ch][R] = (x_m, I)`` is the injected
    pattern (any instrument response), ``templates_m[ch]`` the bank as the method reshapes it,
    ``dur`` the raw template duration of the real search. The same random event times are used
    for all channels; each channel's pattern is shifted by the shadow travel time
    (``shadow_offsets_s``, a new random azimuth per trial when ``direction_enu`` is None).
    Same affine trick as ``injection_efficiency``: only a +-``segment_s`` window is re-corrected.
    ``matched``: the event of each radius is searched with the template of that radius alone
    (``templates_m[ch][radius]``), not with the best of the bank.
    ``star_fractions``: {channel: float}, one float for every channel, or a callable
    ``(channel, t0) -> float`` (a star fraction that follows the run, e.g. ``LocalStarFraction``).
    ``max_chi2_reduced``: shape veto inside the search (``search_lightcurve``); None keeps every candidate.
    ``candidate_window_s``: the candidates table keeps those within this time of the event (default: the
    template duration, at least 2 bins).

    Returns ``(trials, candidates)`` row lists. trials: one row per (trial, channel, radius) with
    t0_s, offset_s, star_fraction, peak_snr / peak_dt_s (largest SNR of the bank within
    ``cfg.peak_window_s`` of the event, above the floor or not). candidates: every blind-search
    candidate within max(dur, 2 bins) of the event (time_s, dt_s, snr, chi2_reduced, template radius, duration_ratio:
    NaN when ``cfg.mimic.duration_stretch`` is None).
    """
    channels = list(lcs_full)
    corrected_full = corrected_full or {ch: methods[ch].correct(lcs_full[ch]) for ch in channels}
    t_lo = max(lcs_full[ch].time[0] + (good_time[0] if good_time is not None else 0.0) for ch in channels)
    t_hi = min(min(lcs_full[ch].time[0] + good_time[1], lcs_full[ch].time[-1]) if good_time is not None
               else lcs_full[ch].time[-1] for ch in channels)
    half_pattern = max(float(np.abs(x).max()) for ch in channels for x, _ in patterns[ch].values()) / v_mps
    margin = half_pattern + cfg.edge_margin_s
    if t_hi - t_lo <= 2.0 * margin:
        return [], []
    t0s = rng.uniform(t_lo + margin, t_hi - margin, cfg.n_trials)
    bin_n = cfg.mimic.bin_samples
    tol = max(dur, 2.0 * bin_n * lcs_full[channels[0]].dt) if candidate_window_s is None else candidate_window_s
    if callable(star_fractions):
        sf_of = star_fractions
    elif isinstance(star_fractions, dict):
        sf_of = lambda ch, t0: star_fractions[ch]
    else:
        sf_of = lambda ch, t0: float(star_fractions)
    trials, cands = [], []
    for k, t0 in enumerate(t0s):
        offsets = shadow_offsets_s(direction_enu, channels, v_mps, rng, array)
        for ch in channels:
            lc, method = lcs_full[ch], methods[ch]
            t0c = float(t0 + offsets[ch])
            n_half = int(cfg.segment_s / lc.dt)
            c = int(round((t0 - lc.time[0]) / lc.dt))
            a, b = max(0, c - n_half), min(len(lc.time), c + n_half)
            seg = _crop(lc, a, b)
            clean = method.correct(seg).signal
            base = np.asarray(corrected_full[ch].signal[a:b], dtype=float)
            keep = (seg.time >= t_lo) & (seg.time <= t_hi)
            sf = float(sf_of(ch, t0c))
            for radius in radii:
                x_m, intensity = patterns[ch][radius]
                inj = inject_occultation(seg.time, seg.signal, x_m, intensity, v_mps, t0_s=t0c,
                                         star_fraction=sf)
                corr = method.correct(LightCurve(seg.time, inj.injected_signal, meta=dict(seg.meta))).signal
                window = bin_lightcurve(LightCurve(seg.time[keep], (base + (corr - clean))[keep],
                                                   meta=dict(seg.meta)), bin_n)
                bank_r = {float(radius): templates_m[ch][float(radius)]} if matched else templates_m[ch]
                rows, _, calib = search_lightcurve(window, bank_r, cfg.snr_floor, dur,
                                                   cfg.mimic.sigma_window_s, sigma_method=cfg.mimic.sigma_method,
                                                   baseline_method=cfg.mimic.baseline_method,
                                                   peak_near=(t0c, cfg.peak_window_s),
                                                   max_chi2_reduced=max_chi2_reduced,
                                                   duration_stretch=cfg.mimic.duration_stretch)
                trials.append({"trial": k, "channel": ch, "radius_m": float(radius), "t0_s": t0c,
                               "offset_s": offsets[ch], "star_fraction": sf,
                               "peak_snr": calib["peak_snr"], "peak_dt_s": calib["peak_time"] - t0c})
                cands.extend({"trial": k, "channel": ch, "radius_m": float(radius), "t0_s": t0c,
                              "time_s": r["time_s"], "dt_s": r["time_s"] - t0c, "snr": r["snr"],
                              "chi2_reduced": r["chi2_reduced"], "template_radius_m": r["radius_m"],
                              "duration_ratio": r.get("duration_ratio", np.nan)}
                             for r in rows if abs(r["time_s"] - t0c) <= tol)
    return trials, cands


def star_fraction_for(obs, telescope_type: str = "MAGIC", bin_s: float = 524.288e-6) -> float:
    """S / (S + B) from the instrument model; 1.0 when the magnitude is unknown."""
    if getattr(obs, "mag_B", None) is None:
        return 1.0
    try:
        import astropy.units as u
        from ..simulation.instruments import Instrument
        b = Instrument(telescope_type).noise_budget(obs.mag_B, bin_s * u.s)
        return float(b["star_photons"] / (b["star_photons"] + b["nsb_photons"]))
    except Exception:
        return 1.0


def run_comparison(log, nights=None, cfg: Optional[ComparisonConfig] = None, *,
                   include_excluded: bool = False, progress: Optional[Callable[[str], None]] = None):
    """
    Efficiency at fixed real-data FAR for every method on the selected runs.
    Superseded for the method ranking by notebooks/noise_removal_full_run.ipynb; still the source of real_candidates.csv.

    Returns ``(thresholds, efficiency, candidates)`` DataFrames:
    thresholds: one row per method (pooled over runs and channels);
    efficiency: night, observation, channel, mag_B, method, radius_m, efficiency, threshold;
    candidates: every real candidate above ``snr_floor`` per method (with the angular radius ``star_mas`` of the
    template bank of its star, to tell lists made with another bank).
    """
    cfg = cfg or ComparisonConfig()
    say = progress or (lambda m: None)
    rng = np.random.default_rng(cfg.seed)
    v = shadow_velocity_opposition(cfg.mimic.distance_au + EARTH_SEMIMAJOR_AXIS_AU)
    reference = search_templates(cfg.mimic, v)                  # radii and span are those of every star's bank
    radii = list(reference)
    dur = _template_duration(reference)

    jobs = []     # (night, obs, ch, lc_full, methods, templates_m)
    cand_rows, hours_by_method = [], {}
    snr_by_method: Dict[str, List[float]] = {}
    for night in log.select(nights, include_excluded):
        for obs in night.stars.values():
            if not obs.has_cache:
                continue
            star_mas = star_mas_for(cfg.mimic, obs)
            for ch in night.channels:
                lc_full = obs.lightcurve(ch)
                dc_key = night.telescope(ch).dc_key
                templates_raw = star_bank(cfg.mimic, obs, v, instrument_for(     # this star's size, this telescope's response
                    night.telescope(ch).name, filter_type=getattr(night, "optical_filter", None)))
                methods = build_methods(lc_full, night.dc_report, dc_key, cfg.methods)
                for name, m in methods.items():
                    say(f"{night.name} {obs.name} {ch} {name}: real search")
                    try:
                        tm = reshaped_templates(lc_full, m, templates_raw, v, cfg)
                        rows, live = real_candidates(lc_full, m, tm, dur, obs.good_time, cfg)
                    except (ValueError, KeyError) as e:
                        say(f"  skipped: {e}")
                        continue
                    hours_by_method[name] = hours_by_method.get(name, 0.0) + live / 3600.0
                    snr_by_method.setdefault(name, []).extend(r["snr"] for r in rows)
                    for r in rows:
                        cand_rows.append({"night": night.name, "observation": obs.name, "channel": ch,
                                          "method": name, "star_mas": star_mas, **r})
                    jobs.append((night, obs, ch, lc_full, m, tm, templates_raw))

    thr_rows, thr = [], {}
    for name, hours in hours_by_method.items():
        s = np.array(snr_by_method.get(name, []))
        thr[name] = threshold_for_far(s, hours, cfg.far_per_hr, cfg.snr_floor)
        thr_rows.append({"method": name, "hours": hours, "n_candidates": len(s),
                         "far_per_hr": cfg.far_per_hr, "threshold": thr[name]})

    eff_rows = []
    for night, obs, ch, lc_full, m, tm, templates_raw in jobs:
        say(f"{night.name} {obs.name} {ch} {m.name}: injections")
        corrected_full = m.correct(lc_full)
        sf = star_fraction_for(obs, night.telescope(ch).name.split("-")[0])
        eff = injection_efficiency(lc_full, m, corrected_full, templates_raw, tm, v, sf, obs.good_time,
                                   thr[m.name], cfg, rng, radii)
        for radius, e in eff.items():
            eff_rows.append({"night": night.name, "observation": obs.name, "channel": ch,
                             "mag_B": obs.mag_B, "method": m.name, "radius_m": radius,
                             "efficiency": e, "threshold": thr[m.name], "star_fraction": sf})
    return pd.DataFrame(thr_rows), pd.DataFrame(eff_rows), pd.DataFrame(cand_rows)


def summarize(efficiency: pd.DataFrame) -> pd.DataFrame:
    """Mean efficiency per (method, radius), averaged over runs and channels. Superseded for the method ranking by notebooks/noise_removal_full_run.ipynb."""
    if efficiency.empty:
        return efficiency
    return (efficiency.pivot_table(index="method", columns="radius_m", values="efficiency", aggfunc="mean")
            .assign(mean_all=lambda d: d.mean(axis=1)).sort_values("mean_all", ascending=False))


# ═════════════════════ full-run study (notebooks/noise_removal_full_run.ipynb) ══════════════════════
#
# The comparison above crops everything to the good-time window and ranks by efficiency at a fixed FAR. The
# full-run study searches the whole run, handles the excursions (cleaned or vetoed), follows the noise level
# with a block whitener, searches every radius with its own template alone (no bank) and ranks by the false
# alarms at the threshold that catches 50 % of the injections, with the chi2 shape veto applied afterwards.

FULL_RUN_METHODS = ("raw", "butter_1Hz", "butter_2Hz", "butter_3Hz", "whitened", "block_whitened_60s",
                    "clean_fast+raw", "clean_fast+butter_1Hz", "clean_fast+butter_3Hz", "clean_fast+whitened",
                    "clean_fast+block_whitened_60s", "clean_dc+whitened", "veto_fast+whitened", "veto_dc+whitened",
                    "dc_despike_veto", "swapnyq_detrend_5s")


def compose(*steps: Callable[[LightCurve], LightCurve]) -> Callable[[LightCurve], LightCurve]:
    """LightCurve -> LightCurve applying ``steps`` in order (the first one first)."""
    def apply(lc: LightCurve) -> LightCurve:
        for step in steps:
            lc = step(lc)
        return lc
    return apply


_DC_SERIES: Dict[tuple, Tuple[np.ndarray, np.ndarray]] = {}


def _dc_series(dc_report: str, dc_key: str, pixel: int = 0) -> Tuple[np.ndarray, np.ndarray]:
    """``load_dc_series`` cached per process (a report takes ~0.4 s to unpickle)."""
    key = (dc_report, dc_key, pixel)
    if key not in _DC_SERIES:
        _DC_SERIES[key] = load_dc_series(dc_report, telescope=dc_key, pixel=pixel)
    return _DC_SERIES[key]


def excursion_intervals(reference: LightCurve, source: str = "fast", dc_report: Optional[str] = None,
                        dc_key: Optional[str] = None, dc_pad_s: float = 1.0, **flag_kw) -> np.ndarray:
    """
    Excursion intervals of the reference run: ``"fast"`` from the light curve (``excursions.flag_excursions``,
    ``flag_kw``), ``"dc"`` from the DC series (pixel 0, ``flag_dc_excursions`` defaults, each flagged DC sample
    +-``dc_pad_s``), ``"both"`` their union.
    """
    parts = []
    if source in ("fast", "both"):
        parts.append(flag_excursions(reference.time, reference.signal, **flag_kw))
    if source in ("dc", "both"):
        if not dc_report:
            raise ValueError("DC excursions need a DC report")
        t, v = _dc_series(dc_report, dc_key, 0)
        parts.append(dc_excursion_intervals(t, v, float(reference.time[0]), float(reference.time[-1]), pad_s=dc_pad_s))
    if source not in ("fast", "dc", "both"):
        raise ValueError(f"unknown excursion source {source!r}")
    from .excursions import merge_intervals
    return merge_intervals(np.concatenate([p.reshape(-1, 2) for p in parts])) if parts else np.zeros((0, 2))


def make_excursion_cleaner(reference: LightCurve, source: str = "fast", dc_report: Optional[str] = None,
                           dc_key: Optional[str] = None, intervals: Optional[np.ndarray] = None, edge_s: float = 0.25,
                           **flag_kw) -> Callable[[LightCurve], LightCurve]:
    """
    LightCurve -> LightCurve interpolating over the excursions of the *reference* run (``fill_intervals``). The
    intervals are fixed once, from the reference, and applied by time to any series (a segment, an injected copy),
    so the correction is affine and the injection trick ``C(real) + [C(seg + d) - C(seg)]`` stays exact; an event
    inside an interval is erased (a miss). The intervals are on the returned function as ``.intervals``.
    """
    iv = excursion_intervals(reference, source, dc_report, dc_key, **flag_kw) if intervals is None else intervals

    def apply(lc: LightCurve) -> LightCurve:
        return LightCurve(lc.time, fill_intervals(lc.time, lc.signal, iv, edge_s),
                          meta=dict(lc.meta, cleaned=source))

    apply.intervals = iv
    return apply


def make_block_whitener(reference: LightCurve, block_s: float = 60.0, nperseg_target: int = 2 ** 15,
                        smooth_bins: int = 5) -> Callable[[LightCurve], LightCurve]:
    """
    Whitening that follows the noise level along the run: one ``whitening_response`` per ``block_s`` block of the
    reference (blocks every ``block_s / 2``, in absolute time), blended with a Hann partition of unity
    (cos^2 weights, the first and last blocks held at 1 beyond their centres):
    y = sum_b w_b(t) irfft(rfft(x - mean) H_b) + mean. Linear in x, works on any segment of the run. On
    stationary noise every H_b is the same and this is the global whitener (up to the PSD's scatter).
    """
    t = np.asarray(reference.time)
    T0, T1 = float(t[0]), float(t[-1])
    hop = 0.5 * block_s
    nb = max(1, int(np.ceil(max(T1 - T0 - block_s, 0.0) / hop - 1e-9)) + 1)
    starts = T0 + hop * np.arange(nb)
    centres = starts + 0.5 * block_s
    spectra = []
    for s0 in starts:
        sel = (t >= s0) & (t < s0 + block_s)
        if sel.sum() < max(nperseg_target, int(0.5 * block_s / reference.dt)) and spectra:
            spectra.append(spectra[-1])          # a short last block: keep its neighbour's response
            continue
        spectra.append(_whitening_spectrum(LightCurve(t[sel], np.asarray(reference.signal)[sel]),
                                           nperseg_target, smooth_bins))
    cache: Dict[Tuple[int, int], np.ndarray] = {}

    def weight(b: int, tt: np.ndarray) -> np.ndarray:
        u = (tt - centres[b]) / block_s
        w = np.where(np.abs(u) < 0.5, np.cos(np.pi * u) ** 2, 0.0)
        if b == 0:
            w = np.where(tt <= centres[0], 1.0, w)
        if b == nb - 1:
            w = np.where(tt >= centres[-1], 1.0, w)
        return w

    def apply(lc: LightCurve) -> LightCurve:
        x = np.asarray(lc.signal, dtype=float)
        n, mean = len(x), x.mean()
        X = np.fft.rfft(x - mean)
        y = np.zeros(n)
        for b in range(nb):
            w = weight(b, np.asarray(lc.time))
            if not w.any():
                continue
            if (b, n) not in cache:
                cache[(b, n)] = _gain_on_grid(*spectra[b], n, lc.dt)
            y += w * np.fft.irfft(X * cache[(b, n)], n=n)
        return LightCurve(lc.time, y + mean, meta=dict(lc.meta, correction=f"block_whitened_{block_s:g}s"))

    apply.centres = centres
    apply.spectra = spectra
    return apply


def make_swap_detrend(dc_report: str, dc_key: str, window_s: float) -> Callable[[LightCurve], LightCurve]:
    """
    ``swap_then_detrend(lc, dc_report, dc_key, window_s)`` (DC FFT swap at the DC Nyquist, then division by the
    smoothed DC trend) with the DC report read once instead of twice per call. Same numbers.
    """
    from ..observations.dc_combine import smooth_dc_series
    dc_time, dc_value = _dc_series(dc_report, dc_key, 0)
    cut = 0.5 / float(np.median(np.diff(dc_time)))

    def apply(lc: LightCurve) -> LightCurve:
        combined = combine_fast_and_dc(lc.time, lc.signal, interpolate_dc_to_fast(lc.time, dc_time, dc_value), cut)
        near = (dc_time >= lc.time.min() - window_s) & (dc_time <= lc.time.max() + window_s)
        trend = interpolate_dc_to_fast(lc.time, dc_time[near], smooth_dc_series(dc_time[near], dc_value[near], window_s))
        return LightCurve(lc.time, combined / (trend / np.mean(trend)),
                          meta=dict(lc.meta, correction=f"swapnyq_detrend_{window_s:g}s"))

    return apply


def _base_correction(name: str, reference: LightCurve) -> Callable[[LightCurve], LightCurve]:
    if name == "raw":
        return lambda lc: lc
    if name.startswith("butter_") and name.endswith("Hz"):
        fc = float(name[len("butter_"):-2])
        return lambda lc: highpass_lightcurve(lc, fc)
    if name == "whitened":
        return make_whitener(reference)
    if name.startswith("block_whitened_") and name.endswith("s"):
        return make_block_whitener(reference, float(name[len("block_whitened_"):-1]))
    raise ValueError(f"unknown base correction {name!r}")


def build_methods_full(reference: LightCurve, dc_report: Optional[str], dc_key: str,
                       include: Optional[Sequence[str]] = None, flag_kw: Optional[dict] = None) -> Dict[str, Method]:
    """
    The 16 methods of the full-run study (``FULL_RUN_METHODS``), or those in ``include``. Names:

    - a base correction: ``raw``, ``butter_<f>Hz``, ``whitened``, ``block_whitened_<s>s``;
    - ``clean_<src>+<base>``: the excursions of the reference (``src`` = ``fast`` | ``dc``) interpolated over,
      then the base correction, *built from the cleaned reference* (else the excursions inflate its PSD);
      the bank is reshaped by the base correction alone (``template_correct``);
    - ``veto_<src>+<base>``: the series is not cleaned, the base correction is built from the cleaned reference
      (the same as ``clean_<src>+<base>``'s), and candidates / events inside the intervals are vetoed;
    - ``dc_despike_veto``: ``raw`` with the DC-flagged intervals vetoed (searches as ``raw``);
    - ``swapnyq_detrend_<s>s``: DC swap at the DC Nyquist, then the DC detrend over <s> s.

    DC methods are left out without a DC report. ``flag_kw`` goes to ``flag_excursions``.
    """
    names = list(include) if include is not None else list(FULL_RUN_METHODS)
    flag_kw = dict(flag_kw or {})
    has_dc = bool(dc_report)
    intervals: Dict[str, np.ndarray] = {}
    cleaned_ref: Dict[str, LightCurve] = {}

    def iv(src):
        if src not in intervals:
            intervals[src] = excursion_intervals(reference, src, dc_report, dc_key, **(flag_kw if src == "fast" else {}))
        return intervals[src]

    def cleaner(src):
        return make_excursion_cleaner(reference, src, intervals=iv(src))

    def ref_clean(src):
        if src not in cleaned_ref:
            cleaned_ref[src] = cleaner(src)(reference)
        return cleaned_ref[src]

    out: Dict[str, Method] = {}
    for name in names:
        if "+" in name:
            kind, base = name.split("+", 1)
            action, src = kind.split("_", 1)
            if src == "dc" and not has_dc:
                continue
            b = _base_correction(base, ref_clean(src))
            if action == "clean":
                out[name] = Method(name, compose(cleaner(src), b), template_correct=b, clean_intervals=iv(src),
                                   needs_dc=src == "dc")
            elif action == "veto":
                out[name] = Method(name, b, veto_intervals=iv(src), veto_pad_s=0.0, needs_dc=src == "dc")
            else:
                raise ValueError(f"unknown method {name!r}")
        elif name == "dc_despike_veto":
            if has_dc:
                out[name] = Method(name, lambda lc: lc, veto_intervals=iv("dc"), veto_pad_s=0.0, needs_dc=True,
                                   search_as="raw")
        elif name.startswith("swapnyq_detrend_"):
            if has_dc:
                out[name] = Method(name, make_swap_detrend(dc_report, dc_key, float(name[len("swapnyq_detrend_"):-1])),
                                   needs_dc=True)
        else:
            out[name] = Method(name, _base_correction(name, reference))
    return out


class LocalStarFraction:
    """
    Star fraction of an injection that follows the run: sf(t0) = (L(t0) - NSB) / L(t0), with L the 16 s triangle
    of the real run's ``block_s`` means (the star light moves by tens of % along a full run, the NSB does not)
    and NSB the dark-patch level in fast units (``snr.nsb_table(...)["nsb_default_fast"]``). Falls back to the
    model value ``fallback[ch]`` when the NSB is missing / NaN or sf is outside (0, 1]. Plain arrays: picklable.
    """

    def __init__(self, lcs: Dict[str, LightCurve], nsb: Dict[str, float], fallback: Dict[str, float],
                 smooth_s: float = 16.0, block_s: float = 0.25):
        self.nsb, self.fallback, self.level = dict(nsb), dict(fallback), {}
        for ch, lc in lcs.items():
            n = max(int(round(block_s / lc.dt)), 1)
            m = len(lc.signal) // n
            means = np.asarray(lc.signal[:m * n], dtype=float).reshape(m, n).mean(axis=1)
            tb = np.asarray(lc.time[:m * n]).reshape(m, n).mean(axis=1)
            h = max(int(round(smooth_s / (n * lc.dt))) // 2, 1)
            self.level[ch] = (tb, uniform_filter1d(uniform_filter1d(means, h, mode="reflect"), h, mode="reflect"))

    def value(self, ch: str, t0: float) -> Tuple[float, bool]:
        """(star fraction, True when it is the model fallback)."""
        nsb = self.nsb.get(ch, np.nan)
        if nsb is not None and np.isfinite(nsb):
            tb, lev = self.level[ch]
            L = float(np.interp(t0, tb, lev))
            sf = (L - nsb) / L if L > 0 else np.nan
            if np.isfinite(sf) and 0.0 < sf <= 1.0:
                return float(sf), False
        return float(self.fallback[ch]), True

    def __call__(self, ch: str, t0: float) -> float:
        return self.value(ch, t0)[0]


@dataclass
class FullRunJob:
    """One (run, channel, method) of the full-run study; everything a worker needs (picklable)."""
    night: str
    observation: str
    channel: str
    telescope: str
    method: str
    path: str                                   # the observation's .npz cache
    dc_report: Optional[str]
    dc_key: str
    good_abs: Tuple[float, float]               # good-time window, unix s
    templates_raw: dict                         # {radius: (t_s, intensity)}: this star's bank, this telescope's response
    v_mps: float
    dur: float
    nsb_fast: float
    sf_model: float
    run_seed: int
    also: Tuple[str, ...] = ()                  # methods that reuse this search (``Method.search_as``)
    crop_to_good: bool = False                  # control: search only the good window (corrected from the full run)
    max_chi2_reduced: Optional[float] = None    # chi2 cut inside the search (control); None = post-hoc only


def _tag_vetoes(rows: List[dict], key: str, method: Method, good_abs, clean_iv=None) -> None:
    if not rows:
        return
    times = np.array([r[key] for r in rows], dtype=float)
    vet = _vetoed(times, method)
    ing = (times >= good_abs[0]) & (times <= good_abs[1])
    has_iv = clean_iv is not None and len(clean_iv) > 0
    cln = intervals_mask(times, clean_iv) if has_iv else np.zeros(len(times), bool)
    # distance to the nearest edge of an interpolated interval (NaN without any): the fill's edge artefacts
    edge = np.min(np.abs(times[:, None] - np.asarray(clean_iv, float).ravel()[None, :]), axis=1) if has_iv \
        else np.full(len(times), np.nan)
    for r, v, g, c, e in zip(rows, vet, ing, cln, edge):
        r["vetoed"], r["in_good"], r["in_cleaned"], r["clean_edge_s"] = bool(v), bool(g), bool(c), float(e)


def run_full_run_job(job: FullRunJob, cfg: ComparisonConfig, flag_kw: Optional[dict] = None) -> dict:
    """
    One job of ``full_run_tables``: correct the whole run, search it once per radius with that radius's template
    alone, inject ``cfg.n_trials`` events per radius uniformly over the whole run (``injection_efficiency_array``,
    matched), and tag everything with ``in_good`` / ``vetoed`` / ``in_cleaned``. The same ``run_seed`` gives every
    method of a run the same injection times. Returns {real, trials, cands, live} for this method and its ``also``.
    """
    import time as _time
    tic = _time.time()
    lc = LightCurve.from_preprocessed(job.path, job.channel, cleaned=True)
    names = (job.method, *job.also)
    methods = build_methods_full(lc, job.dc_report, job.dc_key, include=names, flag_kw=flag_kw)
    method = methods[job.method]
    radii = sorted(job.templates_raw)
    tm = reshaped_templates(lc, method, job.templates_raw, job.v_mps, cfg)
    corrected = method.correct(lc)
    gt = (job.good_abs[0] - float(lc.time[0]), job.good_abs[1] - float(lc.time[0])) if job.crop_to_good else None
    searched = bin_lightcurve(good_time_lightcurve(corrected, gt), cfg.mimic.bin_samples)
    base = {"night": job.night, "observation": job.observation, "channel": job.channel, "telescope": job.telescope}
    real = []
    for R in radii:
        rows, _, _ = search_lightcurve(searched, {R: tm[R]}, cfg.snr_floor, job.dur, cfg.mimic.sigma_window_s,
                                       sigma_method=cfg.mimic.sigma_method, baseline_method=cfg.mimic.baseline_method,
                                       max_chi2_reduced=job.max_chi2_reduced,
                                       duration_stretch=cfg.mimic.duration_stretch)
        real.extend({**base, "radius_m": float(R), "time_s": r["time_s"], "snr": r["snr"],
                     "chi2_reduced": r["chi2_reduced"], "duration_ratio": r.get("duration_ratio", np.nan)}
                    for r in rows)
    sf = LocalStarFraction({job.channel: lc}, {job.channel: job.nsb_fast}, {job.channel: job.sf_model})
    rng = np.random.default_rng([cfg.seed, job.run_seed])
    patterns = {job.channel: {R: (tt * job.v_mps, ti) for R, (tt, ti) in job.templates_raw.items()}}
    trials, cands = injection_efficiency_array({job.channel: lc}, {job.channel: method}, patterns, {job.channel: tm},
                                               job.dur, job.v_mps, sf, gt, cfg, rng, radii,
                                               corrected_full={job.channel: corrected}, matched=True,
                                               max_chi2_reduced=job.max_chi2_reduced)
    for r in trials:
        r.update(base)
        r["sf_fallback"] = sf.value(job.channel, r["t0_s"])[1]
    for r in cands:
        r.update(base)
    hours = len(lc.time) * lc.dt / 3600.0
    win = (lc.time >= job.good_abs[0]) & (lc.time <= job.good_abs[1])
    out = {"real": [], "trials": [], "cands": [], "live": []}
    for name in names:
        m = methods.get(name)
        if m is None:
            continue
        rr = [dict(r, method=name) for r in real]
        tt_ = [dict(r, method=name) for r in trials]
        cc = [dict(r, method=name) for r in cands]
        _tag_vetoes(rr, "time_s", m, job.good_abs, m.clean_intervals)
        _tag_vetoes(tt_, "t0_s", m, job.good_abs, m.clean_intervals)
        _tag_vetoes(cc, "time_s", m, job.good_abs, m.clean_intervals)
        veto_iv = m.veto_intervals if m.veto_intervals is not None else np.zeros((0, 2))
        clean_iv = m.clean_intervals if m.clean_intervals is not None else np.zeros((0, 2))
        out["real"] += rr
        out["trials"] += tt_
        out["cands"] += cc
        out["live"].append({**base, "method": name, "hours": hours, "hours_good": float(win.sum()) * lc.dt / 3600.0,
                            "searched_hours": len(searched.time) * searched.dt / 3600.0,
                            "vetoed_frac": interval_fraction(lc.time, veto_iv),
                            "vetoed_frac_good": interval_fraction(lc.time, veto_iv, job.good_abs),
                            "cleaned_frac": interval_fraction(lc.time, clean_iv),
                            "cleaned_frac_good": interval_fraction(lc.time, clean_iv, job.good_abs),
                            "n_intervals": len(veto_iv) + len(clean_iv), "seconds": _time.time() - tic})
    return out


def full_run_jobs(log, nights, channels: Sequence[str], methods: Sequence[str], cfg: ComparisonConfig,
                  nsb_fast: Dict[tuple, float], *, runs: Optional[Sequence[tuple]] = None, crop_to_good: bool = False,
                  max_chi2_reduced: Optional[float] = None) -> List[FullRunJob]:
    """
    The jobs of ``full_run_tables``: one per (run, channel, method) for the cached star runs of ``nights`` in
    ``channels`` (``runs``: only these (night, observation) pairs). Methods with ``search_as`` ride on that
    method's job (``also``). ``nsb_fast[(night, observation, telescope name)]`` = dark-patch NSB in fast units.
    """
    v = shadow_velocity_opposition(cfg.mimic.distance_au + EARTH_SEMIMAJOR_AXIS_AU)
    dur = _template_duration(search_templates(cfg.mimic, v))
    riding = {"dc_despike_veto": "raw"}
    jobs, k = [], 0
    for night in log.select(nights):
        for obs in night.stars.values():
            if not obs.has_cache or (runs is not None and (night.name, obs.name) not in runs):
                continue
            for ch in channels:
                if ch not in night.channels:
                    continue
                k += 1
                tel = night.telescope(ch)
                t_start = float(obs.lightcurve(ch).time[0])
                gt = obs.good_time
                good_abs = (t_start + gt[0], t_start + gt[1]) if gt is not None else (-np.inf, np.inf)
                bank = star_bank(cfg.mimic, obs, v, instrument_for(tel.name, filter_type=getattr(night, "optical_filter", None)))
                bank = {float(R): (np.array(tt), np.array(ti)) for R, (tt, ti) in bank.items()}
                sf_model = star_fraction_for(obs, tel.name.split("-")[0])
                for name in methods:
                    if name in riding and riding[name] in methods:
                        continue
                    also = tuple(m for m, host in riding.items() if host == name and m in methods)
                    jobs.append(FullRunJob(night.name, obs.name, ch, tel.name, name, str(obs.path), night.dc_report,
                                           tel.dc_key, good_abs, bank, v, dur,
                                           float(nsb_fast.get((night.name, obs.name, tel.name), np.nan)), sf_model, k,
                                           also, crop_to_good, max_chi2_reduced))
    return jobs


def full_run_tables(jobs: Sequence[FullRunJob], cfg: ComparisonConfig, n_jobs: int = 1,
                    flag_kw: Optional[dict] = None, progress: Optional[Callable[[int, int, FullRunJob], None]] = None
                    ) -> Dict[str, pd.DataFrame]:
    """
    Run the jobs (in ``n_jobs`` processes; methods are rebuilt in the worker since closures do not pickle) and
    return the tables {real, trials, cands, live} of the full-run study:

    - real: every real candidate (snr >= cfg.snr_floor) of every single-template search, with radius_m, snr,
      chi2_reduced, time_s, in_good, vetoed, in_cleaned, clean_edge_s (distance to the nearest edge of an interpolated
      interval; NaN for methods without cleaning);
    - trials: one row per injected event (trial, radius_m, t0_s, star_fraction, sf_fallback, peak_snr, in_good, vetoed,
      in_cleaned, clean_edge_s); cands: the candidates of the injected searches within max(dur, 2 bins) of the event;
    - live: hours (total / good window; the FAR denominators), the vetoed and cleaned fractions, seconds per job.
    """
    results = []
    if n_jobs <= 1:
        for i, job in enumerate(jobs):
            results.append(run_full_run_job(job, cfg, flag_kw))
            if progress:
                progress(i + 1, len(jobs), job)
    else:
        from concurrent.futures import ProcessPoolExecutor, as_completed
        with ProcessPoolExecutor(max_workers=n_jobs) as ex:
            futs = {ex.submit(run_full_run_job, job, cfg, flag_kw): job for job in jobs}
            for i, fut in enumerate(as_completed(futs)):
                results.append(fut.result())
                if progress:
                    progress(i + 1, len(jobs), futs[fut])
    return {k: pd.DataFrame([r for res in results for r in res[k]]) for k in ("real", "trials", "cands", "live")}


# ───────────────────────────── post-hoc analysis of the tables ─────────────────

TRIAL_KEY = ["night", "observation", "channel", "method", "radius_m", "trial"]


def apply_chi2_cut(df: pd.DataFrame, chi2_cut: Optional[float]) -> pd.DataFrame:
    """Rows with chi2_reduced <= chi2_cut (NaN fails); all rows for None."""
    return df if chi2_cut is None else df[df.chi2_reduced <= chi2_cut]


def apply_duration_cut(df: pd.DataFrame, max_ratio: Optional[float] = MAX_DURATION_RATIO) -> pd.DataFrame:
    """
    Rows that pass the duration test: ``duration_ratio`` <= ``max_ratio`` (NaN passes: no stretched lag near the
    candidate); all rows for None. Tables without the column (searched before 2026-12-15) are returned unchanged.
    """
    if max_ratio is None:
        return df
    if "duration_ratio" not in df:
        if len(df):
            import warnings
            warnings.warn("no duration_ratio column (tables searched before the duration test): duration cut skipped",
                          stacklevel=2)
        return df
    return df[~(df.duration_ratio > max_ratio)]


def apply_shape_cuts(df: pd.DataFrame, chi2_cut: Optional[float],
                     max_duration_ratio: Optional[float] = MAX_DURATION_RATIO) -> pd.DataFrame:
    """The chi2 cut and the duration test."""
    return apply_duration_cut(apply_chi2_cut(df, chi2_cut), max_duration_ratio)


def hit_snr(trials: pd.DataFrame, cands: pd.DataFrame, window_s: float = 0.05,
            chi2_cut: Optional[float] = 2.0, max_duration_ratio: Optional[float] = MAX_DURATION_RATIO) -> pd.Series:
    """
    Per injected event (aligned with ``trials``): the SNR of the best candidate of its search within
    +-``window_s`` of the injected time that passes the chi2 cut and the duration test; -inf if there is none or the
    event is vetoed.
    """
    c = cands[np.abs(cands.dt_s) <= window_s]
    c = apply_shape_cuts(c, chi2_cut, max_duration_ratio)
    best = c.groupby(TRIAL_KEY).snr.max().rename("hit")
    m = trials[TRIAL_KEY].merge(best.reset_index(), on=TRIAL_KEY, how="left")
    out = pd.Series(m["hit"].to_numpy(dtype=float), index=trials.index).fillna(-np.inf)
    if "vetoed" in trials:
        out[trials.vetoed.to_numpy(bool)] = -np.inf
    return out


def threshold_at_efficiency(hit_snrs, eff: float = 0.5, floor: float = 3.0) -> float:
    """
    The SNR that a fraction ``eff`` of the events reach as hits (the ceil(eff N)-th largest hit SNR, misses
    counting as -inf). NaN ("not reached") when fewer than that are hits at the ``floor``.
    """
    s = np.sort(np.asarray(hit_snrs, dtype=float))[::-1]
    if not len(s):
        return float("nan")
    k = int(np.ceil(eff * len(s) - 1e-9))
    thr = s[max(k, 1) - 1]
    return float(thr) if np.isfinite(thr) and thr >= floor else float("nan")


def efficiency_at(hit_snrs, threshold: float) -> float:
    """Fraction of events with a hit at or above ``threshold``."""
    s = np.asarray(hit_snrs, dtype=float)
    return float(np.mean(s >= threshold)) if len(s) and np.isfinite(threshold) else float("nan")


def _real_pass(real: pd.DataFrame, chi2_cut: Optional[float],
               max_duration_ratio: Optional[float] = MAX_DURATION_RATIO) -> np.ndarray:
    r = apply_shape_cuts(real, chi2_cut, max_duration_ratio)
    if "vetoed" in r:
        r = r[~r.vetoed.astype(bool)]
    return r.snr.to_numpy(dtype=float)


def far_at_threshold(real: pd.DataFrame, hours: float, threshold: float, chi2_cut: Optional[float] = 2.0,
                     max_duration_ratio: Optional[float] = MAX_DURATION_RATIO) -> Tuple[float, int]:
    """(false alarms per hour, count): real candidates with snr >= threshold that pass the cuts and are not vetoed."""
    if not np.isfinite(threshold) or hours <= 0:
        return float("nan"), -1
    n = int(np.sum(_real_pass(real, chi2_cut, max_duration_ratio) >= threshold))
    return n / hours, n


def far_threshold(real: pd.DataFrame, hours: float, far_per_hr: float, chi2_cut: Optional[float] = 2.0,
                  floor: float = 3.0, max_duration_ratio: Optional[float] = MAX_DURATION_RATIO) -> float:
    """The smallest SNR (>= floor) whose rate of passing, unvetoed real candidates is <= far_per_hr."""
    return threshold_for_far(_real_pass(real, chi2_cut, max_duration_ratio), hours, far_per_hr, floor)


def efficiency_at_far(real: pd.DataFrame, hours: float, hit_snrs, far_per_hr: float,
                      chi2_cut: Optional[float] = 2.0, floor: float = 3.0,
                      max_duration_ratio: Optional[float] = MAX_DURATION_RATIO) -> Tuple[float, float]:
    """(threshold at ``far_per_hr``, efficiency of the injections at it), same hit definition."""
    thr = far_threshold(real, hours, far_per_hr, chi2_cut, floor, max_duration_ratio)
    return thr, efficiency_at(hit_snrs, thr)


POOLED = "pooled"


def summarize_full_run(tables: Dict[str, pd.DataFrame], chi2_cut: Optional[float] = 2.0, window_s: float = 0.05,
                       eff: float = 0.5, floor: float = 3.0, fars: Sequence[float] = (1.0, 3.0, 10.0),
                       telescopes: Optional[Sequence[str]] = None,
                       max_duration_ratio: Optional[float] = MAX_DURATION_RATIO) -> pd.DataFrame:
    """
    One row per (method, evaluation, telescope, radius): evaluation "full" (all candidates and injections, the total
    run time) or "window" (in-window candidates and injections, the window's time); telescope one of
    ``telescopes`` (default: those in the tables) or "pooled" (both, hours summed). Columns: n_inj, hit_frac
    (efficiency at the floor), thr50 (NaN: not reached), far50 / n_fa (false alarms at thr50), max_real (largest
    passing, unvetoed real SNR), cand_per_hr, hours, vetoed_frac, cleaned_frac and, per FAR F, thr_far{F} / eff_far{F}.
    "Passing": the chi2 cut and the duration test (``max_duration_ratio``, None: off; skipped for tables without
    ``duration_ratio``), on the real candidates and the injected events alike.
    """
    real, trials, cands, live = (tables[k] for k in ("real", "trials", "cands", "live"))
    hits = hit_snr(trials, cands, window_s, chi2_cut, max_duration_ratio)
    trials = trials.assign(hit=hits)
    tels = list(telescopes) if telescopes is not None else sorted(trials.telescope.unique())
    rows = []
    for method in sorted(trials.method.unique()):
        tm, rm, lm = trials[trials.method == method], real[real.method == method], live[live.method == method]
        for evaluation in ("full", "window"):
            te = tm if evaluation == "full" else tm[tm.in_good.astype(bool)]
            re_ = rm if evaluation == "full" else rm[rm.in_good.astype(bool)]
            hcol = "hours" if evaluation == "full" else "hours_good"
            for tel in [*tels, POOLED]:
                tt = te if tel == POOLED else te[te.telescope == tel]
                rr = re_ if tel == POOLED else re_[re_.telescope == tel]
                ll = lm if tel == POOLED else lm[lm.telescope == tel]
                hours = float(ll[hcol].sum())
                w = ll[hcol].to_numpy()
                frac = (lambda c: float(np.average(ll[c], weights=w)) if w.sum() > 0 else np.nan)
                sfx = "" if evaluation == "full" else "_good"
                for R in sorted(tm.radius_m.unique()):
                    h = tt[tt.radius_m == R].hit.to_numpy()
                    r = rr[rr.radius_m == R]
                    thr = threshold_at_efficiency(h, eff, floor)
                    far, n_fa = far_at_threshold(r, hours, thr, chi2_cut, max_duration_ratio)
                    passing = _real_pass(r, chi2_cut, max_duration_ratio)
                    row = {"method": method, "evaluation": evaluation, "telescope": tel, "radius_m": R,
                           "n_inj": len(h), "hit_frac": efficiency_at(h, floor), "thr50": thr, "far50": far,
                           "n_fa": n_fa, "max_real": float(passing.max()) if len(passing) else floor,
                           "cand_per_hr": len(passing) / hours if hours > 0 else np.nan, "hours": hours,
                           "vetoed_frac": frac("vetoed_frac" + sfx), "cleaned_frac": frac("cleaned_frac" + sfx)}
                    for F in fars:
                        row[f"thr_far{F:g}"], row[f"eff_far{F:g}"] = efficiency_at_far(r, hours, h, F, chi2_cut, floor,
                                                                                       max_duration_ratio)
                    rows.append(row)
    return pd.DataFrame(rows)


def rank_methods(summary: pd.DataFrame, radius_m: float = 100.0, evaluation: str = "full",
                 telescope: str = POOLED, by: str = "eff_far1") -> pd.DataFrame:
    """
    The ranking of the full-run study at ``radius_m``.

    - ``by="eff_far1"`` (headline, or any ``eff_far{F}`` column): the efficiency with the threshold set by the real
      noise at F false alarms per hour (higher is better); ties broken by the efficiency at the other rates of the
      summary (increasing F) and then by hit_frac.
    - ``by="far50"``: FAR50 (lower is better); ties broken by margin = thr50 / max_real (how far the noise stays below
      the threshold; higher is better); methods that do not reach 50 % rank after all the others, by hit_frac.

    The margin column is added in both cases (NaN when thr50 is not reached).
    """
    s = summary[(summary.radius_m == radius_m) & (summary.evaluation == evaluation)
                & (summary.telescope == telescope)].copy()
    s["reached"] = np.isfinite(s.thr50)
    s["margin"] = s.thr50 / s.max_real
    if by == "far50":
        s["_far"] = s.far50.fillna(np.inf)
        s = s.sort_values(["reached", "_far", "margin", "hit_frac"], ascending=[False, True, False, False])
        s = s.drop(columns="_far")
    else:
        if by not in s:
            raise ValueError(f"unknown ranking column {by!r}")
        others = sorted((c for c in s.columns if c.startswith("eff_far") and c != by), key=lambda c: float(c[7:]))
        keys = [by, *others, "hit_frac"]
        s = s.sort_values(keys, ascending=False, na_position="last")
    s.loc[~s.reached, "margin"] = np.nan
    s = s.reset_index(drop=True)
    s.index = s.index + 1
    return s
