# kbo_occultation/analysis/excursions.py
"""
Excursions of a full light curve: stretches of a second or more where the
level leaves its slow baseline (MAGIC-2 dip trains, steps, glitches), found
and filled in so that a full run can be searched like a quiet window.

- ``flag_excursions``: block means of the signal over a robust slow baseline,
  in units of their *local* robust sigma; runs of at least ``min_s`` above
  ``k_sigma`` are flagged and padded. The minimum duration is what keeps a
  real occultation (core ~0.1 s, rings < 1 s) from being flagged.
- ``fill_intervals``: a straight line between the means of the ``edge_s``
  windows just outside each interval. On a fixed set of intervals it is a
  fixed linear map of the signal, so a cleaner built from it is affine and the
  injection trick of noise_removal stays exact.
"""

from typing import Optional

import numpy as np
from scipy.ndimage import median_filter

from .matched_filter import _clipped_triangle


def _block_means(time: np.ndarray, signal: np.ndarray, block_s: float):
    """Means of consecutive ``block_s`` blocks (last partial block dropped); block start times."""
    dt = float(time[1] - time[0])
    n = max(int(round(block_s / dt)), 1)
    m = len(signal) // n
    means = np.asarray(signal[:m * n], dtype=float).reshape(m, n).mean(axis=1)
    return time[:m * n:n], means, n * dt


def merge_intervals(intervals: np.ndarray, gap_s: float = 0.0) -> np.ndarray:
    """Union of (start, stop) intervals, also joining those closer than ``gap_s``; sorted, shape (n, 2)."""
    iv = np.asarray(intervals, dtype=float).reshape(-1, 2)
    if not len(iv):
        return iv
    iv = iv[np.argsort(iv[:, 0])]
    out = [iv[0].copy()]
    for a, b in iv[1:]:
        if a <= out[-1][1] + gap_s:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append(np.array([a, b]))
    return np.array(out)


def flag_excursions(time: np.ndarray, signal: np.ndarray, block_s: float = 0.25, k_sigma: float = 5.0,
                    min_s: float = 2.0, pad_s: float = 1.0, baseline_s: float = 16.0,
                    sigma_window_s: float = 30.0, return_z: bool = False):
    """
    Excursion intervals (unix s, shape (n, 2), merged) of a uniformly sampled light curve.

    z of a block = (block mean / B - 1) / sigma_local, with B the clipped triangle of the block means over
    ``baseline_s`` (values > 3 robust sigma from the rolling median replaced by it, then a triangle: robust to the
    dips themselves) and sigma_local = 1.4826 x the rolling MAD of those residuals over ``sigma_window_s`` (the noise
    level drifts by ~x2 along a run; 30 s is long enough that a few-second excursion barely moves its own sigma).
    A run of at least ceil(min_s / block_s) consecutive blocks with |z| > k_sigma is an excursion; it is dilated by
    ``pad_s`` on both sides. ``return_z``: also return (block_times, z) for plots.

    ``min_s`` = 2 s (2026-12-14): the event-survival test of notebooks/noise_removal_full_run.ipynb found injected
    events inside new flagged intervals with 1 s (9 of 7600, 300 and 1000 m), so it was raised to 2 s as decided
    beforehand. The few that remain (8 of 7600) are not flagged on their own: they sit just before an excursion,
    their block joins it and the padded interval moves one block earlier.
    """
    time = np.asarray(time, dtype=float)
    tb, mb, width = _block_means(time, signal, block_s)
    empty = np.zeros((0, 2))
    if len(mb) < 8:
        return (empty, (tb, np.zeros(len(mb)))) if return_z else empty
    nb = max(int(round(baseline_s / width)), 3)
    base = _clipped_triangle(mb, nb)
    r = mb / base - 1.0
    ns = max(int(round(sigma_window_s / width)), 3)
    centre = median_filter(r, size=ns, mode="reflect")
    sig = 1.4826 * median_filter(np.abs(r - centre), size=ns, mode="reflect")
    sig = np.where(sig > 0, sig, np.nan)
    z = r / sig
    hot = np.nan_to_num(np.abs(z), nan=0.0) > k_sigma
    need = int(np.ceil(min_s / width - 1e-9))
    edges = np.diff(np.concatenate([[0], hot.astype(int), [0]]))
    starts, stops = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)     # stop exclusive
    keep = (stops - starts) >= need
    iv = np.column_stack([tb[starts[keep]] - pad_s, tb[stops[keep] - 1] + width + pad_s]) if keep.any() else empty
    iv = merge_intervals(iv)
    return (iv, (tb + 0.5 * width, z)) if return_z else iv


def intervals_mask(time: np.ndarray, intervals: np.ndarray) -> np.ndarray:
    """True where ``time`` falls inside any of the (merged or not) intervals."""
    time = np.asarray(time)
    iv = merge_intervals(intervals)
    if not len(iv):
        return np.zeros(len(time), dtype=bool)
    i = np.searchsorted(iv[:, 0], time, side="right") - 1
    ok = i >= 0
    out = np.zeros(len(time), dtype=bool)
    out[ok] = time[ok] <= iv[i[ok], 1]
    return out


def fill_intervals(time: np.ndarray, signal: np.ndarray, intervals: np.ndarray, edge_s: float = 0.25) -> np.ndarray:
    """
    ``signal`` with every interval replaced by a straight line from the mean of the ``edge_s`` window just before it
    (at its start) to the mean of the window just after it (at its end). Intervals closer than ``edge_s`` are merged
    first, so a window never reaches into another flagged stretch. An interval cut by the series' edge is filled
    with the mean of its one remaining side; one that covers the whole series is left as it is. Linear in ``signal``
    for fixed ``time`` and ``intervals``.
    """
    time = np.asarray(time, dtype=float)
    out = np.array(signal, dtype=float, copy=True)
    iv = merge_intervals(intervals, gap_s=edge_s)
    if not len(iv):
        return out
    sel = (iv[:, 1] >= time[0]) & (iv[:, 0] <= time[-1])
    for a, b in iv[sel]:
        i0, i1 = np.searchsorted(time, a, side="left"), np.searchsorted(time, b, side="right")   # inside: [i0, i1)
        l0 = np.searchsorted(time, a - edge_s, side="left")
        r1 = np.searchsorted(time, b + edge_s, side="right")
        left = out[l0:i0] if i0 > l0 else None
        right = out[i1:r1] if r1 > i1 else None
        if left is None and right is None:
            continue
        ml = float(left.mean()) if left is not None else None
        mr = float(right.mean()) if right is not None else None
        if ml is None:
            out[i0:i1] = mr
        elif mr is None:
            out[i0:i1] = ml
        else:
            frac = (time[i0:i1] - a) / max(b - a, 1e-12)
            out[i0:i1] = ml + (mr - ml) * frac
    return out


def dc_excursion_intervals(dc_time: np.ndarray, dc_value: np.ndarray, t_start: float, t_stop: float,
                           pad_s: float = 1.0, margin_s: float = 120.0, **flag_kw) -> np.ndarray:
    """
    Intervals around the DC samples that ``dc_combine.flag_dc_excursions`` flags (its defaults: 4 robust sigma from
    a 60 s rolling median), each +-``pad_s``, on the DC stretch [t_start - margin_s, t_stop + margin_s]; merged.
    The same samples ``build_methods`` vetoes in ``dc_despike_veto``.
    """
    from ..observations.dc_combine import flag_dc_excursions
    sel = (dc_time >= t_start - margin_s) & (dc_time <= t_stop + margin_s)
    t, v = np.asarray(dc_time)[sel], np.asarray(dc_value)[sel]
    if len(t) < 5:
        return np.zeros((0, 2))
    flagged = t[flag_dc_excursions(t, v, **flag_kw)]
    return merge_intervals(np.column_stack([flagged - pad_s, flagged + pad_s]))


def interval_fraction(time: np.ndarray, intervals: np.ndarray, window: Optional[tuple] = None) -> float:
    """Fraction of the samples of ``time`` (within ``window`` = (t0, t1) if given) inside the intervals."""
    time = np.asarray(time)
    if window is not None:
        time = time[(time >= window[0]) & (time <= window[1])]
    return float(intervals_mask(time, intervals).mean()) if len(time) else float("nan")
