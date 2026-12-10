# kbo_occultation/simulation/detectability.py
"""
Turn a simulated diffraction light curve into detectability metrics.

These functions are deliberately noise-model-agnostic: they take a per-sample noise sigma 
(in the same normalised-intensity units as the light curve, i.e. fractional flux) as input 
rather than computing it internally. 

That's so they can plug into whatever noise characterization you settle on 
-- the three-component model (photon noise, read noise, Young's-formula scintillation, 
systematic floor combined in quadrature) discussed for the injection pipeline, or just a 
flat sigma for quick tests -- without this module needing to know about it.
"""

from typing import Optional, Tuple

import numpy as np


def spatial_to_time(x_m: np.ndarray, shadow_velocity_mps: float) -> np.ndarray:
    """
    Convert the spatial diffraction-pattern axis to time, given the KBO
    shadow's speed across the observer's location. t=0 at x=0 (closest
    approach to the shadow center).

    Typical TNO shadow velocities are ~20-25 km/s.
    """
    return np.asarray(x_m) / shadow_velocity_mps


def spatial_power_spectrum(x_m: np.ndarray, intensity: np.ndarray, baseline: Optional[float] = 1.0,
                           pad_factor: int = 1) -> Tuple[np.ndarray, np.ndarray]:
    """
    Power spectrum of a diffraction pattern I(x), evaluated on its native
    uniform spatial grid.

    Parameters
    ----------
    baseline : float or None
        Level subtracted before the FFT. Default 1.0: the pattern is
        I -> 1 far from the shadow, so the transform is of the signal
        (I - 1), which is exactly zero at the truncated edges (no step,
        no leakage) and keeps the dip's own low-frequency content (its
        area). ``None`` subtracts the mean instead, which removes that
        real low-frequency power (the DC bin is zeroed) and leaves a
        small step at the edges because the mean is slightly below 1.
    pad_factor : int
        Zero-pad to ``pad_factor * len(x_m)`` samples. Only interpolates
        the spectrum (finer frequency grid); it adds no information, but
        it removes the bin-granularity jumps in quantile estimates.

    Returns
    -------
    freq_cyc_per_m : ndarray
        Non-negative spatial frequencies (cycles/m).
    power : ndarray
        One-sided power spectral density, normalised so its peak is 1.
    """
    x_m = np.asarray(x_m)
    dx = x_m[1] - x_m[0]

    ref = np.mean(intensity) if baseline is None else baseline
    signal = np.asarray(intensity, dtype=float) - ref
    n_fft = len(x_m) * max(1, int(pad_factor))
    spectrum = np.abs(np.fft.rfft(signal, n=n_fft)) ** 2
    freq_cyc_per_m = np.fft.rfftfreq(n_fft, d=dx)

    return freq_cyc_per_m, spectrum / spectrum.max()


def cumulative_quantile_frequency(freq: np.ndarray, power: np.ndarray, q: float,
                                  interpolate: bool = True) -> float:
    """
    Frequency below which a fraction ``q`` of the total spectral power lies.

    With ``interpolate=True`` the crossing is located linearly between the
    two bracketing bins; otherwise it is the first bin above the threshold
    (a step function of the frequency resolution).
    """
    cumulative = np.cumsum(power)
    cumulative = cumulative / cumulative[-1]
    idx = int(np.searchsorted(cumulative, q, side="right"))
    if idx >= len(freq):
        return float(freq[-1])
    if not interpolate or idx == 0:
        return float(freq[idx])
    c0, c1 = cumulative[idx - 1], cumulative[idx]
    frac = (q - c0) / (c1 - c0) if c1 > c0 else 0.0
    return float(freq[idx - 1] + frac * (freq[idx] - freq[idx - 1]))


def nyquist_frequency(x_m: np.ndarray, intensity: np.ndarray, shadow_velocity_mps: float,
                       power_threshold: float = 0.99, interpolate: bool = True,
                       baseline: Optional[float] = 1.0, pad_factor: int = 1) -> Tuple[float, float]:
    """
    Estimate the Nyquist sampling frequency needed to resolve a simulated diffraction 
    light curve, from the pattern's own spatial frequency content. It must be called 
    on the original pattern I(x_m), in distance units, before any resampling to the 
    instruments data-taking cadence.

    The pattern's spatial bandwidth (the spatial frequency f_x below which a fraction 
    `power_threshold` of the cumulative spectral power is contained) is converted to a 
    temporal frequency via f_t = f_x * shadow_velocity_mps, since x = v*t for a shadow 
    crossing the observer at constant velocity.

    Parameters
    ----------
    x_m : array_like
        Uniform spatial grid (m).
    intensity : array_like
        Noiseless diffraction pattern I(x_m).
    shadow_velocity_mps : float
        KBO shadow velocity across the observer's location (m/s).
    power_threshold : float
        Fraction of the cumulative spectral power that must be contained
        below the reported bandwidth. Default 0.99 (99% of the power).
    interpolate : bool
        Locate the threshold crossing between spectral bins (default)
        rather than snapping to the first bin above it.
    baseline, pad_factor :
        See spatial_power_spectrum.

    Returns
    -------
    f_nyquist_hz : float
        Highest temporal frequency present in the pattern. 
        Sample at >= 2 * f_nyquist_hz to avoid aliasing. In practice you can use a few x 
        margin, since the power_threshold is a soft cutoff and not a hard band limit.
    dt_max_s : float
        Corresponding maximum sampling interval, 1 / (2 * f_nyquist_hz).
    """
    freq_cyc_per_m, power = spatial_power_spectrum(x_m, intensity, baseline=baseline,
                                                   pad_factor=pad_factor)
    f_max_spatial = cumulative_quantile_frequency(freq_cyc_per_m, power, power_threshold,
                                                  interpolate=interpolate)

    f_nyquist_hz = f_max_spatial * shadow_velocity_mps
    dt_max_s = 1.0 / (2.0 * f_nyquist_hz) if f_nyquist_hz > 0 else np.inf

    return f_nyquist_hz, dt_max_s


def resample_to_cadence(t_s: np.ndarray, intensity: np.ndarray, dt_s: float) -> Tuple[np.ndarray, np.ndarray]:
    """
    Resample a light curve onto a fixed sampling cadence dt_s (e.g. an
    instrument's real integration time) by linear interpolation.
    """
    t_s = np.asarray(t_s)
    t_new = np.arange(t_s.min(), t_s.max(), dt_s)
    I_new = np.interp(t_new, t_s, intensity)
    return t_new, I_new


def bin_average(t_s: np.ndarray, signal: np.ndarray, n_samples: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Bin a *noisy* light curve by averaging non-overlapping chunks of
    n_samples raw points (any leftover points that don't fill a final
    chunk are dropped) -- unlike resample_to_cadence's interpolation,
    this actually reduces per-sample noise (by sqrt(n_samples), to the
    extent the noise is white on the timescale being binned) and cuts
    the number of independent samples a downstream search has to try,
    which is the point when raw cadence is much finer than the features
    you're actually looking for.

    Use nyquist_frequency on the noiseless template to find how coarse
    you can safely go without smearing out the feature itself (its
    dt_max_s), rather than picking n_samples by guesswork.

    Parameters
    ----------
    t_s, signal : array_like
        Uniformly-sampled light curve.
    n_samples : int
        Number of consecutive raw samples averaged into each output
        point.

    Returns
    -------
    t_binned, signal_binned, sigma_binned : ndarray
        sigma_binned is the standard error of the mean within each bin
        (``std(chunk) / sqrt(n_samples)``) -- an empirical, per-bin
        noise estimate.
    """
    t_s = np.asarray(t_s)
    signal = np.asarray(signal)

    n_trim = len(signal) - (len(signal) % n_samples)
    t_chunks = t_s[:n_trim].reshape(-1, n_samples)
    signal_chunks = signal[:n_trim].reshape(-1, n_samples)

    t_binned = t_chunks.mean(axis=1)
    signal_binned = signal_chunks.mean(axis=1)
    sigma_binned = signal_chunks.std(axis=1) / np.sqrt(n_samples)

    return t_binned, signal_binned, sigma_binned


def peak_snr(intensity: np.ndarray, sigma: float) -> float:
    """
    Simplest detectability statistic: the deepest single-sample dip,
    divided by the per-sample noise sigma.

    Fast and conservative, but ignores signal spread over neighbouring
    samples -- for small/fast KBOs where the dip only spans a couple of
    samples this is close to optimal; for wider dips, matched_filter_snr
    makes better use of the data.
    """
    depth = 1.0 - np.min(intensity)
    return float(depth / sigma)


def matched_filter_snr(intensity: np.ndarray, sigma: float, template: Optional[np.ndarray] = None):
    """
    Integrated (matched-filter) SNR of the whole dip, combining
    information from every sample instead of just the deepest one:

        SNR = sqrt( sum_i (1 - template_i)^2 ) / sigma

    assuming uniform, uncorrelated per-sample noise sigma (white noise). For coloured
    noise and a noise correction use analysis.min_size.expected_snr.

    If `template` is omitted, `intensity` is used as its own template (appropriate
    when testing against the noiseless simulated curve itself, e.g. to map out 
    detectability across a parameter grid before touching real data).
    """
    #TODO revise if this is what causes so many false positives with the same SNR shape
    ref = np.asarray(intensity if template is None else template)
    delta = ref - 1.0

    return float(np.sqrt(np.sum(delta**2)) / sigma)


def event_duration(x_m: np.ndarray, intensity: np.ndarray, threshold: float = 0.5) -> float:
    """
    Full width, in the same units as x_m, over which the intensity drops below `threshold` 
    fraction of the maximum depth (default: full width at half depth). Returns 0.0 if the 
    dip never reaches that threshold.
    """
    x_m = np.asarray(x_m)
    intensity = np.asarray(intensity)
    depth = 1.0 - np.min(intensity)
    if depth <= 0:
        return 0.0

    level = 1.0 - threshold * depth
    below = intensity < level
    if not np.any(below):
        return 0.0

    idx = np.where(below)[0]

    return float(x_m[idx[-1]] - x_m[idx[0]])


def is_detectable(intensity: np.ndarray, sigma: float, snr_threshold: float = 5.0, method: str = "matched_filter") -> bool:
    """
    Convenience wrapper returning a boolean detection flag.

    method : {"matched_filter", "peak"}
    """
    if method == "matched_filter":
        snr = matched_filter_snr(intensity, sigma)
    elif method == "peak":
        snr = peak_snr(intensity, sigma)
    else:
        raise ValueError(f"Unknown method: {method!r}")

    return snr >= snr_threshold


def sigma_from_instrument(instrument, magnitude: float, time_binning, ntels: int = 1,
                          realistic: bool = True, airmass: float = 1.0,
                          scintillation: bool = True, **noise_kw) -> float:
    """
    Convert an Instrument's SNR model into a per-sample fractional-flux noise
    sigma, for use as the `sigma` argument to peak_snr / matched_filter_snr /
    is_detectable.

    By default (``realistic=True``) this uses instruments.Instrument.noise_budget,
    whose sigma_total combines in quadrature:
        - star + NSB shot noise inflated by the photodetector excess-noise factor,
        - atmospheric scintillation (short-exposure limit, magnitude-independent),
        - the variance-estimator floor of the fast signal,
        - an optional red-noise term (``red_noise_rms``).
    This is white noise: the correlated 0.1-1 Hz noise of real runs is not in it
    (see analysis.min_size, which uses the measured spectrum).

    Set ``realistic=False`` to recover the old shot-noise-only estimate,
    sigma = 1 / SNR_photometric with
    SNR_photometric = star_photons / sqrt(star_photons + NSB_photons). Treat
    that as an optimistic upper bound.

    Parameters
    ----------
    instrument : instruments.Instrument
        Configured with the telescope_type / filter_type / site you want to
        evaluate. Its required reference data files must be present.
    magnitude : float
        Johnson B magnitude (Vega system).
    time_binning : astropy.units.Quantity
        Sampling cadence, e.g. ``524.288 * u.us``.
    ntels : int
        Number of telescopes combined.
    realistic : bool
        Use the full noise_budget (True) or the shot-noise-only baseline (False).
    airmass, scintillation :
        Forwarded to noise_budget when ``realistic=True``.
    **noise_kw :
        Further noise_budget overrides (scint_coeff, excess_noise_factor,
        pedestal_pe_per_ns, aperture_diameter_m, wind_speed_ms, psf_containment, star_throughput, star_fraction,
        moon, temperature_K).
    """
    if realistic:
        budget = instrument.noise_budget(
            magnitude, time_binning, ntels=ntels, airmass=airmass,
            scintillation=scintillation, **noise_kw)
        return float(budget['sigma_total'])
    snr_phot = instrument.signal_to_noise_ratio(magnitude, time_binning, ntels=ntels,
                                                  temperature_K=noise_kw.get("temperature_K"))
    return float(1.0 / snr_phot)
