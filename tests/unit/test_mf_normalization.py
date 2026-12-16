import numpy as np
import pytest

from kbo_occultation.analysis.matched_filter import (
    calibrate_chi2_threshold, empirical_filter_sigma, sliding_matched_filter_snr)

DT = 0.01
N = 60000  # 600 s


def _template():
    t = np.arange(-0.5, 0.5, DT)
    return t, 1.0 - 0.3 * np.exp(-0.5 * (t / 0.1) ** 2) * np.cos(6 * t) ** 2


def _red_noise(rng, amp=0.02, f_lo=0.05):
    """1/f-ish noise between f_lo and Nyquist, unit-scaled to rms `amp`."""
    f = np.fft.rfftfreq(N, DT)
    spec = np.where(f >= f_lo, 1.0 / np.sqrt(np.maximum(f, f_lo)), 0.0)
    ph = np.exp(2j * np.pi * rng.random(len(f)))
    x = np.fft.irfft(spec * ph, n=N)
    return amp * x / x.std()


def _snr_std(noise, normalization, **kw):
    t = np.arange(N) * DT
    tt, ti = _template()
    res = sliding_matched_filter_snr(t, 1.0 + noise, tt, ti, normalization=normalization, **kw)
    return np.std(res.snr[200:-200]), res


def test_white_noise_all_normalizations_agree():
    rng = np.random.default_rng(1)
    noise = 0.01 * rng.standard_normal(N)
    stds = {n: _snr_std(noise, n)[0] for n in ("local_block", "global", "empirical")}
    for v in stds.values():
        assert v == pytest.approx(1.0, rel=0.12), stds
    assert max(stds.values()) / min(stds.values()) < 1.12


def test_red_noise_empirical_snr_has_unit_sigma():
    rng = np.random.default_rng(2)
    noise = _red_noise(rng)
    emp, res = _snr_std(noise, "empirical")
    loc, _ = _snr_std(noise, "local_block")
    assert emp == pytest.approx(1.0, rel=0.25)
    # the white-noise normalisation is optimistic on red noise
    assert loc > 1.5 * emp
    assert res.amp_sigma is not None and res.normalization == "empirical"


def test_empirical_sigma_ignores_an_event():
    """Blocks: the event is confined to one block value, which the median over the window rejects."""
    rng = np.random.default_rng(3)
    x = rng.standard_normal(20000)
    clean = empirical_filter_sigma(x, 2000, method="blocks")
    x[10000:10100] += 30.0
    dirty = empirical_filter_sigma(x, 2000, method="blocks")
    assert np.allclose(clean, dirty, rtol=0.05)


def test_sliding_sigma_barely_feels_an_event():
    """Sliding (the default): the event raises the estimate only near itself, by ~1.3 x its share of the window."""
    rng = np.random.default_rng(3)
    x = rng.standard_normal(20000)
    clean = empirical_filter_sigma(x, 2000)
    x[10000:10100] += 30.0                      # 5 % of the window
    dirty = empirical_filter_sigma(x, 2000)
    assert np.all(dirty / clean < 1.1)
    far = np.abs(np.arange(20000) - 10050) > 1200
    assert np.allclose(clean[far], dirty[far], rtol=1e-9)


def _filter_output(noise):
    """(filter output a = corr / template norm, result) of the test template on 1 + noise."""
    t = np.arange(N) * DT
    tt, ti = _template()
    res = sliding_matched_filter_snr(t, 1.0 + noise, tt, ti, normalization="global")
    return res.snr * res.amp_sigma, res


@pytest.mark.parametrize("red", [False, True])
def test_sliding_sigma_gives_unit_snr(red):
    rng = np.random.default_rng(7)
    noise = _red_noise(rng) if red else 0.01 * rng.standard_normal(N)
    std, res = _snr_std(noise, "empirical", sigma_method="sliding")
    assert std == pytest.approx(1.0, rel=0.2)
    assert res.sigma_method == "sliding"


def test_sliding_sigma_does_not_depend_on_where_the_series_starts():
    """Starting 1 s later moves the block edges (tens of percent on red noise), not the sliding window."""
    a, _ = _filter_output(_red_noise(np.random.default_rng(8)))
    w, k = int(round(20.0 / DT)), int(round(1.0 / DT))
    spread = {}
    for method in ("sliding", "blocks"):
        r = empirical_filter_sigma(a[k:], w, method=method) / empirical_filter_sigma(a, w, method=method)[k:]
        spread[method] = np.percentile(r, 95) / np.percentile(r, 5)
    assert spread["sliding"] < 1.12
    assert spread["blocks"] > spread["sliding"] + 0.3


def test_sliding_sigma_mostly_ignores_an_event():
    """A strong event raises the centred median by ~1.3x the fraction of the window it covers."""
    rng = np.random.default_rng(3)
    x = rng.standard_normal(20000)
    clean = empirical_filter_sigma(x, 2000, method="sliding")
    x[10000:10040] += 30.0                       # 2 % of the window
    dirty = empirical_filter_sigma(x, 2000, method="sliding")
    assert np.allclose(clean, dirty, rtol=0.07)
    assert np.allclose(clean[:8800], dirty[:8800]) and np.allclose(clean[11300:], dirty[11300:])


def test_unknown_sigma_method_raises():
    with pytest.raises(ValueError):
        empirical_filter_sigma(np.ones(100), 10, method="bogus")


def test_unknown_normalization_raises():
    t = np.arange(N) * DT
    tt, ti = _template()
    with pytest.raises(ValueError):
        sliding_matched_filter_snr(t, np.ones(N), tt, ti, normalization="bogus")


def test_chi2_calibration_near_one_on_white_noise():
    rng = np.random.default_rng(4)
    t = np.arange(N) * DT
    tt, ti = _template()
    res = sliding_matched_filter_snr(t, 1.0 + 0.01 * rng.standard_normal(N), tt, ti)
    med, q99 = calibrate_chi2_threshold(res, weighting="empirical", n_samples=100)
    assert med == pytest.approx(1.0, rel=0.15)
    assert q99 > med


def test_spectral_matched_filter_sigma_matches_empirical():
    """Part 3.1 target: PSD-based sigma within 10 % of the measured filter-output scatter."""
    from kbo_occultation.analysis.spectra import matched_filter_sigma, segmented_welch

    rng = np.random.default_rng(5)
    noise = _red_noise(rng)
    t = np.arange(N) * DT
    tt, ti = _template()
    res = sliding_matched_filter_snr(t, 1.0 + noise, tt, ti, normalization="empirical")
    f, p = segmented_welch(t, res.residual_data, 1 / DT, 2 ** 13)
    sigma_psd = matched_filter_sigma(f, p, res.template_delta, 1 / DT)
    amp = res.snr * res.amp_sigma                 # filter output, flux units
    sigma_emp = float(np.std(amp[200:-200]))
    assert sigma_psd == pytest.approx(sigma_emp, rel=0.10)


def test_sigma_path_gap_on_red_noise():
    """decimate="auto" vs 1: local_block sigma depends on the path, empirical does not."""
    from kbo_occultation.analysis.matched_filter import compute_baseline_and_sigma

    rng = np.random.default_rng(6)
    noise = _red_noise(rng)
    t = np.arange(N) * DT
    tt, ti = _template()
    std = {}
    sigma_med = {}
    for dec in ("auto", 1):
        b, s = compute_baseline_and_sigma(t, 1.0 + noise, 1.0, decimate=dec)
        sigma_med[dec] = np.median(s)
        for norm in ("local_block", "empirical"):
            r = sliding_matched_filter_snr(t, 1.0 + noise, tt, ti, baseline=b, sigma=s, normalization=norm)
            std[(dec, norm)] = np.std(r.snr[200:-200])
    # per-block MAD of short blocks sees only the high-frequency part of red noise
    assert sigma_med["auto"] < 0.9 * sigma_med[1]
    assert std[("auto", "local_block")] > 1.3 * std[(1, "local_block")] > 2.0
    # the empirical normalisation does not care which sigma path was used
    assert std[("auto", "empirical")] == pytest.approx(std[(1, "empirical")], rel=0.05)
    assert std[("auto", "empirical")] == pytest.approx(1.0, rel=0.2)


def test_gaps_keep_the_template_aligned_with_the_event():
    # An event with samples removed just after its centre (despike with fill="remove"): sliding over the
    # concatenated samples would misalign the template on one side; the gap-filled grid keeps the peak.
    from kbo_occultation.analysis.matched_filter import compute_baseline_and_sigma, sliding_matched_filter_snr

    dt, t_event = 0.005, 60.0
    rng = np.random.default_rng(4)
    time = np.arange(0.0, 120.0, dt)
    tt = np.arange(-0.4, 0.4, dt)
    template = 1.0 - 0.05 * np.exp(-0.5 * (tt / 0.03) ** 2) + 0.02 * np.exp(-0.5 * ((np.abs(tt) - 0.09) / 0.02) ** 2)
    signal = (1.0 + 0.01 * rng.standard_normal(len(time))) * np.interp(time - t_event, tt, template, left=1, right=1)
    gap = (time > t_event + 0.01) & (time < t_event + 0.06)
    results = {}
    for name, keep in (("full", np.ones(len(time), bool)), ("gapped", ~gap)):
        tk, sk = time[keep], signal[keep]
        baseline, sigma = compute_baseline_and_sigma(tk, sk, 0.8)
        mf = sliding_matched_filter_snr(tk, sk, tt, template, baseline=baseline, sigma=sigma)
        i = int(np.argmax(mf.snr))
        results[name] = (mf.snr[i], mf.time[i])
        assert np.all(np.diff(mf.time) > 0) and len(mf.amp_sigma) == len(mf.snr)
    (snr_full, t_full), (snr_gap, t_gap) = results["full"], results["gapped"]
    assert abs(t_gap - t_event) <= 2 * dt and abs(t_full - t_event) <= dt
    # the zero-filled samples carry no signal: at best the template energy kept (0.70 here) of the full SNR
    kept = np.sum((template - 1)[~((tt > 0.01) & (tt < 0.06))] ** 2) / np.sum((template - 1) ** 2)
    assert 0.9 * kept * snr_full < snr_gap <= 1.02 * snr_full
