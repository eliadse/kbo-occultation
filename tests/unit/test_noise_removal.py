import pandas as pd
import numpy as np
import pytest
import astropy.units as u

from kbo_occultation.analysis.injection import inject_occultation
from kbo_occultation.analysis.noise_removal import (make_whitener, threshold_for_far, Method, _vetoed)
from kbo_occultation.config import DC_CUT_HZ
from kbo_occultation.observations.dc_combine import (check_dc_crossover, combine_fast_and_dc,
                                                     raised_cosine_lowpass)
from kbo_occultation.observations.photometry import LightCurve
from kbo_occultation.simulation.instruments import Instrument


def test_raised_cosine_is_half_at_crossover_and_monotonic():
    f = np.linspace(0, 1, 1001)
    w = raised_cosine_lowpass(f, 0.3, 0.5)
    assert w[0] == 1.0 and w[-1] == 0.0
    assert w[np.argmin(np.abs(f - 0.3))] == pytest.approx(0.5, abs=1e-2)
    assert np.all(np.diff(w) <= 1e-12)


def test_crossover_validation():
    check_dc_crossover(0.3, 0.5)
    with pytest.raises(ValueError):
        check_dc_crossover(1.0, 0.5)          # the old default, above the DC Nyquist
    with pytest.raises(ValueError):
        check_dc_crossover(0.4, 0.5, 0.5)     # transition would reach past Nyquist
    for key, cut in DC_CUT_HZ.items():
        check_dc_crossover(cut, 0.5 if key != "lst1" else 0.25)


def test_dc_swap_keeps_fast_above_crossover_and_dc_below():
    dt, n = 0.01, 2 ** 15
    t = np.arange(n) * dt
    rng = np.random.default_rng(0)
    fast = 1.0 + 0.01 * rng.standard_normal(n)
    dc = 1.0 + 0.05 * np.sin(2 * np.pi * 0.05 * t)       # slow trend only the DC knows about
    out = combine_fast_and_dc(t, fast, dc, 0.3, taper_s=5.0)
    mid = slice(n // 4, 3 * n // 4)
    # slow trend imported
    assert np.corrcoef(out[mid], dc[mid])[0, 1] > 0.95
    # ends fall back to the fast signal
    assert np.allclose(out[:20], fast[:20], atol=0.03)
    # high-frequency content untouched: differences are smooth
    resid = out - fast
    spec = np.abs(np.fft.rfft(resid))
    f = np.fft.rfftfreq(n, dt)
    assert spec[f > 0.6].max() < 0.02 * spec.max()


def test_dc_swap_identity_when_dc_equals_fast():
    t = np.arange(4096) * 0.01
    x = 2.0 + np.sin(t)
    assert np.allclose(combine_fast_and_dc(t, x, x, 0.3), x)


def test_star_fraction_leaves_background_undimmed():
    t = np.arange(0, 10, 0.001)
    x = np.array([-100.0, 0.0, 100.0])
    inten = np.array([1.0, 0.0, 1.0])
    full = inject_occultation(t, np.ones_like(t), x, inten, 1000.0, t0_s=5.0)
    half = inject_occultation(t, np.ones_like(t), x, inten, 1000.0, t0_s=5.0, star_fraction=0.5)
    assert full.injected_signal.min() == pytest.approx(0.0, abs=0.02)
    assert half.injected_signal.min() == pytest.approx(0.5, abs=0.02)


def test_noise_budget_new_terms():
    tel = Instrument("MAGIC")
    base = tel.noise_budget(6.0, 524.288 * u.us, variance_floor=False, scint_coeff=1.5)
    new = tel.noise_budget(6.0, 524.288 * u.us)
    # radiometer k = 250/110, scaled by the whole variance relative to the star: (S + B) / S
    ratio = (new["star_photons"] + new["nsb_photons"]) / new["star_photons"]
    assert new["sigma_floor"] == pytest.approx(np.sqrt(2 * (250 / 110) / 2 ** 18) * ratio, rel=1e-6)
    assert new["sigma_total"] > base["sigma_total"]
    assert base["sigma_floor"] == 0.0
    # the floor averages down with the number of frames in a bin, red noise does not
    coarse = tel.noise_budget(6.0, 5 * u.ms, red_noise_rms=2e-3)
    assert coarse["sigma_floor"] < new["sigma_floor"] / 3
    assert coarse["sigma_red"] == pytest.approx(2e-3)
    assert Instrument("LST").noise_budget(6.0, 524.288 * u.us)["sigma_floor"] > 0   # radiometer k applies to LST-1 too
    # default scintillation coefficient is 1.5
    s1 = tel.noise_budget(6.0, 5 * u.ms, scint_coeff=1.0)["sigma_scint"]
    assert tel.noise_budget(6.0, 5 * u.ms)["sigma_scint"] == pytest.approx(1.5 * s1)


def test_whitener_flattens_red_noise_and_keeps_mean():
    rng = np.random.default_rng(1)
    n, dt = 2 ** 18, 0.001
    white = rng.standard_normal(n)
    red = np.cumsum(rng.standard_normal(n)); red = (red - red.mean()) / red.std() * 3
    sig = 100.0 * (1 + 0.01 * (white + 0.5 * red))
    lc = LightCurve(np.arange(n) * dt, sig)
    out = make_whitener(lc)(lc)
    assert out.signal.mean() == pytest.approx(sig.mean(), rel=1e-6)
    f = np.fft.rfftfreq(n, dt)
    p_in, p_out = np.abs(np.fft.rfft(sig - sig.mean())) ** 2, np.abs(np.fft.rfft(out.signal - out.signal.mean())) ** 2
    low, high = (f > 0.05) & (f < 0.5), f > 100
    assert p_out[low].mean() / p_out[high].mean() < 0.1 * p_in[low].mean() / p_in[high].mean()


def test_threshold_for_far():
    snr = np.array([3.2, 3.5, 4.0, 6.0, 8.0])
    assert threshold_for_far(snr, 1.0, 5.0, 3.0) == 3.0           # all 5 allowed
    assert threshold_for_far(snr, 1.0, 0.0, 3.0) > 8.0            # none allowed
    thr = threshold_for_far(snr, 2.0, 1.0, 3.0)                   # 2 allowed in 2 h
    assert (snr >= thr).sum() == 2


def test_veto_mask():
    m = Method("v", lambda lc: lc, veto_times=np.array([10.0]), veto_pad_s=1.0)
    assert list(_vetoed(np.array([8.0, 9.5, 10.5, 12.0]), m)) == [False, True, True, False]


# ───────────────────────────── array injections ─────────────────────────────

from kbo_occultation.analysis import min_size as _ms
from kbo_occultation.analysis.noise_removal import (ComparisonConfig, injection_efficiency_array,
                                                    shadow_offsets_s)
from kbo_occultation.analysis.mimic import MimicConfig, bin_lightcurve

_DT = 5e-4


def _array_setup(depth=0.05, n=120_000, seed=0, sigma=0.01):
    rng = np.random.default_rng(seed)
    tt = np.arange(-0.4, 0.4, 1e-4)
    ti = 1.0 - depth * np.exp(-(tt / 0.05) ** 2)
    v = 25000.0
    time = 1.7e9 + np.arange(n) * _DT
    lcs = {ch: LightCurve(time, 1.0 + sigma * rng.standard_normal(n)) for ch in "ABC"}
    methods = {ch: Method("raw", lambda lc: lc) for ch in lcs}
    patterns = {ch: {100.0: (tt * v, ti)} for ch in lcs}
    templates_m = {ch: {100.0: (tt, ti)} for ch in lcs}
    cfg = ComparisonConfig(mimic=MimicConfig(bin_samples=10), n_trials=6, segment_s=20.0, seed=1)
    return lcs, methods, patterns, templates_m, tt, ti, v, cfg


def test_array_injection_peak_snr_matches_expected_snr_on_white_noise():
    lcs, methods, patterns, templates_m, tt, ti, v, cfg = _array_setup()
    sf = {"A": 0.9, "B": 0.6, "C": 0.8}
    trials, cands = injection_efficiency_array(
        lcs, methods, patterns, templates_m, 0.8, v, sf, [8.0, 52.0], cfg, np.random.default_rng(2),
        [100.0], direction_enu=np.array([1.0, 0.0, 0.0]))
    assert len(trials) == cfg.n_trials * 3
    t_bin = bin_lightcurve(LightCurve(1.7e9 + np.arange(len(tt)) * 1e-4 + 0.0, np.ones(len(tt))), 1)  # noqa: F841
    # expected: binned template residual (star-diluted) over the binned white noise
    dt_b = 10 * _DT
    grid = np.arange(tt.min(), tt.max(), dt_b)
    res = np.interp(grid, tt, ti) - 1.0
    freq = np.linspace(0.0, 0.5 / dt_b, 4097)
    for ch in "ABC":
        sigma_b = 0.01 / np.sqrt(10)
        psd = np.full_like(freq, 2.0 * sigma_b ** 2 * dt_b)
        expect = _ms.expected_snr(sf[ch] * res, freq, psd, 1.0 / dt_b)
        got = np.median([r["peak_snr"] for r in trials if r["channel"] == ch])
        assert got == pytest.approx(expect, rel=0.15)


def test_array_injection_good_window_of_60s_is_finite_and_zero_depth_is_not_detected():
    lcs, methods, patterns, templates_m, tt, ti, v, cfg = _array_setup()
    patterns = {ch: {100.0: (tt * v, np.ones_like(ti))} for ch in lcs}          # nothing injected, dip bank kept
    trials, cands = injection_efficiency_array(
        lcs, methods, patterns, templates_m, 0.8, v, {c: 1.0 for c in lcs}, [8.0, 52.0], cfg,
        np.random.default_rng(3), [100.0])
    assert len(trials) == cfg.n_trials * 3
    assert np.all(np.isfinite([r["peak_snr"] for r in trials]))
    assert max(r["peak_snr"] for r in trials) < 6.0


def test_array_injection_too_short_good_window_returns_nothing():
    lcs, methods, patterns, templates_m, tt, ti, v, cfg = _array_setup()
    trials, cands = injection_efficiency_array(
        lcs, methods, patterns, templates_m, 0.8, v, {c: 1.0 for c in lcs}, [20.0, 22.0], cfg,
        np.random.default_rng(3), [100.0])
    assert trials == [] and cands == []


def test_shadow_offsets_follow_baseline_projection():
    from kbo_occultation.config import ORM_ARRAY
    off = shadow_offsets_s(np.array([1.0, 0.0, 0.0]), ["A", "B", "C"], 25000.0)
    assert off["A"] == 0.0
    assert off["B"] == pytest.approx(ORM_ARRAY.baseline_enu_m("A", "B")[0] / 25000.0)
    assert off["C"] == pytest.approx(ORM_ARRAY.baseline_enu_m("A", "C")[0] / 25000.0)
    iso = shadow_offsets_s(None, ["A", "B", "C"], 25000.0, np.random.default_rng(0))
    assert all(abs(x) <= 200.0 / 25000.0 for x in iso.values())


def test_search_lightcurve_peak_near_sits_at_the_injected_centre():
    from kbo_occultation.analysis.mimic import search_lightcurve
    lcs, methods, patterns, templates_m, tt, ti, v, cfg = _array_setup(depth=0.2, n=60_000)
    lc = lcs["A"]
    t0 = float(lc.time[0] + 15.0)
    inj = inject_occultation(lc.time, lc.signal, tt * v, ti, v, t0_s=t0)
    binned = bin_lightcurve(LightCurve(lc.time, inj.injected_signal), 10)
    rows, _, calib = search_lightcurve(binned, templates_m["A"], 3.0, 0.8, None, peak_near=(t0, 0.05))
    assert abs(calib["peak_time"] - t0) <= 0.01
    assert calib["peak_snr"] == pytest.approx(max(r["snr"] for r in rows), rel=1e-9)
    assert calib["peak_radius_m"] == 100.0
    # a window with no lag gives nan, and no window leaves calib untouched
    assert np.isnan(search_lightcurve(binned, templates_m["A"], 3.0, 0.8, None, peak_near=(t0 + 1e5, 0.05))[2]["peak_snr"])
    assert "peak_snr" not in search_lightcurve(binned, templates_m["A"], 3.0, 0.8, None)[2]


def test_array_injection_deep_event_is_always_detected_in_coincidence_and_shifted_by_the_offsets():
    from kbo_occultation.config import ORM_ARRAY
    lcs, methods, patterns, templates_m, tt, ti, v, cfg = _array_setup(depth=0.3)
    v_slow = 2000.0                                       # slow shadow: offsets of tens of ms, above the 5 ms bin
    patterns = {ch: {100.0: (tt * v_slow, ti)} for ch in lcs}
    trials, cands = injection_efficiency_array(
        lcs, methods, patterns, templates_m, 0.8, v_slow, {c: 1.0 for c in lcs}, [8.0, 52.0], cfg,
        np.random.default_rng(4), [100.0], direction_enu=np.array([1.0, 0.0, 0.0]))
    t = pd.DataFrame(trials)
    c = pd.DataFrame(cands)
    for df in (t, c):
        df["night"], df["observation"], df["correction"], df["sf_mode"] = "n", "o", "raw", "measured"
    # the pattern really sits at t0 + offset: the peak is at the shifted time, not at the common t0
    assert (t["peak_dt_s"].abs() <= 0.01).all()
    for k, g in t.groupby("trial"):
        g = g.set_index("channel")
        assert g.loc["B", "t0_s"] - g.loc["A", "t0_s"] == pytest.approx(ORM_ARRAY.baseline_enu_m("A", "B")[0] / v_slow, abs=1e-6)
        assert g.loc["C", "t0_s"] - g.loc["A", "t0_s"] == pytest.approx(ORM_ARRAY.baseline_enu_m("A", "C")[0] / v_slow, abs=1e-6)
    thr = pd.DataFrame([{"far_per_hr": 1.0, "config": "2of3", "k": 2, "threshold": 6.0},
                        {"far_per_hr": 1.0, "config": "3of3", "k": 3, "threshold": 6.0}])
    eff = _ms.measured_efficiency(t, c, thr, tolerance_s=0.4)
    assert (eff["eff"] == 1.0).all() and (eff["n"] == cfg.n_trials).all()


# ───────────────────────────── full-run study ───────────────────────────────

from kbo_occultation.analysis.excursions import fill_intervals, flag_excursions, intervals_mask, merge_intervals
from kbo_occultation.analysis.noise_removal import (FullRunJob, LocalStarFraction, _tag_vetoes, apply_chi2_cut,
                                                    build_methods_full, compose, efficiency_at_far,
                                                    far_at_threshold, far_threshold, hit_snr,
                                                    make_block_whitener, make_excursion_cleaner, rank_methods,
                                                    run_full_run_job, threshold_at_efficiency)

_FDT = 524.288e-6


def _white_run(seconds=120.0, sigma=0.01, seed=0):
    rng = np.random.default_rng(seed)
    n = int(seconds / _FDT)
    t = 1.7e9 + np.arange(n) * _FDT
    return t, 1.0 + sigma * rng.standard_normal(n)


def test_flag_excursions_flags_a_long_dip_and_a_step_but_not_an_event():
    t, s = _white_run()
    rel = t - t[0]
    dip = (rel >= 30.0) & (rel < 32.0)
    s_dip = np.where(dip, s * 0.7, s)
    iv = flag_excursions(t, s_dip)
    assert len(iv) == 1 and iv[0, 0] <= t[0] + 29.0 + 0.3 and iv[0, 1] >= t[0] + 33.0 - 0.3
    s_step = np.where(rel >= 60.0, s * 1.05, s)
    iv = flag_excursions(t, s_step)
    assert len(iv) >= 1 and np.any((iv[:, 0] <= t[0] + 60.0) & (iv[:, 1] >= t[0] + 60.0))
    event = 1.0 - 0.5 * np.exp(-(((rel - 80.0) / 0.05) ** 2))          # deep, ~0.1 s core
    assert len(flag_excursions(t, s * event)) == 0
    assert len(flag_excursions(t, s)) == 0


def test_flag_excursions_follows_a_changing_noise_level():
    t, s = _white_run(sigma=0.01)
    rel = t - t[0]
    rng = np.random.default_rng(5)
    s = np.where(rel >= 60.0, 1.0 + 0.03 * rng.standard_normal(len(s)), s)   # noise x3 in the second half
    assert len(flag_excursions(t, s)) == 0


def test_fill_intervals_is_affine_on_a_fixed_mask_and_draws_a_line():
    rng = np.random.default_rng(1)
    t = np.arange(10_000) * 0.01
    a, b = rng.standard_normal(len(t)), rng.standard_normal(len(t))
    iv = np.array([[20.0, 25.0], [25.1, 26.0], [60.0, 61.0], [-5.0, 0.5]])   # two closer than edge_s; one cut by the edge
    f = lambda x: fill_intervals(t, x, iv, edge_s=0.25)
    assert np.allclose(f(a + b), f(a) + f(b) - f(np.zeros(len(t))))
    x = np.where((t >= 20) & (t <= 26), 99.0, 1.0 + t / 100.0)
    y = f(x)
    inside = (t >= 20.0) & (t <= 26.0)
    assert np.all(np.abs(y[inside] - (1.0 + t[inside] / 100.0)) < 0.01)    # the line between the edge means
    assert np.allclose(y[t <= 0.5], np.mean(x[(t > 0.5) & (t <= 0.75)]))  # one side only: that side's mean
    with pytest.raises(AssertionError):     # a median fill would not be affine
        med = lambda x: np.where(intervals_mask(t, iv), np.median(x), x)
        assert np.allclose(med(a + b), med(a) + med(b) - med(np.zeros(len(t))))


def test_cleaner_on_a_segment_matches_the_full_run_away_from_the_segment_edges():
    t, s = _white_run(seconds=200.0)
    rel = t - t[0]
    s = np.where((rel >= 95.0) & (rel < 97.0), s * 0.7, s)
    full = LightCurve(t, s)
    clean = make_excursion_cleaner(full, "fast")
    assert len(clean.intervals) == 1
    c_full = clean(full).signal
    a, b = np.searchsorted(rel, 60.0), np.searchsorted(rel, 140.0)
    c_seg = clean(LightCurve(t[a:b], s[a:b])).signal
    centre = slice(int(0.25 * (b - a)), int(0.75 * (b - a)))
    assert np.allclose(c_seg[centre], c_full[a:b][centre])


def test_block_whitener_matches_global_on_stationary_noise_and_follows_a_changing_one():
    from kbo_occultation.analysis.spectra import lightcurve_psd
    t, s = _white_run(seconds=240.0, sigma=0.01, seed=2)
    rng = np.random.default_rng(3)
    red = np.cumsum(rng.standard_normal(len(t)))
    red = (red - uniform_filter1d_(red, 4001)) * 2e-3
    stat = LightCurve(t, s + red)
    def low_over_high(y, sel):
        f, p = lightcurve_psd(LightCurve(t[sel], y[sel]), 2 ** 14)
        return np.median(p[(f > 0.3) & (f < 3)]) / np.median(p[f > 100])

    white = LightCurve(t, s)          # white noise: both are close to the identity (gain capped at 1, cut by the PSD scatter)
    yw = make_block_whitener(white, 60.0)(white).signal
    assert np.std(yw - s) < 0.12 * np.std(s) and np.std(yw) > 0.9 * np.std(s)
    g, bw = make_whitener(stat), make_block_whitener(stat, 60.0)
    yg, yb = g(stat).signal, bw(stat).signal
    assert np.std(yb - yg) < 0.15 * np.std(yg - yg.mean())          # 60 s PSDs scatter around the global one
    every = np.ones(len(t), bool)
    assert low_over_high(yb, every) == pytest.approx(low_over_high(yg, every), rel=0.2)
    # red noise only in the second half: the block whitener flattens both halves
    rel = t - t[0]
    piece = LightCurve(t, s + np.where(rel >= 120.0, 4.0 * red, 0.0))
    yg, yb = make_whitener(piece)(piece).signal, make_block_whitener(piece, 60.0)(piece).signal

    first, second = rel < 110.0, rel > 130.0
    flat_b = [low_over_high(yb, first), low_over_high(yb, second)]
    flat_g = [low_over_high(yg, first), low_over_high(yg, second)]
    assert max(abs(np.log(x)) for x in flat_b) < max(abs(np.log(x)) for x in flat_g)


def uniform_filter1d_(x, n):
    from scipy.ndimage import uniform_filter1d
    return uniform_filter1d(x, n, mode="reflect")


def test_compose_applies_in_order():
    t = np.arange(10.0)
    add = lambda lc: LightCurve(lc.time, lc.signal + 1.0)
    dbl = lambda lc: LightCurve(lc.time, lc.signal * 2.0)
    assert np.allclose(compose(add, dbl)(LightCurve(t, np.zeros(10))).signal, 2.0)
    assert np.allclose(compose(dbl, add)(LightCurve(t, np.zeros(10))).signal, 1.0)


def test_build_methods_full_without_dc_and_the_clean_methods_reshape_with_the_base():
    t, s = _white_run(seconds=150.0)
    rel = t - t[0]
    s = np.where((rel >= 70.0) & (rel < 73.0), s * 0.7, s)
    ms_ = build_methods_full(LightCurve(t, s), None, "m2")
    assert "clean_dc+whitened" not in ms_ and "dc_despike_veto" not in ms_ and "swapnyq_detrend_5s" not in ms_
    assert len(ms_) == 12
    m = ms_["clean_fast+whitened"]
    assert m.template_correct is not None and len(m.clean_intervals) == 1
    v = ms_["veto_fast+whitened"]
    assert np.array_equal(v.veto_intervals, m.clean_intervals) and v.template_correct is None
    seg = LightCurve(t, s)
    assert np.allclose(v.correct(seg).signal, m.template_correct(seg).signal)    # the same whitener
    assert np.all(_vetoed(np.array([t[0] + 71.0]), v)) and not np.any(_vetoed(np.array([t[0] + 20.0]), v))


def test_local_star_fraction_follows_the_level_and_falls_back():
    t = 1.7e9 + np.arange(200_000) * _FDT
    level = np.where(t - t[0] < 50.0, 2.0, 4.0)
    lc = LightCurve(t, level)
    sf = LocalStarFraction({"A": lc, "C": lc}, {"A": 1.0, "C": np.nan}, {"A": 0.5, "C": 0.7})
    assert sf.value("A", t[0] + 10.0) == (pytest.approx(0.5), False)
    assert sf.value("A", t[0] + 90.0) == (pytest.approx(0.75), False)
    assert sf.value("C", t[0] + 10.0) == (0.7, True)
    sf_hi = LocalStarFraction({"A": lc}, {"A": 3.0}, {"A": 0.6})
    assert sf_hi.value("A", t[0] + 10.0) == (0.6, True)          # NSB above the level: model value


def test_search_lightcurve_chi2_option_default_unchanged():
    from kbo_occultation.analysis.mimic import search_lightcurve
    lcs, methods, patterns, templates_m, tt, ti, v, cfg = _array_setup(n=80_000)
    binned = bin_lightcurve(lcs["A"], 10)
    rows = search_lightcurve(binned, templates_m["A"], 3.0, 0.8, None)[0]
    same = search_lightcurve(binned, templates_m["A"], 3.0, 0.8, None, max_chi2_reduced=None)[0]
    assert rows == same
    cut = search_lightcurve(binned, templates_m["A"], 3.0, 0.8, None, max_chi2_reduced=1.0)[0]
    assert all(r["chi2_reduced"] <= 1.0 for r in cut)


def _toy_tables():
    trials = pd.DataFrame({"night": "n", "observation": "o", "channel": "A", "telescope": "MAGIC-2",
                           "method": "m", "radius_m": 100.0, "trial": range(4), "vetoed": [False, False, False, True],
                           "in_good": [True, False, True, True]})
    cands = pd.DataFrame({"night": "n", "observation": "o", "channel": "A", "method": "m", "radius_m": 100.0,
                          "trial": [0, 0, 1, 2, 3], "dt_s": [0.01, 0.3, -0.04, 0.02, 0.0],
                          "snr": [8.0, 20.0, 6.0, 9.0, 30.0], "chi2_reduced": [1.0, 1.0, 1.5, 3.0, 1.0]})
    return trials, cands


def test_hit_snr_window_chi2_and_veto():
    trials, cands = _toy_tables()
    h = hit_snr(trials, cands, 0.05, 2.0)
    assert list(h) == [8.0, 6.0, -np.inf, -np.inf]          # 20 is outside +-0.05 s, 9 fails chi2, trial 3 vetoed
    assert list(hit_snr(trials, cands, 0.05, None)) == [8.0, 6.0, 9.0, -np.inf]
    assert list(hit_snr(trials, cands, 0.5, None))[0] == 20.0


def test_threshold_at_efficiency_and_not_reached():
    assert threshold_at_efficiency([10, 8, 6, -np.inf]) == 8.0
    assert threshold_at_efficiency([10, 8, 6, 4, -np.inf]) == 6.0      # 3 of 5 at >= 6
    assert np.isnan(threshold_at_efficiency([10, -np.inf, -np.inf, -np.inf]))
    assert np.isnan(threshold_at_efficiency([]))


def test_far_helpers_and_chi2_cut():
    real = pd.DataFrame({"snr": [3.5, 5.0, 7.0, 9.0], "chi2_reduced": [1.0, 3.0, 1.0, np.nan],
                         "vetoed": [False, False, False, False]})
    assert len(apply_chi2_cut(real, 2.0)) == 2 and len(apply_chi2_cut(real, None)) == 4
    assert far_at_threshold(real, 2.0, 4.0, 2.0) == (0.5, 1)
    assert far_at_threshold(real, 2.0, 4.0, None) == (1.5, 3)
    assert np.isnan(far_at_threshold(real, 2.0, np.nan)[0])
    assert far_threshold(real, 1.0, 1.0, None) == pytest.approx(np.nextafter(7.0, np.inf))
    thr, eff = efficiency_at_far(real, 1.0, [8.0, 6.0, -np.inf], 1.0, 2.0)
    assert thr == pytest.approx(3.5) and eff == pytest.approx(2 / 3)   # passing: 3.5, 7.0 -> one allowed per hour


def test_rank_methods_tie_break_and_not_reached_last():
    s = pd.DataFrame({"method": ["a", "b", "c", "d"], "evaluation": "full", "telescope": "pooled", "radius_m": 100.0,
                      "far50": [0.0, 0.0, 0.59, np.nan], "thr50": [6.0, 8.0, 5.0, np.nan],
                      "max_real": [5.0, 5.0, 6.0, 4.0], "hit_frac": [0.9, 0.8, 0.9, 0.3]})
    r = rank_methods(s, by="far50")
    assert list(r.method) == ["b", "a", "c", "d"]
    assert np.isnan(r.loc[4, "margin"])


def test_rank_methods_by_efficiency_at_far():
    s = pd.DataFrame({"method": ["a", "b", "c", "d"], "evaluation": "full", "telescope": "pooled", "radius_m": 100.0,
                      "far50": 0.0, "thr50": [6.0, 8.0, 5.0, np.nan], "max_real": 5.0, "hit_frac": [0.9, 0.8, 0.9, 0.3],
                      "eff_far0": [0.5, 0.6, 0.1, 0.0], "eff_far1": [0.7, 0.7, 0.4, np.nan],
                      "eff_far10": [0.9, 0.8, 0.5, 0.0]})
    r = rank_methods(s)                       # headline: eff_far1, ties by eff_far0 then eff_far10
    assert list(r.method) == ["b", "a", "c", "d"]
    with pytest.raises(ValueError):
        rank_methods(s, by="eff_far3")


def test_tag_vetoes_in_good_and_cleaned():
    m = Method("v", lambda lc: lc, veto_intervals=np.array([[10.0, 12.0]]))
    rows = [{"time_s": 11.0}, {"time_s": 20.0}, {"time_s": 31.0}]
    _tag_vetoes(rows, "time_s", m, (15.0, 40.0), np.array([[30.0, 32.0]]))
    assert [r["vetoed"] for r in rows] == [True, False, False]
    assert [r["in_good"] for r in rows] == [False, True, True]
    assert [r["in_cleaned"] for r in rows] == [False, False, True]
    assert np.allclose([r["clean_edge_s"] for r in rows], [19.0, 10.0, 1.0])
    rows = [{"time_s": 11.0}]
    _tag_vetoes(rows, "time_s", m, (15.0, 40.0), None)
    assert np.isnan(rows[0]["clean_edge_s"])


def test_full_run_job_searches_each_radius_with_its_own_template(tmp_path):
    import json
    t, s = _white_run(seconds=150.0, seed=7)
    path = tmp_path / "run.npz"
    np.savez(path, meta=json.dumps({"source": "toy"}), t0=t[0], dt=_FDT, n=len(t), var_A_clean=s, var_A_raw=s)
    tt = np.arange(-0.4, 0.4, 1e-3)
    bank = {50.0: (tt, 1.0 - 0.05 * np.exp(-(tt / 0.03) ** 2)), 300.0: (tt, 1.0 - 0.3 * np.exp(-(tt / 0.08) ** 2))}
    cfg = ComparisonConfig(mimic=MimicConfig(bin_samples=10), n_trials=4, segment_s=20.0, seed=0)
    job = FullRunJob("n", "o", "A", "MAGIC-2", "whitened", str(path), None, "m2", (t[0] + 40.0, t[0] + 90.0), bank,
                     25000.0, 0.8, 0.0, 0.9, 1)
    out = run_full_run_job(job, cfg)
    real, trials, cands = (pd.DataFrame(out[k]) for k in ("real", "trials", "cands"))
    assert set(real.radius_m) <= {50.0, 300.0} and set(trials.radius_m) == {50.0, 300.0}
    assert set(cands.template_radius_m) <= {50.0, 300.0}
    assert (cands.template_radius_m == cands.radius_m).all()            # matched: the injected template only
    assert len(trials) == 2 * cfg.n_trials and not trials.sf_fallback.any()
    assert trials.star_fraction.between(0.99, 1.0).all()                # NSB 0: the whole level is star
    deep = trials[trials.radius_m == 300.0]
    assert (hit_snr(deep.assign(vetoed=False), cands, 0.05, None) > 10).all()
    live = out["live"][0]
    assert live["hours"] == pytest.approx(150.0 / 3600.0, rel=1e-3)
    assert live["hours_good"] == pytest.approx(50.0 / 3600.0, rel=1e-2)
    # same seed, other method: the same injection times
    job2 = FullRunJob(**{**job.__dict__, "method": "raw"})
    assert [r["t0_s"] for r in run_full_run_job(job2, cfg)["trials"]] == list(trials.t0_s)


# ───────────────────────── duration test and the 2026-12-15 defaults ─────────────────────────

def test_duration_ratio_passes_an_event_and_flags_a_slow_dip():
    """Gaussian dips on white noise: the template's own event gives ~0.69 (s = 4), a dip 6x longer gives > 1."""
    from kbo_occultation.analysis.matched_filter import duration_ratios, template_core_width_s
    from kbo_occultation.analysis.mimic import search_lightcurve
    lcs, methods, patterns, templates_m, tt, ti, v, cfg = _array_setup(depth=0.03, n=120_000)
    lc = lcs["A"]
    t_ev, t_slow = float(lc.time[0] + 20.0), float(lc.time[0] + 40.0)
    sig = lc.signal * (1.0 - 0.03 * np.exp(-0.5 * ((lc.time - t_ev) / (0.05 / np.sqrt(2))) ** 2))
    sig = sig * (1.0 - 0.015 * np.exp(-0.5 * ((lc.time - t_slow) / 0.3) ** 2))
    binned = bin_lightcurve(LightCurve(lc.time, sig), 10)
    rows = search_lightcurve(binned, templates_m["A"], 5.0, 0.8, None, duration_stretch=4.0)[0]
    ev = max((r for r in rows if abs(r["time_s"] - t_ev) < 0.05), key=lambda r: r["snr"])
    slow = max((r for r in rows if abs(r["time_s"] - t_slow) < 0.5), key=lambda r: r["snr"])
    assert 0.5 < ev["duration_ratio"] < 0.9
    assert slow["duration_ratio"] > 1.2
    cut = search_lightcurve(binned, templates_m["A"], 5.0, 0.8, None, duration_stretch=4.0, max_duration_ratio=1.0)[0]
    assert any(abs(r["time_s"] - t_ev) < 0.05 for r in cut)
    assert not any(abs(r["time_s"] - t_slow) < 0.5 for r in cut)
    # without the option nothing changes and no column is added; the cut alone is an error
    plain = search_lightcurve(binned, templates_m["A"], 5.0, 0.8, None)[0]
    assert all("duration_ratio" not in r for r in plain)
    with pytest.raises(ValueError):
        search_lightcurve(binned, templates_m["A"], 5.0, 0.8, None, max_duration_ratio=1.0)
    # core width of a Gaussian of 1/e half-width 0.05 s: FWHM = 2 * 0.05 * sqrt(ln 2)
    assert template_core_width_s(tt, ti) == pytest.approx(2 * 0.05 * np.sqrt(np.log(2)), abs=2e-4)
    # no stretched lag near a candidate at the very end: NaN (passes)
    assert np.isnan(duration_ratios(binned.time, binned.signal, tt, ti, [binned.time[-1]], [6.0])[0])


def test_duration_cut_in_the_summary_helpers():
    from kbo_occultation.analysis.noise_removal import apply_duration_cut, apply_shape_cuts
    real = pd.DataFrame({"snr": [5.0, 7.0, 9.0], "chi2_reduced": [1.0, 1.0, 1.0],
                         "duration_ratio": [0.7, 1.7, np.nan], "vetoed": False})
    assert list(apply_duration_cut(real).snr) == [5.0, 9.0]              # NaN passes
    assert len(apply_duration_cut(real, None)) == 3
    assert len(apply_duration_cut(real.drop(columns="duration_ratio"))) == 3   # tables from before the test
    assert far_threshold(real, 1.0, 1.0, 2.0) == pytest.approx(np.nextafter(5.0, np.inf))
    assert far_threshold(real, 1.0, 1.0, 2.0, max_duration_ratio=None) == pytest.approx(np.nextafter(7.0, np.inf))
    assert len(apply_shape_cuts(real, 0.5)) == 0
    trials, cands = _toy_tables()
    cands = cands.assign(duration_ratio=[1.6, 0.5, 0.5, 0.5, 0.5])
    assert list(hit_snr(trials, cands, 0.05, 2.0)) == [-np.inf, 6.0, -np.inf, -np.inf]
    assert list(hit_snr(trials, cands, 0.05, 2.0, max_duration_ratio=None)) == [8.0, 6.0, -np.inf, -np.inf]


def test_search_defaults_of_2026_12_15():
    import inspect
    from kbo_occultation.analysis.matched_filter import (empirical_filter_sigma, sliding_matched_filter_snr,
                                                         DURATION_STRETCH, MAX_DURATION_RATIO)
    from kbo_occultation.analysis.mimic import CORRECTIONS, search_lightcurve
    from kbo_occultation.analysis.search import search_observation
    cfg = MimicConfig()
    assert cfg.corrections == ("veto_fast+whitened",) and cfg.sigma_method == "sliding"
    assert cfg.baseline_method == "median" and cfg.duration_stretch == DURATION_STRETCH == 4.0
    assert MAX_DURATION_RATIO == 1.5 and CORRECTIONS == ("veto_fast+whitened",)
    for fn, arg in ((empirical_filter_sigma, "method"), (sliding_matched_filter_snr, "sigma_method"),
                    (search_lightcurve, "sigma_method")):
        assert inspect.signature(fn).parameters[arg].default == "sliding"
    p = inspect.signature(search_observation).parameters
    assert p["correction"].default == "whitened"
    assert {50.0, 100.0} <= set(p["template_radii_m"].default)
    assert p["max_duration_ratio"].default == 1.5 and p["max_chi2_reduced"].default == 2.0
