import numpy as np
import pandas as pd
import pytest

from kbo_occultation.analysis import min_size as ms
from kbo_occultation.analysis import synthetic as sy
from kbo_occultation.analysis.coincidence import TelescopeSearchResult, match_coincidences
from kbo_occultation.analysis.matched_filter import Candidate
from kbo_occultation.analysis.mimic import matched_filter_trace, search_lightcurve
from kbo_occultation.config import COINCIDENCE_JITTER_S, LST_ARRAY, ORM_ARRAY
from kbo_occultation.observations.photometry import LightCurve


@pytest.fixture(scope="module")
def cfg():
    return ms.MinSizeConfig(time_resolved=False)


def test_lst_array_geometry_and_tolerance(cfg):
    assert LST_ARRAY.channels() == ("L1", "L2", "L3", "L4")
    assert LST_ARRAY.max_baseline_m() == pytest.approx(177.8, abs=0.1)                 # LST-1 to LST-4
    v = cfg.velocity_mps()
    assert cfg.tolerance_s(LST_ARRAY) == pytest.approx(LST_ARRAY.max_baseline_m() / v + COINCIDENCE_JITTER_S)
    assert cfg.tolerance_s() == cfg.tolerance_s(ORM_ARRAY)                             # default unchanged


def test_profile_from_psd_round_trips_the_psd(cfg):
    freq = np.linspace(0.0, 0.5 / cfg.bin_dt_s, 2049)
    sigma = 0.004
    white = 2.0 * sigma ** 2 * cfg.bin_dt_s
    psd = white + 1e-6 / np.maximum(freq, 0.1)
    star = ms.TargetStar("s", 8.5, 0.02)
    p = sy.profile_from_psd("n", "o", "L2", 8.5, cfg, freq, psd, sigma, array=LST_ARRAY)
    assert p.telescope == "LST-2" and p.star_fraction == 1.0
    np.testing.assert_allclose(ms.noise_psd(p, star, cfg), psd, rtol=1e-12)
    assert ms.noise_psd(p, star, cfg, theory_only=True)[0] == pytest.approx(white)
    assert np.all(p.S_excess >= 0.0)


def test_synthetic_night_resolves_lst_channels():
    night = sy.SyntheticNight("n", ["L1", "L4"], array=LST_ARRAY)
    assert night.telescope("L4").name == "LST-4"


def _toy_tables(snrs_by_trial, channels=("L1", "L2", "L3"), radius=50.0):
    """trials / cands tables of calibrate_run for hand-made candidates: {trial: {channel: snr}}, event at t0 = 10 s."""
    run = dict(night="n", observation="o", correction="whitened", sf_mode="measured")
    trials, cands = [], []
    for trial, per_ch in snrs_by_trial.items():
        for ch in channels:
            trials.append({**run, "radius_m": radius, "trial": trial, "channel": ch, "t0_s": 10.0})
        for ch, snr in per_ch.items():
            cands.append({**run, "radius_m": radius, "trial": trial, "channel": ch, "snr": snr, "time_s": 10.01,
                          "chi2_reduced": 1.0})
    return pd.DataFrame(trials), pd.DataFrame(cands)


def test_efficiency_vs_threshold_counts_k_of_n():
    trials, cands = _toy_tables({0: {"L1": 8.0, "L2": 6.0}, 1: {"L1": 5.0, "L2": 5.0, "L3": 5.0}, 2: {"L3": 9.0}})
    s = [4.0, 5.5, 7.0, 9.5]
    e2 = ms.efficiency_vs_threshold(trials, cands, s, 2, 0.1).set_index("threshold")
    assert list(e2["hits"]) == [2, 1, 0, 0] and (e2["n"] == 3).all()
    e3 = ms.efficiency_vs_threshold(trials, cands, s, 3, 0.1).set_index("threshold")
    assert list(e3["hits"]) == [1, 0, 0, 0]
    e1 = ms.efficiency_vs_threshold(trials, cands, s, 1, 0.1).set_index("threshold")
    assert list(e1["hits"]) == [3, 2, 2, 0]


def test_efficiency_vs_threshold_matches_measured_efficiency():
    trials, cands = _toy_tables({0: {"L1": 8.0, "L2": 6.0}, 1: {"L1": 5.0, "L2": 5.0}, 2: {"L3": 9.0, "L2": 7.0}})
    thr = pd.DataFrame([{"far_per_hr": 1.0, "config": "2of3", "threshold": 5.5}])
    meas = ms.measured_efficiency(trials, cands, thr, 0.1)
    row = meas[meas["config"] == "2of3"].iloc[0]
    new = ms.efficiency_vs_threshold(trials, cands, [5.5], 2, 0.1).iloc[0]
    assert (row["hits"], row["n"]) == (new["hits"], new["n"])


def test_threshold_at_efficiency_interpolates():
    g = pd.DataFrame({"radius_m": 50.0, "threshold": [3.0, 4.0, 5.0, 6.0], "n": 100,
                      "eff": [1.0, 0.95, 0.85, 0.4], "eff_err": 0.02})
    out = ms.threshold_at_efficiency(g, 0.9).iloc[0]
    assert out["s_level"] == pytest.approx(4.5)
    assert out["s_lo"] < out["s_level"] < out["s_hi"]
    assert np.isnan(ms.threshold_at_efficiency(g.assign(eff=[0.8, 0.7, 0.6, 0.3]), 0.9).iloc[0]["s_level"])


# ---- multiplicity study (lst4-multiplicity-plan.md)

class _Flat:
    """A rate curve of constant rate [1/s] (``coincidence_rate`` only calls ``rate``)."""
    def __init__(self, per_s):
        self.per_s = per_s

    def rate(self, s):
        return self.per_s * 3600.0


def _mc_rate(k, r_tau, tau, live_s, span_cut, seed=0, n_ch=4):
    """Events per second of ``match_coincidences`` on ``n_ch`` independent Poisson streams of rate r_tau / tau."""
    rng = np.random.default_rng(seed)
    res = []
    for i in range(n_ch):
        t = np.sort(rng.uniform(0.0, live_s, rng.poisson(r_tau / tau * live_s)))
        res.append(TelescopeSearchResult(f"c{i}", f"c{i}", [Candidate(float(x), 4.0, 1.0) for x in t], 0.0, live_s))
    return len(match_coincidences(res, tau, k, tau if span_cut else None)) / live_s


@pytest.mark.parametrize("k, r_tau, live_s, tol", [
    (2, 0.02, 2e4, 0.05), (3, 0.02, 6e5, 0.05),
    (2, 0.05, 2e4, 0.12), (3, 0.05, 1e5, 0.12), (4, 0.05, 6e5, 0.12)])
@pytest.mark.parametrize("span_cut", [False, True])
def test_coincidence_rate_matches_monte_carlo(k, r_tau, live_s, tol, span_cut):
    tau = 0.04
    mc = _mc_rate(k, r_tau, tau, live_s, span_cut)
    curves = {f"c{i}": _Flat(r_tau / tau) for i in range(4)}
    an = ms.coincidence_rate(curves, 4.0, tau, k, span_cut) / 3600.0
    n_events = mc * live_s
    # Monte Carlo error: Poisson in the number of events, doubled for the clustering of the chance events
    stat = 2.0 / np.sqrt(max(n_events, 1.0))
    assert abs(mc / an - 1.0) < tol + stat, (mc / an, n_events)


@pytest.mark.parametrize("k", [2, 3, 4])
def test_coincidence_rate_leading_order_at_small_rate(k):
    from math import factorial
    tau, r = 0.04, 1e-3 / 0.04                                       # r tau = 1e-3
    curves = {f"c{i}": _Flat(r) for i in range(4)}
    n_sub = {2: 6, 3: 4, 4: 1}[k]
    lead = n_sub * r ** k * tau ** (k - 1) * 3600.0
    assert ms.coincidence_rate(curves, 4.0, tau, k) == pytest.approx(factorial(k) * lead, rel=0.02)
    assert ms.coincidence_rate(curves, 4.0, tau, k, span_cut=True) == pytest.approx(k * lead, rel=0.02)


def test_coincidence_rate_unequal_rates_and_limits():
    tau = 0.04
    curves = {"a": _Flat(0.5), "b": _Flat(0.1), "c": _Flat(0.02)}
    assert ms.coincidence_rate(curves, 4.0, tau, 4) == 0.0                     # more than the telescopes
    assert ms.coincidence_rate({"a": _Flat(0.0), "b": _Flat(0.0)}, 4.0, tau, 2) == 0.0
    assert ms.coincidence_rate(curves, 4.0, tau, 2) > ms.coincidence_rate(curves, 4.0, tau, 3) > 0.0
    assert ms.coincidence_rate(curves, 4.0, tau, 1) == pytest.approx(           # every cluster: R exp(-R tau) per second
        0.62 * np.exp(-0.62 * tau) * 3600.0, rel=1e-9)


def test_thresholds_table_floor_and_span_cut():
    rng = np.random.default_rng(1)
    curves = {f"L{i}": ms.RateCurve(2.0 + rng.exponential(0.5, 8000), 5.0) for i in range(4)}
    tau = 0.037
    t3 = ms.thresholds_table(curves, tau, [1.0], floor=3.0).query("k == 3").iloc[0]
    t2 = ms.thresholds_table(curves, tau, [1.0], floor=2.0).query("k == 3").iloc[0]
    assert t3["thr_at_floor"] and t3["threshold"] == pytest.approx(3.0)           # 3-of-4 is below 3 at 1 per hour
    assert not t2["thr_at_floor"] and 2.0 < t2["threshold"] < 3.0
    cut = ms.thresholds_table(curves, tau, [1.0], floor=2.0, span_cut=True).query("k == 3").iloc[0]
    assert cut["threshold"] < t2["threshold"]                                     # the span cut lowers the rate


def test_efficiency_passes_the_span_cut_on():
    # members 2 s... the three candidates chain (gaps 0.06 < 0.07) but span 0.12 s: only the span cut removes the event
    run = dict(night="n", observation="o", correction="whitened", sf_mode="measured", radius_m=50.0, trial=0)
    trials = pd.DataFrame([{**run, "channel": ch, "t0_s": 10.0} for ch in ("L1", "L2", "L3")])
    cands = pd.DataFrame([{**run, "channel": ch, "snr": 5.0, "time_s": 10.0 + dt, "chi2_reduced": 1.0}
                          for ch, dt in (("L1", -0.01), ("L2", 0.05), ("L3", 0.11))])
    assert ms.efficiency_vs_threshold(trials, cands, [4.0], 3, 0.07)["hits"].iloc[0] == 1
    assert ms.efficiency_vs_threshold(trials, cands, [4.0], 3, 0.07, max_pairwise_dt_s=0.07)["hits"].iloc[0] == 0
    thr = pd.DataFrame([{"far_per_hr": 1.0, "config": "3of3", "threshold": 4.0}])
    assert ms.measured_efficiency(trials, cands, thr, 0.07)["hits"].iloc[0] == 1
    assert ms.measured_efficiency(trials, cands, thr, 0.07, max_pairwise_dt_s=0.07)["hits"].iloc[0] == 0


def _padded_template(dt):
    """A 0.8 s-event template padded by 1.5 s each side (the span of ``reshaped_templates``): 3.8 s in all."""
    tt = np.arange(-1.9, 1.9, dt)
    ti = 1.0 - 0.2 * np.exp(-0.5 * (tt / 0.05) ** 2) * (np.abs(tt) < 0.4)
    return tt, ti


def test_search_separates_candidates_by_the_event_span_not_the_padded_template():
    dt = 0.00524288
    rng = np.random.default_rng(3)
    n = 120_000
    lc = LightCurve(np.arange(n) * dt, 1.0 + 0.01 * rng.standard_normal(n))
    tt, ti = _padded_template(dt)
    rows, _, _ = search_lightcurve(lc, {50.0: (tt, ti)}, 2.0, 0.8)
    t = np.array([r["time_s"] for r in rows])
    gaps = np.diff(np.sort(t))
    assert len(rows) > 50
    assert gaps.min() >= 0.8 - dt
    assert gaps.min() < 1.0                                   # not the 3.8 s of the padded template
    # floor 2 vs floor 3: the candidates >= 3 are the same (a lower peak never takes the slot of a higher one)
    hi, _, _ = search_lightcurve(lc, {50.0: (tt, ti)}, 3.0, 0.8)
    low3 = [(r["time_s"], r["snr"]) for r in rows if r["snr"] >= 3.0]
    assert [(r["time_s"], r["snr"]) for r in hi] == low3


def test_matched_filter_trace_is_the_trace_the_search_uses():
    dt = 0.00524288
    rng = np.random.default_rng(4)
    n = 40_000
    lc = LightCurve(np.arange(n) * dt, 1.0 + 0.01 * rng.standard_normal(n))
    tt, ti = _padded_template(dt)
    mf = matched_filter_trace(lc, (tt, ti), 0.8)
    rows, _, _ = search_lightcurve(lc, {50.0: (tt, ti)}, 3.0, 0.8)
    top = max(rows, key=lambda r: r["snr"])
    i = int(np.argmin(np.abs(mf.time - top["time_s"])))
    assert mf.snr[i] == pytest.approx(top["snr"]) and mf.snr.max() == pytest.approx(top["snr"])


def test_detection_probability_dead_time_against_monte_carlo():
    rng = np.random.default_rng(5)
    curve = ms.RateCurve(2.0 + rng.exponential(0.5, 3000), 5.0)                    # a few hundred candidates/h above 3
    dead, thr, sigma = 0.8, 2.5, 1.1
    x = np.array([2.0, 3.0, 4.0, 6.0])
    p = ms.detection_probability({"a": x}, thr, 1, sigma, dead, {"a": curve})
    assert np.all(p < ms.detection_probability({"a": x}, thr, 1, sigma))
    assert ms.detection_probability({"a": x}, thr, 1, sigma, 0.0, {"a": curve}) == pytest.approx(
        ms.detection_probability({"a": x}, thr, 1, sigma))
    n = 400_000
    for xi, pi in zip(x, p):
        y = xi + sigma * rng.standard_normal(n)
        lam = 2.0 * dead * np.array([curve.rate(v) for v in y]) / 3600.0
        mc = np.mean((y >= thr) & (rng.poisson(lam) == 0))
        assert pi == pytest.approx(mc, abs=0.004)
    # two telescopes, one with its own curve: the 2-of-2 probability is the product
    both = ms.detection_probability({"a": x, "b": x}, thr, 2, sigma, dead, {"a": curve, "b": curve})
    np.testing.assert_allclose(both, p ** 2, rtol=1e-9)


def test_rate_curve_rate_array_matches_rate():
    rng = np.random.default_rng(6)
    curve = ms.RateCurve(2.0 + rng.exponential(0.5, 500), 5.0)
    s = np.linspace(1.5, 9.0, 61)
    np.testing.assert_allclose(curve.rate_array(s), [curve.rate(float(v)) for v in s], rtol=1e-12)
    assert np.all(ms.RateCurve(np.array([]), 1.0).rate_array(s) == 0.0)
