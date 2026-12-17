import numpy as np
import pandas as pd
import pytest

from kbo_occultation.analysis import min_size as ms
from kbo_occultation.analysis import synthetic as sy
from kbo_occultation.config import COINCIDENCE_JITTER_S, LST_ARRAY, ORM_ARRAY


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
