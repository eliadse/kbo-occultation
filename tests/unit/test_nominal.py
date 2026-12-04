import numpy as np
import pandas as pd
import pytest

from kbo_occultation.analysis import min_size as ms
from kbo_occultation.analysis import nominal as nm
from kbo_occultation.analysis import synthetic as sy
from kbo_occultation.observations.photometry import LightCurve
from kbo_occultation.simulation.instruments import Instrument

DT = 10 * ms.FRAME_S
FS = 1.0 / DT


@pytest.fixture(scope="module")
def geometry():
    return nm.lst_geometry()


@pytest.fixture(scope="module")
def infinity(geometry):
    return nm.lst_pixel_model(38.0, None, geometry=geometry)


@pytest.fixture(scope="module")
def defocused(geometry):
    return nm.lst_pixel_model(38.0, 12000.0, geometry=geometry)


def _profile(channel="B", telescope="LST-1", mag=7.0, add=None, floor=True, excess=0.0):
    f = np.linspace(0.0, FS / 2.0, 2049)
    return ms.NoiseProfile("n", "o", channel, telescope, mag, 10000.0, DT, f, np.full_like(f, excess), 0.8, 0.9,
                           "measured", 1.2, 0.87, 1.0, 0.23, 0.0, 60.0, S_additive=add, variance_floor=floor)


# ───────────────────────────── pixel model ──────────────────────────────────

def test_centred_containment_matches_the_instrument(infinity):
    assert infinity.containment(0.0) == pytest.approx(Instrument("LST", site="LaPalma").psf_containment(38.0, "d80"), abs=2e-3)


def test_containment_falls_with_the_offset_and_is_flat_at_the_centre(infinity):
    c = [infinity.containment(r) for r in (0.0, 10.0, 20.0, 30.0, 40.0)]
    assert all(a > b for a, b in zip(c, c[1:]))
    assert abs(infinity.dlnc_dr(0.0)) < 1e-3
    assert infinity.dlnc_dr(24.0) < -0.02                       # steep at the pixel edge


def test_defocus_disc_radius_is_geometric(geometry):
    assert nm.defocus_blur_radius_mm(None, geometry) == 0.0 and nm.defocus_blur_radius_mm(np.inf, geometry) == 0.0
    f_m = geometry.focal_mm * 1e-3
    expected = 0.5 * geometry.dish_diameter_m * (f_m ** 2 / (12000.0 - f_m)) / f_m * 1e3
    assert nm.defocus_blur_radius_mm(12000.0, geometry) == pytest.approx(expected)
    assert 25.0 < expected < 29.0


def test_defocus_lowers_the_centred_light_and_infinity_gains_only_near_the_centre(infinity, defocused):
    assert defocused.containment(0.0) < infinity.containment(0.0)
    assert infinity.containment(0.0) / defocused.containment(0.0) > 1.3
    assert infinity.containment(50.0) < defocused.containment(50.0)              # far out the wide image wins


def test_offset_solvers_invert_the_model(infinity, defocused):
    c = defocused.containment(23.0)
    assert nm.offset_for_containment(defocused, c) == pytest.approx(23.0, abs=0.3)
    assert np.isnan(nm.offset_for_containment(defocused, 0.99))
    roots = nm.offsets_for_ratio(infinity, defocused, 1.29, r_max_mm=60.0, n=61)
    assert roots and infinity.containment(roots[0]) / defocused.containment(roots[0]) == pytest.approx(1.29, abs=0.01)
    assert nm.offsets_for_ratio(infinity, defocused, 5.0, r_max_mm=60.0, n=31) == []


def test_halo_keeps_light_far_from_the_centre(geometry):
    plain = nm.lst_pixel_model(38.0, None, geometry=geometry)
    halo = nm.lst_pixel_model(38.0, None, halo_fraction=0.1, halo_sigma_mm=40.0, geometry=geometry)
    assert halo.containment(50.0) > 2 * plain.containment(50.0)
    assert halo.containment(70.0) > 50 * plain.containment(70.0)
    assert halo.containment(0.0) < plain.containment(0.0)
    # by hand at 50 mm: 0.9 x the plain core + 0.1 x (halo density x pixel area)
    area = 0.5 * np.sqrt(3.0) * plain.flat_mm ** 2
    by_hand = 0.9 * plain.containment(50.0) + 0.1 * np.exp(-50.0 ** 2 / (2 * 40.0 ** 2)) / (2 * np.pi * 40.0 ** 2) * area
    assert halo.containment(50.0) == pytest.approx(by_hand, rel=0.1)


# ───────────────────────────── photon transfer ──────────────────────────────

def test_frame_windows_levels_and_variance():
    rng = np.random.default_rng(0)
    n = 40 * 1907
    time = np.arange(n) * ms.FRAME_S
    lc = LightCurve(time, 100.0 + rng.normal(0.0, 2.0, n))
    level, var = nm.frame_windows(lc, 1.0)
    assert len(level) == len(var) == 39 or len(level) == 40
    assert np.mean(level) == pytest.approx(100.0, rel=1e-3) and np.mean(var) == pytest.approx(4.0, rel=0.1)


def test_frame_windows_do_not_straddle_gaps():
    rng = np.random.default_rng(1)
    time = np.concatenate([np.arange(3000), 10000 + np.arange(3000)]) * ms.FRAME_S
    sig = np.concatenate([np.full(3000, 10.0), np.full(3000, 50.0)]) + rng.normal(0, 0.5, 6000)
    level, _ = nm.frame_windows(LightCurve(time, sig), 1.0)
    assert set(np.round(level, -1)) == {10.0, 50.0}


def test_photon_transfer_recovers_the_coefficients():
    rng = np.random.default_rng(2)
    level = rng.uniform(5.0, 80.0, 600)
    a, b, c = 2e-3, 5e-3, 1.5e-5
    var = (a * level + b + c * level ** 2) * (1.0 + rng.normal(0.0, 0.03, level.size))
    fit = nm.photon_transfer_fit(level, var, n_boot=50)
    assert fit.a == pytest.approx(a, rel=0.25) and fit.c == pytest.approx(c, rel=0.25)
    assert fit.floor == pytest.approx(np.sqrt(c), rel=0.15)
    assert fit.n_windows == 600
    np.testing.assert_allclose(fit.variance([10.0]), a * 10 + b + c * 100, rtol=0.2)


def test_photon_transfer_coefficients_are_not_negative():
    level = np.linspace(10.0, 40.0, 100)
    fit = nm.photon_transfer_fit(level, 1e-3 * level + 1e-6, n_boot=10)
    assert fit.a >= 0 and fit.b >= 0 and fit.c >= 0
    with pytest.raises(ValueError):
        nm.photon_transfer_fit(level[:4], level[:4])


# ───────────────────────────── DC ───────────────────────────────────────────

def test_dc_levels_and_gaps(monkeypatch):
    t = 1000.0 + np.arange(600) * 2.0
    v = np.full(600, 2.0)
    v[100:300] = 12.0                                                     # on the star
    v[400:410] = 2.4
    monkeypatch.setattr("kbo_occultation.observations.dc_combine.load_dc_series", lambda *a, **k: (t, v))
    assert nm.dc_levels("x", "lst1", [(t[150], t[250])]) == 12.0
    assert np.isnan(nm.dc_levels("x", "lst1", [(0.0, 10.0)]))
    gaps = nm.dc_gap_windows("x", "lst1", t[0], t[-1], threshold=5.0, min_samples=20)
    assert [(round((a - 1000) / 2), round((b - 1000) / 2)) for a, b in gaps] == [(0, 99), (300, 599)]


# ───────────────────────────── common noise ─────────────────────────────────

def test_three_cornered_hat_recovers_the_shared_noise():
    rng = np.random.default_rng(3)
    n = 2 ** 17
    freq = np.fft.rfftfreq(n, DT)
    shape = 1.0 / np.maximum(freq, 0.2)
    common = np.fft.irfft(np.fft.rfft(rng.standard_normal(n)) * np.sqrt(shape), n=n)
    common *= 5e-3 / common.std()
    time = np.arange(n) * DT
    lcs = {ch: LightCurve(time, 1.0 + common + rng.normal(0.0, s, n)) for ch, s in (("B", 6e-3), ("A", 4e-3), ("C", 5e-3))}
    out = nm.common_noise_psd(lcs, "B", ("A", "C"), nperseg=1024)
    from scipy.signal import welch
    f, p_true = welch(common, fs=1.0 / DT, nperseg=1024, noverlap=512, window="hann")
    sel = (f >= 0.5) & (f <= 20.0)
    assert np.median(out["S_common"][sel] / p_true[sel]) == pytest.approx(1.0, rel=0.25)
    assert np.all(out["S_common"] <= out["P_target"] + 1e-30)


def test_independent_noise_has_no_common_part():
    rng = np.random.default_rng(4)
    n = 2 ** 16
    time = np.arange(n) * DT
    lcs = {ch: LightCurve(time, 1.0 + rng.normal(0.0, 5e-3, n)) for ch in "BAC"}
    out = nm.common_noise_psd(lcs, "B", ("A", "C"), nperseg=1024)
    assert np.mean(out["S_common"]) < 0.1 * np.mean(out["P_target"])


def test_common_noise_uses_the_frames_all_channels_have():
    rng = np.random.default_rng(5)
    n = 2 ** 15
    time = np.arange(n) * DT
    keep = np.ones(n, dtype=bool)
    keep[5000:5100] = False                                              # one channel lost some frames
    lcs = {"B": LightCurve(time, 1.0 + rng.normal(0, 5e-3, n)), "A": LightCurve(time[keep], 1.0 + rng.normal(0, 5e-3, keep.sum())),
           "C": LightCurve(time, 1.0 + rng.normal(0, 5e-3, n))}
    out = nm.common_noise_psd(lcs, "B", ("A", "C"), nperseg=512)
    assert np.all(np.isfinite(out["S_common"]))


# ───────────────────────────── NoiseProfile additions ───────────────────────

def test_additive_noise_scales_with_the_sky_to_star_ratio():
    cfg = ms.MinSizeConfig(time_resolved=False)
    add = np.full(2049, 1e-6)
    p = _profile(add=add)
    star7, star9 = ms.TargetStar("a", 7.0, 0.03), ms.TargetStar("b", 9.0, 0.03)
    extra = {}
    for star in (star7, star9):
        with_add = ms.noise_psd(p, star, cfg)
        without = ms.noise_psd(_profile(add=None), star, cfg)
        budget = ms.model_budget(p, star.mag_B, star.temperature_K)
        expected = 1e-6 * float(budget["nsb_photons"] / budget["star_photons"]) ** 2
        np.testing.assert_allclose(with_add - without, expected, rtol=1e-9)
        extra[star.mag_B] = (with_add - without)[0]
        np.testing.assert_allclose(ms.noise_psd(p, star, cfg, theory_only=True), ms.noise_psd(_profile(), star, cfg, theory_only=True))
    assert extra[9.0] / extra[7.0] == pytest.approx(10 ** (0.8 * 2.0), rel=0.02)      # (sky / star)^2 grows 10^(0.4 dB) squared


def test_additive_noise_is_not_rescaled_by_excess_scaling():
    add = np.full(2049, 1e-6)
    star = ms.TargetStar("a", 8.0, 0.03)
    totals = {}
    for scaling in ("star", "total"):
        cfg = ms.MinSizeConfig(excess_scaling=scaling, time_resolved=False)
        totals[scaling] = ms.noise_psd(_profile(add=add, excess=0.0), star, cfg) - ms.noise_psd(_profile(), star, cfg)
    np.testing.assert_allclose(totals["star"], totals["total"])


def test_variance_floor_flag_lowers_the_white_level():
    star = ms.TargetStar("a", 7.0, 0.03)
    with_floor = ms.model_budget(_profile(floor=True), star.mag_B, None)["sigma_total"]
    without = ms.model_budget(_profile(floor=False), star.mag_B, None)["sigma_total"]
    assert without < with_floor


def test_profile_roundtrip_with_additive_noise_and_old_files(tmp_path):
    add = np.linspace(1e-7, 2e-6, 2049)
    p = _profile(add=add, floor=False)
    path = str(tmp_path / "p.npz")
    ms.save_profiles([p, _profile(channel="A", telescope="MAGIC-2")], path)
    a, b = ms.load_profiles(path)
    np.testing.assert_allclose(a.S_additive, add)
    assert a.variance_floor is False and b.S_additive is None and b.variance_floor is True
    # a file written before these fields existed
    import json
    meta = [{k: getattr(p, k) for k in ms.NoiseProfile._META if k != "variance_floor"}]
    old = str(tmp_path / "old.npz")
    np.savez_compressed(old, meta=json.dumps(meta), freq_0=p.freq, exc_0=p.S_excess)
    q, = ms.load_profiles(old)
    assert q.S_additive is None and q.variance_floor is True


def test_synthetic_profile_copies_the_additive_noise_of_its_reference():
    cfg = ms.MinSizeConfig(time_resolved=False)
    ref = _profile(add=np.full(2049, 1e-6), floor=False)
    coloured = sy.synthetic_profile("s", "o", "B", 8.0, cfg, noise="coloured", reference=ref)
    white = sy.synthetic_profile("s", "o", "B", 8.0, cfg, noise="white", reference=ref)
    np.testing.assert_allclose(coloured.S_additive, ref.S_additive)
    assert coloured.variance_floor is False and white.S_additive is None and white.variance_floor is False


def test_synthetic_run_draws_the_additive_noise():
    cfg = ms.MinSizeConfig(time_resolved=False)
    ref = _profile(add=np.full(2049, 4e-5))
    runs = sy.synthetic_runs([8.0], cfg, noise="coloured", references=[{"B": ref}], n_runs=1, run_s=120.0, seed=0,
                             channels=("B",))
    night, obs, group = runs[0]
    p = group[0]
    from kbo_occultation.analysis.mimic import bin_lightcurve
    from kbo_occultation.analysis.spectra import lightcurve_psd
    star = ms.observed_target(obs, 0.03)
    f, s = lightcurve_psd(bin_lightcurve(obs.lightcurve("B"), cfg.bin_samples), 1024)
    target = np.interp(f, p.freq, ms.noise_psd(p, star, cfg))
    sel = (f >= 1.0) & (f <= 40.0)
    assert np.median(s[sel] / target[sel]) == pytest.approx(1.0, rel=0.25)
    assert np.mean(target[sel]) > 3 * np.mean(np.interp(f, p.freq, ms.noise_psd(p, star, cfg, theory_only=True))[sel])


# ───────────────────────────── nominal profile ──────────────────────────────

def _decomposition(profile, r_run=23.0):
    n = len(profile.freq)
    return nm.RunDecomposition("n", "o", profile.freq, np.full(n, 1e-5), np.full(n, 1e-8), np.full(n, 2e-6),
                               np.full(n, 3e-7), np.full(n, 7e-6), 0.8, 0.4, r_run)


def test_nominal_profile_moves_every_part(infinity):
    cfg = nm.NominalLSTConfig()
    p = _profile()
    d = _decomposition(p)
    dark = {"freq": np.linspace(0.0, FS / 2.0 * 1.0001, 700), "S": np.full(700, 1e-6)}
    nom = nm.nominal_lst_profile(p, d, nsb_factor=2.0, dark=dark, cfg=cfg)
    kappa = nm.pointing_sensitivity_ratio(23.0, cfg)
    assert 0.0 < kappa < 0.1
    assert nom.psf_containment == pytest.approx(infinity.containment(cfg.nominal_offset_mm), abs=1e-3)
    np.testing.assert_allclose(nom.S_excess, 3e-7 + kappa * 7e-6)
    np.testing.assert_allclose(nom.S_additive, 4.0 * 1e-6)
    assert nom.S_excess_blocks is None and nom.white_sigma is None and nom.channel == "B"
    assert nom.star_fraction == nom.star_fraction_model > 0.9
    assert p.psf_containment == 0.87 and p.S_additive is None                  # the measured profile is untouched


def test_specific_mode_brackets_the_nominal_excess():
    p = _profile()
    d = _decomposition(p)
    dark = {"freq": p.freq, "S": np.full(len(p.freq), 1e-6)}
    out = {mode: nm.nominal_lst_profile(p, d, 1.0, dark, nm.NominalLSTConfig(specific_mode=mode)).S_excess[0]
           for mode in ("zero", "pointing", "keep")}
    assert out["zero"] == pytest.approx(3e-7) and out["keep"] == pytest.approx(3e-7 + 7e-6)
    assert out["zero"] < out["pointing"] < out["keep"]
    with pytest.raises(ValueError):
        nm.nominal_lst_profile(p, d, 1.0, dark, nm.NominalLSTConfig(specific_mode="bogus"))


def test_nominal_noise_is_below_the_measured_noise_of_a_degraded_run():
    cfg = nm.NominalLSTConfig()
    mcfg = ms.MinSizeConfig(excess_scaling="star", time_resolved=False)
    p = _profile(mag=8.0, excess=5e-6)
    d = _decomposition(p)
    d.specific[:] = 5e-6
    dark = {"freq": p.freq, "S": np.full(len(p.freq), 1e-6)}
    nom = nm.nominal_lst_profile(p, d, 1.0, dark, cfg)
    star = ms.TargetStar("a", 8.0, 0.03)
    assert np.all(ms.noise_psd(nom, star, mcfg) < ms.noise_psd(p, star, mcfg))


def test_dark_additive_psd_subtracts_the_white_level_and_combines_patches():
    rng = np.random.default_rng(6)
    n = 2 ** 16
    time = np.arange(n) * DT
    p = _profile(mag=8.0)
    white = nm.nsb_white_level(p)
    assert 1e-9 < white < 1e-6
    loud = LightCurve(time, 1.0 + rng.normal(0.0, 0.03, n))
    quiet = LightCurve(time, 1.0 + rng.normal(0.0, 0.01, n))
    mean = nm.dark_additive_psd([loud, quiet], p, 1024, "mean")
    low = nm.dark_additive_psd([loud, quiet], p, 1024, "min")
    assert np.mean(low["S"]) < np.mean(mean["S"]) and np.all(mean["S"] >= 0)
    assert np.mean(mean["S"]) == pytest.approx(2.0 * (0.03 ** 2 + 0.01 ** 2) / 2.0 / FS - white, rel=0.15)
    assert mean["patches"].shape[0] == 2
    with pytest.raises(ValueError):
        nm.dark_additive_psd([loud], p, 1024, "bogus")


def test_decomposition_parts_add_up_to_the_measured_noise():
    rng = np.random.default_rng(7)
    n = 2 ** 16
    time = np.arange(n) * DT
    common = np.convolve(rng.normal(0, 1, n), np.ones(40) / 40, mode="same")
    common *= 3e-3 / common.std()
    lcs = {ch: LightCurve(time, 1.0 + common + rng.normal(0.0, s, n)) for ch, s in (("B", 1e-2), ("A", 5e-3), ("C", 5e-3))}
    p = _profile(mag=7.5, excess=2e-6)
    dark = {"freq": p.freq, "S": np.full(len(p.freq), 2e-7)}
    d = nm.decompose_lst_run(p, lcs, {"A": 0.8, "B": 0.5, "C": 0.8}, dark, 0.4, 23.0, nm.NominalLSTConfig(nperseg=512))
    assert d.freq is p.freq and d.star_fraction == 0.8                      # the profile's own, whatever the mapping says
    parts = d.white + d.additive + d.common + d.specific
    open_ = d.specific > 0
    np.testing.assert_allclose(parts[open_], d.total[open_], rtol=1e-9)
    assert np.all(parts >= d.total - 1e-15) and np.all(d.specific >= 0)
    np.testing.assert_allclose(d.additive, 2e-7 * (0.2 / 0.8) ** 2)


def test_solve_containments_uses_the_focus_gain_and_the_dc_ratio(infinity, defocused):
    cfg = nm.NominalLSTConfig()
    gain = infinity.containment(23.0) / defocused.containment(23.0)
    table = pd.DataFrame({"night": ["2026-03-08"] * 3, "observation": ["HD-40626", "HD-45563", "HD-46016"],
                          "channel": ["B"] * 3, "ratio": [0.2, 0.2, 0.3]})
    sol = nm.solve_containments(table, gain, cfg)
    assert sol.r_reference_mm == pytest.approx(23.0, abs=0.5)
    assert sol.nsb_factor == pytest.approx(defocused.containment(23.0) / 0.2, rel=0.03)
    assert sol.table["c_run"].tolist() == pytest.approx([0.2 * sol.nsb_factor, 0.2 * sol.nsb_factor, 0.3 * sol.nsb_factor])
    assert sol.table["r_run_mm"].iloc[2] < sol.table["r_run_mm"].iloc[0]            # more light, closer to the centre
    fixed = nm.solve_containments(table, gain, nm.NominalLSTConfig(nsb_factor=1.0))
    assert fixed.nsb_factor == 1.0 and fixed.table["c_run"].iloc[0] == pytest.approx(0.2)
    unreachable = nm.solve_containments(table, 5.0, cfg)
    assert np.isnan(unreachable.r_reference_mm) and unreachable.nsb_factor == 1.0


def test_additive_scale_switches_the_dark_patch_noise_off():
    p = _profile()
    d = _decomposition(p)
    dark = {"freq": p.freq, "S": np.full(len(p.freq), 1e-6)}
    half = nm.nominal_lst_profile(p, d, 2.0, dark, nm.NominalLSTConfig(additive_scale=0.5))
    none = nm.nominal_lst_profile(p, d, 2.0, dark, nm.NominalLSTConfig(additive_scale=0.0))
    np.testing.assert_allclose(half.S_additive, 0.5 * 4.0 * 1e-6)
    np.testing.assert_allclose(none.S_additive, 0.0)
    star = ms.TargetStar("a", 9.0, 0.03)
    cfg = ms.MinSizeConfig(time_resolved=False)
    assert np.all(ms.noise_psd(none, star, cfg) < ms.noise_psd(half, star, cfg))
