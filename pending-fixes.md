# Pending fixes

Open items in the package and the SNR analysis, as of 2026-12-10. Each item lists where the problem
lives and what a fix would do. The completed items of `photon-zeropoint-future-fixes.md` (now deleted) are
recorded in the git history (commits `8161b09`, `7d90d42`).

## Package

1. ~~LST funnel transmission tuned for a circular pixel.~~ Closed: MAGIC and LST now take window × funnel =
   0.90 (plexiglass + cones of `MAGIC-LST.yml`); the LST NSB is 0.2630 ph/ns/pixel with the hexagonal pixel.

2. **Electronic pedestal is unmeasured** (`pedestal_pe_per_ns_per_telescope`, 0 for every telescope).
   - It enters only the variance-estimator floor, through ((S + B + P) / S)².
   - The measured NSB is 7–12× the model, and the dark-run NSB in fast units is 0.70–0.89× the dark-run
     mean (DC-to-fast conversion). Both point to a pedestal the DC doesn't see, or to missing star light.
   - Fix: a closed-camera run separates the two. Put the result in the dictionary.

3. **Variance-estimator floor on LST-1** (`variance_estimator_k_per_telescope`).
   - The radiometer equation gives k = 250 MHz / 110 MHz = 2.27 for MAGIC and LST, and it is applied to both.
   - The SNR study saw no floor on LST-1, and LST-1 detr / theo_obs is still ~0.11 at 10 ms (MAGIC ~0.2).
   - Fix: find which is wrong (the floor on LST-1, or something else that makes LST-1 low), then set k for LST.

4. **Other input bands and systems** (`star_photon_rate`).
   - Only Johnson B (Vega system) is supported. A `band` / `system` option (V, or AB bands such as SDSS g or
     Gaia BP) would need the band curve, its system (Vega or AB 3631 Jy) and its Vega magnitude.
   - Not needed while every star has a SIMBAD B magnitude.

5. **Assumed scintillation wind speed** (`scintillation_variance`, `wind_speed_ms=20.0`).
   - It sets the short/long-exposure crossover t ~ D / v and so the short-exposure limit (~7·10⁻⁴ for MAGIC).
   - Fix: replace by a measured value (site turbulence profile or the light curves' scintillation spectrum).

6. **Earth's rotation is not in the shadow velocity** (`kinematics.shadow_velocity_from_target`,
   `shadow_velocity_opposition`).
   - Both use the Earth's centre (barycentric velocity, or the mean orbital speed). The `location` argument only
     expresses the drift direction in ENU. The ORM moves at 408 m/s.
   - HD 175754 at opposition, 39 AU (added 2026-11-25): at transit v = 24.60 → 25.01 km/s with the site velocity
     (+1.7 %), direction 0.1–0.3°. Inter-telescope delays change ~0.1 ms against a 35.9 ms window (item 19), and the event
     rate goes up 1.7 %, so it is negligible at opposition.
   - It would matter away from opposition, near the stationary points, where v drops to a few km/s.
   - Fix: an `include_rotation` flag that subtracts perp(v_site), with `v_site` from `location.get_gcrs_posvel(t)`.
     `examples/simulation/shadow_track_on_array.py` would then pick it up.

7. **Shot term of the variance proxy uses F², not ⟨A⁴⟩/⟨A²⟩²** (`Instrument.noise_budget`, `excess_noise_factor`).
   - The fast signal is the variance of 2¹⁸ samples, so a photoelectron of amplitude A adds A², and for
     little-overlapping pulses the relative variance of the proxy is ⟨A⁴⟩/⟨A²⟩² / N_pe (about 1.9 for a Gaussian
     amplitude spread with F = 1.15), not F² / N_pe (1.32). At the rates of bright stars the pulses overlap and the
     waveform is Gaussian, so the formula is only an approximation of the shot term.
   - Effect: the shot term is 2–14 % of the model's white variance for LST-1 (5–35 % for MAGIC) up to B = 8.6, so
     at most +6 % (LST-1) / +15 % (MAGIC) in white variance. Small, but check it with the single-photoelectron spectrum.
   - Not touched when the nominal LST-1 profiles were built (2026-12-01); the photon-transfer fit of
     `analysis/nominal.py` cannot give photoelectron counts on LST-1 (see the next item).

8. **LST-1 frame noise is level dependent, 20× above photon statistics** (found 2026-12-01 with
   `nominal.photon_transfer_fit`).
   - Pooled over the star runs and dark patches of a night, var(frame) = a L + b + c L² gives a ≈ 1.7·10⁻³ on both nights
     (c ≈ 0 in August, floor 0.3 % in March; L only spans ×1.5–3 so a, b, c are degenerate). With the model's
     photoelectrons per frame (≳ 10⁶) the Poisson term is ~20× smaller. MAGIC shows a ≈ 0 and a floor of 0.47–0.57 %.
   - So `a` on LST-1 is not shot noise and the photon transfer curve cannot calibrate photoelectrons there. Related to item 3.
   - Fix: a run with a wide range of light on one pixel (stars of very different B, or a lamp / filter series).

9. **Infinity-focus test of 2026-03-08 was on HD-40626, gain ×1.27–1.29, not ×2 on HD-45563** (user, 2026-12-01).
   - Wrong in `notebooks/snr_study.ipynb` (`FOCUS_STAR_GAIN = 2.0`), the `--focus 1 2` scenario of
     `examples/studies/min_detectable_size.py` and `catalogue_min_size.py`, `min-size-plan.md:90-93` and README
     "Minimum detectable size" (LST-1 at infinity focus, star light × 2).
   - The DC on the star went from 13.7 (12 km, HD-40626 run) to 16.9 (22:20:40-22:23:00 UTC) with an off-star level of 2.35,
     i.e. (16.9 − 2.35) / (13.7 − 2.35) = 1.28. The gain depends on the star's offset in the pixel: ≤ 1.45 for a centred star.

10. **Sky-linked noise is missing from the extrapolated measured profiles** (`min_size.noise_psd`, `excess_scaling`).
    - The dark patches of 2026-08-19 have a PSD 35–70× (LST-1) and 7–17× (MAGIC) the model's white level at 30–95 Hz, and
      scaled by the sky's share of the light, (1 − f★)², they reproduce most of the noise of the faint LST-1 star runs.
    - The measured profiles are moved to another magnitude with the *model's* star fraction (0.96 for LST-1 at B = 6, where the measured one is 0.83), so
      the faint-star noise is extrapolated from a bright star's excess and comes out far too low for LST-1: at B = 9 the nominal
      LST-1 profile (with the additive term) has 1.2 % in-band rms against 0.43 % for the old reference.
    - `NoiseProfile.S_additive` (new) carries the term and `analysis/nominal.py` measures it for LST-1. The same could be done for MAGIC-1/2 (dark patches exist).
    - The part below 0.5 Hz is drift of the fast chain, not light (notebook `synthetic_upper_limits_4LSTs`, figure 13): on 2026-08-19 the LST-1 DC takes one value for the whole run
      (HD170263: 2.60 for 355 s; DarkPatch54: 1.90 for 310 s) while the fast signal wanders by 36–39 % peak to peak in 0.2 s bins; on HD-40626 (March) the DC sees 0.94 % where the fast channel has 2.6 %.
      Combining with the DC at 0.5 Hz removes it, but that is below the DC Nyquist only for the 08-19 DC (0.5 Hz; March 0.25 Hz) and the package guard refuses it (limit 0.4 / 0.2 Hz).
      It is only 13–16 % of the in-band variance of the nominal profile (73–77 % is at 1–25 Hz, out of the DC's reach), so the faint-star excess is not explained by it.

## Notebooks and scripts

11. **`notebooks/snr_review/build_notebook.py` keeps its own copy of the old noise budget.**
   - Scintillation in cm with 1/(2t) (line ~415), the per-bin `sigma_elec` term, the floor on MAGIC only,
     circular pixel, no PSF containment, NSB from the dark-run mean.
   - It is self-contained, so it still runs, but its numbers disagree with `Instrument.noise_budget`.
   - Fix: update it, or make it call `Instrument.noise_budget` and `nsb_table`.

## Analysis

12. **Mean-based vs detrended SNR gap.** Find out why `mean_*` and `detr` differ so much on real data.
13. **High-pass default** (`config.HIGHPASS_CUTOFF_HZ = 3.0`). Measured on the full runs (1.70 telescope-hours) by
   `notebooks/noise_removal_full_run.ipynb` (2026-12-15), which supersedes the 0.73 telescope-hour ranking. Efficiency at
   1 false alarm per hour for 100 m: 3 Hz 0.65, 2 Hz 0.52, 1 Hz 0.00, so 3 Hz is the right Butterworth; the whitened search
   reaches 0.75. **Done 2026-12-15 (user):** the searches default to whitening: `search_observation(correction="whitened")`,
   `mimic.CORRECTIONS = ("veto_fast+whitened",)` (also the `kbo-night mimic --corrections` default; the DC corrections are
   no longer run by default). `HIGHPASS_CUTOFF_HZ` stays for the "highpass" option. `search_observation`'s bank is now
   50, 100, 300, 500, 1000 m. Not re-run yet: `kbo-night mimic` (its FAR tables in outputs/mimic are from the DC
   corrections and the blocks σ).
17. **Search σ / baseline defaults** (added 2026-12-14). **σ switched 2026-12-15 (user):** `sigma_method="sliding"` is now the
   default of `empirical_filter_sigma`, `sliding_matched_filter_snr`, `search_lightcurve` and `MimicConfig`. **The baseline is
   left for later** (`baseline_method="median"` still the default). Consequence still open: `SNR_CALIBRATION` (min_size) was
   fitted with the blocks σ, so it is stale until the min-size calibration is re-run (`refresh_good_time.py` chain, long).
   The min-size predictor keeps the good-time windows on purpose (best-case noise for the upper limits). Notes from before:
   - The full-run noise-removal study (`noise-removal-full-run-plan.md`) uses `sigma_method="sliding"` (16 s = 20 template
     durations) and `baseline_method="clipped_triangle"` as notebook parameters; the defaults are unchanged, so `kbo-night mimic`,
     `min_size` and the old comparison still use the blocks σ and the median baseline.
   - The case for sliding comes from `notebooks/sigma_estimator_study.ipynb` and `notebooks/baseline_study.ipynb` (2026-11-20).
     Before switching the defaults, check that those tests still hold with what was learned since. For example: they ran on the
     good-time windows only, with the model star fraction, without the χ² cut, before LST-1 was dropped as wrong and before the
     full-run excursion results.
   - If they hold: switch the defaults, re-run mimic and the min-size calibration (`refresh_good_time.py` chain), and update
     `SNR_CALIBRATION`.
18. **Search vetoes found by the full-run study** (`notebooks/noise_removal_full_run.ipynb`, 2026-12-15).
   - **Duration test added 2026-12-15** (user: slow dips must not raise the threshold). `matched_filter.duration_ratios`:
     the candidate's template stretched ×4, ratio of SNRs; cut at `MAX_DURATION_RATIO = 1.5` inside `search_observation` and
     in the `noise_removal` summaries (`apply_shape_cuts`), stored by `search_lightcurve(duration_stretch=)` /
     `MimicConfig.duration_stretch`. Set on 4 runs (whitened, 100 injections per radius): no injected 100–1000 m event
     lost, 3.6 % at 50 m (below SNR 4.2); it removes the slow dips of HD-8837 (7.04, ratio 2.16) and HD-4335 (6.78, 1.65),
     so whitened's 1 / h threshold at 100 m should fall from 7.04 to ~6.6 (the HD199102 step, ratio 0.80, stays). To
     confirm: re-run the full-run notebook without its cache (the cached tables have no `duration_ratio`, so the summaries
     skip the cut with a warning; ~70 min plus the extra filter per template).
   - The χ² cut (decision left for later) is needed (whitened, 100 m, efficiency at 1 / h: 0.38 without it, 0.75 at χ² ≤ 2) but a fixed one drops
     bright events: whitened keeps 91 % of 1000 m events (99 % without the cut), the block whitener 10 %. A cut that grows
     with SNR (or a χ² calibrated per template) would keep both.
   - Interpolating over excursions (`fill_intervals`, linear, no noise) makes false alarms at the interval edges (all 17 of
     `clean_dc+whitened` within 0.1 s of an edge). Not used by the pipeline; fix (add noise, taper) only if cleaning is wanted.
   - Look out for flashes in the real search: a 15 ms brightening seen by MAGIC-1, MAGIC-2 and LST-1 (HD170263, 2026-08-19,
     102.85 s) gives dip-like candidates by ringing (excluded by hand in the study, `EXCLUDE_REAL`). A positive-flash veto,
     or a check of the light curve around every candidate, would catch this class.

19. **Coincidence timing allowance is a constant in seconds** (`config.COINCIDENCE_JITTER_S = 0.030`, set 2026-12-16,
    `coincidence.coincidence_tolerance_s`; study: `examples/studies/coincidence_window_scan.py`).
    - The per-channel timing scatter scales with the event's time scale and 1 / SNR: at 25 km/s, 95 % of the recovered
      injections lie within 6–10 ms of the injection (SNR 4.5–6) for 0.014–0.024 mas stars and 13–19 ms for
      0.037–0.049 mas, and 2–4 ms (bin-limited, 5.24 ms bins) above SNR 10. The projected stellar radius at 39 AU
      (0.4–1.4 km) is comparable to F = 1.2 km, so the width is ~√(F² + r*²) / v, not F / v alone.
    - Every current search uses the opposition speed (25.07 km/s) and Δ = 39 AU, so a constant is equivalent today.
      It would be too tight for slower shadows (real-geometry speeds, ~15 km/s on the March fields, a few km/s near the
      stationary points) and loose for faster ones, and does not follow the band (SII: F ≈ 16 % larger).
    - F / v itself (≈ 48 ms at 500 nm) is too wide: the scan's best allowance at 25 km/s is 14–24 ms (≈ 0.3–0.5 F / v).
    - Possible change: `τ = |b|max / v + max(c · √(F² + r*²) / v, 2 bins)`, c ≈ 0.3 fixed from the scan (13–19 ms at
      25 km/s for small–large stars), per star bank (`star_bank` knows r*); or simply `c · F / v` with c ≈ 0.4.
    - Not testable with the existing injections (all at 25 km/s): first run calibration injections at a second speed
      (e.g. 12 km/s) on a few runs and check that the scatter scales as 1 / v.
    - Related, found in the same study: the span cut `max_pairwise_dt_s = τ` gives no gain for 2-of-3 (accidentals
      unchanged, efficiency lost below ~15 ms because clusters are dropped whole); and `min_size.coincidence_rate` uses
      a (2τ)^(k−1) window, while single-linkage chaining gives 6τ² (k = 3) and 24τ³ (k = 4): the 3-of-n / 4-of-n
      analytic rates are 1.5× / 3× low (2-of-n is exact).

## Legacy search path

14. **`search.search_observation` and `injection_batch` no longer match the search the results come from**
    (found in the 2026-12-04 audit). The calibrated search is `mimic.search_lightcurve` (used by `kbo-night mimic`,
    `noise_removal` and `min_size`); the legacy path is only used by `examples/real_data/search_observation.py`,
    `injection_montecarlo.py`, `array_mc_benchmark.py` and `tests/unit/test_array_pipeline.py`. Differences:
    - templates: a 6000 K, 0.01 mas star in a 300–650 nm trapezoid, no telescope response (`mimic.star_bank` uses
      the observed star's size and temperature through each telescope's response); no 5.24 ms binning of the data;
    - a χ² shape veto at 2.0 with the white-noise (`local_block`) weights, which misfires on red noise (the
      calibrated search keeps every candidate and uses empirical weights);
    - with `correction="highpass"` the reshaped template is 2 × 10 template durations long, so the empirical σ
      window defaults to ~640 s instead of ~32 s and 32 s of lags are lost at the run edges;
    - `run_array_injection_monte_carlo` normalises every trial slice with its own empirical σ (±10 % trial to trial;
      `run_injection_monte_carlo` already reuses the full-run σ), and its `efficiency_curve` is the one documented as
      the input of `upper_limits`;
    - both Monte Carlos re-correct the whole run for every trial and method (`noise_removal` re-corrects only a
      ±60 s window, exact for affine corrections).
    - 2026-12-15: `search_observation` now defaults to whitening (templates reshaped through it), the 50–1000 m bank,
      the sliding σ and the duration test; the other differences above (templates, binning, χ² weights) remain.
    - Fix: rebuild `search_observation` on `mimic.star_bank` + `search_lightcurve`, and the array efficiency on
      `noise_removal.injection_efficiency_array` + `min_size.measured_efficiency`; or deprecate the legacy path.

## Noise model (2026-12-04 audit of `Instrument.noise_budget`)

Two more items of that audit are done (measured star fraction in the floor of `theo_obs`, faulty panels dim the star
only). Items 3 (floor on LST-1), 5 (wind speed) and 7 (shot factor) above belong to the same audit.

15. **Variance-estimator k is set by the pulse shape; measure it per telescope** (`RADIOMETER_K`,
    `variance_estimator_k_per_telescope`).
    - k = Σ_τ ρ(τ)² of the single-pulse autocorrelation at the 2 ns sampling lags (Monte Carlo of the std² proxy,
      2¹⁸ × 2 ns: relative variance = ⟨A⁴⟩/⟨A²⟩²/N_pe + 2k/N, to ±10 %). A Gaussian pulse of FWHM 3 ns gives
      k = 1.6, 4.3 ns gives 2.27 (the value used), 6 ns gives 3.2. Reading 110 MHz as a −3 dB single-pole
      bandwidth would give 1.45. So 250 MHz / 110 MHz is not a derivation.
    - MAGIC measurements disagree: the per-frame fit (0.4 %) gives k ≈ 2.0–2.3, the photon-transfer floor
      (0.47–0.57 %) gives k ≈ 2.9–4.3. LST-1's fast chain (VCSEL link) has no reason to share MAGIC's k (see item 3).
    - The floor is the largest term of the white variance at every B for both telescopes (53–64 % MAGIC,
      72–78 % LST at 5.24 ms), and σ ∝ √k, so this is the largest parameter uncertainty left.
    - Fix: per telescope, fit k from the frame-to-frame scatter (`snr_measurement.frame_noise`) against signal level on
      bright, quiet runs (the floor is the part that does not shrink with the star's brightness), or compute it from a
      recorded single-pulse shape; store the values in `variance_estimator_k_per_telescope`.
      Check them against the photon-transfer floors of item 8.

16. **Scintillation is added as white noise, but its power is red** (`scintillation_variance`,
    `noise_budget`, `min_size.noise_psd`).
    - The short-exposure σ (MAGIC ~1·10⁻³, LST ~7·10⁻⁴ at 5 ms, X = 1.2) is a total variance. The aperture-averaged
      temporal spectrum of a frozen Kolmogorov layer (D = 17 and 23 m, h = 3–12 km, v = 8–35 m/s) has its median at
      0.15–0.85 Hz and holds 36–84 % of its variance in the 0.2–25 Hz signal band (the white assumption puts 26 %
      there), and only 4–15 % above 3 Hz (white: 23 %).
    - Harmless for `detr` comparisons, which need the total variance. Wrong where the white level is used as a
      spectrum: `noise_psd(theory_only=True)`, white synthetic runs, and the white level subtracted from the measured
      PSD to get `S_excess` (the red part of the scintillation is then counted as excess, and the white level is too high
      above a few Hz).
    - It cannot be the measured 1–4 % noise at 0.1–1 Hz (σ ~ 0.1 %).
    - Fix: return the scintillation as a PSD (aperture filter 2J₁(x)/x with x = kD/2, Fresnel filter sin²(k²h/2k_wave),
      wind v of item 5) next to the white part; `noise_psd` adds it per frequency, and `measure_noise_profiles`
      subtracts the white part (shot + floor) plus this red part. Depends on the wind speed and the turbulence height
      (item 5), so settle that first or expose them as parameters.
