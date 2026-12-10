# Minimal-pipeline plan: no gap handling, archive the rest

**Written 2026-12-10 for a later session. Nothing in it has been started.** No code, config or memory was changed while planning.

## Starting the next session

1. Read this file, then `pending-fixes.md` (items 3, 8, 10 and 14 touch what is archived) and the memory index.
2. State of the repository when this was written: branch `main`, last commit `cfbeb58`. **Uncommitted:** `README.md`, `kbo_occultation/analysis/snr.py` (`plot_snr_vs_magnitude` gained `variance_ks` / `curve_kwargs`), `observation_log.yaml` (15 `good_time` windows edited on 2026-12-10), the notebooks `snr_study` and `simple_LST_synthetic_PSDs`, and the untracked `tests/unit/test_snr_plot.py`. Phase 0 asks the user to commit these first.
3. The `good_time` edits mean `outputs/min_size/profiles_*.npz` (2026-12-04) and the calibration (2026-12-09) are stale. Phase 3 regenerates them; do not compare against the old R50 tables without saying so.
4. Facts established while planning (all verified in the code on 2026-12-10):
   - Gaps reach the matched filter only through `dc_despike` in `mimic.run_mimic` (default `corrections`). `noise_removal`, `min_size` and `synthetic` never remove samples.
   - `mimic` imports `search._build_correction`, and `search` imports `injection_batch.build_search_template`, so the final pipeline currently pulls in both legacy modules.
   - `min_size.measure_noise_profiles` imports `snr.load_lightcurves`, `snr.nsb_table`, `snr.logged_psf_containment` and the NSB estimators of `snr_measurement`; this is why they are extracted to `nsb.py` before `snr.py` is archived.
   - `cal`/`mds`/`cat` read `outputs/noise_removal/real_candidates.csv`, which only `noise_removal.run_comparison` writes.
5. The earlier fix-1 idea (PSDs measured at frame cadence) was **deliberately dropped from this plan** by the user; it is described at the end as a possible future change.

## Context

The 2026-12-04 audit added a gap-handling block to the matched filter (`matched_filter.py:370-406`: rebuild a uniform grid with zeros in the gaps, measure σ only on real-sample lags). Gaps only reach it through the `dc_despike` correction (default in `MimicConfig.corrections`). The calibrated search, `noise_removal`, `min_size` and the synthetic curves never remove samples, and the loaders always rebuild a uniform grid.

The user wants the repository back to what the final steps need: noise profiles → synthetic curves → matched filter → injection efficiency → R50/W(R) → rates → upper limits.

Decisions taken by the user:
- **Matched filter assumes a uniform, gap-free series.** No `despike_lightcurve_with_dc` in the search path.
- **Keep, tested and maintained:** the core above, **4-LST nominal noise** (`nominal.py`, `synthetic_upper_limits_4LSTs.ipynb`) and **real-data min-size** (`min_size_calibration`, `min_detectable_size`, `catalogue_min_size`, plus the real-data thresholds they read).
- **Everything else moves to `archive/`** (not imported, not tested, not maintained). Code with no callers at all, and broken scripts, is deleted instead (git history keeps it).
- **Noise profiles stay measured on 5.24 ms bins** and the synthetic generation stays as it is today (frame cadence, with the boxcar compensation in `gaussian_noise`). Measuring PSDs at frame cadence is **not** part of this plan; see "Possible future change" at the end.

## Phase 0: safety (needs the user, no code)

- The user has uncommitted notebook and `snr.py` work. Ask them to commit or stash it first; I do not commit on my own.
- Tag the last commit before the cleanup (`pre-minimal`) and work on a branch `minimal`.
- Baseline for later comparison, from the current code: the `pytest tests/unit` result, and a copy of `outputs/min_size/r50_table.csv` and of the synthetic notebook's R50 headline (to a scratch dir).

## Phase 1: no gaps in the matched filter

- `matched_filter.sliding_matched_filter_snr`: delete the gap-filled grid, `real`, `centred`, `residual_real` and their docstring paragraphs. Replace with a guard: if `np.diff(time)` deviates from `dt` by more than 1.5×, raise `ValueError("light curve has gaps; the matched filter needs a uniform grid")`. `compute_baseline_and_sigma` gets the same one-line check.
- Remove `test_gaps_keep_the_template_aligned_with_the_event` (`test_mf_normalization.py:163-187`); add a test that a gapped input raises.
- `mimic.MimicConfig.corrections`: remove `dc_despike` from the defaults (it is archived in Phase 2). `bin_lightcurve`, `segmented_welch`, `blockwise_welch` lose their gap-splitting branches, since the loaders always give a uniform grid. Update `tests/unit/test_mimic.py:20-30` and `test_min_size.py:451-466` accordingly.

## Phase 2: archive and simplify

Mechanics: `git mv` into `archive/` mirroring the original paths, a short `archive/README.md` (what, why, last commit where it ran, which notebook/script needs it), `archive/` excluded from `pyproject` packaging; `testpaths` is already `tests/unit`. Tests of archived modules move with them.

**Archive (working, no longer maintained):**
- Legacy search: `analysis/search.py`, `analysis/injection_batch.py`, `examples/real_data/*`. (`mimic._correct` stops importing `search._build_correction`.)
- DC corrections and studies: `mimic.run_mimic`, `AuxData`, `far_table`, `tail_table`, `flag_enrichment_table`, `kbo-night mimic`; `analysis/surrogates.py`; the `dc_combine` functions `smooth_dc_series`, `detrend_lightcurve_with_dc`, `flag_dc_excursions`, `mask_near_times`, `despike_lightcurve_with_dc`. Keep `load_dc_series`, `interpolate_dc_to_fast`, `combine_fast_and_dc` and `combine_lightcurve_with_dc`, because `nsb_table` and `nominal.py` need them. In `noise_removal`, drop the 18-method scan: keep `raw`, `whitened` and `butter_<fc>`; drop the DC methods, `swap_then_detrend` and the scan constants. `examples/studies/2025_12_16/` goes too. `noise_removal_comparison.py` is replaced by a thin script that only writes `real_candidates.csv` (the real-data min-size scripts read it).
- SNR study: `analysis/snr.py` (after the extraction below), the estimator half of `snr_measurement.py`, `kbo-night snr`, `make_plot_report.py`, notebooks `snr_study`, `snr_theo_study`, `baseline_study`, `sigma_estimator_study`, `psd_flattening_comparison`, `simple_LST_synthetic_PSDs`.
- Simulation demos: `simulation/sweep.py`; `detectability.py` (keep `spatial_to_time` and `bin_average`); `bands.signal_band` and `default_template_delta` (keep `SIGNAL_BAND_HZ`); the `engine.compute_lightcurve` legacy wrapper; `examples/simulation/*` except `shadow_track_on_array.py` (it uses catalogue functions that stay).
- Photon-transfer study in `nominal.py` (`frame_windows`, `PhotonTransfer`, `_ptc_solve`, `photon_transfer_fit`): only its tests use it.

**Extract before archiving `snr.py`:** `measure_noise_profiles` depends on `load_lightcurves`, `nsb_table`, `logged_psf_containment`, `snr_measurement.nsb_from_*`, `dc_to_fast_scale`, `histogram_peak`, `gaussian_histogram_peak` and `throughput_from_faulty_panels`. Move these into one module `analysis/nsb.py`. Also move `NoiseProfile`, `measure/save/load_profiles`, `model_budget` and `noise_psd` out of the 1600-line `min_size.py` into `analysis/noise_profiles.py`; `min_size.py` keeps the SNR prediction, thresholds, detection width, calibration and efficiency. Pure moves: saved profile `.npz` files stay valid.

**Delete (no callers, or broken):** `detectability.event_duration`, `instruments.load_response_file`/`build_response_function`/`combine_responses`, `Instrument.print_parameters`, `photometry.plot_lightcurves`, `Observation.lightcurves`, `prepare._quiet`, `config.lightcurve_sampling`, `examples/simulation/plot_example.py` (broken `radius_km`), `tests/test_impact_2D.py` and the other loose non-collected files in `tests/`, `mimic.bank_instrument`, the `snr.instrument_for` re-export, the `spectra._trapz` alias, `matched_filter.calibrate_chi2_threshold` (tests only).

**Deduplicate (behaviour-preserving):**
- One instrument cache: `instruments.instrument_for` everywhere (replace direct `Instrument(...)` in `noise_removal.star_fraction_for`, `nominal.lst_geometry`, the notebook `INSTR` dicts, mds and cat).
- One `AU_m` (`upper_limits.AU_M` differs in the 6th digit; use `physics.AU_m` and re-run the upper-limit test), one frame constant (`min_size.FRAME_S` taken from `config`), one shadow-velocity helper instead of 5 call sites.
- One PSD in-band integral (`synthetic._band_excess`, the `excess_scaling_test` loop, `spectra.inband_rms`).
- Matched-filter options the final pipeline does not use: drop `normalization="local_block"/"global"`, `sigma_method="sliding"`, `baseline_method="clipped_triangle"` and the χ² veto weighting `local_block`, keeping median / empirical / blocks. Check first that the kept scripts and notebooks do not pass them.
- `kbo_occultation/__init__.py`: stop eagerly importing legacy modules and export only the kept API. Fix the stale `analysis/__init__.py` docstring.
- `n_star_side` is 48 in mimic and 64 in min_size: unify only if the template bank changes by < 1e-3 of the depth, otherwise leave and note it.
- Docs: trim the README to the kept pipeline (drop the legacy search/injection sections), keep `pending-fixes.md` (renumber, mark archived items), archive `PATCH_NOTES.md`, `noise-implementation-plan.md`, `future-noise-removal.md`, `photon-zeropoint-implementation.md`, `min-size-plan.md` (and the gitignored `TODO.txt`).

## Phase 3: re-check

Ask before launching the slow runs. Order: `real_candidates.csv` (thin script) → `min_size_calibration` → `synthetic_upper_limits.ipynb` (FAST) and `synthetic_upper_limits_4LSTs.ipynb` → `min_detectable_size`, `catalogue_min_size`. Update the memory notes that describe the old structure afterwards.

## Verification

- `pytest tests/unit` green after every phase (the untracked `test_snr_plot` goes to the archive with `snr.py`).
- **Phase 1:** a gapped input raises; the output of `mimic.search_lightcurve` on a real run is bit-identical before and after (no gaps in that path).
- **Phase 2:** `python -c "import kbo_occultation"` imports no archived module; `grep` for archived names in the kept package, examples, notebooks and tests returns nothing; the two kept notebooks and the three real-data scripts import cleanly (`nbconvert --execute` on a FAST setting for the synthetic notebook); the profile `.npz` files and `thresholds`/`r50` outputs reproduce the Phase 0 baseline exactly, since nothing numerical changes.
- Report afterwards: lines of code before/after, what moved to `archive/`.

## Possible future change (not in this plan): PSDs at frame cadence

Today the profiles are Welch PSDs of the 5.24 ms binned series, and synthetic noise is generated at the 0.524 ms frame cadence with the excess divided by the boxcar |H|² (`gaussian_noise(bin_samples=…)`) so that binning it again reproduces the profile. The alternative the user raised: measure the PSDs at frame cadence (`nperseg = 10·4096`, grid to 954 Hz) so the synthetic generation needs no compensation. If taken up later:
- Gate first: the real frame PSD must be flat (≈ the model white level) above ~100 Hz.
- `NoiseProfile.dt` is today the binned cadence (≈ 5.243 ms, used by `model_budget`, the white level, `live_s` and the `snr_evaluator` check). Keep it, and add `psd_dt` (frame step) for the stored `freq` grid, with a versioned `.npz`.
- The SNR prediction needs a helper `spectra.bin_psd(freq, psd, n)` that folds a frame PSD onto the bin grid (Σ_k |H(f_k)|² P(f_k) over the aliases); `nominal.py` would measure its dark-patch PSD at frame cadence too.
- Accept only if predicted/measured SNR stays within 5 % and R50 moves by less than ~5 %.
