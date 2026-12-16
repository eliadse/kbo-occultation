# Plan: noise-removal comparison on the full runs, with chi² veto, excursion cleaning and block whitening

**Executed 2026-12-15** (results: the notebook's Conclusions and the README section). Deviations from the text below:
`N_TRIALS = 100` (not 20; jobs were cheaper than estimated, 66 min in all); `min_s = 2 s` (the survival test flagged 9 of 7600
events with 1 s; with 2 s none is flagged on its own, 11 complete a sub-threshold real excursion); the survival split counts
"completes a neighbour" from the z of the blocks before the injection; two extra controls in §6: (c) distance of the cleaned
methods' false alarms to the interval edges (`clean_edge_s` column of the tables); (d) the strongest real candidates that pass
χ² ≤ 2 (after `EXCLUDE_REAL`), with the other telescope's SNR, and a three-telescope plot of the best method's two strongest.
Later the same day (user): the HD170263 flash is excluded from the real candidates (`EXCLUDE_REAL`), and the headline
figure of merit is the **efficiency at 1 false alarm per hour** at 100 m (`rank_methods(by="eff_far1")`); FAR50 is kept as a
second view.

## Context
`analysis/noise_removal.py` + `examples/studies/noise_removal_comparison.py` rank noise-removal methods by detection efficiency
at a fixed real-data FAR (injection-recovery), but (a) the search and the injections are cropped to the good-time window,
(b) the FAR counts every candidate above the SNR threshold: `mimic.search_lightcurve` stores `chi2_reduced` but never applies the
shape veto, (c) excursions are only handled as a DC-time veto, (d) whitening uses one PSD per run. The flattening notebook
(`notebooks/psd_flattening_comparison.ipynb`) showed that what separates a full run from its good window is excursions
(MAGIC-2: ~34 steps/run, >5σ filter excursions 100–138/h outside the window vs 0 inside) and a noise level that moves ~×2
along the run, not baseline wander. Goal: find a method that removes noise from the **full** light curve and costs the least
detection of sub-km occultations, judged the way the repo judges it (efficiency at fixed FAR), now with the χ² veto.

Decisions (user): MAGIC-1 and MAGIC-2 only (no LST-1; 19 channel-runs of the 3 nights); χ² cut headline = repo default
`max_chi2_reduced = 2.0` next to "no cut", grid (1.5, 2, 3, 5) as a diagnostic only (no per-method tuning); everything in one
notebook (searches included), plots not saved; "small test against the good-time parts" = the full-run results next to the
window-only results (same search, in-window items only) + a control that crops first.

## Terms used below
- **Reference run:** the real recorded light curve of one observation in one channel (e.g. MAGIC-2, 2026-08-19, HD199102, unbinned,
  0.524 ms). `build_methods(lc_full, …)` already passes it as `reference`: whitening PSDs and excursion intervals are measured on it.
- **Injection trick:** for an affine correction C(x) = A·x + b (fixed A, b), C(x + δ) − C(x) = A·δ whatever the data x. So the
  corrected injected run is C(real) + [C(seg + δ) − C(seg)] with the bracket computed on a ±`segment_s` window only; C(real) is
  computed once. Exact for Butterworth, fixed-response (block) whitening, division by a fixed trend and interpolation over a
  **fixed** mask. It breaks if C decides from the data, which is why the cleaner's intervals are fixed from the reference run.
  Consequence: a fixed mask cannot react to the injected event, so reaction is tested separately (see §1 of the notebook).

## Figure conventions (user rules, apply to every figure of the new notebook)
- **MAGIC-1 before MAGIC-2** wherever they appear side by side (subplot columns, legend entries, table columns, dot offsets, loops):
  `CHANNELS = ("C", "A")` (C = MAGIC-1, A = MAGIC-2) and every `for ch in CHANNELS` / `show` dict follows that order.
- **One legend for several sub-figures goes at the top, directly below the figure title:** a small helper
  `shared_legend(fig, handles, labels, ncol, title=None)` = `fig.suptitle(title)` (or a blank top margin when there is no title),
  `fig.legend(..., loc="upper center", bbox_to_anchor=(0.5, <just under the suptitle>))` and `fig.tight_layout(rect=(0, 0, 1, top))`.
  No `loc="lower center"` legends.
- The same two rules are applied to the existing `notebooks/psd_flattening_comparison.ipynb` (style-only retrofit: `CHANNELS` order,
  `TEL_OFF`, `tel_legend` and the shared `fig.legend` calls of §2, §4, §6, §7a/b, §8, §9 moved to the top; re-executed in place).
  **`DC_SMOOTH_S = 2.0` s (user, 2026-12-14):** the DC trend of `dc_ctri` is smoothed over 2 s, not the raw DC. The cell-0 method table
  ("no smoothing: `DC_SMOOTH_S` = 2 s") and the conclusions are corrected to say "DC smoothed over 2 s"; the `dc_ctri` numbers and the
  conclusions that quote them (raw DC harmful, MAGIC-1 0.2–1 Hz ×1.29, 144 excursions/h) are re-read from the re-executed notebook,
  every other method's numbers must not change.
  **No builder:** the script that generated the notebook is lost (its session scratchpad was cleared), so the retrofit is done by
  editing the committed notebook's cells directly (the hand edits of cells 0, 1, 10, 12, `DC_SMOOTH_S` 2.0, §2 `ncol = 2`, §3
  `width_ratios=[2.6, 1.3]`, are kept as they are). The notebook is committed before the retrofit (user, 2026-12-14), so
  `git diff` of the cell sources after the edit must show only the `CHANNELS` order, `TEL_OFF`, the legend moves and the
  `DC_SMOOTH_S` wording; then it is re-executed in place.

## What is reused (no new search code)
- `noise_removal.py`: `Method`, `build_methods`, `make_whitener`/`whitening_response`, `reshaped_templates`, `real_candidates`,
  `threshold_for_far`, `injection_efficiency_array` (already returns every candidate near the event **with `chi2_reduced`**;
  with `good_time=None` it injects over the whole run; with a one-channel dict it is single-telescope; called with
  **`matched=True`**, see below), `star_fraction_for`.
- **Matched template, no bank (user, 2026-12-14):** every search in this study uses **one template**, the one that was injected.
  For radius R, the injected pattern is `star_bank(...)[R]` (this star's angular size and temperature, this telescope's response),
  and the search uses the same template, reshaped by the method (`reshaped_templates`, so it matches the corrected event); no
  best-of-bank choice. Both sides of the figure of merit are matched, so the FAR side does not reintroduce the bank:
  - *injections:* `injection_efficiency_array(..., matched=True)` (already in the code);
  - *real runs:* searched **once per radius** with `{R: templates_m[R]}` alone; FAR50(R) counts only the candidates of the
    template-R search. (A best-of-4 bank on the real data against a single-template threshold would give a higher FAR than the
    detector that set the threshold.)
  - `dur` (σ window, baseline window, candidate thinning) stays the **raw bank's** duration for all radii (0.80 s → 16 s windows),
    so the noise normalisation does not change with R.
  The matched filter of the actual pipeline uses the bank, so the absolute thresholds here are those of a single-template search
  (no look-elsewhere over radii), stated in "Known limits".
- `matched_filter.find_candidates(max_chi2_reduced=…)` / `shape_veto_chi2` / `calibrate_chi2_threshold` (the veto exists).
- `dc_combine.flag_dc_excursions`, `mask_near_times`; `matched_filter.compute_baseline_and_sigma(method="clipped_triangle")`;
  `mimic.bin_lightcurve` (splits at gaps), `search_lightcurve(peak_near=…)`.
- **Search settings (user, 2026-12-14):** every search (real runs, injections, §6 control) uses
  `MimicConfig(sigma_method="sliding")`: an overlapping 16 s rolling σ of the filter output (16 s = 20 × the 0.80 s template
  duration), and `baseline_method="clipped_triangle"` (values > 3 robust σ from the rolling median clipped, then a triangular
  kernel of the same 16 s width; it keeps the filter output's tails Gaussian, unlike the rolling median). Both are notebook
  parameters (`SIGMA_METHOD`, `BASELINE_METHOD`), so `"blocks"` / `"median"` bring back the current pipeline defaults in one line. The package defaults are **not** changed
  here: whether to switch them is recorded as item 17 of `pending-fixes.md`, to be reviewed after checking that the σ-estimator and
  baseline studies behind the sliding choice still hold with what is known now. This is unrelated to the clipped-triangle reference
  of `flag_excursions`, which only decides which stretches are flagged.
- From the flattening notebook: `block_stats`, and its step detector (`find_steps`: jumps between consecutive 0.5 s means
  above 5 robust σ, ±3 s removed) **as a cross-check only** in §1. The cleaner uses the new detector of `excursions.py` (user,
  2026-12-14). `find_steps` has no minimum duration, so it could flag a deep event, and it leaves the middle of a dip longer than ~6 s.

## Methods covered (16)
Every method is applied to the whole run and judged on the same tables; the four *base corrections* are what the old study already
had (the best of each family), the two new ingredients are the **excursion handling** and the **block whitening**.

| # | name | what it does | new? |
|---|---|---|---|
| 1 | `raw` | no correction (reference) | old |
| 2 | `butter_1Hz` | 4th-order zero-phase Butterworth high-pass, 1 Hz | old |
| 3 | `butter_2Hz` | same, 2 Hz: tied with `whitened` for the best mean efficiency of the old study (0.50; 1 Hz 0.425, 3 Hz 0.43) | old |
| 4 | `butter_3Hz` | same, 3 Hz = the repo's current default `HIGHPASS_CUTOFF_HZ` | old |
| 5 | `whitened` | one PSD-whitening response per run (`make_whitener`) | old |
| 6 | `block_whitened_60s` | one response per 60 s block, Hann-crossfaded | **new** |
| 7–10 | `clean_fast+raw` / `+butter_1Hz` / `+butter_3Hz` / `+whitened` | excursions found in the fast signal (≥ 1 s stretches above 5σ of the 0.25 s block means, ±1 s pad) interpolated over, then the base correction (built from the *cleaned* reference) | **new** |
| 11 | `clean_fast+block_whitened_60s` | cleaning + block whitening, the full "remove excursions, then follow the noise level" chain | **new** |
| 12 | `clean_dc+whitened` | same as 10 but the excursions are those flagged in the **DC** series (`flag_dc_excursions` with its defaults, 4 robust σ from a 60 s rolling median, on DC pixel 0 as `build_methods` does; ±1 s) | **new** (DC mask used as a cleaner, not a veto) |
| 13 | `veto_fast+whitened` | light curve untouched (no interpolation), candidates and injections inside a fast-signal excursion interval (the same intervals as #10, which already include the ±1 s pad; no second pad) are discarded (the "remove" option); the whitener is built from the reference **with the excursions removed** (the same fast intervals as #10, interpolated over in the reference only), so it equals #10's whitener and G3 compares only "interpolate" vs "veto" | **new** |
| 14 | `veto_dc+whitened` | same with the DC-flagged times; whitener from the reference with the DC-flagged intervals removed (= #12's whitener) | **new** |
| 15 | `dc_despike_veto` | the old study's `raw` + DC-time veto, kept for continuity | old |
| 16 | `swapnyq_detrend_5s` | DC FFT swap then DC detrend, the best of the old DC family (0.22 vs 0.05 for `raw` and 0.5 for `whitened`) | old (reference) |

**Dropped from the old 18 and why:** `butter_0.3/0.5Hz` (worse than 1 Hz),
`dc_detrend_2/5/10s` (at or below `raw`), `dc_swap`, `swapcfg_*`, `swapnyq_detrend_2/3/10s` (same family as #16, lower or equal).
**Not covered, on purpose:** cross-telescope common-mode subtraction (a real event is common-mode within ≤ 8 ms), regression of the DC/NSB
channel with a fitted coefficient, the `optimal` filter (upper bound, not a pipeline option), and clipping of single points
(already done on load by `remove_outliers_lightcurve`).
**Every** method is scored with and without the χ² shape veto (cut 2.0, grid as diagnostic), over the full run and, for comparison, restricted to the good window.

## Full run vs good window: the two evaluations
The search runs **once per (run, method) over the whole run**; nothing is re-run to make the split. Each real candidate and each
injected event carries its time, and is tagged `in_good` (inside the log's good-time window) or not. Two evaluations per method,
from the same tables (no outside-only evaluation):
1. **window** — thr50 from the events injected in the window, FAR50 from the in-window real candidates at that threshold: the
   baseline everything is compared with. It answers the old study's question with the new pipeline (MAGIC only, measured star
   fraction, χ² cut, single-telescope matched-template injections, threshold set by the injections instead of by the FAR), so it is not expected to reproduce the old numbers exactly (user: not required);
2. **full** — all candidates and all injections, the real goal (exposure lost to cleaning/vetoes counts as misses because the injection times are
   uniform over the whole run).

**FAR denominator = total run time (user, 2026-12-14), for every method:** the hours are the whole run (1.70 telescope-h; window: the
whole good-time window, 0.567 h), never reduced by the time a method vetoes or interpolates over. Vetoed/cleaned stretches cannot
produce false alarms, and the price is paid once, on the efficiency side (injections there are misses), so all 16 methods share one
denominator. The tables also report the **vetoed + cleaned fraction** per method and telescope (full / window) so that cost is visible.
**Figure of merit (user, 2026-12-14): false alarms at the 50 % threshold.** The threshold is set by the injections, and the false
alarms are counted at it (not the other way round):
- *hit*: an injected event of radius R with a candidate of the **template-R search** within **±0.05 s** (`HIT_WINDOW_S`, = `cfg.peak_window_s`) of its injected
  time (t0 plus the channel's shadow offset), with χ² ≤ 2.0, not vetoed. The old ±max(template duration, 2 bins) = ±0.8 s tolerance
  is dropped: at low thresholds it would count noise candidates near the event as recoveries. The hit's SNR is that of the
  best such candidate; a missed event has SNR −∞.
- *thr50(R)*: the SNR that 50 % of the injections at radius R reach as hits (the median of the hit SNRs, misses included as −∞).
  If fewer than 50 % are hits even at the 3.0 SNR floor (real candidates below it are not stored), thr50 is "not reached" and
  the efficiency at the floor is reported instead.
- *FAR50(R)*: real candidates **of the template-R search** with snr ≥ thr50(R), χ² ≤ 2.0, not vetoed, divided by the total run time. Resolution: one false
  alarm = 0.59/h on the full run, 1.76/h in the window; zero is reported as "< 0.59/h" (< 1.76/h).
- Computed per method, radius (50, 100, 300, 1000 m), evaluation (full / window) and telescope, and pooled over MAGIC-1 + MAGIC-2
  (injections and candidates of both, hours summed). Also without the χ² cut, for §4.
- **Ranking: FAR50 at R = 100 m, full run, χ² ≤ 2.0, pooled** (lower is better). Ties (in practice zero false alarms) are broken by
  thr50 / largest post-cut real SNR (how far the noise stays below the threshold; higher is better). Methods that do not reach
  50 % at 100 m rank after all the others, ordered by their efficiency at the floor. The other radii are reported, not ranked.
- Secondary table, from the same rows: threshold at FAR 1/3/10 per hour **per radius** (from that radius's real search) and the
  efficiency of that radius's injections at it (hit window ±0.05 s too).
Reported side by side (full / window): thr50 and FAR50 per radius, candidates per hour, the secondary table, the vetoed + cleaned fraction.
**Control (the only re-run):** for `raw`, `whitened` and the best method, search the run cropped to the window (`good_time=obs.good_time`)
and check it agrees with the in-window part of the full-run search; they can differ slightly because the search's 16 s noise
normalisation straddles the window edge.

## Library changes (`kbo_occultation/analysis/`)
1. **`excursions.py` (new, pure functions):** `flag_excursions(time, signal, block_s=0.25, k_sigma=5, min_s=1.0, pad_s=1.0)`
   → intervals: baseline = clipped triangle (16 s, robust to the dips), z = block mean of (s/B − 1) over its **local robust σ**
   (user, 2026-12-14: rolling MAD of the block means over **30 s** (`sigma_window_s=30`), so the ×2 drift of the noise level
   along a run neither flags noisy stretches wholesale nor hides excursions in quiet ones; 30 s is long enough that a few-second
   excursion barely moves its own σ); flag runs of
   ≥ `min_s/block_s` consecutive blocks with |z| > k (the **minimum duration keeps real events, ~0.1 s core, from being flagged**),
   dilate by `pad_s`. `fill_intervals(time, signal, intervals, edge_s=0.25)`: straight line between the **means** (not medians) of the
   `edge_s` windows just outside each interval. A mean is linear in the signal, so on a fixed mask the fill is a fixed linear map and the
   cleaner is affine; a median is not, and would break the injection trick and the affinity test below. Intervals closer than `edge_s`
   are merged first, so a neighbour window never reaches into another flagged stretch. The mean is safe there: single-sample spikes are
   already clipped on load (`remove_outliers_lightcurve`), and the ±`pad_s` dilation keeps the windows off the excursion's own edges.
   An interval cut by the segment edge (one side only) is filled with that side's mean, still linear. This can differ from the
   full-run fill, but only near the ±`segment_s` ends: the injected event sits at the centre, so it never enters an edge fill
   and the bracket C(seg+δ) − C(seg) is unchanged.
2. **`noise_removal.py` additions:**
   - `make_excursion_cleaner(reference, source="fast"|"dc"|"both", dc_report, dc_key, **flag_kw)`: the intervals are fixed **once from
     the reference run** and applied by time to any segment, so the correction stays affine (the injection trick
     `C(real) + [C(seg_inj) − C(seg)]` stays exact; an event inside a cleaned stretch is erased, i.e. counted as a miss).
   - `make_block_whitener(reference, block_s=60, nperseg_target=2**15, smooth_bins=5)`: one `whitening_response` per block of the
     reference, Hann partition of unity in absolute time (50 % overlap), `y = Σ_b w_b(t)·irfft(rfft(x−mean)·H_b)+mean`; linear,
     works on segments. Templates are reshaped by the central block's response (noted limitation; the injections are end-to-end).
   - Template reshaping for the cleaned methods: `reshaped_templates` injects the template at the middle of the run; if a flagged
     interval sits there, the cleaner would erase it. So the bank is reshaped by the **base correction alone** (built from the cleaned
     reference). That is exact, because the cleaner is the identity outside its intervals, and events inside them are misses anyway.
   - `compose(*steps)`; whiteners and Butterworth built **after** the cleaner, from the *cleaned* reference (else the excursions
     inflate the PSD and over-suppress, MAGIC-2 0.2–1 Hz ×3). This holds for the **veto methods too** (user, 2026-12-14): their
     whitener is built from the reference with the excursions removed (same intervals as the veto), while the light curve that is
     searched stays uncleaned; the veto uses the same intervals (±1 s pad already in them).
   - `build_methods_full(...)`: the 16 methods of "Methods covered".
   - `injection_efficiency_array`: add `vetoed` and `in_good` columns to trials/candidates (no behaviour change); real candidates
     keep the vetoed ones flagged instead of dropping them, so cuts are applied afterwards.
   - **Star fraction of the injections:** `star_fraction_for` (model, written 2026-10-28, before measured star fractions existed on
     2026-11-12) gives the same value for MAGIC-1 and MAGIC-2 and is 1.03–1.62× (median 1.16) the measured one, so the old injected
     events were too deep, most for MAGIC-1 at faint magnitudes (B 8.6: 0.61 vs 0.38). Replace it by the **local, measured** value:
     NSB read directly from `snr.nsb_table(log, nights, lcs=..., units="fast")["nsb_default_fast"]` (dark-patch NSB in fast-signal
     units, keyed by night, observation, telescope; the same number `measure_noise_profiles` turns into its measured star fraction,
     without computing any PSD), and per injection `sf(t0) = (L(t0) − NSB) / L(t0)` with L the 16 s triangle of the real run (the star light moves by tens of % along
     a full run, the NSB does not). `injection_efficiency_array` takes `star_fractions` as a number **or a callable `(channel, t0) → float`**
     (default behaviour unchanged). Fallback to the model value (`star_fraction_for`) when `nsb_default_fast` is missing or NaN,
     or when the local sf falls outside (0, 1]; the notebook prints which runs fell back.
   - Drivers: `full_run_tables(log, nights, channels, methods, cfg, jobs)` → `real` (candidates: radius_m of the single-template search, snr, chi2, time, in_good, vetoed; one search per radius),
     `trials`/`inj_cands` (peak SNR, candidates near the event, in_good, vetoed), `live` (hours total / inside good window = the
     FAR denominators, plus the fraction vetoed and the fraction interpolated, reported only). Parallel over (run, method) with `ProcessPoolExecutor` (methods rebuilt in the worker: closures do not pickle).
   - Post-hoc analysis helpers (all from the tables, no search): `apply_chi2_cut`; `hit_snr(trials, inj_cands, window_s=0.05,
     chi2_cut)` (best hit SNR per injected event, −∞ if missed or vetoed); `threshold_at_efficiency(hit_snrs, eff=0.5, floor=3.0)`
     (thr50, NaN when not reached); `far_at_threshold(real, hours, thr, chi2_cut, subset)` (`hours` = total run time of the subset);
     `rank_methods(...)` (FAR50 at 100 m, tie-break and "not reached" rule of the figure of merit). Secondary:
     `far_threshold(real, hours, far, chi2_cut, subset)` and `efficiency_at_far(...)` with the same hit definition.
   **The χ² cut is post-hoc (user, 2026-12-14)**: the search keeps every candidate with its χ², the cut is applied to the tables.
   Caveat (stated in the notebook, §4 and §6): with one template, `search_lightcurve` still keeps only the highest-SNR lag within
   ±`dur` (0.8 s) ([mimic.py:240-243](kbo_occultation/analysis/mimic.py#L240-L243)); a post-hoc cut drops that candidate when its
   χ² is too high, while an in-search cut would let a nearby lag that passes survive. The same thinning means a stronger noise lag
   0.05–0.8 s from an injected event hides the event's own candidate (counted as a miss). Post-hoc is therefore slightly conservative.
   Expected to be small: with the cut the SNR threshold drops, so the lower-SNR survivors an in-search cut would add are few;
   §6 measures it on one method.
3. **`mimic.search_lightcurve`:** optional `max_chi2_reduced=None` passed to `find_candidates` (default unchanged), used only for
   that §6 check.

## Notebook `notebooks/noise_removal_full_run.ipynb` (new; plots shown, not saved; optional `CACHE_DIR=None`)
**Plot rule (user):** no figure shows more than **3 methods + `raw`** (as lines, dots or panels); the only figure with more is the
final one, which shows the **best 5**, and G1, which shows **4 methods + `raw`** (user: `butter_2Hz` added there even though it
breaks the 3-method rule). Tables may list all 16. The 15 non-raw methods are therefore shown in six themed groups, each
answering one question (`GROUPS` dict in the parameters cell; a helper draws the same figure for any group):

| group | question | methods (+ `raw`) |
|---|---|---|
| G1 base correction | which linear correction? | `butter_1Hz`, `butter_2Hz`, `butter_3Hz` (repo default), `whitened` |
| G2 cleaning source | does cleaning help, fast or DC? | `whitened`, `clean_fast+whitened`, `clean_dc+whitened` |
| G3 remove or ignore | interpolate over excursions or veto them? | `clean_fast+whitened`, `veto_fast+whitened`, `veto_dc+whitened` |
| G4 block whitening | does following the noise level help? | `whitened`, `block_whitened_60s`, `clean_fast+block_whitened_60s` |
| G5 cleaning with other bases | is cleaning base-independent? | `clean_fast+raw`, `clean_fast+butter_1Hz`, `clean_fast+butter_3Hz` |
| G6 old-study references | the DC family of the old study | `butter_3Hz`, `dc_despike_veto`, `swapnyq_detrend_5s` |

Sections:
0. Parameters (`NIGHTS`, `CHANNELS=("C","A")`, `N_TRIALS`, `N_JOBS`, `FARS=(1,3,10)` (secondary table), `EFF_TARGET=0.5`, `RANK_RADIUS_M=100`, `HIT_WINDOW_S=0.05`, `CHI2_CUTS`, `GROUPS`, `QUICK`,
   `SIGMA_METHOD="sliding"`, `BASELINE_METHOD="clipped_triangle"`), runs table (full vs window).
1. **What the cleaners do** (raw + `clean_fast` + `clean_dc`, i.e. ≤ 3 + raw): for the most excursion-ridden run of each telescope, light
   curve and PSD before/after; flagged fraction per run, next to the time `find_steps` would flag (overlap of the two masks); the **event-survival test** in two parts: (i) fraction of injected events per
   radius whose core falls in an interval already flagged on the real run (exposure lost, counted as misses); (ii) re-run
   `flag_excursions` on the *injected* series, as the real pipeline would see the event, and count events that create a new flagged
   interval (must be ~0 for R = 50–1000 m, otherwise `min_s` is too short). Part (ii) is what the affine trick cannot capture.
2. **Block whitening** (single method): gain image H_b(f) over time for one run, PSD per block vs global, stationary-noise check.
3. **Searches** (compute, progress bar, no plots): tables as above.
4. **χ² diagnostics** (raw + `whitened`, `clean_fast+whitened`, `clean_fast+block_whitened_60s`): SNR–χ² scatter of real candidates vs
   injected recoveries, one panel per method; thr50 and FAR50 per radius with vs without χ² ≤ 2.0.
5. **One figure per group G1–G6**, columns MAGIC-1 | MAGIC-2 | pooled, rows full run | window-only: FAR50 vs radius (χ² ≤ 2.0; log
   axis, zero false alarms drawn as a down arrow at the resolution), with thr50 vs radius in a bottom row; shared legend at the top.
   The secondary fixed-FAR efficiencies go in a table under each figure.
6. **Good-time control** (raw, whitened, best: ≤ 3 + raw): window-only part of the full-run search vs the search on the cropped window;
   post-hoc χ² cut (the headline) vs in-search `max_chi2_reduced=2.0` on one method: thr50 and FAR50 per radius side by side,
   with the caveat of the post-hoc choice written next to the table.
7. **Final plot: the best 5 methods** of the ranking (+ `raw` as a grey reference), full run and window-only, FAR50 and thr50 vs radius;
   ranking table of all 16 methods (FAR50 at 100 m full run pooled, tie-break value, FAR50 at the other radii, window values, vetoed +
   cleaned fraction, secondary efficiencies). Conclusions written from the numbers.

## Tests (`tests/unit/test_noise_removal.py`)
`flag_excursions` flags a 2 s, 30 % dip and a step but not a 0.1 s template-like event; cleaner affinity
(`C(a+b)=C(a)+C(b)−C(0)` on a fixed mask, which a median fill would fail) and segment-vs-full consistency away from the segment
edges (exact in the central part, where an injected event can sit); block whitener equals the global one on stationary noise
and flattens piecewise-red noise better; `compose` order; `apply_chi2_cut` / `hit_snr` (±0.05 s window, χ², veto) / `threshold_at_efficiency` (incl. "not reached") /
`far_at_threshold` / `rank_methods` (tie-break, not-reached last) / `far_threshold` / `efficiency_at_far` on a toy table;
`in_good`/`vetoed` flags; `search_lightcurve(max_chi2_reduced=…)` default unchanged; the real-run driver searches each radius
with its template alone (candidates tagged with that radius) and the FAR helpers count only the matching radius.

## Order of work and verification
0. Retrofit the two figure rules on `psd_flattening_comparison.ipynb` (small, independent), and save the two rules as feedback memory.
1. Library + unit tests (`pytest tests/unit/test_noise_removal.py tests/unit/test_min_size.py`; the collection errors in
   `test_fresnel`, `test_impact_2D`, `test_rates` and the DC-combine test are pre-existing, run only the relevant files).
2. **Smoke test on one run** (`QUICK`): measure the cost of one (run, method) search + injections, set `N_TRIALS`/`N_JOBS`
   (4 radii, one single-template search each, on the real run and on every injection; estimated ~20 trials × 4 radii × 19 runs × 15 searched corrections (16 methods; only `dc_despike_veto` reuses a search, `raw`'s: the two `veto_*+whitened`
   methods need their own search because their whitener comes from a cleaned reference) of a 120 s segment) and check the cleaner does not erase injected events.
3. Full execution in place (`jupyter nbconvert --execute`), confirm no errors and that nothing is written under `outputs/`.
4. **README rewrite (user, 2026-12-14):** the section "Which noise removal costs the least detection power?" is rewritten from the
   new notebook. Its current table is stale: 0.41 for `whitened` at 100 m, against 0.00 in the latest `efficiency_summary.csv`. New
   text: the question; the full-run method (full vs window, χ² ≤ 2.0 post-hoc, sliding σ + clipped-triangle search, measured local
   star fraction, FAR over total run time); the results table of the best methods and of `raw`/`butter_3Hz`/`whitened` (full and
   window); what this means for `HIGHPASS_CUTOFF_HZ` (pending-fixes item 13); the limits. The old 0.73 telescope-hour table is removed.
   The parts about the DC swap Nyquist fix that are still true stay.
5. **Old study marked superseded (user, 2026-12-14)**, but kept running. `examples/studies/noise_removal_comparison.py` and
   `run_comparison`/`injection_efficiency`/`summarize` get a "superseded by notebooks/noise_removal_full_run.ipynb for the method
   ranking" line in their docstrings, and so do the README and the description of the `candidates` stage of
   `refresh_good_time.py`. The `efficiency*.csv` / `thresholds.csv` of `outputs/noise_removal/` are described as superseded there.
   The script and its stage are **not** removed: its `real_candidates.csv` is the input of `min_size_calibration.py`,
   `min_detectable_size.py`, `catalogue_min_size.py` and `synthetic_min_size.py` (`--candidates` default), so only its ranking
   role is superseded.
6. **`refresh_good_time.py` stage (user, 2026-12-14):** `nb_stage("nb_noise_removal_full", "noise_removal_full_run", None,
   snapshot_cwd=True)` after `nb_psd_flattening` (plots shown, not saved, so the snapshot is of the notebook). It is a regular stage,
   not opt-in; its run time from step 3 goes into the stage description, because it lengthens every refresh.
7. Memory notes updated.

## Known limits to state in the notebook
The search uses the sliding 16 s σ and the clipped-triangle baseline, not the pipeline's current blocks/median defaults (pending-fixes item 17), so the
thresholds are not directly comparable with `kbo-night mimic` until the defaults are reviewed. Every search uses the injected template
alone (matched, no bank): the pipeline searches with the 4-radius bank and keeps the best, so its FAR at a given SNR is higher (look-elsewhere
over radii) and its events can be picked up by a neighbouring radius; both are left out here on purpose, so that the methods are compared
on the correction alone. False alarms rest on ~1.7 telescope-hours (MAGIC-1/2, 3 nights): one false alarm is 0.59/h (1.76/h in the window), so FAR50 is
coarse and many methods may tie at zero, hence the tie-break; thr50 at 100 m rests on ~380 pooled injections (fewer in the window). Interpolated stretches are
smooth (lower local σ); the χ² cut is post-hoc, on the best lag within ±0.8 s (slightly conservative, see §6); the "remove" alternative is covered by the time-veto methods. The star fraction of the injections is the measured one at the event's
time (see library changes); the old study used the model's, which was 16 % too high on median (up to 62 %). Cross-telescope subtraction stays excluded (a real event is common-mode within ≤ 8 ms).

## Note for the future
- **Star fraction of the injections:** this study uses the measured, local value. It may later make sense to use the **model's** star
  fraction instead (`star_fraction_for`, or `NoiseProfile.star_fraction_model`): it does not depend on the dark-patch NSB measurement,
  and it is what the model-based studies (nominal LST-1, synthetic runs) use, so the numbers would be comparable with them. Expect
  injected events about 16 % deeper on median (up to 62 %, mostly MAGIC-1 at faint magnitudes) and hence a higher efficiency. The
  `star_fractions` callable of `injection_efficiency_array` makes it a one-line switch; the notebook keeps the choice in one parameter
  (`STAR_FRACTION = "measured_local"`) so the alternative can be tried without touching the library.
