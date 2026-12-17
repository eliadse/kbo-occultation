# Plan: merged notebook — which LST multiplicity (2/3/4 of 4) gives the best upper limits (revised)

Revised 2026-12-17 from `~/.claude/plans/after-more-consideration-what-moonlit-river.md` after an independent audit
(2026-12-16). Nothing below is implemented yet. The changes from the original plan are listed at the end.

## Question
`lst4_threshold_test.ipynb` (s90 + FAR per k) and `lst4_upper_limits.ipynb` (thresholds → N(>r) upper limits, k = 2 only)
are merged into one notebook answering: **at a false-alarm limit of 1 or 0.1 per survey (T = 10, 50, 100 h), does 2-of-4,
3-of-4 or 4-of-4 give the lowest N(>r) upper limit?** The notebook also gets example plots: synthetic light curves, the
matched-filter SNR trace before injection, after injection, a zoom on one injected event, and the multiplicity UL plot.

## Findings that shape the plan
1. **Coincidence window.** τ = `cfg.tolerance_s(LST_ARRAY)` = **37.1 ms**: 7.1 ms geometry (177.8 m max baseline /
   25.07 km/s) + `COINCIDENCE_JITTER_S` = 30 ms (changed from 75 ms on 2026-12-16). The old notebooks' FAR numbers used
   82 ms and are stale. Injection timing in the cache is tight: 95 % of per-channel peak offsets are within 7–9 ms even at
   SNR 2–3, and the span of the members exceeds τ in ≤ 0.7 % of injections at any SNR.
2. **Candidate dead time (blocker, fixed here).** `reshaped_templates` pads whitened templates by ±1.5 s of filter ringing
   (`noise_removal.py` ~L240) and `find_candidates` uses the padded span, **3.8 s**, as the minimum peak separation, while
   `search_lightcurve`'s own dedup uses the 0.8 s event span. Measured on the cache: minimum gap between candidates 3.80 s;
   injected events with peak SNR 3.2–3.5 have no candidate at all in 22 % of channels (a higher noise peak within ±3.8 s
   takes the slot), 5.6 % at 3.5–4, ~50 % just above 3. The kept rate is capped at ~700/h per channel, so 4-of-4 at the
   loose limits can never leave the floor, and `detection_probability` ignores the loss. → **separation 0.8 s** (decided
   2026-12-17). A residual loss of ~13 % per channel at SNR 3 remains and is modelled (library change 3).
3. **Search floor.** Rates in the cache: 305 /h per LST above SNR 3 (182 at 3.25, 93 at 3.5, 20 at 4). At s = 3:
   3-of-4 ≈ 0.07 /h, 4-of-4 ≈ 2e-4 /h against limits of 0.1 … 1e-3 /h, so 3-of-4 (1 per 10 h) and 4-of-4 (all limits)
   would sit on a floor of 3. Estimated thresholds without a span cut: 4-of-4 ≈ 2.4–2.85, 3-of-4 ≈ 3.0–3.6, 2-of-4 ≳ 4.
   → **floor 2**.
4. **Analytic coincidence rate.** `ms.coincidence_rate` uses Π r · (2τ)^(k−1) per k-subset, exact only for "all within ±τ
   of a reference telescope". For the single-linkage chaining of `match_coincidences` (consecutive gaps < τ, no span cut)
   the leading-order factor is **k!·τ^(k−1)** (×1.5 at k = 3, ×3 at k = 4); with a span cut at τ it is **k·τ^(k−1)**.
   Both are leading order in rτ: at floor 2, rτ ≈ 0.03–0.05 and the next-order chaining terms are ~10 % (Δs ≈ 0.02).
5. **Live time.** 20 runs × 900 s = **5 h per channel**. The old notebook's "pooled" curve added the 50 m and 100 m template
   searches of the same data as separate hours; their candidates coincide to 97 % within 50 ms, so this double-counts.
6. Old notebooks are deleted afterwards (the user has committed them).

## Library changes
1. **`analysis/mimic.py`, `search_lightcurve`**: pass `min_separation_s=template_duration_s` (0.8 s) to `find_candidates`.
   The other callers of `find_candidates` (`search.py:265`, `injection_batch.py`, `examples/real_data/*`) keep the
   default; check whether any of them gets reshaped (padded) templates and list them in the final report.
   Add `matched_filter_trace(lc, template, dur, sigma_window_s, sigma_method, baseline_method)` → the
   `MatchedFilterResult` that `search_lightcurve` computes per template (`search_lightcurve` calls it), for the trace plots.
2. **`analysis/min_size.py`, coincidence rate and thresholds**
   - `coincidence_rate(..., span_cut: bool = False)`: factor k!·τ^(k−1) per k-subset (k = 2 unchanged), or k·τ^(k−1) with
     `span_cut`; the docstring derives both. `coincidence_threshold` / `array_threshold` / `timeslide_far` pass it on.
   - `single_threshold`, `thresholds_table`: take `floor` and compute `thr_at_floor` against it (it is hard-coded to
     `SNR_FLOOR` = 3 now, which would flag every threshold between 2 and 3).
   - `efficiency_vs_threshold` / `measured_efficiency`: take `max_pairwise_dt_s` and pass it to `match_coincidences`.
3. **`analysis/min_size.py`, `detection_probability`**: optional `dead_time_s` and `{channel: RateCurve}`. A channel
   detects the event if its SNR y is above threshold and no noise candidate above y lies within ±dead_time_s:
   P_ch = ∫_s^∞ φ((y − x)/σ)/σ · exp(−2·dead_time_s·r(>y)) dy, a 1-D integral on a grid. Default (None) keeps the current
   behaviour. Used for the widths W.
4. **No `calibrate_run` refactor.** `calibrate_run(..., matched=True, array=LST_ARRAY)` with
   `replace(ccfg, snr_floor=2.0)` already does the blind search and the injections at floor 2 in one pass;
   `replace(cfg, impact_parameter_m=b)` gives off-centre injections (the matched bank stays at b = 0).
5. **Tests (`tests/unit/test_lst4.py`)**
   - `coincidence_rate` against a Monte Carlo of independent Poisson streams through `match_coincidences`, k = 2, 3, 4,
     with and without span cut, at rτ = 0.02 (tolerance 5 %) and rτ = 0.05 (tolerance 12 %).
   - `search_lightcurve` on white noise: consecutive candidates ≥ 0.8 s apart and the minimum gap < 1 s (not 3.8 s).
   - Floor 2 vs floor 3: the candidates ≥ 3 are identical (both peak selections keep the highest peak first).
   - `detection_probability` with `dead_time_s` against a small Monte Carlo (Gaussian event SNR + Poisson noise peaks).

## Data: one pass at floor 2
- N_RUNS_INJ = 4 runs × (50, 100) m × 200 injections at b = 0, plus the blind search, via `calibrate_run` at floor 2;
  the remaining runs up to N_BLIND_RUNS = 20 with `n_trials=0` (blind search only).
- Off-centre check: 50 m only, b = H/4 and H/2 (H = `ms.shadow_width_m`), 2 runs × 100 injections.
- The old floor-3 cache (`outputs/notebooks/lst4_threshold_test_B8.3/trials`) no longer matches the search (3.8 s
  separation) and is not used. New cache key: PSD hash, floor, separation, RUN_S, SEED, b.
- **Time one run first; if the whole set exceeds ~5 min, ask before running.**

## New notebook `notebooks/lst4_multiplicity_upper_limits.ipynb`
Parameters: MAG 8.3, STAR_MAS 0.014, L1–L4, whitened, RADII_INJ (50, 100), N_TRIALS 200, N_RUNS_INJ 4, N_BLIND_RUNS 20,
RUN_S 900, SEED 0, BLIND_FLOOR 2.0, SEPARATION_S 0.8, KS (2, 3, 4), SURVEY_HOURS (10, 50, 100), FAR_PER_SURVEY (1.0, 0.1),
SPAN_CUT (see section 4), WIDTH_RADII / Q_S / D_BREAK as before, EVENTS = "all" (centred dotted). Output
`outputs/notebooks/lst4_multiplicity_B8.3/`. `style()`, `K_COLOR`; MAGIC-1 before MAGIC-2 where both appear; one shared
legend at the top under the title.

Sections:
0. **Intro**: question; set-up; coincidence rule stated exactly (consecutive gaps < τ, or span ≤ τ with the span cut;
   ≥ k of 4, no veto on more); threshold rule FAR_k(s) = f/T; ε = W/H from P(R, b); upper-limit rule (section 9); why floor
   2 and 0.8 s separation; caveats pointer.
1. **Noise**: quietest expected-LST PSD (old cell 3) + figure.
2. **Synthetic runs**: `make_run` up to N_BLIND_RUNS + generated-vs-target PSD check.
3. **Coincidence window**: τ printed with its two parts. From the injections: largest consecutive gap (and span) of the
   member times (`offset_s` + `peak_dt_s`) against τ, binned by the weakest member's SNR. Note that `peak_dt_s` is
   limited to ±50 ms by `peak_window_s`.
4. **Blind searches, FAR and thresholds**
   - Rate curves: one per (template, channel), live time 5 h; plus the per-time union of both templates (5 h) for
     comparison. Check the trace σ ≈ 1 and the minimum candidate gap (≈ 0.8 s).
   - **Matching rule**: thresholds for every (k, T, f) with and without span cut (`coincidence_threshold(..., floor=2,
     span_cut=...)`); table with `extrapolated` and `at_floor` (relative to BLIND_FLOOR). The cost of the span cut is the
     fraction of injections it loses (section 3, expected < 1 %). Pick SPAN_CUT for the rest of the notebook from this
     table and say why.
   - **τ sensitivity**: thresholds alone at τ = 7.1 + 13 ms ≈ 20 ms, to show whether the k ranking depends on the 30 ms
     jitter allowance.
   - Figure: k-of-4 rate vs s, limit lines f/T.
   - **Time slides** (`accidental_coincidence_rate`, generalised old `slide_rate`, same span cut): for each k, at the
     thresholds where the slides give ≥ 20 events; compare with the analytic rate (agreement within ~10 % near the floor,
     where the next-order terms matter).
5. **Example: light curves**: run 0, four LSTs, 900 s binned at 5.24 ms (+ 1 s running mean) and a 2 s zoom; raw and
   whitened.
6. **Example: matched filter before injection**: `matched_filter_trace` (50 m template) per LST, full run; k = 2/3/4
   thresholds (0.1 per 100 h) as lines; candidates ≥ floor marked.
7. **Example: after injection + zoom**: 3 × 50 m and 2 × 100 m events at fixed times in all four LSTs of run 0
   (`injection_patterns`, `inject_occultation`, `shadow_offsets_s` with a fixed seeded azimuth), whitening of the whole run
   (illustration only: the cached injections use the segment re-correction of `injection_efficiency_array`). Full-run
   trace with markers; zoom ±0.5 s on one 50 m event: per LST the whitened light curve with the injected pattern and the
   SNR trace with thresholds and the τ window.
8. **Validation of P(k of 4)**: measured k-of-4 efficiency vs s from the floor-2 injections with timed matching
   (`efficiency_vs_threshold`, τ, span cut as chosen), s ≥ 2, against `detection_probability` with and without the
   dead-time term (`snr_evaluator` SNRs). Panels: 50 m and 100 m at b = 0, 50 m at b = H/4 and H/2; k colours, thresholds
   marked. Also report the fraction of injections with a candidate 0.4–3.8 s from a bright event (extra candidates from
   filter ringing now that the separation is 0.8 s).
9. **Detection width and upper limits**
   - `width_signals` + `snr_evaluator` once per radius (old cell 9), then per (k, threshold) W = 2∫P(R, b) db with the
     dead-time term, and the centred version; report the "W cut short" fraction per k.
   - **Upper-limit rule**: N_UL = n_95 / (εΩ) with n_95 the 95 % Poisson limit at the median false-alarm count of the
     survey, without background subtraction: f = 0.1 → median 0 → n_95 = 2.996; f = 1 → median 1 → n_95 = 4.744. The
     zero-event value 2.996 for f = 1 (the 37 % of surveys with no false alarm) is drawn dotted.
   - `SurveyExposure` / `EfficiencyCurve` / `cumulative_density_upper_limit`. **Main figure**: rows f = 0.1, 1 per survey
     × columns T = 10, 50, 100 h; N_UL(>r) for k = 2/3/4 (`K_COLOR`; all impact parameters solid, centred dotted),
     literature points and q_s curves (`plot_literature`) in grey. **Ratio figure**: N_UL(k)/N_UL(k = 2) vs R per panel.
10. **Key diagnostic figure**: P(k of 4) vs the expected per-channel SNR x, at each k's threshold, one panel per (T, f)
    (dead-time term included). This answers the question independently of the star and the noise level; the UL figure is
    its conversion to radius.
11. **Summary table**: (T, f, k): threshold, extrapolated, at_floor, loss from the dead time at the threshold,
    R_ε50, N_UL(> 50/100/300/1000 m), best k per (T, f, R); CSV. Conclusion written from the numbers after running.
12. **Caveats**
    - Independent Gaussian noise. Common (atmospheric, NSB) noise raises the k ≥ 3 accidental rates most; heavy
      single-channel tails (instrumental dips, as in MAGIC-2 on HD199102) raise the high 2-of-4 thresholds most, so real
      data may favour higher k.
    - Quietest PSD (best case).
    - Matched template: a bank and real noise give larger timing scatter (τ section) and a trials factor.
    - Prediction-based ε, validated at b = 0, H/4, H/2 for 50 m only.
    - Residual dead-time loss at 0.8 s separation (number at each threshold in the table).
    - Leading-order Poisson coincidence rate near the floor (slides).

Dropped from the old notebooks: s90 at 90 %, FAR50/R_min scan, the 1/h limit (R_ε50 per k in the table instead).

## Downstream effects (list in the final report, no reruns without asking)
- The 0.8 s separation changes every candidate list made by `search_lightcurve`: `real_candidates.csv`, real-data rate
  curves and thresholds, `SNR_CALIBRATION`, min-size tables / R50, the 2-of-3 coincidence-window scan, the noise-removal
  comparison. `examples/studies/refresh_good_time.py` reruns most of that chain.
- The k! (or span-cut) factor changes every k ≥ 3 result: `min_size_table` with `min_ntel` = 3, the 3-of-3 rows.

## Cleanup
- Delete `notebooks/lst4_threshold_test.ipynb` and `notebooks/lst4_upper_limits.ipynb`; keep their `outputs/`.
- Memory: the multiplicity result, the separation fix, the k! / span-cut decision.

## Verification
- `pytest tests/unit`.
- Time one floor-2 run (blind + injections) first; ask before the full set if it exceeds ~5 min.
- Execute the notebook (`jupyter nbconvert --execute --inplace`) and check:
  - trace σ ≈ 1; minimum candidate gap ≈ 0.8 s;
  - no threshold `at_floor` (relative to 2);
  - slides agree with the analytic rate for every k (within ~10 % near the floor);
  - < 1 % of injections lost to the gap (or span) cut at the thresholds used;
  - measured P(k of 4) agrees with the prediction **with** the dead-time term at b = 0, H/4, H/2;
  - extra ringing candidates near bright events reported.
- Read the saved figures before reporting.

## Changes from the original plan
| # | Original | Revised | Why |
|---|----------|---------|-----|
| 1 | 3.8 s candidate separation not noticed | 0.8 s separation in `search_lightcurve`; residual loss modelled in `detection_probability` | The 3.8 s exclusion caps the rate (~700/h) and removes 22 % of events at SNR 3.2–3.5; it would decide the k ranking |
| 2 | Blind-only pass at floor 2 + reuse of the floor-3 injection cache | One `calibrate_run` pass at floor 2 (blind + injections); old cache unused | The cache was made with the 3.8 s separation; floor-3 candidates cannot validate thresholds below 3 |
| 3 | Refactor `calibrate_run` into `search_setup` / `blind_search_run` + "identical outputs" test | No refactor: `replace(ccfg, snr_floor=2.0)`, `n_trials=0` | Same result with existing code |
| 4 | Section 8: per-channel `peak_snr` below the floor | Timed matching on floor-2 injections only | `peak_snr` is measured at the known event position and ignores the blind search's losses |
| 5 | "~10 h pooled per telescope" | 5 h per channel; curves per template or per-time union | The two templates' candidates are 97 % the same noise peaks |
| 6 | N_UL = 2.996/(εΩ) for both f | n_95 at the median false-alarm count: 2.996 (f = 0.1), 4.744 (f = 1) | With f = 1, zero false alarms happens in only 37 % of surveys |
| 7 | Chaining only, no span cut | Thresholds with and without span cut; choice made in section 4 | Span cut lowers the 3-of-4 FAR ×2 and 4-of-4 ×6 for < 1 % loss |
| 8 | τ fixed | τ sensitivity of the thresholds at ≈ 20 ms | Higher k gains most from a narrower window; synthetic timing scatter ≤ 9 ms |
| 9 | `at_floor` from `thresholds_table` | `floor` argument, flag relative to BLIND_FLOOR | Hard-coded SNR_FLOOR = 3 flags every threshold in [2, 3) |
| 10 | MC test "within a few %" | Explicit rτ and tolerance; slides within ~10 % near the floor | k! is leading order; next-order terms ~10 % at rτ ≈ 0.05 |
| 11 | Injections at b = 0 only | 50 m also at b = H/4, H/2 | W integrates over b; the low-SNR edge is where k matters |
| 12 | "≥ k of 4 within τ"; section 3 checks span > τ | Rule stated as consecutive gaps < τ (or span ≤ τ); section 3 checks the matching quantity vs weakest-member SNR | Consistency with `match_coincidences` |
| 13 | Floor-2 vs floor-3 check in tests and notebook | Unit test only | Holds by construction |
| 14 | Slides also at the strictest threshold | Only where slides give ≥ 20 events | 1000 slid hours cannot test 1e-3 /h |
| 15 | Check N_UL(50 h)/N_UL(100 h) ≈ 2 | Dropped | True by construction at fixed threshold |
| 16 | — | P(k of 4) vs per-channel SNR as the key diagnostic | Answers the question directly, portable to other stars |
| 17 | Caveat: correlated noise only | Also heavy single-channel tails (favour higher k) and the residual dead-time loss | Direction of the bias |
