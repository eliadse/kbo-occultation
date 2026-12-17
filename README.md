# kbo-occultation

Simulation and detection of stellar occultation diffraction patterns by sub-km
Kuiper Belt Objects (KBOs), for fast photometry with the **MAGIC + LST-1** array at
the Roque de los Muchachos Observatory (ORM).

**Authors:** E. do Souto Espiñeira, T. Hassan, V. Pascual

When a small KBO passes in front of a background star, it casts a Fresnel
diffraction shadow that sweeps across the Earth in milliseconds. The package covers
four tasks:

| I want to… | Start here |
|---|---|
| Add a new observation night | [`kbo-night prepare`](#adding-a-new-night) |
| Measure the SNR of real observations and compare it with theory | [`kbo-night snr`](#measuring-the-snr-of-real-observations) |
| Simulate an occultation light curve or a theoretical SNR | [`compute_lightcurve`, `Instrument`](#simulating-light-curves-and-theoretical-snr) |
| Search a recording for occultations | [`search_observation`](#searching-an-observation-for-occultations) |
| Measure detection efficiency and set upper limits | [injection Monte Carlo](#injection--recovery-and-upper-limits) |

---

## Installation

Requires Python 3.9+ and the scientific-Python stack (numpy, scipy, astropy,
matplotlib, pandas, pyyaml, ruamel.yaml, astroquery — installed automatically).

```bash
git clone <repo-url>
cd kbo_occultation
pip install -e ".[test]"
```

This installs the `kbo_occultation` Python package and the **`kbo-night`** command,
which runs the per-night workflow (`kbo-night --help`). Reading the slow DC reports
(`dc_report.pkl`) additionally needs `magic_spysii` installed, because the pickles
contain its classes.

---

## Package map

```
kbo_occultation/
  config.py           dataclasses (KBO, star, band, grid, numerics) + the telescope array ORM_ARRAY
  cli.py              the kbo-night command (also installed as `kbo`)
  simulation/         forward model: what an occultation looks like, how bright a star is
  observations/       real data: raw files + night metadata -> LightCurves and conditions
  analysis/           measurements on LightCurves: SNR, search, injection, upper limits
  data/               bundled filter / QE / atmosphere / NSB curves, and data/observations/ (your data)
examples/
  simulation/         light curves, sweeps, diffraction PSDs (no data needed)
  real_data/          search and injection Monte Carlo on a logged observation
  studies/2025_12_16/ archived one-off noise studies of the first night
notebooks/
  snr_study.ipynb     the SNR study: kbo-night snr's tables plus noise diagnostics
  synthetic_upper_limits.ipynb   tutorial on synthetic light curves: templates, noise, injections, R50, observing time, upper limits
  synthetic_upper_limits_4LSTs.ipynb   the same with the noise of a nominal LST-1 (section 3b'; the 4-LST array itself is not in yet)
```

| Module | What it is for |
|---|---|
| `simulation.engine` | `compute_lightcurve`, `OccultationEngine`: polychromatic Fresnel diffraction with finite stellar disk |
| `simulation.sweep` | `run_parameter_sweep` over KBO radius / distance / impact parameter / star size |
| `simulation.instruments` | `Instrument`: telescope throughput, photon counts, `noise_budget`, theoretical SNR |
| `simulation.detectability` | spatial → time conversion, binning, SNR of an aligned dip |
| `simulation.kinematics` | shadow velocity of a KBO (`ShadowKinematics`) |
| `observations.log` | `load_observation_log`: the observation log (nights, stars, good times, mirrors) and each observation's light curves |
| `observations.prepare` | `prepare_night`: writes a night's log entry (filenames, data, SIMBAD, CC/AMC reports) and builds its caches and conditions |
| `observations.simbad` | star coordinates, magnitudes and spectral types from SIMBAD |
| `observations.photometry` | `LightCurve`, `.npz` pre-processing |
| `observations.io` | stat-binary file reader |
| `observations.filtering` | high-pass filters, outlier removal |
| `observations.dc_combine` | slow DC reports: loading, combining with / detrending / despiking the fast signal |
| `observations.cc_reports` | MAGIC CC `.rep` parsing, pointing / moon geometry, `conditions_table` |
| `analysis.snr` | `snr_report`: measured vs theoretical SNR per observation (what `kbo-night snr` runs) |
| `analysis.snr_measurement` | the individual SNR, NSB and noise estimators |
| `analysis.matched_filter`, `analysis.search`, `analysis.coincidence` | blind matched-filter search with χ² veto and multi-telescope coincidence |
| `analysis.bands` | `signal_band`: frequency band of the diffraction signal (f05 … f99, matched-filter band, chord time) |
| `analysis.spectra`, `analysis.surrogates` | gap-aware Welch PSD, in-band noise, noise seen by a matched filter; Gaussian phase-randomised surrogates |
| `analysis.mimic` | candidate catalogue, surrogates, false-alarm rates (what `kbo-night mimic` runs) |
| `analysis.min_size` | smallest detectable KBO radius without injections: expected matched-filter SNR in the measured (time-resolved) noise spectrum, thresholds from the real false-alarm rate, k-of-n detection probability, R50 vs magnitude / LST focus / catalogue stars, impact-parameter detection width, calibration against array injections |
| `analysis.synthetic` | synthetic star runs (white or coloured Gaussian noise at the noise model's level or a given SNR) that stand in for logged runs in `min_size.calibrate_run`: injection, blind search, false-alarm thresholds, efficiency and R50 without real data |
| `analysis.noise_removal` | efficiency at fixed real-data FAR of each noise-removal method (Butterworth scan, PSD whitening, DC detrend / swap / despike veto) |
| `analysis.injection`, `analysis.injection_batch` | signal injection / recovery Monte Carlo |
| `analysis.upper_limits`, `analysis.rates` | detection efficiency → KBO surface-density limits, event rates, observing time per detected event |

The most used names are also importable from the top level
(`from kbo_occultation import compute_lightcurve, load_observation_log, snr_report, …`).

---

## Data layout

The observation data is not committed. Only the observation log is versioned.

```
kbo_occultation/data/observations/          ($KBO_OBSERVATIONS_DIR overrides this location)
  observation_log.yaml                      the log: one entry per night (versioned)
  Spectrum_stats_..._<name>_..._<UTC>.bin   raw stat-binary recordings (~140 MB each)
  Spectrum_stats_..._<name>_..._<UTC>.npz   compact caches built by `kbo-night prepare`
  DCs/<YYYY_MM_DD>/dc_report.pkl            slow DC reports (optional)
  conditions/<YYYY-MM-DD>/<tel>_<report>.csv  CC-report extracts built by `kbo-night prepare`
<cc_reports_root>/...                       raw MAGIC CC .rep files (~300 MB per telescope and night)
```

`cc_reports_root` is set in the log's `paths:` section and can be overridden with
`$KBO_CC_REPORTS_ROOT`, so the log works on any machine.

About the raw data: the three DAQ channels map to telescopes as **C = MAGIC-1,
A = MAGIC-2, B = LST-1** (`config.ORM_ARRAY`). The per-sample flux proxy is the
**variance** (`std²`) of the 2¹⁸ digitised samples in each record (~0.52 ms), not a
mean count. The `.npz` cache keeps the raw and the outlier-cleaned variance of every
channel plus `t0`/`dt`/`n`.

---

## Adding a new night

1. **Copy the files.** Put the `Spectrum*.bin` files in `kbo_occultation/data/observations/`
   and the DC report in `DCs/<YYYY_MM_DD>/dc_report.pkl`. Put the CC `.rep` files
   (`CC_M1_<YYYY_MM_DD>_*.rep`, `CC_M2_…`) anywhere under `cc_reports_root`.

2. **Prepare the night.**

   ```bash
   kbo-night prepare 2026-10-20
   ```

   This writes the night into `observation_log.yaml` itself; nothing has to be copied
   or pasted. It picks up every `Spectrum*.bin` whose filename timestamp falls between
   12:00 UTC on that date and 12:00 UTC the next day, then:
   - builds the `.npz` caches;
   - condenses the CC reports into `conditions/2026-10-20/`;
   - fills in every field it can derive (table below);
   - prints what it filled and what is still missing.

   Each filled value carries a comment naming its source (`# SIMBAD`, `# CC target`,
   `# AMC`, `# data`, `# found`). It needs network access for SIMBAD; if SIMBAD can't
   be reached, those fields stay `null` and the next run fills them.

3. **Add the manual information (optional).** Edit the night in the log: `good_time`
   windows (`null` = use the whole run), `elog_notes`, `notes`, `optical_filter`
   if a filter was mounted, and `exclude` to leave a problematic night or run out of
   the analysis ([below](#excluding-a-night-or-observation)). Changing `good_time` of a
   night that already has noise profiles needs them measured again
   ([Minimum detectable size](#minimum-detectable-size)).

4. **Measure.** `kbo-night snr 2026-10-20` gives the SNR table (next section).
   `kbo-night list` shows every night's status.

| Field | Filled from |
|---|---|
| observations, `file`, `type`, `dark_run`, `daq` | the `.bin` filenames (`type: dark` for names containing "dark") |
| `dc_report` | `DCs/<YYYY_MM_DD>/dc_report.pkl`, if present |
| `cc_reports` | `CC_M<n>_<YYYY_MM_DD>_*.rep` under `cc_reports_root` |
| `channels` | the data: a channel at the electronic pedestal (≈0.4–0.7 variance units, the same in every run) recorded no light and is left out |
| star `ra_deg`, `dec_deg`, `mag_B`, `mag_V`, `spectral_type`, `simbad_id` | SIMBAD, by the name in the filename (`HD-4335` → `HD 4335`); a warning is printed if the position is > 0.5° from the CC target |
| dark-run `ra_deg`, `dec_deg` | the CC-REPORT target RA/Dec during the run |
| `faulty_mirrors` | AMC panels not correctly focused (undefined + error): the night's median, plus a per-run `faulty_mirrors` where a run differs. LST-1 is not in the MAGIC CC reports. |
| `good_time`, `elog_notes`, `notes`, `optical_filter`, `exclude`, `manual`, `manual_conditions` | you (optional) |

Zd, airmass and moon are not stored in the log; they are computed from the
coordinates and the run times.

**Re-running `prepare`** is always safe:
- It only fills empty (`null`) fields. A value you set or corrected by hand is kept.
- Runs that appear later (new `.bin` files of that night) are added to the entry.
- `--refresh` re-derives and overwrites the automatic fields; it never touches the
  manual ones.
- `--dry-run` prints the changes without writing the log.
- `--force` rebuilds the caches and conditions, e.g. after changing the
  outlier-removal parameters.
- `kbo-night prepare` with no date re-checks every night in the log.

### Excluding a night or observation

A night or a single observation that would bias the results can be left out by
giving it an `exclude:` reason in the log (`exclude: true` also works):

```yaml
  "2026-03-08":
    date: "2026-03-08"
    exclude: "no dark run: NSB only from the DC background pixel / DC histogram; biases the SNR studies"
    ...
    observations:
      HD-12345:
        exclude: "tracking lost"     # one run only
```

- `kbo-night snr`, `kbo-night conditions` and the notebooks skip excluded nights and
  observations, and print what they skipped and why.
- A night named explicitly (`kbo-night snr 2026-03-08`) is still used; its excluded
  observations are not.
- `--include-excluded` (CLI) or `include_excluded=True` (Python: `log.select`,
  `snr_report`, `conditions_table`, …) uses everything.
- `kbo-night list` shows the reason; `prepare` and `missing` always work on every
  night.

---

## Measuring the SNR of real observations

```bash
kbo-night snr 2026-10-20 --plot          # one night
kbo-night snr --plot                     # every night in the log, except excluded ones
kbo-night snr --plot --include-excluded  # really every night
kbo-night snr 2026-10-20 --bins 10 50 200 --detrend-window 10
```

These commands write `outputs/snr/snr_<nights>.csv` with all columns, print a summary,
and with `--plot` save SNR-vs-magnitude figures per bin size. The same from Python:

```python
from kbo_occultation import load_observation_log, snr_report

log = load_observation_log()
results = snr_report(log, ["2026-10-20"], n_bins=(10, 200))
results.loc[("2026-10-20", "HD-12345", "MAGIC-1", 10), ["detr", "theo_obs_B", "ratio_detr_B"]]
results = snr_report(log)                          # all nights, except excluded ones
results = snr_report(log, include_excluded=True)   # all nights
```

One row per (night, star observation, telescope, `n_bin`). `n_bin` is the number of
0.52 ms samples per bin (10 ≈ 5 ms, the search cadence). Every SNR uses the good-time
window, with the NSB subtracted.

**Measured SNR**

| Column | Signal | Noise |
|---|---|---|
| **`detr`** | rolling-median baseline − NSB | robust bin-to-bin σ after removing a 10 s rolling baseline |
| `detr_full` | as `detr`, whole run instead of the good-time window | |
| `detr_despiked` | as `detr`, dropping samples near DC excursions (wind / tracking dips) | |
| `detr_dcdetrend` | as `detr`, after dividing by the smoothed DC trend | |
| `mean_fast` / `peak_fast` | mean / last histogram peak of the binned fast signal − NSB | mean within-bin standard error ⊕ NSB error |
| `mean_comb` / `peak_comb` | same on the fast + DC combined signal | |
| `mean_fast_dcnsb` | `mean_fast` with the NSB from the DC background pixel | |

**Use `detr` to compare with theory.** The `mean_*` / `peak_*` estimators only see
scatter *within* a bin. Noise correlated over one bin or longer is invisible to them,
so they run high, by about 8 % more at 5 ms from the small-sample bias.

**NSB** (`nsb_source`): the default (`dark_comb_peak`) is the mean of a Gaussian
fitted to the main histogram peak of the night's dark run combined with the DC
(`gaussian_histogram_peak`, `N_BINS[1]`-sample bins, 50 histogram bins). The fit
follows only the bins above half the peak height, so dips and spikes don't pull it.
Without a DC report the default is the dark-run mean (`dark`). Without a dark run it
is the first peak of the DC histogram for LST-1 (`dc_hist`), or the lower DC
background pixel for MAGIC (`dc_bkg`). `dc_hist` is wrong if the camera was closed
during part of the DC report, because the first peak is then the closed-camera level.
Take a dark patch on new nights.

`nsb_table` reports levels in DC units by default (`units="fast"` for fast variance
units). The two are converted with the star run's `dc_scale` = mean(fast) / mean(DC).
`nsb_default_fast` and `nsb_default_dc` give the default in both units whichever
`units` is chosen; `measured_snr_table` uses them. Converted to fast units, the
dark-run Gaussian peak is 0.70–0.89× the dark-run mean. That gap comes from the
DC-to-fast conversion (probably the pedestal the DC doesn't see), not from the
estimator, so check `nsb_source` before quoting an NSB/star ratio.

**Theory**, per band (`BANDS`, only `B`), from `Instrument` (`simulation.instruments`):
- `theo_shot_<band>`: shot noise only;
- `theo_zenith_<band>`: shot × F² + scintillation (SI units, short-exposure limit) + variance-estimator floor ((S+B)/S)² (radiometer k = 2.27), at the zenith, with the PSF containment of the logged PSF (`psf_containment`; MAGIC value read as a 39 % containment radius (σ = PSF), LST-1 as D80) and a hexagonal pixel for the NSB;
- `theo_obs_<band>`: the same at the observation's airmass, with extinction (MODTRAN scaled to the log's k_B). The
  `mirror_throughput` left after the faulty panels scales the **star only** (`star_throughput`): a panel that is not
  correctly focused still sends the diffuse sky into the pixel. The floor uses the run's **measured star fraction**
  S / (S + NSB) (`star_fraction` column of `nsb_table`; `floor_source` is `measured`, or `model` for a run without
  an NSB), because the floor depends only on that ratio, whatever the extra level is (more sky, a pedestal, or less
  star light than modelled). Shot noise and scintillation keep the model photons.

`ratio_detr_B = detr / theo_obs_B`.

The individual steps (`conditions_table`, `nsb_table`, `measured_snr_table`,
`theoretical_snr_table`) and the low-level estimators (`analysis.snr_measurement`:
`detrended_snr`, `measured_snr`, `noise_vs_bin_size`, `band_noise_rms`,
`frame_noise`, …) can be called directly.
[notebooks/snr_study.ipynb](notebooks/snr_study.ipynb) uses them for the
conditions plots, noise vs bin size, PSD bands and the per-frame noise floor.
`kbo-night conditions NIGHT [--csv FILE] [--include-excluded]` prints the per-observation conditions on
their own: pointing, moon, weather, pyrometer, starguider and AMC.

Working with a single observation:

```python
obs = log.get("2026-08-19", "HD176914")
lcs = obs.lightcurves(good_time=True)        # {channel: LightCurve}, outlier-cleaned
lc = obs.lightcurve("B", cleaned=False)      # one channel, raw variance
night = log.nights["2026-08-19"]
night.telescope("B").name, night.dark, night.dc_report
```

---

## Simulating light curves and theoretical SNR

No data needed. A diffraction light curve:

```python
import matplotlib.pyplot as plt
from kbo_occultation import (compute_lightcurve, KBOConfig, StarConfig,
                             BandpassConfig, GridConfig, NumericalConfig)

kbo   = KBOConfig(radius_m=500.0, distance_au=40.0)   # a 500 m KBO at 40 AU
star  = StarConfig(temperature_K=20000, angular_radius_mas=0.03)
band  = BandpassConfig(lam_min_nm=400, lam_max_nm=430, n_lambda=25)
grid  = GridConfig(x_max_m=5000, n_x=500)             # shadow-plane sampling
num   = NumericalConfig()                             # numerical resolution

x, intensity = compute_lightcurve(kbo, star, band, grid, num)   # x in metres

plt.plot(x, intensity)
plt.xlabel("Position (m)"); plt.ylabel("Normalized intensity")
plt.show()
```

To scan many KBO radii, distances, impact parameters and star sizes efficiently,
use `run_parameter_sweep` (one `OccultationEngine` per band, Fresnel profiles
cached). `to_dataframe` flattens the result. To get a light curve in time, convert
the spatial axis with `spatial_to_time(x, shadow_velocity_mps)`, where the velocity
comes from `simulation.kinematics.shadow_velocity_opposition` or `ShadowKinematics`.

Theoretical photon counts, noise and SNR of a telescope:

```python
import astropy.units as u
from kbo_occultation import BandpassConfig
from kbo_occultation.simulation.instruments import Instrument

magic = Instrument("MAGIC", site="LaPalma")    # or "LST"; filter_type="MAGIC_SII" (data/optical_filters/)
magic.signal_to_noise_ratio(7.0, 5 * u.ms)     # shot noise only
magic.realistic_signal_to_noise_ratio(7.0, 5 * u.ms, airmass=1.2, extinction=True)
magic.noise_budget(7.0, 5 * u.ms, airmass=1.2) # dict: sigma_shot, sigma_scint, sigma_floor, sigma_red, sigma_total
band = BandpassConfig(*magic.response_band())  # band covering the instrument response, for compute_lightcurve
```

Examples in [examples/simulation/](examples/simulation/):
- [basic_simulation.py](examples/simulation/basic_simulation.py): monochromatic vs polychromatic vs finite star
- [plot_example.py](examples/simulation/plot_example.py): minimal single curve
- [parameter_sweep_example.py](examples/simulation/parameter_sweep_example.py): `run_parameter_sweep` and a flat-noise detectability cut
- [plot_lightcurve_comparison.py](examples/simulation/plot_lightcurve_comparison.py): light curves at the real cadence with instrument noise
- [plot_diffraction_psd.py](examples/simulation/plot_diffraction_psd.py): power spectrum of the diffraction pattern
- [signal_band_study.py](examples/simulation/signal_band_study.py): convergence and physical scan of the signal band (see [Signal band](#signal-band))

---

### Signal band

Where in frequency does the diffraction signal live? `analysis.bands.signal_band`
answers with several numbers instead of a single cut-off: `f05 … f99` (the
frequency below which that fraction of the power of 1 − I lies, at the shadow
velocity), `f_low = f05`, the matched-filter band `[f05, f95]` and the chord time
`H/v`. Run [signal_band_study.py](examples/simulation/signal_band_study.py) to
reproduce the convergence tests and the scan (`outputs/simulation/signal_band/`).

Reference case: 100 m KBO at 40 AU, 25 km/s, b = 0, 320–450 nm, T = 10 000 K.

| r★ (mas) | f05 | f50 | f90 | f95 | f99 (Hz) | chord time |
|---|---|---|---|---|---|---|
| 0.010 | 0.71 | 13.3 | 22.5 | 26.7 | 31.6 | 0.17 s |
| 0.020 | 0.30 | 4.0 | 14.9 | 16.0 | 21.3 | 0.20 s |
| 0.030 | 0.18 | 2.7 | 6.4 | 8.4 | 21.5 | 0.22 s |
| 0.040 | 0.17 | 2.6 | 6.1 | 7.4 | 15.6 | 0.24 s |

- **Numerics are converged**: f90 and f95 change by < 0.6 % between the two finest
  settings of x_max (30 → 60 km), dx (5 → 2.5 m), n_λ (41 → 81), `n_star_side`
  (128 → 256) and `n_r_grid` (6000 → 12 000). Coarser settings are not safe at large
  r★: `n_star_side = 32` over-estimates f99 of a 0.03 mas star by 9 %.
- **The spectrum is bimodal**: an envelope hump below ~8 Hz (the shadow's width) and
  a Fresnel-fringe hump at 12–16 Hz that carries 22 % of the power at r★ = 0.02 mas,
  10 % at 0.025 mas and 2 % at 0.03 mas. Quantiles are threshold crossings, so
  f90 / f95 hop from the fringe hump to the envelope hump (14.9 → 12.9 → 6.4 Hz for
  r★ = 0.020 → 0.025 → 0.030 mas) once the fringes carry < 10 % / 5 % of the power.
  This also explains the earlier "0.02 mas lower than 0.03 mas" in f99: the 99 %
  point sits in the far tail, which is nearly independent of r★ above 0.02 mas
  (≈ 21 Hz), and was perturbed by coarse disk sampling and by subtracting the mean
  instead of the baseline. Use f90 / f95 for a band, not f99.
- **Scalings**: f ∝ v exactly (f95 = 1.7, 5.1, 8.4, 10.1 Hz at 5, 15, 25, 30 km/s);
  moving from 30 to 50 AU lowers f95 from 16 to 6 Hz; R barely matters for
  R ≲ 200 m (diffraction-dominated; f90 identical for 20–200 m); an impact
  parameter of 1–2 km raises f90 from 6.4 to 8–14 Hz as the chord leaves the geometric
  shadow. The instrument response is a small effect (MAGIC and LST give identical
  bands, they share QE / reflectivity curves; f95 8.96 vs 8.42 Hz for the trapezoid)
  and the star temperature moves f90 / f99 by < 1 % and f95 by up to 40 % between
  5000 and 30 000 K only because r★ = 0.03 mas sits on the hump transition.
- **Sampling**: all stars with r★ ≥ 0.01 mas have f99 ≤ 34 Hz at 25 km/s, so 70 Hz is
  enough (`config.lightcurve_sampling`); searches binned to 5 ms (200 Hz) lose nothing.
  For noise numbers use the band 0.2–25 Hz (`analysis.bands.SIGNAL_BAND_HZ`).

---

## Searching an observation for occultations

`search_observation` runs the blind coincidence search on one recording:

```python
from kbo_occultation import load_observation_log
from kbo_occultation.config import BandpassConfig, GridConfig, NumericalConfig, StarConfig
from kbo_occultation.analysis.search import search_observation

log = load_observation_log()
obs = log.get("2025-12-16", "HD-17316")
dc = log.nights["2025-12-16"].dc_report

result = search_observation(
    obs.path,                               # .npz cache (a raw .bin also works)
    dc_reports={"m1": dc, "m2": dc, "lst1": dc},   # only for the DC-based corrections
    template_radii_m=(50.0, 100.0, 300.0, 500.0, 1000.0),   # the default
    distance_au=43.0,
    star=StarConfig(temperature_K=30000, angular_radius_mas=0.03),
    band=BandpassConfig(300.0, 650.0, 25),
    grid=GridConfig(x_max_m=4000, n_x=800),
    numerics=NumericalConfig(n_r_grid=3000),
    correction="whitened",                  # the default; veto_fast+whitened | raw | highpass | dc_detrend | ...
    min_ntel=2,                             # telescopes required in coincidence
    n_background_shifts=100,                # time shifts for the accidental rate
)
for ev in result.coincidences:
    print(f"t={ev.time_s:.3f}s  n_tel={ev.n_tel}  combined SNR={ev.combined_snr:.1f}")
```

The pipeline stages are:
1. Load all three channels (variance flux proxy) at a fixed cadence.
2. Apply the noise correction per telescope: by default each telescope's own PSD whitening, with the templates
   reshaped by the same filter (a `veto_*` correction also drops the candidates inside its excursions).
3. Simulate a template dip for each KBO radius (50, 100, 300, 500 and 1000 m by default).
4. Slide each template over the light curve (matched filter) to get SNR(t); the empirical σ is the sliding one.
5. Apply a χ² shape veto and the duration test (below).
6. Keep events seen by at least `min_ntel` telescopes within the coincidence window
   (`coincidence.coincidence_tolerance_s`): the largest shadow travel time between the telescopes
   (baseline / shadow velocity, 5.9 ms for MAGIC-1–LST-1 at 25 km/s) plus a timing allowance for the
   per-telescope candidates (`config.COINCIDENCE_JITTER_S`, 30 ms), 35.9 ms in all.
7. Estimate the accidental-coincidence rate from many time shifts.

On a benchmark star, where no KBOs are expected, any surviving coincidence is an
accidental, so these runs measure the pipeline's false-positive rate.
See [examples/real_data/search_observation.py](examples/real_data/search_observation.py).

---

### How the SNR is normalised

`sliding_matched_filter_snr(..., normalization=)` has three modes:

- `"empirical"` (default): divide the correlation by the rolling robust scatter of the
  filter output itself. On red noise the SNR then has σ ≈ 1 by construction; it is
  insensitive to how `compute_baseline_and_sigma` was run.
- `"local_block"`: the old white-noise normalisation (per-block MAD of the residual).
  It only sees noise above ~1/(block duration). On 1/f-like noise the SNR of pure
  noise has σ = 3.6 (exact median) to 5.3 (`decimate="auto"`, whose σ reads 30 % lower).
- `"global"`: one robust σ for the whole series.

Since 2026-12-15 the scatter is a centred sliding median (`sigma_method="sliding"`, the default of
`empirical_filter_sigma`, `sliding_matched_filter_snr`, `search_lightcurve` and `MimicConfig`; `"blocks"` is the old one).
The baseline is still the rolling median (`baseline_method="median"`; the clipped triangle is pending-fixes item 17).

**Duration test** (`matched_filter.duration_ratios`): every candidate's template is searched again stretched ×4 in time
(`DURATION_STRETCH`), and the ratio of the stretched SNR (best lag within ± 4 core widths / 2) to the candidate's SNR is
stored as `duration_ratio`. An occultation fits its own template better (injected whitened events: median 0.35–0.55);
a slow dip that the template only fits through its edge does not (the slow dips that set the 1 / h thresholds of the
full-run study: 1.6–2.2). Candidates above `MAX_DURATION_RATIO = 1.5` are dropped: inside `search_observation`, and in the
`noise_removal` summaries next to the χ² cut (`apply_shape_cuts`); `kbo-night mimic` stores the ratio without cutting,
as it does the χ². On 4 runs the cut lost no injected 100–1000 m event and 3.6 % at 50 m (all below SNR 4.2).

`shape_veto_chi2(weighting="empirical")` weights the residuals with the same sigma, and
`calibrate_chi2_threshold` sets `max_chi2_reduced` from off-source lags. The injection
Monte Carlo normalises each short trial slice with the sigma measured once on the whole
uninjected series (measured on the slice it scatters ±10 % trial to trial).
Caveat: on a ~6 min run with noise coherent over > 10 s the empirical sigma is still
uncertain; SNR traces of real runs have σ ≈ 1.1–1.6 and MAD-σ ≈ 1.03
(`calibration.csv` of `kbo-night mimic`).

---

## How often does noise look like an occultation?

`kbo-night mimic 2025-12-16` (or `kbo mimic --night 2025-12-16`; none = all nights)
searches every logged star run with `veto_fast+whitened` (since 2026-12-15: whitening built from the whole run with
its fast excursions interpolated over, the bank reshaped by it, candidates inside the excursions vetoed and their time
left out of the live time; `--corrections` takes any `noise_removal.build_methods_full` name or the legacy raw,
`highpass`, `dc_detrend`, `dc_despike`), keeps all candidates above SNR 3 and writes `outputs/mimic/<nights>/`. The templates of each channel are the
Fresnel patterns of the star seen through that telescope's response (`mimic.bank_instrument`: atmosphere × telescope, as the injections of
`min_size`) for a KBO 39 AU from the Earth; `--band-templates` gives the 320-450 nm trapezoid and 40 AU of the older search:

| File | Content |
|---|---|
| `candidates.csv` | per candidate: t, channel, SNR, χ²/dof, best R, depth, plus ±1 s features: DC slope and excursion flag of the target pixel, DC excursions of the background pixels, starguider deviation, wind (interpolated: those reports come every 10–16 s) |
| `events.csv` | coincidences (≥ 2 telescopes) of the real data, of the surrogates and the time-slide background |
| `far.csv`, `far.png` | false-alarm rate (events/hour) above each SNR: real vs Gaussian surrogates vs time slides, single-telescope and coincident |
| `tails.csv` | 3σ / 5σ / 7σ dip and bump counts, real vs surrogate vs white Gaussian, with the fraction overlapping a DC excursion |
| `flag_enrichment.csv` | fraction of real candidates carrying each auxiliary flag vs the fraction of random times carrying it |
| `calibration.csv` | σ of the SNR trace (should be ≈ 1) |

The surrogates (`analysis.surrogates`) are phase-randomised copies of each corrected
run: same spectrum, same gaps, no transients. A real rate above the surrogate rate
points to non-Gaussian mimics; a real coincident rate above the time-slide rate to
noise common to the telescopes.

First result, all three logged nights (good-time windows only: 0.73 telescope-hours,
0.21 h with ≥ 2 telescopes), events/hour at SNR ≥ 5, single telescope:

| correction | real | Gaussian surrogates |
|---|---|---|
| raw | 34 ± 7 | 15.6 ± 1.0 |
| dc_detrend | 26 ± 6 | 13.8 ± 1.0 |
| dc_despike | 23 ± 6 | 14.8 ± 1.0 |

The real rate is 1.6–2.2 × the Gaussian one. At SNR ≥ 5, 36 % of the raw candidates sit on a
DC excursion of the target pixel, against 1.4 % of random times (enrichment 27 ×);
background-pixel excursions and wind do not enrich them, starguider deviation does (3 ×).
`dc_despike` removes part of that excess but not all of it. Coincident events: none in
the real data (0.21 h), against 0.6–1.5 / h from time slides, so the coincidence
requirement works but the live time is too short to measure a coincident rate.
These numbers use 20 surrogates and 200 shifts per run and a 0.03 mas, 40 AU
template family; they will change as nights are added.

---

## Which noise removal costs the least detection power?

The question: which correction of the light curve (high-pass filter, whitening, interpolating over or vetoing the
excursions, DC-based corrections) detects the most occultations when the detection threshold is set by the real noise?
Answered in [notebooks/noise_removal_full_run.ipynb](notebooks/noise_removal_full_run.ipynb) (library:
[analysis/noise_removal.py](kbo_occultation/analysis/noise_removal.py),
[analysis/excursions.py](kbo_occultation/analysis/excursions.py); plan and choices in
[noise-removal-full-run-plan.md](noise-removal-full-run-plan.md)).

How it is measured:
- 16 methods on the **full runs** of the 3 logged nights, MAGIC-1 and MAGIC-2 (19 channel-runs, 1.70 telescope-h; 0.57 h in
  the good-time windows). The headline uses the whole run; the "window" evaluation keeps only the candidates and
  injections inside the good-time windows of the same searches.
- Search: matched filter at 5.24 ms bins, sliding 16 s σ, clipped-triangle baseline, the **injected template alone**
  (one search per radius, no bank, so that only the correction differs), χ²/dof ≤ 2.0 applied after the search.
- 100 star-only occultations per run, radius (50, 100, 300, 1000 m) and method, at the same random times for every method,
  with the **measured local star fraction** at the event's time. The corrected injected run is C(real) + [C(seg+event) −
  C(seg)] on a ±60 s segment (every correction is affine in the signal).
- **Figure of merit: the efficiency at 1 false alarm per hour.** The threshold is the smallest SNR above which the real
  candidates (χ² ≤ 2, not vetoed) are at most 1 per hour of **total** run time (vetoed time included; pooled over both
  telescopes, 1.70 h, so at most one real candidate above it); the efficiency is the fraction of the injected events with a
  candidate within ±0.05 s at or above it. Ranking at 100 m; 0, 3 and 10 per hour as a check. The older FAR50 view (false
  alarms at the SNR that half the events reach) is also in the notebook, but it ties five methods at zero.
- One real candidate is excluded by hand: a 15 ms brightening seen by MAGIC-1, MAGIC-2 and LST-1 at once (HD170263,
  2026-08-19, 102.85 s), which the real search would reject. Such flashes should be looked for in the real search.

Results (full runs, pooled, efficiency at 1 false alarm per hour; threshold = the SNR that 1 / h sets at 100 m):

| method | 50 m | 100 m | 300 m | 1000 m | threshold | 100 m, windows |
|---|---|---|---|---|---|---|
| whitened | 0.00 | **0.75** | 0.94 | 0.91 | 7.0 | 0.94 |
| veto_fast + whitened | 0.00 | 0.74 | 0.92 | 0.88 | 6.9 | 0.90 |
| block_whitened_60s | 0.00 | 0.72 | 0.87 | 0.10 | 7.5 | 0.94 |
| veto_dc + whitened | 0.00 | 0.65 | 0.86 | 0.80 | 7.4 | 0.88 |
| butter 3 Hz (old pipeline default) | 0.00 | 0.65 | 0.97 | 0.92 | 7.2 | 0.71 |
| clean_fast + whitened | 0.00 | 0.64 | 0.90 | 0.85 | 8.1 | 0.92 |
| butter 2 Hz | 0.00 | 0.52 | 0.98 | 0.96 | 8.2 | 0.57 |
| swapnyq_detrend_5s | 0.00 | 0.02 | 0.82 | 0.85 | 12.2 | 0.39 |
| butter 1 Hz | 0.00 | 0.00 | 0.97 | 0.98 | 17.5 | 0.00 |
| clean_dc + whitened | 0.00 | 0.00 | 0.78 | 0.73 | 22.8 | 0.00 |
| raw | 0.00 | 0.00 | 0.41 | 0.88 | 16.5 | 0.00 |

- **Whitening wins** at 100 m (75 %, against 65 % for the 3 Hz high-pass; 0 / h: 70 %, 3 / h: 85 %). It is first on
  MAGIC-2 alone; on MAGIC-1 alone (0.56 h) block whitening, butter 2 Hz and whitening are within ±2 %.
- **thr50 is not the detection threshold:** for whitened the noise sets the threshold at SNR 7.0, below the 9.1 that half
  the events reach. Still a quarter of the 100 m events are lost at 1 / h, and nothing is detected at 50 m.
- **`config.HIGHPASS_CUTOFF_HZ` (pending-fixes item 13):** 3 Hz (65 %) beats 2 Hz (52 %) and 1 Hz (0 %, its 1–3 Hz noise
  sets the threshold at 17.5). The old good-window table favoured 1–2 Hz. If a Butterworth stays, 3 Hz is right; the gain is
  in switching the search to whitening, which is now the default (`whitened` in `search_observation`,
  `veto_fast+whitened` in `kbo-night mimic`, 2026-12-15).
- **Interpolating over excursions costs efficiency** (the linear fill makes false alarms at the interval edges, which raise
  the threshold); **vetoing them is neutral** (same threshold, minus the vetoed time).
- **The χ² cut is needed but a fixed one costs bright events:** whitened at 100 m goes from 38 % without the cut to 75 % at
  χ² ≤ 2, but at 300 / 1000 m the cut keeps 94 / 91 % against 99 % without it, and block whitening (templates reshaped with
  the central block's response) keeps only 10 % at 1000 m. A cut that grows with SNR would keep both.
- The DC swap crossover is ≤ 0.8 × the DC Nyquist (0.3 Hz MAGIC, 0.15 Hz LST-1; it was 1 Hz, above the 0.5 Hz DC Nyquist).

Limits: 1.70 telescope-h, so the 1 / h threshold rests on the one or two strongest real candidates; MAGIC-2 holds 12 of the
19 runs; the search uses the sliding σ (now the default) and the clipped-triangle baseline (not the default, pending-fixes
item 17), no duration test (added after this study; the table above is without it) and no template bank (no look-elsewhere over radii), so the thresholds are not those of
`kbo-night mimic`; LST-1 is not included.

The older study ([examples/studies/noise_removal_comparison.py](examples/studies/noise_removal_comparison.py), good-time
windows only, 0.73 telescope-h, `outputs/noise_removal/efficiency*.csv` and `thresholds.csv`) is superseded for the
ranking; it still runs because its `real_candidates.csv` feeds the minimum-size scripts.

---

## Minimum detectable size

What is the smallest KBO that MAGIC-1 + MAGIC-2 + LST-1 can detect? Answered without a new injection per case
([analysis/min_size.py](kbo_occultation/analysis/min_size.py),
[examples/studies/min_detectable_size.py](examples/studies/min_detectable_size.py), calibration in
[examples/studies/min_size_calibration.py](examples/studies/min_size_calibration.py), results in `outputs/min_size/`,
details and open points in [min-size-plan.md](min-size-plan.md)).

- **R50** is the KBO radius at which the probability of detection is 50 % with ≥ 2 of the 3 telescopes in coincidence at a
  coincidence false-alarm rate of 1 per hour (0.1 and 0.01 per hour are reported too), for a central chord (b = 0) at 39 AU.
- The expected matched-filter SNR of the template is computed in the **measured** noise spectrum of the logged star runs
  (after the noise correction, `whitened` by default), per ~16 s block of the run because the search normalises with a local
  scatter. The noise is carried to other magnitudes as: model white level of the star + the run's measured excess (red) noise.
  `theory_only` drops the excess (ideal system).
- Thresholds come from the real-data candidate lists (`real_candidates.csv`, exponential tail beyond the measured range);
  the probability of ≥ k of n telescopes above them is a Poisson-binomial.
- The prediction is calibrated against array injections into the real runs (`SNR_CALIBRATION`: whitened scale 1.07, whitened
  R50 error 5.5 % on average, worst run +14 %; the run-to-run spread of the scale is reported as a band).

Median R50 [m] over the 7 three-channel runs (range of the runs), measured noise, whitened, FAR 1/h, stars of radius
0.03 mas · 10^(−0.2 (B − 7)):

| configuration | B = 7 | B = 8 | B = 9 |
|---|---|---|---|
| MAGIC-2 | 93 (87–130) | 80 (76–116) | 78 (76–107) |
| MAGIC-1 | 102 (90–171) | 89 (80–154) | 85 (78–140) |
| LST-1 | 166 (108–365) | 128 (88–287) | 113 (80–244) |
| **2 of 3** | **83 (72–135)** | **72 (61–122)** | **67 (58–111)** |
| 3 of 3 | 91 (65–183) | 74 (55–147) | 64 (53–128) |
| theory only, 2 of 3 | 42 | 43 | 50 |

- The measured red noise doubles R50 with respect to the photon-noise ideal. In the measured case R50 falls with B (the excess
  noise does not shrink while the star, and so its smearing of the fringes, does).
- FAR 0.1 / 0.01 per hour: 2 of 3 gives 92 / 80 / 75 m and 101 / 87 / 83 m.
- LST-1 at infinity focus (star light × 2) hardly helps: the 2-of-3 R50 is set by the MAGICs. How the excess noise follows a
  change of the star light is unknown ("star": fixed in star units, "total": fixed in total-signal units); with "total" the 2-of-3
  R50 at B = 9 is 84 m instead of 67 m, as large as the bank effect below.
- The b = 0 R50 flatters the cross-section: at R50 the detection width W = 2 ∫ P(R, b) db is ~10 % of the shadow width H(R).
  `outputs/min_size/observing_time.csv` turns W(R) into observing time per detected event with the size distribution of Bickerton et al.
  (2009, eq. 11; Q_1 = 3.2e8): about 15-27 h on one star for the whole distribution (2 of 3, q_s = 4), 34-57 h at best for objects of one size (D ≈ 160-200 m), against
  well under an hour in the shot-noise-only model of `tests/observing_time_vs_kbo_size.py` (overlay with `--width-csv`).
- The search bank is built for a 0.03 mas star. The table above assumes a bank matched to each target (its own template); with the
  current bank a smaller star is found with up to 40 % less SNR (B = 7 / 8 / 9: 1 / 24 / 40 %), and the 2-of-3 R50 stays at
  84 / 83 / 87 m instead of falling to 83 / 72 / 67 m (`outputs/min_size/bank_effect.csv`). A per-star bank is the cheapest gain.

```bash
python examples/studies/min_size_calibration.py 2025-12-16 2026-03-08 2026-08-19 --min-channels 1   # ~30 min, resumable
python examples/studies/min_detectable_size.py --check-numerics                                      # ~1 h
python examples/studies/min_detectable_size.py --catalogue stars.csv --columns name=Name,mag_B=Bmag   # your target stars
```

```python
from kbo_occultation.observations.log import load_observation_log
from kbo_occultation.analysis import min_size as ms

log = load_observation_log()
cfg = ms.MinSizeConfig().calibrated()                      # whitened, time-resolved noise, FAR 1/h, 2 of 3
nights = ["2025-12-16", "2026-03-08", "2026-08-19"]
profiles = ms.load_or_measure_profiles(log, nights, cfg)   # slow the first time: loads the light curves
curves = ms.rate_curves("outputs/noise_removal/real_candidates.csv", log, ms.csv_method_name(cfg.correction), nights)
table = ms.min_size_table(ms.generic_targets(), profiles, cfg, curves, focus_gains=(1.0, 2.0))
ms.summarize(table)
```

**After changing good-time windows.** The noise profiles (`outputs/min_size/profiles_<nights>.npz`) are measured on the good-time
window of each run, but the file name holds only the nights, so `load_or_measure_profiles` keeps loading the old file; the trial
caches, `real_candidates.csv` and the hard-coded `SNR_CALIBRATION` go stale as well. One script refreshes all of it:

```bash
python examples/studies/refresh_good_time.py --dry-run     # what it would save, delete and run
python examples/studies/refresh_good_time.py               # the whole chain (hours: catalogue_min_size and the synthetic notebooks)
python examples/studies/refresh_good_time.py --only profiles candidates calibration --candidates-only   # the core, much faster
```

It copies the plots it is about to replace (.png / .pdf only) to `outputs/good_time_snapshots/<date_time>/` together with a
`MANIFEST.txt` (the new windows and the diff of the log), deletes the trial caches, measures the profiles again, regenerates
`real_candidates.csv`, runs `min_size_calibration.py` and writes its `SNR_CALIBRATION` into `analysis/min_size.py`
(`--no-patch-calibration` to skip), then `min_detectable_size.py`, `catalogue_min_size.py`, `kbo-night snr` / `mimic` and the
notebooks (executed in place). Select stages with `--only`, `--skip`, `--from` (to resume after a failure) and `--with
synthetic_min_size`; the log of the run is `refresh.log` in the snapshot folder. CSVs and caches are overwritten without a copy.

Limitations: the thresholds are extrapolated beyond ≈ 1 telescope-hour of candidates, three nights only (two with three
channels, short good-time windows), the stars' true radii are assumed (constant surface brightness), and nothing here
includes weather, airmass or duty cycle.

### Catalogue targets

`examples/studies/catalogue_min_size.py` runs the stars of the observing catalogue
([data/Ecliptic_stars_noOutliers_brighter.csv](kbo_occultation/data/Ecliptic_stars_noOutliers_brighter.csv): Gaia DR3 + Simbad +
a detection score) with their own angular radius and temperature, so the template and the photon-budget colour are those of the
star. Default: the 5 highest `score` stars without HD 165132 (Simbad B 9.11 against Gaia G 8.04, inconsistent with its size),
plus 11 dummy stars B = 7 ... 9.5 that follow the relation fitted to them (θ = 0.0309 mas · 10^(−0.2 (B − 7)), T = 15 000 K).
Results are in `outputs/min_size/catalogue/` (`headline.md`, `r50_vs_mag.png`, `r50_vs_size.png`, `bank_check.csv`).

2-of-3 R50 [m], FAR 1/h, measured noise, 'star' excess (run range; 'total' excess in the last column):

| star | B | θ [mas] | R50 | 'total' |
|---|---|---|---|---|
| HD 175754 (O8II) | 6.96 | 0.032 | 82 (71-134) | 82 |
| HD 220172 (B3II) | 7.46 | 0.025 | 78 (67-129) | 81 |
| HD 40531 (B8) | 7.76 | 0.023 | 76 (65-127) | 81 |
| HD 51560 (B6V) | 7.85 | 0.024 | 78 (67-129) | 85 |
| HD 166832 (B3III/IV) | 8.25 | 0.014 | 66 (55-113) | 74 |

The dummy stars give 83 / 72 / 67 m at B = 7 / 8 / 9 (theory only 41 / 43 / 49), the same as the generic stars, and the real stars
sit on that curve: R50 is set by the magnitude and size, the temperature changes it little. The 4-template search bank keeps
≥ 98 % of the SNR of a perfect template at R50 for these stars. The same caveats as above apply (fixed-bank thresholds and
calibration, three nights).

```bash
python examples/studies/catalogue_min_size.py        # several hours; --mags 7 9 1 --radii 10 1000 15 --fars 1 for a smoke test
```

### Synthetic runs

`examples/studies/synthetic_min_size.py` runs the same chain (inject the star-only event into all three channels, blind search,
false-alarm thresholds, k-of-n efficiency, R50) on **generated** noise instead of a logged run
([analysis/synthetic.py](kbo_occultation/analysis/synthetic.py)). `white` is the white level of `Instrument.noise_budget` of the star (in
the conditions of a reference run, or a given `--snr` per `--snr-dt`); `coloured` adds the measured excess PSD of the reference run,
which is exactly the noise that the prediction assumes. The noise is Gaussian, stationary and independent between channels, and the
false-alarm thresholds come from the blind search of the uninjected synthetic runs, so the measured R50 can be set against the
prediction for a perfectly matched template and for the template bank of the search. A fitted SNR scale of ≈ 1 against the bank
prediction means the predictor is right for noise that satisfies its assumptions, so the offsets of `SNR_CALIBRATION` come from the
real (intermittent, non-Gaussian) noise; a different value points at the search itself.

```bash
python examples/studies/synthetic_min_size.py --noise white coloured --mags 7 9 1 --runs-per-mag 2 --trials 30   # a few hours, resumable
python examples/studies/synthetic_min_size.py --noise white --snr 10 --snr-dt 0.00524 --default-conditions         # a given SNR per 10 frames
```

```python
from kbo_occultation.analysis import min_size as ms, synthetic as sy

cfg = ms.MinSizeConfig(time_resolved=False)
runs = sy.synthetic_runs([7.0, 8.0, 9.0], cfg, noise="white", n_runs=2, run_s=600)   # [(night, obs, profiles)] as calibration_runs
# runs feed ms.calibrate_run / ms.predicted_snr like logged runs; obs.lightcurve(ch) is the generated noise
```

### Nominal LST-1 noise

The LST-1 runs of 2026-03-08 and 2026-08-19 were taken with the star off the centre of the pixel (uncompensated pointing error), the mirrors
focused at 12 km instead of infinity, and mediocre weather, so their noise profiles are far above what the instrument should deliver.
[analysis/nominal.py](kbo_occultation/analysis/nominal.py) builds `NoiseProfile`s of the **nominal** LST-1 (star centred, infinity focus, PSF D80 = 38 mm) from them:

1. the **DC of the two powered pixels** (star over off-star level, against the model's star/NSB) and the **infinity-focus test** (LST-1 refocused on HD-40626
   on 2026-03-08, gain ×1.27) give, through a hexagonal-pixel model (Gaussian core, uniform defocus disc), the star's offset and the containment of each run;
2. the **dark patches** give the noise that has no star in it (`NoiseProfile.S_additive`, a fractional PSD of the sky, referred to each target star by
   its model sky/star ratio in `min_size.noise_psd`): it grows as the star dims and is most of the noise of the faint-star runs;
3. a **three-cornered hat** on the three telescopes gives the part shared with the MAGICs; what is left is LST-1's own, which is scaled by the pointing sensitivity
   (`pointing`), kept (`keep`) or dropped (`zero`) in the nominal state.

```python
from kbo_occultation.analysis import nominal as nom, min_size as ms
profiles = ms.load_profiles("outputs/min_size/profiles_2026-03-08_2026-08-19.npz")
res = nom.build_nominal_lst(log, ("2026-03-08", "2026-08-19"), profiles, nom.NominalLSTConfig(specific_mode="pointing"))
ms.save_profiles(res.profiles, "outputs/min_size/profiles_lst1_nominal.npz")   # channel "B" references for sy.synthetic_runs
```

`notebooks/synthetic_upper_limits_4LSTs.ipynb` (section 3b′) uses them. Things to know: the additive noise carries the largest uncertainty (the NSB factor that
the focus test and the pixel model give enters it squared, `NominalLSTConfig.nsb_factor`; `additive_scale` = 0 drops it), the pixel model cannot reproduce the −0.09° to −0.13° pointing
error found in recent tests together with the measured focus gain, and for faint stars the nominal profile is *noisier* than the old extrapolated reference (see `pending-fixes.md` items 8–10).

---

## Injection / recovery and upper limits

Detection efficiency is measured by injecting simulated occultations into real
light curves and running the same search on them:

- `run_injection_monte_carlo(lc, radii_m, n_trials_per_radius, …, method_specs)`
  works on a single telescope. It compares noise corrections (`method_specs`:
  name → `LightCurve -> LightCurve`).
  [real_data/injection_montecarlo.py](examples/real_data/injection_montecarlo.py),
  [real_data/injection_snr_comparison.py](examples/real_data/injection_snr_comparison.py).
- `run_array_injection_monte_carlo(lcs, ORM_ARRAY, …)` works on the full array with
  coincidence. `efficiency_curve(trials, method)` turns its trials into
  efficiency vs radius.
- `SurveyExposure(star_name, live_time_s, shadow_velocity_mps, distance_au, efficiency)`
  per observed star, then `cumulative_density_upper_limit(exposures, radii_m)` gives
  the TAOS-style upper limit on the cumulative KBO surface density.
  [real_data/array_mc_benchmark.py](examples/real_data/array_mc_benchmark.py) runs
  the whole chain.

[notebooks/synthetic_upper_limits.ipynb](notebooks/synthetic_upper_limits.ipynb) walks through the whole chain on
**synthetic** light curves, with plots at each step: templates, noise (white and measured-excess), the matched-filter search,
false-alarm thresholds, injection / recovery, the minimum detectable size and what changes it, observing hours per
detected event and the upper limits on the surface density, against the literature. It is the **best case**: the search
template is the injected signal (`calibrate_run(..., matched=True)`: each radius is searched with its own template alone,
and has its own false-alarm threshold) and only central chords are counted (`EVENTS`); an appendix measures what a bank of
templates and a star of the wrong size cost. It runs without observation data (coloured noise needs the noise profiles of
`outputs/min_size/`, measured from the logged runs when missing).

All real-data examples choose their input with `NIGHT, OBSERVATION = …` at the top
and `load_observation_log().get(NIGHT, OBSERVATION)`. They write to `outputs/`.

---

## Configuration reference

Configuration is code-based (dataclasses in [kbo_occultation/config.py](kbo_occultation/config.py)):

| Dataclass | Key fields | Purpose |
|-----------|------------|---------|
| `KBOConfig` | `radius_m`, `distance_au`, `impact_parameter_m=0.0` | The occulting object |
| `StarConfig` | `temperature_K`, `angular_radius_mas` | Background star (Planck spectrum + disk size) |
| `BandpassConfig` | `lam_min_nm`, `lam_max_nm`, `n_lambda` | Optical band + spectral sampling |
| `GridConfig` | `x_max_m`, `n_x` | Shadow-plane spatial grid |
| `NumericalConfig` | `n_int=40`, `n_r_grid=3000`, `n_star_side=32` | Numerical resolution |
| `TelescopeConfig` / `ArrayConfig` | positions (ENU), channel ↔ telescope ↔ DC key | Array geometry & coincidence |

`ORM_ARRAY` is the default array: MAGIC-1 (ch C, `m1`), MAGIC-2 (ch A, `m2`), LST-1
(ch B, `lst1`). The per-telescope physics constants used by `Instrument` (mirror
area, QE, reflectivity, PMT excess noise, …) are in
[MAGIC-LST.yml](kbo_occultation/data/iact_reference_values/MAGIC-LST.yml) and
`simulation/instruments.py`. `Instrument` reads the area, diameter, QE, reflectivity, plexiglass + cones,
"others" and halo terms of MAGIC and LST from the yml (`magic_lst_constants`); `ORM_ARRAY` holds its
surveyed telescope positions (M2 origin, x = East, y = North).

### Star photons and magnitude system

`Instrument.num_photons_from_mag` computes the star's photo-electrons as

    N = t · A · 10 · ∫ R(λ) Φ★(λ) dλ · 10^(−0.4 B)      (λ in nm, ×10 for nm→Å, A in cm²)
    Φ★ = Φ_Vega(λ) · 10^(0.4·0.03)

with R the full response (atmosphere × mirror × QE × funnel × camera × optical filter, if any), times the halo
transmission (MAGIC 0.70, LST 1.00; star light only, the diffuse NSB is not scaled), and Φ_Vega the
CALSPEC spectrum `alpha_lyr_stis_011.fits` in photons. Magnitudes are **Johnson B, Vega system** (Vega has B = 0.03),
whatever the optical filter; the no-filter and SII responses both lie inside Johnson B. The AB system (flat f_ν) is not
used: B_AB − B_Vega ≈ −0.15 mag and the reference shape differs (AB/Vega photons = 1.13 with no filter, 0.84 with SII).
Pass `temperature_K` (to `num_photons_from_mag`, `noise_budget`, ...) for a blackbody star normalised to the same
Bessell B photon count instead of Vega colours.

B = 0 star at airmass 1 (La Palma), effective Φ0 in ph cm⁻² s⁻¹ Å⁻¹ (halo factor excluded):

| Telescope | Filter | photo-electrons / s | Φ0 |
|-----------|--------|--------------------:|---:|
| MAGIC | none | 5.28·10¹¹ | 1144 |
| MAGIC | `MAGIC_SII` | 8.99·10¹⁰ | 1552 |
| LST | none | 1.60·10¹² | 1144 |
| LST | `MAGIC_SII` | 2.73·10¹¹ | 1552 |

Bundled data (`kbo_occultation/data/`): `optical_filters/` (MAGIC QE / SII / narrow,
Gaia, SDSS *ugriz*, Johnson `bessell_B`), `Vega_spectrum.txt` and `alpha_lyr_*.fits`
(`alpha_lyr_stis_011.fits` is the CALSPEC Vega spectrum used for the star photon counts), and
`iact_reference_values/` (atmospheric transmission, NSB spectra, telescope
reflectivity / QE curves).

---

## Other examples

[examples/studies/2025_12_16/](examples/studies/2025_12_16/) keeps the noise studies
of the first night (MAGIC-2 only) that led to the current corrections: real-noise
PSDs and noise vs bin size, high-pass filtering and its signal safety, baseline
fits, DC combination and DC-based noise removal. They are kept for reference; only
their imports are maintained.

---

## Running the tests

```bash
pytest            # runs tests/unit (see pyproject.toml)
```

---

## Known limitations & TODOs

See [PATCH_NOTES.md](PATCH_NOTES.md) for the history of fixes.

- **MAGIC optics** in `Instrument` reuse the LST QE / reflectivity curves, rescaled to the
  MAGIC-LST.yml values (reflectivity at 400 nm, QE at the SII centre), so MAGIC and LST have the
  same lightcurve shape and differ in area, QE, reflectivity scale and the halo factor.
- **Per-frame noise floor**: `noise_budget` includes the variance-estimator floor
  √(2k/N) (k = 2.27, N = 2¹⁸ → 0.42 % per frame, MAGIC and LST, averaging down with the
  number of frames per bin; scaled by the level ratio (S+B+P)/S, or by 1/`star_fraction` when the measured
  star fraction is passed) and an optional red-noise term `red_noise_rms` (default 0,
  not reduced by binning or by combining telescopes). `scint_coeff` defaults to 1.5.

---

## Acknowledgements

This work is part of the project CNS2023-144780 (Consolidación Investigadora 2023),
funded by MICIU/AEI/10.13039/501100011033 and by the European Union
NextGenerationEU/PRTR.

---

## Citation & license

If you use this software in a publication, please cite the authors
(E. do Souto Espiñeira, T. Hassan, V. Pascual) and the underlying occultation-survey
formalism referenced in `analysis/upper_limits.py` (Nihei et al. 2007; Zhang et al.
2008, 2013).

Released under the **MIT License**; see [LICENSE](LICENSE).
