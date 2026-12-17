"""
Scan of the coincidence window: which window tau maximises the k-of-3 efficiency at a fixed false-alarm rate?

Reprocesses existing outputs only (no new search, no new injection):

* the real-data candidate lists (``outputs/noise_removal/real_candidates.csv``): the single-telescope rate curves
  (``min_size.rate_curves``) give the common per-telescope threshold at a false-alarm rate through the
  independent-stream formula (``min_size.coincidence_threshold``, the pipeline's threshold), and time slides of the
  same lists measure the accidental rate directly;
* the array injections of the min-size calibration (``outputs/min_size/calibration/trials``, sf_mode "measured")
  give the efficiency at that threshold.

For every window tau (the *total* window: shadow travel time + timing allowance; the pipeline uses
148.3 m / 25.07 km/s + 75 ms = 80.9 ms) two matchings are compared:

* ``span=none``: the pipeline's ``coincidence.match_coincidences`` (single linkage, gap < tau, no span cut);
* ``span=tau``: the same plus ``max_pairwise_dt_s = tau`` (the members of an event must lie within tau of each other;
  a cluster that spans more is dropped whole, as ``_cluster_to_event`` does).

An injection counts as detected when an event of >= k telescopes lies within ``--assoc-s`` of the injection time.
That association window is the same for every tau, so that only the coincidence itself changes (the pipeline's
``measured_efficiency`` uses tau there too). ``eff_fixed_thr`` is the efficiency at the threshold of the current
window: the loss from the window alone, without the threshold change.

Usage:
    python examples/studies/coincidence_window_scan.py [--corrections whitened raw butter_1] [--shifts 1000]
"""
import argparse
import glob
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", module="astropy")

from kbo_occultation.analysis import min_size as ms                                     # noqa: E402
from kbo_occultation.analysis.coincidence import TelescopeSearchResult, match_coincidences  # noqa: E402
from kbo_occultation.analysis.matched_filter import Candidate                            # noqa: E402
from kbo_occultation.observations.log import load_observation_log                       # noqa: E402

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--nights", nargs="*", default=["2026-03-08", "2026-08-19"])
ap.add_argument("--corrections", nargs="*", default=["whitened", "raw", "butter_1"])
ap.add_argument("--candidates", default=os.path.join("outputs", "noise_removal", "real_candidates.csv"))
ap.add_argument("--trials-dir", default=os.path.join("outputs", "min_size", "calibration", "trials"))
ap.add_argument("--windows-ms", nargs="*", type=float,
                default=[8, 10, 15, 20, 25, 30, 40, 50, 60, 70, 100, 125, 150, 200, 300, 405],
                help="total windows tau [ms]; the pipeline's (80.9 ms) is always added")
ap.add_argument("--fars", nargs="*", type=float, default=[1.0, 0.1], help="false alarms per hour")
ap.add_argument("--k", nargs="*", type=int, default=[2, 3], help="telescopes in coincidence")
ap.add_argument("--assoc-s", type=float, default=0.2, help="event <-> injection association window")
ap.add_argument("--shifts", type=int, default=1000, help="time slides per run (0: none)")
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--out", default=os.path.join("outputs", "studies", "coincidence_window"))
args = ap.parse_args()

OUT = args.out
os.makedirs(OUT, exist_ok=True)
BASE_TAU = ms.MinSizeConfig().tolerance_s()          # the pipeline's window, 80.9 ms
TAUS = sorted({round(w / 1e3, 6) for w in args.windows_ms} | {round(BASE_TAU, 6)})
SPANS = ("none", "tau")
log = load_observation_log()
t_start = time.time()


def say(msg):
    print(f"[{time.time() - t_start:6.1f} s] {msg}", flush=True)


# ───────────────────────────── fast matching (checked against the package) ──────────────────────────────

def events(t, ch, s, tau, span_cut, k):
    """
    (time, n_tel, min_snr) of the events of ``coincidence.match_coincidences`` (single linkage with gap < tau, best
    candidate per channel, >= k channels, optional span cut ``span_cut``) on arrays sorted by time.
    """
    out = []
    if len(t) == 0:
        return out
    starts = np.concatenate([[0], np.flatnonzero(np.diff(t) >= tau) + 1, [len(t)]])
    for a, b in zip(starts[:-1], starts[1:]):
        if b - a < k:
            continue
        best = {}
        for i in range(a, b):
            if ch[i] not in best or s[i] > s[best[ch[i]]]:
                best[ch[i]] = i
        if len(best) < k:
            continue
        idx = np.fromiter(best.values(), int)
        if span_cut is not None and t[idx].max() - t[idx].min() > span_cut:
            continue
        w = s[idx]
        out.append((float(np.sum(w * t[idx]) / np.sum(w)), len(idx), float(w.min())))
    return out


def package_events(t, ch, s, tau, span_cut, k):
    res = [TelescopeSearchResult(c, c, [Candidate(time_s=float(ti), snr=float(si), chi2_reduced=1.0)
                                        for ti, si, ci in zip(t, s, ch) if ci == c], 0.0, 0.0)
           for c in sorted(set(ch))]
    return sorted((e.time_s, e.n_tel, min(m.snr for m in e.members.values()))
                  for e in match_coincidences(res, tau, min_ntel=k, max_pairwise_dt_s=span_cut))


def check_matching(rng, n_checks=3000):
    """The fast matching gives the package's events on random candidate lists (ties excluded)."""
    for _ in range(n_checks):
        n = rng.integers(0, 12)
        t = np.sort(rng.uniform(0.0, rng.choice([0.2, 1.0, 5.0]), n))
        ch = rng.choice(list("ABC"), n)
        s = rng.uniform(3.0, 9.0, n)
        tau = float(rng.choice([0.01, 0.08, 0.4]))
        for span in (None, tau):
            for k in (2, 3):
                a = sorted(events(t, ch, s, tau, span, k))
                b = package_events(t, ch, s, tau, span, k)
                if len(a) != len(b) or not np.allclose(np.array(a, float).reshape(-1, 3),
                                                       np.array(b, float).reshape(-1, 3)):
                    sys.exit(f"fast matching differs from match_coincidences: {a} vs {b}")


check_matching(np.random.default_rng(1))
say("fast matching agrees with coincidence.match_coincidences")


# ───────────────────────────── runs with three telescopes ──────────────────────────────

runs = []                       # (night, obs, live window (a, b) in unix s)
for night in log.select(args.nights):
    if len(night.channels) < 3:
        continue
    for obs in night.stars.values():
        if not obs.has_cache:
            continue
        t0, t1 = obs.time_span()
        a, b = (t0 + obs.good_time[0], t0 + obs.good_time[1]) if obs.good_time else (t0, t1)
        runs.append((night, obs, (a, b)))
say(f"{len(runs)} three-telescope runs, {sum(b - a for *_, (a, b) in runs) / 3600:.3f} h of array live time")

cand_df = pd.read_csv(args.candidates)


def slide_min_snrs(sub, live, tau, span_cut, k, rng_seed):
    """Weakest-member SNRs of the accidental events of ``args.shifts`` time slides of one run (span of the pipeline)."""
    a, b = live
    T = b - a
    min_shift = max(5.0, 3.0 * tau)
    rng = np.random.default_rng(rng_seed)
    chans = sorted(set(sub["channel"]))
    per = {c: (sub.loc[sub["channel"] == c, "time_s"].to_numpy() - a, sub.loc[sub["channel"] == c, "snr"].to_numpy())
           for c in chans}
    from kbo_occultation.analysis.coincidence import _slide_offsets
    mins = []
    for _ in range(args.shifts):
        off = _slide_offsets(3, T, min_shift, rng)
        t = np.concatenate([(per[c][0] + o) % T for c, o in zip(chans, off)])
        s = np.concatenate([per[c][1] for c in chans])
        ch = np.concatenate([[c] * len(per[c][0]) for c in chans])
        order = np.argsort(t, kind="stable")
        mins.extend(e[2] for e in events(t[order], ch[order], s[order], tau, span_cut, k))
    return np.asarray(mins, float), args.shifts * T / 3600.0


def zero_lag_min_snrs(sub, tau, span_cut, k):
    order = np.argsort(sub["time_s"].to_numpy(), kind="stable")
    t, ch, s = (sub[c].to_numpy()[order] for c in ("time_s", "channel", "snr"))
    return np.asarray([e[2] for e in events(t, ch, s, tau, span_cut, k)], float)


# ───────────────────────────── injections ──────────────────────────────

def load_injections(corr):
    trials, cands = [], []
    for night, obs, _ in runs:
        stem = os.path.join(args.trials_dir, f"{night.name}_{obs.name}_{corr}_measured")
        if not os.path.exists(stem + "_trials.csv"):
            say(f"  missing {stem}_trials.csv")
            continue
        trials.append(pd.read_csv(stem + "_trials.csv"))
        if os.path.getsize(stem + "_cands.csv") > 1:
            cands.append(pd.read_csv(stem + "_cands.csv"))
    trials, cands = pd.concat(trials, ignore_index=True), pd.concat(cands, ignore_index=True)
    key = ["night", "observation", "radius_m", "trial"]
    t0 = trials.groupby(key)["t0_s"].mean()
    groups = {k: (g["time_s"].to_numpy(), g["channel"].to_numpy(), g["snr"].to_numpy())
              for k, g in cands.sort_values("time_s", kind="stable").groupby(key)}
    empty = (np.zeros(0), np.zeros(0, dtype=object), np.zeros(0))
    return [(k[2], t0[k], *groups.get(k, empty)) for k in t0.index]


def detected(inj, s, tau, span_cut, k):
    """Boolean per injection: an event of >= k telescopes (candidates >= s) within assoc_s of the injection time."""
    out = np.zeros(len(inj), bool)
    for i, (_, t0, t, ch, snr) in enumerate(inj):
        m = snr >= s
        if m.sum() < k:
            continue
        out[i] = any(abs(e[0] - t0) <= args.assoc_s for e in events(t[m], ch[m], snr[m], tau, span_cut, k))
    return out


def r50(radii, eff):
    """Radius of 50 % efficiency, log-R interpolated at the first upward crossing (nan if none)."""
    r, e = np.asarray(radii, float), np.asarray(eff, float)
    for j in range(1, len(r)):
        if e[j - 1] < 0.5 <= e[j]:
            x = np.interp(0.5, [e[j - 1], e[j]], np.log([r[j - 1], r[j]]))
            return float(np.exp(x))
    return 0.0 if len(e) and e[0] >= 0.5 else np.nan


# ───────────────────────────── the scan ──────────────────────────────

rows, eff_rows = [], []
for corr in args.corrections:
    name = ms.csv_method_name(corr)
    curves = ms.rate_curves(args.candidates, log, name, args.nights)
    inj = load_injections(corr)
    radii = sorted({x[0] for x in inj})
    rad_of = np.array([x[0] for x in inj])
    sub_by_run = {(n.name, o.name): cand_df[(cand_df["method"] == name) & (cand_df["night"] == n.name)
                                            & (cand_df["observation"] == o.name)] for n, o, _ in runs}
    say(f"{corr}: {len(inj)} injections ({len(radii)} radii), "
        f"{sum(len(v) for v in sub_by_run.values())} real candidates on the three-telescope runs")
    for k in args.k:
        for tau in TAUS:
            for span in SPANS:
                span_cut = tau if span == "tau" else None
                # accidental rate: time slides and zero lag, events counted at their weakest member
                # (the same slides serve every FAR)
                slide, hours, zero = [], 0.0, []
                if args.shifts:
                    for j, (n, o, live) in enumerate(runs):
                        sub = sub_by_run[(n.name, o.name)]
                        m, h = slide_min_snrs(sub, live, tau, span_cut, k, [args.seed, j])
                        slide.append(m)
                        hours += h
                        zero.append(zero_lag_min_snrs(sub, tau, span_cut, k))
                    slide, zero = np.concatenate(slide), np.concatenate(zero)
                for far in args.fars:
                    s_base, _ = ms.coincidence_threshold(curves, BASE_TAU, far, k)
                    s_an, s_ext = ms.coincidence_threshold(curves, tau, far, k)
                    grid = np.arange(3.0, 15.0001, 0.05)
                    slide_rate = np.array([(slide >= g).sum() / hours for g in grid]) if args.shifts else None
                    ok = grid[slide_rate <= far] if args.shifts else np.zeros(0)
                    s_slide = float(ok.min()) if len(ok) else np.nan
                    det = detected(inj, s_an, tau, span_cut, k)
                    det_fixed = detected(inj, s_base, tau, span_cut, k)
                    eff = [det[rad_of == r].mean() for r in radii]
                    eff_fixed = [det_fixed[rad_of == r].mean() for r in radii]
                    rows.append(dict(
                        correction=corr, k=k, far_per_hr=far, tau_ms=tau * 1e3, span=span,
                        threshold=s_an, thr_extrapolated=s_ext,
                        slide_rate_at_thr=float((slide >= s_an).sum() / hours) if args.shifts else np.nan,
                        slide_events_at_thr=int((slide >= s_an).sum()) if args.shifts else -1,
                        slide_hours=hours, timeslide_threshold=s_slide,
                        zero_lag_at_thr=int((zero >= s_an).sum()) if args.shifts else -1,
                        R50_m=r50(radii, eff), R50_fixed_thr_m=r50(radii, eff_fixed),
                        n_detected=int(det.sum()), n_detected_fixed_thr=int(det_fixed.sum()), n_inj=len(inj),
                        det_mask=det))
                    eff_rows.extend(dict(correction=corr, k=k, far_per_hr=far, tau_ms=tau * 1e3, span=span,
                                         radius_m=r, threshold=s_an, eff=e, eff_fixed_thr=ef,
                                         n=int((rad_of == r).sum()))
                                    for r, e, ef in zip(radii, eff, eff_fixed))
        say(f"  {corr} k={k}: done")

# paired comparison with the pipeline's window (same injections): gained / lost detections
res = pd.DataFrame(rows)
base = {(r.correction, r.k, r.far_per_hr): r.det_mask for r in res.itertuples()
        if abs(r.tau_ms - BASE_TAU * 1e3) < 1e-2 and r.span == "none"}
res["gained_vs_pipeline"] = [int((r.det_mask & ~base[(r.correction, r.k, r.far_per_hr)]).sum()) for r in res.itertuples()]
res["lost_vs_pipeline"] = [int((~r.det_mask & base[(r.correction, r.k, r.far_per_hr)]).sum()) for r in res.itertuples()]
res = res.drop(columns="det_mask")
res.to_csv(os.path.join(OUT, "scan.csv"), index=False)
pd.DataFrame(eff_rows).to_csv(os.path.join(OUT, "efficiency.csv"), index=False)
say(f"wrote {OUT}/scan.csv and efficiency.csv")

pd.set_option("display.width", 250)
cols = ["tau_ms", "span", "threshold", "timeslide_threshold", "slide_rate_at_thr", "zero_lag_at_thr", "R50_m",
        "R50_fixed_thr_m", "n_detected", "gained_vs_pipeline", "lost_vs_pipeline"]
for (corr, k, far), g in res.groupby(["correction", "k", "far_per_hr"], sort=False):
    print(f"\n== {corr}, {k} of 3, {far:g} / h  ({g.n_inj.iloc[0]} injections; pipeline window {BASE_TAU * 1e3:.1f} ms)")
    print(g[cols].round(3).to_string(index=False))
