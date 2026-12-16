# examples/studies/refresh_good_time.py
"""
Refresh everything that depends on the good-time windows of observation_log.yaml.

The noise profiles, the trial caches and the real-candidate list are named by night only, so editing a
``good_time`` is not noticed by them. This script, in order:

  1. copies the plots (.png / .pdf) that are about to be replaced to
     ``outputs/good_time_snapshots/<date_time>/`` (with the old good-time windows and the log diff in MANIFEST.txt);
  2. deletes the stale caches (trial CSVs) of the selected stages;
  3. measures the noise profiles again;
  4. re-runs what used them: real candidates, array calibration (and patches ``SNR_CALIBRATION`` in
     analysis/min_size.py), R50 tables, the catalogue stars, the SNR and mimic CLI runs and the notebooks
     (executed in place).

Only plots are saved: CSVs, profiles and trial caches are overwritten without a copy.
Takes hours (the catalogue run and the synthetic notebooks dominate).

Usage:
    python examples/studies/refresh_good_time.py --dry-run
    python examples/studies/refresh_good_time.py [--only STAGE ...] [--skip STAGE ...] [--from STAGE]
        [--with STAGE ...] [--keep-going] [--candidates-only] [--no-check-numerics]
        [--no-patch-calibration] [--yes]
"""
import argparse
import csv
import datetime as dt
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, List, Optional

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "outputs"
NB = ROOT / "notebooks"
NB_OUT = OUT / "notebooks"
MIN_SIZE_PY = ROOT / "kbo_occultation" / "analysis" / "min_size.py"
PLOT_SUFFIXES = {".png", ".pdf"}

NIGHTS = ["2025-12-16", "2026-03-08", "2026-08-19"]
# profile files and the nights each holds (the names the scripts and notebooks look for)
PROFILE_FILES = {
    OUT / "min_size" / "profiles_2025-12-16.npz": ["2025-12-16"],
    OUT / "min_size" / "profiles_2026-03-08_2026-08-19.npz": ["2026-03-08", "2026-08-19"],
    OUT / "min_size" / "profiles_2025-12-16_2026-03-08_2026-08-19.npz": NIGHTS,
}


@dataclass
class Stage:
    name: str
    what: str
    snapshot: List[tuple] = field(default_factory=list)   # (directory, recursive)
    delete: List[Path] = field(default_factory=list)
    command: Optional[Callable[[argparse.Namespace], List[str]]] = None
    cwd: Path = ROOT
    action: Optional[Callable[[argparse.Namespace, Callable[[str], None]], None]] = None
    optional: bool = False


def py(script, *args):
    return lambda a: [sys.executable, str(ROOT / "examples" / "studies" / script), *args]


def cli(*args):
    return lambda a: [sys.executable, "-m", "kbo_occultation.cli", *args]


def notebook(name):
    return lambda a: [sys.executable, "-m", "jupyter", "nbconvert", "--to", "notebook", "--execute", "--inplace",
                      "--ExecutePreprocessor.timeout=-1", f"{name}.ipynb"]


def nb_stage(stage, name, out_dir, *, trials=False, snapshot_cwd=False, note=None):
    snap = [(NB, False)] if snapshot_cwd else [(NB_OUT / out_dir, True)]
    return Stage(stage, f"notebooks/{name}.ipynb, executed in place" + (f" ({note})" if note else ""), snap,
                 [NB_OUT / out_dir / "trials"] if trials else [], notebook(name), cwd=NB)


# ───────────────────────────── stage actions ────────────────────────────────

def measure_profiles(args, say):
    """All profiles once (blocks included), then the three files; each is replaced only when the measurement is done."""
    from kbo_occultation.analysis import min_size as ms
    from kbo_occultation.observations.log import load_observation_log

    log = load_observation_log()
    profiles = ms.measure_noise_profiles(log, NIGHTS, ms.MinSizeConfig(), blocks=True, progress=say)
    for path, nights in PROFILE_FILES.items():
        part = [p for p in profiles if p.night in nights]
        if not part:
            raise SystemExit(f"no profile of {nights} was measured; {path.name} left as it is")
        tmp = path.with_name(path.stem + ".tmp.npz")
        ms.save_profiles(part, str(tmp))
        os.replace(tmp, path)
        say(f"{path.relative_to(ROOT)}: {len(part)} profiles")


_CAL_RE = re.compile(r"^SNR_CALIBRATION: Dict\[str, Tuple\[float, float\]\] = \{.*?\}\n", re.S | re.M)
_CAL_NOTE_RE = re.compile(r"^# SNR_CALIBRATION refreshed .*\n", re.M)


def patch_calibration(args, say):
    """Rewrite SNR_CALIBRATION in min_size.py from calibration/snr_calibration.csv (what the script prints)."""
    src = OUT / "min_size" / "calibration" / "snr_calibration.csv"
    with open(src, newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["sf_mode"] == "measured" and r["kind"] == "all"]
    new = {}
    for r in rows:
        scale, scatter = float(r["scale"]), float(r["scatter"])
        scatter = scatter if scatter == scatter and scatter > 0 else 1.0     # as min_size_calibration.py
        new[r["correction"]] = (round(scale, 3), round(scatter, 3))
    if not new:
        raise SystemExit(f"no 'measured / all' rows in {src}")
    text = MIN_SIZE_PY.read_text()
    m = _CAL_RE.search(text)
    if not m:
        raise SystemExit("SNR_CALIBRATION literal not found in min_size.py")
    old = eval(m.group(0).split("=", 1)[1], {})                                # a plain dict of tuples
    merged = {**old, **new}
    head = "SNR_CALIBRATION: Dict[str, Tuple[float, float]] = {"
    # wrap like the file: continuation lines aligned under the first key
    items = [f'"{k}": ({a}, {b})' for k, (a, b) in merged.items()]
    lines, cur = [], head
    for i, it in enumerate(items):
        piece = it + ("," if i < len(items) - 1 else "}")
        if len(cur) + len(piece) + 1 > 120 and cur.strip():
            lines.append(cur.rstrip())
            cur = " " * len(head) + piece + " "
        else:
            cur += piece + " "
    lines.append(cur.rstrip())
    note = f"# SNR_CALIBRATION refreshed {dt.date.today()} by examples/studies/refresh_good_time.py after good_time edits\n"
    text = _CAL_NOTE_RE.sub("", text)
    m = _CAL_RE.search(text)
    text = text[:m.start()] + note + "\n".join(lines) + "\n" + text[m.end():]
    MIN_SIZE_PY.write_text(text)
    for k in merged:
        say(f"SNR_CALIBRATION[{k!r}]: {old.get(k)} -> {merged[k]}")


STAGES = [
    Stage("profiles", "measure the noise profiles of the 3 nights again (slow: loads the light curves), replacing "
          "outputs/min_size/profiles_{2025-12-16, 2026-03-08_2026-08-19, all three}.npz", action=measure_profiles),
    Stage("candidates", "noise_removal_comparison.py: real_candidates.csv (input of the min-size scripts); its "
          "thresholds.csv / efficiency*.csv are superseded for the method ranking by the nb_noise_removal_full stage",
          [(OUT / "noise_removal", False)], command=lambda a: [
              sys.executable, str(ROOT / "examples/studies/noise_removal_comparison.py"),
              *(["--methods", "raw", "whitened", "butter_1Hz"] if a.candidates_only else [])]),
    Stage("calibration", "min_size_calibration.py 3 nights --min-channels 1 (resumable; trial cache deleted first)",
          [(OUT / "min_size" / "calibration", False)], [OUT / "min_size" / "calibration" / "trials"],
          py("min_size_calibration.py", *NIGHTS, "--min-channels", "1")),
    Stage("patch_calibration", "write the new SNR_CALIBRATION into analysis/min_size.py", action=patch_calibration),
    Stage("min_size", "min_detectable_size.py: R50, thresholds, detection width, observing time",
          [(OUT / "min_size", False)], command=lambda a: [
              sys.executable, str(ROOT / "examples/studies/min_detectable_size.py"),
              *([] if a.no_check_numerics else ["--check-numerics"])]),
    Stage("catalogue", "catalogue_min_size.py (several hours)", [(OUT / "min_size" / "catalogue", False)],
          command=py("catalogue_min_size.py")),
    Stage("snr", "kbo-night snr --plot", [(OUT / "snr", False)], command=cli("snr", "--plot")),
    Stage("mimic", "kbo-night mimic", [(OUT / "mimic" / "all", False)], command=cli("mimic")),
    nb_stage("nb_simple_lst", "simple_LST_synthetic_PSDs", "simple_LST_synthetic_PSDs"),
    nb_stage("nb_psd_flattening", "psd_flattening_comparison", None, snapshot_cwd=True),
    nb_stage("nb_noise_removal_full", "noise_removal_full_run", None, snapshot_cwd=True,
             note="full-run noise-removal ranking; ~66-73 min (N_JOBS=14 on a 20-core machine, ~870 CPU-min)"),
    nb_stage("nb_synthetic", "synthetic_upper_limits", "synthetic_upper_limits", trials=True),
    nb_stage("nb_synthetic_4lst", "synthetic_upper_limits_4LSTs", "synthetic_upper_limits_4LSTs", trials=True),
    nb_stage("nb_baseline", "baseline_study", "baseline_study"),
    nb_stage("nb_sigma", "sigma_estimator_study", "sigma_estimator"),
    nb_stage("nb_snr_theo", "snr_theo_study", None, snapshot_cwd=True),
    nb_stage("nb_snr_study", "snr_study", None, snapshot_cwd=True),         # last: reads outputs/min_size/r50_summary.csv
    Stage("synthetic_min_size", "synthetic_min_size.py with its defaults (opt-in: --with synthetic_min_size)",
          [(OUT / "min_size" / "synthetic", False)], [OUT / "min_size" / "synthetic" / "trials"],
          py("synthetic_min_size.py"), optional=True),
]
BY_NAME = {s.name: s for s in STAGES}


# ───────────────────────────── helpers ──────────────────────────────────────

def select_stages(args) -> List[Stage]:
    for n in [*(args.only or []), *(args.skip or []), *(args.with_ or []), *([args.from_] if args.from_ else [])]:
        if n not in BY_NAME:
            sys.exit(f"unknown stage {n!r}; stages: {', '.join(BY_NAME)}")
    if args.only:
        chosen = [s for s in STAGES if s.name in args.only]
    else:
        chosen = [s for s in STAGES if not s.optional or s.name in (args.with_ or [])]
    if args.from_:
        first = [s.name for s in STAGES].index(args.from_)
        chosen = [s for s in chosen if STAGES.index(s) >= first]
    return [s for s in chosen if s.name not in (args.skip or [])]


def plots_of(stages) -> List[Path]:
    found = set()
    for s in stages:
        for directory, recursive in s.snapshot:
            if directory and directory.is_dir():
                it = directory.rglob("*") if recursive else directory.glob("*")
                found.update(p for p in it if p.is_file() and p.suffix.lower() in PLOT_SUFFIXES)
    return sorted(found)


def git(*cmd) -> str:
    try:
        return subprocess.run(["git", *cmd], cwd=ROOT, capture_output=True, text=True).stdout
    except OSError:
        return "(git not available)\n"


def write_manifest(folder: Path, stages) -> None:
    from kbo_occultation.observations.log import load_observation_log

    log = load_observation_log()
    lines = [f"refresh_good_time.py, {dt.datetime.now():%Y-%m-%d %H:%M}", f"git HEAD: {git('rev-parse', 'HEAD').strip()}",
             "stages: " + ", ".join(s.name for s in stages), "", "good_time of the current log [s after the first sample]:"]
    for obs in log.all_observations():
        lines.append(f"  {obs.night}  {obs.name:<14} {obs.type:<5} {obs.good_time}")
    log_path = os.path.relpath(Path(log_file()), ROOT)
    lines += ["", f"git diff HEAD -- {log_path}:", git("diff", "HEAD", "--", log_path) or "(no uncommitted change)"]
    (folder / "MANIFEST.txt").write_text("\n".join(lines) + "\n")


def log_file() -> str:
    import kbo_occultation.observations.log as lg
    return str(Path(lg.__file__).resolve().parents[1] / "data" / "observations" / "observation_log.yaml")


def dirty_notebooks(stages) -> List[str]:
    names = [s.command(argparse.Namespace()) [-1] for s in stages if s.name.startswith("nb_")]
    status = git("status", "--porcelain", "--", "notebooks")
    return [n for n in names if any(n in line for line in status.splitlines())]


def run_command(cmd, cwd, logf, say) -> int:
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONUNBUFFERED": "1"}
    with subprocess.Popen(cmd, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) as p:
        for line in p.stdout:
            sys.stdout.write(line)
            logf.write(line)
        return p.wait()


# ───────────────────────────── main ─────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="list what would be saved, deleted and run, then exit")
    ap.add_argument("--only", nargs="+", metavar="STAGE", help="only these stages")
    ap.add_argument("--skip", nargs="+", metavar="STAGE", help="leave these stages out")
    ap.add_argument("--from", dest="from_", metavar="STAGE", help="start at this stage (to resume)")
    ap.add_argument("--with", dest="with_", nargs="+", metavar="STAGE", help="add optional stages")
    ap.add_argument("--keep-going", action="store_true", help="go on after a failed stage")
    ap.add_argument("--candidates-only", action="store_true", help="real_candidates.csv for raw / whitened / butter_1Hz only")
    ap.add_argument("--no-check-numerics", action="store_true", help="min_detectable_size.py without --check-numerics")
    ap.add_argument("--no-patch-calibration", action="store_true", help="leave SNR_CALIBRATION in min_size.py as it is")
    ap.add_argument("--yes", action="store_true", help="do not ask about notebooks with uncommitted changes")
    args = ap.parse_args()
    sys.path.insert(0, str(ROOT))
    if args.no_patch_calibration:
        args.skip = [*(args.skip or []), "patch_calibration"]

    stages = select_stages(args)
    if not stages:
        sys.exit("no stage selected")
    plots = plots_of(stages)
    deletions = [(s.name, d) for s in stages for d in s.delete if d.exists()]
    stamp = f"{dt.datetime.now():%Y-%m-%d_%H%M}"
    snap_dir = OUT / "good_time_snapshots" / stamp

    print(f"stages: {', '.join(s.name for s in stages)}")
    print(f"plots saved to {snap_dir.relative_to(ROOT)}/ : {len(plots)} files (.png/.pdf only; CSVs, profiles and "
          f"trial caches are overwritten without a copy)")
    for s in stages:
        print(f"  [{s.name}] {s.what}")
        for d in s.delete:
            print(f"      deletes {d.relative_to(ROOT)}{'' if d.exists() else ' (absent)'}")
    if args.dry_run:
        for p in plots:
            print(f"  save  {p.relative_to(ROOT)}")
        for s in stages:
            if s.command:
                print(f"  run   [{s.name}] (cwd {s.cwd.relative_to(ROOT) or '.'}) {' '.join(s.command(args))}")
        return

    dirty = dirty_notebooks(stages)
    if dirty and not args.yes:
        print("\nnotebooks with uncommitted changes (running in place replaces their outputs): " + ", ".join(dirty))
        if sys.stdin.isatty() and input("continue? [y/N] ").strip().lower() != "y":
            sys.exit("aborted")

    snap_dir.mkdir(parents=True, exist_ok=True)
    for p in plots:
        target = snap_dir / p.relative_to(ROOT)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(p, target)
    write_manifest(snap_dir, stages)
    print(f"saved {len(plots)} plots and MANIFEST.txt in {snap_dir.relative_to(ROOT)}/")

    failed = []
    with open(snap_dir / "refresh.log", "a") as logf:
        def say(msg):
            print(msg, flush=True)
            logf.write(msg + "\n")
            logf.flush()

        for s in stages:
            say(f"\n=== {s.name}  {dt.datetime.now():%H:%M:%S}")
            for d in s.delete:
                if d.exists():
                    shutil.rmtree(d)
                    say(f"deleted {d.relative_to(ROOT)}")
            try:
                if s.action:
                    s.action(args, say)
                    rc = 0
                else:
                    rc = run_command(s.command(args), s.cwd, logf, say)
            except SystemExit as e:
                rc = e.code if isinstance(e.code, int) else (0 if e.code is None else 1)
                if rc:
                    say(f"{s.name}: {e.code}")
            except Exception as e:                       # noqa: BLE001  a stage failing must be reported, not hidden
                rc = 1
                say(f"{s.name}: {type(e).__name__}: {e}")
            say(f"=== {s.name} {'done' if rc == 0 else f'FAILED (exit {rc})'}  {dt.datetime.now():%H:%M:%S}")
            if rc != 0:
                failed.append(s.name)
                if not args.keep_going:
                    say(f"stopped; fix it and resume with: --from {s.name}")
                    break
    if failed:
        sys.exit(f"failed: {', '.join(failed)}")
    print(f"\nall stages done; the old plots are in {snap_dir.relative_to(ROOT)}/")


if __name__ == "__main__":
    main()
