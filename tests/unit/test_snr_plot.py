from types import SimpleNamespace

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from kbo_occultation.analysis.snr import plot_snr_vs_magnitude


def fake(telescopes):
    """A one-observation results table and the log stub plot_snr_vs_magnitude reads the magnitude from."""
    obs = SimpleNamespace(magnitude=lambda band: 7.0)
    log = SimpleNamespace(nights={"n1": SimpleNamespace(observations={"HD-1": obs})})
    idx = pd.MultiIndex.from_tuples([("n1", "HD-1", t, 10) for t in telescopes],
                                    names=["night", "observation", "telescope", "n_bin"])
    return pd.DataFrame({"bin_ms": 5.24288, "peak_comb": 100.0, "theo_obs_B": 300.0}, index=idx), log


def legend_labels(fig):
    return [t.get_text() for t in fig.legends[0].get_texts()]


def test_default_draws_one_theory_line_per_telescope_type():
    results, log = fake(["MAGIC-1", "MAGIC-2"])
    fig = plot_snr_vs_magnitude(results, log, 10, "peak_comb")
    assert len(fig.axes[0].lines) == 1
    assert "MAGIC theory, zenith" in legend_labels(fig) and "LST-1" not in legend_labels(fig)
    plt.close(fig)


def test_variance_ks_draws_fitted_k_per_telescope_and_scalar_k_per_type():
    results, log = fake(["MAGIC-1", "MAGIC-2"])
    ks = {"fitted k": {"MAGIC-1": 2.29, "MAGIC-2": 1.85, "LST-1": 0.0}, "k = 1": 1.0, "no floor": 0.0}
    fig = plot_snr_vs_magnitude(results, log, 10, "peak_comb", variance_ks=ks)
    lines = fig.axes[0].lines
    assert len(lines) == 4                                   # LST-1 is not in the results
    labels = legend_labels(fig)
    for label in ("MAGIC-1 theory, fitted k = 2.29", "MAGIC-2 theory, fitted k = 1.85",
                  "MAGIC theory, k = 1", "MAGIC theory, no floor"):
        assert label in labels
    m1, m2, k1, none = (np.asarray(line.get_ydata()) for line in lines)
    assert np.all(none > k1) and np.all(k1 > m2) and np.all(m2 > m1)   # a larger k is a higher floor, a lower SNR
    plt.close(fig)


def test_curve_kwargs_draw_a_line_without_scintillation():
    results, log = fake(["MAGIC-2"])
    ks = {"fitted k": {"MAGIC-2": 1.85}, "no scintillation, fitted k": {"MAGIC-2": 1.85}}
    fig = plot_snr_vs_magnitude(results, log, 10, "peak_comb", variance_ks=ks,
                                curve_kwargs={"no scintillation, fitted k": {"scintillation": False}})
    fitted, no_scint = (np.asarray(line.get_ydata()) for line in fig.axes[0].lines)
    assert "MAGIC-2 theory, no scintillation, fitted k = 1.85" in legend_labels(fig)
    assert np.all(no_scint > fitted)
    plt.close(fig)
