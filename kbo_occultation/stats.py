# kbo_occultation/stats.py
"""
Small statistics helpers shared by the observations and analysis
subpackages.
"""

import numpy as np

_np_trapz = getattr(np, "trapezoid", None) or np.trapz   # np.trapz is removed in NumPy 2.0


def trapz(y, x) -> float:
    """Trapezoidal integral of y(x) (1-D), as a float; works on NumPy 1 and 2."""
    return float(_np_trapz(y, x))


def robust_sigma(x: np.ndarray) -> float:
    """
    MAD-based noise sigma, robust to a brief injected/real dip (or a
    handful of outliers) not biasing the estimate the way a plain
    ``std`` would over a long series with a short event.
    """
    x = np.asarray(x)
    return float(1.4826 * np.median(np.abs(x - np.median(x))))
