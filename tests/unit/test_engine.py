import numpy as np

from kbo_occultation.config import BandpassConfig, GridConfig, KBOConfig, NumericalConfig, StarConfig
from kbo_occultation.simulation.engine import OccultationEngine, apply_stellar_disk_2d
from kbo_occultation.simulation.physics import AU_m, mas_to_rad
from kbo_occultation.stats import trapz

STAR_MAS = 0.02
D_AU = 39.0


def engine(b_max=2000.0):
    grid = GridConfig(8000.0, 1600)
    r_star = STAR_MAS * mas_to_rad * D_AU * AU_m
    r_max = 1.2 * np.hypot(grid.x_max_m + r_star, r_star + b_max)
    return OccultationEngine(StarConfig(10000.0, STAR_MAS), BandpassConfig(320.0, 450.0, 8), grid,
                             NumericalConfig(n_r_grid=4000, n_star_side=32, n_threads=1), r_max_m=r_max)


def exact_disk_average(rho, r_grid, intensity_radial, a):
    """Uniform disk of radius a centred at distance rho: the arc of each circle r inside it, 2 r theta(r)."""
    rr = np.linspace(max(rho - a, 0.0), rho + a, 4001)
    if rho > 0:
        theta = np.arccos(np.clip((rr ** 2 + rho ** 2 - a ** 2) / (2.0 * rr * rho + 1e-300), -1.0, 1.0))
    else:
        theta = np.where(rr <= a, np.pi, 0.0)
    w = 2.0 * rr * theta
    return trapz(np.interp(rr, r_grid, intensity_radial) * w, rr) / trapz(w, rr)


def test_impact_parameter_lookup_is_as_accurate_as_the_2d_disk_convolution():
    # The disk average of a radial pattern is radial: I(x, b) = J(sqrt(x^2 + b^2)). Both the lookup and
    # the direct 2D convolution carry the sampling error of the n_star_side grid; the lookup must not add to it.
    eng = engine()
    D = D_AU * AU_m
    r_star = STAR_MAS * mas_to_rad * D
    intensity_radial = np.tensordot(eng.weights, eng._get_fresnel_profiles(150.0, D), axes=(0, 0))
    for b in (0.0, 400.0, 1500.0):
        x, got = eng.compute(KBOConfig(150.0, D_AU, b), STAR_MAS)
        sel = slice(None, None, 20)
        exact = np.array([exact_disk_average(np.hypot(xi, b), eng.r_grid_m, intensity_radial, r_star)
                          for xi in x[sel]])
        direct = apply_stellar_disk_2d(x[sel], intensity_radial, eng.r_grid_m, r_star, b, 32)
        err_lookup = np.max(np.abs(got[sel] - exact))
        assert err_lookup < 1e-3
        assert err_lookup <= 1.1 * np.max(np.abs(direct - exact))


def test_disk_profile_is_computed_once_per_radius_and_star():
    eng = engine()
    for b in (0.0, 500.0, 1000.0):
        eng.compute(KBOConfig(150.0, D_AU, b), STAR_MAS)
    assert len(eng._disk_cache) == 1
    eng.compute(KBOConfig(150.0, D_AU, 0.0), 1.5 * STAR_MAS)
    assert len(eng._disk_cache) == 2
    eng.set_response(lambda lam: np.ones_like(lam))     # new weights: J must be rebuilt
    assert eng._disk_cache == {}


def _fresnel_quadrature(r, rho):
    from scipy.integrate import quad
    from scipy.special import jv

    def part(t, use_cos):
        return t * jv(0, np.pi * t * r) * (np.cos if use_cos else np.sin)(np.pi * t * t / 2)
    re = quad(part, 0, rho, args=(True,), limit=4000, epsabs=1e-12)[0]
    im = quad(part, 0, rho, args=(False,), limit=4000, epsabs=1e-12)[0]
    return abs(1 - (-1j * np.exp(1j * np.pi * r * r / 2) * np.pi * (re + 1j * im))) ** 2


def test_lommel_intensity_is_exact_and_continuous_across_the_shadow_edge():
    from kbo_occultation.simulation.physics import fresnel_point_intensity

    for rho in (1.0, 8.0):                    # 8 Fresnel units needs more than the default 40 terms
        r = rho * np.array([0.0, 0.5, 0.999, 1.0, 1.001, 1.5, 3.0])
        exact = np.array([_fresnel_quadrature(x, rho) for x in r])
        assert np.max(np.abs(fresnel_point_intensity(r, rho) - exact)) < 1e-8
    r = 1.5 * np.linspace(1 - 3e-3, 1 + 3e-3, 61)
    assert np.max(np.abs(np.diff(fresnel_point_intensity(r, 1.5)))) < 2e-5      # no step at r = rho
