# kbo_occultation/analysis/rates.py
"""
KBO occultation *event-rate* equations (Bickerton, Welch & Kavelaars 2009).

These are ported verbatim (physics-wise) from Víctor Pascual's exploratory
notebook ``tests/diffraction_pattern_expected_reduced.ipynb`` (where they were
named ``mu``/``velocity``/``surf_density``/``two_b``/``D_average``), cleaned up
and given consistent astropy-units handling.

They answer a different question from ``upper_limits.py``: given an assumed
sky surface density of KBOs, how *often* does a star get occulted, and hence
how long must you observe to expect one event. ``upper_limits.py`` is the
inverse (what density upper limit a null result implies for a given exposure).

The diffraction-aware shadow width H(r) (BWK09 eq. 12-13, the Airy-ring width of
Nihei et al. 2007) is NOT reimplemented
here; it is delegated to :func:`kbo_occultation.upper_limits.effective_shadow_width_m`
so there is a single source of truth. ``effective_shadow_width`` below is a
thin astropy-units wrapper around it.

References
----------
Bickerton, S. J., Welch, D. L., & Kavelaars, J. J. (2009), AJ 137, 4270 --
"Kuiper Belt Object Occultations: Expected Rates, False Positives, and Survey
Design" (arXiv:0902.3457; BWK09). Equation numbers in the docstrings refer to
that paper. The size variables D_0, D_k are *diameters* in km.
Nihei, T. C., et al. (2007), AJ 134, 1596 -- source of the shadow width.
"""

import numpy as np
from astropy import units as u
from astropy import constants as const

from .upper_limits import effective_shadow_width_m

# Size-distribution constants (BWK09 eq. 11, after Gladman et al. 2001 eqs. 12-13).
# Q_1 was 3.2e7 here and in Víctor's notebook / kbo_occultation_rates: BWK09 prints 3.2e8.
Q_1 = 3.2e8        # normalisation of the cumulative surface density [deg^-2]
Q_L = 4.8          # large-object power-law slope
D_BREAK = 90 * u.km  # break diameter: radius 45 km (Fuentes, George & Holman 2009)


def _as_quantity(value, unit, name):
    """Accept a plain number (assumed already in `unit`) or a Quantity."""
    if isinstance(value, u.Quantity):
        if not value.unit.is_equivalent(unit):
            raise ValueError(f"Unexpected unit for {name}: {value.unit} (want {unit}).")
        return value
    return value * unit


def event_rate(shadow_width, velocity, surface_density, distance):
    """
    Occultation event rate for a single monitored star (BWK09 eq. 8):

        mu = 2b * v * Sigma * (180 deg / pi / d)^2

    Parameters
    ----------
    shadow_width : Quantity [length]
        Effective shadow width 2b = H(r) (see :func:`effective_shadow_width`).
    velocity : Quantity [length/time]
        KBO shadow velocity across the observer (see :func:`kbo_velocity`, or
        ``kinematics.shadow_velocity_opposition``).
    surface_density : Quantity [1/deg^2]
        Sky surface density of KBOs of the relevant size (see
        :func:`surface_density`).
    distance : Quantity [length]
        Distance to the KBO.

    Returns
    -------
    Quantity [1/s]
        Expected occultation rate per star. The inverse, ``1 / mu``, is the
        mean observing time for one expected event (the y-axis of the
        "observing time vs KBO size" plot).
    """
    shadow_width = _as_quantity(shadow_width, u.m, "shadow width")
    velocity = _as_quantity(velocity, u.m / u.s, "velocity")
    surface_density = _as_quantity(surface_density, 1 / u.deg**2, "surface density")
    distance = _as_quantity(distance, u.m, "KBO distance")

    rate = shadow_width * velocity * surface_density * (180 * u.deg / np.pi / distance) ** 2
    return rate.to(1 / u.s)


def kbo_velocity(r_earth, r_kbo, elongation):
    """
    Transverse (shadow) velocity of a KBO on a circular orbit, as projected
    onto the observer, as a function of solar elongation (BWK09 eq. 10):

        v = sqrt(G M_sun / r_earth) *
            [ sqrt( (r_e/r_k) * (1 - (r_e/r_k)^2 sin^2 e) ) + cos(e) ]

    At opposition (elongation = 180 deg) this is the maximum retrograde
    (Earth-reflex-dominated) shadow speed, ~25 km/s near 40 AU. The bracket is
    negative there (the motion is retrograde); the speed |v| is returned, as
    ``kinematics.shadow_velocity_opposition`` and ``event_rate`` expect.

    Parameters
    ----------
    r_earth, r_kbo : Quantity [length]
        Orbital radii of Earth and the KBO.
    elongation : Quantity [angle]
        Solar elongation of the field.

    Returns
    -------
    Quantity [m/s], >= 0
    """
    r_earth = _as_quantity(r_earth, u.m, "Earth orbital radius")
    r_kbo = _as_quantity(r_kbo, u.m, "KBO orbital radius")
    elongation = _as_quantity(elongation, u.deg, "elongation")

    prefactor = (const.G * const.M_sun / r_earth) ** 0.5
    ratio = r_earth / r_kbo
    factor = (ratio * (1 - ratio**2 * np.sin(elongation) ** 2)) ** 0.5 + np.cos(elongation)
    return np.abs(prefactor * factor).to(u.m / u.s)


def surface_density(diameter_break, diameter, q_s):
    """
    Cumulative sky surface density of KBOs at diameter `diameter`
    (BWK09 eq. 11):

        Sigma = Q_1 * (D_break[km])^(q_s - q_L) * (D[km])^(1 - q_s)   [deg^-2]

    with Q_1 = 3.2e8, q_L = 4.8 (module constants).

    Parameters
    ----------
    diameter_break : Quantity [length]
        Break diameter D_k (``D_BREAK`` = 90 km here; BWK09's Fig. 4 uses 50 km).
    diameter : Quantity [length]
        Diameter(s) at which to evaluate the density (D_0 in the notebook).
    q_s : float
        Small-object power-law slope of the size distribution.

    Returns
    -------
    Quantity [1/deg^2]
    """
    q_s = float(q_s.value if isinstance(q_s, u.Quantity) else q_s)
    diameter_break = _as_quantity(diameter_break, u.m, "break diameter")
    diameter = _as_quantity(diameter, u.m, "diameter")

    sigma = (Q_1
             * diameter_break.to(u.km).value ** (q_s - Q_L)
             * diameter.to(u.km).value ** (1 - q_s))
    return sigma / u.deg**2


def mean_diameter(diameter_break, diameter, q_s):
    """
    Effective (flux-weighted mean) KBO diameter for a broken power-law size
    distribution (BWK09 eq. 14). This is the single "effective
    size" fed to :func:`effective_shadow_width` for the smooth analytic
    ("parameterization") rate curve.

    Parameters
    ----------
    diameter_break : Quantity [length]
        Break diameter D_k.
    diameter : Quantity [length]
        Reference diameter D_0.
    q_s : float
        Small-object slope.

    Returns
    -------
    Quantity [length]
    """
    q_s = float(q_s.value if isinstance(q_s, u.Quantity) else q_s)
    diameter_break = _as_quantity(diameter_break, u.m, "break diameter")
    diameter = _as_quantity(diameter, u.m, "diameter")

    if q_s == 2:
        factor = (1 - Q_L) / (2 - Q_L) + np.log(diameter_break / diameter)
    else:
        factor = (((1 - Q_L) / (2 - Q_L) - (1 - q_s) / (2 - q_s))
                  * (diameter / diameter_break) ** (q_s - 2)
                  + (1 - q_s) / (2 - q_s))
    return (factor * diameter).to(u.m)


def effective_shadow_width(wavelength, distance, kbo_radius, star_radius):
    """
    Diffraction-aware effective shadow width 2b = H(r), BWK09 eq. 13 --
    astropy-units wrapper around
    :func:`kbo_occultation.upper_limits.effective_shadow_width_m`:

        H(r) = 2 * ((sqrt(3) F)^1.5 + r^1.5)^(2/3) + 2 r_star,
        F = sqrt(lambda d / 2)

    (The notebook wrote the equivalent ``((sqrt(6 lambda d))^1.5 + r^1.5)^(2/3)
    + 2 r_star``; sqrt(6 lambda d) == 2 sqrt(3) F, so the two forms are
    algebraically identical.)

    Parameters
    ----------
    wavelength : Quantity [length]
        Effective observing wavelength.
    distance : Quantity [length]
        Distance to the KBO.
    kbo_radius : Quantity [length]
        KBO radius r (scalar or array).
    star_radius : Quantity [length]
        Projected stellar radius at the KBO distance
        (= tan(theta_star) * distance).

    Returns
    -------
    Quantity [m]
    """
    wavelength = _as_quantity(wavelength, u.m, "wavelength")
    distance = _as_quantity(distance, u.m, "KBO distance")
    kbo_radius = _as_quantity(kbo_radius, u.m, "KBO radius")
    star_radius = _as_quantity(star_radius, u.m, "stellar radius")

    distance_au = distance.to(u.au).value
    width_m = effective_shadow_width_m(
        kbo_radius.to(u.m).value,
        distance_au,
        wavelength.to(u.m).value,
        star_radius.to(u.m).value,
    )
    return width_m * u.m


def observing_time_per_size(radii_m, width_m, velocity, distance, diameter_break=D_BREAK, q_s=4.0):
    """
    Observing time per expected *detected* event for objects of one size, as in the "observing time vs KBO
    size" plot: 1 / event_rate(W(R), v, Sigma(> 2R), d) with the detection width W(R) in place of the
    shadow width H(R) (W = H * efficiency; see ``min_size.detection_width``).

    ``radii_m``, ``width_m`` : KBO radii and detection widths [m] (arrays). ``velocity``, ``distance``,
    ``diameter_break``, ``q_s`` as in :func:`event_rate` and :func:`surface_density`. The cumulative density
    uses the small-object power law, valid for 2R <= diameter_break. Returns a Quantity [s] per radius
    (inf where W = 0).
    """
    radii = np.asarray(radii_m, dtype=float)
    width = _as_quantity(np.asarray(width_m, dtype=float), u.m, "detection width")
    sigma = surface_density(diameter_break, 2.0 * radii * u.m, q_s)
    with np.errstate(divide="ignore"):
        return (1.0 / event_rate(width, velocity, sigma, distance)).to(u.s)


def detected_event_rate(radii_m, width_m, velocity, distance, diameter_break=D_BREAK, q_s=4.0,
                        extrapolate=True, n_grid=400):
    """
    Rate of detected occultations of one star, integrated over the size distribution:

        mu = v (180 deg / pi / d)^2  integral W(R(D)) |dSigma/dD| dD,

    with Sigma the cumulative surface density of BWK09 (eq. 11 below the break diameter, the
    q_L = 4.8 power law above it, continuous at the break) and W(R) the detection width of the objects of
    diameter D = 2R (``min_size.detection_width``). For a constant W it reduces to ``event_rate`` with
    Sigma(> D_min).

    The integral runs from the smallest to the largest radius of ``radii_m`` (W interpolated in log R and log W;
    W = 0 contributes nothing). With ``extrapolate`` it goes on to D = 1000 km with W growing as R (a
    geometric shadow; the objects above the grid are a few per cent of the rate).

    Returns a Quantity [1/s]; 1 / mu is the observing time per detected event.
    """
    radii = np.asarray(radii_m, dtype=float)
    width = np.asarray(width_m, dtype=float)
    order = np.argsort(radii)
    radii, width = radii[order], width[order]
    d_break = _as_quantity(diameter_break, u.m, "break diameter").to(u.km).value
    q_s = float(q_s.value if isinstance(q_s, u.Quantity) else q_s)
    d_lo, d_hi = 2.0 * radii[0] / 1e3, 2.0 * radii[-1] / 1e3
    if extrapolate:
        d_hi = max(d_hi, 1000.0)
    d = np.geomspace(d_lo, d_hi, n_grid)                          # km
    r = 0.5 * d * 1e3                                              # m
    pos = width > 0.0
    w = np.zeros_like(r)
    if pos.sum() >= 2:
        inside = (r >= radii[0]) & (r <= radii[-1])
        w[inside] = np.exp(np.interp(np.log(r[inside]), np.log(radii[pos]), np.log(width[pos]),
                                     left=-np.inf, right=-np.inf))
        if extrapolate:
            above = r > radii[-1]
            w[above] = width[-1] * r[above] / radii[-1]
    # |dSigma/dD| [deg^-2 km^-1]
    small = Q_1 * d_break ** (q_s - Q_L) * (q_s - 1.0) * d ** (-q_s)
    large = Q_1 * (Q_L - 1.0) * d ** (-Q_L)
    dens = np.where(d <= d_break, small, large)
    integrand = w * dens * d                                       # per d ln D
    ln_d = np.log(d)
    integral = float(np.sum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(ln_d)))   # m deg^-2
    velocity = _as_quantity(velocity, u.m / u.s, "velocity")
    distance = _as_quantity(distance, u.m, "KBO distance")
    return (integral * u.m / u.deg ** 2 * velocity * (180 * u.deg / np.pi / distance) ** 2).to(1 / u.s)
