# kbo_occultation/simulation/engine.py

from concurrent.futures import ThreadPoolExecutor

import numpy as np

from ..config import GridConfig, NumericalConfig, StarConfig
from .physics import AU_m, filter_transmission, fresnel_point_intensity, mas_to_rad, nm_m, planck_photon

def apply_stellar_disk_2d(x_m, intensity_radial, r_grid_m, star_radius_m, impact_parameter_m, n_star_side):
    """
    2D average of I(r) over a uniform stellar disk, sampled on an n_star_side x n_star_side grid of offsets
    (OccultationEngine evaluates it once per profile at b = 0 on its radial grid; see its docstring).

    Parameters
    ----------
    x_m : 1D array
        Chord positions
    intensity_radial : 1D array
        I(r) evaluated on r_grid_m
    r_grid_m : 1D array
        Radial grid corresponding to intensity_radial
    star_radius_m : float
        Projected stellar radius
    impact_parameter_m: float
        Distance of the KBO plane from the star center
    n_star_side : int
        Resolution of stellar disk grid

    Returns
    -------
    convolved_intensity : 1D array
    """

    # --- Build stellar disk sampling ---
    offsets = np.linspace(-star_radius_m, star_radius_m, n_star_side)
    dx, dy = np.meshgrid(offsets, offsets)

    mask = dx**2 + dy**2 <= star_radius_m**2

    dx = dx[mask]
    dy = dy[mask]

    # --- Convolution: for each chord position, average I(r) over the
    #     disk sample points. Broadcast in chunks over x_m so the
    #     (chunk, n_disk) temporaries stay bounded in memory. ---
    convolved = np.zeros_like(x_m)
    chunk = 2048

    for start in range(0, len(x_m), chunk):
        xs = x_m[start:start + chunk, None]
        r = np.sqrt((xs + dx[None, :])**2 + (impact_parameter_m + dy[None, :])**2)
        vals = np.interp(r.ravel(), r_grid_m, intensity_radial, left=1.0, right=1.0)
        convolved[start:start + chunk] = vals.reshape(r.shape).mean(axis=1)

    return convolved

class OccultationEngine:
    """
    Precomputes static components and evaluates occultation light curves.

    Design note on caching
    -----------------------
    The per-wavelength Fresnel radial intensity profile I(r) depends only
    on the KBO radius and distance (R_m, D_m) -- NOT on impact parameter
    or stellar angular size, which only enter later, in the stellar-disk
    convolution step. To exploit that, this engine evaluates the profile
    on a *fixed* radial grid (``self.r_grid_m``), sized once at
    construction time to safely cover every impact parameter / stellar
    size you intend to pass to ``compute()``. That fixed grid is what
    makes it safe to cache profiles by ``(R_m, D_m)`` alone and reuse
    them across a whole parameter sweep (see ``sweep.py``).

    The stellar disk is uniform and I(r) is radially symmetric, so the
    disk-averaged pattern is radially symmetric too: the light curve at
    impact parameter b is J(sqrt(x^2 + b^2)), with J(rho) the disk average
    of I at distance rho from the shadow centre. J is computed once per
    (R_m, D_m, star radius) on the radial grid and cached, so a new impact
    parameter costs one interpolation, not a 2D convolution.

    If you call ``compute()`` with a star size or impact parameter that
    needs a larger radial grid than the engine was built for, the grid is
    transparently extended (and the profile cache is invalidated, since
    it was keyed for the old grid) -- with a warning, since this silently
    costs you the reuse benefit for the rest of the sweep. Pass a generous
    ``r_max_m`` up front (or use ``sweep.run_parameter_sweep``, which
    sizes it automatically) to avoid this.
    """

    def __init__(self, star, bandpass, grid, numerics, response=None, r_max_m=None, r_max_margin=1.2):

        self.star = star
        self.bandpass = bandpass
        self.numerics = numerics
        self.temperature_K = star.temperature_K
        self.response = response

        # --- wavelength grid ---
        self.lambdas_nm = np.linspace(bandpass.lam_min_nm, bandpass.lam_max_nm, bandpass.n_lambda)
        self.weights = self._compute_weights(response)

        # --- spatial grid ---
        self.x_m = np.linspace(-grid.x_max_m, grid.x_max_m, grid.n_x)

        # --- fixed radial grid (see class docstring) ---
        if r_max_m is None:
            # Covers a point source at zero impact parameter only. Widen
            # this (via r_max_m) before sweeping over star size or impact
            # parameter, or let sweep.run_parameter_sweep size it for you.
            r_max_m = r_max_margin * self.x_m.max()
        self.r_max_m = r_max_m
        self.r_grid_m = np.linspace(0, self.r_max_m, self.numerics.n_r_grid)

        # --- cached fresnel profiles, keyed by (R_m, D_m) only, since
        #     r_grid_m is now fixed for the life of this engine; and the
        #     disk-averaged profiles J(rho), keyed by (R_m, D_m, r_star_m) ---
        self._fresnel_cache = {}
        self._disk_cache = {}

    def _compute_weights(self, response):
        spec_w = planck_photon(self.lambdas_nm * nm_m, self.temperature_K)

        if response is None:
            response_vals = filter_transmission(self.lambdas_nm, self.bandpass.lam_min_nm, self.bandpass.lam_max_nm)
        else:
            response_vals = response(self.lambdas_nm)

        weights = spec_w * response_vals
        return weights / weights.sum()

    def _ensure_radial_grid_covers(self, r_needed_m):
        """
        Grow the fixed radial grid (and invalidate the profile cache) if a
        request needs more range than the engine was built for.
        """
        if r_needed_m <= self.r_max_m:
            return
        import warnings
        warnings.warn(
            f"OccultationEngine radial grid (r_max_m={self.r_max_m:.3g}) was "
            f"too small for this call (needed {r_needed_m:.3g} m); extending "
            "it and clearing the Fresnel-profile cache. Pass a larger "
            "r_max_m at construction time to avoid recomputing profiles "
            "mid-sweep.",
            stacklevel=3,
        )
        self.r_max_m = r_needed_m * 1.05
        self.r_grid_m = np.linspace(0, self.r_max_m, self.numerics.n_r_grid)
        self._fresnel_cache = {}
        self._disk_cache = {}

    def _per_wavelength(self, lambdas_m, r_m, R_m, D_m):
        """
        Point-source Fresnel intensity at radii ``r_m`` for each wavelength, in
        the order of ``lambdas_m``. The wavelengths are independent and the
        Bessel sums release the GIL, so they run on ``numerics.n_threads``
        threads (same result as the serial loop, bit for bit).
        """

        def one(lam):
            F = np.sqrt(lam * D_m / 2.0)
            return fresnel_point_intensity(r_m / F, R_m / F, self.numerics.n_int)

        n_threads = min(getattr(self.numerics, "n_threads", 1), len(lambdas_m))
        if n_threads <= 1:
            return [one(lam) for lam in lambdas_m]
        with ThreadPoolExecutor(n_threads) as pool:
            return list(pool.map(one, lambdas_m))

    def _get_fresnel_profiles(self, R_m, D_m):
        """
        Returns cached per-wavelength Fresnel profiles I(r), evaluated on
        self.r_grid_m, for all wavelengths in this engine's bandpass.
        """

        key = (R_m, D_m)

        if key in self._fresnel_cache:
            return self._fresnel_cache[key]

        profiles = np.array(self._per_wavelength(self.lambdas_nm * nm_m, self.r_grid_m, R_m, D_m))  # (n_lambda, n_r)

        self._fresnel_cache[key] = profiles

        return profiles

    def set_response(self, response=None):
        """
        Update instrument response and recompute spectral weights.

        Parameters
        ----------
        response : callable or None
            Function R(lambda_nm). If None, uses default bandpass.
        """
        self.response = response
        self.weights = self._compute_weights(response)
        self._disk_cache = {}          # J(rho) depends on the weights; the per-wavelength profiles do not

    def get_response(self):
        """
        Get the weights that the engine is currently using.
        """
        return self.lambdas_nm, self.weights

    def compute(self, kbo, star_angular_radius_mas=None, weight_rel_tol=1e-6):
        """
        Compute occultation light curve for a given KBO.

        Parameters
        ----------
        kbo : KBOConfig
        star_angular_radius_mas : float, optional
            Override the engine's star angular size for this call only,
            without rebuilding the engine or losing the Fresnel-profile
            cache. This is what lets a parameter sweep vary stellar size
            (and impact parameter, via kbo.impact_parameter_m) cheaply
            across many calls to the same engine. Defaults to
            self.star.angular_radius_mas.
        weight_rel_tol : float, optional
            Wavelengths whose spectral weight is below this fraction of
            the bandpass's maximum weight are skipped in the point-source
            branch. Relative (not absolute) so this stays sensible for
            narrow filters, where every weight can be individually small.
            Default 1e-6.

        Returns
        -------
        x_m, intensity : ndarray, ndarray
        """

        # --- KBO parameters ---
        D_m = kbo.distance_au * AU_m
        R_m = kbo.radius_m
        b_m = kbo.impact_parameter_m

        # --- star projection ---
        star_mas = (self.star.angular_radius_mas if star_angular_radius_mas is None
                    else star_angular_radius_mas)
        r_star_m = star_mas * mas_to_rad * D_m

        if star_mas < 0.0001:
            # Point source: evaluate directly at the observer offsets, no
            # radial grid or stellar-disk convolution needed.
            r_obs = np.sqrt(self.x_m**2 + b_m**2)
            intensity = np.zeros(len(self.x_m))

            weight_floor = weight_rel_tol * self.weights.max()
            keep = self.weights >= weight_floor
            for w, I_lam in zip(self.weights[keep],
                                self._per_wavelength((self.lambdas_nm * nm_m)[keep], r_obs, R_m, D_m)):
                intensity += w * I_lam
            return self.x_m, intensity

        # --- radial grid: extend the fixed grid if this call needs more
        #     range than the engine was built for (see class docstring) ---
        r_needed = np.sqrt((self.x_m.max() + r_star_m)**2 + (r_star_m + b_m)**2)
        self._ensure_radial_grid_covers(r_needed)

        # --- disk-averaged radial profile J(rho), then the chord at impact parameter b ---
        disk_profile = self._get_disk_profile(R_m, D_m, r_star_m)
        intensity = np.interp(np.hypot(self.x_m, b_m), self.r_grid_m, disk_profile)

        return self.x_m, intensity

    def _get_disk_profile(self, R_m, D_m, r_star_m):
        """
        J(rho) on self.r_grid_m: the polychromatic Fresnel profile averaged over a
        uniform stellar disk of radius r_star_m centred at distance rho from the
        shadow centre (see the class docstring). Cached by (R_m, D_m, r_star_m).
        """
        key = (R_m, D_m, r_star_m)
        if key not in self._disk_cache:
            # Weighted sum over the wavelength axis (transmission, filters, star spectrum)
            intensity_radial = np.tensordot(self.weights, self._get_fresnel_profiles(R_m, D_m), axes=(0, 0))
            self._disk_cache[key] = apply_stellar_disk_2d(
                self.r_grid_m, intensity_radial, self.r_grid_m, r_star_m, 0.0, self.numerics.n_star_side)
        return self._disk_cache[key]

def template_engine(star_mas, temperature_K, band, distance_au, *, half_span_m=10000.0, dx_m=5.0, n_r_grid=4000,
                    n_star_side=64, response=None, max_impact_m=0.0):
    """
    OccultationEngine of one star on a template grid of +-half_span_m (step dx_m): the one construction behind
    the search bank (mimic.search_templates) and the injected patterns (min_size.injection_patterns /
    width_signals). The radial grid reaches the largest impact parameter max_impact_m; n_r_grid is its point
    count for b = 0, scaled up with the extent so that the step does not change with b.
    """
    grid = GridConfig(half_span_m, int(round(2.0 * half_span_m / dx_m)))
    r_star = star_mas * mas_to_rad * distance_au * AU_m
    r_max_0 = 1.2 * np.hypot(half_span_m + r_star, r_star)
    r_max = 1.2 * np.hypot(half_span_m + r_star, r_star + abs(max_impact_m))
    numerics = NumericalConfig(n_r_grid=int(round(n_r_grid * r_max / r_max_0)), n_star_side=n_star_side)
    return OccultationEngine(StarConfig(temperature_K, star_mas), band, grid, numerics,
                             response=response, r_max_m=r_max)


# ───────────────────────────────────────────────────────────
# Backward-compatible wrapper
# ───────────────────────────────────────────────────────────

def compute_lightcurve(kbo, star, bandpass, grid, numerics, response=None, r_max_m=None):
    """
    Legacy interface (kept for convenience): builds a fresh, one-shot
    engine sized exactly for this call.

    For repeated calls -- e.g. a parameter sweep over impact parameter,
    stellar size, or KBO radius/distance -- build an OccultationEngine
    yourself and reuse it (or use sweep.run_parameter_sweep), so the
    Fresnel-profile cache actually pays off. See OccultationEngine's
    docstring for why a shared engine needs a shared radial grid.
    """
    if r_max_m is None:
        D_m = kbo.distance_au * AU_m
        r_star_m = star.angular_radius_mas * mas_to_rad * D_m
        b_m = kbo.impact_parameter_m
        r_max_m = np.sqrt((grid.x_max_m + r_star_m)**2 + (r_star_m + b_m)**2)

    engine = OccultationEngine(star, bandpass, grid, numerics, response=response, r_max_m=r_max_m)

    return engine.compute(kbo)