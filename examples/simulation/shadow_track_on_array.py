# examples/simulation/shadow_track_on_array.py
"""
Path of a KBO occultation shadow over MAGIC-1, MAGIC-2 and LST-1, for a star of the observing catalogue.

The star is the ``--rank``-th by ``--sort-by`` of the catalogue (Gaia DR3 + Simbad + score), by default the top-scored
one. The occultation happens at the star's next opposition, at its upper transit over the ORM (``--time`` sets another
UTC time), and the centre of the shadow passes through the centroid of the array.

The shadow moves in the plane perpendicular to the line of sight with the relative velocity of a KBO on a circular
prograde orbit at ``--distance-au`` and the Earth (``kinematics.shadow_velocity_from_target``, include_kbo_orbit=True;
the Earth's rotation, ~0.4 km/s at the ORM, is not included, as in the package). A telescope at ENU position g is
reached at t = (g - g_c) . u / v and crosses the shadow at impact parameter b = (g - g_c) . w, with u the drift
direction, w = s x u the cross-track direction, s the star direction and g_c the centroid: the projection of
``noise_removal.shadow_offsets_s``. On the ground the shadow is stretched by 1 / cos z along the star's azimuth.

Panel (a): the array to scale, the centre line of the track, lines of equal arrival time and the delay and impact
parameter of each telescope. Panel (b): the diffraction shadow of a KBO of ``--radius-m`` on the ground (km scale), with
the circle of radius H(R)/2 of Nihei et al. (2007) projected, and the array inside it.

Usage:
    python examples/simulation/shadow_track_on_array.py [--rank 1] [--time 2027-06-26T23:30:00] [--radius-m 100]
        [--distance-au 39] [--out outputs/simulation/shadow_track]
"""
import argparse
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm

import astropy.units as u
from astropy.coordinates import AltAz, GeocentricTrueEcliptic, SkyCoord, get_sun
from astropy.time import Time
from astropy.utils import iers

from kbo_occultation.analysis import min_size as ms
from kbo_occultation.analysis.noise_removal import shadow_offsets_s
from kbo_occultation.config import ORM_ARRAY
from kbo_occultation.observations.cc_reports import site_location
from kbo_occultation.simulation.instruments import Instrument
from kbo_occultation.simulation.kinematics import shadow_velocity_from_target, shadow_velocity_opposition

# offline: the bundled IERS-B table, zero polar motion beyond it (sub-arcsecond, irrelevant here)
iers.conf.auto_download = False
iers.conf.iers_degraded_accuracy = "ignore"
warnings.filterwarnings("ignore", module="astropy")

CATALOGUE = os.path.join(os.path.dirname(ms.__file__), "..", "data", "Ecliptic_stars_noOutliers_brighter.csv")
COLUMNS = ("name=MAIN_ID,mag_B=B,angular_radius_mas=ang_radius,temperature_K=teff_gspphot,spectral_type=SP_TYPE")
DISH_DIAMETER_M = {"MAGIC-1": 17.0, "MAGIC-2": 17.0, "LST-1": 23.0}

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--catalogue", default=CATALOGUE)
ap.add_argument("--columns", default=COLUMNS, help="catalogue column map: field=column,...")
ap.add_argument("--sort-by", default="score", help="catalogue column, descending")
ap.add_argument("--rank", type=int, default=1, help="1 = the first star by --sort-by")
ap.add_argument("--exclude", nargs="*", default=[], help="stars left out")
ap.add_argument("--time", default=None, help="UTC time of the event (ISO); default: next opposition, at transit")
ap.add_argument("--after", default=None, help="the opposition is searched from this date on (default: now)")
ap.add_argument("--distance-au", type=float, default=39.0, help="geocentric KBO distance")
ap.add_argument("--radius-m", type=float, default=100.0, help="KBO radius of the wide view")
ap.add_argument("--out", default=os.path.join("outputs", "simulation", "shadow_track"))
args = ap.parse_args()

OUT = args.out
os.makedirs(OUT, exist_ok=True)
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"
TEL_COLOR = {"MAGIC-1": "#2a78d6", "MAGIC-2": "#1baf7a", "LST-1": "#8a5cd0"}
LOCATION = site_location()

# ── the star ─────────────────────────────────────────────────────────────────────────────────────────────────────────
column_map = ms.parse_column_map(args.columns)
star = ms.load_target_catalogue(args.catalogue, column_map, sort_by=args.sort_by, top=args.rank,
                                exclude=args.exclude)[-1]
df = pd.read_csv(args.catalogue)
row = df[" ".join(star.name.split()) == df[column_map["name"]].map(lambda n: " ".join(str(n).split()))].iloc[0]
coord = SkyCoord(float(row["ra"]) * u.deg, float(row["dec"]) * u.deg)


# ── the time: next opposition, at upper transit ─────────────────────────────────────────────────────────────────────
def elongation_from_opposition_deg(times: Time) -> np.ndarray:
    """|lambda_sun - lambda_star - 180| wrapped to [0, 180] in geocentric true ecliptic longitude."""
    frame = GeocentricTrueEcliptic(equinox=times)
    lam_sun = get_sun(times).transform_to(frame).lon.deg
    lam_star = coord.transform_to(GeocentricTrueEcliptic(equinox=times, obstime=times)).lon.deg
    return np.abs((lam_sun - lam_star - 180.0 + 180.0) % 360.0 - 180.0)


def altaz(times: Time):
    return coord.transform_to(AltAz(obstime=times, location=LOCATION))


if args.time is None:
    start = Time(args.after) if args.after else Time.now()
    days = start + np.arange(0.0, 400.0, 1.0) * u.day
    t_day = days[int(np.argmin(elongation_from_opposition_deg(days)))]
    hours = t_day + np.arange(-48.0, 48.0, 1.0) * u.hour
    t_opp = hours[int(np.argmin(elongation_from_opposition_deg(hours)))]
    minutes = t_opp + np.arange(-12 * 60.0, 12 * 60.0, 1.0) * u.min
    t_event = minutes[int(np.argmax(altaz(minutes).alt.deg))]
    when = f"opposition {t_opp.iso[:16]} UTC, transit"
else:
    t_event = Time(args.time, scale="utc")
    t_opp = None
    when = "--time"
aa = altaz(t_event)
alt, az = aa.alt.rad, aa.az.rad
if alt <= 0:
    raise SystemExit(f"{star.name} is below the horizon at {t_event.iso} UTC (altitude {np.degrees(alt):.1f} deg)")
zenith_deg = 90.0 - np.degrees(alt)

# ── kinematics and the shadow frame (ENU) ──────────────────────────────────────────────────────────────────────────
kin = shadow_velocity_from_target(coord, t_event, args.distance_au, include_kbo_orbit=True, location=LOCATION)
kin_reflex = shadow_velocity_from_target(coord, t_event, args.distance_au, include_kbo_orbit=False)
v = kin.v_rel_mps
s_hat = np.array([np.cos(alt) * np.sin(az), np.cos(alt) * np.cos(az), np.sin(alt)])    # toward the star
u_hat = np.asarray(kin.direction_enu, float)
u_hat = u_hat - np.dot(u_hat, s_hat) * s_hat                    # drift direction, exactly perpendicular to the LOS
u_hat /= np.linalg.norm(u_hat)
w_hat = np.cross(s_hat, u_hat)                                  # cross-track direction
z_hat = np.array([0.0, 0.0, 1.0])
d_hat = np.cross(z_hat, w_hat)                                  # ground track (horizontal, b = const)
d_hat /= np.linalg.norm(d_hat)
d_hat *= np.sign(np.dot(d_hat, u_hat))
e_hat = np.cross(z_hat, u_hat)                                  # isochrones (horizontal, t = const)
e_hat /= np.linalg.norm(e_hat)
v_ground = v / np.dot(d_hat, u_hat)

channels = ORM_ARRAY.channels()
names = {ch: ORM_ARRAY.by_channel(ch).name for ch in channels}
pos = {ch: ORM_ARRAY.position_enu_m(ch) for ch in channels}
g_c = np.mean([pos[ch] for ch in channels], axis=0)             # the shadow centre passes through the centroid
delay_s = {ch: float(np.dot(pos[ch] - g_c, u_hat)) / v for ch in channels}
impact_m = {ch: float(np.dot(pos[ch] - g_c, w_hat)) for ch in channels}

offsets = shadow_offsets_s(u_hat, list(channels), v)            # the package's delays, relative to the first channel
for ch in channels:
    assert abs((delay_s[ch] - delay_s[channels[0]]) - offsets[ch]) < 1e-9, ch

# ── the diffraction pattern of the wide view ───────────────────────────────────────────────────────────────────────
cfg = ms.MinSizeConfig(distance_au=args.distance_au, heliocentric_au=args.distance_au + 1.0)
x_m, intensity = ms.injection_patterns(star, cfg, Instrument("MAGIC", site="LaPalma"), [args.radius_m])[args.radius_m]
h_m = float(ms.shadow_width_m(args.radius_m, star, cfg))
keep = x_m >= 0.0                                               # b = 0 chord of a circularly symmetric pattern: I(r)
r_prof, i_prof = x_m[keep], intensity[keep]

# ── summary ──────────────────────────────────────────────────────────────────────────────────────────────────────────
print(f"star: {star.name} (rank {args.rank} by {args.sort_by}), B = {star.mag_B:.2f}, "
      f"{star.angular_radius_mas:.4f} mas, {star.temperature_K:.0f} K, RA {coord.ra.deg:.3f} Dec {coord.dec.deg:.3f}")
if t_opp is not None:
    print(f"opposition {t_opp.iso[:16]} UTC; transit {t_event.iso[:19]} UTC")
else:
    print(f"event {t_event.iso[:19]} UTC")
print(f"altitude {np.degrees(alt):.1f} deg (z = {zenith_deg:.1f} deg), azimuth {np.degrees(az):.1f} deg")
print(f"shadow speed: {v / 1e3:.2f} km/s (KBO at {args.distance_au:g} AU + Earth), "
      f"{kin_reflex.v_rel_mps / 1e3:.2f} km/s (Earth reflex only), "
      f"{shadow_velocity_opposition(args.distance_au + 1.0) / 1e3:.2f} km/s (opposition formula); "
      f"{v_ground / 1e3:.2f} km/s along the ground")
track_az = np.degrees(np.arctan2(d_hat[0], d_hat[1])) % 360.0
print(f"shadow moves toward azimuth {track_az:.1f} deg on the ground")
for ch in channels:
    print(f"  {names[ch]:8s} arrival {delay_s[ch] * 1e3:+6.2f} ms, impact parameter {impact_m[ch]:+7.1f} m")
spread = max(delay_s.values()) - min(delay_s.values())
print(f"largest delay {spread * 1e3:.2f} ms (max baseline / v = {ORM_ARRAY.max_baseline_m() / v * 1e3:.2f} ms); "
      f"H(R = {args.radius_m:g} m) = {h_m / 1e3:.2f} km")

# ── figure ───────────────────────────────────────────────────────────────────────────────────────────────────────────
fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(13.5, 6.4), gridspec_kw={"width_ratios": [1, 1.12]})
for ax in (ax_a, ax_b):
    ax.set_aspect("equal")
    ax.tick_params(colors=MUTED, labelsize=8)
    for side in ax.spines.values():
        side.set_color(MUTED)

# (a) the array
half = 125.0
c2 = g_c[:2]
for t_ms in np.arange(-6, 7):                                   # isochrones, every 1 ms
    centre = c2 + d_hat[:2] * (v_ground * t_ms * 1e-3)
    line = np.array([centre - 3 * half * e_hat[:2], centre + 3 * half * e_hat[:2]])
    ax_a.plot(line[:, 0], line[:, 1], color=GRID if t_ms else MUTED, lw=0.8, ls="-" if t_ms else "--", zorder=1)
    lab = centre + 0.78 * half * e_hat[:2]
    if np.all(np.abs(lab - c2) < 0.95 * half):
        ax_a.text(*lab, f"{t_ms:+d} ms", fontsize=7, color=MUTED, ha="center", va="center",
                  bbox=dict(fc="white", ec="none", pad=0.5), zorder=2)
track = np.array([c2 - 3 * half * d_hat[:2], c2 + 3 * half * d_hat[:2]])
ax_a.plot(track[:, 0], track[:, 1], color=INK, lw=1.4, zorder=3, label="centre of the shadow track")


def clearance_m(side: float) -> float:
    """Smallest gap between the dishes and the arrow drawn on ``side`` (+1 downstream, -1 upstream) of the centroid."""
    seg = c2 + side * np.linspace(0.6, 0.9, 30)[:, None] * half * d_hat[:2]
    return min(np.min(np.linalg.norm(seg - pos[ch][:2], axis=1)) - DISH_DIAMETER_M[names[ch]] / 2 for ch in channels)


arrow_at = max((1.0, -1.0), key=clearance_m)                    # the side of the track free of dishes
ax_a.annotate("", xy=c2 + arrow_at * 0.6 * half * d_hat[:2], xytext=c2 + arrow_at * 0.9 * half * d_hat[:2],
              arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.4), zorder=4)
ax_a.text(*(c2 + arrow_at * 0.75 * half * d_hat[:2] + 9 * np.cross(z_hat, d_hat)[:2]), f"{v_ground / 1e3:.1f} km/s",
          fontsize=8, color=INK, ha="center", va="center",
          rotation=(np.degrees(np.arctan2(d_hat[1], d_hat[0])) + 90) % 180 - 90)
to_star = c2 + 0.9 * half * np.array([np.sin(az), np.cos(az)])
ax_a.plot([c2[0], to_star[0]], [c2[1], to_star[1]], color="#eb6834", lw=1.0, ls=":", zorder=3,
          label=f"toward the star (az {np.degrees(az):.0f}°, z {zenith_deg:.0f}°)")
ax_a.plot(*c2, "+", color=INK, ms=8, zorder=5)
for ch in channels:
    name, p = names[ch], pos[ch]
    ax_a.add_patch(plt.Circle(p[:2], DISH_DIAMETER_M[name] / 2.0, fc=TEL_COLOR[name], ec=INK, lw=0.8, alpha=0.85,
                              zorder=5))
    away = p[:2] - c2
    away = away / np.linalg.norm(away)
    ax_a.annotate(f"{name}\n{delay_s[ch] * 1e3:+.2f} ms\nb = {impact_m[ch]:+.0f} m", p[:2],
                  xytext=p[:2] + 30 * away, fontsize=8, color=INK, ha="center", va="center",
                  bbox=dict(fc="white", ec=TEL_COLOR[name], lw=0.8, boxstyle="round,pad=0.3"), zorder=6)
ax_a.set_xlim(c2[0] - half, c2[0] + half)
ax_a.set_ylim(c2[1] - half, c2[1] + half)
ax_a.set_xlabel("east [m]", color=MUTED)
ax_a.set_ylabel("north [m]", color=MUTED)
ax_a.legend(loc="upper left", frameon=True, framealpha=0.9, edgecolor="none", fontsize=7.5)
ax_a.set_title(f"(a) arrival of the shadow centre (relative to the array centroid, +)\n"
               f"lines every 1 ms, b = impact parameter of each telescope", fontsize=9, color=INK)

# (b) the shadow on the ground
semi = 0.5 * h_m / np.cos(np.radians(zenith_deg))               # the largest ground semi-axis of the H/2 circle
L = 1.6 * semi
grid = np.linspace(-L, L, 701)
E, N = np.meshgrid(grid, grid)
G = np.stack([E, N, np.zeros_like(E)], axis=-1)                 # ground points relative to the centroid
r = np.hypot(G @ u_hat, G @ w_hat)
img = np.interp(r, r_prof, i_prof, right=1.0)
dev = max(1.0 - img.min(), img.max() - 1.0)
mesh = ax_b.pcolormesh((E + c2[0]) / 1e3, (N + c2[1]) / 1e3, img, cmap="RdBu_r", shading="auto", rasterized=True,
                       norm=TwoSlopeNorm(1.0, 1.0 - dev, 1.0 + dev))
cb = fig.colorbar(mesh, ax=ax_b, fraction=0.046, pad=0.03)
cb.set_label("I / I₀ (MAGIC band)", color=MUTED, fontsize=8)
cb.ax.tick_params(labelsize=7, colors=MUTED)
ax_b.contour((E + c2[0]) / 1e3, (N + c2[1]) / 1e3, r, levels=[0.5 * h_m], colors=INK, linewidths=0.9,
             linestyles="--")
ax_b.plot([], [], color=INK, lw=0.9, ls="--", label=f"H(R)/2 = {h_m / 2e3:.2f} km circle, projected")
track_b = np.array([c2 - 2 * L * d_hat[:2], c2 + 2 * L * d_hat[:2]]) / 1e3
ax_b.plot(track_b[:, 0], track_b[:, 1], color=INK, lw=0.8, alpha=0.6, label="centre of the track")
ax_b.annotate("", xy=(c2 + 0.9 * L * d_hat[:2]) / 1e3, xytext=(c2 + 0.6 * L * d_hat[:2]) / 1e3,
              arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.2))
for ch in channels:
    ax_b.plot(pos[ch][0] / 1e3, pos[ch][1] / 1e3, "o", ms=2.5, color=TEL_COLOR[names[ch]], mec=INK, mew=0.3)
bar_x0, bar_y = (c2[0] - 0.9 * L) / 1e3, (c2[1] - 0.9 * L) / 1e3
ax_b.plot([bar_x0, bar_x0 + 0.15], [bar_y, bar_y], color=INK, lw=2.0)
ax_b.text(bar_x0 + 0.075, bar_y + 0.04 * L / 1e3, "150 m (≈ the array)", fontsize=7, color=INK, ha="left",
          va="bottom")
ax_b.set_xlim((c2[0] - L) / 1e3, (c2[0] + L) / 1e3)
ax_b.set_ylim((c2[1] - L) / 1e3, (c2[1] + L) / 1e3)
ax_b.set_xlabel("east [km]", color=MUTED)
ax_b.set_ylabel("north [km]", color=MUTED)
ax_b.legend(loc="upper right", frameon=True, framealpha=0.85, fontsize=7.5)
ax_b.set_title(f"(b) shadow of a R = {args.radius_m:g} m KBO at {args.distance_au:g} AU on the ground\n"
               f"stretched ×{1 / np.cos(np.radians(zenith_deg)):.2f} toward the star's azimuth", fontsize=9, color=INK)

fig.suptitle(f"{star.name} (B = {star.mag_B:.2f}, {star.angular_radius_mas:.3f} mas)  ·  {t_event.iso[:16]} UTC "
             f"({when})  ·  alt {np.degrees(alt):.0f}°, az {np.degrees(az):.0f}°  ·  v = {v / 1e3:.1f} km/s",
             fontsize=10, color=INK)
fig.tight_layout()
stem = os.path.join(OUT, f"shadow_track_{'_'.join(star.name.split())}")
for ext in ("png", "pdf"):
    fig.savefig(f"{stem}.{ext}", dpi=160)
print(f"saved {stem}.png / .pdf")
