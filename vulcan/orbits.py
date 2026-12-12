"""Vulcanoid orbits: sampling, Kepler propagation with light time, projection into HI-1A pixels."""
import numpy as np
from . import ephem, frames

C = ephem.C_AU_D


def sample(n, rng, a_rng=(0.07, 0.21), emax=0.15, imax=15.0):
    """Random orbits (heliocentric ecliptic J2000 elements, deg). a log-uniform, e uniform, i uniform."""
    a = np.exp(rng.uniform(np.log(a_rng[0]), np.log(a_rng[1]), n))
    e = rng.uniform(0, emax, n)
    i = rng.uniform(0, imax, n)
    om, w, ma = (rng.uniform(0, 360, n) for _ in range(3))
    return dict(a=a, e=e, i=i, om=om, w=w, ma=ma)


def helio_eq(el, epoch, jd):
    """Heliocentric ICRF-equatorial positions (n_obj, n_t, 3) in AU."""
    return ephem.ecl_to_eq(ephem.kepler_xyz(el["a"], el["e"], el["i"], el["om"], el["w"], el["ma"],
                                            np.full(len(el["a"]), epoch), jd))


def apparent(el, epoch, jd, obs_xyz):
    """Light-time corrected observer-relative vectors (n_obj, n_t, 3) and heliocentric positions at emission."""
    x = helio_eq(el, epoch, jd)
    rel = x - obs_xyz[None]
    for _ in range(2):
        tt = jd[None, :] - np.linalg.norm(rel, axis=-1) / C      # emission times (n_obj, n_t)
        x = np.stack([_kep_at(el, epoch, tt[:, k]) for k in range(tt.shape[1])], axis=1)
        rel = x - obs_xyz[None]
    return rel, x


def _kep_at(el, epoch, t):
    """Positions of each object i at its own time t[i]."""
    a, e, i, om, w, ma0 = (np.asarray(el[k], float) for k in ("a", "e", "i", "om", "w", "ma"))
    n = ephem.K_GAUSS / a ** 1.5
    M = np.deg2rad(ma0) + n * (t - epoch)
    E = M.copy()
    for _ in range(30):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    xp = a * (np.cos(E) - e); yp = a * np.sqrt(1 - e * e) * np.sin(E)
    i, om, w = np.deg2rad(i), np.deg2rad(om), np.deg2rad(w)
    co, so, ci, si, cw, sw = np.cos(om), np.sin(om), np.cos(i), np.sin(i), np.cos(w), np.sin(w)
    x = (co * cw - so * sw * ci) * xp + (-co * sw - so * cw * ci) * yp
    y = (so * cw + co * sw * ci) * xp + (-so * sw + co * cw * ci) * yp
    z = (sw * si) * xp + (cw * si) * yp
    return ephem.ecl_to_eq(np.stack([x, y, z], -1))


def to_pixels(rel, hdrs):
    """rel (n_obj, n_t, 3) -> px, py (n_obj, n_t) using each frame's RA/Dec WCS."""
    ra, dec = ephem.radec_from_vec(rel)
    px = np.empty(ra.shape); py = np.empty(ra.shape)
    for k, h in enumerate(hdrs):
        px[:, k], py[:, k] = frames.wcs_radec(h).world_to_pixel_values(ra[:, k], dec[:, k])
    return px, py


def to_pixels_t(rel, ts, hdrs, jds):
    """Pixel coordinates in the Sun-fixed image frame at times ts (m,), for observer->object vectors rel (n, m, 3).
    The RA/Dec->pixel mapping changes with time (the camera turns with STEREO-A, stars drift ~1.4 px/frame), so for
    each time the mapping is interpolated linearly between the two frames (hdrs, mid-times jds, sorted) around it."""
    ra, dec = ephem.radec_from_vec(rel)
    px = np.empty(ra.shape); py = np.empty(ra.shape)
    jds = np.asarray(jds)
    for k, t in enumerate(ts):
        a = int(np.clip(np.searchsorted(jds, t) - 1, 0, len(jds) - 2)); b = a + 1
        xa, ya = frames.wcs_radec(hdrs[a]).world_to_pixel_values(ra[:, k], dec[:, k])
        xb, yb = frames.wcs_radec(hdrs[b]).world_to_pixel_values(ra[:, k], dec[:, k])
        f = (t - jds[a]) / (jds[b] - jds[a])
        px[:, k] = xa + f * (xb - xa); py[:, k] = ya + f * (yb - ya)
    return px, py
