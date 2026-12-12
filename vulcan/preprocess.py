"""Per-frame preprocessing: (optional) fake injection into the raw Level-2 frame, star subtraction with a sidereally
aligned median of neighbours, large-scale background removal, a noise model that includes star-residual variance,
and a noise-weighted PSF matched filter. Output: S/N image of the stacking region (float32)."""
import numpy as np
from scipy.ndimage import convolve, map_coordinates, binary_dilation
from astropy.time import Time
from . import align, fastorb, fakes, frames, CONF, SC, SEASONS, SEASON_ID

REGION = CONF["region"]               # y0, y1, x0, x1 in full-frame pixels (vulcanoid zone + margin); A: 280,760,480,1024
PSF_SIGMA = 0.62                       # matched-filter Gaussian sigma (star FWHM 1.45 px)
FAKE_SIGMA = 0.57                      # intrinsic PSF for fakes (star FWHM in y, no drift); trailing added explicitly
ZP = SEASONS[SEASON_ID].get("zp", {}).get(SC, CONF["zp"])   # V of a 1 DN/s source for fake injection (per camera
                                                          # and season: SCCONF, vulcan.SEASONS)
BETA = 0.15                            # star-residual noise: sigma_res = BETA * reference star brightness
SAT_REF = 30.0                         # DN/s: mask around stars brighter than this in the reference (bleed/halo)
NEIGH = (-12, -9, -6, 6, 9, 12)        # neighbour frames for the star reference


def psf_kernel(sigma=PSF_SIGMA, half=3):
    from scipy.special import erf
    x = np.arange(-half, half + 1)
    s = np.sqrt(2) * sigma
    g = 0.5 * (erf((x + 0.5) / s) - erf((x - 0.5) / s))
    k = np.outer(g, g)
    return k / k.sum()


P = psf_kernel()
P2 = P ** 2


def block_std(img, box=32):
    """Robust local std (MAD) in box x box blocks, interpolated."""
    n0, n1 = img.shape[0] // box, img.shape[1] // box
    b = img[:n0 * box, :n1 * box].reshape(n0, box, n1, box).transpose(0, 2, 1, 3).reshape(n0, n1, -1)
    s = 1.4826 * np.median(np.abs(b - np.median(b, axis=2, keepdims=True)), axis=2)
    cy = (np.arange(img.shape[0]) + 0.5) / box - 0.5
    cx = (np.arange(img.shape[1]) + 0.5) / box - 0.5
    CY, CX = np.meshgrid(cy, cx, indexing="ij")
    return map_coordinates(s, [CY, CX], order=1, mode="nearest")


def fake_positions(fk, hdr, obs_fn, hdrs, jds, nsub=fakes.N_SUB):
    """Pixel positions (n, nsub) at sub-exposure times (Sun-fixed frame, so trails include the camera's motion
    relative to the stars), and V magnitudes (n,) at mid-exposure. hdrs/jds: neighbouring frames for interpolation."""
    t0, t1 = Time(hdr["DATE-OBS"]).jd, Time(hdr["DATE-END"]).jd
    ts = t0 + (np.arange(nsub) + 0.5) / nsub * (t1 - t0)
    n = len(fk["a"])
    rel, hel = fastorb.apparent(fk["a"], fk["e"], fk["i"], fk["om"], fk["w"], fk["ma"], fk["epoch"], ts, obs_fn(ts))
    from .orbits import to_pixels_t
    px, py = to_pixels_t(rel, ts, hdrs, jds)
    m = nsub // 2
    r = np.linalg.norm(hel[:, m], axis=1); dl = np.linalg.norm(rel[:, m], axis=1)
    V = fakes.vmag(fk["D"], r, dl, fakes.phase_angle(hel[:, m], rel[:, m]))
    return px, py, V


def inject_all(img, hdr, fk, obs_fn, hdrs, jds):
    px, py, V = fake_positions(fk, hdr, obs_fn, hdrs, jds)
    inside = np.all((px > -5) & (px < 1029) & (py > -5) & (py < 1029), axis=1)
    flux = 10 ** (-0.4 * (V - ZP))
    out = img.copy()
    for j in np.flatnonzero(inside):
        fakes.inject(out, px[j], py[j], flux[j], FAKE_SIGMA)
    return out


def sun_pixel(h):
    from astropy.wcs import WCS
    x, y = WCS(h).world_to_pixel_values(0.0, 0.0)
    return float(x), float(y)


_RAD = {}


def radial_median(d, sun_xy, region=REGION, offs=(-10, -9, -8, -7, -6, -5, -4, -3, 3, 4, 5, 6, 7, 8, 9, 10)):
    """Median of samples along the Sun-radial direction (excluding the central +-2 px): removes coronal rays and other
    radially elongated structure while leaving point sources."""
    key = (round(sun_xy[0], 1), round(sun_xy[1], 1), d.shape)
    if key not in _RAD:
        y0, y1, x0, x1 = region
        yy, xx = np.mgrid[y0:y1, x0:x1].astype(float)
        rx, ry = xx - sun_xy[0], yy - sun_xy[1]
        rn = np.hypot(rx, ry); rx /= rn; ry /= rn
        o = np.array(offs, float)[:, None, None]
        _RAD.clear()
        _RAD[key] = (yy[None] - y0 + o * ry[None], xx[None] - x0 + o * rx[None])
    cy, cx = _RAD[key]
    samp = map_coordinates(d, [cy.ravel(), cx.ravel()], order=1, mode="nearest").reshape(cy.shape)
    return np.median(samp, axis=0)


def highpass_full(img):
    """Raw frame minus its large-scale background (applied before building star references)."""
    return (img - align.smooth_background(img)).astype(np.float32)


PLANET_R = 30          # px: masked disk around a bright planet
PLANET_COL = 4         # px: masked half-width of the CCD bleed column band (full height) for V < 0 planets


def planet_mask(shape, planets, region=REGION):
    """planets: list of (x, y, V) in full-frame pixels. Returns boolean mask on the region grid."""
    y0, y1, x0, x1 = region
    m = np.zeros(shape, bool)
    if not planets:
        return m
    yy, xx = np.mgrid[y0:y1, x0:x1]
    for x, y, V in planets:
        if not np.isfinite(x):
            continue
        m |= np.hypot(xx - x, yy - y) <= PLANET_R
        if V < 0:
            m |= np.abs(xx - x) <= PLANET_COL
    return m


def process(raw, filt, hdrs, k, beta=BETA, planets=None):
    """S/N image (REGION) for frame k of `raw` (raw frames, fakes already injected if wanted); `filt` are the
    spline-prefiltered frames (same indexing)."""
    d, ref = align.star_subtract_pm(raw, filt, hdrs, k, REGION)
    bad = ~np.isfinite(d) | ~np.isfinite(ref)
    d = np.where(bad, 0, d); ref = np.where(bad, 0, ref)
    d = d - align.smooth_background(d)
    d = d - radial_median(d, sun_pixel(hdrs[k]))
    refhp = np.clip(ref - align.smooth_background(ref), 0, None)
    mask = bad | binary_dilation(refhp > SAT_REF, iterations=2) | planet_mask(d.shape, planets)
    sbg = block_std(np.where(mask, 0, d))
    var = sbg ** 2 + (beta * refhp) ** 2
    w = np.where(mask, 0, 1 / np.maximum(var, 1e-8))
    num = convolve(d * w, P, mode="constant")
    den = np.sqrt(convolve(w, P2, mode="constant"))
    s = np.where(den > 0, num / np.maximum(den, 1e-12), 0)
    s = s / np.maximum(block_std(s, 32), 1e-3)          # empirical renormalisation to unit variance
    return s.astype(np.float32)
