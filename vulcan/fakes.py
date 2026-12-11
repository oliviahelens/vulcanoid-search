"""Synthetic vulcanoids: orbits, brightness (albedo 0.05, Mercury-like phase function) and trailed injection
into raw Level-2 frames, before any background or star subtraction of ours."""
import numpy as np
from scipy.special import erf
from . import orbits, ephem

ALBEDO = 0.05
N_SUB = 30            # HI-1 summed images are N_IMAGES (=30) sub-exposures spread over DATE-OBS..DATE-END


def H_from_D(D_km, p=ALBEDO):
    return 5 * np.log10(1329.0 / (D_km * np.sqrt(p)))


def mercury_phase(alpha_deg):
    """Mercury's V-band phase curve relative to alpha=0 (Mallama, Wang & Howard 2002), mag."""
    a = np.clip(np.asarray(alpha_deg, float), 0, 170)
    return (6.3280e-2 * a - 1.6336e-3 * a ** 2 + 3.3644e-5 * a ** 3 - 3.4265e-7 * a ** 4
            + 1.6893e-9 * a ** 5 - 3.0334e-12 * a ** 6)


def vmag(D_km, r, delta, alpha_deg, p=ALBEDO):
    return H_from_D(D_km, p) + 5 * np.log10(r * delta) + mercury_phase(alpha_deg)


def phase_angle(helio, rel):
    """Sun-object-observer angle (deg). helio: object heliocentric xyz, rel: observer->object xyz."""
    c = np.sum(helio * rel, -1) / (np.linalg.norm(helio, axis=-1) * np.linalg.norm(rel, axis=-1))
    return np.rad2deg(np.arccos(np.clip(c, -1, 1)))


def draw_population(n, rng, dmin=0.5, dmax=20.0):
    """Fake vulcanoids: orbits as orbits.sample (e<=0.15, i<=15 deg, 0.07<=a<=0.21 AU), diameters log-uniform,
    and a random half flagged hidden (never used for tuning)."""
    el = orbits.sample(n, rng)
    el["D"] = np.exp(rng.uniform(np.log(dmin), np.log(dmax), n))
    el["hidden"] = rng.permutation(np.arange(n) % 2 == 1)
    el["id"] = np.arange(n)
    return el


def _pix_gauss(img, x, y, flux, sigma, half=4):
    """Add a pixel-integrated circular Gaussian (total `flux`) centred at (x, y) (0-based pixel centres)."""
    ix, iy = int(np.round(x)), int(np.round(y))
    H, W = img.shape
    x0, x1 = max(ix - half, 0), min(ix + half + 1, W)
    y0, y1 = max(iy - half, 0), min(iy + half + 1, H)
    if x0 >= x1 or y0 >= y1:
        return
    s = np.sqrt(2) * sigma
    gx = 0.5 * (erf((np.arange(x0, x1) + 0.5 - x) / s) - erf((np.arange(x0, x1) - 0.5 - x) / s))
    gy = 0.5 * (erf((np.arange(y0, y1) + 0.5 - y) / s) - erf((np.arange(y0, y1) - 0.5 - y) / s))
    img[y0:y1, x0:x1] += flux * np.outer(gy, gx)


def inject(img, xs, ys, flux_dns, sigma):
    """Trailed injection: xs, ys are positions at the N_SUB sub-exposure times; flux in DN/s (the frame unit), split
    evenly over the sub-exposures."""
    for x, y in zip(xs, ys):
        _pix_gauss(img, x, y, flux_dns / len(xs), sigma)
