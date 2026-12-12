"""Ephemeris helpers: JPL Horizons queries (observer STEREO-A = @-234) and fast 2-body propagation."""
import io
import time
import numpy as np
import requests
from . import CONF

HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api"
K_GAUSS = 0.01720209895          # AU^(3/2) / day, GM_sun
EPS = np.deg2rad(84381.448 / 3600)  # J2000 obliquity
C_AU_D = 173.1446326846693        # speed of light, AU/day


def _hz(params, retries=8):   # ~6.5 min of backoff: survives short proxy/Horizons outages
    p = {"format": "text", "MAKE_EPHEM": "YES", "OBJ_DATA": "NO", "CSV_FORMAT": "YES"}
    p.update(params)
    for k in range(retries):
        try:
            r = requests.get(HORIZONS, params=p, timeout=300)
            r.raise_for_status()
            t = r.text
            if "$$SOE" not in t:
                raise RuntimeError(t[-1500:])
            return t
        except Exception:
            if k == retries - 1:
                raise
            time.sleep(min(5 * 2 ** k, 120))


def _soe(t):
    return t.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()


def vectors(command, start, stop, step="1h", center="500@10", tlist=None):
    if tlist is not None and len(tlist) > 40:   # Horizons truncates long TLISTs: chunk
        parts = [vectors(command, None, None, center=center, tlist=tlist[i:i + 40]) for i in range(0, len(tlist), 40)]
        return tuple(np.concatenate(x) for x in zip(*parts))
    """Heliocentric (default) ICRF equatorial state vectors, AU and AU/day. Returns jd, xyz (N,3), vxyz (N,3).
    NOTE: TLIST epochs and the returned jd are TDB (TDB - UTC = 65-66 s in 2008-09); convert if mixing with UTC."""
    p = {"COMMAND": f"'{command}'", "EPHEM_TYPE": "VECTORS", "CENTER": f"'{center}'",
         "REF_PLANE": "FRAME", "REF_SYSTEM": "ICRF", "VEC_TABLE": "2", "OUT_UNITS": "AU-D", "VEC_CORR": "NONE"}
    if tlist is not None:
        p["TLIST"] = " ".join(f"{x:.6f}" for x in tlist)
        p["TLIST_TYPE"] = "JD"
    else:
        p.update({"START_TIME": f"'{start}'", "STOP_TIME": f"'{stop}'", "STEP_SIZE": f"'{step}'"})
    rows = [l.split(",") for l in _soe(_hz(p))]
    a = np.array([[float(r[0])] + [float(x) for x in r[2:8]] for r in rows])
    return a[:, 0], a[:, 1:4], a[:, 4:7]


def observer_radec(command, jd_list, observer="@" + CONF["naif"]):
    """Astrometric RA/Dec (deg) of target seen from observer at given JD (UT), plus r, delta (AU), phase (deg), V/APmag."""
    if len(jd_list) > 40:   # Horizons truncates long TLISTs: chunk
        parts = [observer_radec(command, jd_list[i:i + 40], observer) for i in range(0, len(jd_list), 40)]
        return np.concatenate([p[0] for p in parts]), parts[0][1]
    p = {"COMMAND": f"'{command}'", "EPHEM_TYPE": "OBSERVER", "CENTER": f"'{observer}'",
         "TLIST": " ".join(f"{x:.6f}" for x in jd_list), "TLIST_TYPE": "JD", "TIME_TYPE": "UT",
         "QUANTITIES": "'1,9,19,20,24'", "ANG_FORMAT": "DEG", "EXTRA_PREC": "YES"}
    t = _hz(p)
    hdr = [h.strip() for h in t.split("$$SOE")[0].strip().splitlines()[-2].split(",")]
    out = []
    for l in _soe(t):
        f = [x.strip() for x in l.split(",")]
        d = dict(zip(hdr, f))
        def g(k):
            try:
                return float(d.get(k, "nan"))
            except ValueError:
                return np.nan
        kra = next(k for k in d if k.startswith("R.A."))
        kde = next(k for k in d if k.startswith("DEC"))
        out.append((g(kra), g(kde), g("r"), g("delta"), g("S-T-O"),
                    g("APmag") if "APmag" in d else g("T-mag")))
    return np.array(out), hdr


def observer_table(command, start, stop, step="1h", observer="@" + CONF["naif"]):
    """Like observer_radec, but on a regular grid (START/STOP/STEP, UT). Returns jd (UT), array (N, 6)."""
    p = {"COMMAND": f"'{command}'", "EPHEM_TYPE": "OBSERVER", "CENTER": f"'{observer}'",
         "START_TIME": f"'{start}'", "STOP_TIME": f"'{stop}'", "STEP_SIZE": f"'{step}'", "TIME_TYPE": "UT",
         "CAL_FORMAT": "JD", "QUANTITIES": "'1,9,19,20,24'", "ANG_FORMAT": "DEG", "EXTRA_PREC": "YES"}
    t = _hz(p)
    hdr = [h.strip() for h in t.split("$$SOE")[0].strip().splitlines()[-2].split(",")]
    jd, out = [], []
    for l in _soe(t):
        d = dict(zip(hdr, [x.strip() for x in l.split(",")]))
        def g(k):
            try:
                return float(d.get(k, "nan"))
            except ValueError:
                return np.nan
        kjd = next(k for k in d if k.startswith("Date_"))
        kra = next(k for k in d if k.startswith("R.A."))
        kde = next(k for k in d if k.startswith("DEC"))
        jd.append(float(d[kjd]))
        out.append((g(kra), g(kde), g("r"), g("delta"), g("S-T-O"), g("APmag") if "APmag" in d else g("T-mag")))
    return np.array(jd), np.array(out)


# ---------------------------------------------------------------- 2-body
def ecl_to_eq(v):
    c, s = np.cos(EPS), np.sin(EPS)
    x, y, z = v[..., 0], v[..., 1], v[..., 2]
    return np.stack([x, c * y - s * z, s * y + c * z], axis=-1)


def kepler_xyz(a, e, i, om, w, ma0, epoch, jd):
    """Heliocentric ecliptic J2000 positions for elliptic orbits. Angles in deg. Broadcasts over objects x times."""
    a, e, i, om, w, ma0, epoch = (np.asarray(x, float)[:, None] for x in (a, e, i, om, w, ma0, epoch))
    jd = np.asarray(jd, float)[None, :]
    n = K_GAUSS / a ** 1.5
    M = np.deg2rad(ma0) + n * (jd - epoch)
    E = M.copy()
    for _ in range(30):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    xp = a * (np.cos(E) - e)
    yp = a * np.sqrt(1 - e * e) * np.sin(E)
    i, om, w = np.deg2rad(i), np.deg2rad(om), np.deg2rad(w)
    co, so, ci, si, cw, sw = np.cos(om), np.sin(om), np.cos(i), np.sin(i), np.cos(w), np.sin(w)
    x = (co * cw - so * sw * ci) * xp + (-co * sw - so * cw * ci) * yp
    y = (so * cw + co * sw * ci) * xp + (-so * sw + co * cw * ci) * yp
    z = (sw * si) * xp + (cw * si) * yp
    return np.stack([x, y, z], axis=-1)


def hg_mag(H, G, r, delta, alpha_deg):
    a = np.deg2rad(alpha_deg)
    t = np.tan(a / 2)
    p1 = np.exp(-3.33 * t ** 0.63)
    p2 = np.exp(-1.87 * t ** 1.22)
    return H + 5 * np.log10(r * delta) - 2.5 * np.log10((1 - G) * p1 + G * p2)


def radec_from_vec(v):
    x, y, z = v[..., 0], v[..., 1], v[..., 2]
    ra = np.rad2deg(np.arctan2(y, x)) % 360
    dec = np.rad2deg(np.arctan2(z, np.hypot(x, y)))
    return ra, dec
