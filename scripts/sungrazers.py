#!/usr/bin/env python3
"""Sungrazing (SOHO/STEREO) comets with perihelion in the search season: elements from the MPECs linked in the NRL
Sungrazer Project tables, positions seen from STEREO-A (two-body parabolic, light time) on an hourly grid.

  sungrazers.py [SC] [SEASON] -> results/known/sungrazers.npz (SC = A, default; season 2009, default),
                              sungrazers_<SC>.npz (STEREO-B), sungrazers[_<SC>]_<SEASON>.npz (other seasons):
                              names, jd, ra, dec, V=nan, kind='comet' 

JPL Horizons has orbits for only a few of these comets, so they are not in known_<CHUNK>.npz. Rows with no MPEC
link (many in 2010) take their elements from the comet's MPC object page.
Downloads are saved under data/catalogs/sungrazer/ and reused."""
import sys, re, html, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import numpy as np
import requests
from astropy.time import Time
from vulcan import DATA, REPO, SEASONS, ephem, link, sungrazer_file

# perihelion window and NRL tables per season: vulcan.SEASONS (2009: 2008-12-01 .. 2009-05-25, tables 2008, 2009)
CACHE = DATA / "catalogs" / "sungrazer"; CACHE.mkdir(parents=True, exist_ok=True)
MONTHS = {m: i + 1 for i, m in enumerate(["Jan", "Feb", "Mar", "Apr", "May", "June", "July", "Aug", "Sept", "Oct",
                                            "Nov", "Dec"])}


def get(url, name):
    f = CACHE / name
    if not f.exists():
        r = requests.get(url, timeout=120); r.raise_for_status()
        f.write_text(r.text); time.sleep(1.0)
    return f.read_text(errors="replace")


def table_rows(season="2009"):
    T0, T1 = SEASONS[season]["sg_window"]
    out = []
    for y in SEASONS[season]["sg_years"]:
        t = get(f"https://sungrazer.nrl.navy.mil/index.php/comets_table_{y}", f"table_{y}.html")
        for r in re.findall(r"<tr[^>]*>(.*?)</tr>", t, re.S)[1:]:
            cells = re.findall(r"<td[^>]*>(.*?)</td>", r, re.S)
            if len(cells) < 5:
                continue
            txt = [html.unescape(re.sub(r"<[^>]+>", " ", c)).split() for c in cells]
            date = txt[0][0] if txt[0] else ""
            if not (T0 <= date[:10] <= T1):
                continue
            desig = " ".join(txt[1][-2:])                      # e.g. "C/2009 A7"
            m = re.search(r'href="([^"]*mpec[^"]*)"', cells[4])
            out.append(dict(date=date, desig=desig, mpec=m.group(1) if m else None))
    return out


def packed(desig):
    """'C/2009 A7' -> 'CK09A070' (MPC packed form used in MPEC element tables)."""
    kind, rest = desig.split("/")
    yr, code = rest.split()
    cent = {"18": "I", "19": "J", "20": "K"}[yr[:2]]
    half, num = code[0], int(code[1:])
    if num < 100:
        n2 = f"{num:02d}"
    else:
        n2 = chr(ord("A") + num // 10 - 10) + str(num % 10)
    return f"{kind}{cent}{yr[2:]}{half}{n2}0"


def mpec_elements(url):
    url = url.replace("http://www.minorplanetcenter.net", "https://minorplanetcenter.net")
    t = get(url, url.rsplit("/", 1)[-1])
    t = html.unescape(re.sub(r"<[^>]+>", "", t))
    out = {}
    for l in t.splitlines():
        m = re.match(r"\s*([CPX][IJK]\d\d[A-Z][0-9A-Z]{2}[0-9a-z])\s+(\d{4}) (\w+)\.?\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)"
                     r"\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", l)
        if m:
            p, yr, mon, day, q, e, w, node, inc = m.groups()
            T = Time(f"{yr}-{MONTHS[mon.rstrip('.')]:02d}-01").jd - 1 + float(day)
            out[p] = dict(T=T, q=float(q), e=float(e), w=float(w), node=float(node), inc=float(inc))
    return out


def mpc_elements(desig):
    """Elements from the MPC object page (for comets whose NRL table row has no MPEC link), or None."""
    try:
        t = get("https://minorplanetcenter.net/db_search/show_object?object_id=" + desig.replace("/", "%2F").replace(" ", "+"),
                "obj_" + desig.replace("/", "_").replace(" ", "_") + ".html")
    except Exception:
        return None
    t = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", t)))
    num = lambda key: re.search(re.escape(key) + r" (-?[\d.]+)", t)
    keys = dict(T="perihelion JD", q="perihelion distance (AU)", e="eccentricity", w="argument of perihelion (°)",
                node="ascending node (°)", inc="inclination (°)")
    m = {k: num(v) for k, v in keys.items()}
    if not all(m.values()):
        return None
    return {k: float(v.group(1)) for k, v in m.items()}


def parabolic_eq(el, t):
    """Heliocentric ICRF position (n, 3) of a parabolic orbit at times t (n,)."""
    k = ephem.K_GAUSS
    M = (t - el["T"]) * k * np.sqrt(1 / (2 * el["q"] ** 3))
    D = 2 * np.sinh(np.arcsinh(1.5 * M) / 3)
    xp, yp = el["q"] * (1 - D ** 2), 2 * el["q"] * D
    O, W, I = np.deg2rad([el["node"], el["w"], el["inc"]])
    P = np.array([np.cos(O) * np.cos(W) - np.sin(O) * np.sin(W) * np.cos(I),
                  np.sin(O) * np.cos(W) + np.cos(O) * np.sin(W) * np.cos(I), np.sin(W) * np.sin(I)])
    Q = np.array([-np.cos(O) * np.sin(W) - np.sin(O) * np.cos(W) * np.cos(I),
                  -np.sin(O) * np.sin(W) + np.cos(O) * np.cos(W) * np.cos(I), np.cos(W) * np.sin(I)])
    return ephem.ecl_to_eq(xp[:, None] * P[None] + yp[:, None] * Q[None])


def main(sc="A", season="2009"):
    rows = table_rows(season)
    T0, T1 = SEASONS[season]["sg_window"]
    obs_pos, _ = link.observer_season(sc=sc, season=season)
    span = SEASONS[season]["span"]
    jd = np.arange(Time(span[0]).jd, Time(span[1]).jd - 0.5, 1 / 24)
    S = obs_pos(jd)
    names, ra_all, dec_all, missing = [], [], [], []
    for r in rows:
        el = mpec_elements(r["mpec"]).get(packed(r["desig"])) if r["mpec"] else None
        if el is None and "?" not in r["desig"]:              # no MPEC link in the NRL table: MPC object page
            el = mpc_elements(r["desig"])
        if el is None or abs(el["e"] - 1) > 0.01:
            missing.append(r["desig"]); continue
        tt = jd.copy()
        for _ in range(3):                                    # light time
            rel = parabolic_eq(el, tt) - S
            tt = jd - np.linalg.norm(rel, axis=1) / ephem.C_AU_D
        ra, dec = ephem.radec_from_vec(rel)
        names.append(r["desig"]); ra_all.append(ra); dec_all.append(dec)
    n = len(names)
    out = sungrazer_file(sc, season)
    np.savez_compressed(out, names=np.array(names), jd=jd,
                        ra=np.array(ra_all), dec=np.array(dec_all), V=np.full((n, len(jd)), np.nan),
                        kind=np.array(["comet"] * n))
    print(len(rows), "sungrazers with perihelion", T0, "-", T1, "; elements for", n, "; missing:", missing)


if __name__ == "__main__":
    main(sys.argv[1].upper() if len(sys.argv) > 1 else "A", sys.argv[2] if len(sys.argv) > 2 else "2009")
