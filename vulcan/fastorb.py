"""Numba Kepler propagation with light-time correction (elliptic orbits, e < 0.9)."""
import numpy as np
import numba as nb

K = 0.01720209895
C = 173.1446326846693
EPS = np.deg2rad(84381.448 / 3600)


@nb.njit(parallel=True, fastmath=False, cache=True)
def apparent(a, e, inc, om, w, ma0, epoch, t, obs):
    """Observer-to-object ICRF vectors (n, m, 3) with light time, and heliocentric object positions at emission
    (n, m, 3). Elements: AU, deg (ecliptic J2000); epoch (n,) JD; t (m,) JD; obs (m, 3) heliocentric ICRF AU."""
    n = a.shape[0]; m = t.shape[0]
    rel = np.empty((n, m, 3)); hel = np.empty((n, m, 3))
    ce, se = np.cos(EPS), np.sin(EPS)
    for k in nb.prange(n):
        i_ = np.deg2rad(inc[k]); O = np.deg2rad(om[k]); W = np.deg2rad(w[k])
        co, so, ci, si, cw, sw = np.cos(O), np.sin(O), np.cos(i_), np.sin(i_), np.cos(W), np.sin(W)
        P1 = co * cw - so * sw * ci; P2 = so * cw + co * sw * ci; P3 = sw * si
        Q1 = -co * sw - so * cw * ci; Q2 = -so * sw + co * cw * ci; Q3 = cw * si
        nn = K / a[k] ** 1.5
        ee = e[k]; b = a[k] * np.sqrt(1 - ee * ee)
        for j in range(m):
            tt = t[j]
            for it in range(3):
                M = np.deg2rad(ma0[k]) + nn * (tt - epoch[k])
                E = M + ee * np.sin(M)
                for _ in range(8):
                    E -= (E - ee * np.sin(E) - M) / (1 - ee * np.cos(E))
                xp = a[k] * (np.cos(E) - ee); yp = b * np.sin(E)
                x = P1 * xp + Q1 * yp; y = P2 * xp + Q2 * yp; z = P3 * xp + Q3 * yp
                X = x; Y = ce * y - se * z; Z = se * y + ce * z
                dx = X - obs[j, 0]; dy = Y - obs[j, 1]; dz = Z - obs[j, 2]
                tt = t[j] - np.sqrt(dx * dx + dy * dy + dz * dz) / C
            rel[k, j, 0] = dx; rel[k, j, 1] = dy; rel[k, j, 2] = dz
            hel[k, j, 0] = X; hel[k, j, 1] = Y; hel[k, j, 2] = Z
    return rel, hel


# Same code compiled without threads: for one or a few orbits (orbit fits call this thousands of times) the thread
# start-up of the parallel version costs 10-20x the work. Results are bit-identical (checked). Not cached: a cache
# entry would share the name and line of `apparent`.
apparent_serial = nb.njit(parallel=False, fastmath=False)(apparent.py_func)
