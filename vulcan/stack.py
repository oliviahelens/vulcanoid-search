"""Two-level shift-and-stack.

Level 1 ("sub-stacks"): within each short sub-window of S frames (~4 h), sum frames shifted along every
linear velocity on a grid (bilinear interpolation). Curvature is negligible over a sub-window.

Level 2 ("tracks"): a trial track over the full window is a list of (integer offset, velocity cell) per sub-window.
For every pixel of a tile, sum the matching sub-stack pixels and keep the best track.

Frames are expected to be star-subtracted, matched-filtered and divided by their local noise, so each frame is in
S/N units; a stack of N frames is divided by sqrt(N).
"""
import numpy as np
import numba as nb

FRAME_DT = 40.0 / 1440.0          # nominal HI-1 cadence (days); velocities are in px per FRAME_DT
from . import CONF, SCCONF


def grids(sc=None):
    """Velocity grids (px / frame) of a spacecraft (default: this run's)."""
    c = SCCONF[sc] if sc else CONF
    return (np.round(np.arange(c["u_grid"][0], c["u_grid"][1] + 1e-9, 0.2), 3),
            np.round(np.arange(c["v_grid"][0], c["v_grid"][1] + 1e-9, 0.2), 3))


U_GRID, V_GRID = grids()     # x (along ecliptic), y; HI-1A: u -3.4..4.0, v -1.4..1.4


def cells(sc=None):
    U, V = np.meshgrid(*grids(sc), indexing="ij")
    return U.ravel().astype(np.float32), V.ravel().astype(np.float32)


def cell_index(u, v):
    iu = np.clip(np.round((u - U_GRID[0]) / 0.2).astype(int), 0, len(U_GRID) - 1)
    iv = np.clip(np.round((v - V_GRID[0]) / 0.2).astype(int), 0, len(V_GRID) - 1)
    ok = (u >= U_GRID[0] - 0.1) & (u <= U_GRID[-1] + 0.1) & (v >= V_GRID[0] - 0.1) & (v <= V_GRID[-1] + 0.1)
    return iu * len(V_GRID) + iv, ok


@nb.njit(parallel=True, fastmath=True, cache=True)
def substack(frames, dt, us, vs, out):
    """frames (S,H,W) f4; dt (S,) time offsets from the sub-window reference, in frame units;
    us, vs (C,) velocities; out (C,H,W) f4. out[c,y,x] = sum_j frames[j](x + u dt_j, y + v dt_j)."""
    S, H, W = frames.shape
    C = us.shape[0]
    for c in nb.prange(C):
        o = out[c]
        o[:, :] = 0.0
        for j in range(S):
            sx = us[c] * dt[j]
            sy = vs[c] * dt[j]
            ix = int(np.floor(sx)); iy = int(np.floor(sy))
            fx = sx - ix; fy = sy - iy
            w00 = (1 - fx) * (1 - fy); w01 = fx * (1 - fy); w10 = (1 - fx) * fy; w11 = fx * fy
            f = frames[j]
            for y in range(max(0, -iy), min(H, H - iy - 1)):
                yy = y + iy
                for x in range(max(0, -ix), min(W, W - ix - 1)):
                    xx = x + ix
                    o[y, x] += w00 * f[yy, xx] + w01 * f[yy, xx + 1] + w10 * f[yy + 1, xx] + w11 * f[yy + 1, xx + 1]


@nb.njit(parallel=True, fastmath=True, cache=True)
def track_max(sub, tiles, mot_start, mot_c, mot_ox, mot_oy, T, best, arg):
    """sub (NS,C,H,W); tiles (NT,2) tile origins (y0,x0); motions for tile t are mot_*[mot_start[t]:mot_start[t+1]],
    each (NS,) cell index and integer offsets. best/arg (H,W) receive the max stacked value and its motion index."""
    NS, C, H, W = sub.shape
    for t in nb.prange(tiles.shape[0]):
        y0 = tiles[t, 0]; x0 = tiles[t, 1]
        for m in range(mot_start[t], mot_start[t + 1]):
            for y in range(y0, min(y0 + T, H)):
                for x in range(x0, min(x0 + T, W)):
                    acc = 0.0
                    for s in range(NS):
                        yy = y + mot_oy[m, s]; xx = x + mot_ox[m, s]
                        if yy >= 0 and yy < H and xx >= 0 and xx < W:
                            acc += sub[s, mot_c[m, s], yy, xx]
                    if acc > best[y, x]:
                        best[y, x] = acc
                        arg[y, x] = m
