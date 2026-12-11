"""Sidereal alignment between HI-1A frames and star removal by subtracting an aligned median of neighbours."""
import numpy as np
from scipy.ndimage import map_coordinates
from . import frames

N = 1024


def _grid(step=32):
    g = np.arange(0, N + step, step, dtype=float)
    g[-1] = N - 1
    return g


def mapping(h_to, h_from, step=32):
    """For every pixel of frame `h_to`, the (y, x) pixel in frame `h_from` that sees the same RA/Dec.
    Computed on a coarse grid and bilinearly interpolated (the mapping is smooth)."""
    wt, wf = frames.wcs_radec(h_to), frames.wcs_radec(h_from)
    g = _grid(step)
    gx, gy = np.meshgrid(g, g)
    ra, dec = wt.pixel_to_world_values(gx, gy)
    fx, fy = wf.world_to_pixel_values(ra, dec)
    # interpolate coarse map to full grid
    yy, xx = np.mgrid[0:N, 0:N].astype(float)
    cy = np.interp(yy[:, 0], g, np.arange(len(g)))
    cx = np.interp(xx[0], g, np.arange(len(g)))
    CY, CX = np.meshgrid(cy, cx, indexing="ij")
    mx = map_coordinates(fx, [CY, CX], order=1)
    my = map_coordinates(fy, [CY, CX], order=1)
    return my, mx


def warp(img, my, mx, order=1):
    return map_coordinates(img, [my, mx], order=order, mode="constant", cval=np.nan)


def smooth_background(img, box=16):
    """Fast large-scale background: median in box x box blocks, bilinearly interpolated back to full size."""
    n0, n1 = img.shape[0] // box, img.shape[1] // box
    b = np.nanmedian(img[:n0 * box, :n1 * box].reshape(n0, box, n1, box), axis=(1, 3))
    cy = (np.arange(img.shape[0]) + 0.5) / box - 0.5
    cx = (np.arange(img.shape[1]) + 0.5) / box - 0.5
    CY, CX = np.meshgrid(cy, cx, indexing="ij")
    return map_coordinates(b, [CY, CX], order=1, mode="nearest")


def star_subtract(stack, hdrs, k, offsets=(-12, -9, -6, 6, 9, 12)):
    """Subtract the median of sidereally aligned neighbour frames (k+offsets) from frame k.
    Offsets are in frames (~40 min each), chosen so that a moving object has left its own footprint."""
    refs = []
    for o in offsets:
        j = k + o
        if 0 <= j < len(stack):
            my, mx = mapping(hdrs[k], hdrs[j])
            refs.append(warp(stack[j], my, mx))
    ref = np.nanmedian(np.array(refs), axis=0)
    return stack[k] - ref, ref


# ---------------------------------------------------------------- phase-matched reference (production)
from scipy.ndimage import spline_filter


def coarse_map(h_to, h_from, ys, xs):
    """Pixel (y, x) in frame h_from seen at pixel grid (ys, xs) of h_to (coarse)."""
    gx, gy = np.meshgrid(xs, ys)
    ra, dec = frames.wcs_radec(h_to).pixel_to_world_values(gx, gy)
    fx, fy = frames.wcs_radec(h_from).world_to_pixel_values(ra, dec)
    return fy, fx


def _fine(coarse, ys, xs, y0, y1, x0, x1):
    cy = np.interp(np.arange(y0, y1), ys, np.arange(len(ys)))
    cx = np.interp(np.arange(x0, x1), xs, np.arange(len(xs)))
    CY, CX = np.meshgrid(cy, cx, indexing="ij")
    return map_coordinates(coarse, [CY, CX], order=1)


def star_subtract_pm(raw, filt, hdrs, k, region, tile=64, nsel=7, tol=0.15, dmin=6, dmax=36):
    """Star subtraction on `region` (y0,y1,x0,x1) of frame k. For each tile, the reference is the median of the
    `nsel` neighbour frames (dmin <= |j-k| <= dmax) whose star shift is closest to a whole pixel, warped with cubic
    splines (`filt` = spline-prefiltered frames, or None to prefilter on demand). Returns diff, ref (region shape)."""
    y0, y1, x0, x1 = region
    ys = np.arange(y0, y1 + 32, 32, dtype=float); ys[-1] = min(ys[-1], y1 - 1)
    xs = np.arange(x0, x1 + 32, 32, dtype=float); xs[-1] = min(xs[-1], x1 - 1)
    cand = [j for j in range(len(raw)) if dmin <= abs(j - k) <= dmax]
    cmaps = {j: coarse_map(hdrs[k], hdrs[j], ys, xs) for j in cand}
    H, W = y1 - y0, x1 - x0
    ref = np.full((H, W), np.nan, np.float32)
    fine = {}
    tys = range(0, H, tile); txs = range(0, W, tile)
    for ty in tys:
        for tx in txs:
            cy, cx = y0 + min(ty + tile // 2, H - 1), x0 + min(tx + tile // 2, W - 1)
            iy, ix = np.argmin(abs(ys - cy)), np.argmin(abs(xs - cx))
            sc = []
            for j in cand:
                fy, fx = cmaps[j]
                dy, dx = fy[iy, ix] - ys[iy], fx[iy, ix] - xs[ix]
                sc.append((max(abs(dy - round(dy)), abs(dx - round(dx))), abs(j - k), j))
            sc.sort()
            sel = [j for ph, _, j in sc[:nsel] if ph <= tol] or [j for _, _, j in sc[:3]]
            parts = []
            for j in sel:
                if j not in fine:
                    fy, fx = cmaps[j]
                    my, mx = _fine(fy, ys, xs, y0, y1, x0, x1), _fine(fx, ys, xs, y0, y1, x0, x1)
                    f = filt[j] if filt is not None else spline_filter(raw[j].astype(np.float64), order=3)
                    fine[j] = map_coordinates(f, [my, mx], order=3, prefilter=False, mode="constant",
                                              cval=np.nan).astype(np.float32)
                parts.append(fine[j][ty:ty + tile, tx:tx + tile])
            ref[ty:ty + tile, tx:tx + tile] = np.nanmedian(np.array(parts), axis=0)
    d = raw[k][y0:y1, x0:x1] - ref
    return d, ref
