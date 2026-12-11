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
    n = img.shape[0] // box
    b = np.nanmedian(img[:n * box, :n * box].reshape(n, box, n, box), axis=(1, 3))
    c = (np.arange(img.shape[0]) + 0.5) / box - 0.5
    CY, CX = np.meshgrid(c, c, indexing="ij")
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
