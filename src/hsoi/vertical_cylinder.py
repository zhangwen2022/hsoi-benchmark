"""Geometric chord construction for a finite, open, +Z-axis cylinder."""
from dataclasses import dataclass

import numpy as np

FORWARD_M = 1e-9
EDGE_M = 1e-6


@dataclass(frozen=True)
class Crossings:
    exterior: np.ndarray
    exterior_t: np.ndarray
    native_t: np.ndarray
    far: np.ndarray
    boundary: np.ndarray


def assess(positions, directions, center, radius, height):
    """Return first exterior and first forward in-range side crossings separately.

    Ray parameters have metre units when directions are unit vectors.
    """
    origin = np.asarray(center, dtype=float)
    if origin.shape != (3,) or not np.isfinite(origin).all():
        raise ValueError("cylinder center must be a finite XYZ triple")
    p = np.asarray(positions, dtype=float) - origin
    d = np.asarray(directions, dtype=float)
    if p.ndim != 2 or p.shape[1] != 3 or p.shape != d.shape:
        raise ValueError("expected matching N-by-3 positions and directions")
    if (not np.isfinite([radius,height]).all() or radius <= 0 or height <= 0
            or not (np.isfinite(p).all() and np.isfinite(d).all())):
        raise ValueError("invalid cylinder or ray input")
    if np.any(np.linalg.norm(d, axis=1) <= 1e-14):
        raise ValueError("ray direction must be nonzero")
    horiz = np.linalg.norm(d[:, :2], axis=1)
    nonaxial = horiz > 1e-14
    compass = np.divide(d[:, :2], horiz[:, None], out=np.zeros_like(d[:, :2]), where=nonaxial[:, None])
    run_to_chord = -np.sum(p[:, :2] * compass, axis=1)
    # 2D signed perpendicular distance. This avoids subtracting two large squared lengths.
    cross_track = p[:, 0] * compass[:, 1] - p[:, 1] * compass[:, 0]
    chord_half_sq = (radius - abs(cross_track)) * (radius + abs(cross_track))
    real = nonaxial & (chord_half_sq >= 0)
    half = np.sqrt(np.maximum(0, chord_half_sq))
    near = np.divide(run_to_chord-half, horiz, out=np.zeros_like(horiz), where=nonaxial)
    far = np.divide(run_to_chord+half, horiz, out=np.zeros_like(horiz), where=nonaxial)
    z_near, z_far = p[:, 2] + near*d[:, 2], p[:, 2] + far*d[:, 2]
    near_ok = real & (near > FORWARD_M) & (abs(z_near) <= height/2)
    far_ok = real & (far > FORWARD_M) & (abs(z_far) <= height/2)
    start_outside = np.linalg.norm(p[:, :2], axis=1) > radius + FORWARD_M
    exterior = near_ok & start_outside & (chord_half_sq > 1e-12)
    native_t = np.where(near_ok, near, np.where(far_ok, far, np.nan))
    boundary = nonaxial & ((abs(abs(cross_track)-radius) <= EDGE_M) |
                (real & ((near > 0) & (abs(abs(z_near)-height/2) <= EDGE_M) |
                         (far > 0) & (abs(abs(z_far)-height/2) <= EDGE_M))))
    return Crossings(exterior, np.where(exterior, near, np.nan), native_t, ~near_ok & far_ok, boundary)
