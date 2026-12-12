"""Rigid-frame operations. Basis vectors are columns."""
from dataclasses import dataclass
from math import atan2, cos, degrees, hypot, radians, sin

import numpy as np


def finite_array(value, shape):
    array = np.array(value, dtype=float)
    if array.shape != shape or not np.isfinite(array).all():
        raise ValueError(f"expected finite array of shape {shape}")
    return array


def rotation_x(angle):
    c, s = cos(radians(angle)), sin(radians(angle))
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]], dtype=float)


def rotation_y(angle):
    c, s = cos(radians(angle)), sin(radians(angle))
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]], dtype=float)


def rotation_z(angle):
    c, s = cos(radians(angle)), sin(radians(angle))
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]], dtype=float)


@dataclass(frozen=True)
class Frame:
    origin: np.ndarray
    basis: np.ndarray

    def __post_init__(self):
        origin = finite_array(self.origin, (3,))
        basis = finite_array(self.basis, (3, 3))
        if not np.allclose(basis.T @ basis, np.eye(3), atol=1e-10, rtol=0) or np.linalg.det(basis) <= 0:
            raise ValueError("basis must be orthonormal and right-handed")
        origin.setflags(write=False)
        basis.setflags(write=False)
        object.__setattr__(self, "origin", origin)
        object.__setattr__(self, "basis", basis)

    def vectors(self, local):
        return np.asarray(local) @ self.basis.T

    def points(self, local):
        return self.vectors(local) + self.origin

    def local_vectors(self, parent):
        return np.asarray(parent) @ self.basis

    def local_points(self, parent):
        return self.local_vectors(np.asarray(parent) - self.origin)

    def compose(self, child):
        return Frame(self.points(child.origin), self.basis @ child.basis)

    def express(self, parent_frame):
        """Express this pose in the given parent frame's local coordinates."""
        return Frame(parent_frame.local_points(self.origin), parent_frame.basis.T @ self.basis)


def soltrace_orientation(basis):
    """Return (alpha, beta, ZROT), in degrees, for the legacy aim convention."""
    nx, ny, nz = basis[:, 2]
    horizontal = hypot(nx, nz)
    alpha = degrees(atan2(nx, nz)) if horizontal > 1e-15 else 0.0
    beta = degrees(atan2(ny, horizontal))
    unrolled = rotation_y(alpha) @ rotation_x(-beta)
    right = unrolled.T @ basis[:, 0]
    return alpha, beta, -degrees(atan2(right[1], right[0]))
