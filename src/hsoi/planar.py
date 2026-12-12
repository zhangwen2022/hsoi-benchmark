"""Analytical checks for the deliberately axis-aligned projected fixtures."""
import numpy as np

from .scene import receiver, validate

SUN_TRAVEL = np.array([0., 0., -1.])
POINT_TOL_M = 1e-8
VECTOR_TOL = 1e-8
RAY_COUNT = 6000


def reflect(normal):
    return SUN_TRAVEL - 2 * (SUN_TRAVEL @ normal) * normal


def project(points, direction, receiver_z):
    distances = (receiver_z - points[:, 2]) / direction[2]
    return points + distances[:, None] * direction


def reference(doc):
    facets, screen = validate(doc), receiver(doc)
    results, incident_bounds = [], []
    lo, hi = screen.bounds()
    for facet in facets:
        normal = facet.frame.basis[:, 2]
        corners = facet.corners()
        outgoing = reflect(normal)
        if (not np.allclose(facet.frame.basis[:, 1], [0, 1, 0], atol=1e-12, rtol=0)
                or normal[2] <= 0 or outgoing[2] <= 0 or np.max(corners[:, 2]) >= screen.center[2]):
            raise ValueError("benchmark requires upward-facing Y-tilted facets reflecting to a higher plane")
        a, b = corners[:, :2].min(0), corners[:, :2].max(0)
        for other_a, other_b in incident_bounds:
            if np.all(np.minimum(b, other_b) >= np.maximum(a, other_a)):
                raise ValueError("incident facet projections must be disjoint")
        incident_bounds.append((a, b))
        projected = project(corners, outgoing, screen.center[2])[:, :2]
        a, b = projected.min(0), projected.max(0)
        overlap = np.maximum(0, np.minimum(b, hi) - np.maximum(a, lo))
        fraction = float(np.prod(overlap) / np.prod(b - a))
        results.append(dict(facet=facet.identifier, incident_area=float(facet.width * facet.height * normal[2]),
                            hit_probability=fraction))
    total = sum(r["incident_area"] for r in results)
    for result in results:
        result["weight"] = result["incident_area"] / total
    return results
