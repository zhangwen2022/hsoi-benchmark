import unittest

import numpy as np

from hsoi.engineering import case, params, tracking
from hsoi.vertical_cylinder import assess


class EngineeringTests(unittest.TestCase):
    def test_numbering_and_pose(self):
        scene = case("0800", "none")
        facets = scene.facets
        self.assertEqual([f.identifier for f in facets], [f"F{i:02d}" for i in range(1, 36)])
        np.testing.assert_allclose(facets[17].frame.origin, scene.panel.origin, atol=1e-12)
        for f, uv in [(facets[0], (-4.98, 4)), (facets[6], (4.98, 4)), (facets[-1], (4.98, -4))]:
            np.testing.assert_allclose(scene.panel.local_points(f.frame.origin), (*uv, 0), atol=1e-12)
            self.assertEqual((f.width, f.height), (1.66, 2.00))
            self.assertAlmostEqual(np.linalg.det(f.frame.basis), 1)

    def test_tracking_datum_and_wrap(self):
        for time, entry in params()["solar"].items():
            t = tracking(time, rise=213.0)
            self.assertLess(abs(t.elevation - entry["normal_elevation_deg"]), .015)
            self.assertLess(abs(t.azimuth - entry["normal_azimuth_deg"]), .015)
            self.assertGreater(abs(tracking(time).elevation - t.elevation), .25)

    def test_deformation_switch_and_focus(self):
        normal, trans, turn, both = [case("1400", mode) for mode in ("none", "translation", "rotation", "combined")]
        for a, b, c, d in zip(normal.facets, trans.facets, turn.facets, both.facets):
            np.testing.assert_array_equal(a.frame.basis, b.frame.basis)
            np.testing.assert_array_equal(a.frame.origin, c.frame.origin)
            np.testing.assert_array_equal(d.frame.origin, b.frame.origin)
            np.testing.assert_array_equal(d.frame.basis, c.frame.basis)
        focused = case("1400", "none", "independent")
        for f in focused.facets:
            incoming = -focused.sun
            n = f.frame.basis[:, 2]
            ray = incoming - 2 * (incoming @ n) * n
            to_target = focused.cylinder.center - f.frame.origin
            np.testing.assert_allclose(ray, to_target / np.linalg.norm(to_target), atol=1e-12)

    def test_cylinder_boundaries(self):
        positions = [[-2,0,0], [-2,0,-2.5], [0,0,0], [-2,1,0], [-2,1.001,0],
                     [-2,.999,0], [-2,0,0], [-1,0,0], [-2,0,1], [-2,0,1.001]]
        vectors = [[1,0,0], [1,0,1], [1,0,0], [1,0,0], [1,0,0],
                   [1,0,0], [0,0,1], [1,0,0], [1,0,0], [1,0,0]]
        record = assess(positions, vectors, [0,0,0], 1, 2)
        np.testing.assert_array_equal(record.exterior, [1,0,0,0,0,1,0,0,1,0])
        np.testing.assert_array_equal(np.isfinite(record.native_t), [1,1,1,1,0,1,0,1,1,0])
        np.testing.assert_allclose(record.native_t[:4], [1,3,1,2])
        self.assertTrue(record.boundary[3] and record.boundary[8])
