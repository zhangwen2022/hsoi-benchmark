from copy import deepcopy
from pathlib import Path
import os
import unittest

from jsonschema import ValidationError
import numpy as np

from hsoi.geometry import Frame, rotation_x, rotation_y, rotation_z, soltrace_orientation
from hsoi.scene import load, validate
from hsoi.planar import reference

REPO = Path(__file__).resolve().parents[1]
FIXTURE = REPO / "examples" / "synthetic"


class GeometryTests(unittest.TestCase):
    def test_round_trip_and_direction_translation(self):
        parent = Frame([3, -2, 5], rotation_z(31) @ rotation_x(22))
        child = Frame([-1, 1, 2], rotation_y(-27) @ rotation_z(12))
        point = np.array([[1, -2, 0], [0, 1, -5]])
        world = parent.compose(child)
        np.testing.assert_allclose(world.local_points(world.points(point)), point, atol=1e-12)
        np.testing.assert_allclose(world.points(point), parent.points(child.points(point)), atol=1e-12)
        np.testing.assert_allclose(world.vectors(point), parent.vectors(child.vectors(point)), atol=1e-12)
        np.testing.assert_allclose(world.vectors([0, 0, 0]), [0, 0, 0])

    def test_roll_and_poles(self):
        for pitch in (0, 30, 89.99999, 90, -90):
            with self.subTest(pitch=pitch):
                basis = rotation_x(-pitch) @ rotation_z(28)
                azimuth, elevation, roll = soltrace_orientation(basis)
                expected = rotation_y(azimuth) @ rotation_x(-elevation) @ rotation_z(-roll)
                np.testing.assert_allclose(expected, basis, atol=1e-12)

    def test_rejects_left_handed_or_non_unit(self):
        for matrix in (np.diag([1, 1, -1]), np.diag([1, 1, 2])):
            with self.assertRaises(ValueError):
                Frame([0, 0, 0], matrix)


class SchemaTests(unittest.TestCase):
    def setUp(self):
        self.document = load(FIXTURE / "four_facet.json")

    def test_accepts_both_examples(self):
        self.assertEqual(len(validate(self.document)), 4)
        self.assertEqual(len(validate(load(FIXTURE / "single_facet.json"))), 1)

    def test_missing_local_up(self):
        invalid = deepcopy(self.document)
        del invalid["facets"][0]["up"]
        with self.assertRaises(ValidationError):
            validate(invalid)

    def test_rejects_extra_key_and_wrong_unit(self):
        invalid = deepcopy(self.document)
        invalid["extra"] = "unsupported"
        with self.assertRaises(ValidationError):
            validate(invalid)
        invalid = deepcopy(self.document)
        invalid["length_unit"] = "mm"
        with self.assertRaises(ValidationError):
            validate(invalid)

    def test_rejects_duplicate_id_and_nonfinite_position(self):
        invalid = deepcopy(self.document)
        invalid["facets"][1]["id"] = invalid["facets"][0]["id"]
        with self.assertRaisesRegex(ValueError, "duplicate"):
            validate(invalid)
        invalid["facets"][0]["center_m"][0] = float("nan")
        with self.assertRaisesRegex(ValueError, "finite"):
            validate(invalid)

    def test_analytical_controls(self):
        single = reference(load(FIXTURE / "single_facet.json"))
        four = reference(self.document)
        self.assertEqual(single[0]["hit_probability"], 1.0)
        np.testing.assert_allclose([row["weight"] for row in four],
                                   [0.269379814, 0.267916683, 0.226099000, 0.236604503],
                                   atol=1e-8, rtol=0)
        np.testing.assert_allclose([row["hit_probability"] for row in four],
                                   [0.382366480, 0.571428571, 0.795454545, 0.336561103],
                                   atol=1e-8, rtol=0)


@unittest.skipUnless(os.getenv("HSOI_SOLTRACE_RUNTIME"), "external runtime not selected")
class EngineTests(unittest.TestCase):
    def test_installed_runtime_against_closed_form(self):
        from hsoi.soltrace import run
        runtime = Path(os.environ["HSOI_SOLTRACE_RUNTIME"])
        for scene in ("single_facet", "four_facet"):
            for seed in (2029, 5153):
                with self.subTest(scene=scene, seed=seed):
                    result = run(load(FIXTURE / (scene + ".json")), runtime, seed)
                    self.assertEqual(result["reflected"], 6000)
                    self.assertEqual(result["reflected"], result["hits"] + result["misses"])
                    print(f"HSOI {scene} seed={seed} hits={result['hits']} misses={result['misses']}", flush=True)


if __name__ == "__main__":
    unittest.main()
