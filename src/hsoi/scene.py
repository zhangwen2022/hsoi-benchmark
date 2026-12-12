"""Decode and validate the public-format candidate inputs."""
from dataclasses import dataclass
from importlib.resources import files
import json
from math import isfinite
from pathlib import Path

import numpy as np
from jsonschema import Draft7Validator

from .geometry import Frame, finite_array


@dataclass(frozen=True)
class Facet:
    identifier: str
    frame: Frame
    width: float
    height: float

    def corners(self):
        return self.frame.points(np.array([[-1,-1,0], [1,-1,0], [1,1,0], [-1,1,0]])
                                 * [self.width/2, self.height/2, 0])


@dataclass(frozen=True)
class Receiver:
    center: np.ndarray
    width: float
    height: float

    def bounds(self):
        half = np.array([self.width, self.height]) / 2
        return self.center[:2] - half, self.center[:2] + half


def sizes(row):
    dimensions = (float(row["width_m"]), float(row["height_m"]))
    if not all(map(isfinite, dimensions)):
        raise ValueError("dimensions must be finite")
    return dimensions


def validate(doc):
    schema = json.loads(files("hsoi.schema").joinpath("facet_pose_v1.json").read_text(encoding="utf-8"))
    Draft7Validator.check_schema(schema)
    Draft7Validator(schema).validate(doc)
    ids = set()
    facets = []
    for row in doc["facets"]:
        if row["id"] in ids:
            raise ValueError(f"duplicate facet id {row['id']}")
        ids.add(row["id"])
        basis = np.column_stack([row["right"], row["up"], row["outward_normal"]])
        facets.append(Facet(row["id"], Frame(row["center_m"], basis), *sizes(row)))
    if "receiver" in doc:
        receiver(doc)
    return facets


def receiver(doc):
    row = doc["receiver"]
    return Receiver(finite_array(row["center_m"], (3,)), *sizes(row))


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))
