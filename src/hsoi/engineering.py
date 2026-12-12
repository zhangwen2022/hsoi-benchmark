"""Literature-parameterized rectangular facets with prescribed rigid poses."""
from dataclasses import dataclass
from importlib.resources import files
import json
from math import atan2, cos, degrees, radians, sin

import numpy as np

from .geometry import Frame, rotation_x, rotation_y
from .scene import Facet

UP = np.array([0., 0., 1.])


def params():
    return json.loads(files("hsoi").joinpath("engineering_parameters.json").read_text(encoding="utf-8"))


def unit(vector):
    vector = np.asarray(vector, dtype=float)
    length = np.linalg.norm(vector)
    if not np.isfinite(length) or length <= 1e-15:
        raise ValueError("expected finite nonzero vector")
    return vector / length


def panel_basis(normal):
    right = unit(np.cross(UP, normal))
    upward = np.cross(normal, right)
    return np.column_stack([right, upward, normal])


@dataclass(frozen=True)
class Tracking:
    sun: np.ndarray
    normal: np.ndarray
    elevation: float
    azimuth: float


@dataclass(frozen=True)
class Cylinder:
    center: np.ndarray
    radius: float
    height: float


@dataclass(frozen=True)
class EngineeringCase:
    time: str
    mode: str
    focus: str
    sun: np.ndarray
    panel: Frame
    cylinder: Cylinder
    facets: tuple
    fields: tuple


def tracking(time, rise=None):
    p = params()
    solar = p["solar"][time]
    elevation, azimuth = (radians(solar[k]) for k in ("altitude_deg", "azimuth_deg"))
    sun = np.array([cos(elevation)*sin(azimuth), cos(elevation)*cos(azimuth), sin(elevation)])
    if rise is None:
        rise = p["receiver_above_ground_m"] - p["mirror_axis_above_ground_m"]
    reflected_center = unit([0., -p["north_offset_m"], rise])
    normal = unit(sun + reflected_center)
    return Tracking(sun, normal, degrees(atan2(normal[2], np.linalg.norm(normal[:2]))),
                    degrees(atan2(normal[0], normal[1])))


def field(p, time, u, v):
    top_l, _, top_r, center, bottom_l, _, bottom_r = p["solar"][time]["mean_displacement_mm"]
    top = (top_l + top_r) / 2
    bottom = (bottom_l + bottom_r) / 2
    edge_minus_center = (top + bottom) / 2 - center
    translation = center + edge_minus_center * (.65*u*u + .35*v*v) + (top-bottom)*.5*v
    right_turn = p["rotation_about_right_scale_deg"] * (.45 - .55*v)
    up_turn = p["rotation_about_up_scale_deg"] * u
    return translation, right_turn, up_turn


def case(time, mode, focus="common"):
    if mode not in ("none", "translation", "rotation", "combined"):
        raise ValueError("unknown deformation case")
    if focus not in ("common", "independent"):
        raise ValueError("unknown focus convention")
    p = params()
    t = tracking(time)
    panel = Frame([0, p["north_offset_m"], 0], panel_basis(t.normal))
    receiver_z = p["receiver_above_ground_m"] - p["mirror_axis_above_ground_m"]
    receiver = Cylinder(np.array([0., 0., receiver_z]), p["receiver_radius_m"], p["receiver_height_m"])
    w, h = p["facet_right_m"], p["facet_up_m"]
    facets, fields = [], []
    for row in range(p["rows"]):
        for column in range(p["columns"]):
            i = row*p["columns"] + column + 1
            u, v = (column-3)/3, (2-row)/2
            center = panel.points([u*3*(w+p["gap_m"]), v*2*(h+p["gap_m"]), 0])
            basis = panel.basis
            if focus == "independent":
                basis = panel_basis(unit(t.sun + unit(receiver.center - center)))
            shift, rx, ry = field(p, time, u, v)
            shift = shift if mode in ("translation", "combined") else 0.
            rx, ry = (rx, ry) if mode in ("rotation", "combined") else (0., 0.)
            frame = Frame(center + shift/1000*t.normal, basis @ rotation_x(rx) @ rotation_y(ry))
            facets.append(Facet(f"F{i:02}", frame, w, h))
            turn_deg = degrees(atan2(np.linalg.norm(np.cross(basis[:, 2], frame.basis[:, 2])),
                                     basis[:, 2] @ frame.basis[:, 2]))
            fields.append(dict(facet=i, row=row+1, column=column+1, u=u, v=v, offset_mm=shift,
                               turn_right_deg=rx, turn_up_deg=ry, normal_turn_deg=turn_deg))
    return EngineeringCase(time, mode, focus, t.sun, panel, receiver, tuple(facets), tuple(fields))
