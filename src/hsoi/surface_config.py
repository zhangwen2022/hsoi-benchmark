"""JSON-driven geometry and neutral CSV displacement import."""
from dataclasses import dataclass
import json
from math import cos, radians, sin
from pathlib import Path

import numpy as np

from .engineering import Cylinder, UP, unit
from .geometry import Frame
from .scene import Facet, load, validate
from .surface import Mesh, build_mesh, deform, keys, measures, number, read_displacements, read_mesh, require, xyz


@dataclass(frozen=True)
class SurfaceCase:
    mesh: Mesh
    states: dict
    sun: np.ndarray
    receiver: Cylinder
    samples: int
    seed: int
    actual_config: dict


def integer(value,label,minimum,maximum):
    require(type(value) is int and minimum<=value<=maximum,f"{label} must be an integer in [{minimum}, {maximum}]")
    return value


def normal_frame(center, target, sun):
    normal=unit(unit(target-center)+sun)
    right=np.cross(UP,normal)
    if np.linalg.norm(right)<1e-14:
        right=np.array([1.,0,0])
    else:
        right=unit(right)
    return Frame(center,np.column_stack([right,np.cross(normal,right),normal]))


def datum_offset(label,height):
    require(label in ("rotation","ground"),"coordinate datum must be rotation or ground")
    return -height if label=="ground" else 0.


def coordinates(value,datum,height):
    return xyz(value,"coordinate") + [0.,0.,datum_offset(datum,height)]


def input_path(base,filename,field):
    require(isinstance(filename,str) and filename.strip()==filename and bool(filename),
            f"{field} must be a nonempty file path")
    return base/filename


def array_mesh(config, base, height, receiver, sun):
    keys(config,("kind","focus","datum","grid_m"),("center_xyz_m","rows","columns","facet_width_m",
         "facet_height_m","gap_right_m","gap_up_m","poses_json"))
    focus=config["focus"]
    require(focus in ("common","independent","user"),"invalid initial focus mode")
    if focus=="user":
        keys(config,("kind","focus","datum","grid_m","poses_json"))
        facets=validate(load(input_path(base,config["poses_json"],"poses_json")))
        shift=[0.,0.,datum_offset(config["datum"],height)]
        facets=[Facet(f.identifier,Frame(f.frame.origin+shift,f.frame.basis),f.width,f.height) for f in facets]
    else:
        keys(config,("kind","focus","datum","grid_m","center_xyz_m","rows","columns","facet_width_m","facet_height_m"),
             ("gap_right_m","gap_up_m"))
        m,n=integer(config["rows"],"rows",1,1000),integer(config["columns"],"columns",1,1000)
        require(m*n<=10000,"array exceeds 10000 facets")
        w,h=number(config["facet_width_m"],"facet width",1e-6),number(config["facet_height_m"],"facet height",1e-6)
        gx=number(config.get("gap_right_m",0.),"horizontal gap",0.)
        gy=number(config.get("gap_up_m",0.),"vertical gap",0.)
        center=coordinates(config["center_xyz_m"],config["datum"],height)
        panel=normal_frame(center,receiver.center,sun)
        facets=[]
        for j in range(m):
            for i in range(n):
                center=panel.points([(i-(n-1)/2)*(w+gx),((m-1)/2-j)*(h+gy),0.])
                orientation=panel.basis if focus=="common" else normal_frame(center,receiver.center,sun).basis
                facets.append(Facet(f"F{j*n+i+1:02d}",Frame(center,orientation),w,h))
    return build_mesh(facets,config["grid_m"])


def load_config(path, paper_angles=False, patch=None):
    path=Path(path).resolve()
    config=json.loads(path.read_text(encoding="utf-8-sig"))
    if patch:
        patch(config)
    keys(config,("schema","length_unit","axis_height_above_ground_m","sun","receiver","source","states","sampling"),
         ("receiver_height_mode",))
    require(config["schema"]=="hsoi-surface-v1" and config["length_unit"]=="m","schema hsoi-surface-v1 requires length_unit m")
    height=number(config["axis_height_above_ground_m"],"axis height",0.)
    s=config["sun"]
    keys(s,("altitude_deg","azimuth_deg"))
    alt=number(s["altitude_deg"],"sun altitude",0.)
    require(alt<=90,"sun altitude must be ≤90 degrees")
    a,g=radians(alt),radians(number(s["azimuth_deg"],"sun azimuth"))
    sun=np.array([cos(a)*sin(g),cos(a)*cos(g),sin(a)])
    rec=config["receiver"]
    keys(rec,("center_xyz_m","datum","radius_m","height_m"))
    mode="paper_angles" if paper_angles else config.get("receiver_height_mode","physical")
    require(mode in ("physical","paper_angles"),"unknown receiver_height_mode")
    datum_offset(rec["datum"],height)
    datum=rec["datum"] if mode=="physical" else "rotation"
    receiver=Cylinder(coordinates(rec["center_xyz_m"],datum,height),number(rec["radius_m"],"receiver radius",1e-6),
                      number(rec["height_m"],"receiver height",1e-6))
    src=config["source"]
    require(isinstance(src,dict) and src.get("kind") in ("array","fe_csv"),"source kind must be array or fe_csv")
    fields={}
    if src["kind"]=="array":
        mesh=array_mesh(src,path.parent,height,receiver,sun)
    else:
        keys(src,("kind","datum","nodes_csv","triangles_csv","outward_csv","displacements_csv"))
        mesh=read_mesh(*(input_path(path.parent,src[k],k) for k in ("nodes_csv","triangles_csv","outward_csv")),
                       datum_offset(src["datum"],height))
        fields=read_displacements(input_path(path.parent,src["displacements_csv"],"displacements_csv"),mesh)
    keys(config["states"],("reference","deformed"))
    states={}
    for name,spec in config["states"].items():
        require(isinstance(spec,dict),"state definition must be an object")
        if spec.get("kind")=="fe":
            keys(spec,("kind","state_id"))
            require(isinstance(spec["state_id"],str) and spec["state_id"] in fields,
                    f"unknown displacement state {spec['state_id']}")
            states[name]=mesh.nodes+fields[spec["state_id"]]
        else:
            states[name]=deform(mesh,spec)
        measures(mesh,states[name])
    sample=config["sampling"]
    keys(sample,("rays","seed"))
    samples=integer(sample["rays"],"samples",1,25_000_000)
    seed=integer(sample["seed"],"random seed",0,2**32-1)
    info=dict(config=config,effective_receiver_height_mode=mode,calculation_datum="rotation_level_ENU",
              receiver_center_rotation_m=receiver.center.tolist(),
              receiver_center_ground_m=(receiver.center+[0.,0.,height]).tolist(),sun_toward_enu=sun.tolist())
    return SurfaceCase(mesh,states,sun,receiver,samples,seed,info)
