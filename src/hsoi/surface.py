"""Shared-node triangular surfaces and prescribed kinematics in metres."""
import csv
from dataclasses import dataclass
from math import ceil
from pathlib import Path

import numpy as np

from .engineering import unit


@dataclass(frozen=True)
class Mesh:
    nodes: np.ndarray
    cells: np.ndarray
    node_ids: tuple
    triangle_ids: tuple
    facet_ids: tuple
    node_facet: np.ndarray
    triangle_facet: np.ndarray
    outward: np.ndarray
    local_uv: np.ndarray | None = None
    half_sizes: np.ndarray | None = None


@dataclass(frozen=True)
class FaceMeasures:
    area: np.ndarray
    normal: np.ndarray
    center: np.ndarray


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(value, label, minimum=None):
    require(not isinstance(value, bool), f"{label} must be a real number")
    try:
        value = float(value)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{label} must be a finite real number") from exc
    require(np.isfinite(value), f"{label} must be finite")
    require(minimum is None or value >= minimum, f"{label} must be at least {minimum}")
    return value


def xyz(value, label):
    require(isinstance(value, (list, tuple, np.ndarray)) and np.shape(value) == (3,),
            f"{label} must be a finite XYZ triple")
    return np.array([number(v, f"{label} component {axis}") for v,axis in zip(value,"XYZ")])


def keys(obj, required, optional=()):
    require(isinstance(obj,dict), "expected a JSON object")
    require(set(required) <= set(obj) <= set(required)|set(optional),
            f"expected keys {tuple(required)} with optional {tuple(optional)}, got {tuple(obj)}")


def _key_index(values, label):
    require(all(isinstance(x,str) and x.strip() and x==x.strip() and "\x00" not in x for x in values),
            f"blank or malformed {label}")
    lookup = {value:i for i,value in enumerate(values)}
    require(len(lookup)==len(values), f"duplicate {label}")
    return lookup


def check_topology(mesh):
    require(len(mesh.cells)>0 and len(mesh.nodes)>0 and len(mesh.facet_ids)>0, "empty mesh")
    require(mesh.cells.ndim==2 and mesh.cells.shape[1]==3 and mesh.nodes.shape==(len(mesh.node_ids),3)
            and len(mesh.cells)==len(mesh.triangle_ids), "unsupported mesh dimensions")
    require(np.issubdtype(mesh.cells.dtype,np.integer) and mesh.cells.min()>=0
            and mesh.cells.max()<len(mesh.nodes), "illegal connectivity index")
    require(len(mesh.node_facet)==len(mesh.nodes) and len(mesh.triangle_facet)==len(mesh.cells)
            and mesh.node_facet.min()>=0 and mesh.triangle_facet.min()>=0
            and mesh.node_facet.max()<len(mesh.facet_ids) and mesh.triangle_facet.max()<len(mesh.facet_ids),
            "illegal facet index")
    require(np.array_equal(mesh.node_facet[mesh.cells], np.broadcast_to(mesh.triangle_facet[:,None],mesh.cells.shape)),
            "triangle connects nodes outside its facet")
    for identifiers,label in ((mesh.node_ids,"node ID"),(mesh.triangle_ids,"element ID"),(mesh.facet_ids,"facet ID")):
        _key_index(identifiers,label)
    sorted_cells = np.sort(mesh.cells,axis=1)
    require((np.diff(sorted_cells,axis=1)>0).all(),"repeated node in triangle")
    require(len(np.unique(sorted_cells,axis=0))==len(mesh.cells),"duplicate triangle connectivity")
    require(np.unique(mesh.cells).size==len(mesh.nodes),"unused nodes")
    require(np.unique(mesh.triangle_facet).size==len(mesh.facet_ids),"facet without triangles")
    edges = np.column_stack([mesh.cells.reshape(-1),mesh.cells[:,[1,2,0]].reshape(-1)])
    _, inverse, incidence = np.unique(np.sort(edges,axis=1),axis=0,return_inverse=True,return_counts=True)
    require(not (incidence>2).any(),"non-manifold edge")
    balance = np.bincount(inverse,weights=np.where(edges[:,0]<edges[:,1],1.,-1.))
    require(np.all(balance[incidence==2]==0),"inconsistent edge winding")
    require(mesh.outward.shape==(len(mesh.facet_ids),3) and np.allclose(
        np.linalg.norm(mesh.outward,axis=1),1.,atol=1e-10,rtol=0), "invalid declared outward normal")


def measures(mesh, nodes):
    nodes = np.asarray(nodes,dtype=float)
    require(nodes.shape==mesh.nodes.shape and np.isfinite(nodes).all(), "non-finite or wrong-size node array")
    corners = nodes[mesh.cells]
    a,b = corners[:,1]-corners[:,0],corners[:,2]-corners[:,0]
    area_vec = np.cross(a,b)
    twice_area = np.linalg.norm(area_vec,axis=1)
    lim = np.maximum(np.sum(a*a,axis=1),np.sum(b*b,axis=1))*1e-12
    require(np.isfinite(twice_area).all() and (twice_area>lim).all(), "degenerate triangle")
    normal = area_vec/twice_area[:,None]
    require(np.all(np.einsum("ij,ij->i",normal,mesh.outward[mesh.triangle_facet])>1e-10),
            "triangle winding is inconsistent with declared facet outward normal")
    return FaceMeasures(twice_area/2,normal,corners.mean(axis=1))


def build_mesh(facets, step):
    """Create shared rectangular grids. Every cell is split along the same diagonal."""
    step = number(step,"mesh step",1e-6)
    facets = tuple(facets)
    require(bool(facets), "at least one facet is required")
    aspect = [(number(f.width,"facet width",1e-6)/step,number(f.height,"facet height",1e-6)/step) for f in facets]
    require(all(max(pair) <= 1_000_000 for pair in aspect),
            "generated mesh exceeds 2,000,000 triangles; increase source.grid_m or use smaller facets")
    divisions = [(ceil(nx-1e-12),ceil(ny-1e-12)) for nx,ny in aspect]
    require(sum(2*nx*ny for nx,ny in divisions) <= 2_000_000,
            "generated mesh exceeds 2,000,000 triangles; increase source.grid_m or use fewer facets")
    nodes,cells,uvs,nf,tf,outward,half = [],[],[],[],[],[],[]
    ids,tids = [],[]
    offset=0
    for i,(f,(nx,ny)) in enumerate(zip(facets,divisions)):
        require(1<=nx and 1<=ny,"invalid facet grid")
        x,y=np.meshgrid(np.linspace(-f.width/2,f.width/2,nx+1),np.linspace(-f.height/2,f.height/2,ny+1))
        uv=np.column_stack([x.ravel(),y.ravel()])
        nodes.append(f.frame.points(np.column_stack([uv,np.zeros(len(uv))])))
        uvs.append(uv)
        base=np.arange((nx+1)*(ny+1)).reshape(ny+1,nx+1)[:-1,:-1].ravel()+offset
        upper=base+nx+1
        faces=np.stack([np.column_stack([base,base+1,upper+1]),np.column_stack([base,upper+1,upper])],axis=1).reshape(-1,3)
        cells.append(faces)
        nf.append(np.full(len(uv),i)); tf.append(np.full(len(faces),i))
        ids.extend(f"{f.identifier}:N{j+1}" for j in range(len(uv)))
        tids.extend(f"{f.identifier}:T{j+1}" for j in range(len(faces)))
        outward.append(f.frame.basis[:,2])
        half.append([f.width/2,f.height/2])
        offset+=len(uv)
    mesh=Mesh(np.concatenate(nodes),np.concatenate(cells),tuple(ids),tuple(tids),tuple(f.identifier for f in facets),
              np.concatenate(nf),np.concatenate(tf),np.asarray(outward),np.concatenate(uvs),np.asarray(half))
    check_topology(mesh)
    measures(mesh,mesh.nodes)
    return mesh


def rows(path, header):
    """Read a strict CSV header without accepting missing or overflow fields."""
    with Path(path).open(newline="",encoding="utf-8-sig") as stream:
        reader=csv.DictReader(stream,strict=True)
        try:
            require(reader.fieldnames==list(header),f"{Path(path).name}: expected CSV header {','.join(header)}")
            for row in reader:
                require(None not in row and all(v is not None for v in row.values()),
                        f"{Path(path).name}:{reader.line_num}: wrong field count")
                yield row
        except csv.Error as exc:
            raise ValueError(f"{Path(path).name}:{reader.line_num}: malformed CSV ({exc})") from exc


def read_mesh(node_path,cell_path,normal_path,z_offset):
    nd=list(rows(node_path,("node_id","facet_id","x_m","y_m","z_m")))
    tr=list(rows(cell_path,("triangle_id","facet_id","node_a","node_b","node_c")))
    nn=list(rows(normal_path,("facet_id","nx","ny","nz")))
    ids=tuple(d["node_id"] for d in nd)
    facet_ids=tuple(d["facet_id"] for d in nn)
    index=_key_index(ids,"node ID")
    facets=_key_index(facet_ids,"facet ID")
    try:
        cell=np.array([[index[d[k]] for k in ("node_a","node_b","node_c")] for d in tr],dtype=np.int64).reshape(-1,3)
        nf=np.array([facets[d["facet_id"]] for d in nd],dtype=np.int64)
        tf=np.array([facets[d["facet_id"]] for d in tr],dtype=np.int64)
    except KeyError as exc:
        raise ValueError(f"unknown node or facet in connectivity: {exc.args[0]}") from exc
    nodes=np.array([[number(d[k],k) for k in ("x_m","y_m","z_m")] for d in nd]).reshape(-1,3)
    nodes[:,2]+=z_offset
    outward=np.array([[number(d[k],k) for k in ("nx","ny","nz")] for d in nn])
    mesh=Mesh(nodes,cell,ids,tuple(d["triangle_id"] for d in tr),facet_ids,nf,tf,outward)
    check_topology(mesh)
    measures(mesh,mesh.nodes)
    return mesh


def read_displacements(path,mesh):
    index={node:i for i,node in enumerate(mesh.node_ids)}
    states={}
    seen=set()
    for row in rows(path,("state_id","node_id","dx_m","dy_m","dz_m")):
        state,node=row["state_id"],row["node_id"]
        require(state.strip()==state and state and node in index,"unknown node or empty displacement state ID")
        require((state,node) not in seen,"duplicate displacement for state and node")
        seen.add((state,node))
        if state not in states:
            states[state]=np.full_like(mesh.nodes,np.nan)
        states[state][index[node]]=[number(row[k],k) for k in ("dx_m","dy_m","dz_m")]
    for name,data in states.items():
        require(np.isfinite(data).all(),f"missing displacement for at least one node in state {name}")
    return states


def deform(mesh,spec):
    kind=spec.get("kind")
    if kind=="zero":
        keys(spec,("kind",))
        return mesh.nodes.copy()
    if kind=="translation":
        keys(spec,("kind","delta_m"))
        return mesh.nodes+xyz(spec["delta_m"],"translation")
    if kind=="rotation":
        keys(spec,("kind","axis_xyz","pivot_xyz_m","angle_deg"))
        axis=unit(xyz(spec["axis_xyz"],"rotation axis"))
        pivot=xyz(spec["pivot_xyz_m"],"rotation pivot")
        angle=np.deg2rad(number(spec["angle_deg"],"rotation angle"))
        r=mesh.nodes-pivot
        return pivot+r*np.cos(angle)+np.cross(axis,r)*np.sin(angle)+(r@axis)[:,None]*axis*(1-np.cos(angle))
    if kind in ("bend_u","bend_uv","saddle"):
        keys(spec,("kind","amplitude_m"))
        require(mesh.local_uv is not None and mesh.half_sizes is not None,
                "analytic fields require generated rectangular facets")
        u,v=(mesh.local_uv/mesh.half_sizes[mesh.node_facet]).T
        w={"bend_u":u*u,"bend_uv":.5*(u*u+v*v),"saddle":u*v}[kind]
        return mesh.nodes + number(spec["amplitude_m"],"local amplitude")*w[:,None]*mesh.outward[mesh.node_facet]
    raise ValueError(f"unknown analytic state {kind}")
