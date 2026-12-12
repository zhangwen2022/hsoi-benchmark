"""Vectorized triangle-stratified optical sampling for a vertical open cylinder."""
from dataclasses import dataclass
from time import perf_counter

import numpy as np

from .surface import measures, require
from .vertical_cylinder import assess


@dataclass(frozen=True)
class SurfaceResult:
    faces: object
    samples: np.ndarray
    exterior_count: np.ndarray
    forward_count: np.ndarray
    projected_area: np.ndarray
    exterior_weight: np.ndarray
    forward_weight: np.ndarray
    exterior_fraction: float
    forward_fraction: float
    receiver_bins: np.ndarray
    preview: dict
    elapsed_s: float


def allocate(projected, count):
    active=np.flatnonzero(projected>0)
    require(len(active)>0,"no front-illuminated triangles")
    require(count>=len(active),f"ray budget must be at least illuminated triangle count ({len(active)})")
    extra=(count-len(active))*(projected[active]/projected[active].sum())
    assigned=np.floor(extra).astype(np.int64)
    remainder=count-len(active)-int(assigned.sum())
    order=np.argsort(-(extra-assigned),kind="stable")
    assigned[order[:remainder]]+=1
    allocation=np.zeros(len(projected),dtype=np.int64)
    allocation[active]=1+assigned
    return allocation


def trace(mesh,nodes,sun,receiver,count,seed,chunk_size=24576,preview_size=720):
    start=perf_counter()
    sun=np.asarray(sun,dtype=float)
    require(sun.shape==(3,) and np.isfinite(sun).all() and abs(np.linalg.norm(sun)-1.)<1e-10,
            "sun must be a unit vector toward the source")
    require(all(isinstance(v,(int,np.integer)) and not isinstance(v,(bool,np.bool_))
                for v in (count,seed,chunk_size,preview_size)) and count>0 and 0<=seed<2**32
            and chunk_size>0 and preview_size>=0,"invalid integer ray count, seed, chunk size or preview size")
    faces=measures(mesh,nodes)
    normal_dot=faces.normal@sun
    projected=faces.area*np.maximum(normal_dot,0.)
    require(np.isfinite(projected).all() and np.isfinite(projected.sum()),
            "projected area overflows; verify model scale and units")
    outgoing=2.*normal_dot[:,None]*faces.normal-sun
    samples=allocate(projected,count)
    ends=np.cumsum(samples)
    triangles=nodes[mesh.cells]
    ex=np.zeros(len(samples),dtype=np.int64)
    fw=np.zeros_like(ex)
    wall=np.zeros((2,72,54),dtype=np.int64)
    rng=np.random.default_rng(seed)
    preview_points=np.linspace(0,count-1,min(preview_size,count),dtype=np.int64)
    preview={"start":[],"direction":[],"exterior_t":[],"forward_t":[]}
    for first in range(0,count,chunk_size):
        last=min(first+chunk_size,count)
        index=np.searchsorted(ends,np.arange(first,last),side="right")
        random=rng.random((last-first,2))
        radial=np.sqrt(random[:,0])
        bary=np.column_stack([1.-radial,radial*(1.-random[:,1]),radial*random[:,1]])
        p=np.einsum("ij,ijk->ik",bary,triangles[index])
        directions=outgoing[index]
        hits=assess(p,directions,receiver.center,receiver.radius,receiver.height)
        forward=np.isfinite(hits.native_t)
        ex+=np.bincount(index[hits.exterior],minlength=len(ex))
        fw+=np.bincount(index[forward],minlength=len(fw))
        for j,(accepted,parameters) in enumerate(((hits.exterior,hits.exterior_t),(forward,hits.native_t))):
            position=p[accepted]+parameters[accepted,None]*directions[accepted]-receiver.center
            theta=np.rad2deg(np.arctan2(position[:,0],position[:,1]))
            hist,_,_=np.histogram2d(theta,position[:,2],bins=(72,54),
                range=((-180,180),(-receiver.height/2,receiver.height/2)))
            wall[j]+=hist.astype(np.int64)
        q=preview_points[(preview_points>=first)&(preview_points<last)]-first
        for key,values in (("start",p),("direction",directions),("exterior_t",hits.exterior_t),("forward_t",hits.native_t)):
            preview[key].append(values[q])
    require(int(samples.sum())==count,"allocation does not conserve sample count")
    require(np.all(ex<=fw) and np.all(fw<=samples),"invalid intersection ledger")
    ew=np.divide(projected*ex,samples,out=np.zeros_like(projected),where=samples>0)
    fwgt=np.divide(projected*fw,samples,out=np.zeros_like(projected),where=samples>0)
    require(np.array_equal(wall.sum(axis=(1,2)),[ex.sum(),fw.sum()]),"receiver histogram does not reconcile to hits")
    total=projected.sum()
    return SurfaceResult(faces,samples,ex,fw,projected,ew,fwgt,float(ew.sum()/total),float(fwgt.sum()/total),
                         wall,{k:np.concatenate(v) for k,v in preview.items()},perf_counter()-start)


def facet_arrays(mesh,result):
    index=mesh.triangle_facet
    def sum_by(weights):
        return np.bincount(index,weights=weights,minlength=len(mesh.facet_ids))
    return {name:sum_by(getattr(result,name)) for name in
            ("samples","exterior_count","forward_count","projected_area","exterior_weight","forward_weight")}
