"""Independent small-mesh comparison with the separately obtained native runtime."""
import json
import os
from pathlib import Path
from time import perf_counter

import numpy as np
from jsonschema import ValidationError

from .engineering import unit
from .engineering_trace import CYLINDER_BASIS
from .geometry import Frame, soltrace_orientation
from .soltrace import COMMIT, external_api, require
from .surface import measures
from .vertical_cylinder import assess


def compare(mesh,nodes,sun,receiver,count,seed,runtime,output):
    require(len(mesh.cells)<=1000,"native comparison is limited to 1000 triangles")
    require(1<=seed<=65535 and count>=len(mesh.cells),"invalid native seed or sample count")
    runtime=Path(runtime).resolve()
    output=Path(output).resolve()
    require(not output.exists(),f"output path already exists: {output}; choose a new --output path")
    api,binary=external_api(runtime)
    output.mkdir(parents=True,exist_ok=False)
    system=api.PySolTrace()
    system.add_sun().position=api.Point(*sun)
    system.sun.point_source=False
    system.is_sunshape=system.is_surface_errors=False
    system.num_ray_hits=count
    system.max_rays_traced=count*100

    def stage():
        value=system.add_stage()
        value.is_multihit=value.is_virtual=value.is_tracethrough=False
        return value

    def optic(label,reflectivity):
        value=system.add_optic(label)
        value.front.reflectivity=value.back.reflectivity=reflectivity
        for side in (value.front,value.back):
            side.transmissivity=side.spec_error=side.slope_error=0.
        return value

    def place(element,frame,surface_optic):
        element.position=api.Point(*frame.origin)
        element.aim=api.Point(*(frame.origin+frame.basis[:,2]))
        element.zrot=soltrace_orientation(frame.basis)[2]
        element.interaction=2
        element.optic=surface_optic

    mirror_stage=stage()
    perfect=optic("synthetic_triangular_reflector",1.)
    m=measures(mesh,nodes)
    require(np.all(m.normal@sun>0),"native fixture requires every triangle to face the incident beam")
    vertices=nodes[mesh.cells]
    for corners,center,n in zip(vertices,m.center,m.normal):
        right=unit(corners[1]-corners[0])
        frame=Frame(center,np.column_stack([right,np.cross(n,right),n]))
        element=mirror_stage.add_element()
        place(element,frame,perfect)
        uv=frame.local_points(corners)[:,:2]
        element.aperture_irr_triangle(*uv.ravel())
        element.surface_flat()
    sink=stage().add_element()
    place(sink,Frame(receiver.center-receiver.radius*CYLINDER_BASIS[:,2],CYLINDER_BASIS),
          optic("synthetic_wall_absorber",0.))
    sink.aperture_singleax_curve(0.,0.,receiver.height)
    sink.surface_cylindrical(receiver.radius)
    system.write_soltrace_input_file(str(output/"scene.stinput"))
    mapping={i+1:key for i,key in enumerate(mesh.triangle_ids)}
    (output/"triangle_mapping.json").write_text(json.dumps(mapping,indent=2),encoding="utf-8")
    old=Path.cwd()
    try:
        os.chdir(runtime)
        start=perf_counter()
        return_count=system.run(seed=seed,as_power_tower=False,nthread=1)
        elapsed=perf_counter()-start
    finally:
        os.chdir(old)
    raw=system.raydata
    raw.to_csv(output/"native_rays.csv.gz",index=False,compression="gzip")
    reflected=raw.loc[raw.stage==1].set_index("number").sort_index()
    wall=raw.loc[raw.stage==2].set_index("number").sort_index()
    require(len(raw)==return_count==2*count and len(reflected)==len(wall)==count,"native stages do not account for requested rays")
    require(reflected.index.is_unique and reflected.index.equals(wall.index),"native ray IDs disagree")
    require(set(reflected.element)==set(mapping) and set(wall.element)<={-1,0},"native triangle or wall event codes disagree")
    ix=reflected.element.to_numpy(dtype=int)-1
    cols=["loc_x","loc_y","loc_z"]
    vec=["cos_x","cos_y","cos_z"]
    origins=reflected[cols].to_numpy()
    incoming=reflected[vec].to_numpy()
    directions=wall[vec].to_numpy()
    vertices=vertices[ix]
    normals=m.normal[ix]
    direction_res=float(np.linalg.norm(directions-(2*(normals@sun)[:,None]*normals-sun),axis=1).max())
    in_res=float(np.linalg.norm(incoming+sun,axis=1).max())
    # Independent edge half-plane checks at the native points, on each actual triangle.
    local=origins[:,None,:]-vertices
    edge=np.roll(vertices,-1,axis=1)-vertices
    plane=float(abs(np.sum(local[:,0,:]*normals,axis=1)).max())
    signed=np.einsum("ijk,ik->ij",np.cross(edge,local),normals)/np.linalg.norm(edge,axis=2)
    require(plane<=1e-7 and signed.min()>=-1e-7,"native mirror point outside its assigned triangle")
    require(max(in_res,direction_res)<=1e-8,"native incident or reflected direction differs")
    geom=assess(origins,directions,receiver.center,receiver.radius,receiver.height)
    observed=wall.element.to_numpy()==-1
    prediction=np.isfinite(geom.native_t)
    diff=prediction!=observed
    require(not (diff & ~geom.boundary).any(),"native hit classification differs away from a boundary")
    retained=observed & prediction
    residual=float(np.linalg.norm(wall[cols].to_numpy()[retained]-(origins[retained]+
                  geom.native_t[retained,None]*directions[retained]),axis=1).max(initial=0.))
    require(residual<=1e-6,"native receiver positions differ from independently predicted crossing")
    data=[]
    for j,facet in enumerate(mesh.facet_ids):
        group=mesh.triangle_facet[ix]==j
        data.append(dict(facet=facet,reflected=int(group.sum()),native_hits=int((group&observed).sum()),
                         first_exterior_hits=int((group&geom.exterior).sum())))
    metrics=dict(rays=count,seed=seed,stage_rows=return_count,triangles=len(mesh.cells),
                 launched=int(system.sunstats["nsunrays"]),second_stage_native_fraction=float(observed.mean()),
                 exterior_rule_on_native_rays_fraction=float(geom.exterior.mean()),first_exterior_hits=int(geom.exterior.sum()),
                 native_hits=int(observed.sum()),facet_records=data,native_policy_mismatches=int(diff.sum()),
                 boundary_rays=int(geom.boundary.sum()),worst_direction_residual=direction_res,
                 worst_receiver_residual_m=residual,worst_mirror_plane_residual_m=plane,elapsed_s=elapsed,
                 upstream_commit=COMMIT,engine_binary_sha256=binary)
    (output/"native_summary.json").write_text(json.dumps(metrics,indent=2),encoding="utf-8")
    return metrics


def main(argv=None):
    import argparse
    from .surface_config import load_config

    parser=argparse.ArgumentParser(description="Compare a small configured mesh in external SolTrace")
    parser.add_argument("--config",required=True,type=Path)
    parser.add_argument("--runtime",required=True,type=Path)
    parser.add_argument("--output",required=True,type=Path)
    parser.add_argument("--state",choices=("reference","deformed"),default="deformed")
    parser.add_argument("--rays",type=int,default=28000)
    parser.add_argument("--seed",type=int,default=1439)
    args=parser.parse_args(argv)
    try:
        scene=load_config(args.config)
        result=compare(scene.mesh,scene.states[args.state],scene.sun,scene.receiver,args.rays,args.seed,args.runtime,args.output)
    except ValidationError as exc:
        where=".".join(map(str,exc.absolute_path)) or "pose document"
        parser.error(f"{where}: {exc.message}")
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
