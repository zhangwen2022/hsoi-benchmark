"""Installable, noninteractive deformable-mirror benchmark entry point."""
import argparse
import csv
from datetime import datetime
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np
from jsonschema import ValidationError

from .surface_config import load_config
from .surface_optics import facet_arrays, trace


def export(path,columns,data):
    with path.open("w",encoding="utf-8-sig",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(data)


def ratio(numerator,denominator):
    return np.divide(numerator,denominator,out=np.full(len(denominator),np.nan),where=denominator>0)


def fraction(value):
    return float(value) if np.isfinite(value) else ""


def turns(first,second):
    return np.rad2deg(np.arctan2(np.linalg.norm(np.cross(first,second),axis=1),
                                np.einsum("ij,ij->i",first,second)))


def write_state(output,name,mesh,nodes,result):
    nf,tf=np.asarray(mesh.facet_ids)[mesh.node_facet],np.asarray(mesh.facet_ids)[mesh.triangle_facet]
    export(output/f"{name}_nodes.csv",
           ("node_id","facet_id","enu_x_m","enu_y_m","enu_z_m","dx_m","dy_m","dz_m"),
           ((nid,facet,*pos,*delta) for nid,facet,pos,delta in zip(mesh.node_ids,nf,nodes,nodes-mesh.nodes)))
    export(output/f"{name}_triangles.csv",
           ("triangle_id","facet_id","area_m2","projected_area_m2","nx","ny","nz",
            "sampled","first_exterior_hits","forward_crossing_hits","first_exterior_fraction","forward_crossing_fraction"),
           ((tid,f,float(a),float(p),*n,int(k),int(e),int(w),fraction(ef),fraction(wf))
            for tid,f,a,p,n,k,e,w,ef,wf in zip(
                mesh.triangle_ids,tf,result.faces.area,result.projected_area,result.faces.normal,
                result.samples,result.exterior_count,result.forward_count,
                ratio(result.exterior_count,result.samples),ratio(result.forward_count,result.samples))))
    np.savez_compressed(output/f"{name}_preview_rays.npz",**result.preview)


def run_case(case,output,figures=True):
    started=datetime.now().astimezone()
    output=Path(output)
    if output.exists():
        raise ValueError(f"output path already exists: {output}; choose a new --output path")
    mesh=case.mesh
    results={name:trace(mesh,case.states[name],case.sun,case.receiver,case.samples,case.seed)
             for name in ("reference","deformed")}
    output.mkdir(parents=True,exist_ok=False)
    export(output/"connectivity.csv",("triangle_id","facet_id","node_a","node_b","node_c"),
           ((name,mesh.facet_ids[facet],*(mesh.node_ids[i] for i in nodes))
            for name,facet,nodes in zip(mesh.triangle_ids,mesh.triangle_facet,mesh.cells)))
    facets={}
    for name in ("reference","deformed"):
        result=results[name]
        facets[name]=facet_arrays(mesh,result)
        write_state(output,name,mesh,case.states[name],result)
    ref,new=results["reference"],results["deformed"]
    rotation=turns(ref.faces.normal,new.faces.normal)
    first0,first1=(ratio(r.exterior_count,r.samples) for r in (ref,new))
    fwd0,fwd1=(ratio(r.forward_count,r.samples) for r in (ref,new))
    export(output/"triangle_comparison.csv",("triangle_id","facet_id","local_normal_turn_deg",
           "first_exterior_loss_pp","forward_crossing_loss_pp"),
           ((i,mesh.facet_ids[f],float(t),fraction(a),fraction(b)) for i,f,t,a,b in
            zip(mesh.triangle_ids,mesh.triangle_facet,rotation,100*(first0-first1),100*(fwd0-fwd1))))
    keys=list(facets["reference"])
    facet_columns=keys+["first_exterior_fraction","forward_crossing_fraction"]
    all_rows=[]
    for j,facet in enumerate(mesh.facet_ids):
        row=[facet]
        grants=[]
        for name in ("reference","deformed"):
            f=facets[name]
            e,w=(ratio(f[k],f["projected_area"])[j] for k in ("exterior_weight","forward_weight"))
            counts={"samples","exterior_count","forward_count"}
            row += [int(f[k][j]) if k in counts else float(f[k][j]) for k in keys]+[fraction(e),fraction(w)]
            grants.append([e,w])
        row += [fraction(100*(x-y)) for x,y in zip(*grants)]
        all_rows.append(row)
    export(output/"facet_comparison.csv",["facet_id"]+
           [f"{state}_{k}" for state in ("reference","deformed") for k in facet_columns]
           +["first_exterior_loss_pp","forward_crossing_loss_pp"],all_rows)
    az_edges,z_edges=np.linspace(-180,180,73),np.linspace(-case.receiver.height/2,case.receiver.height/2,55)
    export(output/"receiver_bins.csv",("state","policy","az_lo_deg","az_hi_deg","z_lo_relative_m","z_hi_relative_m","unweighted_count"),
           ((name,policy,az_edges[i],az_edges[i+1],z_edges[j],z_edges[j+1],int(r.receiver_bins[k,i,j]))
            for name,r in results.items() for k,policy in enumerate(("first_exterior","forward_crossing_model"))
            for i,j in np.ndindex(r.receiver_bins[k].shape)))
    states={}
    for name,r in results.items():
        states[name]=dict(first_exterior_fraction=r.exterior_fraction,forward_crossing_fraction=r.forward_fraction,
                          first_exterior_hits=int(r.exterior_count.sum()),forward_crossing_hits=int(r.forward_count.sum()),
                          rays=int(r.samples.sum()), surface_area_m2=float(r.faces.area.sum()),
                          projected_area_m2=float(r.projected_area.sum()),trace_seconds=r.elapsed_s,
                          max_nodal_offset_m=float(np.linalg.norm(case.states[name]-mesh.nodes,axis=1).max()))
    report=dict(**case.actual_config,software_version=version("hsoi-benchmark"),python=sys.version.split()[0],
                numpy=np.__version__,started=started.isoformat(),facets=len(mesh.facet_ids),triangles=len(mesh.cells),
                nodes=len(mesh.nodes),states=states,max_normal_change_deg=float(rotation.max()),
                first_exterior_loss_pp=100*(ref.exterior_fraction-new.exterior_fraction),
                forward_crossing_loss_pp=100*(ref.forward_fraction-new.forward_fraction),
                assumptions={"source":"parallel point-direction sun, unit reflectance, no sunshape or errors",
                             "visibility":"front illumination only; no blocking, shadowing or multiple reflection",
                             "weight":"deformed area times positive illumination cosine, split within each triangle",
                             "forward_crossing_model":"analytic native-like sidewall policy; direct path does not run SolTrace",
                             "caps":"open", "wall_histogram":"unweighted sample counts"},
                figures=figures)
    if figures:
        from .surface_plots import render
        render(case,results,rotation,first0-first1,output)
    report["finished"]=datetime.now().astimezone().isoformat()
    (output/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    return report


def main(argv=None):
    parser=argparse.ArgumentParser(description="Trace a configured deformable mirror surface and compare two states")
    parser.add_argument("--config",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--paper-angles",action="store_true",help="interpret the supplied receiver Z relative to the rotation datum")
    parser.add_argument("--no-figures",action="store_true",help="save numeric outputs only")
    args=parser.parse_args(argv)
    try:
        case=load_config(args.config,args.paper_angles)
        report=run_case(case,args.output,not args.no_figures)
    except ValidationError as exc:
        where=".".join(map(str,exc.absolute_path)) or "pose document"
        parser.error(f"{where}: {exc.message}")
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(f"HSOI {report['software_version']}: {report['facets']} facets, {report['triangles']} triangles, {case.samples:,} rays/state")
    for name,row in report["states"].items():
        print(f"{name:9} first exterior {row['first_exterior_fraction']:.6%}  "
              f"forward crossing model {row['forward_crossing_fraction']:.6%}  {row['trace_seconds']:.3f}s tracing")
    print(f"Completed {report['finished']} | analytical direct trace")


if __name__=="__main__":
    main()
