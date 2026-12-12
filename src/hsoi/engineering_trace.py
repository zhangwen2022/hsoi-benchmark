"""Trace literature-based synthetic poses in unmodified external CoreTrace."""
import json
import os
from pathlib import Path
from time import perf_counter

import numpy as np

from .engineering import Cylinder, EngineeringCase, case, unit
from .geometry import Frame, soltrace_orientation
from .scene import Facet
from .soltrace import COMMIT, external_api, require
from .vertical_cylinder import assess

POINT_TOL = 1e-7
DIRECTION_TOL = 1e-8
SINK_TOL = 1e-6
CYLINDER_BASIS = np.array([[1.,0,0], [0,0,-1.], [0,1.,0]])


def configure(module, scene, count):
    engine = module.PySolTrace()
    engine.add_sun().position = module.Point(*scene.sun)
    engine.sun.point_source = False
    engine.is_sunshape = engine.is_surface_errors = False
    engine.num_ray_hits = count
    engine.max_rays_traced = count*100

    def stage():
        value = engine.add_stage()
        value.is_multihit = value.is_virtual = value.is_tracethrough = False
        return value

    def optic(label, reflectivity):
        value = engine.add_optic(label)
        for side in (value.front, value.back):
            side.reflectivity = reflectivity
            side.transmissivity = side.slope_error = side.spec_error = 0.0
        return value

    def assign_pose(element, frame):
        element.position = module.Point(*frame.origin)
        element.aim = module.Point(*(frame.origin + frame.basis[:, 2]))
        element.zrot = soltrace_orientation(frame.basis)[2]
        element.interaction = 2

    mirrors = stage()
    ideal = optic("synthetic_ideal_reflector", 1.0)
    mapping = {}
    for facet in scene.facets:
        mirror = mirrors.add_element()
        assign_pose(mirror, facet.frame)
        mirror.aperture_rectangle(facet.width, facet.height)
        mirror.surface_flat()
        mirror.optic = ideal
        mapping[mirror.id+1] = facet.identifier
    cylinder_stage = stage()
    cylinder = cylinder_stage.add_element()
    target = scene.cylinder
    assign_pose(cylinder, Frame(target.center - target.radius*CYLINDER_BASIS[:, 2], CYLINDER_BASIS))
    cylinder.aperture_singleax_curve(0., 0., target.height)
    cylinder.surface_cylindrical(target.radius)
    cylinder.optic = optic("synthetic_ideal_absorber", 0.)
    return engine, mapping


def eval_ledger(raw, native_rows, launched, scene, mapping, count):
    mirror = raw.loc[raw.stage == 1].set_index("number").sort_index()
    receiver = raw.loc[raw.stage == 2].set_index("number").sort_index()
    require(native_rows == len(raw) == 2*count and len(mirror) == len(receiver) == count and launched >= count,
            f"native={native_rows} raw={len(raw)} samples={count} stages={len(mirror)}/{len(receiver)} sun={launched}")
    require(mirror.index.is_unique and receiver.index.is_unique and mirror.index.equals(receiver.index),
            "stage ledger IDs do not pair")
    require(set(mirror.element) == set(mapping) and set(receiver.element) <= {-1, 0},
            "unexpected facet allocation, absorption or miss identifier")
    xyz, velocity = ["loc_x", "loc_y", "loc_z"], ["cos_x", "cos_y", "cos_z"]
    start = mirror[xyz].to_numpy()
    incident = mirror[velocity].to_numpy()
    end = receiver[xyz].to_numpy()
    outgoing = receiver[velocity].to_numpy()
    require(all(np.isfinite(values).all() for values in (start, incident, end, outgoing)), "non-finite raw ray")
    incident_error = float(np.linalg.norm(incident + scene.sun, axis=1).max())
    require(incident_error <= DIRECTION_TOL, f"incident vector residual {incident_error:g}")
    observed = receiver.element.to_numpy() == -1
    target = scene.cylinder
    geometric = assess(start, outgoing, target.center, target.radius, target.height)
    predicted = np.isfinite(geometric.native_t)
    diff = predicted != observed
    require(not (diff & ~geometric.boundary).any(),
            f"{int(diff.sum())} native hit mismatches including {int((diff & ~geometric.boundary).sum())} away from boundary")
    same_hit = observed & predicted
    native_residual = float(np.linalg.norm(
        end[same_hit] - (start[same_hit] + outgoing[same_hit]*geometric.native_t[same_hit, None]), axis=1
    ).max(initial=0.))
    require(native_residual <= SINK_TOL, f"native crossing coordinate residual {native_residual:g}")
    hit_position = end[observed] - target.center
    radial = float(np.abs(np.linalg.norm(hit_position[:, :2], axis=1)-target.radius).max(initial=0.))
    height_error = float(np.maximum(0., np.abs(hit_position[:,2])-target.height/2).max(initial=0.))
    require(max(radial, height_error) <= SINK_TOL, "native hits outside cylindrical side")
    members = mirror.element.to_numpy()
    rows = []
    for number, facet in zip(mapping, scene.facets):
        mask = members == number
        local = facet.frame.local_points(start[mask])
        aperture_error = float((np.abs(local) - [facet.width/2, facet.height/2, 0]).max())
        require(aperture_error <= POINT_TOL, f"{facet.identifier} aperture residual {aperture_error:g}")
        n = facet.frame.basis[:,2]
        expected = -scene.sun + 2*(scene.sun @ n)*n
        direction_error = float(np.linalg.norm(outgoing[mask] - expected, axis=1).max())
        require(direction_error <= DIRECTION_TOL, f"{facet.identifier} direction residual {direction_error:g}")
        hits, native_hits, reflected = int(geometric.exterior[mask].sum()), int(observed[mask].sum()), int(mask.sum())
        rows.append(dict(facet=mapping[number], reflected=reflected, exterior_hits=hits,
                         exterior_misses=reflected-hits, native_hits=native_hits, native_misses=reflected-native_hits,
                         far_native_hits=int((observed & geometric.far & mask).sum()),
                         boundary_rays=int((geometric.boundary & mask).sum()),
                         native_policy_disagreements=int((diff & mask).sum()),
                         exterior_fraction=hits/reflected, native_fraction=native_hits/reflected,
                         max_direction_error=direction_error, max_aperture_error_m=aperture_error,
                         projected_area_m2=float(facet.width*facet.height*abs(scene.sun@facet.frame.basis[:,2]))))
    counts = ("reflected","exterior_hits","exterior_misses","native_hits","native_misses",
              "far_native_hits","boundary_rays","native_policy_disagreements")
    aggregate = {k: sum(r[k] for r in rows) for k in counts}
    aggregate["exterior_fraction"] = aggregate["exterior_hits"]/count
    aggregate["native_fraction"] = aggregate["native_hits"]/count
    aggregate["area_reweighted_fraction"] = float(np.average([r["exterior_fraction"] for r in rows],
                                                             weights=[r["projected_area_m2"] for r in rows]))
    diagnostics = dict(launched=launched, rows=native_rows, incident_error=incident_error, radial_error_m=radial,
                       native_intersection_error_m=native_residual, height_error_m=height_error)
    return rows, aggregate, diagnostics


def run(scene, runtime, count, seed, output):
    runtime, output = Path(runtime).resolve(), Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    module, binary_hash = external_api(runtime)
    engine, mapping = configure(module, scene, count)
    (output/"facet_map.json").write_text(json.dumps(mapping,indent=2), encoding="utf-8")
    (output/"scene_geometry.json").write_text(json.dumps(dict(
        time=scene.time, deformation=scene.mode, focus=scene.focus, sun_toward=scene.sun.tolist(),
        receiver=dict(center_m=scene.cylinder.center.tolist(), radius_m=scene.cylinder.radius, height_m=scene.cylinder.height),
        facets=[dict(id=f.identifier, center_m=f.frame.origin.tolist(), basis_columns=f.frame.basis.T.tolist(),
                     width_m=f.width, height_m=f.height, prescribed=field)
                for f,field in zip(scene.facets, scene.fields)]), indent=2), encoding="utf-8")
    engine.write_soltrace_input_file(str(output/"scene.stinput"))
    previous = Path.cwd()
    try:
        os.chdir(runtime)
        t0 = perf_counter()
        rows = engine.run(seed=seed, as_power_tower=False, nthread=1)
        elapsed = perf_counter()-t0
    finally:
        os.chdir(previous)
    native = engine.raydata
    native.to_csv(output/"intersections.csv.gz", compression="gzip", index=False)
    per_facet, result, diagnostics = eval_ledger(native, rows, int(engine.sunstats["nsunrays"]), scene, mapping, count)
    info = dict(time=scene.time, deformation=scene.mode, focus=scene.focus, seed=seed, sample=count, elapsed_s=elapsed,
                engine_commit=COMMIT, dll_sha256=binary_hash, **diagnostics, results=result, facets=per_facet)
    (output/"result.json").write_text(json.dumps(info,indent=2), encoding="utf-8")
    return info


def probe(label, start, reflected):
    """Small collimated optical fixture with analytically specified center ray."""
    sun = np.array([0.,0,1.])
    n = unit(sun + unit(reflected))
    right = unit(np.cross([0.,1.,0.], n))
    basis = np.column_stack([right, np.cross(n,right), n])
    frame = Frame(start, basis)
    cylinder = Cylinder(np.zeros(3), 1., 2.)
    return EngineeringCase(label, "none", "probe", sun, frame, cylinder,
                           (Facet("P1", frame, .00005, .00005),), ({},))


def main(argv=None):
    import argparse

    parser = argparse.ArgumentParser(description="Trace the 35-facet engineering benchmark")
    parser.add_argument("--time", choices=("0800", "1300", "1400"), required=True)
    parser.add_argument("--mode", choices=("none", "translation", "rotation", "combined"), default="none")
    parser.add_argument("--focus", choices=("common", "independent"), default="common")
    parser.add_argument("--runtime", required=True, type=Path)
    parser.add_argument("--rays", type=int, choices=(7000, 28000), default=7000)
    parser.add_argument("--seed", type=int, choices=(1439, 5413), default=1439)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.focus == "independent" and args.mode != "none":
        parser.error("the independent-focus comparison uses only the undeformed case")
    result = run(case(args.time, args.mode, args.focus), args.runtime, args.rays, args.seed, args.output)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
