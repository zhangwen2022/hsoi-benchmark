"""Optional adapter for a user-supplied, pinned Windows CoreTrace runtime."""
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from math import sqrt
import os
from pathlib import Path

import numpy as np

from .geometry import Frame, rotation_x, rotation_y, rotation_z, soltrace_orientation
from .planar import POINT_TOL_M, RAY_COUNT, SUN_TRAVEL, VECTOR_TOL, project, reference, reflect
from .scene import receiver, validate

COMMIT = "79b2ca3dfec496506d24ae56055c0d7e240ba368"
WRAPPER_HASH = "cf1a4d0c53664d79f362883cdd616f85013611e14c490032dfa445e150a3527b"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def external_api(runtime):
    runtime = Path(runtime).resolve()
    selector = json.loads((runtime / "runtime.json").read_text(encoding="utf-8"))
    wrapper = runtime / "pysoltrace.py"
    library = runtime / "coretrace_api.dll"
    library_hash = file_hash(library)
    require(selector["version"] == "3.4.0" and selector["commit"] == COMMIT,
            "incorrect upstream runtime version or commit")
    require(file_hash(wrapper) == WRAPPER_HASH, "wrapper does not match pinned upstream bytes")
    require(selector["dll_sha256"].lower() == library_hash, "native DLL checksum mismatch")
    spec = spec_from_file_location("_hsoi_external_pysoltrace", wrapper)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module, library_hash


def configure(api_module, facets, screen):
    point = api_module.Point
    api = api_module.PySolTrace()
    api.add_sun().position = point(*(-SUN_TRAVEL))
    api.sun.point_source = False
    api.is_sunshape = api.is_surface_errors = False
    api.num_ray_hits = RAY_COUNT
    api.max_rays_traced = 1_000_000

    def optic(name, reflectance):
        value = api.add_optic(name)
        for face in (value.front, value.back):
            face.reflectivity = reflectance
            face.transmissivity = face.slope_error = face.spec_error = 0.0
        return value

    def place(obj, frame):
        obj.position = point(*frame.origin)
        obj.aim = point(*(frame.origin + frame.basis[:, 2]))
        obj.zrot = soltrace_orientation(frame.basis)[2]
        return obj

    def stage(frame):
        value = place(api.add_stage(), frame)
        value.is_multihit = value.is_tracethrough = value.is_virtual = False
        return value

    def rectangle(parent, frame, width, height, surface_optic):
        element = place(parent.add_element(), frame)
        element.optic = surface_optic
        element.interaction = 2
        element.aperture_rectangle(width, height)
        element.surface_flat()
        return element.id + 1

    parent = Frame([.18, -.25, .09], rotation_y(9) @ rotation_x(-12) @ rotation_z(17))
    mirror = stage(parent)
    mirror_optic = optic("synthetic_ideal_specular", 1.0)
    mapping = {}
    for facet in facets:
        number = rectangle(mirror, facet.frame.express(parent), facet.width, facet.height, mirror_optic)
        mapping[number] = facet.identifier
    sink = stage(Frame([0, 0, 0], np.eye(3)))
    rectangle(sink, Frame(screen.center, rotation_y(180)), screen.width, screen.height,
              optic("synthetic_ideal_absorber", 0.0))
    return api, parent, mapping


def sampling_limit(probability, count):
    return 6 * sqrt(probability * (1 - probability) / count) + 1 / count


def audit_rays(raw, engine_rows, launched, facets, screen, parent, mapping, expected):
    at_mirror = raw[raw.stage == 1].set_index("number").sort_index()
    at_target = raw[raw.stage == 2].set_index("number").sort_index()
    total = len(at_mirror)
    require(launched >= total == RAY_COUNT and len(at_target) == total,
            f"wrong ray accounting: launched={launched}, mirror={total}, receiver={len(at_target)}")
    require(total * 2 == engine_rows == len(raw), "native return and row count differ")
    require(at_mirror.index.is_unique and at_target.index.is_unique and at_mirror.index.equals(at_target.index),
            "ray IDs must pair exactly across stages")
    require(set(at_mirror.element) == set(mapping) and set(at_target.element) <= {-1, 0},
            "unexpected facet or receiver event code")
    xyz = ["loc_x", "loc_y", "loc_z"]
    uvw = ["cos_x", "cos_y", "cos_z"]
    require(np.isfinite(raw[xyz + uvw].to_numpy()).all(), "nonfinite ray data")
    incident = parent.vectors(at_mirror[uvw].to_numpy())
    require(np.linalg.norm(incident - SUN_TRAVEL, axis=1).max() <= VECTOR_TOL,
            "stage 1 direction differs from prescribed sunlight")
    hit = at_target.element.to_numpy() == -1
    low, high = screen.bounds()
    per_facet = []
    for number, facet, known in zip(mapping, facets, expected):
        member = at_mirror.element.to_numpy() == number
        start = parent.points(at_mirror[xyz].to_numpy()[member])
        local = facet.frame.local_points(start)
        excess = np.abs(local) - [facet.width / 2, facet.height / 2, 0]
        require(excess.max() <= POINT_TOL_M, f"{facet.identifier}: recorded mirror point outside aperture")
        outgoing = reflect(facet.frame.basis[:, 2])
        target = project(start, outgoing, screen.center[2])
        outside = np.maximum(low - target[:, :2], target[:, :2] - high).max(axis=1)
        predicted = outside <= 0
        observed = hit[member]
        mismatch = predicted != observed
        boundary = np.abs(outside) <= POINT_TOL_M
        require(not (mismatch & ~boundary).any(), f"{facet.identifier}: nonboundary classification disagreement")
        require(not mismatch.any(), f"{facet.identifier}: ambiguous boundary classification disagreement")
        actual_directions = at_target[uvw].to_numpy()[member]
        direction_error = np.linalg.norm(actual_directions - outgoing, axis=1).max()
        require(direction_error <= VECTOR_TOL, f"{facet.identifier}: outgoing direction mismatch")
        hits, reflected = int(observed.sum()), len(observed)
        if hits:
            measured = at_target[xyz].to_numpy()[member][observed]
            position_error = float(np.linalg.norm(measured - target[observed], axis=1).max())
            require(position_error <= POINT_TOL_M, f"{facet.identifier}: target location mismatch")
        else:
            position_error = None
        weight, probability = known["weight"], known["hit_probability"]
        require(abs(reflected / total - weight) <= sampling_limit(weight, total),
                f"{facet.identifier}: facet sampling outside tolerance")
        require(abs(hits / reflected - probability) <= sampling_limit(probability, reflected),
                f"{facet.identifier}: receiver sampling outside tolerance")
        per_facet.append(dict(facet=facet.identifier, element=number, reflected=reflected, hits=hits,
                              misses=reflected-hits, near_boundary=int(boundary.sum()),
                              analytic_probability=probability, analytic_facet_weight=weight,
                              max_point_error_m=position_error, max_direction_error=float(direction_error)))
    observed_probability = float(hit.mean())
    conditional_probability = sum(x["reflected"] * x["analytic_probability"] for x in per_facet) / total
    variance = sum(x["reflected"] * x["analytic_probability"] *
                   (1 - x["analytic_probability"]) for x in per_facet) / total**2
    require(abs(observed_probability - conditional_probability) <= 6*sqrt(variance) + 1/total,
            "aggregate interception outside tolerance")
    if len(facets) == 1:
        require(hit.all(), "single-facet control must have no misses")
    else:
        require(0 < hit.sum() < total, "multi-facet benchmark requires both hits and misses")
    return dict(launched=launched, reflected=total, hits=int(hit.sum()), misses=int((~hit).sum()),
                native_rows=engine_rows, conditional_probability=conditional_probability,
                observed_probability=observed_probability, facets=per_facet)


def run(doc, runtime, seed, output=None):
    require(1 <= seed <= 65535, "seed must lie in 1..65535 for the pinned wrapper")
    expected = reference(doc)
    facets, screen = validate(doc), receiver(doc)
    runtime = Path(runtime).resolve()
    module, library_hash = external_api(runtime)
    api, parent, mapping = configure(module, facets, screen)
    if output is not None:
        output = Path(output).resolve()
        output.mkdir(parents=True, exist_ok=False)
        api.write_soltrace_input_file(str(output / "scene.stinput"))
    old_directory = Path.cwd()
    try:
        # The upstream loader resolves the DLL relative to its calling directory.
        # This adapter is deliberately single-threaded.
        os.chdir(runtime)
        rows = api.run(seed=seed, as_power_tower=False, nthread=1)
    finally:
        os.chdir(old_directory)
    if output is not None:
        api.raydata.to_csv(output / "intersections.csv", index=False)
    result = audit_rays(api.raydata, rows, int(api.sunstats["nsunrays"]),
                        facets, screen, parent, mapping, expected)
    result.update(seed=seed, soltrace_commit=COMMIT, dll_sha256=library_hash)
    if output is not None:
        (output / "summary.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    return result
