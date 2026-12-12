# Configure and run a deformable mirror

## Coordinate contract

All positions and displacements use ENU, with X east, Y north and Z up. The calculation frame is rotation-level ENU. A position with datum `ground` is lowered by `axis_height_above_ground_m` when converted to that frame. Vectors receive no datum translation. The receiver cylinder is vertical, uncapped and centered at the configured point. The default paper-sized geometry uses 213 m above ground and a 5.6 m rotation level, yielding a 207.4 m rise. `--paper-angles` or `receiver_height_mode: "paper_angles"` treats the supplied receiver height as already relative to the rotation level, solely to exercise the alternate published angle convention. Both effective center elevations are written in `summary.json`.

The source is specified by solar elevation above the horizontal and azimuth east-positive from north. The propagation direction is the negative of the reported unit vector to the sun. The default beam is ideally collimated. Reflection uses the actual triangle normal. Axis-aligned ground and rotation datum conversion does not relabel a local FE axis.

## Generated arrays and user initial poses

Copy `examples/deformable/engineering_35.json`. Edit `source.rows`, `columns`, `facet_width_m`, `facet_height_m`, `gap_right_m`, `gap_up_m`, `grid_m`, the array center, `sun` and `receiver`. `focus: "common"` points the central normal at the target by bisecting sun and target directions. The independent mode calculates a bisector at each facet center while keeping the common array placement. The user pose mode consumes an explicit neutral rigid-pose document with its own facet centers, right/up/normal, aperture widths and heights. See `user_pose.json` and `user_pose_facets.json`. These modes define geometric assumptions, without encoding actual canting of the published site.

Use states `zero`, `translation` (global `delta_m`), `rotation` (global `axis_xyz`, rotation-level `pivot_xyz_m`, and `angle_deg`), `bend_u`, `bend_uv`, or `saddle` (each with signed `amplitude_m`). Rigid motion acts on the initial nodes. For generated rectangular facets with normalized coordinates from −1 to +1, local fields displace the vertices along the original facet normal using `A*u²`, `A*(u²+v²)/2`, or `A*u*v`, respectively. The triangulated geometry determines all new normals. The 6 mm default is an independent sensitivity setting in a literature-informed range, not a conversion of average displacement to measured bending.

## Import FE tables

Export CSV in metres with column names exactly as provided in `examples/deformable/fe_csv/`. Supply files through `three_facet_fe.json` or a copy. Paths resolve relative to the configuration. Convert proprietary formats and any FE local coordinates to ENU before import. Use a declared facet identifier and globally unique node and element IDs. Give each element three ordered vertex IDs in the same facet. Winding must agree with the declared facet outward normal. Folded-back triangles and changes of orientation beyond the declared outward hemisphere are outside this input contract.

| CSV | Header | Contract |
| --- | --- | --- |
| Nodes | `node_id,facet_id,x_m,y_m,z_m` | Baseline node positions with declared datum |
| Triangles | `triangle_id,facet_id,node_a,node_b,node_c` | Oriented connectivity |
| Normals | `facet_id,nx,ny,nz` | Declared outward unit vectors for consistency check |
| Displacements | `state_id,node_id,dx_m,dy_m,dz_m` | Exactly one finite displacement at every node for each provided state. Labels can be load labels or explicit time IDs. |

Choose `"kind":"fe","state_id":"S1"` for the configured deformed state. A reference can be zero or another complete imported state. Invalid IDs, missing rows, duplicate or degenerate triangles and incompatible units are rejected. Absolute displacement coordinates are formed exactly once. No finite-element solution is produced.

### Prepare ANSYS or Abaqus exports

Export through the solver's authorized postprocessor. For ANSYS Mechanical or MAPDL, export nominal node IDs and coordinates, optical-surface connectivity, and the UX/UY/UZ values for the intended result set in a verified coordinate system. MAPDL's nodal-solution listing can supply node-labeled displacements. For Abaqus, export original instance-node coordinates and surface connectivity with instance-qualified IDs, then join the translational `U1/U2/U3` nodal field for a selected step/frame. A field report can provide tabular results. Use undeformed baseline coordinates when also supplying displacements. In particular, a result-frame coordinate field can already represent the displaced geometry. [ANSYS nodal solution listing](https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/ans_cmd/Hlp_C_PRNSOL.html) · [Abaqus field reports](https://docs.software.vt.edu/abaqusv2025/English/SIMACAECAERefMap/simacae-t-reportlayout.htm) · [Abaqus nodal coordinate definition](https://docs.software.vt.edu/abaqusv2026/English/SIMAPDFResources/OUTPUT.pdf#page=192)

Filter to the reflective surface. Convert length to metres and rotate both positions and displacement vectors consistently into ENU, with origin translation applied only to positions. If the exported reflective surface uses quadrilaterals, split each face with a documented diagonal while preserving winding. For higher-order elements, make an explicit, documented surface linearization before exporting. Declare outward unit normals and generate a unique `state_id` for every load state or time step used. Verify a small fixture using known nodes, their deformed coordinates, and normal/area checks before importing a full mesh. The CSV example is synthetic and demonstrates the exchange format. Proprietary project files and result databases require a separate export step.

## Runs and results

```powershell
python -I -X utf8 -m hsoi.surface_cli --config examples/deformable/engineering_35.json --output run-output/new-case
```

Use a new output folder. Keep the total ray budget above the number of front-lit triangles. Every lit triangle receives a sample, with the remaining budget distributed by illuminated projected area. Barycentric sampling is uniform within a triangle and reproducible for a fixed NumPy version and seed. Each ray carries its own triangle's projected area divided by its triangle sample count. Facet and whole-array rates use these weights. Raw wall histograms are unweighted counts. Blank capture rates denote triangles with no incident samples. `*_preview_rays.npz` is a deterministic subset for plotting. The run uses the same seed in the two states, though different allocation can break pointwise pairing. The first-exterior metric excludes tangency and backside exits after a height miss. The forward-crossing model selects the first forward side-wall root within height, allowing later valid exits. This direct policy is analytic. Native pass/fail and realized paths come only from actual SolTrace runs.

Quote paths containing spaces. An invalid input reports an error before writing optical results. Select a new directory whenever the output path already exists. Generated meshes are limited to two million triangles as a resource guard. For initial runs, start with a coarser mesh and examine the per-triangle `sampled` column before interpreting the triangle maps. The maps show discrete sampling estimates, including cases where a lit triangle has only a few samples. The forward-crossing model and first-exterior rule are distinct definitions, and their suitability depends on the receiver model and study question.

The optional `hsoi.surface_soltrace` command accepts at most 1,000 front-lit triangles. It translates actual vertices to irregular planar triangle elements and compares the native wall events with independently classified native rays. Native tracing discovers ray events through the mirror stage and can account for which aperture is encountered first. The direct model sums front-visible projected areas without a visibility search, so shadowing and overlap matter when comparing the two. Neither current path follows reflected rays through a second mirror. Sunshape and slope errors are off in the reference comparisons.
