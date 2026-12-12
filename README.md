# Heliostat Structural–Optical Interface Benchmark (HSOI Benchmark)

Version 0.3.0 · Scientific software

**Sole human software author, creator and maintainer:** Wen Zhang (张雯), Chang'an University (长安大学). [ORCID](https://orcid.org/0009-0002-1034-2568)

**Research and maintenance contact:** [zhangsummer2023@gmail.com](mailto:zhangsummer2023@gmail.com)

## Overview

HSOI Benchmark estimates how changes in heliostat mirror geometry affect modeled optical interception at a finite receiver. It compares a reference mirror surface with a deformed surface assembled from prescribed motion or finite-element (FE) displacement data. The direct solver works with triangulated surfaces and an open, vertical cylindrical receiver.

## Research background

Wind-induced mirror deformation can change local surface normals and redirect reflected sunlight. The 35-facet example reconstructs nominal geometry from published dimensions and uses a prescribed analytical saddle to isolate an optical sensitivity. The example supplies synthetic displacements and evaluates ideal geometric optics. [Zhang et al., Renewable Energy 258, 124939 (2026)](https://doi.org/10.1016/j.renene.2025.124939)

## Main capabilities

- Generate a rectangular facet array or import triangulated mirror geometry and FE displacements from neutral CSV files.
- Use a shared normal, individual facet aiming or supplied initial poses where supported by the example configuration.
- Compare reference and deformed states using projected-area-weighted sampling and two finite-cylinder sidewall conventions.
- Export node geometry, per-facet and per-triangle tables, wall hit counts, sampled ray paths, summaries and plots.

## Installation

Extract the source archive and use a clean 64-bit Python 3.10 environment. Windows x64 is the tested platform. From the extracted directory, run:

```powershell
python -m pip install .
```

See the [environment guide](environment/README.md) for pinned dependencies and the tested offline installation. A short extraction or temporary path can avoid Windows build-path limits.

## Quick start

Use a destination directory that does not yet exist.

```powershell
python -I -X utf8 -m hsoi.surface_cli --config examples/deformable/engineering_35.json --output run-output/engineering-35
python -I -X utf8 -m hsoi.surface_cli --config examples/deformable/three_facet_fe.json --output run-output/imported-3
```

Each run writes separate reference and deformed results, comparison tables, a JSON summary and plots. The direct solver runs without SolTrace.

## Engineering-scale 35-facet example

The nominal 5 × 7 array uses 1.66 m × 2.00 m facets. The default receiver center is 207.4 m above the modeled heliostat rotation center. The alternate 213 m relative rise is available for comparison with published tracking angles. The default triangular mesh uses a 0.20 m cap, and the prescribed saddle has a peak normal displacement of 6 mm per facet. See the [engineering model notes](docs/Engineering_35_Facet.md).

### Example run settings

These profiles use the existing JSON interface and the same optical solver. All use the nominal 14:00 geometry, common normal, zero-deformation reference, prescribed 6 mm saddle and seed 1439.

| Profile | `source.grid_m` | Triangles | `sampling.rays` per state | Use |
| --- | ---: | ---: | ---: | --- |
| Quick | 0.20 | 6,300 | 96,000 | Installation check and a first look at the whole-mirror and facet outputs |
| Standard | 0.05 | 95,200 | 384,000 | Fine-grid baseline and comparison to the audited results |
| High Accuracy | 0.05 | 95,200 | 5,000,000 | Reduce optical sampling noise while holding the mesh fixed |
| Publication | 0.05 | 95,200 | 10,000,000 | Report quantitative results with explicit mesh, seed, receiver rule and local sampling limits |

Use the unmodified bundled configuration for Quick. For the other profiles, copy it to a new JSON file and change only the two settings in the table. Run the copied file using a new output directory. This PowerShell example prepares Publication:

```powershell
$case = Get-Content -Raw examples/deformable/engineering_35.json | ConvertFrom-Json
$case.source.grid_m = 0.05
$case.sampling.rays = 10000000
$case | ConvertTo-Json -Depth 10 | Set-Content -Encoding utf8 engineering-35-publication.json
python -I -X utf8 -m hsoi.surface_cli --config engineering-35-publication.json --output run-output/engineering-35-publication
```

For a mesh sensitivity study, vary the mesh separately at fixed ray budget. For local sampling sensitivity, retain the 50 mm mesh and compare the four audited ray budgets of 384,000, 1,000,000, 5,000,000 and 10,000,000. Publication is a run setting and does not confer validation or distribution approval.

## Importing user FE displacement data

Use the [configuration and CSV guide](docs/Deformable_Surface_User_Guide.md) and the bundled [three-facet example](examples/deformable/three_facet_fe.json). Provide node coordinates, triangle connectivity, facet identifiers and one XYZ displacement per node for the selected state. Use meters for coordinates and displacement, align them in the same documented frame and use consistent outward winding. Export the fields from the structural solver, then map them into the neutral templates with an explicit unit conversion. The guide describes the relevant ANSYS and Abaqus export fields. Import accepts neutral text tables.

## Example scientific results

| 35-facet direct calculation | Reference | 6 mm saddle | Change, deformed minus reference |
| --- | ---: | ---: | ---: |
| First exterior, default mesh | 76.934193% | 69.205896% | −7.728297 pp |
| Forward crossing, default mesh | 92.733135% | 86.467740% | −6.265395 pp |
| First exterior, fine mesh | 76.960189% | 69.280525% | −7.679664 pp |

The default mesh used 6,300 triangles and 96,000 rays per state. The fine mesh used a 50 mm cap, 95,200 triangles and 384,000 rays per state. Both used seed 1439. Changes are calculated from the displayed values. Per-triangle estimates can be sparse, and the receiver wall histograms count unweighted hit samples.

## Numerical verification

An independent reference calculation evaluated the same 35 nominal facets, sunlight and finite cylinder on the 50 mm mesh. For the flat reference, it integrated projected receiver overlap over the complete rectangles. For the prescribed saddle, it integrated the projected intersections triangle by triangle. The audit also derived the saddle normal analytically, checked the corresponding maximum turn of **0.538251°**, and independently verified receiver classifications on 350 center and corner rays and 7,920 sampled preview rays. The deterministic integration is a separate audit reference. HSOI v0.3.0 runs sampled ray tracing.

| Finite-cylinder rule | State | Independent integral | HSOI Standard, 384,000 rays | HSOI Publication, 10,000,000 rays |
| --- | --- | ---: | ---: | ---: |
| First exterior | Flat reference | 76.954759% | 76.960189% | 76.954405% |
| First exterior | 6 mm saddle | 69.284275% | 69.280525% | 69.282528% |
| Forward crossing | Flat reference | 92.746213% | 92.754307% | 92.745992% |
| Forward crossing | 6 mm saddle | 86.455563% | 86.451746% | 86.455022% |

The whole-mirror first-exterior rates at 10,000,000 rays differed from the independent integral by up to 0.001747 percentage points (pp) across the two states. On partly hit saddle triangles, the first-exterior root-mean-square error fell from 16.87 pp at 4–5 rays per triangle to 3.24 pp at 105–106 rays per triangle. The largest local error at 10,000,000 rays was 12.31 pp. Report aggregate, per-facet and local precision separately. Inspect unsmoothed triangle estimates when interpreting the hit boundary.

Run the bundled software regression suite from the extracted source:

```powershell
python -I -X utf8 -m unittest discover -s tests -v
```

Verification covers planar and rigid controls, local triangle normals, area and sampling weights, cylinder boundary cases, input validation and paired state comparisons. The final QA compared 16 scientific CSV files against the frozen baseline across the default and neutral FE workflows and found byte-identical results. See the [release notes](RELEASE_NOTES.md).

### Verification figures

![J01: Nominal 35-facet reference geometry, central reflected rays and the vertical receiver.](docs/figures/reference-rays.png)

**J01.** Nominal 35-facet reference geometry, central reflected rays and the vertical receiver.

![J02: Prescribed rigid translation, 0.20° rotation and 6 mm local saddle deformation. Displacements are synthetic.](docs/figures/rigid-and-local-deformations.png)

**J02.** Prescribed rigid translation, 0.20° rotation and 6 mm local saddle deformation. Displacements are synthetic.

![J03: Independent deterministic facet interception for the flat and saddle states, with their difference.](docs/figures/deterministic-facet-interception.png)

**J03.** Independent deterministic facet interception for the flat and saddle states, with their difference.

![J04: Fixed 50 mm geometry for facet F28. The independent reference and ray-sampling maps use a common color scale.](docs/figures/fixed-grid-sampling-comparison.png)

**J04.** Fixed 50 mm geometry for facet F28. The independent reference and ray-sampling maps use a common color scale.

![J05: Near, far and far-only cylinder sidewall contacts. The unweighted sample counts do not represent thermal flux.](docs/figures/near-far-sidewall-counts.png)

**J05.** Near, far and far-only cylinder sidewall contacts. The unweighted sample counts do not represent thermal flux.

## Optional SolTrace comparison

The optional comparison uses a separately obtained, pinned SolTrace 3.4.0 runtime. Follow the [environment guide](environment/README.md) and [third-party notices](THIRD_PARTY_NOTICES.md). Set the runtime variable to the local runtime directory before running:

```powershell
python -I -X utf8 -m hsoi.surface_soltrace --config examples/deformable/three_facet_fe.json --runtime "$env:HSOI_SOLTRACE_RUNTIME" --output run-output/native-imported-3
```

On the six-triangle Windows case, native SolTrace and the analytical first-exterior rule each classified 18,999 hits on the same 28,000 sampled reflected rays, with zero classification mismatches. The analytical forward-crossing metric is reported separately from native software events.

## Scientific assumptions and limitations

The nominal array has unspecified installed facet gaps and canting. The supplied saddle is a prescribed displacement and can be discontinuous across facet seams. The direct solver assumes parallel sunlight and unit reflectivity and omits visibility, shading, blocking and secondary reflections. Both sidewall conventions are geometric choices for an open cylinder. The software reports modeled interception fractions and sample distributions. Thermal flux, plant efficiency, wind loads, FE equilibrium and plant validation are outside its scope. The SolTrace cross-check covers a small synthetic mesh. [Scientific limits and roadmap](docs/Software_Limitations_and_Roadmap.md)

- **First exterior** counts a ray when it starts outside the cylinder and its first inward crossing lies on the active sidewall within the specified height. A graze without an inward crossing is excluded.
- **Forward crossing** accepts the earliest positive sidewall root within the active height. If the near root lies outside that height but the far root lies within it, the far root can count. Both rules use an open cylinder. Forward crossing is an analytical HSOI result and is reported separately from native SolTrace events.

The same flat geometry gave 76.954759% under first exterior and 92.746213% under forward crossing in the audit. The receiver convention accounts for the difference in this controlled calculation. Reproduction of the source paper's actual wind-driven time histories and matched-input verification of the archived four-state benchmark (two torque-tube sections, each under gravity and under gravity plus static wind) remain incomplete.

## Citation

Use the version-specific software citation in [CITATION.cff](CITATION.cff) once the release is authorized. Cite the relevant papers below when using their published geometry, methods or research context.

## Contributions and AI-assisted development

Wen Zhang conceived the benchmark, defined its technical approach, selected the engineering parameters and reviewed the scientific assumptions and results. Codex assisted with code implementation, debugging, synthetic fixtures, testing and documentation. See the [software contribution record](CONTRIBUTIONS.md).

## License

HSOI-owned code, documentation, tests and synthetic examples are distributed under the [MIT License](LICENSE), copyright © 2026 Wen Zhang. Figures J01–J05 are licensed separately under [CC BY 4.0](docs/figures/LICENSE.md). Third-party software retains its original license. See [third-party notices](THIRD_PARTY_NOTICES.md) for the separately obtained SolTrace runtime.

## References

- Zhang, W., Xing, G., Tao, J., Wei, M., Wu, Y., Liu, Y., and Gallego, J. F. (2026). Multi-physics investigation of concentrating efficiency degradation in heliostats caused by wind-induced deformations. *Renewable Energy*, 258, 124939. [Journal article](https://doi.org/10.1016/j.renene.2025.124939)
- Xing, G., Zhang, W., Wu, Y., Liu, Y., Miao, P., and Fan, T. (2025). 大型矩形定日镜风致振动聚光效率影响研究 [Study on influence of wind-induced vibration on concentrating efficiency of large rectangular heliostat]. *Acta Energiae Solaris Sinica*, 46(10), 360–368. [Journal article](https://doi.org/10.19912/j.0254-0096.tynxb.2024-1545)
- Zhang, W., Xing, G., Gao, L., Liu, Y., Wu, Y., Gallego, J. F., and Magee Rosado, S. (2026). Wind-induced optical degradation in heliostats: A site-specific probabilistic assessment with joint wind–tracking sampling. *Renewable Energy*, 277, 126492. [Journal article](https://doi.org/10.1016/j.renene.2026.126492)
- SolTrace 3.4.0, optional comparison software, pinned revision `79b2ca3dfec496506d24ae56055c0d7e240ba368`. [Upstream source revision](https://github.com/NLR-SolTrace/SolTrace/tree/79b2ca3dfec496506d24ae56055c0d7e240ba368)
