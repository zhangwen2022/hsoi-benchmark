# HSOI Benchmark v0.3.0

Wen Zhang (张雯) is the sole human software author, creator and maintainer, affiliated with Chang'an University (长安大学). [ORCID](https://orcid.org/0009-0002-1034-2568)

Codex assisted with code implementation, debugging, testing and documentation.

HSOI compares reference and deformed heliostat surfaces using sampled geometric optics. This release includes a nominal 35-facet case, neutral finite-element CSV import, synthetic bending and saddle examples, and two finite-cylinder interception conventions. Existing planar and rigid controls are included. The optional SolTrace runtime is obtained separately.

The [Numerical verification](README.md#numerical-verification) section reports a separate deterministic reference and comparisons through 10 million rays per state. The independent integral and the HSOI sampling runs evaluate the same nominal model. Guide links and four run profiles appear in the [README](README.md).

See the [surface import guide](docs/Deformable_Surface_User_Guide.md), [scientific limits](docs/Software_Limitations_and_Roadmap.md) and [contribution record](CONTRIBUTIONS.md). The software uses the [MIT License](LICENSE). Verification figures J01–J05 use [CC BY 4.0](docs/figures/LICENSE.md).
