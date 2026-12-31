# Square-section beam with variable geometry and material

## Reference benchmark

This benchmark reproduces Case 1 of Murín et al. (2025),
*Elastostatic analysis of tapered FGM beams with spatially
varying material properties*.

The objective is to investigate the elastostatic response of
a tapered square-section cantilever beam whose geometry and
elastic material properties vary continuously along its
longitudinal axis.

Four independent loading conditions are considered:

- Axial tension.
- Uniaxial bending.
- Biaxial bending.
- Uniform torsion.

For each loading condition, the benchmark evaluates the
corresponding displacement fields and stress distributions
and compares them with the analytical and numerical
reference results reported in the original publication.

The reference study uses a specialised tapered beam finite
element and verifies its results against three-dimensional
solid finite element analyses. This benchmark provides an
independent computational reproduction using the
Continuous Section Field (CSF) and the Carrera Unified
Formulation (CUF).

A further objective is to investigate how the transverse
representation of the cross-section affects the numerical
solution, while keeping the underlying physical geometry
and material distribution unchanged.

In particular, the same square-section beam is represented
using one polygonal domain and sixteen connected polygonal
domains. This allows different transverse kinematic
approximations to be investigated without changing the
physical problem.

The benchmark therefore addresses two related aspects:
the reproduction of published structural results and the
separation between the continuous physical model and its
numerical approximation.


[Elastostatic analysis of tapered FGM beams with spatially varying material properties](https://doi.org/10.1016/j.jcomc.2025.100592), *Composites Part C: Open Access*, 17, 100592.



## Physical model

The benchmark considers the tapered square-section cantilever beam
described in Case 1 of Murín et al. (2025).

The beam has a length of 100 mm and a square cross-section whose
side length decreases linearly from 10 mm at the clamped end to
5 mm at the free end. The cross-sectional centroid remains on the
longitudinal axis.

<p align="center">
  <img src="img/CantileverBeamBoundaryConditions.png"
       alt="Cantilever beam boundary conditions"
       width="800">
</p>

<p align="center">
  <em>Schematic representation of the cantilever beam with
  clamped boundary conditions and a concentrated transverse
  load at the free end.</em>
</p>

### Material properties

The beam consists of a functionally graded material (FGM),
with elastic properties varying continuously along the
longitudinal axis from tungsten at the clamped end to
aluminium at the free end.

The material is longitudinally non-homogeneous.
At each longitudinal position, the material properties
are uniform over the entire cross-section.

The following constituent material properties are reported by
Murín et al. (2025):

| Material property | Tungsten (clamped end) | Aluminium (free end) |
|---|---:|---:|
| Young's modulus | 480 GPa | 69 GPa |
| Shear modulus | 200 GPa | 26 GPa |
| Poisson's ratio (reference only) | 0.20 | 0.33 |

### Continuous geometry and material laws

Following the reference formulation, Young's modulus and shear
modulus vary independently and linearly along the beam.

Let x denote the longitudinal coordinate in metres, measured
from the clamped end, with 0 ≤ x ≤ 0.1.

The square cross-sectional side length a(x), expressed in
metres, is defined as:

**a(x) = 0.01 − 0.05x**

Young's modulus E(x) and shear modulus G(x), both expressed
in pascals, are defined as:

**E(x) = 4.8 × 10¹¹ − 4.11 × 10¹² x**

**G(x) = 2.0 × 10¹¹ − 1.74 × 10¹² x**

### Constitutive law adopted in this benchmark

The CSF model adopts an uncoupled two-modulus elastic
constitutive law.

Young's modulus E(x) governs the normal stress-strain
relations, while shear modulus G(x) governs the shear
stress-strain relations.

The constitutive matrix is diagonal:

`C(x) = diag(E(x), E(x), E(x), G(x), G(x), G(x))`

No Poisson coupling is introduced. The isotropic
relationship between Young's modulus, shear modulus and
Poisson's ratio is not imposed.

The constituent Poisson ratios reported by Murín et al.
are included for reference only.

### Physical model representation

The physical model is defined using the Continuous Section
Field (CSF), which provides a continuous representation
of the geometry and material properties along the beam.

The structural response is computed using the Carrera Unified
Formulation (CUF), independently of the physical model
definition.

The geometry and material laws remain independent of the
transverse kinematic expansion and the longitudinal
discretization adopted for the structural analysis.

### Geometry and transverse discretization

The same physical beam is represented using different
polygonal subdivisions of its cross-section.

These subdivisions do not alter the physical geometry
or the continuous material distribution.

| One polygon | Sixteen polygons |
|---|---|
| ![One-polygon model](img/geometry_1domain.webp) | ![Sixteen-polygon model](img/geometry_16domains.webp) |

*The weight represents the local value of Young's modulus.
The colour gradient from red to blue illustrates its continuous
longitudinal variation, from tungsten at the clamped end
to aluminium at the free end.*



#### Physical model definition files

The physical geometry and material distribution are defined
through the following Continuous Section Field (CSF) model files:

| Model file | Description |
|---|---|
| [geometry.yaml](models/geometry.yaml) | Tapered square-section beam represented by a single polygon, with continuously varying geometry and elastic material properties along the longitudinal axis. |
| [geometry_16domains.yaml](models/geometry_16domains.yaml) | The same physical beam represented by sixteen connected polygonal domains, preserving the original geometry and material laws while allowing a finer transverse kinematic approximation. |

Both models describe the same physical beam. The polygonal
subdivision does not modify the geometry or material distribution,
but provides different transverse domain configurations for
the Carrera Unified Formulation (CUF).

## Numerical results

---
>### Coordinate system convention
>
>The transverse coordinate axes are displayed differently in CSF-CUF
>and in Murín et al. (2025). In the reference article, the positive
>y-axis points upwards and the positive z-axis points to the left,
>whereas in the CSF-CUF plots the positive y-axis points to the right
>and the positive z-axis points upwards.
>
>Consequently, the cross-sectional stress maps appear rotated by 90°
>relative to those published in Figures 11 and 13 of the reference
>article. This difference is due to the graphical orientation of the
>coordinate system.
---

### Axial tension
### Cross-sectional domains

Additional transverse subdivisions are used to investigate the torsional response without changing the physical geometry or material distribution.

| Four domains | Sixteen domains |
|---|---|
| ![Four domains](img/section_4domains_z_000mm.webp) | ![Sixteen domains](img/section_16domains_z_080mm.webp) |

### Variable material properties

Young's modulus and shear modulus vary continuously along the longitudinal axis.

| Young's modulus | Shear modulus |
|---|---|
| ![Young's modulus](img/section_properties/young_modulus.webp) | ![Shear modulus](img/section_properties/shear_modulus.webp) |

![Shear modulus distribution](img/shear_modulus_domains_q03_q04.webp)

### Geometric section properties

The cross-sectional area, second moments of area and torsion constant vary continuously along the beam.

| Cross-sectional area | Second moment of area |
|---|---|
| ![Area](img/section_properties/area.webp) | ![Second moment](img/section_properties/second_moment.webp) |

![Torsion constant](img/section_properties/torsion_constant.webp)

### Sectional stiffnesses

The sectional stiffnesses are evaluated directly from the physical model and compared with the reference expressions reported by Murin et al.

| Axial stiffness | Bending stiffness |
|---|---|
| ![Axial stiffness](img/section_properties/fig6a.webp) | ![Bending stiffness](img/section_properties/fig6b.webp) |

| Shear stiffness | Torsional stiffness |
|---|---|
| ![Shear stiffness](img/section_properties/fig7a.webp) | ![Torsional stiffness](img/section_properties/fig7b.webp) |

![Weighted section properties](img/sectional_weighted_properties.webp)

## Numerical models

The baseline models use one longitudinal finite element of polynomial order 20 and nine-node transverse Lagrange expansions.

Axial tension and bending use one transverse domain. The baseline torsion model uses sixteen transverse domains. Additional torsion configurations with one and four domains are provided for refinement studies.

## Numerical results

### Axial tension

The axial response is investigated through longitudinal displacement and normal stress distributions, including section-average quantities and local fields.

| Mean axial displacement | Mean axial normal stress |
|---|---|
| ![Mean displacement](img/axial/fig8a_mean_ux.png) | ![Mean normal stress](img/axial/fig9_mean_sigma_xx.png) |

| Free-end axial displacement | Free-end normal stress |
|---|---|
| ![Axial displacement map](img/axial/ux_transverse.png) | ![Normal stress map](img/axial/sigma_xx_transverse.png) |

[Detailed axial tension results](docs/murin2025_case1_axial_tension.md)

### Uniaxial bending

The transverse displacement and longitudinal normal stress distributions are compared with the published reference results.

| Transverse displacement | Longitudinal normal stress |
|---|---|
| ![Transverse displacement](img/bending/fig8b_uy.png) | ![Longitudinal stress](img/bending/fig10a_sigma_xx.png) |

![Normal stress at midspan](img/bending/fig11a_sigma_xx.png)

[Detailed uniaxial bending results](docs/murin2025_case1_uniaxial_bending.md)

### Biaxial bending

The combined transverse loading produces a biaxial bending response, investigated through longitudinal stress distributions and cross-sectional stress fields.

| Longitudinal normal stress | Cross-sectional normal stress |
|---|---|
| ![Longitudinal stress](img/biaxial_bending/fig10b_sigma_xx.png) | ![Cross-sectional stress](img/biaxial_bending/fig11b_sigma_xx.png) |

[Detailed biaxial bending results](docs/murin2025_case1_biaxial_bending.md)

### Torsion

The torsional response is investigated through longitudinal twist, shear stress distributions and cross-sectional shear stress fields.

| Torsional rotation | Longitudinal shear stress |
|---|---|
| ![Torsional rotation](img/torsion/fig8c_rotation.png) | ![Longitudinal shear stress](img/torsion/fig12_shear.png) |

| Shear stress at 50 mm | Shear stress at 80 mm |
|---|---|
| ![Shear stress at 50 mm](img/torsion/fig13a_tau_xy.png) | ![Shear stress at 80 mm](img/torsion/fig13b_tau_xy.png) |

[Detailed torsion results](docs/murin2025_case1_torsion.md)

## Reproducibility

The benchmark requires the Continuous Section Field / Carrera Unified Formulation (CSF-CUF) software installed in an active Python environment.

See the [installation guide](../docs/Installation.md) and the [manual reproduction procedure](MANUAL_STEPS.md).

To execute the complete benchmark:

    bash run_all.sh

Individual loading conditions can also be executed separately:

    bash run_axial.sh
    bash run_bending.sh
    bash run_biaxial_bending.sh
    bash run_torsion.sh

All numerical results are generated under output/.

The manual and automated workflows have been verified to produce identical numerical response reports and validation tables.

## Repository structure

| Directory | Contents |
|---|---|
| models/ | Physical geometry and material definitions |
| problems/ | Loads and boundary conditions |
| cases/ | Numerical approximation and solver configurations |
| tools/ | Benchmark-specific post-processing and validation scripts |
| docs/ | Detailed numerical comparisons |
| img/ | Benchmark figures |

Load and constraint adapters are provided directly by the CSF-CUF library.
