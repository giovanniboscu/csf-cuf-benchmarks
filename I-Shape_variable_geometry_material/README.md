# CSF–CUF: Beams with Continuously Varying Geometry and Material Properties

## Software and reproducibility


See the [installation guide](../docs/Installation.md)
for software requirements and installation instructions.

## Overview

This benchmark suite illustrates the integration of the **Continuous Section Field (CSF)** with the **Carrera Unified Formulation (CUF)** for the structural analysis of beams with constant or continuously varying cross-sectional geometry and material properties.

CSF provides the physical description of the beam, including its cross-sectional domains, geometry and constitutive properties along the longitudinal axis.

CSF can also be used as a standalone tool for geometric and material characterization, independently of any structural solver or kinematic approximation. The `csf-actions` command provides direct access to geometry visualization, material distributions, sectional properties and volume integrals.

CUF provides the kinematic approximation of the three-dimensional displacement field through transverse expansions and longitudinal interpolation functions.

The physical description and the kinematic approximation are defined separately, allowing different numerical approximations to be applied to the same CSF model without modifying its physical definition.

## Benchmark models

Three configurations are considered, progressively introducing material and geometrical variability while preserving the same three physical cross-sectional domains:

- Top flange.
- Web.
- Bottom flange.

| Model | Geometry | Young's modulus E | CSF model |
|---|---|---|---|
| PC - Prismatic Constant | Constant | 71,700 MPa | [double_t_PC.yaml](models/double_t_PC.yaml) |
| PV - Prismatic Variable | Constant | Domain-specific laws along the beam axis | [double_t_PV.yaml](models/double_t_PV.yaml) |
| TV - Tapered Variable | Web height decreases linearly from 100 to 70 mm | Same laws as PV | [double_t_TV.yaml](models/double_t_TV.yaml) |

Each configuration is investigated under bending and torsional loading.

The benchmark sequence progressively extends the original physical problem.

### PC - Prismatic constant material

Reproduces the prismatic constant-material configuration investigated by
Carrera and Giunta (2010).

<img src="img/model_PC.webp" alt="Prismatic constant-material model" width="100%">

**[PC - Detailed physical model characterization](docs/CSF_actions_PC.md)**

### PV - Prismatic variable material

Preserves the original cross-sectional geometry while introducing
continuously varying material properties.

<img src="img/model_PV.webp" alt="Prismatic variable-material model" width="100%">

**[PV - Detailed physical model characterization](docs/CSF_actions_PV.md)**

### TV - Tapered variable material

Preserves the material variation introduced in PV while additionally
introducing a continuously varying cross-sectional geometry.

<img src="img/model_TV.webp" alt="Tapered variable-material model" width="100%">

**[TV - Detailed physical model characterization](docs/CSF_actions_TV.md)**

Each characterization page provides the model configuration,
reproduction commands, material distributions, sectional properties,
cross-sectional plots and complete numerical reports generated
directly by `csf-actions`, independently of the structural solver.

The number of physical CSF domains remains unchanged throughout
the entire benchmark sequence.


## Loads and boundary conditions

### Bending

A longitudinal half-wave surface load acts on the exterior surface
of the bottom flange, with a peak traction magnitude of 1 N/mm².

<img src="img/static_bending.webp" alt="Bending loading and boundary conditions" width="100%">

### Torsion

Two oppositely directed longitudinal half-wave line loads act along
diagonally opposite flange edges, with a peak intensity of 1 N/mm
per unit longitudinal coordinate.

<img src="img/static_torsion.webp" alt="Torsion loading and boundary conditions" width="100%">

Both loading conditions use the same transverse end constraints.
Axial displacement and end warping remain unconstrained, except
for the condition that removes rigid axial translation.

The same physical loading and boundary conditions are retained
for all three benchmark configurations.

The number of physical CSF domains remains unchanged throughout the entire benchmark sequence.

## Numerical approximation

Before introducing the numerical approximations adopted in this
benchmark, the following guide explains the CSF-CUF workflow,
the configuration hierarchy and the relevant software documentation:

**[Introduction to the CSF-CUF workflow](docs/CSF_CUF_introduction.md)**

The physical problems and numerical configurations are documented
individually for each benchmark model:

- [PC - Problem and case configuration](docs/CSF_CUF_PC.md)
- [PV - Problem and case configuration](docs/CSF_CUF_PV.md)
- [TV - Problem and case configuration](docs/CSF_CUF_TV.md)


The transverse displacement approximation is based on scaled Maclaurin expansions:

- Order N18 for bending.
- Order N21 for torsion.

Two longitudinal representations are considered:

| Representation | Description | Selected application |
|---|---|---|
| Navier | One nodal trigonometric element (configured order 2), reproducing the Carrera–Giunta half-wave benchmark | PC; PV baseline |
| Lagrange finite elements | Two uniform longitudinal elements, polynomial degree 6 (E2 P6) | PV and TV |

The single-half-wave Navier representation introduces prescribed longitudinal displacement distributions, including the vanishing of the displacement contributions associated with sinusoidal functions at the beam ends.

When material stiffness or geometry varies along the beam, the response need not follow a single half-wave. The [dedicated PV longitudinal study](docs/PV_longitudinal_basis.md) compares Navier and Lagrange for exactly the same physical problem and shows a reduction in sampled profile errors for all six bending/torsion displacement components.

Lagrange finite elements allow a more general longitudinal displacement distribution while enforcing the prescribed physical boundary conditions.

The transition from Navier to Lagrange interpolation is performed without modifying the underlying CSF geometry, material properties, loading or boundary conditions.

## Project organization

The benchmark suite separates the physical model, structural problem, numerical approximation and computed results.

| Directory | Description |
|---|---|
| [models/](models/) | CSF geometry and material definitions |
| [problem/](problem/) | Structural problems, loads and boundary conditions |
| [cases/](cases/) | CSF–CUF numerical configurations |
| [cases/longitudinal_FE/](cases/longitudinal_FE/) | Lagrange longitudinal discretizations and convergence cases |
| [output/](output/) | Numerical solution checkpoints and displacement reports |
| [docs/](docs/) | Reproducibility, convergence and longitudinal-basis study |
| [docs/figures/](docs/figures/) | Selected WebP figures and complete numerical profile data |

The YAML configuration files are organized into three distinct levels:

| Configuration level | Responsibility |
|---|---|
| Model | Physical geometry, cross-sectional domains and material properties |
| Problem | Association of the physical model with loads and boundary conditions |
| Case | Numerical approximation, integration, solver and output configuration |

This separation allows the same physical problem to be investigated using different numerical discretizations.

## Python scripts

The following Python scripts are used to generate FEM3D reference solutions and perform displacement post-processing.

| Python script | Description | Application |
|---|---|---|
| [fem_driver_v2_2_0.py](fem_driver_v2_2_0.py) | Generates the H8 solid mesh from the CSF model, assigns material properties, applies loads and boundary conditions, solves the structural problem using OpenSees and saves the numerical solution. | FEM3D reference analysis |
| [fem_displacement_tables.py](fem_displacement_tables.py) | Extracts dimensional displacement maxima and their spatial locations from FEM3D solution checkpoints, without material-based normalization. | All dimensional benchmarks |
| [compare_displacement_tables.py](compare_displacement_tables.py) | Reads dimensional TXT reports, calculates component differences and refinement changes, and converts PC quantities to the Carrera–Giunta table format for the initial validation. | Numerical validation |
| [compare_PC_PV_TV.py](compare_PC_PV_TV.py) | Compares dimensional displacement profiles on 12 polygon corner tracks for PC, PV and TV against FEM3D. Loads harmonic and polynomial checkpoints. | Main benchmark plots |
| [compare_PV_longitudinal.py](compare_PV_longitudinal.py) | Compares PV Navier and Lagrange with their shared FEM3D reference and reports sampled relative L2 errors. | Dedicated longitudinal-basis study |

The CSF–CUF analyses are executed through the `csf-cuf` command provided by the installed CSF–CUF package.

## CSF–CUF benchmark cases

The following table provides direct access to the physical models, structural problems and selected numerical configurations.

| Benchmark | CSF model | Problem | Selected case |
|---|---|---|---|
| PC bending | [Model](models/double_t_PC.yaml) | [Problem](problem/bending_PC.yaml) | [Navier N18](cases/bending_PC.yaml) |
| PC torsion | [Model](models/double_t_PC.yaml) | [Problem](problem/torsion_PC.yaml) | [Navier N21](cases/torsion_PC.yaml) |
| PV bending | [Model](models/double_t_PV.yaml) | [Problem](problem/bending_PV.yaml) | [Lagrange N18 E2 P6](cases/longitudinal_FE/bending_PV_N18_E2_P6.yaml) |
| PV torsion | [Model](models/double_t_PV.yaml) | [Problem](problem/torsion_PV.yaml) | [Lagrange N21 E2 P6](cases/longitudinal_FE/torsion_PV_N21_E2_P6.yaml) |
| TV bending | [Model](models/double_t_TV.yaml) | [Problem](problem/bending_TV.yaml) | [Lagrange N18 E2 P6](cases/longitudinal_FE/bending_TV_N18_E2_P6.yaml) |
| TV torsion | [Model](models/double_t_TV.yaml) | [Problem](problem/torsion_TV.yaml) | [Lagrange N21 E2 P6](cases/longitudinal_FE/torsion_TV_N21_E2_P6.yaml) |

In the Lagrange configurations, E denotes the number of longitudinal finite elements and P denotes the polynomial interpolation order.





### Additional numerical investigations

The following configurations investigate the influence of the transverse
expansion order, the longitudinal interpolation basis and the number
of longitudinal finite elements.

| Investigation | Transverse approximation | Longitudinal basis | Elements × order | Numerical comparison | Case file |
|---|---|---|---|---|---|
| PV bending | Maclaurin N18 | Navier nodal | 1 × 2 | Navier → Lagrange E2 P6 at fixed N18 | [bending_PV.yaml](cases/bending_PV.yaml) |
| PV torsion | Maclaurin N21 | Navier nodal | 1 × 2 | Navier → Lagrange E2 P6 at fixed N21 | [torsion_PV.yaml](cases/torsion_PV.yaml) |
| TV bending | Maclaurin N18 | Navier nodal | 1 × 2 | Reference for N18 → N20 at fixed Navier basis, and Navier → Lagrange E2 P6 at fixed N18 | [bending_TV.yaml](cases/bending_TV.yaml) |
| TV bending | Maclaurin N20 | Navier nodal | 1 × 2 | N18 → N20 at fixed Navier basis | [bending_TV_N20.yaml](cases/bending_TV_N20.yaml) |
| TV bending | Maclaurin N18 | Lagrange | 3 × 6 | E2 P6 → E3 P6 at fixed N18 and P6 | [bending_TV_N18_E3_P6.yaml](cases/longitudinal_FE/bending_TV_N18_E3_P6.yaml) |
| TV torsion | Maclaurin N21 | Lagrange | 3 × 6 | E2 P6 → E3 P6 at fixed N21 and P6 | [torsion_TV_N21_E3_P6.yaml](cases/longitudinal_FE/torsion_TV_N21_E3_P6.yaml) |

N denotes the transverse Maclaurin expansion order.
E denotes the number of longitudinal finite elements, and P denotes
the longitudinal polynomial order in the Lagrange configurations.

For each physical problem, geometry, material laws, loads and boundary
conditions remain unchanged.

These investigations support the selection of the final numerical
configurations without increasing the number of physical CSF domains.





## Three-dimensional finite element reference

Three-dimensional finite element reference solutions are obtained using OpenSees and eight-node hexahedral solid elements (H8).

The FEM3D implementation directly uses the same CSF physical description as the corresponding CSF–CUF problem, including:

- Cross-sectional geometry and its longitudinal variation.
- Physical domains and material properties.
- Longitudinal material variation.
- Applied loads.
- Boundary conditions.

Consequently, CSF–CUF and FEM3D represent the same physical problem through different numerical discretizations, rather than through independently reconstructed structural models.

The three physical CSF domains remain unchanged during finite element mesh refinement.

The FEM3D driver generates the solid mesh and evaluates the CSF geometry and constitutive properties to construct the corresponding finite element approximation. All six selected references use 320 × 8 × 8 subdivisions (107,520 H8 elements, 122,943 nodes). PV and TV axial refinement was checked at 80, 160 and 320; PC currently has the selected 320 reference only.

## Numerical results

Numerical solutions and displacement reports are stored in the [output/](output/) directory.

| File format | Content |
|---|---|
| `.cuf.npz` | CSF–CUF numerical solution checkpoint |
| `.cuf.manifest.json` | CSF–CUF checkpoint metadata |
| `solution.npz` | FEM3D numerical solution checkpoint |
| `displacement_eq*.txt` | Dimensional CSF–CUF displacement reports |
| `displacement.txt` | Dimensional FEM3D reports and single-solution CSF–CUF reports (TV bending Lagrange) |
| `table9_style_eq*.txt` | Normalized bending results following Carrera–Giunta (2010) |
| `table10_style_eq*.txt` | Normalized torsional results following Carrera–Giunta (2010) |

All PC, PV and TV calculations select the CSF–CUF `displacement_post` adapter. FEM3D uses `fem_displacement_tables.py`. Comparisons use physical displacements in mm. In PC only, the dimensional extrema are converted with `compare_displacement_tables.py pc-paper` to the quantities published in Carrera and Giunta (2010), Tables 9 and 10, using their Equations (6.4) and (6.5). The material and section dimensions in PV and TV vary along the member, so the common comparison is performed in dimensional units. See [the normalization and validation procedure](docs/CSF_CUF_reproducibility.md#42-recover-the-published-dimensionless-displacement-quantities).

The numerical checkpoints allow displacement post-processing to be reproduced without repeating the structural analysis.

## Displacement profiles and computational performance

The main comparison uses PC Navier, PV Lagrange and TV Lagrange. All plotted displacements are dimensional (mm). The complete methodology, vertex numbering, checkpoint inputs, sampled error definition and four generation commands are provided in:

**[Longitudinal displacement profiles](docs/Displacement_profiles.md)**

The published figures comprise four sets of six WebP plots: bending and torsion for PC–PV–TV, and bending and torsion for the independent PV Navier–Lagrange comparison with FEM3D. Each set retains the full sampled CSV data (12 corner tracks × 201 stations per component).

The independent PV study yields the following relative profile errors, computed from the same FEM3D reference:

| Load | Component | Navier relative L2 [%] | Lagrange relative L2 [%] |
|---|---|---:|---:|
| Bending | ux | 1.228102 | 0.087632 |
| Bending | uy | 5.123662 | 1.587579 |
| Bending | uz | 2.055384 | 0.105141 |
| Torsion | ux | 4.221504 | 2.793681 |
| Torsion | uy | 4.227370 | 2.840937 |
| Torsion | uz | 6.653939 | 3.528046 |

Errors use 12 polygon corner tracks and 201 uniformly spaced longitudinal stations, not volume integrals. In PV, observed wall-time ratios FEM3D / CSF-CUF Lagrange are 14.81× for bending (769.079 / 51.915 s) and 9.09× for torsion (752.496 / 82.825 s). These are measured workflow timings, not universal speedups.

## Reproducibility

Detailed reproducibility instructions are organized into complementary documents.

### CSF–CUF

**[CSF–CUF reproducibility](docs/CSF_CUF_reproducibility.md)**

This document describes:

- Progressive evolution of the physical CSF models.
- Material and geometrical variation.
- Transverse and longitudinal kinematic approximations.
- Transition from Navier to Lagrange interpolation.
- Benchmark execution commands.
- Longitudinal convergence studies.
- Displacement comparisons with FEM3D.
- Recorded computational performance.

### FEM3D

**[FEM3D reproducibility](docs/FEM3D_reproducibility.md)**

This document describes:

- Construction of the H8 solid finite element mesh from the shared CSF model.
- Material assignment, loads and boundary conditions.
- FEM3D execution and post-processing commands.
- Longitudinal mesh convergence studies.
- Selection of reference solutions.
- Numerical displacement results.
- Recorded computational performance.

### PV longitudinal basis - independent numerical study

**[Prismatic variable material: Navier vs Lagrange](docs/PV_longitudinal_basis.md)**

This page documents the two longitudinal approximations of the same PV physical model, with a common FEM3D reference, global extrema, sampled profile errors and wall times.

### Longitudinal displacement profiles

[Figure reproduction and displacement profile analysis](docs/Displacement_profiles.md) - 24 WebP figures, sampling procedure and relative profile errors.

### Overall PC–PV–TV comparison

[Displacement accuracy and computational performance](docs/PC_PV_TV_comparison.md) - selected configurations, global extrema, longitudinal profiles and measured execution times.

### Additional convergence record

[PV bending FEM3D convergence](docs/PV_bending_FEM3D_convergence.md) - axial mesh refinement data.

The documents are cross-referenced to maintain a consistent description of the shared physical problems and numerical solutions. Solution checkpoints and plots may need to be regenerated locally if not tracked in Git; the reproducibility commands do not depend on storing large binary files in the repository.

## Reference

Carrera, E., and Giunta, G. (2010). *Refined Beam Theories Based on a Unified Formulation*. International Journal of Applied Mechanics, 2(1), 117–143.

https://doi.org/10.1142/S1758825110000500
