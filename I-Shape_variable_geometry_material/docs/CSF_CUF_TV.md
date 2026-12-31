# Tapered Variable I-section: problem and case configuration

[Benchmark overview](../README.md) | [CSF-CUF introduction](CSF_CUF_introduction.md) | [Physical model characterization](CSF_actions_TV.md)

The Tapered Variable (TV) model is defined using Continuous Section Field (CSF) and solved using the Carrera Unified Formulation (CUF). This configuration combines continuous geometric variation with the same material laws as the Prismatic Variable model. The selected cases use degree-six Lagrange longitudinal elements; additional cases investigate changes in the transverse order and longitudinal mesh.

The [physical characterization](CSF_actions_TV.md) already describes the geometry and material properties. This page starts from that model and documents the physical problems and numerical cases. The three physical domains remain unchanged.

## 1. Physical problems

The problem files refer to the same physical model but describe different loading conditions. The problem adapter is selected explicitly in each numerical case. See the [general problem configuration documentation](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/problem_configuration.md).

### 1.1 Bending

Problem file: [bending_TV.yaml](../problem/bending_TV.yaml).

```yaml
model:
  csf_yaml: ../models/double_t_TV.yaml

problem:
  type: surface_halfwave_transverse_supported
  surfaces:
    - polygon_name: bottom_flange
      edge_start_point_id: 0
  amplitude: -1.0
```

The surface traction acts on the exterior surface of the bottom flange, identified by polygon name `bottom_flange` and starting point identifier 0. Its longitudinal half-wave has an amplitude of -1 newton per square millimetre, directed along the negative solver transverse z direction. The adapter integrates the traction over the physical surface. In this tapered model, integration is over the actual tapered surface.

Implementation: [surface_halfwave_transverse_supported.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/surface_halfwave_transverse_supported.py).

<img src="../img/static_bending.webp" alt="Bending loading and supports" width="100%">

### 1.2 Torsion

Problem file: [torsion_TV.yaml](../problem/torsion_TV.yaml).

```yaml
model:
  csf_yaml: ../models/double_t_TV.yaml
problem:
  type: torsion_halfwave_transverse_supported
  amplitude: 1.0
```

The torsion adapter defines two opposite longitudinal half-wave line loads on diagonally opposite flange edges. The configured amplitude is 1 newton per millimetre of longitudinal coordinate. The loaded edges and opposite directions are implemented by the adapter, rather than explicitly listed in the problem file.

Implementation: [torsion_halfwave_transverse_supported.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/torsion_halfwave_transverse_supported.py).

<img src="../img/static_torsion.webp" alt="Torsion loading and supports" width="100%">

### 1.3 Boundary conditions and coordinate conventions

Both adapters impose the two transverse displacement constraints at the ends. Axial displacement and end warping are not clamped. A mean axial displacement condition along the centroid line removes rigid axial translation, as explained in the [benchmark reproducibility document](CSF_CUF_reproducibility.md#2-loads-supports-and-numerical-input).

The physical model uses a longitudinal coordinate named z, whereas the structural solver uses x as its longitudinal coordinate. See the [coordinate conventions](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/coordinate_systems.md) and the benchmark [displacement convention](CSF_CUF_reproducibility.md#31-components-and-extrema).

## 2. Numerical cases

The case configuration does not redefine the geometry, material laws, load intensities or constraints. It references the problem file, chooses the corresponding adapter and specifies how the structural displacement field is approximated.

### 2.1 Selected configurations

| Case file | Transverse order | Longitudinal basis | Elements | Configured order | Equilibration iterations |
|---|---:|---|---:|---:|---|
| [bending_TV_N18_E2_P6](../cases/longitudinal_FE/bending_TV_N18_E2_P6.yaml) | 18 | `lagrange` | 2 | 6 | `1` |
| [torsion_TV_N21_E2_P6](../cases/longitudinal_FE/torsion_TV_N21_E2_P6.yaml) | 21 | `lagrange` | 2 | 6 | `[1]` |

The transverse approximation uses scaled Maclaurin polynomials of order 18 for bending and 21 for torsion. The selected longitudinal approximation uses two Lagrange finite elements of polynomial degree six. The case name uses N for the transverse expansion order, E for the number of longitudinal elements, and P for polynomial degree. These names do not describe the number of physical polygonal domains.

### 2.2 Selected bending case

[Open the complete case file](../cases/longitudinal_FE/bending_TV_N18_E2_P6.yaml). The configuration below is reproduced from that file.

```yaml
case:
  name: bending_TV_N18_E2_P6

problem:
  yaml: ../../problem/bending_TV.yaml
  adapter: csf.cuf.adapters.problem.surface_halfwave_transverse_supported

cuf:
  basis: scaled_maclaurin
  order: 18

longitudinal:
  method: finite_element
  elements: 2
  basis: lagrange
  order: 6
  gauss_order: 30
  material_polynomial_degree: 3
section_integration:
  method: fixed_gauss_polygon
  gauss_order: 6

solver:
  equilibration:
    iterations: 1

output:
  adapter: csf.cuf.adapters.output.displacement_post
  directory: ../../output/TV/longitudinal_FE/bending_N18_E2_P6
```

### 2.3 Selected torsion case

[Open the complete case file](../cases/longitudinal_FE/torsion_TV_N21_E2_P6.yaml). The configuration below is reproduced from that file.

```yaml
case:
  name: torsion_TV_N21_E2_P6

problem:
  yaml: ../../problem/torsion_TV.yaml
  adapter: csf.cuf.adapters.problem.torsion_halfwave_transverse_supported

cuf:
  basis: scaled_maclaurin
  order: 21

longitudinal:
  method: finite_element
  elements: 2
  basis: lagrange
  order: 6
  gauss_order: 30
  material_polynomial_degree: 3

section_integration:
  method: fixed_gauss_polygon
  gauss_order: 6

solver:
  equilibration:
    iterations: [1]

output:
  adapter: csf.cuf.adapters.output.displacement_post
  directory: ../../output/TV/longitudinal_FE/torsion_N21_E2_P6
```

### 2.4 Common integration, solver and output settings

The cases request longitudinal Gauss integration order 30 and fixed polygon Gauss integration order 6 for section integration. These are configuration values; the solver may adjust quadrature requirements according to the numerical basis and material law. The cases set `material_polynomial_degree: 3`, identifying the maximum longitudinal material polynomial degree supplied to the numerical integration procedure.

The selected bending case requests scalar `1` and produces the unsuffixed displacement report; the torsion case uses the list `[1]` and produces the `_eq1` report. Both perform one equilibration iteration. Equilibration is numerical scaling of the algebraic system; it does not change the physical model.

The `displacement_post` output adapter produces the dimensional displacement reports and the numerical solution workflow stores checkpoints in the configured output directory. For the meaning of individual configuration keys, see the [case configuration reference](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/case_configuration.md) and [solver equilibration guide](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/CSF_CUF_solver_equilibration_iterations.md).

## 3. Execute the selected cases

From the benchmark directory, with the installed software environment active:

```bash
csf-cuf cases/longitudinal_FE/bending_TV_N18_E2_P6.yaml
csf-cuf cases/longitudinal_FE/torsion_TV_N21_E2_P6.yaml
```

For installation and dependencies, see the [installation guide](../../docs/Installation.md). For output interpretation and comparison commands, see [benchmark reproducibility](CSF_CUF_reproducibility.md).

## 4. Additional numerical investigations

| Case file | Transverse order | Longitudinal basis | Elements | Configured order | Equilibration iterations |
|---|---:|---|---:|---:|---|
| [bending_TV](../cases/bending_TV.yaml) | 18 | `navier_nodal` | 1 | 2 | `[1, 2, 3]` |
| [bending_TV_N20](../cases/bending_TV_N20.yaml) | 20 | `navier_nodal` | 1 | 2 | `[1, 2, 3]` |
| [torsion_TV](../cases/torsion_TV.yaml) | 21 | `navier_nodal` | 1 | 2 | `[1, 2, 3]` |
| [bending_TV_N18_E3_P6](../cases/longitudinal_FE/bending_TV_N18_E3_P6.yaml) | 18 | `lagrange` | 3 | 6 | `1` |
| [torsion_TV_N21_E3_P6](../cases/longitudinal_FE/torsion_TV_N21_E3_P6.yaml) | 21 | `lagrange` | 3 | 6 | `[1]` |

For bending, the nodal trigonometric cases compare transverse order 18 with order 20 at fixed longitudinal basis. At fixed transverse order, the Navier-to-Lagrange comparison changes the longitudinal approximation and the configured equilibration setting. The two- versus three-element Lagrange comparison changes the longitudinal mesh while retaining degree six and the same transverse order.

For torsion, the nodal trigonometric case provides the baseline and the three-element Lagrange case provides the longitudinal refinement check. See the [complete reproducibility document](CSF_CUF_reproducibility.md) for convergence results and selection criteria.

The additional cases can be run with:

```bash
csf-cuf cases/bending_TV.yaml
csf-cuf cases/bending_TV_N20.yaml
csf-cuf cases/torsion_TV.yaml
csf-cuf cases/longitudinal_FE/bending_TV_N18_E3_P6.yaml
csf-cuf cases/longitudinal_FE/torsion_TV_N21_E3_P6.yaml
```

## Results and comparison

For displacement fields and reference comparisons, continue to the [overall benchmark comparison](PC_PV_TV_comparison.md), [longitudinal displacement profiles](Displacement_profiles.md), and [three-dimensional finite element reproducibility](FEM3D_reproducibility.md).
