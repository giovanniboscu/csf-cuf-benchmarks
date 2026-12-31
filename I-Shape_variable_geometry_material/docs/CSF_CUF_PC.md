# Prismatic Constant I-section: problem and case configuration

[Benchmark overview](../README.md) | [CSF-CUF introduction](CSF_CUF_introduction.md) | [Physical model characterization](CSF_actions_PC.md)

The Prismatic Constant (PC) model is defined using Continuous Section Field (CSF) and solved using the Carrera Unified Formulation (CUF). This is the constant-geometry, constant-material reference configuration used to reproduce the initial Carrera and Giunta benchmark. The selected bending and torsion cases use a single nodal trigonometric longitudinal element.

The [physical characterization](CSF_actions_PC.md) already describes the geometry and material properties. This page starts from that model and documents the physical problems and numerical cases. The three physical domains remain unchanged.

## 1. Physical problems

The problem files refer to the same physical model but describe different loading conditions. The problem adapter is selected explicitly in each numerical case. See the [general problem configuration documentation](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/problem_configuration.md).

### 1.1 Bending

Problem file: [bending_PC.yaml](../problem/bending_PC.yaml).

```yaml
model:
  csf_yaml: ../models/double_t_PC.yaml

problem:
  type: surface_halfwave_transverse_supported
  surfaces:
    - polygon_name: bottom_flange
      edge_start_point_id: 0
  amplitude: -1.0
```

The surface traction acts on the exterior surface of the bottom flange, identified by polygon name `bottom_flange` and starting point identifier 0. Its longitudinal half-wave has an amplitude of -1 newton per square millimetre, directed along the negative solver transverse z direction. The adapter integrates the traction over the physical surface.

Implementation: [surface_halfwave_transverse_supported.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/surface_halfwave_transverse_supported.py).

<img src="../img/static_bending.webp" alt="Bending loading and supports" width="100%">

### 1.2 Torsion

Problem file: [torsion_PC.yaml](../problem/torsion_PC.yaml).

```yaml
model:
  csf_yaml: ../models/double_t_PC.yaml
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
| [bending_PC](../cases/bending_PC.yaml) | 18 | `navier_nodal` | 1 | 2 | `[1, 2, 3]` |
| [torsion_PC](../cases/torsion_PC.yaml) | 21 | `navier_nodal` | 1 | 2 | `[1, 2, 3]` |

The transverse approximation uses scaled Maclaurin polynomials of order 18 for bending and 21 for torsion. The longitudinal approximation is the `navier_nodal` basis with one finite element of configured order 2. This nodal finite element basis is not the global single-mode analytical Navier ansatz of the source article.

### 2.2 Selected bending case

[Open the complete case file](../cases/bending_PC.yaml). The configuration below is reproduced from that file.

```yaml
# Carrera-Giunta Tables 9/10: nodal trigonometric FE longitudinal basis.
# Generated from the matching Lagrange case; physical load and constraint adapters unchanged.
# Note: navier_nodal is a nodal FE basis, NOT the paper's global one-mode Navier ansatz.
case:
  name: bending_PC

problem:
  yaml: ../problem/bending_PC.yaml
  adapter: csf.cuf.adapters.problem.surface_halfwave_transverse_supported

cuf:
  basis: scaled_maclaurin
  order: 18

longitudinal:
  method: finite_element
  elements: 1
  basis: navier_nodal
  order: 2
  gauss_order: 30

section_integration:
  method: fixed_gauss_polygon
  gauss_order: 6

solver:
  equilibration:
    iterations: [1,2,3]

output:
  adapter: csf.cuf.adapters.output.displacement_post
  directory: ../output/PC/bending
```

### 2.3 Selected torsion case

[Open the complete case file](../cases/torsion_PC.yaml). The configuration below is reproduced from that file.

```yaml
# Carrera-Giunta Tables 9/10: nodal trigonometric FE longitudinal basis.
# Generated from the matching Lagrange case; physical load and constraint adapters unchanged.
# Note: navier_nodal is a nodal FE basis, NOT the paper's global one-mode Navier ansatz.
case:
  name: torsion_PC

problem:
  yaml: ../problem/torsion_PC.yaml
  adapter: csf.cuf.adapters.problem.torsion_halfwave_transverse_supported

cuf:
  basis: scaled_maclaurin
  order: 21

longitudinal:
  method: finite_element
  elements: 1
  basis: navier_nodal
  order: 2
  gauss_order: 30

section_integration:
  method: fixed_gauss_polygon
  gauss_order: 6

solver:
  equilibration:
    iterations: [1,2,3]

output:
  adapter: csf.cuf.adapters.output.displacement_post
  directory: ../output/PC/torsion
```

### 2.4 Common integration, solver and output settings

The cases request longitudinal Gauss integration order 30 and fixed polygon Gauss integration order 6 for section integration. These are configuration values; the solver may adjust quadrature requirements according to the numerical basis and material law. The material polynomial degree is not explicitly configured in these constant-material cases.

Both selected cases request an equilibration sweep with iterations 1, 2 and 3. The benchmark uses the third result, reported with the suffix `_eq3`. Equilibration is numerical scaling of the algebraic system; it does not change the physical model.

The `displacement_post` output adapter produces the dimensional displacement reports and the numerical solution workflow stores checkpoints in the configured output directory. For the meaning of individual configuration keys, see the [case configuration reference](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/case_configuration.md) and [solver equilibration guide](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/CSF_CUF_solver_equilibration_iterations.md).

## 3. Execute the selected cases

From the benchmark directory, with the installed software environment active:

```bash
csf-cuf cases/bending_PC.yaml
csf-cuf cases/torsion_PC.yaml
```

For installation and dependencies, see the [installation guide](../../docs/Installation.md). For output interpretation and comparison commands, see [benchmark reproducibility](CSF_CUF_reproducibility.md).

## Results and comparison

For displacement fields and reference comparisons, continue to the [overall benchmark comparison](PC_PV_TV_comparison.md), [longitudinal displacement profiles](Displacement_profiles.md), and [three-dimensional finite element reproducibility](FEM3D_reproducibility.md).
