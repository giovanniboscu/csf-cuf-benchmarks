# Square-section beam — loads and initial clamp

[Square benchmark](../README.md) · [General guide](../../docs/structural_modeling/README.md) · [Existing adapter configuration](../../docs/structural_modeling/03_existing_adapters.md)

The Continuous Section Field (CSF; campo continuo di sezione) supplies the taper and material properties; the Carrera Unified Formulation (CUF; formulazione unificata di Carrera) supplies the displacement approximation. Here an **adapter** is a module that projects the physical force into the chosen displacement representation or converts a prescribed boundary displacement into equations.

This example isolates the effect of changing loading while keeping the same initial physical clamp. The benchmark is under development; this page documents its inspected input files, not a claim that the numerical study is complete.

## 1. Physical setup and units

![Cantilever beam and boundary conditions](../img/CantileverBeamBoundaryConditions.png)

The initial section is fixed and the final section is free to deform except for the applied external load. The member has length 0.1 metres, an initial square side of 0.010 metres and final side of 0.005 metres. The cross-section centroid lies on the longitudinal axis.

Use metres, newtons and pascals. The solver's $x$ coordinate is longitudinal; $y,z$ are transverse physical coordinates. The geometry file's historical `z` station key is longitudinal; see the [coordinate guide](../../docs/structural_modeling/01_model_problem_case.md#12-coordinate-convention-the-same-position-two-names).

The [one-domain geometry](../models/geometry.yaml), [four-domain geometry](../models/geometry_4domains.yaml) and [sixteen-domain geometry](../models/geometry_16domains.yaml) all describe the same outer geometry and continuous material laws.

**Installation note:** check that the installed software can construct the selected problem using its physical point-force or end-torque adapter and the start-clamp adapter. Use the [software interface and verification procedure](../../docs/structural_modeling/Release_and_validation.md), which checks the actual configuration rather than a software release number.

## 2. Compare the actual problem and case files

| Physical loading | Problem file | Numerical case | Domain count |
|---|---|---|---:|
| Longitudinal tension: 100 newtons in positive $x$ | [axial](../problems/axial.yaml) | [axial](../cases/axial.yaml) | 1 |
| Transverse bending: 100 newtons in positive $y$ | [bending](../problems/bending.yaml) | [bending](../cases/bending.yaml) | 1 |
| Bending in two transverse directions: 100 newtons in positive $y$ and 100 in positive $z$ | [biaxial bending](../problems/biaxial_bending.yaml) | [biaxial bending](../cases/biaxial_bending.yaml) | 1 |
| End torque: 1 newton-metre about positive $x$ | [torsion](../problems/torsion.yaml) | [torsion](../cases/torsion.yaml) | 16 |
| Same end torque, one domain | [torsion](../problems/torsion_1domain.yaml) | [torsion](../cases/torsion_1domain.yaml) | 1 |
| Same end torque, four domains | [torsion](../problems/torsion_4domains.yaml) | [torsion](../cases/torsion_4domains.yaml) | 4 |

In the first three rows the force position is identical. In the last three rows the continuous end-face traction and prescribed torque are identical in physical intent, while the domain representation changes. Compare corresponding actual geometry and force resultants before interpreting differences as approximation effects.

## 3. Separate the load from the constraints

The composite declaration consists of one load component and one constraint component. The solver-facing object is constructed automatically by the [compositor](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/problem/problem_api.py). No problem adapter is declared in the case file.

For axial tension, the full [problem file](../problems/axial.yaml) is:

```yaml
model:
  csf_yaml: ../models/geometry.yaml
problem:
  type: composite
  load:
    adapter: csf.cuf.adapters.problem.loads.physical_point_load
    x_fraction: 1.0
    point:
      y: 0.0
      z: 0.0
    components:
      x: 100.0
  constraint:
    adapter: csf.cuf.adapters.problem.constraints.physical_start_section_clamp
    location: start
```

The `x_fraction` value 1 places the force at the final section: the coordinate is zero plus the complete 0.1-metre length. `point` defines the transverse centroid, and `components` gives the force direction and magnitude. The positive force acts along the beam and extends it. Omitted components are zero. Changing `components.x` to `components.y` produces transverse bending; supplying both transverse components produces biaxial bending.

The [point-force implementation](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_point_load.py) multiplies the physical force by the actual transverse and longitudinal function values. It maps each active function to its global coefficient index and returns the projected load. The [general derivation](../../docs/structural_modeling/02_loads_and_constraints.md#22-concentrated-force-scalar-to-vector) explains the calculation.

## 4. End torque

A torque is a moment of force about an axis. The [16-domain problem](../problems/torsion.yaml) changes only the load module and uses the refined domain model:

```yaml
model:
  csf_yaml: ../models/geometry_16domains.yaml
problem:
  type: composite
  load:
    adapter: csf.cuf.adapters.problem.loads.physical_end_section_torque
    moment_x: 1.0
    gauss_order: 12
  constraint:
    adapter: csf.cuf.adapters.problem.constraints.physical_start_section_clamp
    location: start
```

The prescribed 1 newton-metre torque is distributed as a continuous transverse traction over the physical end face. It is not a concentrated twist coefficient. For a coordinate relative to the end-face centroid, the traction is proportional to the perpendicular radial direction and normalized by the geometrical polar second moment. See the [complete force and moment derivation](../../docs/structural_modeling/02_loads_and_constraints.md#24-torque-as-a-distributed-physical-traction).

The source [physical_end_section_torque.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_end_section_torque.py) performs three conceptually separate operations:

1. Generate integration points on the quadrilateral domains of the final section; use the determinant of the physical coordinate transformation to obtain actual area weights.
2. Compute the geometric centroid and polar moment, construct traction values, and verify zero net force and the requested torque.
3. Project these tractions through the transverse basis at the final physical section and through the longitudinal functions at the final element endpoint, then assemble them into the global vector.

The scalar `gauss_order` controls the end-face load integration, independently of `section_integration.gauss_order` in the numerical case. Domains must be convex, non-overlapping, counterclockwise quadrilaterals without holes. The load does not use Young's or shear modulus to weight its traction.

## 5. Initial-section clamp, independent of the force

The installed [physical_start_section_clamp.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/physical_start_section_clamp.py) is common to all these problems. It obtains the first physical section directly from the compositor, not from the point-force or torque module.

It samples the transverse functions on each initial quadrilateral and determines the independent zero-displacement equations using a numerical rank calculation. For each independent scalar trace direction it creates one row for each of the three displacement components. This makes the physical statement “zero displacement on the initial section” independent of the force type. The current module accepts only `location: start`; it should not be assumed to support arbitrary endpoint layouts or polygons. The [trace calculation](../../docs/structural_modeling/02_loads_and_constraints.md#two-implemented-clamp-realizations) explains the rank and scaling operations.

## 6. Run and extend the examples

From this benchmark directory, with the installed package:

```bash
csf-cuf cases/axial.yaml
csf-cuf cases/bending.yaml
csf-cuf cases/biaxial_bending.yaml
csf-cuf cases/torsion.yaml
```

For torsional domain comparisons use the [one-domain case](../cases/torsion_1domain.yaml) and [four-domain case](../cases/torsion_4domains.yaml), with their distinct output directories. Refer to the current [manual steps](../MANUAL_STEPS.md) and benchmark-specific validation documents for result extraction and reference comparison.

To write a new physical force or clamp, consult the [custom adapter tutorial](../../docs/structural_modeling/04_custom_adapters.md). It deliberately uses this axial problem with independent custom modules and a custom combined module, without modifying these benchmark files.
