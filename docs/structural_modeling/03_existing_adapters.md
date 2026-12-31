# 3. Use existing problem adapters

[Previous: loads and constraints](02_loads_and_constraints.md) · [Reading guide](README.md) · [Next: custom adapters](04_custom_adapters.md)

A **problem adapter** is a Python module whose factory function creates the object used to build the load vector, constraints, or both. A **factory function** is a function that interprets configuration parameters and constructs the appropriate object. All existing problem adapter modules use the entry point `build_problem(problem_type, options)`.

The Continuous Section Field (CSF; campo continuo di sezione) is the source of physical geometry and material; the Carrera Unified Formulation (CUF; formulazione unificata di Carrera) defines the approximation of displacement. The adapter connects the prescribed physical problem to the latter. The input files use YAML (YAML Ain't Markup Language; Italian: non è un linguaggio di marcatura; a readable nested data format).

## Software interface and module availability

The following syntax describes the interfaces implemented in the [main repository](https://github.com/giovanniboscu/continuous-section-field). Before solving, check that the installed software can construct the problem with the selected adapter modules and their parameters; see [software interface and verification](Release_and_validation.md). If a module is unavailable, follow the repository installation instructions or implement a physically equivalent adapter and verify it. Do not silently substitute differently named modules.

## Three supported configuration forms

The following three forms are deliberately distinguished. They describe two software responsibilities (load and constraints), with three ways to declare them.

### Form A — one adapter, selected in the case file

The adapter created by the selected module supplies both `build_load_vector` and `build_constraints`. The problem file contains the type and the options accepted by this module.

The benchmark label `PC` means *Prismatic Constant*: constant geometry and material. Excerpt of [I-section bending case](../../I-Shape_variable_geometry_material/cases/bending_PC.yaml):

```yaml
problem:
  yaml: ../problem/bending_PC.yaml
  adapter: csf.cuf.adapters.problem.surface_halfwave_transverse_supported
```

The [physical problem](../../I-Shape_variable_geometry_material/problem/bending_PC.yaml) contains:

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

The adapter name is a dotted Python module reference: each dot separates a package or module name; the parser imports the named installed module. For a local Python file instead, use a relative reference such as `../adapters/my_problem.py`, resolved from the case file's directory. The actual module, not a global lookup of `problem.type`, defines the meaning of `surfaces` and `amplitude`.

### Form B — two modules, both selected in the case file

The case selects one load module and one constraint module. Both factories receive the same physical problem type and the same options mapping from the problem file. The loader composes their results; the solver still receives one object.

Excerpt of [C-section uniform case](../../C-Shape_local_volumetric_enrichment/cases/LE_h1.yaml). The filename label `LE` identifies the Lagrange expansion family used in this benchmark:

```yaml
problem:
  yaml: ../problem/C12_h1_edge.yaml
  load_adapter: csf.cuf.adapters.problem.loads.double_clamped_point_load
  constraint_adapter: csf.cuf.adapters.problem.constraints.full_clamp_node_dependent
```

The [C-section problem](../../C-Shape_local_volumetric_enrichment/problem/C12_h1_edge.yaml):

```yaml
model:
  csf_yaml: ../models/C12_h1.yaml
problem:
  type: double_clamped_point_load
  x_fraction: 0.5
  point:
    y: 0.1
    z: 0.05
  components:
    z: -1000.0
```

The load module is a compatibility view of the historical combined adapter: the factory returns the historical object, but the compositor calls only its load-side methods. The constraint module uses the active coefficient count at each longitudinal endpoint. See the [load compatibility module](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/double_clamped_point_load.py) and [clamp implementation](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/full_clamp_node_dependent.py).

The objects need not be of the same class. The constraint factory must be compatible with the options passed to it; this particular constraint factory ignores the physical options and always supplies two full clamps. Do not assume all constraint factories behave that way.

### Form C — composite problem, with independent components in the problem file

A **composite problem** combines exactly one load component and one constraint component into the solver-facing problem object. In this declaration, the case only points to the problem file; the problem specifies its own modules and each receives only its own options.

Excerpt of [square case](../../Square-Shape_variable_geometry_material/cases/axial.yaml):

```yaml
problem:
  yaml: ../problems/axial.yaml
```

The [square axial problem](../../Square-Shape_variable_geometry_material/problems/axial.yaml):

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

The load factory receives `"composite"` and only `x_fraction`, `point` and `components`. The constraint factory receives `"composite"` and only `location`. The component key `adapter` is removed from these dictionaries before invoking the factories. Thus the support can be reused with a different load without repeating load-specific fields.

A local module reference in either component is relative to the **problem file** (not the case). The compositor may optionally pass the shared geometry to a constraint via `bind_section_context` before building the load; the constraint is not dependent on the load module.

**Interface requirements:**

- There is exactly one `load` mapping and exactly one `constraint` mapping. Lists named `loads` or `constraints` are rejected. A single custom load component may implement several physical forces internally.
- No `type` inside a component, and no automatic adapter registry based on a type.
- Do not use any of `adapter`, `load_adapter` or `constraint_adapter` in the case when `problem.type: composite`.
- With a non-composite problem, specify either `adapter` alone or both split keys. Using only one split key, or mixing the combined and split keys, is an error.

These rules come from [case.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/case.py), [problem_api.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/problem/problem_api.py) and the [command entry point](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/__main__.py). They are not inferred from the file naming conventions.

## Square section: independent components in the problem file

| Physical situation | Load module | Physical options |
|---|---|---|
| Axial tension; force along the beam | [physical_point_load](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_point_load.py) | `x_fraction: 1.0`, `point: {y: 0.0, z: 0.0}`, `components: {x: 100.0}` |
| Bending in one direction | Same point-force module | `components: {y: 100.0}`; same location |
| Bending in two transverse directions | Same point-force module | `components: {x: 0.0, y: 100.0, z: 100.0}`; same location |
| Torsion of the free end | [physical_end_section_torque](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_end_section_torque.py) | `moment_x: 1.0`, `gauss_order: 12` |

- `x_fraction` is the longitudinal position measured as a fraction of the interval from start (0) to end (1). Both endpoints are legal. `point.y` and `point.z` are physical transverse coordinates, not reference-element coordinates or fractions of the section width. Components use the model's force units. Omitted components mean zero, and at least one must be nonzero. The source validates the types/range but does not check whether the transverse point lies in the material; the modeller must verify this at the selected station.
- For the torque, `moment_x` is a nonzero signed torque about positive solver $x$, expressed in newton-metres in this benchmark. `gauss_order` is an integer at least 3, with default 12, for integration of the end-face traction. This adapter does not take a point or a force component. It accepts finite convex counterclockwise quadrilateral domains without holes or overlaps (non-overlap is a modelling requirement), and checks the physical force and torque integrals. See [derivation](02_loads_and_constraints.md#24-torque-as-a-distributed-physical-traction).
- All six square problem files use [physical_start_section_clamp](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/physical_start_section_clamp.py), with `location: start` (the only allowed location; also the default). It imposes zero physical displacement on the initial section via independent sampled trace equations. It does not simply restrain a single point. The supported geometry is the documented quadrilateral configuration; arbitrary polygons and arbitrary node-dependent endpoint layouts are not claimed.
- The full dotted reference prefix is `csf.cuf.adapters.problem.loads.` for the load modules and `csf.cuf.adapters.problem.constraints.` for the clamp.

See the [square benchmark's complete input comparison](../../Square-Shape_variable_geometry_material/docs/Loads_and_constraints.md).

## I-section: combined modules

| Module under `csf.cuf.adapters.problem` | Physical problem type | Main options | Support scheme |
|---|---|---|---|
| [surface_halfwave_transverse_supported](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/surface_halfwave_transverse_supported.py) | `surface_halfwave_transverse_supported` | Exactly one `surface` mapping or nonempty `surfaces` list; each has `polygon_name` and `edge_start_point_id`; finite signed `amplitude` | Both transverse components on both ends plus mean axial gauge |
| [torsion_halfwave_transverse_supported](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/torsion_halfwave_transverse_supported.py) | Canonical `torsion_halfwave_transverse_supported`; historical alias `carrera_torsion_halfwave` | `amplitude` for opposite half-wave line intensities | Same physical end support scheme |

A **gauge** here is a single equation fixing a reference for an otherwise undetermined rigid translation. It must not be confused with clamping the axial displacement. For surface selection, `edge_start_point_id` is zero-based: 0 selects the first and second vertices; the last vertex is followed by the first. The actual surface law supports edges with constant transverse solver $z$ at each end section, and includes the longitudinal slope between them. The case uses force per actual surface area. The torsion adapter selects two opposite extreme vertices and uses force per unit longitudinal coordinate. It is not a generic torque adapter for arbitrary cross-sections. The two forms and calculations are explained [in the I-section chapter](../../I-Shape_variable_geometry_material/docs/Loads_and_constraints.md).

Do not replace either of these modules by similarly named `surface_halfwave` or `torsion_halfwave` without inspecting the support implementation: the names are similar, but the boundary conditions need not be the same.

## C-section: separate case-selected modules

Both C-section studies use the historical type `double_clamped_point_load` with `x_fraction`, a physical point and a force vector, and the same case-selected pair described in Form B. The point force can be projected using the active terms of each node even when the transverse approximation varies along the beam. The clamp counts only the active coefficients of the two ends. See [C-section guide](../../C-Shape_local_volumetric_enrichment/docs/Loads_and_constraints.md) and [clamp-enrichment guide](../../C-Shape_local_volumetric_enrichment_clamps/docs/Loads_and_constraints.md).

The same historical combined adapter is also available as [csf.cuf.adapters.problem.double_clamped_point_load](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/double_clamped_point_load.py); it includes a complete double-clamped problem. The split arrangement exposes the separately selectable constraint implementation.

## Choosing an adapter for another problem

See also the [additional adapter catalogue](Adapter_catalogue.md), which distinguishes combined modules, independent load and constraint modules, and implementation helpers.

1. Write down the physical load location, direction, magnitude, distribution and integration measure, and the physical displacement constraints.
2. Select the installed module only if its law, geometry scope, units, constraint scheme and supported approximation match those requirements.
3. Choose one of the three configurations; read the factory's accepted options before editing the input.
4. Verify the input, the force and moment resultants and the constrained physical displacement. Examples of other predefined problem types are in the [upstream problem reference](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/problem_configuration.md). The [module directory](https://github.com/giovanniboscu/continuous-section-field/tree/main/src/csf/cuf/adapters/problem) is the authoritative inventory of implementations, including other uniform and half-wave loads and specialized cases; this guide documents the modules used by these four examples, not an exhaustive compatibility guarantee.
5. If no existing module fits, implement the required physical law in a custom adapter. [The next chapter](04_custom_adapters.md) shows the actual interface and a runnable tutorial.
