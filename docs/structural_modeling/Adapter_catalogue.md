# Additional reusable adapters

[Reading guide](README.md) · [Configuration forms](03_existing_adapters.md) · [Software and verification](Release_and_validation.md)

This selection supplements the four benchmark examples and refers to the implementations in the software repository. The three square-section modules are described separately in [Chapter 3](03_existing_adapters.md#square-section-independent-components-in-the-problem-file). This is a selection of entry points, not an exhaustive inventory or a numerical certification of every possible combination. Use the linked source and the actual installed factory check to confirm availability and compatibility.

The **longitudinal direction** is the solver's physical coordinate `x` along the beam; `y` and `z` are transverse coordinates. A **traction** is a force per unit actual surface area. A **line intensity** is a force per unit length (here, along the longitudinal coordinate unless otherwise specified). A **half-wave** is a sinusoidal variation that is zero at the two ends of the interval and reaches its specified amplitude at the middle. An **axial anchor** fixes a reference axial displacement at one point; an **integrated axial gauge** fixes a reference weighted axial displacement through one equation. Neither is equivalent to a full clamp, which restricts all displacement components over a section.

The entries below use shortened module names for readability. Prefix the combined and load-only entries in the first two tables with `csf.cuf.adapters.problem.`; prefix the constraint entries in the third table with `csf.cuf.adapters.problem.constraints.`. The Python import name is not necessarily the same as the configuration value `problem.type`.

## Combined problem modules

Select one of these using Form A (the case selects the module and the problem supplies its accepted type and options).

| Module | Accepted type | Physical parameters | Constraints included |
|---|---|---|---|
| [surface_halfwave](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/surface_halfwave.py) | `surface_halfwave` | `surface` with `polygon_name` and `edge_start_point_id`; signed `amplitude` in solver z | Full clamps at both ends |
| [torsion_halfwave](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/torsion_halfwave.py) | `torsion_halfwave` | Opposite sinusoidal solver-z line intensities, `amplitude` (default 1) | Full clamps at both ends |
| [torsion_uniform](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/torsion_uniform.py) | `torsion_uniform` | Opposite longitudinally constant solver-z line intensities, `amplitude` (default 1) | Both transverse components on both ends; one axial point anchor |
| [uniform_surface](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/uniform_surface.py) | `uniform_surface` | One `surface` selector; `components: {z: value}`, a signed force per actual area | Both transverse components on both ends; one axial point anchor |
| [bending_torsion_halfwave](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/bending_torsion_halfwave.py) | `carrera_torsion_halfwave` or `carrera_bending_bottom_surface_halfwave` | `amplitude` (default 1); historical automatic geometry selection | Transverse end supports and integrated axial gauge |
| [c_section_cantilever_point_load](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/c_section_cantilever_point_load.py) | `c_section_cantilever` | One nested `force` mapping, with explicit `type: point` or `type: area` | Full start-section coefficient clamp |

For the cantilever module, the point force requires `amplitude` and physical `x`, `y`, `z`; the amplitude is a signed force in solver z. The area force requires physical centre coordinates `x`, `y`, `z`, positive `width` along x and `height` along y. Its `fx`, `fy`, `fz` values are the **total force components**, not traction values; omitted components default to zero, and at least one must be nonzero. The rectangle must fit the constant-z physical boundary according to the adapter's checks. All dimensions use the model's consistent units.

The historical automatic geometry-selection algorithms are not interchangeable with the explicitly selected, geometry-following surface law used in the I-section benchmark. Consult the source before applying them to a new shape; similar names do not prove equal boundary conditions or equal integration measures.

## Independent load modules

| Module | Accepted type | Physical parameters |
|---|---|---|
| [uniform_surface_multi](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/uniform_surface_multi.py) | `composite` (Form C) | One `surface` or a nonempty `surfaces` list, with edge selectors; `components: {z: value}` (force per actual area) |
| [top_edge_torsion_uniform](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/top_edge_torsion_uniform.py) | `composite` (Form C) | `amplitude` (default 1), opposite solver-z force intensities per unit longitudinal length at the leftmost and rightmost maximum-z vertices |

These two load factories impose **no** constraints. The second requires two distinct top vertices with a nonzero transverse lever arm. The line intensity is not a torque; its physical moment depends on the evolving distance between the loaded points.

The directory `loads` also contains historical compatibility modules, including `double_clamped_point_load`, `bending_torsion_halfwave`, `surface_halfwave`, `torsion_halfwave`, `torsion_uniform` and `uniform_surface`. Their factory types follow the historical problem declarations, so they are not automatically compatible with Form C, whose factory type is always `composite`. They may be selected in Form B when the type and parameters agree with the load factory. The compositor calls only the load-side methods of the selected object.

## Independent constraint modules

The following four factories ignore their incoming type and options and construct the named constraint object. This makes them candidates for a split case or composite problem, but the constraint implementation still has to support the selected displacement approximation and physical geometry.

| Constraint module | Effect |
|---|---|
| [full_clamp](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/full_clamp.py) | All displacement coefficients at both endpoint nodes; ordinary uniform transverse coefficient layout |
| [full_clamp_node_dependent](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/full_clamp_node_dependent.py) | All active displacement coefficients at both endpoint nodes, including node-dependent layouts |
| [transverse_supported_integrated_axial](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/transverse_supported_integrated_axial.py) | Both transverse displacement components at both ends; one integrated axial reference equation |
| [transverse_supported_point_anchor](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/transverse_supported_point_anchor.py) | Both transverse displacement components at both ends; one axial point reference at the start, at physical y = 0 and z = 0 |

A coefficient constraint is a physical section clamp only when the chosen displacement interpolation and active coefficient layout supply the intended trace on that section. An anchor also needs to be at an appropriate physical point. See [the physical-to-algebraic explanation](02_loads_and_constraints.md) before selecting any constraint.

## Distinguish an importable helper from a selectable adapter

The configuration loader needs the public function `build_problem(problem_type, options)` (see [Chapter 4](04_custom_adapters.md)). A Python source file may instead define a reusable implementation class intended for another module to construct. Examples are `constraints/full_start_section_clamp.py`, `loads/point_force_global_z_point.py` and `loads/point_force_global_z_area.py`. These files do not individually expose the required factory; the combined cantilever module uses their classes. Their paths therefore cannot simply be substituted as separate case adapter paths.

When a load or constraint is not exposed through a compatible factory, either use the correct existing combined module or write a small wrapper, or implement a new physical law. The [worked custom example](04_custom_adapters.md) explains how to do so and how to verify the result.

For the definitive software inventory, inspect the [upstream directory](https://github.com/giovanniboscu/continuous-section-field/tree/main/src/csf/cuf/adapters/problem) and [problem configuration reference](https://github.com/giovanniboscu/continuous-section-field/blob/main/cuf/docs/yaml_reference/problem_configuration.md). For the installed environment, check the selected configuration using the [factory verification procedure](Release_and_validation.md).
