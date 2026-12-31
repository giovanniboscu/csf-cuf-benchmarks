# C-section beam - point force and two clamps with local enrichment

[C-section benchmark](../README.md) · [General guide](../../docs/structural_modeling/README.md) · [Custom adapter development](../../docs/structural_modeling/04_custom_adapters.md)

The Continuous Section Field (CSF; campo continuo di sezione) describes the physical member. The Carrera Unified Formulation (CUF; formulazione unificata di Carrera) represents its displacement. An **adapter** converts a physical load or displacement constraint into the algebraic data required by that representation.

This study uses separate adapters selected in the **case file**, not the independent-options composite declaration used in the square-section study. The physical problem is shared across the uniform and locally enriched approximations.

## 1. Physical force and supports

The physical model is a prismatic C-section beam of length 1 metre with twelve named quadrilateral section domains. The model uses metres and newtons. Solver coordinate $x$ is longitudinal; $y,z$ are transverse. Both ends are fully clamped; all three physical displacement components vanish on each end section. A downward concentrated force of 1,000 newtons is applied at the midpoint of the beam, at the physical transverse point $(y,z)=(0.1,0.05)$ metres.

The [physical model](../models/C12_h1.yaml) defines geometry and material. The [shared problem file](../problem/C12_h1_edge.yaml) states:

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

The point is specified by its longitudinal fraction and physical transverse coordinates, not by a finite-element node number. The negative component defines direction, and the magnitude has units of force, not intensity.

The [uniform case](../cases/LE_h1.yaml) supplies the two adapter module references:

```yaml
problem:
  yaml: ../problem/C12_h1_edge.yaml
  load_adapter: csf.cuf.adapters.problem.loads.double_clamped_point_load
  constraint_adapter: csf.cuf.adapters.problem.constraints.full_clamp_node_dependent
```

The label `LE` identifies the Lagrange-based expansion family. The [locally enriched case](../cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml) selects the same two modules, with a different relative path to the exact same physical problem.

The loader invokes both factories with the shared problem type and options. The [load module](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/double_clamped_point_load.py) is a thin compatibility view of the [historical combined point-load adapter](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/double_clamped_point_load.py); the compositor calls only the load-side methods of that object. The separate [full-clamp module](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/full_clamp_node_dependent.py) supplies the constraints. This is the case-selected split form explained in the [general adapter guide](../../docs/structural_modeling/03_existing_adapters.md#form-b---two-modules-both-selected-in-the-case-file).

## 2. What local volumetric enrichment changes

A **kinematic enrichment** introduces additional displacement functions so the numerical approximation can represent more complex deformations. It does not create a new material law or a new load. The **support** of a function is the region where that function may be nonzero. An enriched function with a limited sectional support and longitudinal support adds resolution in a three-dimensional region.

The nine-node Lagrange quadrilateral approximation is quadratic in both section reference directions. The benchmark calls this uniform expansion `LE22` because both reference polynomial degrees are two. The 12 conforming quadrilaterals have shared sectional nodes, giving 75 scalar sectional functions. A longitudinal mesh of 22 cubic elements supplies 67 global nodes.

The common catalogue contains all ordinary and additional hierarchical functions. A **hierarchical interior function** vanishes on the edges of its associated polygon; it enriches the interior without changing the existing shared quadratic edge trace. The `nodal_mixed` basis assigns a subset of the common catalogue to each longitudinal node.

In the selected `L150-L100` configuration, the named 150-millimetre and 100-millimetre longitudinal support regions contain additional interior functions on selected polygons:

| Named expansion | Active global nodes | Contents |
|---|---|---|
| `E0` | 0–26 and 40–66 | Ordinary quadratic Lagrange throughout |
| `E1` | 27–29 and 37–39 | Additional degree-six interior functions in two upper-flange polygons |
| `E2` | 30–36 | Same upper-flange enrichment plus degree-four interior functions in the named web/corner polygons |

Each expansion is explicitly defined; `E2` does not automatically inherit `E1`. The chosen polygons and nodal groups define the enriched volumes. The actual support includes the adjacent longitudinal elements where those node functions are nonzero.

See the [complete enriched input](../cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml) and [benchmark explanation](../README.md). The geometry and material, force, clamps, and original longitudinal mesh remain identical between the uniform and central-enrichment cases.

## 3. How the point force is projected with active functions

The physical point force implementation locates only one longitudinal element at the given fraction, even when the point coincides with a shared node. In this example the midpoint is an explicit longitudinal element boundary. The force is not duplicated.

For each active displacement function, the projected force is its physical force component multiplied by its transverse function value at the actual point and by the corresponding longitudinal function value. The global layout may give different local positions to the same catalogue term on different nodes. The adapter finds that local position with `active_terms(node)` and `index(node=..., tau=..., component=...)`. See [the virtual-work derivation](../../docs/structural_modeling/02_loads_and_constraints.md#22-concentrated-force-scalar-to-vector).

A hierarchical interior function that vanishes at the physical load point receives no direct force contribution from the point load. It can still influence the solution through the coupled structural stiffness, since all active generalized displacement coefficients are solved together. Do not infer the usefulness of enrichment merely from the direct load-vector entries.

## 4. How the full clamp counts only active endpoint coefficients

The separate clamp module uses the basis size active at each longitudinal end node, rather than the total size of the enriched catalogue.

A degree of freedom is an independent scalar coefficient of the selected displacement representation before constraints. At either end, the three components each have 75 active ordinary sectional functions in the above two configurations. Therefore the first end contributes 3 × 75 = 225 zero-coefficient equations, and the second another 225, for 450 scalar constraint rows. The unknown generalized amplitudes of interior nodes remain part of the solution.

This is why a local middle-region enrichment is compatible with the same end-clamp adapter and does not increase the constraint count in these cases. For an approximation whose active endpoint functions change, the module recomputes its endpoint counts. The interpretation as a physical full clamp assumes an interpolatory longitudinal endpoint and an independent endpoint transverse representation.

## 5. Verification

The two configurations can be solved from this benchmark directory:

```bash
csf-cuf cases/LE_h1.yaml
csf-cuf cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml
```

Use the [main step-by-step benchmark documentation](../README.md) for result recovery, numerical comparisons and independent solid-model reference. The same physical force and supports must be reproduced in the solid model. A concentrated force creates strong local stress gradients; do not identify a point stress at the applied load with a converged physical reference.

The companion [clamp-enrichment study](../../C-Shape_local_volumetric_enrichment_clamps/docs/Loads_and_constraints.md) preserves the force and both end constraints but increases resolution near the supports.
