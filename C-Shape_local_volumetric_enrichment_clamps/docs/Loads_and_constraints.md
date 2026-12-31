# C-section beam — refinement near the clamps

[Clamp-enrichment benchmark](../README.md) · [General guide](../../docs/structural_modeling/README.md) · [Central-enrichment study](../../C-Shape_local_volumetric_enrichment/docs/Loads_and_constraints.md)

The Continuous Section Field (CSF; campo continuo di sezione) defines geometry and material. The Carrera Unified Formulation (CUF; formulazione unificata di Carrera) defines the displacement representation. A **clamp** prescribes all three displacement components to vanish across a physical end section. Local kinematic enrichment adds functions with limited spatial support; it does not change the constraint itself.

## 1. Keep the physical problem fixed

The companion C-section benchmark improves resolution near the applied concentrated force. This study asks a different question: can resolution near the two supports also be improved while the external force and the support law remain identical?

The physical model is still the [twelve-domain C-section](../models/C12_h1.yaml) with the same length and material. The [shared physical problem](../problem/C12_h1_edge.yaml) remains a force of 1,000 newtons in the negative transverse $z$ direction, at the longitudinal midpoint with transverse coordinates $(y,z)=(0.1,0.05)$ metres, with full end clamps.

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

All configurations retain the same load and constraint modules selected by the case. The [final refined case](../cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.yaml) has:

```yaml
problem:
  yaml: ../../problem/C12_h1_edge.yaml
  load_adapter: csf.cuf.adapters.problem.loads.double_clamped_point_load
  constraint_adapter: csf.cuf.adapters.problem.constraints.full_clamp_node_dependent
```

The relative path differs from a top-level case because this file is in a nested directory. It does not identify a different physical problem.

## 2. Distinguish the support from the refinement

The kinematic basis contains ordinary nine-node Lagrange functions and additional interior functions supported on selected quadrilaterals. The expansion group `E0` represents the ordinary quadratic configuration; `E1` and `E2` represent the central refinements; `E3` represents the end-region refinement. These are configuration identifiers, not physical substances or loads.

The progressive study uses the following documented configurations:

| Configuration label | Change in numerical approximation |
|---|---|
| Uniform [LE22](../cases/LE_h1.yaml) | The two reference directions of each section domain have polynomial degree two throughout; 22 longitudinal elements |
| [L150-L100](../cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml) | Central enrichment in regions with longitudinal supports of 150 and 100 millimetres; same original mesh |
| [Clamps P4](../cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4.yaml) | Also enrich end regions with interior polynomial degree four |
| [Clamps P6](../cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p6.yaml) | Increase the end-region interior degree to six on the corresponding mesh |
| [Clamps P4 h28](../cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.yaml) | Degree-four end-region enrichment and a refined longitudinal partition containing 28 elements |

The label `P4` or `P6` denotes the interior polynomial degree, and `h28` identifies the 28-element longitudinal partition in this benchmark. The distinction matters: comparing degree-four and degree-six clamps on the same longitudinal partition isolates the transverse degree change. Comparing the original degree-four and 28-element degree-four versions includes a longitudinal refinement and redistribution of the active end-region node groups.

## 3. Why endpoint constraints are unchanged in the final case

The [final case](../cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.yaml) uses cubic (degree-three) longitudinal interpolation and 28 elements, yielding 85 global longitudinal nodes. The node identifiers start at zero and end at 84.

Its configured endpoint groups are:

```yaml
node_groups:
  - nodes: [0, 0]
    expansion: E0
  - nodes: [1, 14]
    expansion: E3
  - nodes: [15, 35]
    expansion: E0
  - nodes: [36, 38]
    expansion: E1
  - nodes: [39, 45]
    expansion: E2
  - nodes: [46, 48]
    expansion: E1
  - nodes: [49, 69]
    expansion: E0
  - nodes: [70, 83]
    expansion: E3
  - nodes: [84, 84]
    expansion: E0
```

The intervals refer to inclusive global node indices. Both actual end nodes (0 and 84) use the ordinary expansion. The adjacent nodes have the greater resolution in the end regions, and their interpolatory longitudinal functions vanish at the clamped boundaries. This is a deliberate numerical distribution, not a change to the physical clamps.

The [node-dependent full clamp implementation](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/full_clamp_node_dependent.py) reads the number of active coefficients at each actual endpoint, which remains 75 scalar terms in this configuration. It creates 3 × (75 + 75) = 450 rows. The common catalogue may contain many more terms that are inactive at those end nodes. The constraint code must not attempt to constrain nonexistent endpoint coefficients.

The point-force module still projects the very same physical force using the new element interpolation and active coefficient layout. No special load needs to be introduced near the clamps because the stress gradients there emerge from the original support condition and the structure's equilibrium.

## 4. What to check in the results

Refining near the support is meaningful because the physical boundary restriction creates strong local gradients even though no additional external load acts there. Verify the zero displacement trace at both ends, confirm the same external force resultant, and compare stresses at common physical locations. Near boundaries measure the error over finite physical regions, not merely one stress sample. Changing the longitudinal mesh can change where derivatives have distinct one-sided values; align sampling locations and report limits consistently.

The [benchmark main documentation](../README.md) provides the complete progressive comparison, physical-volume error measures, computational costs, figures and reproducibility commands. See the [verification guide](../../docs/structural_modeling/05_verification.md) for the distinction between physical conditions, algebraic diagnostics and approximation convergence.
