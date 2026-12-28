# Local volumetric enrichment in CSF-CUF

A progressive tutorial: from a constant sectional approximation to independent, localized three-dimensional enrichments.

![The C-section beam and its enriched volumes](../img/fig9_expansion_volumes.webp)

*Figure 1. Benchmark-generated visualization of the local volumetric enrichment. The colours distinguish uniform and mixed transition volumes.*

## 1. Start with the physical model

The objective is to increase the resolution of the displacement approximation only where additional kinematic detail is required. The geometry, material, loading and supports remain unchanged.

The Continuous Section Field (CSF) describes the geometry and material distribution. The Carrera Unified Formulation (CUF) describes the displacement approximation over that geometry. The transverse expansion and longitudinal finite-element discretization are independent choices.

The example is the double-clamped C-section benchmark in the [CSF-CUF benchmarks repository](https://github.com/giovanniboscu/csf-cuf-benchmarks/tree/main/C-Shape_local_volumetric_enrichment).

| Physical quantity | Value |
|---|---:|
| Beam length L | 1 m |
| Overall section height and width | 100 mm × 100 mm |
| Wall thickness | 5 mm |
| Cross-sectional area | 1,450 mm² |
| Young's modulus | 71.7 GPa |
| Poisson's ratio | 0.3 |
| Applied force | −1,000 N in global z |
| Load location | x = 0.5 m, y = 0.1 m, z = 0.05 m |
| Supports | Full clamps at both ends |
| Section partition | 12 named quadrilateral polygons |

The section is prismatic. The same 12 polygons are defined at stations S0 and S1, with matching identifiers. The coordinates used throughout this guide are the solver coordinates: x is longitudinal; y and z are transverse. Since the beam starts at x = 0, the normalized coordinate is s = x/L.

**Scope and verification.** The guide describes the prismatic named-expansion implementation of `nodal_mixed` with conforming L9 interior enrichment. The original structural calculation used the implicit Lagrange default. The explicit syntax in this guide was checked with the actual case parser and instantiated basis plugin from the available CSF-CUF source snapshot containing the named-expansion implementation. This is a parser and basis check, not a new structural solve. The sectional illustrations use the actual geometry in the benchmark model; the longitudinal illustrations use the supplied element boundaries.

## 2. Identify the case and the physical problem

```yaml
case:
  name: LE_h1_p66_local_web1_corner_p4_L150_L100
problem:
  yaml: ../../problem/C12_h1_edge.yaml
  load_adapter: csf.cuf.adapters.problem.loads.double_clamped_point_load
  constraint_adapter: csf.cuf.adapters.problem.constraints.full_clamp_node_dependent
```

- `case.name` identifies the analysis.
- `problem.yaml` selects the physical problem. That file points to `models/C12_h1.yaml` and defines the physical load.
- `load_adapter` transforms the point force into generalized CUF forces.
- `constraint_adapter` enforces the end clamps on the active displacement coefficients of each boundary node, accommodating different nodal catalogues.

Paths are relative to the case YAML under `cases/local_enrichment/`. The physical problem is independent of the subsequent approximation settings.

## 3. Select a node-dependent CUF basis

```yaml
cuf:
  basis: nodal_mixed
  order: 4
  basis_options:
    expansions:
```

The `nodal_mixed` basis allows every longitudinal FE node to carry its own transverse approximation. A named catalogue can be reused by many nodes; its name, for example E0, is independent of its family.

The top-level `cuf.order: 4` is retained from the benchmark. For the declared LE family, the actual interior polynomial degrees are set by `polygon_orders`; the top-level order is not a cap on those degrees. If TE catalogues are active, it specifies their maximum active Taylor order.

Let $F_\tau(y,z)$ be a transverse function from the common catalogue, $N_n(x)$ a global longitudinal shape function, and $\mathcal A_n$ the set of active transverse terms at node n. The displacement field is

$$
\mathbf u(x,y,z)=\sum_{n=0}^{66}N_n(x)
\sum_{\tau\in\mathcal A_n}F_\tau(y,z)\mathbf q_{n\tau}.
$$

Each vector coefficient $\mathbf q_{n\tau}$ has three displacement components. The same transverse catalogue is not required at every node.

## 4. Define the baseline expansion E0

Under `cuf.basis_options.expansions`, write:

```yaml
      E0:
        family: LE
        default_order: 2
        polygon_orders: {}
```

LE denotes the Lagrange Expansion family. The default order 2 selects the conforming L9 approximation on each quadrilateral. There are nine local scalar functions per polygon. The empty map means no additional interior functions are introduced.

The 12-domain C-section has 75 distinct global L9 scalar functions, rather than 12 × 9 independent functions, because adjacent polygons share interface functions.

Any longitudinal node assigned E0 carries this original sectional catalogue.

## 5. Define the flange-enriched expansion E1

```yaml
      E1:
        family: LE
        default_order: 2
        polygon_orders:
          top_flange_4_0: 6
          top_flange_5_0: 6
```

E1 preserves all 75 baseline functions and adds interior polynomial modes to two polygons near the loaded edge of the top flange. Every other polygon retains its original L9 representation.

A polygon is selected by its name in the CSF model, not by an index in a separate approximation mesh. The name must identify a unique domain. The implementation uses the declared initial-station S0 names, including when CSF internally represents interpolated domain names using both station identifiers.

## 6. Define E2: a second independent local enrichment

```yaml
      E2:
        family: LE
        default_order: 2
        polygon_orders:
          top_flange_4_0: 6
          top_flange_5_0: 6
          web_0_1: 4
          top_web_corner_0_0: 4
```

E2 includes the same two flange enrichments as E1. It also introduces degree-4 interior modes in the upper half of the web and the top web corner. The two sets of enriched polygons can therefore be activated over different longitudinal intervals.

![Three transverse expansions on the actual C-section](../img/transverse_expansions.webp)

*Figure 2. E0, E1 and E2 share the same 12 physical polygons. Blue identifies degree-6 interior enrichment; orange identifies degree-4 interior enrichment. The scalar catalogue sizes are 75, 123 and 139.*

![Names and locations of the four selected domains](../img/polygon_identifiers.webp)

*Figure 3. The four exact polygon names in the YAML map to these four domains in the CSF model.*

| Domain | E0 | E1 | E2 |
|---|---:|---:|---:|
| `top_flange_4_0` | 2 | 6 | 6 |
| `top_flange_5_0` | 2 | 6 | 6 |
| `web_0_1` | 2 | 2 | 4 |
| `top_web_corner_0_0` | 2 | 2 | 4 |
| All other eight domains | 2 | 2 | 2 |

The numbers specify the interior degree in each natural transverse coordinate. A degree-6 entry is **L9 plus hierarchical interior modes**, not a full Q6 element with new high-order interface nodes.

## 7. How the interior enrichment works

For a selected quadrilateral D, introduce its natural coordinates $a,b\in[-1,1]$. The additional functions are

$$
B_{ij}(a,b)=(1-a^2)(1-b^2)P_i(a)P_j(b),
$$

where $P_i$ and $P_j$ are Legendre polynomials, with

$$
0\le i,j\le p-2,\qquad (i,j)\ne(0,0).
$$

The mode (0,0) is already the L9 central function and is excluded from the additional catalogue. Each new function is extended by zero outside its own polygon.

![Examples of hierarchical interior modes](../img/interior_modes.webp)

*Figure 4. The central L9 interior mode and two examples of added modes. All vanish on the four polygon edges, even when their interior values change sign.*

The factor $(1-a^2)(1-b^2)$ is zero on every polygon edge. No additional interface displacement coefficient is introduced. Adjacent polygons can carry different interior degrees while retaining their shared L9 traces. This gives transverse $C^0$ displacement continuity; continuity of derivatives is not imposed.

The number of extra scalar functions per polygon is

$$
m(p)=(p-1)^2-1=p(p-2).
$$

| Interior degree | Added scalar functions per polygon |
|---:|---:|
| 2 | 0 |
| 4 | 8 |
| 6 | 24 |

The three catalogues therefore contain:

| Catalogue | Calculation | Scalar functions | Displacement coefficients per node |
|---|---|---:|---:|
| E0 | 75 | 75 | 225 |
| E1 | 75 + 2 × 24 | 123 | 369 |
| E2 | 75 + 2 × 24 + 2 × 8 | 139 | 417 |

Internally, CSF-CUF builds a common catalogue containing the union of active modes. Each node uses exactly the subset defined by its named expansion. The baseline and common enrichment functions are not duplicated.

The named expansions define **what** can be enriched; the longitudinal discretization and nodal assignments define **where** the enrichment acts.

## 8. Define the longitudinal discretization

Before assigning the catalogues to node groups, it is essential to understand where the nodes come from. The longitudinal interpolation is separate from the transverse approximation.

The complete supplied longitudinal block, with the Lagrange basis specified explicitly, is:

```yaml
longitudinal:
  method: finite_element
  basis: lagrange
  order: 3
  element_boundaries:
  - 0.0
  - 0.05
  - 0.1
  - 0.15000000000000002
  - 0.2
  - 0.26666666666666666
  - 0.33333333333333337
  - 0.4
  - 0.42500000000000004
  - 0.45
  - 0.475
  - 0.5
  - 0.525
  - 0.55
  - 0.575
  - 0.6
  - 0.6666666666666666
  - 0.7333333333333334
  - 0.8
  - 0.8500000000000001
  - 0.9
  - 0.95
  - 1.0
  gauss_order: 5
  material_polynomial_degree: 0
```

### 8.1 Method, basis and order

- `method: finite_element` selects the longitudinal finite-element method.
- `basis: lagrange` selects the equally spaced nodal Lagrange functions explicitly.
- `order: 3` means cubic interpolation, with four local nodes in each element.

These are longitudinal settings, distinct from L9 and the transverse degrees 4 and 6.

For element e with normalized endpoints $s_e$ and $s_{e+1}$, the local nodes are

$$
s_{3e+j}=s_e+\frac{j}{3}(s_{e+1}-s_e),\qquad j=0,1,2,3.
$$

Neighbouring finite elements share the endpoint node. For example, elements 0 and 1 use global indices (0, 1, 2, 3) and (3, 4, 5, 6).

![Two cubic elements sharing their endpoint](../img/cubic_connectivity.webp)

*Figure 5. Two adjacent cubic elements have seven distinct global nodes, not eight.*

For a connected one-dimensional Lagrange mesh with $n_e$ elements and longitudinal order $p_x$, the number of global nodes is $n_e p_x+1$.

### 8.2 Explicit element boundaries

The supplied list contains 23 **element boundaries**, not 23 interpolation nodes. It defines 22 elements with five zones:

| Normalized interval | Number of elements | Element length for L = 1 m |
|---|---:|---:|
| 0.0–0.2 | 4 | 50 mm |
| 0.2–0.4 | 3 | 66.667 mm |
| 0.4–0.6 | 8 | 25 mm |
| 0.6–0.8 | 3 | 66.667 mm |
| 0.8–1.0 | 4 | 50 mm |
| **Total** | **22** | |

The corresponding number of global nodes is

$$
n_{\mathrm{nodes}}=22\times3+1=67.
$$

![Actual nonuniform longitudinal mesh](../img/longitudinal_mesh.webp)

*Figure 6. The prescribed element boundaries and the associated 67 interpolation nodes. The central region is more finely discretized.*

The decimal representations in the YAML are preserved from the supplied benchmark. The coordinates are normalized, must be finite and strictly increasing, and must start and end at 0 and 1.

### 8.3 Uniform mesh versus explicit mesh: verified syntax

For a uniform mesh, use the alternative form:

```yaml
longitudinal:
  method: finite_element
  basis: lagrange
  order: 3
  elements: 10
  gauss_order: 5
  material_polynomial_degree: 0
```

This defines ten uniform elements and 31 global cubic interpolation nodes. This is an independent example, not a direct replacement for the nonuniform 22-element discretization with the original 67-node groups.

The following shorthand was considered:

```yaml
element_boundaries: 20
```

That proposed syntax is **not supported**: `element_boundaries` requires a YAML sequence of normalized coordinates. Use `elements: 20` to request twenty uniform elements. The two mesh keys are alternatives, not simultaneous settings.

The distinction was checked by executing `csf.cuf.case.load_case` from the available source snapshot on temporary copies of the benchmark case. The built-in Lagrange plugin was also instantiated.

| Syntax tested | Actual parser result |
|---|---|
| Omit longitudinal `basis` | Accepted; resolves to `lagrange` |
| Explicit `basis: lagrange` with all 23 boundaries | Accepted; longitudinal settings identical to implicit default |
| `elements: 10` instead of the boundaries | Accepted |
| `element_boundaries: 20` | Rejected: a YAML sequence is required |
| Both `elements` and `element_boundaries` | Rejected: exactly one must be defined |

The instantiated plugin produced reference nodes −1, −1/3, 1/3 and 1. These map to equally spaced physical nodes in each element. The implementation uses `src/csf/cuf/case.py` for parsing, `src/csf/cuf/core/external_longitudinal_basis.py` for basis-reference resolution, and `src/csf/cuf/longitudinal_expansions/lagrange.py` for the built-in basis.

## 9. Assign the expansions to longitudinal nodes

Return to `cuf.basis_options`. The `node_groups` block is at the same indentation level as `expansions`:

```yaml
    node_groups:
      - nodes: [0, 26]
        expansion: E0
      - nodes: [27, 29]
        expansion: E1
      - nodes: [30, 36]
        expansion: E2
      - nodes: [37, 39]
        expansion: E1
      - nodes: [40, 66]
        expansion: E0
```

The notation `nodes: [first, last]` identifies an **inclusive range of global interpolation node indices**, starting at zero. It does not specify element indices, physical coordinates or a list containing only two nodes.

Every node must be assigned exactly once. The ranges must be consecutive, starting from 0, without gaps or overlaps. The expansion key must exist in the named catalogue.

| Global node range | Catalogue | Number of nodes | Nodal span x/L |
|---|---|---:|---|
| 0–26 | E0 | 27 | 0–0.441667 |
| 27–29 | E1 | 3 | 0.450000–0.466667 |
| 30–36 | E2 | 7 | 0.475000–0.525000 |
| 37–39 | E1 | 3 | 0.533333–0.550000 |
| 40–66 | E0 | 27 | 0.558333–1 |
| **Total** | | **67** | |

![Catalogue assignments along the longitudinal nodes](../img/nodal_assignment.webp)

*Figure 7. The upper diagram shows the five groups in node-index space. The lower diagram shows their actual positions in the central part of the beam.*

Useful reference nodes:

| Global node | x/L | Expansion |
|---:|---:|---|
| 21 | 0.400 | E0 |
| 24 | 0.425 | E0 |
| 27 | 0.450 | E1 |
| 30 | 0.475 | E2 |
| 33 | 0.500 | E2 |
| 36 | 0.525 | E2 |
| 39 | 0.550 | E1 |
| 42 | 0.575 | E0 |
| 45 | 0.600 | E0 |

If the longitudinal mesh or the interpolation order changes, the number and positions of nodes change. The groups must be constructed again for the intended physical enrichment intervals.

## 10. From different nodes to mixed finite elements

A finite element is not required to have one uniform expansion. Its four interpolation nodes may carry different transverse catalogues.

For example, element 8 (zero-based numbering) spans x/L = 0.425–0.450. Its nodes and catalogues are:

| Global node | 24 | 25 | 26 | 27 |
|---|---:|---:|---:|---:|
| Expansion | E0 | E0 | E0 | E1 |

![Actual mixed transition element](../img/mixed_element.webp)

*Figure 8. The enriched endpoint node 27 contributes its additional modes within the element even though the other three nodes carry E0.*

For a single added flange function B, the contribution in this element has the form

$$
\mathbf u_B=N_{27}(x)B(y,z)\mathbf q_{27,B}.
$$

The mode is absent at nodes 24, 25 and 26. The cardinal property of the Lagrange basis makes its contribution zero at those nodes. At node 27 the coefficient is shared with the following element.

No fourth expansion type is needed for this transition. The FE interpolation automatically combines the catalogues of its own nodes.

## 11. Why the actual enriched lengths are 150 mm and 100 mm

The span of the enriched **nodes** is not the span of the enriched **volume**.

Consider global node 27 at x/L = 0.450. It is the shared endpoint of the elements [0.425, 0.450] and [0.450, 0.475]. Its global cubic Lagrange function is nonzero within those two elements except at its roots, and is zero outside them. It is one at node 27 and zero at all other interpolation nodes.

For a local coordinate $t\in[0,1]$, the endpoint shape functions are

$$
N_R(t)=\tfrac92 t(t-\tfrac13)(t-\tfrac23),\qquad
N_L(t)=-\tfrac92(t-\tfrac13)(t-\tfrac23)(t-1).
$$

![Support of the enriched global endpoint node](../img/nodal_support.webp)

*Figure 9. The right-end function of the element to the left and the left-end function of the element to the right form the global function of node 27. Negative lobes are part of cubic interpolation, not a monotone blending law.*

The transverse enrichment is multiplied by these longitudinal functions. Consequently its support extends to the neighbouring unenriched element boundaries, rather than stopping at the first and last enriched nodal positions.

### 11.1 Flange enrichment, L150

The two flange domains carry degree-6 modes in **both E1 and E2**, so their active nodal range is 27–39, inclusive.

- First enriched node: x = 0.450 m.
- Last enriched node: x = 0.550 m.
- First element containing an active flange mode starts at x = 0.425 m.
- Last element containing an active flange mode ends at x = 0.575 m.

The closure of the support is [0.425, 0.575] m. Its length is

$$
L_{\mathrm{flange}}=(0.575-0.425)\,\mathrm m=150\,\mathrm{mm}.
$$

### 11.2 Web and corner enrichment, L100

The degree-4 modes occur only in E2, whose active nodal range is 30–36.

- First enriched node: x = 0.475 m.
- Last enriched node: x = 0.525 m.
- First supporting element starts at x = 0.450 m.
- Last supporting element ends at x = 0.550 m.

The closure of the support is [0.450, 0.550] m. Its length is

$$
L_{\mathrm{web+corner}}=(0.550-0.450)\,\mathrm m=100\,\mathrm{mm}.
$$

![Different physical support lengths and nodal activation spans](../img/volumetric_support.webp)

*Figure 10. Dots show the nodes carrying the extra modes; shaded intervals show the entire supporting volume's longitudinal extent. Both bands are centred at midspan but have different lengths.*

| Enriched polygons | Interior degree | Active nodes | Nodal span | Supporting elements (zero-based) | Physical support |
|---|---:|---|---:|---|---:|
| Two top flange polygons | 6 | 27–39 | 100 mm | 8–13 | 150 mm |
| Upper web and top corner | 4 | 30–36 | 50 mm | 9–12 | 100 mm |

Support here means the union of the supports of the active nodal shape functions. Particular solution coefficients may vanish, and additional zero crossings can occur in an interval. At the outer endpoints of each interval, the corresponding enrichment vanishes.

These two independent regions give the name **L150-L100**. The volume plot in Figure 1 distinguishes 244 unchanged polygon-element volumes, 12 uniformly enriched volumes (8 flange and 4 web/corner), and 8 mixed transition volumes. Their total is 264 = 12 × 22.

## 12. Displacement continuity between neighbouring volumes

Two mechanisms combine to preserve $C^0$ continuity.

**Across lateral polygon interfaces:** the added transverse functions vanish on the four edges of the parent polygon. The displacement trace is formed by the original conforming L9 catalogue, shared by adjacent domains. This remains true for any longitudinal interpolation of the added modes.

**Across longitudinal element faces:** the Lagrange interpolation has the cardinal property at the shared node. Let $x_b$ be a boundary shared by adjacent longitudinal elements b-left and b-right, and let $\mathcal A_b$ and $\mathbf q_{b\tau}$ denote the shared node's active set and coefficients. Only that shared global node contributes to the trace:

$$
\mathbf u(x_b^-,y,z)=
\sum_{\tau\in\mathcal A_b}F_\tau(y,z)\mathbf q_{b\tau}
=\mathbf u(x_b^+,y,z).
$$

Both elements use the same global node, active catalogue and coefficients. If the shared node is E0, the added modes vanish at that interface; if it is E1 or E2, both sides use the same enrichment trace. The nodal construction thus covers interfaces between enriched and unenriched longitudinal volumes.

The interface displacement jump is zero in the approximation space. Continuity of displacement derivatives ($C^1$) is not part of this formulation; stresses obtained from the derivatives can have distinct elemental one-sided limits.

## 13. Set the numerical integration

The last two entries in the longitudinal block are:

```yaml
  gauss_order: 5
  material_polynomial_degree: 0
```

The longitudinal Gauss order requests five integration points per element. A five-point Gauss-Legendre rule is exact for a polynomial of degree at most nine in the integration coordinate. The benchmark solver reported a longitudinal degree estimate of 8, minimum Gauss order 5 and effective order 5.

The material polynomial degree of zero declares constant longitudinal material dependence for quadrature degree assessment. It does not independently assign a material; that remains the role of the CSF model.

The cross-sectional integration is specified separately:

```yaml
section_integration:
  method: fixed_gauss_polygon
  gauss_order: 9
```

This selects fixed Gaussian quadrature on the sectional polygons, with requested order 9. In the benchmark, the effective order was 9 and the basis-derived minimum was 7. The sectional quadrature is independent of the longitudinal order.

## 14. Configure the solver and output

```yaml
solver:
  correctionMITC: false
  verifyMITCAssembly: false
  equilibration:
    iterations: 3
sampling:
  stations:
  - 0.0
  - 0.5
  - 1.0
  displacement_samples: 201
  stress_grid: 41
output:
  adapter: ../../tools/output_adapter.py
  directory: ../../output/LE_h1_p66_local_web1_corner_p4_L150_L100
```

The MITC correction and its assembly verification are disabled in this benchmark. Three equilibration iterations are requested for numerical scaling of the constrained linear system; these do not add approximation functions or modify the physical model.

The sampling entries describe reporting settings and do not determine the FE nodes. For this particular custom output adapter, the native CSV profile is evaluated at the 67 longitudinal FE nodes. The separate Figure 9 post-processing utility can recover profiles on its own sampling grid from the saved continuous displacement field. Thus `displacement_samples: 201` is not the number of nodes or the number of points written by the custom nodal-profile adapter.

The output directory identifies where the calculated profile and CUF solution checkpoint are saved.

## 15. Count the degrees of freedom

The constant approximation LE22 uses E0 at all 67 nodes:

$$
n_{\mathrm{LE22}}=67\times75\times3=15,075.
$$

The enriched approximation uses:

| Catalogue | Nodes | Scalar functions per node | Displacement components | Assembled displacement DOFs |
|---|---:|---:|---:|---:|
| E0 | 54 | 75 | 3 | 12,150 |
| E1 | 6 | 123 | 3 | 2,214 |
| E2 | 7 | 139 | 3 | 2,919 |
| **Total** | **67** | | | **17,283** |

The 2,208 additional DOFs can also be counted directly by enrichment family:

$$
\Delta n=3(13\times2\times24+7\times2\times8)=2,208.
$$

The increase relative to LE22 is 14.65%. These are assembled displacement DOFs before the treatment of constraints. The recorded constrained KKT systems include 450 additional multiplier unknowns, giving dimensions 15,525 and 17,733, respectively. Neither the 139-function union catalogue nor the KKT system dimension is the number of active displacement DOFs.

This accounting shows the effect of localization: functions are added only at the nodes and within the polygons selected for enrichment.

## 16. The complete input file

The blocks discussed above assemble into the following single case YAML. The only presentation change to the original benchmark file is the explicit declaration of the Lagrange longitudinal basis. The supplied decimal boundary coordinates are preserved.


```yaml
case:
  name: LE_h1_p66_local_web1_corner_p4_L150_L100
problem:
  yaml: ../../problem/C12_h1_edge.yaml
  load_adapter: csf.cuf.adapters.problem.loads.double_clamped_point_load
  constraint_adapter: csf.cuf.adapters.problem.constraints.full_clamp_node_dependent
cuf:
  basis: nodal_mixed
  order: 4
  basis_options:
    expansions:
      E0:
        family: LE
        default_order: 2
        polygon_orders: {}

      E1:
        family: LE
        default_order: 2
        polygon_orders:
          top_flange_4_0: 6
          top_flange_5_0: 6

      E2:
        family: LE
        default_order: 2
        polygon_orders:
          top_flange_4_0: 6
          top_flange_5_0: 6
          web_0_1: 4
          top_web_corner_0_0: 4

    node_groups:
      - nodes: [0, 26]
        expansion: E0
      - nodes: [27, 29]
        expansion: E1
      - nodes: [30, 36]
        expansion: E2
      - nodes: [37, 39]
        expansion: E1
      - nodes: [40, 66]
        expansion: E0     

longitudinal:
  method: finite_element
  basis: lagrange
  order: 3
  element_boundaries:
  - 0.0
  - 0.05
  - 0.1
  - 0.15000000000000002
  - 0.2
  - 0.26666666666666666
  - 0.33333333333333337
  - 0.4
  - 0.42500000000000004
  - 0.45
  - 0.475
  - 0.5
  - 0.525
  - 0.55
  - 0.575
  - 0.6
  - 0.6666666666666666
  - 0.7333333333333334
  - 0.8
  - 0.8500000000000001
  - 0.9
  - 0.95
  - 1.0
  gauss_order: 5
  material_polynomial_degree: 0
section_integration:
  method: fixed_gauss_polygon
  gauss_order: 9
solver:
  correctionMITC: false
  verifyMITCAssembly: false
  equilibration:
    iterations: 3
sampling:
  stations:
  - 0.0
  - 0.5
  - 1.0
  displacement_samples: 201
  stress_grid: 41
output:
  adapter: ../../tools/output_adapter.py
  directory: ../../output/LE_h1_p66_local_web1_corner_p4_L150_L100
```

## 17. Files and execution

Execute from the root of the C-section benchmark directory after installing CSF-CUF:

```bash
csf-cuf cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml
```

| File or module | Responsibility |
|---|---|
| `models/C12_h1.yaml` | Physical C-section geometry, polygon identifiers and material laws |
| `problem/C12_h1_edge.yaml` | Physical point load and reference to the CSF model |
| `cases/LE_h1.yaml` | Constant LE22 baseline |
| `cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml` | Named catalogues, node assignments, longitudinal mesh, solver and output settings |
| `src/csf/cuf/case.py` | Case settings and mesh syntax validation |
| `src/csf/cuf/expansions/nodal_mixed.py` | Named expansion parsing, union catalogue and active nodal subsets |
| `src/csf/cuf/expansions/lagrangeL9_v4.py` | Conforming baseline L9 sectional basis |
| `src/csf/cuf/expansions/lagrangeL9_hierarchical.py` | Polygon-supported hierarchical interior functions |
| `src/csf/cuf/longitudinal_expansions/lagrange.py` | Equally spaced longitudinal Lagrange functions |
| `csf.cuf.adapters.problem.loads.double_clamped_point_load` | Generalized force construction from the physical point load |
| `csf.cuf.adapters.problem.constraints.full_clamp_node_dependent` | End-clamp constraints for the active node-dependent basis |
| `tools/output_adapter.py` | Native displacement and axial stress profiles |
| `tools/generate_fig9_uniform_LE.py` | Profile recovery and Figure 9 comparison from solution checkpoints |
| `tools/plot_expansion_volumes10.py` | Volumetric visualization of assigned expansions |

The numerical reference and the complete comparison are described separately in the benchmark's [FEM3D manual reproducibility guide](https://github.com/giovanniboscu/csf-cuf-benchmarks/blob/main/C-Shape_local_volumetric_enrichment/docs/FEM3D_manual_reproducibility.md) and [Figure 9 comparisons](https://github.com/giovanniboscu/csf-cuf-benchmarks/blob/main/C-Shape_local_volumetric_enrichment/docs/FIG9_comparisons.md).

## 18. The essential design principle

Local volumetric enrichment in this example is obtained by combining three declarative decisions:

1. **The CSF model** defines the physical domains.
2. **The named transverse expansions** determine which additional functions can act in each domain.
3. **The longitudinal mesh and nodal assignments** determine the three-dimensional support of those functions.

Changing a named expansion modifies the sectional approximation at its assigned nodes. Changing the node groups changes the location and extent of its support. The L150-L100 configuration combines these operations to define two distinct enriched bands within a single continuous displacement field, while retaining the original geometry, materials, loads and end constraints.
