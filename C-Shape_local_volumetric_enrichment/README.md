# CSF-CUF: Local volumetric enrichment of a C-section beam

![L150-L100: distinct volumetric enrichment supports](output/fig9_expansion_volumes.webp)

This benchmark demonstrates how a refined beam model based on the Continuous Section Field (CSF) and the Carrera Unified Formulation (CUF) can be enriched locally in three spatial dimensions while retaining its original sectional partition and longitudinal finite-element discretization.

The starting point is a uniform sectional Lagrange expansion (LE22). Selected sectional domains are then enriched with hierarchical interior functions over two different longitudinal support lengths. The resulting configuration, **L150-L100**, introduces additional kinematic resolution close to the applied load, without a new geometric partition or a separate three-dimensional solid mesh.

The physical model, approximation space and numerical solution remain separate. Both CUF configurations use the same geometry, material, loads and boundary conditions. An independently discretized three-dimensional OpenSees model provides the numerical reference for their comparison.

## 1. Benchmark and reference

The benchmark follows the C-section example in Figure 9 and Table 1 of Carrera, Zappino and Li (2018), *Composites Part B: Engineering*, 132, 35-48 ([DOI: 10.1016/j.compositesb.2017.08.008](https://doi.org/10.1016/j.compositesb.2017.08.008)). The published ABAQUS curves provide an external comparison for the FEM3D reference. The study of volumetric enrichment uses the independently calculated OpenSees H20 solution as its numerical reference.

| Physical quantity | Value |
|---|---:|
| Beam length | 1 m |
| Overall section width and height | 100 mm × 100 mm |
| Wall thickness | 5 mm |
| Section area | 1,450 mm² |
| Young's modulus | 71.7 GPa |
| Poisson's ratio | 0.3 |
| Boundary conditions | Fully clamped at both ends |
| Vertical point load | -1,000 N |
| Load position in CSF coordinates | (0.5, 0.1, 0.05) m |
| Observation line | y = 0.1 m, z = 0.045 m |

The CSF longitudinal coordinate is x; the paper uses y for the longitudinal direction. Vertical displacement w is reported in mm and axial stress in MPa. The two stress values stored at a longitudinal interface correspond to its left and right limits on the same observation line.

### Numerical reference and acceptance criteria

The OpenSees reference uses quadratic 20-node hexahedral elements (H20) generated from a single C-shaped contour. The final reference is **NX118 T5 S50**, with 38,940 elements, 182,263 nodes and 539,991 free displacement DOFs.

The refinement criteria are defined on the Figure 9 line profiles over the entire beam length: relative displacement L2 difference at most 0.1%, and relative axial stress L2 difference at most 1%. The longitudinal and transverse refinement pairs hold the other mesh parameters fixed. Squared differences are integrated on the union of profile coordinates, retaining one-sided stress values at interval boundaries.

| Refinement pair | Displacement L2 | Axial stress L2 | Result |
|---|---:|---:|---|
| NX108 T5 S100 → NX118 T5 S100 | 0.000095% | 0.804043% | PASS |
| NX118 T5 S60 → NX118 T5 S50 | 0.088395% | 0.485764% | PASS |

**[FEM3D manual reproducibility procedure](docs/FEM3D_manual_reproducibility.md)** provides the mesh-generation, OpenSees/MUMPS solution, profile-extraction and refinement-check commands. The final reference can be reproduced directly, followed by the convergence study.

![OpenSees H20 reference and the published Figure 9 curves](output/fig9_final_fem3d_comparison/fig9_profiles.webp)

[Figure 9 reference detail](output/fig9_final_fem3d_comparison/fig9_midspan.webp) · [FEM3D refinement profiles](output/convergence_no_abaqus/fig9_profiles.webp) · [Refinement detail](output/convergence_no_abaqus/fig9_midspan.webp)

## 2. From uniform sectional kinematics to localized volumetric enrichment

### 2.1 Uniform LE22 configuration

The C-section is partitioned into 12 conforming quadrilateral domains in the physical CSF model. Each domain uses a nine-node tensor-product quadratic Lagrange expansion (LE9, denoted LE22 in this benchmark because its degree is two in both natural coordinates). Sectional interface nodes are shared.

The longitudinal approximation uses 22 finite elements of degree three with Lagrange interpolation, giving 67 global longitudinal nodes. The same sectional expansion is active at every longitudinal node.

The uniform sectional catalogue contains 75 scalar functions. With three displacement components, the assembled displacement DOF count is:

$$
N_{\mathrm{LE22}}=3\times75\times67=15,075.
$$

### 2.2 Hierarchical interior enrichment

For a quadrilateral domain $d$, let $(a,b)\in[-1,1]^2$ be its natural coordinates. The ordinary L9 sectional functions are retained. The enriched space adds the interior functions

$$
B_{ij}^{(d)}(a,b)=(1-a^2)(1-b^2)P_i(a)P_j(b),
$$

where $P_i$ and $P_j$ are Legendre polynomials, with indices $0\leq i,j\leq p_d-2$, excluding $(0,0)$. The excluded function is already the central L9 basis function.

For a prescribed interior degree $p_d$, the number of additional scalar functions per domain is

$$
m_d=(p_d-1)^2-1=p_d(p_d-2).
$$

| Interior degree | Added scalar modes per domain | Total local scalar functions |
|---:|---:|---:|
| 2 | 0 | 9 |
| 4 | 8 | 17 |
| 6 | 24 | 33 |

This is a hierarchical interior enrichment of L9: the sectional edge traces remain quadratic, while higher-degree functions act inside the selected quadrilateral. Geometry mapping and material assignment are unchanged. The polynomial hierarchy is available in the prismatic, conforming quadrilateral configuration used here.

### 2.3 Volumetric localization

At global longitudinal node $n$, the active sectional functions form the set $\mathcal S_n$. With longitudinal Lagrange shape functions $N_n(x)$, the displacement expansion is

$$
\mathbf u_h(x,y,z)=
\sum_n N_n(x)\sum_{\tau\in\mathcal S_n}
F_\tau(y,z)\,\mathbf q_{n\tau}.
$$

Each additional sectional interior function is multiplied by the longitudinal shape function of a node where it is active. Its support is therefore contained in the product of the longitudinal shape-function support and its sectional polygon. A selection of polygons and longitudinal nodes defines a three-dimensional enriched region.

The `nodal_mixed` basis builds a common catalogue and assigns the appropriate active subset to each node. The uniform L9 functions remain present throughout the beam. Inactive hierarchical modes do not generate additional global displacement DOFs. All active coefficients, including the ordinary ones, are solved together through the existing CUF weak form.

### 2.4 Displacement continuity

The enrichment is conforming in the displacement space:

- **Transverse faces:** every added interior function vanishes on the entire boundary of its sectional polygon. The shared L9 trace therefore remains common to the adjacent domains, including domains with different interior orders.
- **Longitudinal faces:** adjacent finite elements use the same active catalogue and generalized coefficients at their shared global node. A mode terminates at the boundary of its support through the vanishing longitudinal shape-function trace.

The displacement field is consequently C0-continuous and belongs to the standard H1 displacement approximation space. Strains and stresses follow from analytical derivatives of the displacement field; at element interfaces they are evaluated as one-sided quantities, consistently with the first-gradient elasticity formulation.

The formulation was also checked in the earlier single-enriched-node N1 configuration: an independent polynomial-trace audit covered all 22 contacting faces of the enriched cells, with a maximum full-face displacement-jump bound of 5.537 × 10⁻¹⁸ m against a tolerance of 10⁻¹² m. This verification concerns the N1 configuration and illustrates the same conformity mechanism used by the named-expansion configuration below.

## 3. L150-L100 configuration

The selected case contains two independently defined enrichment bands centred at midspan.

| Sectional domains | Interior degree | Active global nodes | Support in x | Length |
|---|---:|---|---|---:|
| `top_flange_4_0`, `top_flange_5_0` | 6 | 27-39 | 0.425-0.575 m | 150 mm |
| `web_0_1`, `top_web_corner_0_0` | 4 | 30-36 | 0.450-0.550 m | 100 mm |
| All other domains | 2 | 0-66 | Ordinary L9 throughout | |

The support lengths include the neighbouring elements on which the enriched nodal shape functions are active. They are distinct from the distances between the first and last enriched nodes. The lower flange and lower web retain ordinary L9 kinematics.

### YAML configuration

The complete input is [the L150-L100 case YAML](cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml). The following block defines its transverse approximation and longitudinal nodal assignments:

```yaml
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
```

- `family: LE` explicitly selects Lagrange-based kinematics. E0, E1 and E2 are arbitrary expansion identifiers.
- `default_order: 2` retains ordinary L9 in every domain not listed in `polygon_orders`.
- `polygon_orders` assigns the interior degree to named polygons of the initial CSF section S0. Matching sectional topology identifies the corresponding domains along the beam.
- `node_groups` uses inclusive, zero-based global longitudinal node indices. Every node has one expansion.
- E2 declares its complete configuration and includes the two P6 flange domains; it does not inherit E1.
- The effective LE interior degrees are defined by these mappings, not by the top-level `cuf.order` value. No Taylor expansion is active.

Both cases retain the same 22 longitudinal elements, cubic Lagrange interpolation, nine sectional Gauss points per natural direction, five longitudinal Gauss points, and three equilibration iterations. MITC correction is disabled in both cases.

There are 13 active nodes for the two P6 domains and seven for the two P4 domains. The additional displacement unknowns are

$$
\Delta N=3(13\times2\times24+7\times2\times8)=2,208,
$$

giving 17,283 assembled displacement DOFs, exactly matching the solver output.

[Local Volumetric Enrichment - Step-by-Step Guide](https://github.com/giovanniboscu/csf-cuf-benchmarks/blob/main/C-Shape_local_volumetric_enrichment/docs/local_enrichment.md)

## 4. Numerical results

**[Numerical comparisons and all figures](docs/FIG9_comparisons.md)** - complete FEM3D validation, convergence study, volumetric enrichment and direct CUF-to-FEM3D comparisons.

The direct CUF-to-FEM3D comparison uses the S50 solution as the denominator of the relative line norms. For a quantity $q$, the relative L2 error is

$$
e_q=100\sqrt{\frac{\int_0^1(q_{\mathrm{CUF}}-q_{\mathrm{FEM3D}})^2\,dx}
{\int_0^1q_{\mathrm{FEM3D}}^2\,dx}}.
$$

The integrals are evaluated exactly for the piecewise-linear reconstruction on the common profile grid (1,220 points), with the right stress limit at the start of each interval and the left limit at its end. These are full-length line metrics. Midspan quantities and maximum absolute profile errors are reported separately.

### Midspan comparison

| Quantity | CUF LE22 | CUF L150-L100 | FEM3D H20 S50 |
|---|---:|---:|---:|
| Vertical displacement [mm] | -3.325693 | -3.329687 | -3.430925 |
| Axial stress, left limit [MPa] | 218.018389 | 245.599583 | 248.012733 |
| Absolute axial stress error [MPa] | 29.994344 | 2.413150 | Reference |
| Relative axial stress error | 12.09% | 0.97% | Reference |

### Full-length profile comparison

| Error relative to FEM3D S50 | LE22 | L150-L100 |
|---|---:|---:|
| Displacement relative L2 [%] | 3.318871 | 3.229000 |
| Axial stress relative L2 [%] | 7.700348 | 7.702619 |
| Displacement RMS [mm] | 0.047563 | 0.046275 |
| Axial stress RMS [MPa] | 2.253253 | 2.253918 |
| Maximum absolute displacement error [mm] | 0.106998 | 0.103065 |
| Maximum absolute stress error [MPa] | 31.880941 | 24.284460 |

The enrichment reduces the midspan axial stress error by **91.95%**, the maximum absolute stress-profile error by **23.83%**, and the displacement L2 error by **2.71%**. The full-length axial stress L2 error remains approximately 7.70% for both configurations.

![Midspan profiles: uniform CUF, enriched CUF and FEM3D](output/fig9_final_comparison_fem3d/fig9_midspan.webp)

![Direct FEM3D error comparison](output/fig9_errors_vs_fem3d/fig9_fem3d_error_bars.webp)

[Full-length profiles](output/fig9_final_comparison_fem3d/fig9_profiles.webp) · [Full-length absolute errors](output/fig9_errors_vs_fem3d/errors_full_span.webp) · [Midspan absolute errors](output/fig9_errors_vs_fem3d/errors_midspan.webp) · [Direct comparison data (CSV)](output/fig9_errors_vs_fem3d/metrics_vs_fem3d.csv)

















## Axial stress near the clamped ends

A closer inspection of the axial stress distribution along the free edge
reveals a local irregularity near both clamped ends.

The following figure compares the uniform LE22 configuration, the
L150-L100 configuration with local volumetric enrichment around midspan,
the P4 h28 configuration with additional refinement near the clamps,
and the converged OpenSees H20 S50 reference solution.

![Axial stress distribution along the free edge near both clamped ends](img/fig9_clamp_profiles_h28.webp)

The dotted vertical lines identify the first and last internal element
boundaries of the original 22-element longitudinal discretization.

The LE22 and L150-L100 stress profiles are practically indistinguishable
in these regions. The maximum absolute difference between the two
configurations is approximately 0.0004 MPa at either end.

Both configurations exhibit a local irregularity within the first
and last longitudinal elements, particularly around 20-50 mm from
the clamped ends. This behaviour is consistent with the resolution
of the original longitudinal discretization in regions characterized
by steep stress gradients.

The P4 h28 configuration combines additional transverse enrichment
near the clamped ends with local longitudinal mesh refinement,
increasing the number of longitudinal elements from 22 to 28.

With this configuration, the irregularity disappears from the plotted
stress profiles at both ends, and the recovered axial stress follows
the OpenSees H20 reference much more closely. Some differences remain
in the immediate vicinity of the constrained boundaries.

The comparison illustrates the importance of spatially targeted
refinement. Enrichment around the concentrated load improves the
solution in the central region, while resolving the stress gradients
near the supports requires refinement in the corresponding end regions.

The complete investigation, including the three-dimensional distribution
of the enriched volumes, intermediate configurations, longitudinal mesh
refinement and volumetric RMS error comparisons, is available in the
companion benchmark.

**[C-section with local volumetric enrichment and clamp refinement](../C-Shape_local_volumetric_enrichment_clamps/README.md)**

### Reproducing the figure

From the current benchmark directory, run:

```bash
python tools/plot_clamp_profiles_h28.py
```

The script reads the LE22, L150-L100 and OpenSees H20 S50 profiles
from the current benchmark and retrieves the P4 h28 profile from
the companion benchmark through a relative path















### Computational cost

Measured on AMD Ryzen 7 8745HS, with 15 GiB of WSL2-visible RAM. The CUF counts are assembled displacement unknowns before the 450 KKT constraint multipliers. The FEM3D free displacement DOF count is obtained after imposing the clamps; the total count is also shown for clarity.

| Model | Total displacement DOFs | Algebraic system size / free DOFs | Solve workflow wall time |
|---|---:|---:|---:|
| CUF LE22 | 15,075 | 15,525 (KKT) | 19.41 s |
| CUF L150-L100 | 17,283 | 17,733 (KKT) | 27.32 s |
| FEM3D H20 S50 | 546,789 | 539,991 (free) | 16 min 46.69 s |

The two CUF wall times include model preparation, assembly, solution and checkpoint/output generation. The FEM3D time refers to the OpenSees solution and its checkpoint output; mesh generation and profile extraction are separate steps. The additional CUF displacement DOFs amount to **14.65%** relative to LE22.

## 5. Files and responsibilities

All benchmark paths in this README are relative to its directory. The installed CSF-CUF library provides the physical model query, basis, assembly and solution infrastructure. The benchmark supplies the declarative inputs and the output/recovery programs.

### CSF-CUF inputs and local programs

| File | Role |
|---|---|
| [models/C12_h1.yaml](models/C12_h1.yaml) | Physical CSF model: identical end sections, 12 named sectional polygons, geometry and material laws. Shared by both CUF cases. |
| [problem/C12_h1_edge.yaml](problem/C12_h1_edge.yaml) | Structural problem: model link and midspan point-load definition. |
| [cases/LE_h1.yaml](cases/LE_h1.yaml) | Uniform LE22 configuration; longitudinal mesh, integration, solver settings, load/constraint adapters and output adapter. |
| [cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml](cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml) | Enriched configuration; E0/E1/E2 catalogues, domain degrees and nodal groups; same physical problem and longitudinal mesh. |
| [tools/output_adapter.py](tools/output_adapter.py) | Solver output hook; samples the native displacement and stress field at longitudinal FE nodes and writes the case-local `profile.csv`. |
| [tools/generate_fig9_uniform_LE.py](tools/generate_fig9_uniform_LE.py) | Reloads compiled CUF fields, checks checkpoint/model SHA-256 digests, evaluates 401-point profiles with analytical stress recovery and longitudinal one-sided limits, exports CSV and a comparison image. |
| [tools/plot_expansion_volumes10.py](tools/plot_expansion_volumes10.py) | Reads the case and CSF geometry; plots each element-polygon volume with its active nodal expansion classes, including mixed transition elements. |
| [fem3d/compare_fig9.py](fem3d/compare_fig9.py) | Plots numerical profiles and optionally the digitized published curves; exports computed midspan values; published-reference metrics are generated only when the ABAQUS overlay is enabled. |
| [fem3d/compare_fem3d_errors.py](fem3d/compare_fem3d_errors.py) | Direct comparison of both CUF profiles with S50; common-grid relative L2, RMS and maximum absolute errors; full-length and midspan error plots. |
| [fem3d/plot_fem3d_error_bars.py](fem3d/plot_fem3d_error_bars.py) | Generates comparative bar charts from the saved error and midspan metric tables. |

### CSF-CUF library components

These components reside in the parent continuous-section-field repository and are supplied through the installed Python package.

| Library source or module | Role |
|---|---|
| `src/csf/cuf/__main__.py` | CLI entry point; loads the YAML, executes the configured solver and output adapter. |
| `src/csf/cuf/problem/problem_api.py` | Resolves the structural problem and its load and constraint configuration. |
| `src/csf/cuf/case.py` | Reads the case specification and resolves the approximation and solver configuration. |
| `src/csf/cuf/csf_bridge.py` | Connects the physical CSF model to CUF geometry, topology and constitutive queries. |
| `src/csf/cuf/expansions/lagrangeL9_v4.py` | Ordinary L9 sectional interpolation and shared interface connectivity. |
| `src/csf/cuf/expansions/lagrangeL9_hierarchical.py` | Hierarchical polygon-interior functions and their derivatives, preserving the original L9 space. |
| `src/csf/cuf/expansions/nodal_mixed.py` | Resolves the named expansions and nodal groups; builds the shared catalogue and selects active modes. |
| `src/csf/cuf/longitudinal_expansions/lagrange.py` | Longitudinal C0 Lagrange interpolation and derivatives. |
| `src/csf/cuf/core/basis.py`, `src/csf/cuf/core/basis_plugins.py`, `src/csf/cuf/core/longitudinal_basis_plugins.py` | Basis interfaces and transverse/longitudinal plugin registries. |
| `src/csf/cuf/core/sectional_geometry.py`, `src/csf/cuf/core/sectional.py`, `src/csf/cuf/core/nucleus.py` | Section geometry, sectional coefficients and CUF fundamental nuclei. |
| `src/csf/cuf/numerics/integration.py` | Numerical integration over physical sectional domains. |
| `src/csf/cuf/solver/longitudinal.py`, `src/csf/cuf/solver/element.py`, `src/csf/cuf/solver/assembly.py` | Longitudinal mesh, elemental matrices and global assembly. |
| `src/csf/cuf/solver/linear_constraint.py`, `src/csf/cuf/solver/augmented_solver.py` | Constraint augmentation, equilibration and numerical solution of the KKT system. |
| `src/csf/cuf/solver/recovery.py` | Reconstructs the displacement field from generalized coefficients. |
| `src/csf/cuf/solver/engine.py` | Node-dependent DOF layout, integration, global assembly, constraint handling and solution. |
| `src/csf/cuf/solver/compiled_field.py` | Persistent domain-wise displacement field and analytical derivative evaluation. |
| `csf.cuf.adapters.problem.loads.double_clamped_point_load` | Load adapter selected by both case YAML files. |
| `csf.cuf.adapters.problem.constraints.full_clamp_node_dependent` | End-clamp constraint adapter for the node-dependent approximation. |

### FEM3D reference and supporting data

| File | Role |
|---|---|
| [models/C_single_polygon.yaml](models/C_single_polygon.yaml) | Single-contour representation of the same homogeneous C-section for the independent H20 mesh. |
| [fem3d/fem_driver.py](fem3d/fem_driver.py) | Generates the graded H20 mesh and transfers physical CSF data, boundary conditions and load to the FEM3D model. |
| [fem3d/h20.py](fem3d/h20.py) | H20 interpolation and derivative functions. |
| [fem3d/test_contour_mesh.py](fem3d/test_contour_mesh.py) | Mesh, Jacobian, conformity, volume, material, load and clamp checks. |
| [fem3d/opensees_solver.py](fem3d/opensees_solver.py) | Builds and solves the OpenSees model and retrieves response quantities. |
| [fem3d/solve_opensees.py](fem3d/solve_opensees.py) | Solves the model checkpoint with MUMPS and writes a self-contained solution checkpoint. |
| [fem3d/h8_recovery.py](fem3d/h8_recovery.py) | Physical point location, H8/H20 interpolation and constitutive stress recovery from the displacement field. |
| [fem3d/extract_profile.py](fem3d/extract_profile.py) | Recovers FEM3D Figure 9 CSV profiles from solved checkpoints, including one-sided stress values. |
| [reference/abaqus/abaqus_w.csv](reference/abaqus/abaqus_w.csv), [reference/abaqus/abaqus_stress.csv](reference/abaqus/abaqus_stress.csv) | Digitized published displacement and stress curves for external validation. |
| [reference/sampling/fig9_extra_x_m.csv](reference/sampling/fig9_extra_x_m.csv) | Additional longitudinal sampling coordinates retained from the original validation grid; contains no displacement or stress values. |
| [reference/PROVENANCE.txt](reference/PROVENANCE.txt) | Provenance of published-reference data and historical CSF regression profiles in `reference/csf/`. |
| [docs/FEM3D_manual_reproducibility.md](docs/FEM3D_manual_reproducibility.md) | Detailed FEM3D manual reproduction and profile convergence procedure. |
| [fig9_manual_steps_verified.sh](fig9_manual_steps_verified.sh) | Explicit collection of the verified FEM3D calculation steps for manual execution. |
| [convergence.log](convergence.log) | Recorded mesh, solution and extraction output from the FEM3D reproducibility run. |

## 6. Reproduce the CSF-CUF comparison

Run the following commands individually from the directory containing this README, with the project's Python environment active. The saved CUF manifests record Python 3.13.12, NumPy 2.4.6 and SciPy 1.15.3, together with the CUF Python source-tree fingerprint. Post-processing uses Matplotlib and PyYAML in addition to the installed CSF-CUF package.

For regeneration from existing saved solutions, begin at Step 3.

### Step 1 - Solve the uniform case

```bash
/usr/bin/time -v csf-cuf cases/LE_h1.yaml
```

### Step 2 - Solve the enriched case

```bash
/usr/bin/time -v csf-cuf \
  cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml
```

Each solve creates a compiled displacement-field checkpoint (`.cuf.npz`), its integrity manifest (`.cuf.manifest.json`) and a native `profile.csv` in the corresponding output directory.

### Step 3 - Visualize the enriched volumes

```bash
python tools/plot_expansion_volumes10.py \
  cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml \
  --output output/fig9_expansion_volumes.webp
```

### Step 4 - Recover both CUF line profiles

```bash
python tools/generate_fig9_uniform_LE.py output \
  --model models/C12_h1.yaml \
  --case LE_h1 "LE22" \
  --case LE_h1_p66_local_web1_corner_p4_L150_L100 "L150-L100" \
  --no-abaqus \
  --y 0.1 --z 0.045 --samples 401 \
  --csv-dir output/fig9_cuf_profiles \
  --out output/Fig9_CUF.webp
```

The two recovered CSV files are used by the following comparisons. The CUF-only image is an intermediate output; the final comparison includes FEM3D S50.

### Step 5 - Prepare the FEM3D reference profile

Use the [FEM3D reproducibility procedure](docs/FEM3D_manual_reproducibility.md) to create the final S50 solution if starting from the physical inputs. If the solved S50 checkpoint is present, extract the profile directly:

```bash
python fem3d/extract_profile.py \
  output/C_contour_graded118_t5_s50_solution.npz \
  output/C_contour_graded118_t5_s50_profile.csv \
  --y-m 0.1 --z-m 0.045 \
  --samples 401 --stress-source field \
  --sample-coordinates reference/sampling/fig9_extra_x_m.csv
```

The coordinate-only CSV preserves the verified sampling grid independently of the digitized response files. All profile values come from the solved OpenSees checkpoint.

### Step 6 - Generate the final three-way profile comparison

```bash
python fem3d/compare_fig9.py \
  output/fig9_cuf_profiles/LE_h1.csv \
  output/fig9_cuf_profiles/LE_h1_p66_local_web1_corner_p4_L150_L100.csv \
  output/C_contour_graded118_t5_s50_profile.csv \
  --no-abaqus \
  --out output/fig9_final_comparison_fem3d
```

With `--no-abaqus`, the generated `metrics.csv` contains only the computed midspan values used by Step 8. The direct numerical error norms are generated separately in Step 7.

### Step 7 - Calculate direct errors relative to FEM3D

```bash
python fem3d/compare_fem3d_errors.py \
  output/fig9_cuf_profiles/LE_h1.csv \
  output/fig9_cuf_profiles/LE_h1_p66_local_web1_corner_p4_L150_L100.csv \
  output/C_contour_graded118_t5_s50_profile.csv \
  --out output/fig9_errors_vs_fem3d
```

### Step 8 - Generate the comparative bar chart

```bash
python fem3d/plot_fem3d_error_bars.py \
  --errors output/fig9_errors_vs_fem3d/metrics_vs_fem3d.csv \
  --midspan output/fig9_final_comparison_fem3d/metrics.csv \
  --out output/fig9_errors_vs_fem3d
```

The published ABAQUS curves remain in the standalone FEM3D reference validation. The two CUF models are compared directly against FEM3D in the final profiles and error figures.

### Regenerate the FEM3D reference and refinement figures

With the four FEM3D CSV profiles already recovered according to the linked manual procedure, use the following current plotting commands. The first retains the published ABAQUS comparison; the second displays the mesh-refinement study alone.

```bash
python fem3d/compare_fig9.py \
  output/C_contour_graded118_t5_s50_profile.csv \
  --out output/fig9_final_fem3d_comparison
```

```bash
python fem3d/compare_fig9.py \
  output/C_contour_graded108_t5_profile.csv \
  output/C_contour_graded118_t5_profile.csv \
  output/C_contour_graded118_t5_s60_profile.csv \
  output/C_contour_graded118_t5_s50_profile.csv \
  --no-abaqus \
  --out output/convergence_no_abaqus
```


## 7. Retained numerical results

The following six solution checkpoints allow profile recovery and graphical post-processing without repeating the global structural solutions. Retain the two CUF integrity manifests with their corresponding checkpoints.

| Solution checkpoint | Purpose |
|---|---|
| `output/LE_h1/LE_h1.cuf.npz` | Uniform CUF field |
| `output/LE_h1_p66_local_web1_corner_p4_L150_L100/LE_h1_p66_local_web1_corner_p4_L150_L100.cuf.npz` | Enriched CUF field |
| `output/C_contour_graded108_t5_solution.npz` | FEM3D longitudinal refinement comparison |
| `output/C_contour_graded118_t5_solution.npz` | FEM3D longitudinal refinement comparison |
| `output/C_contour_graded118_t5_s60_solution.npz` | FEM3D transverse refinement comparison |
| `output/C_contour_graded118_t5_s50_solution.npz` | Final FEM3D reference |

Each FEM3D solution includes the mesh, material data, loads, constraints and recovered solution. The separate mesh-only checkpoints are generated by the manual procedure when required. Recovery from the four saved FEM3D solutions reproduced the corresponding archived CSV profiles byte for byte.






## 8. Mechanical equilibrium and internal section actions

The effectiveness of localized volumetric enrichment is further investigated through three complementary mechanical assessments:

- Traction conditions on free external surfaces.
- Local equilibrium within individual volumes and traction equilibrium across internal interfaces.
- Internal section forces and moments compared with the FEM3D reference.

All quantities are recovered directly from the three-dimensional displacement and stress fields.

### 8.1 Free surface traction conditions

On a traction-free external surface, the exact elasticity solution satisfies

$$
\boldsymbol{\sigma}\mathbf{n}=\mathbf{0}.
$$

The eight lateral surfaces of the C-section are examined individually. The clamped end faces and a 20 mm longitudinal strip centred on the concentrated load are excluded.

The area-weighted traction residual is defined as

$$
R_{\Gamma}=
\sqrt{
\frac{1}{A_{\Gamma}}
\int_{\Gamma}
\left\|\boldsymbol{\sigma}\mathbf{n}\right\|^2\,dA
}.
$$

| Region | LE22 [MPa] | L150-L100 [MPa] | FEM3D [MPa] |
|---|---:|---:|---:|
| All free lateral surfaces | 1.8893 | 1.9082 | 1.5372 |
| Upper flange outer surface | 1.7372 | 1.7293 | 0.3300 |
| Upper flange inner surface | 2.6732 | 2.6477 | 2.6227 |
| Upper flange tip | 7.3770 | 7.5214 | 3.4202 |
| Inner web surface | 2.3857 | 2.4313 | 2.6863 |

The localized enrichment produces different responses across the individual surfaces. The aggregate free-surface traction RMS remains approximately unchanged.

The complete assessment includes normal and tangential traction components, regional RMS values and quadrature verification.

- [Free surface traction report](output/free_surface_traction/free_surface_traction.md)
- [Complete numerical results](output/free_surface_traction/free_surface_traction.csv)

### 8.2 Volumetric equilibrium residual

In the absence of body forces, the strong equilibrium equation is

$$
\nabla\cdot\boldsymbol{\sigma}=\mathbf{0}.
$$

For each physical subvolume, the residual is evaluated as

$$
R_V=
\sqrt{
\frac{1}{V}
\int_V
\left\|\nabla\cdot\boldsymbol{\sigma}\right\|^2\,dV
}.
$$

The 12 sectional domains combined with the 22 longitudinal finite elements define 264 physical subvolumes for each CSF-CUF configuration.

The residual is calculated using analytical second derivatives of the displacement expansion. The concentrated point force is not included in the bulk residual.

| Domain | LE22 [MPa/m] | L150-L100 [MPa/m] | Residual reduction |
|---|---:|---:|---:|
| `top_flange_4_0` | 409.804 | 259.894 | 36.58% |
| `top_flange_5_0` | 1506.272 | 1244.853 | 17.35% |
| `web_0_1` | 910.164 | 1008.684 | -10.82% |
| `top_web_corner_0_0` | 3940.953 | 3956.773 | -0.40% |
| `web_0_0` | 377.555 | 327.666 | 13.21% |
| Full physical volume | 840.382 | 835.761 | 0.55% |

The strongest improvement occurs within the locally enriched upper flange, with residual reductions reaching approximately 53% in individual subvolumes.

![Volume equilibrium residual by sectional domain](output/volume_residual/domain_residual_rms.webp)

![Spatial distribution of the volumetric residual variation](output/volume_residual/cell_residual_change.webp)

The spatial residual distribution provides a mechanical indicator for identifying regions where additional kinematic refinement may be effective.

### 8.3 Internal interface traction equilibrium

Traction equilibrium across an internal interface requires

$$
\boldsymbol{\sigma}^{-}\mathbf{n}^{-}
+
\boldsymbol{\sigma}^{+}\mathbf{n}^{+}
=\mathbf{0}.
$$

A total of 494 internal interfaces are examined for each CSF-CUF configuration.

| Interface normal | LE22 RMS [MPa] | L150-L100 RMS [MPa] |
|---|---:|---:|
| Longitudinal direction x | 2.1516 | 2.1794 |
| Transverse directions y and z | 9.3167 | 9.0111 |

The RMS traction jump across interfaces normal to the transverse directions decreases by 3.28%.

The interface assessment uses regular stress traces on both sides of each face. The distributional contribution of the concentrated point load is treated separately.

The analytical stress derivatives and volume integrations are verified through the isotropic Navier operator, the divergence theorem and independent Gaussian quadrature orders.

- [Volumetric equilibrium and interface report](output/volume_residual/volume_residual_report.md)
- [Individual volume residuals](output/volume_residual/cell_residuals.csv)
- [Sectional domain residuals](output/volume_residual/domain_residuals.csv)
- [Regional residuals](output/volume_residual/region_residuals.csv)
- [Internal interface traction jumps](output/volume_residual/interface_jumps.csv)

### 8.4 Internal section forces and moments

The six internal section resultants are obtained by integrating the three-dimensional stress field over the complete material cross-section.

Using the positive longitudinal normal and the geometric centroid as the common reference point,

$$
\mathbf{F}(x)=
\int_A\boldsymbol{\sigma}\mathbf{e}_x\,dA
$$

and

$$
\mathbf{M}(x)=
\int_A
\mathbf{r}\times
\left(\boldsymbol{\sigma}\mathbf{e}_x\right)\,dA.
$$

The resulting quantities are the axial force N, the two shear forces Vy and Vz, the torsional moment T and the two bending moments My and Mz.

#### Global RMS comparison against FEM3D

| Internal action | Unit | LE22 RMS | L150-L100 RMS | Error reduction |
|---|---|---:|---:|---:|
| Axial force N | N | 8.182 | 7.651 | 6.49% |
| Shear force Vy | N | 4.666 | 4.158 | 10.88% |
| Shear force Vz | N | 22.953 | 22.898 | 0.24% |
| Torsional moment T | N·m | 1.1674 | 1.1685 | -0.09% |
| Bending moment My | N·m | 1.1849 | 1.1762 | 0.73% |
| Bending moment Mz | N·m | 0.5282 | 0.4969 | 5.92% |

![Internal section actions over the full beam length](output/section_actions/section_actions_profiles.webp)

![Internal section actions within the enriched region](output/section_actions/section_actions_midspan.webp)

![Global RMS comparison of internal section actions](output/section_actions/section_actions_rms.webp)

#### Local assessment within the central enrichment region

Within the central 100 mm region, the following RMS error variations are obtained relative to FEM3D.

| Internal action | Error reduction |
|---|---:|
| Axial force N | 6.49% |
| Shear force Vy | 16.05% |
| Shear force Vz | 0.06% |
| Torsional moment T | -0.30% |
| Bending moment My | 6.54% |
| Bending moment Mz | 5.95% |

An additional static equilibrium reference is constructed from the FEM3D support reactions and applied concentrated load. This reference is independent of the stress-integration procedure and is included in the section-resultant diagrams.

- [Complete internal section actions report](output/section_actions/section_actions_report.md)
- [Section resultant profiles](output/section_actions/section_actions_profiles.csv)
- [Global and regional RMS metrics](output/section_actions/section_actions_metrics.csv)
- [Midspan resultant jumps](output/section_actions/section_actions_midspan_jump.csv)

### 8.5 Computational efficiency

| Parameter | LE22 | L150-L100 |
|---|---:|---:|
| Sectional domains | 12 | 12 |
| Longitudinal finite elements | 22 | 22 |
| Longitudinal nodes | 67 | 67 |
| Assembled displacement DOFs | 15,075 | 17,283 |
| Recorded execution time | 19.41 s | 27.32 s |

The localized configuration introduces 2,208 additional displacement DOFs, corresponding to an increase of 14.65%.

With this targeted increase in kinematic resolution, the enriched formulation improves five of the six internal section resultants, reduces the equilibrium residual in selected volumes and provides a substantially more accurate representation of the midspan axial stress.

### 8.6 Reproducibility

The complete mechanical assessment can be regenerated directly from the existing solution checkpoints. No additional structural solution is required.

The following files must be available in the `tools/` directory.

| Python file | Purpose |
|---|---|
| `check_free_surface_traction.py` | Evaluation of normal and tangential traction residuals on free surfaces. |
| `check_volume_residual.py` | Analytical stress derivatives, volumetric equilibrium residuals and internal interface traction jumps. |
| `plot_volume_residual.py` | Graphical representation of domain residuals and their spatial variation. |
| `compare_section_actions.py` | Integration of section resultants, equilibrium comparison, RMS metrics and graphical representation. |

Run the following commands individually from the benchmark root.

#### Step 1 - Free surface traction assessment

```bash
python tools/check_free_surface_traction.py
```

Results are written to `output/free_surface_traction/`.

#### Step 2 - Volumetric equilibrium and internal interface assessment

```bash
python tools/check_volume_residual.py
```

#### Step 3 - Generate volumetric residual figures

```bash
python tools/plot_volume_residual.py
```

Results and figures are written to `output/volume_residual/`.

#### Step 4 - Internal section actions and RMS comparison

```bash
python tools/compare_section_actions.py
```

Results, figures and the Markdown report are written to `output/section_actions/`.

All generated figures are stored in WebP format.

### 8.7 Summary

The mechanical assessment complements the original displacement and stress comparisons with independent equilibrium criteria.

The L150-L100 configuration demonstrates how different volumetric enrichment supports can improve local stress resolution and integrated structural quantities within a single continuous physical model.

The physical geometry and the longitudinal discretization remain unchanged. The additional resolution is introduced exclusively through the localized mathematical approximation space.






## 9. Main result

L150-L100 demonstrates the use of distinct volumetric enrichment regions within one continuous physical model. The same uniform L9 representation and longitudinal finite-element mesh are preserved, while additional interior modes are assigned independently to different sectional polygons and longitudinal supports through a declarative YAML configuration.

With 2,208 additional displacement DOFs, the configuration brings the midspan axial stress from 218.018 MPa to 245.600 MPa, against the independently calculated H20 reference of 248.013 MPa. The result illustrates the effectiveness of targeted kinematic enrichment in the region of the applied load and the separation between physical description and mathematical approximation in CSF-CUF.
