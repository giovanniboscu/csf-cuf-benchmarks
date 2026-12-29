# C-section beam: local volumetric enrichment at midspan and clamped ends

![Combined transverse and longitudinal refinement of the C-section beam, P4 h28](img/expansion_volumes_clamps_p4_h28.webp)

## 1. Benchmark objectives

This benchmark extends the [C-section local volumetric enrichment study](https://github.com/giovanniboscu/csf-cuf-benchmarks/tree/main/C-Shape_local_volumetric_enrichment) by introducing additional, symmetric kinematic enrichment close to both clamped ends. It investigates the combined effect of local transverse enrichment and local longitudinal mesh refinement on the displacement and stress fields of a thin-walled beam.

The physical model is shared by every CSF-CUF calculation and by the OpenSees three-dimensional finite element reference. Geometry, material, loading, boundary conditions and observation coordinates remain unchanged. Only the numerical approximation changes.

The study starts from a uniform LE9 approximation with 22 cubic longitudinal elements (LE22), retains the previously developed L150-L100 midspan enrichment, introduces two different transverse orders near the clamps, and finally refines the longitudinal mesh in the end regions.

The comparison uses three complementary levels:

- Longitudinal displacement and axial stress profiles along the observation line of Figure 9.
- Volume-weighted RMS errors and relative L2 errors for all three displacement components and all six stress components, as well as their combined vector and tensor norms.
- Computational effort, expressed through displacement degrees of freedom and measured wall-clock execution times.

The OpenSees H20 S50 solution is the sole numerical reference for the new comparisons. Its selection was established in the original benchmark by applying successive-mesh profile tolerances of 0.1% for displacement and 1.0% for axial stress. These tolerances refer specifically to the observation-line refinement comparisons, not to the subsequent whole-volume stress tensor error metric.

The principal outcome is a reduction of **43.41% in the regional displacement error and 59.20% in the regional stress tensor error near the clamps**, relative to the uniform LE22 model.

## 2. Physical model

The starting point is the C-section example considered by E. Carrera, E. Zappino and G. Li (2018), *Finite element models with node-dependent kinematics for the analysis of composite beam structures*, Composites Part B: Engineering, 132, 35-48 ([DOI: 10.1016/j.compositesb.2017.08.008](https://doi.org/10.1016/j.compositesb.2017.08.008)). The present investigation extends the original node-dependent kinematics example through local volumetric enrichment and a reproducible OpenSees FEM3D reference.

| Physical quantity | Value |
|---|---:|
| Beam length | 1.0 m |
| Section width | 0.100 m |
| Section height | 0.100 m |
| Wall thickness | 0.005 m |
| Cross-sectional area | 0.00145 m² |
| Solid volume | 0.00145 m³ |
| Young's modulus | 71.7 GPa |
| Poisson's ratio | 0.30 |
| Boundary conditions | Fully clamped at both ends |
| Applied vertical force | -1,000 N |
| Force coordinates (CSF x, y, z) | (0.500, 0.100, 0.050) m |
| Observation line | (x, 0.100, 0.045) m |

The paper uses the longitudinal coordinate y; CSF-CUF uses x. Therefore, the paper's w and axial stress sigma_yy correspond to CSF displacement u_z and stress sigma_xx. Throughout the volume comparison all tensor components use the CSF coordinate system.

The CSF model [C12_h1.yaml](models/C12_h1.yaml) describes the same twelve physical quadrilateral domains throughout the beam. The [problem definition](problem/C12_h1_edge.yaml) specifies the point force and identifies the double-clamped problem. The original continuum is not subdivided into additional physical domains when enrichment is introduced.

Both solvers use the same physical section. For FEM3D, the equivalent [single-polygon description](models/C_single_polygon.yaml) removes internal sectional patch boundaries from the mesh generation geometry without changing the solid, material or loads.

## 3. OpenSees FEM3D reference

The reference is the NX118 T5 S50 configuration, solved using OpenSees H20 quadratic hexahedral elements and the MUMPS linear system.

![Complete three-dimensional OpenSees H20 reference mesh](img/opensees3dmodel.webp)

![Detail of the graded three-dimensional reference mesh](img/opensees3dmodeldetails.webp)

| Reference characteristic | Value |
|---|---:|
| Longitudinal intervals | 118 |
| Minimum contour interval divisions | 5 |
| Maximum specified contour size | 5 mm |
| Sectional quadrilaterals | 330 |
| H20 elements | 38,940 |
| Nodes | 182,263 |
| Total nodal displacement DOFs | 546,789 |
| Measured wall-clock solver time | 1,006.69 s (16 min 46.69 s) |
| Measured peak resident memory | 12.68 GiB |
| S50 solution checkpoint | 54,419,176 bytes |

The axial and transverse refinement checks were independently reproduced in the original FEM3D study:

| Refinement pair | Displacement L2 | Axial stress L2 | Result |
|---|---:|---:|---|
| NX108 T5 S100 to NX118 T5 S100 | 0.000095% | 0.804043% | PASS |
| NX118 T5 S60 to NX118 T5 S50 | 0.088395% | 0.485764% | PASS |

See the complete [FEM3D manual reproducibility guide](https://github.com/giovanniboscu/csf-cuf-benchmarks/blob/main/C-Shape_local_volumetric_enrichment/docs/FEM3D_manual_reproducibility.md) for all mesh generation commands, geometry checks, equilibrium verification and convergence results.

The benchmark includes the original [S50 solution checkpoint](output/C_contour_graded118_t5_s50_solution.npz) and its [observation-line profile](output/C_contour_graded118_t5_s50_profile.csv). Both are reusable without another FEM3D solve.

## 4. Numerical approximation and local enrichment

### 4.1 Independent longitudinal and transverse approximations

The displacement field is assembled from a longitudinal interpolation and a node-dependent transverse expansion. In an element e, schematically,

$$
\mathbf u^e(x,y,z)=\sum_{i=1}^{4}N_i^e(x)
\sum_{\tau=1}^{M_i}F_{i\tau}(y,z)\,\mathbf q_{i\tau}.
$$

Here:

- The four cubic Lagrange shape functions N describe the longitudinal interpolation.
- F denotes the sectional expansion assigned to a particular longitudinal node.
- M_i is the number of scalar sectional basis functions at that node.
- Each scalar function has three displacement coefficients.
- Adjacent elements share longitudinal endpoint nodes. Mixed elements interpolate the contributions of different sectional expansions in the same displacement field.

The baseline LE9 approximation uses quadratic Lagrange interpolation on each physical quadrilateral. Shared sectional boundary interpolation points give 75 distinct scalar basis functions for the twelve-polygon section.

Higher transverse orders are introduced through interior polynomial enrichment of selected domains. They retain the LE9 boundary trace and add functions vanishing on the polygon boundary. Thus, the extra functions increase the local approximation space without changing the shared transverse boundary interpolation or the physical topology. For these cases, interior order 4 adds eight scalar functions per selected polygon, and order 6 adds 24. The labels P4 and P6 refer to the interior polynomial order, not a fully higher-order interface discretization or to the longitudinal polynomial degree.

### 4.2 Sectional expansion catalogue

| Expansion | Sectional approximation | Scalar functions per node |
|---|---|---:|
| E0 | Uniform LE9 | 75 |
| E1 | E0 + order 6 on two upper-flange polygons | 123 |
| E2 | E1 + order 4 on one web polygon and the upper web corner | 139 |
| E3 (P4) | E0 + order 4 on all twelve polygons | 171 |
| E3 (P6) | E0 + order 6 on all twelve polygons | 363 |

The assembly log's M is the size of the combined sectional catalogue used by the nodal-mixed basis, not the number of functions active at every node. In particular, M = 203 for P4 and P4 h28, while individual E3 P4 nodes have 171 scalar functions. Displacement DOFs are calculated as three times the sum of the active scalar functions over the longitudinal nodes.

The E1 and E2 entries retain the original selective enrichment:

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
```

For the end enrichment, E3 assigns the same selected order to each of the twelve domains. This is the P4 definition:

```yaml
E3:
  family: LE
  default_order: 2
  polygon_orders:
    bottom_web_corner_0_0: 4
    web_0_0: 4
    web_0_1: 4
    top_web_corner_0_0: 4
    top_flange_0_0: 4
    top_flange_1_0: 4
    top_flange_2_0: 4
    top_flange_3_0: 4
    top_flange_4_0: 4
    top_flange_5_0: 4
    bottom_flange_0_0: 4
    bottom_flange_1_0: 4
```

P6 changes the twelve polygon orders from 4 to 6, leaving E0, E1, E2 and the longitudinal interpolation unchanged. The complete executable inputs are linked in the following sections.

### 4.3 Shared numerical settings

| Setting | Value |
|---|---|
| Longitudinal method | Finite element |
| Longitudinal basis | Lagrange |
| Longitudinal polynomial degree | 3 |
| Longitudinal Gauss order | 5 |
| Section integration | fixed_gauss_polygon |
| Section Gauss order | 9 |
| Longitudinal material polynomial degree | 0 |
| MITC correction and MITC assembly verification | false |
| KKT equilibration iterations | 3 |

The solver assembles the node-dependent stiffness blocks from the common CSF geometry and material, imposes the full end constraints, and solves for the displacement coefficients. Field recovery then uses the stored approximation. The assembly and solution diagnostics for P4 h28 report a relative stiffness-symmetry measure of 6.994764e-17, an absolute equilibrium residual infinity norm of 2.975873e-08, and an absolute constraint residual infinity norm of 3.752743e-19 (solver diagnostic values).

## 5. Progressive configuration study

The three-dimensional illustrations identify approximation volumes, not new physical material domains. Each longitudinal element and transverse polygon defines one displayed cell. Mixed colours or legend entries identify cells influenced by different sectional expansions at the element's longitudinal nodes.

### 5.1 Uniform LE22

[Case YAML](cases/LE_h1.yaml)

![Uniform LE9 approximation with 22 cubic longitudinal elements](img/expansion_volumes_LE22.webp)

All 67 longitudinal nodes use the same LE9 basis. The longitudinal mesh already has smaller elements near midspan, but the transverse expansion is uniform over the full length. The 12 physical polygons and 22 longitudinal elements form 264 approximation cells.

Displacement DOFs: 67 × 75 × 3 = **15,075**.

### 5.2 Local volumetric enrichment at midspan: L150-L100

[Case YAML](cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml)

![Midspan volumetric enrichment with two longitudinal support lengths](img/expansion_volumes_L150_L100.webp)

The two upper-flange polygons use order-6 interior enrichment over a nominal support length of 150 mm (x = 0.425-0.575 m). The web and upper web-corner enrichment at order 4 has a shorter support length of 100 mm (x = 0.450-0.550 m).

The names L150 and L100 describe the support of the interpolated enrichment, including the transition elements, rather than a constant approximation assigned throughout an independently meshed band. The actual assignments are defined by the inclusive, zero-based longitudinal node groups.

| Nodes | Expansion |
|---|---|
| 0-26 | E0 |
| 27-29 | E1 |
| 30-36 | E2 |
| 37-39 | E1 |
| 40-66 | E0 |

The model retains 22 longitudinal elements and 67 nodes. The six E1 nodes add 48 scalar functions each; the seven E2 nodes add 64 each. This gives **17,283 displacement DOFs**.

### 5.3 Midspan and clamp enrichment: Clamps P4

[Case YAML](cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4.yaml)

![Midspan refinement combined with full-section P4 enrichment near both clamps](img/expansion_volumes_clamps.webp)

The existing E1 and E2 assignments are preserved. E3 adds interior P4 enrichment on all twelve polygons near the clamped ends. Ten longitudinal nodes use E3, five at each end. The exact support of the end enrichment extends over the first and last 100 mm of the beam, including its transition elements. The endpoint nodes themselves retain E0 and are clamped.

| Nodes | Expansion |
|---|---|
| 0 | E0 |
| 1-5 | E3 |
| 6-26 | E0 |
| 27-29 | E1 |
| 30-36 | E2 |
| 37-39 | E1 |
| 40-60 | E0 |
| 61-65 | E3 |
| 66 | E0 |

Ten E3 nodes add 96 scalar functions per node, equivalent to 2,880 displacement DOFs beyond L150-L100. Total: **20,163 DOFs**.

### 5.4 Higher transverse order at the clamps: Clamps P6

[Case YAML](cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p6.yaml)

![Midspan enrichment with order-6 interior functions near the clamps](img/expansion_volumes_clamps_p6.webp)

The same longitudinal elements, nodal assignments and support regions as Clamps P4 are used. Only the twelve E3 polygon orders increase from 4 to 6. This is the direct comparison of transverse enrichment order at fixed longitudinal discretization.

Ten E3 nodes now carry 288 additional scalar functions each. Total: **25,923 displacement DOFs**.

### 5.5 Combined end refinement: Clamps P4 h28

[Case YAML](cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.yaml)

![P4 enrichment with graded longitudinal elements near both clamps](img/expansion_volumes_clamps_p4_h28.webp)

The E3 transverse order returns to 4, while six longitudinal elements are added: three at each end. The original first 50 mm interval is replaced by intervals of 5, 10, 15 and 20 mm. The same refinement is mirrored at the other end.

The longitudinal elements within the first 100 mm now have lengths 5, 10, 15, 20 and 50 mm. The midspan and intermediate longitudinal boundaries are unchanged.

The change from 22 to 28 cubic elements increases the number of longitudinal nodes from 67 to 85. Fourteen internal nodes at each end now use E3, compared with five in Clamps P4. Therefore this configuration combines local longitudinal h-refinement with a denser distribution of the same P4 transverse enrichment over the same physical support regions.

| Nodes | Expansion |
|---|---|
| 0 | E0 |
| 1-14 | E3 |
| 15-35 | E0 |
| 36-38 | E1 |
| 39-45 | E2 |
| 46-48 | E1 |
| 49-69 | E0 |
| 70-83 | E3 |
| 84 | E0 |

The complete longitudinal block is:

```yaml
longitudinal:
  method: finite_element
  basis: lagrange
  order: 3
  element_boundaries:
  - 0.0
  - 0.005
  - 0.015
  - 0.03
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
  - 0.97
  - 0.985
  - 0.995
  - 1.0
  gauss_order: 5
  material_polynomial_degree: 0
```

The 85 nodes comprise 44 E0, six E1, seven E2 and 28 E3 nodes. This gives 336 longitudinal-element/sectional-polygon cells and **29,397 displacement DOFs**.

The minimum longitudinal element length decreases from 25 mm in the complete original mesh (50 mm at the clamps) to 5 mm at the clamps. The longitudinal polynomial degree remains three.

## 6. Longitudinal displacement and axial stress

The standard observation line is the lower surface of the upper flange along its free edge, at CSF y = 0.100 m and z = 0.045 m. The longitudinal coordinate x varies from 0 to 1 m.

At the shared longitudinal nodes the left-hand stress limit is used for the curves; both one-sided values are retained in the exported CSF-CUF CSV files. The final profiles are recovered directly from the solution checkpoints at 1,001 equally spaced stations.

### 6.1 Full beam

![LE22 and P4 h28 against OpenSees H20 S50 along the full observation line](output/fig9_LE22_vs_h28/fig9_profiles.webp)

### 6.2 Midspan region

![Displacement and axial stress in the interval 0.4-0.6 m](output/fig9_LE22_vs_h28/fig9_midspan.webp)

### 6.3 Left clamped end

![Displacement and axial stress in the interval 0-0.1 m](output/fig9_LE22_vs_h28/fig9_left_clamp.webp)

### 6.4 Right clamped end

![Displacement and axial stress in the interval 0.9-1.0 m](output/fig9_LE22_vs_h28/fig9_right_clamp.webp)

The end-region plots use locally adjusted vertical scales to display the effects of the enrichment and mesh refinement at the supports. These profiles show one displacement component and one stress component on the selected material line. The regional volume metrics below quantify the complete three-dimensional response throughout each end region.

**Resolution of the axial stress gradient near the clamps.** The enlarged profiles reveal numerical undulations in the uniform LE22 axial stress curve, particularly over x = 0.020-0.050 m and the mirrored interval x = 0.950-0.980 m. The departures from the OpenSees curve include a nearly flat portion and a change of slope near the original longitudinal element boundaries at x = 0.05 and 0.95 m. These features are much less evident in the full-span plot.

The P4 h28 configuration follows the OpenSees H20 S50 stress distribution more closely over both end regions and better resolves the steep gradient immediately adjacent to the clamps. Its vertical displacement profile also approaches the FEM3D result. At the clamp itself, the plotted axial stresses are approximately -28 MPa for LE22, -36 MPa for P4 h28 and -33 MPa for FEM3D.

The visual improvement over the end regions is consistent with the independent volume integration: the displacement vector error decreases from 2.626933% to 1.486676%, and the stress tensor error decreases from 11.314381% to 4.616182% in region A, with essentially identical results in the mirrored region E. These correspond to relative reductions of **43.41% and 59.20%**, respectively. The two enlarged plots therefore provide a direct graphical illustration of the effect of combining localized transverse enrichment with longitudinal mesh refinement.

Additional profile results:

- [CSF-CUF LE22 and P4 h28 profiles](output/cuf_profiles_h28.webp)
- [LE22, L150-L100 and Clamps P4 versus FEM3D: full beam](output/fig9_comparison/fig9_profiles.webp)
- [Initial three-configuration comparison: midspan](output/fig9_comparison/fig9_midspan.webp)
- [Initial three-configuration line errors: full span](output/fig9_errors_vs_fem3d/errors_full_span.webp)
- [Initial three-configuration line errors: midspan](output/fig9_errors_vs_fem3d/errors_midspan.webp)

## 7. Volume-weighted error measures

### 7.1 Physical integration regions

A global integral may conceal the effect of localized enrichment. The solid is therefore also divided into five fixed physical regions. These regions are identical for every configuration and independent of its nodal approximation.

| Region | Longitudinal interval [m] | Length [m] | Volume [m³] |
|---|---|---:|---:|
| A - left clamp | 0.0-0.1 | 0.10 | 0.000145 |
| B - left intermediate | 0.1-0.4 | 0.30 | 0.000435 |
| C - midspan | 0.4-0.6 | 0.20 | 0.000290 |
| D - right intermediate | 0.6-0.9 | 0.30 | 0.000435 |
| E - right clamp | 0.9-1.0 | 0.10 | 0.000145 |
| Global | 0.0-1.0 | 1.00 | 0.001450 |

### 7.2 Definition of RMS and relative L2

Let q denote a physical field, q_ref its FEM3D counterpart, and V_R the volume of region R. For a scalar, vector or tensor quantity:

$$
\mathrm{RMS}_R(q)=
\sqrt{\frac{1}{V_R}\int_R\lVert q-q_{\mathrm{ref}}\rVert^2\,\mathrm dV}.
$$

$$
e_{L^2,R}(q)=100\sqrt{
\frac{\int_R\lVert q-q_{\mathrm{ref}}\rVert^2\,\mathrm dV}
{\int_R\lVert q_{\mathrm{ref}}\rVert^2\,\mathrm dV}
}.
$$

RMS is an absolute error in the field's physical units, while L2 is expressed as a percentage of the reference field norm in the same region.

For displacement, the vector norm is Euclidean:

$$
\lVert\Delta\mathbf u\rVert^2=
(\Delta u_x)^2+(\Delta u_y)^2+(\Delta u_z)^2.
$$

For the symmetric Cauchy stress tensor, the Frobenius norm is:

$$
\lVert\Delta\boldsymbol\sigma\rVert_F^2=
(\Delta\sigma_{xx})^2+(\Delta\sigma_{yy})^2+(\Delta\sigma_{zz})^2+
2\left[(\Delta\tau_{xy})^2+(\Delta\tau_{xz})^2+(\Delta\tau_{yz})^2\right].
$$

The shear terms appear twice because each off-diagonal tensor component occupies two symmetric positions. The three displacement components and six independent stress components also have separate RMS and L2 metrics. Displacements are expressed in mm and stresses in MPa. The global RMS is obtained by integrating the squared error over the whole solid, not by averaging the five regional RMS values.

### 7.3 Common physical integration partition

The post-processor [compare_volume_rms_refined.py](tools/compare_volume_rms_refined.py) reads the saved CSF-CUF coefficients and the OpenSees nodal displacement field. Both displacement fields are evaluated at identical physical quadrature points. Stresses are reconstructed by analytic differentiation and the corresponding constitutive matrix.

The algorithm uses the finest nested CUF partition, intersects its rectangular prismatic cells with the affine H20 bricks, and evaluates each original parent polynomial in its own coordinates. It checks geometric coverage in both directions, common material properties, and the total volume of each region.

The reported five-case calculation verified **43,920 nonoverlapping physical intersections**. It integrates with seven Gauss points along each coordinate of every intersection. For the polynomial fields and affine cells in this benchmark, this is sufficient for the squared-error polynomial integration. The comparison does not project the solutions onto another approximation space, extrapolate Gauss stresses to nodes, or average stresses across element interfaces.

## 8. Global and regional comparison of all five configurations

### 8.1 Global indicators

| Configuration | Displacement RMS [mm] | Displacement L2 [%] | Stress tensor RMS [MPa] | Stress tensor L2 [%] |
|---|---:|---:|---:|---:|
| LE22 | 0.0180062 | 3.697541 | 2.83332 | 21.521018 |
| L150-L100 | 0.0176044 | 3.615024 | 2.79065 | 21.196885 |
| Clamps P4 | 0.0175816 | 3.610354 | 2.78993 | 21.191458 |
| Clamps P6 | 0.0175739 | 3.608772 | 2.78978 | 21.190268 |
| P4 h28 | 0.0169857 | 3.487974 | 2.77014 | 21.041096 |

### 8.2 Displacement RMS and relative L2 errors

![Volume displacement RMS for all five configurations, including the individual components](output/volume_rms_h28/displacement_rms.webp)

![Relative displacement L2 for all five configurations](output/volume_rms_h28/displacement_l2.webp)

| Region | LE22 L2 [%] | L150-L100 [%] | Clamps P4 [%] | Clamps P6 [%] | P4 h28 [%] |
|---|---:|---:|---:|---:|---:|
| A | 2.626933 | 2.618770 | 2.535429 | 2.511943 | 1.486676 |
| B | 3.540632 | 3.492227 | 3.484710 | 3.482174 | 3.302432 |
| C | 3.757920 | 3.662662 | 3.659096 | 3.657880 | 3.559103 |
| D | 3.540632 | 3.492227 | 3.484710 | 3.482174 | 3.302432 |
| E | 2.626934 | 2.618770 | 2.535430 | 2.511944 | 1.486676 |

### 8.3 Stress RMS and relative L2 errors

![Volume RMS of all six stress components and the stress tensor for all five cases](output/volume_rms_h28/stress_rms.webp)

![Relative L2 of all six stress components and the stress tensor](output/volume_rms_h28/stress_l2.webp)

| Region | LE22 L2 [%] | L150-L100 [%] | Clamps P4 [%] | Clamps P6 [%] | P4 h28 [%] |
|---|---:|---:|---:|---:|---:|
| A | 11.314381 | 11.313436 | 11.147452 | 11.110804 | 4.616182 |
| B | 15.328019 | 15.317531 | 15.317421 | 15.317385 | 15.315257 |
| C | 23.798895 | 23.386905 | 23.386907 | 23.386907 | 23.386886 |
| D | 15.328019 | 15.317531 | 15.317421 | 15.317385 | 15.315257 |
| E | 11.314381 | 11.313436 | 11.147452 | 11.110804 | 4.616182 |

### 8.4 Interpretation of the progressive study

At fixed longitudinal mesh, increasing the clamp enrichment from P4 to P6 produces a modest additional decrease in regional errors. The combined P4 h28 configuration produces a much greater decrease at both clamps, while preserving the original central enrichment.

In region A, P4 h28 reduces the displacement L2 error from 2.535429% to 1.486676% relative to Clamps P4, a reduction of 41.36%. The stress tensor L2 falls from 11.147452% to 4.616182%, a reduction of 58.59%. The corresponding trend is mirrored in region E.

This comparison describes the combined modification, which both refines the axial element lengths and increases the number of E3 nodes. The P4 versus P6 comparison isolates transverse order at fixed longitudinal discretization; P4 versus P4 h28 measures the combined longitudinal refinement and redistribution of the P4 enrichment.

All five models use the same midspan E1/E2 enrichment after the initial LE22 configuration. Consequently, the midspan stress tensor error remains close to 23.387% for the four enriched variants. The regional changes demonstrate how the placement and extent of additional approximation functions influence the local response.

Complete component-level data: [CSV](output/volume_rms_h28/volume_metrics.csv) | [generated Markdown report](output/volume_rms_h28/volume_rms_report.md).

## 9. Direct comparison: uniform LE22 versus P4 h28

### 9.1 Absolute volume RMS errors

![Direct displacement RMS comparison, LE22 versus P4 h28](output/volume_rms_LE22_vs_h28/displacement_rms.webp)

![Direct stress RMS comparison, LE22 versus P4 h28](output/volume_rms_LE22_vs_h28/stress_rms.webp)

| Region | LE22 displacement RMS [mm] | P4 h28 displacement RMS [mm] | LE22 stress RMS [MPa] | P4 h28 stress RMS [MPa] |
|---|---:|---:|---:|---:|
| Global | 0.0180062 | 0.0169857 | 2.83332 | 2.77014 |
| A | 0.000673645 | 0.000381240 | 0.826165 | 0.337069 |
| B | 0.0118064 | 0.0110121 | 1.24968 | 1.24864 |
| C | 0.0346770 | 0.0328423 | 5.89668 | 5.79460 |
| D | 0.0118064 | 0.0110121 | 1.24968 | 1.24864 |
| E | 0.000673646 | 0.000381240 | 0.826165 | 0.337069 |

### 9.2 Relative L2 errors and reductions

![Direct relative L2 comparison of the displacement vector and components](output/volume_rms_LE22_vs_h28/displacement_l2.webp)

![Direct relative L2 comparison of the stress tensor and components](output/volume_rms_LE22_vs_h28/stress_l2.webp)

| Quantity | LE22 L2 [%] | P4 h28 L2 [%] | Relative reduction of error |
|---|---:|---:|---:|
| Global displacement vector | 3.697541 | 3.487974 | 5.67% |
| Global stress tensor | 21.521018 | 21.041096 | 2.23% |
| Left clamp displacement vector | 2.626933 | 1.486676 | 43.41% |
| Left clamp stress tensor | 11.314381 | 4.616182 | 59.20% |
| Right clamp displacement vector | 2.626934 | 1.486676 | 43.41% |
| Right clamp stress tensor | 11.314381 | 4.616182 | 59.20% |

The error reduction is the difference of the two L2 errors divided by the LE22 error, multiplied by 100. The percentages in the final column are relative reductions, not percentage-point differences.

The localized end regions each account for 10% of the physical solid volume. Their stress and displacement contributions are integrated together with the intermediate and midspan regions when computing the global metric. The regional comparison therefore exposes the improvement near the supports more directly than the whole-volume result.

Complete numerical data: [direct comparison CSV](output/volume_rms_LE22_vs_h28/volume_metrics.csv) | [generated Markdown report](output/volume_rms_LE22_vs_h28/volume_rms_report.md).

## 10. Degrees of freedom and computational performance

The reported wall-clock times are from the Linux/WSL execution records. The platform used for the FEM3D reproducibility study was an AMD Ryzen 7 8745HS (8 physical cores, 16 logical CPUs), with approximately 15 GiB of RAM available to WSL2. CSF-CUF timings include the command's assembly, solve and output operations; the FEM3D time refers to the OpenSees solution command with the mesh already generated.

| Configuration | Longitudinal elements | Nodal displacement DOFs | KKT dimension | Wall time [s] |
|---|---:|---:|---:|---:|
| LE22 | 22 | 15,075 | 15,525 | 20.693 |
| L150-L100 | 22 | 17,283 | 17,733 | 25.303 |
| Clamps P4 | 22 | 20,163 | 20,613 | 53.808 |
| Clamps P6 | 22 | 25,923 | 26,373 | 88.438 |
| P4 h28 | 28 | 29,397 | 29,847 | 79.285 |
| OpenSees H20 S50 | 118 axial intervals | 546,789 | - | 1,006.690 |

The CSF-CUF KKT systems include 450 additional constraint multipliers. FEM3D DOFs refer to the total nodal displacement unknowns before clamping. The ratio between the two reported displacement DOF counts is 18.60 for S50 versus P4 h28.

The measured OpenSees-to-CSF-CUF wall-time ratio is approximately 12.70 for this pair of runs. P4 h28 has more displacement DOFs than Clamps P6, but its recorded wall time is lower. The different distribution of active transverse functions influences the assembled matrix and computational cost; a DOF count alone is not a wall-time model.

The five CSF-CUF commands take a combined 267.527 s (4 min 27.5 s) in these measurements. The complete volume comparison takes 22.823 s for all five models, or 10.420 s for the two-model direct comparison. The following reproducibility sequence reuses the saved FEM3D checkpoint, so a new OpenSees solution is optional.

## 11. Inputs, source files and numerical outputs

| File or directory | Role |
|---|---|
| [models/C12_h1.yaml](models/C12_h1.yaml) | Common continuous section geometry, physical polygon labels and material definitions for CSF-CUF |
| [models/C_single_polygon.yaml](models/C_single_polygon.yaml) | Equivalent contour geometry for the FEM3D mesh |
| [problem/C12_h1_edge.yaml](problem/C12_h1_edge.yaml) | Shared point force and physical problem definition |
| [cases/LE_h1.yaml](cases/LE_h1.yaml) | Uniform LE22 baseline |
| [cases/local_enrichment/](cases/local_enrichment/) | Four additional numerical configurations |
| [tools/output_adapter.py](tools/output_adapter.py) | Standard recovered profile at the observation line |
| [tools/plot_expansion_volumes10.py](tools/plot_expansion_volumes10.py) | Three-dimensional illustration of the transverse and longitudinal expansion assignments |
| [tools/generate_fig9_uniform_LE.py](tools/generate_fig9_uniform_LE.py) | Recovery of physical observation-line profiles from CSF-CUF checkpoints |
| [tools/compare_volume_rms.py](tools/compare_volume_rms.py) | Original volume comparison for identical longitudinal meshes |
| [tools/compare_volume_rms_refined.py](tools/compare_volume_rms_refined.py) | Volume integration on nested longitudinal meshes, component-level metrics, report and WebP bar charts |
| [fem3d/fem_driver.py](fem3d/fem_driver.py) | Generates the FEM3D mesh, materials, loads and boundary conditions |
| [fem3d/test_contour_mesh.py](fem3d/test_contour_mesh.py) | Mesh, geometry, material, load and clamp verification |
| [fem3d/solve_opensees.py](fem3d/solve_opensees.py) and [opensees_solver.py](fem3d/opensees_solver.py) | OpenSees FEM3D solution and stress recovery |
| [fem3d/h20.py](fem3d/h20.py) | H20 interpolation and differentiation |
| [fem3d/h8_recovery.py](fem3d/h8_recovery.py) | Supporting FEM3D field-recovery routines |
| [fem3d/extract_profile.py](fem3d/extract_profile.py) | Reference profile extraction |
| [fem3d/compare_fig9.py](fem3d/compare_fig9.py) | Full-span, central and end-region comparison plots |
| [fem3d/compare_fem3d_errors.py](fem3d/compare_fem3d_errors.py) | Observation-line RMS and L2 comparison for the initial cases |
| [reference/abaqus/](reference/abaqus/) | Historical sampling coordinates for optional reproduction of the original FEM3D profile; digitized field values are not used in the present comparisons |
| [output/](output/) | Solution checkpoints, CSV data, generated reports and figures |
| [img/](img/) | Three-dimensional expansion and FEM3D mesh images |

The CSF-CUF runtime is provided by the [continuous-section-field repository](https://github.com/giovanniboscu/continuous-section-field). The named-expansion implementation and physical problem descriptors were introduced in [commit 44975bd](https://github.com/giovanniboscu/continuous-section-field/commit/44975bd). The YAML files select the registered nodal_mixed basis and the load and constraint adapters, independently of the physical model.

## 12. Manual numerical reproducibility

Run the following commands individually from the root of this benchmark directory, with an active Python environment containing CSF-CUF and the required numerical and plotting packages. The shared [benchmark repository](https://github.com/giovanniboscu/csf-cuf-benchmarks) provides the installation context. For editable installation from a local checkout, run `python -m pip install -e /path/to/continuous-section-field`, replacing the path with the local source directory.

Verify the environment:

```bash
which python
which csf-cuf
python -m pip show csfpy
csf-cuf --help
```

The following commands require no hidden batch solver script. Keep the existing checkpoints if only regenerating figures.

### 12.1 Compute the five CSF-CUF solutions

```bash
time csf-cuf cases/LE_h1.yaml

time csf-cuf cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml

time csf-cuf cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4.yaml

time csf-cuf cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p6.yaml

time csf-cuf cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.yaml
```

Each case writes a distinct subdirectory of output containing its `.cuf.npz` solution, `.cuf.manifest.json` integrity metadata and `profile.csv`. The two files of each checkpoint/manifest pair must be retained for complete field recovery. The physical problem itself is solved only once per case.

### 12.2 Generate the five three-dimensional CSF-CUF diagrams

These commands read the configuration and geometry only; they do not solve the mechanical problem.

```bash
mkdir -p img

python tools/plot_expansion_volumes10.py \
  cases/LE_h1.yaml \
  --output img/expansion_volumes_LE22.webp

python tools/plot_expansion_volumes10.py \
  cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml \
  --output img/expansion_volumes_L150_L100.webp

python tools/plot_expansion_volumes10.py \
  cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4.yaml \
  --output img/expansion_volumes_clamps.webp

python tools/plot_expansion_volumes10.py \
  cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p6.yaml \
  --output img/expansion_volumes_clamps_p6.webp

python tools/plot_expansion_volumes10.py \
  cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.yaml \
  --output img/expansion_volumes_clamps_p4_h28.webp
```

The two FEM3D mesh images are reused unchanged from the original C-section benchmark. If they need to be restored in a full checkout of the benchmark repository:

```bash
cp ../C-Shape_local_volumetric_enrichment/img/opensees3dmodel.webp img/
cp ../C-Shape_local_volumetric_enrichment/img/opensees3dmodeldetails.webp img/
```

### 12.3 Optional regeneration of the FEM3D reference

The supplied S50 solution and profile can be used directly. To regenerate them from the physical inputs, use the same commands as the original reproducibility study:

```bash
/usr/bin/time -v python fem3d/fem_driver.py cases/LE_h1.yaml \
  output/C_contour_graded118_t5_s50_model.npz \
  --model-override models/C_single_polygon.yaml \
  --contour-size 0.005 --contour-min-divisions 5 \
  --axial-segments 0.05:10 0.4:14 0.475:15 0.4875:5 0.49375:5 0.50625:20 0.5125:5 0.525:5 0.6:15 0.95:14 1.0:10 \
  --element H20 --units SI --mesh-only

python fem3d/test_contour_mesh.py \
  output/C_contour_graded118_t5_s50_model.npz

/usr/bin/time -v python -u fem3d/solve_opensees.py \
  output/C_contour_graded118_t5_s50_model.npz \
  output/C_contour_graded118_t5_s50_solution.npz \
  --system Mumps

/usr/bin/time -v python fem3d/extract_profile.py \
  output/C_contour_graded118_t5_s50_solution.npz \
  output/C_contour_graded118_t5_s50_profile.csv \
  --y-m 0.1 --z-m 0.045 --samples 401 --stress-source field \
  --reference-dir reference/abaqus
```

The final command uses the historical reference directory to reproduce the original sampling coordinates. The FEM3D displacement and stress values are recovered from the H20 field.

### 12.4 Generate the final longitudinal profiles

```bash
python tools/generate_fig9_uniform_LE.py output \
  --model models/C12_h1.yaml \
  --case LE_h1 "LE22 uniform" \
  --case LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28 "P4 h28" \
  --no-abaqus \
  --y 0.1 --z 0.045 --samples 1001 \
  --csv-dir output/fig9_cuf_profiles_h28 \
  --out output/cuf_profiles_h28.webp
```

### 12.5 Generate the full-span, midspan and clamp comparisons

Use the updated compare_fig9.py which includes the P4 h28 display label and the two clamp windows with local vertical scales.

```bash
python fem3d/compare_fig9.py \
  output/fig9_cuf_profiles_h28/LE_h1.csv \
  output/fig9_cuf_profiles_h28/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.csv \
  output/C_contour_graded118_t5_s50_profile.csv \
  --out output/fig9_LE22_vs_h28
```

Expected figures:

```text
fig9_profiles.webp
fig9_midspan.webp
fig9_left_clamp.webp
fig9_right_clamp.webp
```

### 12.6 Generate the initial three-configuration profile comparison

```bash
python tools/generate_fig9_uniform_LE.py output \
  --model models/C12_h1.yaml \
  --case LE_h1 "LE22" \
  --case LE_h1_p66_local_web1_corner_p4_L150_L100 "L150-L100" \
  --case LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4 "L150-L100 + clamps" \
  --no-abaqus --y 0.1 --z 0.045 --samples 401 \
  --csv-dir output/fig9_cuf_profiles \
  --out output/cuf_profiles.webp

python fem3d/compare_fig9.py \
  output/fig9_cuf_profiles/LE_h1.csv \
  output/fig9_cuf_profiles/LE_h1_p66_local_web1_corner_p4_L150_L100.csv \
  output/fig9_cuf_profiles/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4.csv \
  output/C_contour_graded118_t5_s50_profile.csv \
  --out output/fig9_comparison

python fem3d/compare_fem3d_errors.py \
  output/fig9_cuf_profiles/LE_h1.csv \
  output/fig9_cuf_profiles/LE_h1_p66_local_web1_corner_p4_L150_L100.csv \
  output/C_contour_graded118_t5_s50_profile.csv \
  --add-case "CUF L150-L100 + clamps" \
  output/fig9_cuf_profiles/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4.csv \
  --out output/fig9_errors_vs_fem3d
```

### 12.7 Generate volume RMS and L2 results for all five cases

The refined comparison script supports the two nested longitudinal meshes. The default configuration list contains all five cases.

```bash
time python tools/compare_volume_rms_refined.py \
  --out output/volume_rms_h28
```

### 12.8 Generate the direct LE22 versus P4 h28 comparison

```bash
time python tools/compare_volume_rms_refined.py \
  --case LE_h1 "LE22 uniform" \
  --case LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28 "P4 h28" \
  --out output/volume_rms_LE22_vs_h28
```

Both commands generate:

```text
volume_metrics.csv
volume_rms_report.md
displacement_rms.webp
displacement_l2.webp
stress_rms.webp
stress_l2.webp
```

The CSV contains the integration region and extent, physical volume, case label, field and units, reference RMS, error RMS, relative L2 percentage, sampled maximum absolute error and squared-error integral. The sampled maximum is evaluated at quadrature points. The report and the four WebP figures are generated from the same numerical records.

An optional `--verify-quadrature` flag repeats the integration at one higher Gauss order as an independent numerical check. The reported execution times and tables above use the standard seven-point calculation.

Earlier progressive-stage results are retained in [output/volume_rms/](output/volume_rms/) and [output/volume_rms_p6/](output/volume_rms_p6/). They document the three- and four-configuration comparisons before introducing the refined longitudinal mesh.

### 12.9 Verify output files

```bash
find img output -type f -iname '*.webp' | sort

find output -type f -name '*metrics.csv' | sort

ls -lh output/fig9_LE22_vs_h28/
```

## 13. Conclusions

The progressive numerical study demonstrates how CSF-CUF can adapt its approximation to different physical regions of the same beam, without changing its CSF geometry, material or problem definition. The separate configuration of transverse and longitudinal interpolations allows local approximations to be combined within a single displacement field.

The final P4 h28 case reduces the global volume-weighted error of the displacement vector from 3.697541% to 3.487974% and the global stress tensor error from 21.521018% to 21.041096%, relative to the uniform LE22 approximation.

The main advantage occurs at the clamped ends: the displacement error decreases by 43.41%, while the stress tensor error decreases by 59.20%. The final model uses 29,397 displacement DOFs and completes in 79.285 seconds in the recorded run, compared with 546,789 total nodal displacement DOFs and 1,006.69 seconds for the OpenSees H20 reference run.

The benchmark provides a complete, repeatable example of combined local transverse enrichment and local longitudinal refinement, assessed through physical field comparisons over the complete solid and its individual regions.
