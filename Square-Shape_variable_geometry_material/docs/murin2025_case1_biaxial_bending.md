# Murín et al. (2025) - Case 1: biaxial bending

## 1. Reference and scope

Justín Murín, Stephan Kugler, Juraj Paulech, Juraj Hrabovský, Vladimír Kutiš, Herbert Mang and Mehdi Aminbaghai, “Elastostatic analysis of tapered FGM beams with spatially varying material properties”, *Composites Part C: Open Access*, 17 (2025), 100592. [Article](https://doi.org/10.1016/j.jcomc.2025.100592).

The Continuous Section Field (CSF) describes the physical member, and the Carrera Unified Formulation (CUF) approximates its three-dimensional displacement field. The article uses FGM to denote functionally graded material. The physical geometry, longitudinal material variation and clamp are the same as in the [uniaxial bending benchmark](murin2025_case1_uniaxial_bending.md).

| Published result | Page | Reproduced quantity |
|---|---:|---|
| Table 2, bending column | 10 | Derived beam reference for both transverse tip components, by symmetry and linear superposition |
| Figure 10b | 11 | Longitudinal normal stress at the section corners |
| Figure 11b | 12 | Midspan normal stress map |
| Numerical values in the text | 13 | Corner stresses and external solid-element stress extrema |

Figure 8b is covered by the uniaxial benchmark. A reference for the individual transverse components under simultaneous loading is derived from the beam-element values in Table 2 by symmetry and linear superposition. Solid-model individual-load values are recorded separately.

## 2. Physical model

All calculations use metres (m), newtons (N) and pascals (Pa). Tables also use millimetres (mm), gigapascals (GPa, one billion pascals) and megapascals (MPa, one million pascals). Let $x$ denote distance along the beam and $y,z$ the transverse solver coordinates. The length is $L=0.1\,\mathrm{m}$.

### Geometry and material

![Tapered square-section model](../img/geometry_1domain.webp)

| Young’s modulus | Shear modulus |
|---|---|
| ![Young’s modulus](../img/section_properties/young_modulus.webp) | ![Shear modulus](../img/section_properties/shear_modulus.webp) |

The square side $a(x)$, cross-sectional area $A(x)$ and second moments of area $I_y(x), I_z(x)$ are

$$
a(x)=0.01-0.05x,
\qquad A(x)=a(x)^2,
\qquad I_y(x)=I_z(x)=\frac{a(x)^4}{12}.
$$

Let $E(x)$ and $G(x)$ denote Young's modulus and the shear modulus, respectively. Their independently prescribed longitudinal laws are

$$
E(x)=4.8\times10^{11}-4.11\times10^{12}x\quad[\mathrm{Pa}],
$$

$$
G(x)=2.0\times10^{11}-1.74\times10^{12}x\quad[\mathrm{Pa}].
$$

| Position | Square side [mm] | Young's modulus [GPa] | Shear modulus [GPa] |
|---|---:|---:|---:|
| Clamped end, x = 0 | 10.0 | 480 | 200 |
| Midpoint, x = 0.05 m | 7.5 | 274.5 | 113 |
| Free end, x = 0.1 m | 5.0 | 69 | 26 |

The longitudinal laws of Young's modulus $E(x)$ and shear modulus $G(x)$ are taken directly from Murín et al. (2025), pp. 10-11. The CSF model used in this benchmark adopts an uncoupled two-modulus elastic constitutive law. No Poisson coefficient is specified in the input. The six-component constitutive matrix is diagonal, with entries `diag(E, E, E, G, G, G)`: Young's modulus governs the three normal stress-strain relations and the shear modulus governs the three engineering shear stress-strain relations. All off-diagonal terms are zero, including the Poisson coupling terms. The isotropic relation between the two moduli and Poisson's ratio is not imposed. Table 1 of the article lists constituent Poisson ratios of 0.20 for tungsten and 0.33 for aluminium; the constitutive law stated here describes the present implementation, not the constitutive matrix used in the authors' solid-element simulations.

The physical model is specified in [models/geometry.yaml](../models/geometry.yaml).

### Load, clamp and coordinate conventions

The entire initial section is clamped. A concentrated force at the free-end centroid has solver components (0, 100, 100) N; the force location is (0.1, 0, 0) m. There is no applied axial force or torsional moment. The geometry uses coordinates (X, Y, Z), with Z longitudinal; the solver uses (x, y, z) = (Z, X, Y). With these load signs, the corner with both solver transverse coordinates positive is compressed. The opposite corner is in tension. This is equivalent to the paper's orientation by symmetry of the square section and the simultaneous load directions.

The [problem definition](../problems/biaxial_bending.yaml) uses the existing `physical_point_load` and `physical_start_section_clamp` adapters. The article's external ANSYS Solid 185 model distributes the end loads over the terminal nodes; the point-load model has the same resultants but a different local load distribution.

## 3. Numerical approximation

The numerical case file is [cases/biaxial_bending.yaml](../cases/biaxial_bending.yaml).

The following table documents the baseline discretization used for the numerical results in this document. The case YAML may be changed without changing the physical model or any of the paths below. The validation script recalculates the comparison table for each new solution; the numerical tables in this document remain a record of the baseline run.

| Parameter | Value |
|---|---|
| Cross-sectional expansion | Nine-node Lagrange (L9), order 2 |
| Cross-sectional domains | 1 |
| Geometry mapping | Isoparametric, continuously varying section |
| Longitudinal approximation | Lagrange finite element |
| Longitudinal elements | 1 |
| Longitudinal polynomial order | 20 |
| Longitudinal Gauss quadrature order | 23 |
| Section Gauss quadrature order | 12 |
| Longitudinal material polynomial degree | 1 |
| Mixed Interpolation of Tensorial Components (MITC) correction | Disabled |
| Equilibration iterations | 1 |
| Displacement degrees of freedom before constraints | 567 |
| Clamp constraints | 27 |

The physical model and the numerical approximation are specified independently. The 567 displacement degrees of freedom correspond to 21 longitudinal interpolation nodes, nine transverse expansion functions and three displacement components.

## 4. Reproduction commands

Run from the root of the benchmark directory with the project Python environment activated. To run all steps:

```bash
bash run_biaxial_bending.sh
```

The following commands give the individual steps. Keep the case name `biaxial_bending` and the output directory `output/biaxial_bending` unchanged when modifying the discretization. The suffix `_eq1` identifies the first equilibration result.

### Step 1 - Solve

```bash
csf-cuf cases/biaxial_bending.yaml
```

- Station displacement report (`output/biaxial_bending/response_eq1.txt`)
- Solved displacement-field checkpoint (`output/biaxial_bending/biaxial_bending_eq1.cuf.npz`)

All subsequent steps evaluate the same checkpoint.

### Step 2 - Figure 10b: longitudinal normal stress

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/biaxial_bending/biaxial_bending_eq1.cuf.npz \
    --points 201 --vertices all \
    --output-dir output/biaxial_bending/fig10b
```

![Figure 10b: longitudinal normal stresses at the four moving section corners](../img/biaxial_bending/fig10b_sigma_xx.png)

Data: sigma_xx_along_boundary.csv (`output/biaxial_bending/fig10b/biaxial_bending_eq1/figure_csv/sigma_xx_along_boundary.csv`). The corner traces use physical moving coordinates; the postprocessor abscissa is normalized by the beam length.

### Step 3 - Figure 11b: normal stress map at midspan

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/biaxial_bending/biaxial_bending_eq1.cuf.npz \
    --transverse-x 0.05 --transverse-grid 120 \
    --output-dir output/biaxial_bending/fig11b
```

![Figure 11b: biaxial normal stress map on the middle section](../img/biaxial_bending/fig11b_sigma_xx.png)

Data: sigma_xx_transverse.csv (`output/biaxial_bending/fig11b/biaxial_bending_eq1/transverse_x_0p05/figure_csv/sigma_xx_transverse.csv`). The 120 × 120 grid contains 14,400 interior cell samples. The neutral axis is the transverse diagonal with opposing coordinates.

### Step 4 - Perimeter samples

```bash
for x in 0.0 0.05; do
    python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
        --csf-yaml models/geometry.yaml \
        --checkpoint output/biaxial_bending/biaxial_bending_eq1.cuf.npz \
        --transverse-x "$x" --transverse-perimeter-only \
        --transverse-perimeter-points 201 --no-plots --no-figure-csv \
        --output-dir output/biaxial_bending/perimeters || break
done
```

- Clamped-section perimeter (`output/biaxial_bending/perimeters/biaxial_bending_eq1/transverse_x_0/perimeter/boundary/sampled_perimeter_fields.csv`)
- Midspan perimeter (`output/biaxial_bending/perimeters/biaxial_bending_eq1/transverse_x_0p05/perimeter/boundary/sampled_perimeter_fields.csv`)

### Step 5 - Numerical validation

```bash
python3 tools/validate_murin2025_biaxial_bending.py
```

The [validation script](../tools/validate_murin2025_biaxial_bending.py) reads the station report and comma-separated values (CSV) data from the above steps and generates `output/biaxial_bending/validation.csv`. The `comparison_kind` column distinguishes derived beam comparisons, beam stress comparisons, same-sample analytical comparisons, published reference values listed without an error, and diagnostics. The validation reads the existing numerical outputs without solving again.

## 5. Analytical reference

Let $F=100$ N denote each transverse force, $L=0.1$ m the beam length, and $\sigma_{xx}$ the longitudinal normal stress. With positive solver y and z on the compressive sides, the two bending contributions add linearly. The exact analytical square-section reference is

$$
\sigma_{xx}^{\mathrm{ref}}(x,y,z)
=-\frac{F(L-x)y}{I_z(x)}-\frac{F(L-x)z}{I_y(x)}
=-\frac{12F(L-x)(y+z)}{a(x)^4}.
$$

The compressive corner has $y=z=a(x)/2$; the tensile corner has both coordinates equal to $-a(x)/2$. The remaining two corners lie on the neutral diagonal $y+z=0$. The reference corner stress magnitude is $12F(L-x)/a(x)^3$. Its value is 120 MPa at the clamp, 142.222222 MPa at midspan, and zero at the free tip. The paper rounds the midspan value to 142.2 MPa.

For computed samples $q_i$ and analytical reference samples $r_i$ at the same physical coordinates, with sample index $i$ and total sample count $n$, the relative discrete Euclidean norm error (L2) is

$$
e_{L2}=100\sqrt{\frac{\sum_{i=1}^{n}(q_i-r_i)^2}{\sum_{i=1}^{n}r_i^2}}\quad[\%].
$$

For nonzero reference extrema, the signed relative magnitude difference is $100(|q|/|r|-1)$, where $q$ is the computed value and $r$ the reference. These are sampled comparisons, not continuous volume-integral errors.

## 6. Baseline numerical results

### Table 2 - transverse displacement components

Table 2 reports the displacements for the two individual transverse loads. In the linear beam formulation, the reflection symmetries of the square section and the principle of superposition give the same individual reference displacement for each component under simultaneous loading.

| Derived beam reference [mm] | Computed along y [mm] | Difference | Computed along z [mm] | Difference |
|---:|---:|---:|---:|---:|
| 0.2743 | 0.2744768849 | +0.064486% | 0.2744810976 | +0.066022% |

The reference is derived from Murín's individual-load beam-element result; it is not a directly published biaxial displacement. The published ANSYS Solid 185 individual-load terminal deflection is 0.2740 mm and is recorded separately, without a numerical error against the biaxial solution.

The relative difference between the two computed transverse components is 0.0015348%; centroidal axial tip displacement is approximately 1.07 × 10⁻¹⁰ mm. These are internal symmetry diagnostics.

### Figure 10b - corner traces

![Longitudinal corner stresses](../img/biaxial_bending/fig10b_sigma_xx.png)

| Quantity | Paper or analytical reference | Tensile corner | Compressive corner |
|---|---:|---:|---:|
| Clamp stress [MPa] | ±120 | +114.0351103 | −114.0350904 |
| Midspan stress [MPa] | ±142.2 | +141.8874259 | −141.8874248 |
| Extreme sampled stress [MPa] | ±142.2 | +141.8904900 | −141.8904879 |
| Extreme stress location [m] | 0.05 | 0.0495 | 0.0495 |
| Free-tip stress [MPa] | 0 (analytical) | −2.673480646 | +2.673489708 |
| Relative discrete L2 error [%] | - | 0.701383984 | 0.701384663 |
| Maximum absolute error [MPa] | - | 5.964890 | 5.964910 |

The tensile reference follows the symmetry of the analytical compressive corner described in the text. The clamp compressive magnitude differs by −4.970758% and the midspan compressive magnitude by −0.219814% from the published beam values. The maximum absolute stresses at the two neutral corners are 0.00217549 and 0.00217275 MPa, respectively. End effects and finite approximation errors are retained rather than removed.

### Figure 11b - same-point interior-grid comparison

![Midspan normal stress map](../img/biaxial_bending/fig11b_sigma_xx.png)

| Quantity | Exact analytical reference | Computed |
|---|---:|---:|
| Minimum interior stress [MPa] | −141.037037 | −140.713331 |
| Maximum interior stress [MPa] | +141.037037 | +140.713332 |
| Relative discrete L2 error [%] | - | 0.105719652 |
| Maximum absolute error [MPa] | - | 0.323706110 |
| Maximum central antisymmetry residual [MPa] | 0 | 0.000010388 |
| Maximum y-z interchange residual [MPa] | 0 | 0.001527383 |
| Mean interior stress [MPa] | 0 | 0.000002101 |

Central antisymmetry is checked by adding the stress at opposite points (y,z) and (−y,−z). Interchange symmetry is checked by subtracting stresses at (y,z) and (z,y). Both checks use the actual sample coordinates.

The article text on page 13 reports ANSYS Solid 185 section extrema of ±140.7 MPa; the colour scale in Figure 11b appears to indicate approximately ±140 MPa. The published extrema are recorded separately from the computed interior grid and perimeter. The same-point numerical comparison uses the analytical field.

### Perimeter stresses

![Midspan normal stress field](../img/biaxial_bending/fig11b_sigma_xx.png)

The figure shows the interior field; perimeter extrema are evaluated separately in the tables below.

| Station | Analytical extrema at sampled perimeter [MPa] | Computed minimum [MPa] | Computed maximum [MPa] |
|---|---:|---:|---:|
| Clamp | ±120 | −114.0350904 | +114.0351103 |
| Midspan | ±142.222222 | −141.8874248 | +141.8874259 |

For the midspan perimeter, the magnitude difference from the exact beam extrema at the same sampled perimeter is −0.23540%. The solid-model section extrema are listed above as published values without an error.

| Sampled perimeter | Relative discrete L2 error against beam theory | Maximum absolute error |
|---|---:|---:|
| Clamp | 3.185249687% | 5.964909569 MPa |
| Midspan | 0.150893437% | 0.334797462 MPa |

The interior-grid extrema and physical perimeter extrema must not be interchanged. The external model's sampling locations are not available; the same-point field comparisons use the analytical expression only.

## 7. Summary

The two transverse tip components differ from the beam reference derived by symmetry and linear superposition by approximately 0.065%. The relative discrete stress difference on the middle-section interior grid is 0.10572%, and that on the sampled middle-section perimeter is 0.15089%, both against the analytical beam stress evaluated at the corresponding coordinates. The published solid-model extrema and the computed stress samples are reported separately.

The revised validation script was executed on the existing baseline numerical exports, without a new structural solution. The same output paths are used when the numerical approximation is changed.
