# Murín et al. (2025) - Case 1: axial tension

## 1. Reference and scope

Justín Murín, Stephan Kugler, Juraj Paulech, Juraj Hrabovský, Vladimír Kutiš, Herbert Mang and Mehdi Aminbaghai, “Elastostatic analysis of tapered FGM beams with spatially varying material properties”, *Composites Part C: Open Access*, 17 (2025), 100592. [Article](https://doi.org/10.1016/j.jcomc.2025.100592).

FGM means functionally graded material. Case 1 has a linearly tapered square section with elastic properties that vary longitudinally but are uniform within each section. The Continuous Section Field (CSF) describes the physical member; the Carrera Unified Formulation (CUF) approximates its three-dimensional displacement field.

| Published result | Page | Reproduced quantity |
|---|---:|---|
| Table 2, axial column | 10 | Free-end axial displacement |
| Figure 8a | 10 | Longitudinal elongation |
| Figure 9 | 11 | Longitudinal normal stress |
| Numerical values in the text | 13 | Normal stress at four stations and two external solid-element values |

The scope is axial tension only. Three supplementary plots document the local response of the concentrated end load. Published curves are not digitized: comparisons use the printed numerical data and the independent analytical beam expressions.

## 2. Physical model

![Tapered square-section geometry](../img/geometry_1domain.webp)

All calculations use metres (m), newtons (N) and pascals (Pa). Tables also use millimetres (mm), gigapascals (GPa, one billion pascals) and megapascals (MPa, one million pascals). Let $x$ denote distance along the beam and $y,z$ the transverse solver coordinates. The length is $L=0.1\,\mathrm{m}$.

### Geometry and material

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

The material is isotropic at each station. The independently prescribed moduli determine the local Poisson ratio by $\nu(x)=E(x)/(2G(x))-1$; it is not prescribed as a constant.

The physical model is specified in [models/geometry.yaml](../models/geometry.yaml).

| Young's modulus | Shear modulus |
|---|---|
| ![Young's modulus](../img/section_properties/young_modulus.webp) | ![Shear modulus](../img/section_properties/shear_modulus.webp) |

### Load and boundary conditions

The entire initial section is clamped. A single concentrated axial tensile force of +100 N acts at the free-end centroid, at solver coordinates (0.1, 0, 0) m. No transverse force or torque is applied.

The problem is defined in [problems/axial.yaml](../problems/axial.yaml), using [physical_point_load.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_point_load.py) and [physical_start_section_clamp.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/physical_start_section_clamp.py). The load component is x: 100.0. The paper's beam model uses the same axial force resultant; its three-dimensional ANSYS Solid 185 model distributes the force equally across the end-section nodes (page 11). Thus, identical section resultants do not imply identical local boundary tractions.

### Coordinate conventions

The geometry uses coordinates (X, Y, Z), with Z longitudinal; the solver uses (x, y, z), with x longitudinal. Their correspondence is (x, y, z) = (Z, X, Y). The displacement in the axial direction, denoted by $u_x$, corresponds to the elongation $u(x)$ in the paper.

## 3. Numerical approximation

The numerical case file is [cases/axial.yaml](../cases/axial.yaml).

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

Run from the root of the benchmark directory with the project Python environment activated. The fixed-coordinate longitudinal-line postprocessor workflow must be available. All postprocessing uses the same solved field with no further structural solve.

For a complete execution of all steps, run `bash run_axial.sh`. Alternatively, execute the individual commands below. Keep the case name `axial` and the output directory `output/axial` unchanged when modifying the discretization. The suffix `_eq1` denotes the first equilibration result, not a discretization.

### Step 1 - Solve

```bash
csf-cuf cases/axial.yaml
```

- `output/axial/response_eq1.txt`
- `output/axial/axial_eq1.cuf.npz`

### Step 2 - Figure 8a: centroidal displacement (supplementary local-response trace)

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/axial/axial_eq1.cuf.npz \
    --longitudinal-line --line-y 0.0 --line-z 0.0 \
    --points 201 --output-dir output/axial/fig8a
```

![Axial displacement along the centroidal axis](../img/axial/ux_along_line.png)

Data: `output/axial/fig8a/axial_eq1/longitudinal_line_y_0.0_z_0.0/figure_csv/ux_along_line.csv`. The central displacement is influenced by the point force near the free end. It is not the section-average elongation.

### Step 3 - Supplementary free-end maps

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/axial/axial_eq1.cuf.npz \
    --transverse-x 0.1 --transverse-grid 120 \
    --output-dir output/axial/tip_map
```

![Free-end axial displacement field](../img/axial/ux_transverse.png)

![Free-end longitudinal normal stress field](../img/axial/sigma_xx_transverse.png)

Data: `output/axial/tip_map/axial_eq1/transverse_x_0p1/figure_csv/ux_transverse.csv`, `output/axial/tip_map/axial_eq1/transverse_x_0p1/figure_csv/sigma_xx_transverse.csv`.

The maps use 120 × 120 = 14,400 interior cell samples. They illustrate the local response but are not figures published in the reference article.

### Step 4 - Figures 8a and 9: section-average quantities

```bash
python3 tools/axial_section_average.py
```

The [section integration script](../tools/axial_section_average.py) evaluates the solved displacement and constitutive stress fields using the original geometry and material providers. It uses third-order polygon Gauss quadrature and 201 uniformly spaced longitudinal stations. The analytical reference is evaluated independently.

![Figure 8a: section-average axial displacement and analytical beam reference](../img/axial/fig8a_mean_ux.png)

![Figure 9: section-average normal stress, analytical beam reference and published solid-element values](../img/axial/fig9_mean_sigma_xx.png)

Data: `output/axial/section_average/axial_section_average.csv`.

### Step 5 - Numerical validation

```bash
python3 tools/validate_murin2025_axial.py
```

The [validation script](../tools/validate_murin2025_axial.py) reads the numerical section-average and tip-map data and writes `output/axial/validation.csv`. It includes all axial numerical values published in Table 2 and on page 13, full sampled-curve comparisons against the analytical reference, axial equilibrium and supplementary tip-map statistics.

## 5. Analytical reference and validation

Let $F=100$ N be the applied axial tensile force, $t$ a longitudinal integration coordinate and $\sigma_{xx}$ the longitudinal normal stress. For the cross-sectional area $A(x)$ and Young's modulus $E(x)$ defined above, the axial beam reference is

$$
u_{\mathrm{ref}}(x)=\int_0^x\frac{F}{E(t)A(t)}\,dt,
\qquad
\sigma_{\mathrm{ref}}(x)=\frac{F}{A(x)}.
$$

These expressions follow from the axial beam equilibrium and extension relations used in the paper. For comparison with the three-dimensional field, define the section-average displacement and normal stress as

$$
\bar u_x(x)=\frac{1}{A(x)}\int_{A(x)}u_x(x,y,z)\,dA,
\qquad
\bar\sigma_{xx}(x)=\frac{1}{A(x)}\int_{A(x)}\sigma_{xx}(x,y,z)\,dA.
$$

Here $dA$ denotes an infinitesimal cross-sectional area and the integration covers the complete material section. The computed axial resultant is $N_{\mathrm{calc}}(x)=A(x)\bar\sigma_{xx}(x)$.

### Table 2 and Figure 8a

![Section-average axial displacement](../img/axial/fig8a_mean_ux.png)

| Reference | Axial tip displacement [mm] | Section mean difference | Center displacement difference |
|---|---:|---:|---:|
| Murín et al., Table 2 | 0.001167000 | +0.5796% | +27.9937% |
| ANSYS Solid 185, Table 2 | 0.001700000 | −30.9551% | −12.1361% |
| Analytical beam reference | 0.001167282 | +0.5553% | +27.9628% |
| Computed section mean | 0.001173764 | - | - |
| Computed center | 0.001493686 | - | - |

The signed relative difference is 100 times the computed value minus the comparison value, divided by the absolute comparison value. The printed ANSYS value is retained exactly as published, even though Figure 8a visually ends near 1.2 × 10⁻⁶ m rather than 1.70 × 10⁻⁶ m. This apparent internal inconsistency is not resolved by the available source data. No corrected external value is assumed.

### Figure 9 and printed normal stress values

![Section-average normal stress](../img/axial/fig9_mean_sigma_xx.png)

| Position [mm] | Murín, p. 13 [MPa] | Exact beam reference [MPa] | Computed section mean [MPa] | Difference from exact reference |
|---:|---:|---:|---:|---:|
| 0 | 1.00 | 1.000000 | 1.005034 | +0.5034% |
| 50 | 1.78 | 1.777778 | 1.778621 | +0.0475% |
| 80 | 2.78 | 2.777778 | 2.778160 | +0.0138% |
| 100 | 4.00 | 4.000000 | 4.005184 | +0.1296% |

| Position [mm] | ANSYS Solid 185, p. 13 [MPa] | Computed section mean [MPa] | Relative difference |
|---:|---:|---:|---:|
| 50 | 1.77 | 1.778621 | +0.4871% |
| 80 | 2.79 | 2.778160 | −0.4244% |

### Full sampled-curve comparison

| Centroidal displacement | Centroidal normal stress |
|---|---|
| ![Centroidal displacement](../img/axial/ux_along_line.png) | ![Centroidal normal stress](../img/axial/sigma_xx_along_line.png) |

Let $q_i$ be a computed quantity and $r_i$ its analytical reference at sampled station $i$, with $n=201$ stations. The relative discrete Euclidean norm error (L2) is

$$
e_{L2}=100\sqrt{\frac{\sum_{i=1}^{n}(q_i-r_i)^2}{\sum_{i=1}^{n}r_i^2}}\quad[\%].
$$

| Quantity | Relative L2 error | Maximum absolute error |
|---|---:|---:|
| Section-mean axial displacement | 0.179276% | 0.000006482 mm |
| Centroidal axial displacement | 7.426846% | 0.000326404 mm |
| Section-mean normal stress | 0.044997% | 0.005184 MPa |

The maximum sampled error of each quantity occurs at the free end. The minimum and maximum axial resultants over the 201 stations are 99.812852 N and 100.503379 N; the maximum deviation from the prescribed 100 N is 0.503379 N. These are discrete sampled comparisons, not continuous volume-integrated errors.

### Supplementary local free-end response

| Axial displacement | Longitudinal normal stress |
|---|---|
| ![Free-end displacement](../img/axial/ux_transverse.png) | ![Free-end stress](../img/axial/sigma_xx_transverse.png) |

| Quantity | Minimum interior sample | Maximum interior sample | Interior grid mean |
|---|---:|---:|---:|
| Axial displacement [mm] | 0.000894871 | 0.001493601 | 0.001173780 |
| Longitudinal normal stress [MPa] | −13.522868 | 21.108394 | 4.005929 |

The grid means independently confirm the section-integrated values at the tip (0.001173764 mm and 4.005184 MPa). The full-field response is nonuniform near the concentrated force, unlike the axial beam reference. The exact point-force continuum problem has a local stress singularity; finite stresses and extrema reported here are samples of the finite-order approximation, not converged singular stress values. The difference in boundary loading between this model and the external solid-element model limits pointwise comparison at the loaded section. No material, geometry or loading change was made to improve agreement.

## 6. Summary

All axial-load numerical comparisons and both published axial response plots have been reconstructed within the stated scope. The section-average elongation agrees with the authors' Table 2 value to 0.58%; the two printed solid-element stress values agree within 0.49%. Full sampled-curve errors against the analytical expressions are 0.1793% for section-average displacement and 0.0450% for section-average stress. The local point-force effects and the printed ANSYS terminal-displacement discrepancy remain explicitly documented; external curves have not been digitized, and no full-curve error against them is claimed.

The validation script has been executed on the supplied numerical outputs. The baseline numerical values above refer to the documented discretization; the workflow can be rerun with different longitudinal meshes and orders without modifying any paths.
