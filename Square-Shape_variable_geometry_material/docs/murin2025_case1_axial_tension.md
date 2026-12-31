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

The scope is axial tension only. The section-average quantities are used for comparison with the beam formulation. Supplementary centroidal traces and free-end maps document the local response of the concentrated end load. Published numerical values and the independently reconstructed analytical references are distinguished.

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

The longitudinal laws of Young's modulus $E(x)$ and shear modulus $G(x)$ are taken directly from Murín et al. (2025), pp. 10-11. The CSF model used in this benchmark adopts an uncoupled two-modulus elastic constitutive law. No Poisson coefficient is specified in the input. The six-component constitutive matrix is diagonal, with entries `diag(E, E, E, G, G, G)`: Young's modulus governs the three normal stress-strain relations and the shear modulus governs the three engineering shear stress-strain relations. All off-diagonal terms are zero, including the Poisson coupling terms. The isotropic relation between the two moduli and Poisson's ratio is not imposed. Table 1 of the article lists constituent Poisson ratios of 0.20 for tungsten and 0.33 for aluminium; the constitutive law stated here describes the present implementation, not the constitutive matrix used in the authors' solid-element simulations.

The physical model is specified in [models/geometry.yaml](../models/geometry.yaml).

| Young's modulus | Shear modulus |
|---|---|
| ![Young's modulus](../img/section_properties/young_modulus.webp) | ![Shear modulus](../img/section_properties/shear_modulus.webp) |

### Load and boundary conditions

The entire initial section is clamped. A single concentrated axial tensile force of +100 N acts at the free-end centroid, at solver coordinates (0.1, 0, 0) m. No transverse force or torque is applied.

The problem is defined in [problems/axial.yaml](../problems/axial.yaml), using [physical_point_load.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/loads/physical_point_load.py) and [physical_start_section_clamp.py](https://github.com/giovanniboscu/continuous-section-field/blob/main/src/csf/cuf/adapters/problem/constraints/physical_start_section_clamp.py). The load component is x: 100.0. The paper's beam model uses the same axial force resultant; its three-dimensional ANSYS Solid 185 model distributes the force equally across the end-section nodes (page 11). Thus, identical section resultants do not imply identical local boundary tractions.

### Coordinate conventions

The geometry uses coordinates (X, Y, Z), with Z longitudinal; the solver uses (x, y, z), with x longitudinal. Their correspondence is (x, y, z) = (Z, X, Y). The displacement in the axial direction is denoted by $u_x$. Its section average is used as the counterpart of the generalized beam elongation $u(x)$ in the paper.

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

### Step 2 - Supplementary centroidal displacement and stress traces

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

The [validation script](../tools/validate_murin2025_axial.py) reads the section-average and tip-map data and writes `output/axial/validation.csv`. The `comparison_kind` column distinguishes beam and analytical comparisons, published solid-model comparisons, published reference values listed without an error, equilibrium checks and local diagnostics.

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

| Beam reference | Axial tip displacement [mm] | Computed section mean [mm] | Signed relative difference |
|---|---:|---:|---:|
| Murín et al., Table 2 | 0.001167000 | 0.001173764 | +0.5796% |
| Analytical beam reference | 0.001167282 | 0.001173764 | +0.5553% |

The signed relative difference is 100 times the computed section mean minus the reference value, divided by the absolute reference value.

The published solid-model terminal displacement is 0.001700000 mm (ANSYS Solid 185, Table 2). Figure 8a ends near 0.0012 mm, which is inconsistent with that printed value. The solid model also uses a distributed end load; its displacement extraction is not specified. The printed value is recorded separately, without a numerical error.

The computed local centre displacement at the free end is 0.001493686 mm. It describes the local response to the point force. No published reference for this local displacement is given.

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

### Supplementary centroidal traces and section-mean curve comparison

| Centroidal displacement | Centroidal normal stress |
|---|---|
| ![Centroidal displacement](../img/axial/ux_along_line.png) | ![Centroidal normal stress](../img/axial/sigma_xx_along_line.png) |

The centroidal traces above are local-response diagnostics. The quantitative curve comparison uses only the section-mean quantities. Let $q_i$ be a computed section average and $r_i$ its analytical beam reference at sampled station $i$, with $n=201$ stations. The relative discrete Euclidean norm error (L2) is

$$
e_{L2}=100\sqrt{\frac{\sum_{i=1}^{n}(q_i-r_i)^2}{\sum_{i=1}^{n}r_i^2}}\quad[\%].
$$

| Quantity | Relative L2 error | Maximum absolute error |
|---|---:|---:|
| Section-mean axial displacement | 0.179276% | 0.000006482 mm |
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

The section-average axial displacement differs from the authors' Table 2 beam value by 0.58%. The section-mean normal stresses at the two interior stations differ from the uniform stresses reported for the solid-element model by less than 0.49%. Relative sampled-curve differences against the independently evaluated beam expressions are 0.1793% for section-average displacement and 0.0450% for section-average stress. The maximum deviation of the axial resultant from the applied force is 0.503379 N.

The local displacement and stress fields are documented separately. The revised validation script was executed on the existing baseline exports, without a new structural solution. The workflow can be repeated with different longitudinal meshes and orders using the same output paths.
