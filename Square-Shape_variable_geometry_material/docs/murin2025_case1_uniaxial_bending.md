# Murín et al. (2025) - Case 1: uniaxial bending

## 1. Reference and scope

Justín Murín, Stephan Kugler, Juraj Paulech, Juraj Hrabovský, Vladimír Kutiš, Herbert Mang and Mehdi Aminbaghai, “Elastostatic analysis of tapered FGM beams with spatially varying material properties”, *Composites Part C: Open Access*, 17 (2025), 100592. [Article](https://doi.org/10.1016/j.jcomc.2025.100592).

The benchmark reproduces the uniaxial bending load of Case 1, which has a linearly tapered square cross-section and material properties varying along the longitudinal axis. FGM means functionally graded material. In Case 1, the material is uniform over each individual cross-section.

The numerical model uses the Continuous Section Field (CSF) to describe the physical geometry and material distribution, and the Carrera Unified Formulation (CUF) to approximate the three-dimensional displacement field.

The scope of this document is restricted to the following published results:

| Published result | Page | Reproduced quantity |
|---|---:|---|
| Table 2, bending column | 10 | Free-end transverse displacement |
| Figure 8b | 10 | Transverse displacement along the centroidal axis |
| Figure 10a | 11 | Longitudinal distribution of compressive bending stress |
| Figure 11a | 12 | Normal stress map at the middle section |
| Numerical values in the text | 13 | Bending stress and comparison with the solid finite-element solution |

The displacement comparison uses the published generalized beam terminal deflection. The stress field is compared directly with the analytical expression at the corresponding physical coordinates. Solid-model results are recorded as published values separately from the computed field.

## 2. Physical model

All calculations use metres (m), newtons (N) and pascals (Pa). Tables also use millimetres (mm), gigapascals (GPa, one billion pascals) and megapascals (MPa, one million pascals). Let $x$ denote distance along the beam and $y,z$ the transverse solver coordinates. The length is $L=0.1\,\mathrm{m}$.

### Geometry and material

![Tapered square-section geometry](../img/geometry_1domain.webp)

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

| Young's modulus | Shear modulus |
|---|---|
| ![Young's modulus](../img/section_properties/young_modulus.webp) | ![Shear modulus](../img/section_properties/shear_modulus.webp) |

The physical model is specified in [models/geometry.yaml](../models/geometry.yaml).

### Load and boundary conditions

- The entire initial section at x = 0 is clamped, with all three displacement components constrained to zero.
- One concentrated transverse force of +100 N acts at the free-end centroid, at solver coordinates (0.1, 0, 0) m, in the positive y direction.
- No axial force, torsion or second transverse force is applied.

The problem definition is [problems/bending.yaml](../problems/bending.yaml). The load adapter is `physical_point_load.py` (provided by the CSF-CUF library), and the constraint adapter is `physical_start_section_clamp.py` (provided by the CSF-CUF library).

The authors' beam solution uses a concentrated end force. The paper states that its three-dimensional ANSYS Solid 185 model distributes the end load over the free-end section nodes. The present point-load model has the same resultant for this benchmark, but not the same local load distribution. This distinction must be retained when interpreting local stresses at the ends.

### Coordinate conventions

The geometry uses CSF coordinates (X, Y, Z), where Z is longitudinal. The solver uses (x, y, z), where x is longitudinal. The correspondence is

$$
(x,y,z)_{\mathrm{CUF}}=(Z,X,Y)_{\mathrm{CSF}}.
$$

The displacement components follow the same permutation. The solver displacement $u_y$ corresponds to the transverse deflection $v(x)$ in Figure 8b. Positive solver y is the compressive side in this load configuration.

## 3. Numerical approximation

The numerical case file is [cases/bending.yaml](../cases/bending.yaml).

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

Run the following commands from the root of the benchmark directory, with the project Python environment activated. The postprocessor `plot_strain_stress_boundary_v10.py` must support the fixed-coordinate longitudinal line workflow. No external solid-element analysis is required.

For a complete execution of all steps, run `bash run_bending.sh`. Alternatively, execute the individual commands below. Keep the case name `bending` and the output directory `output/bending` unchanged when modifying the discretization. The suffix `_eq1` denotes the first equilibration result, not a discretization.

### Step 1 - Solve

```bash
csf-cuf cases/bending.yaml
```

This produces the continuous solved-field checkpoint and the station displacement report in `output/bending/`:

- `output/bending/response_eq1.txt`
- `output/bending/bending_eq1.cuf.npz`

All subsequent steps evaluate the same checkpoint without solving again.

### Step 2 - Figure 8b: centroidal deflection

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/bending/bending_eq1.cuf.npz \
    --longitudinal-line \
    --line-y 0.0 \
    --line-z 0.0 \
    --points 201 \
    --output-dir output/bending/fig8b
```

The fixed transverse coordinates y = z = 0 identify the centroidal axis. The continuous field is directly sampled at 201 equally spaced longitudinal stations, including both ends.

![Reproduction of Figure 8b: transverse deflection along the centroidal axis](../img/bending/fig8b_uy.png)

Numerical data: `output/bending/fig8b/bending_eq1/longitudinal_line_y_0.0_z_0.0/sampled_longitudinal_line_fields.csv`, `output/bending/fig8b/bending_eq1/longitudinal_line_y_0.0_z_0.0/figure_csv/uy_along_line.csv`.

### Step 3 - Figure 10a: longitudinal normal stress

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/bending/bending_eq1.cuf.npz \
    --points 201 \
    --vertices all \
    --output-dir output/bending/fig10a
```

The sampling follows the four moving vertices of the tapered cross-section, not a straight line at fixed transverse coordinates. The two compressive traces correspond to vertices 1 and 2, using zero-based vertex numbering. The postprocessor uses the normalized abscissa $s=x/L$, whereas the paper uses physical x in metres.

![Reproduction of Figure 10a: longitudinal normal stress at the four section vertices](../img/bending/fig10a_sigma_xx.png)

Numerical data: `output/bending/fig10a/bending_eq1/figure_csv/sigma_xx_along_boundary.csv`.

### Step 4 - Figure 11a: cross-sectional normal stress

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/bending/bending_eq1.cuf.npz \
    --transverse-x 0.05 \
    --transverse-grid 120 \
    --output-dir output/bending/fig11a
```

The map contains 120 × 120 = 14,400 interior cell samples, directly evaluated on the middle section. The reference map in the paper depicts the symmetry-equivalent bending direction, so the orientation of its stress bands differs by 90 degrees from this plot.

![Reproduction of Figure 11a: longitudinal normal stress on the middle section](../img/bending/fig11a_sigma_xx.png)

Numerical data: `output/bending/fig11a/bending_eq1/transverse_x_0p05/figure_csv/sigma_xx_transverse.csv`, `output/bending/fig11a/bending_eq1/transverse_x_0p05/sampled_transverse_fields.npz`.

### Step 5 - Perimeter stress extrema

The interior map does not include the physical boundary. Recover the perimeter stresses independently at the clamped end and middle section, using the same checkpoint.

```bash
for x in 0.0 0.05; do
    python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
        --csf-yaml models/geometry.yaml \
        --checkpoint output/bending/bending_eq1.cuf.npz \
        --transverse-x "$x" \
        --transverse-perimeter-only \
        --transverse-perimeter-points 201 \
        --no-plots \
        --no-figure-csv \
        --output-dir output/bending/perimeters || break
done
```

Numerical data:

- Perimeter at x = 0: `output/bending/perimeters/bending_eq1/transverse_x_0/perimeter/boundary/sampled_perimeter_fields.csv`
- Perimeter at x = 0.05 m: `output/bending/perimeters/bending_eq1/transverse_x_0p05/perimeter/boundary/sampled_perimeter_fields.csv`

### Step 6 - Numerical validation

Run the benchmark-specific validation script from the same directory:

```bash
python3 tools/validate_murin2025_bending.py
```

The script reads the numerical exports from Steps 2-5 without recalculating the structural solution. The [validation script](../tools/validate_murin2025_bending.py) writes `output/bending/validation.csv` in comma-separated values (CSV) format. Its `comparison_kind` column distinguishes beam and analytical comparisons, published reference values listed without an error, and local or symmetry diagnostics.

## 5. Numerical validation results

### Table 2 / Figure 8b

![Centroidal deflection](../img/bending/fig8b_uy.png)

Free-end transverse displacement, compared with the bending column of Table 2 on page 10:

| Beam reference | Reference [mm] | CSF-CUF [mm] | Relative magnitude difference |
|---|---:|---:|---:|
| Murín et al. beam element | 0.274300 | 0.274476874 | +0.064482% |

The published ANSYS Solid 185 terminal deflection is 0.274000 mm. It is listed separately because the solid-model end load is distributed and the displacement extraction is not specified.

The figure above shows the computed centroidal deflection along the beam. The numerical comparison with the published beam-element displacement uses its terminal value.

### Analytical bending stress reference

Let $F=100\,\mathrm{N}$ be the applied transverse force and $M_z(x)=F(L-x)$ the bending moment about the solver z axis, using the positive bending-moment magnitude convention. The longitudinal normal stress $\sigma_{xx}^{\mathrm{ref}}$ in the paper's beam formulation, expressed in the current solver coordinates, is

$$
\sigma_{xx}^{\mathrm{ref}}(x,y,z)
=-\frac{M_z(x)y}{I_z(x)}
=-\frac{12F(L-x)y}{a(x)^4}.
$$

For the compressive outer fibre, where $y=a(x)/2$,

$$
\sigma_{xx}^{\mathrm{ref}}(x)
=-\frac{6F(L-x)}{a(x)^3}.
$$

These expressions follow from the analytical bending stress relationship reported on page 13 of the paper. The exact geometric expression $I_z=a^4/12$ is used instead of its rounded polynomial expansion.

For the comparison of sampled fields, let $q_i$ be the computed stress at sample i, $r_i$ the analytical stress at the same physical sample, and $n$ the number of samples. The reported relative discrete Euclidean norm error (L2) is

$$
e_{L2}=100\frac{\sqrt{\sum_{i=1}^{n}(q_i-r_i)^2}}
{\sqrt{\sum_{i=1}^{n}r_i^2}}\quad[\%].
$$

It is a comparison over the actual sampled points, not a continuous volume-integrated error norm. For individual nonzero reference values, the signed relative magnitude difference is $100(|q|/|r|-1)$. A negative value indicates an underestimate in magnitude. The absolute error is used when the reference is zero.

### Figure 10a

![Longitudinal normal stress](../img/bending/fig10a_sigma_xx.png)

The published values on page 13 are compared with the two compressive vertex traces.

| Quantity | Paper | Vertex 1 | Vertex 2 |
|---|---:|---:|---:|
| Stress at clamp [MPa] | −60.000 | −57.016464 | −57.016469 |
| Stress at x = 50 mm [MPa] | −71.100 | −70.943338 | −70.943335 |
| Minimum sampled stress [MPa] | −71.100 | −70.944852 | −70.944849 |
| Position of minimum [mm] | 50.0 | 49.5 | 49.5 |
| Stress at free tip [MPa] | 0 (analytical) | +1.336740 | +1.336741 |
| Relative discrete L2 error, 201 stations [%] | - | 0.701831 | 0.701829 |
| Maximum absolute error against analytical curve [MPa] | - | 2.983536 | 2.983531 |

The relative magnitude differences at the clamp and midpoint are approximately −4.97% and −0.22%, respectively. The largest differences are at the ends. The computed tip stress is not exactly zero, and this residual is retained in the comparison. The boundary conditions, local end-load representation and finite kinematic approximation can affect these stresses; their individual contributions have not been isolated.

### Figure 11a - same-point comparison with the analytical field

![Midspan normal stress](../img/bending/fig11a_sigma_xx.png)

All 14,400 interior samples are compared with the analytical formula at their actual coordinates. These are not perimeter extrema.

| Quantity | Analytical | CSF-CUF |
|---|---:|---:|
| Minimum interior stress [MPa] | −70.518519 | −70.602211 |
| Maximum interior stress [MPa] | +70.518519 | +70.602208 |
| Relative discrete L2 error [%] | - | 0.105715 |
| Maximum absolute stress error [MPa] | - | 0.162228 |
| Maximum antisymmetry residual [MPa] | 0 | 0.000007356 |

The antisymmetry residual is the maximum absolute value of the sum of the stresses at mirrored positions (y,z) and (−y,z). The nearly antisymmetric distribution is consistent with the purely transverse load and the symmetric section.

### Perimeter extrema and published solid-element values

| Station | Computed perimeter minimum [MPa] | Computed perimeter maximum [MPa] |
|---|---:|---:|
| Clamp | −61.505754 | +61.505759 |
| Middle section | −71.195524 | +71.195521 |

The clamped-end perimeter extremum is distinct from the vertex results in Figure 10a. The middle-section extrema above are obtained from physical perimeter samples.

The text on page 13 reports ANSYS Solid 185 section extrema of ±70.97 MPa at the middle section; the colour scale of Figure 11a appears to indicate approximately ±70.2 MPa. The printed values are recorded separately from the perimeter and interior-grid samples. The percentage comparison of the stress field is evaluated only against the analytical expression at the actual sample coordinates.

## 6. Summary

The free-end transverse displacement differs from the published beam-element value by 0.064482%. The relative discrete stress differences against the analytical beam expression are 0.701831% and 0.701829% along the two compressive vertex traces and 0.105715% on the middle-section interior grid. The perimeter stress extrema are documented separately from the published solid-model extrema.

The baseline values above are from the existing final numerical exports. The revised validation script was executed on those exports, without a new structural solution.
