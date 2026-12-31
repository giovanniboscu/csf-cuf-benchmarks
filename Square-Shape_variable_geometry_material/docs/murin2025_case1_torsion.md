# Murín et al. (2025) - Case 1: torsion

## 1. Reference and scope

Justín Murín, Stephan Kugler, Juraj Paulech, Juraj Hrabovský, Vladimír Kutiš, Herbert Mang and Mehdi Aminbaghai, “Elastostatic analysis of tapered FGM beams with spatially varying material properties”, *Composites Part C: Open Access*, 17 (2025), 100592. [Original article](https://doi.org/10.1016/j.jcomc.2025.100592).

The Continuous Section Field (CSF) describes the physical member, and the Carrera Unified Formulation (CUF) approximates its three-dimensional displacement field. The article uses FGM for functionally graded material. The present benchmark concerns **Case 1 under pure end torque**, with continuously varying geometry and longitudinal material properties. It uses the same physical member as the [uniaxial bending](murin2025_case1_uniaxial_bending.md), [axial tension](murin2025_case1_axial_tension.md) and [biaxial bending](murin2025_case1_biaxial_bending.md) benchmarks.

| Published result | Article page | Reproduced quantity |
|---|---:|---|
| Table 2, torsion column | 10 | Published generalized terminal twist |
| Figure 8c | 10 | Analytical beam twist and computed local rotation measures |
| Figure 12 | 13 | Longitudinal magnitude of torsional shear stresses at side midpoints |
| Figure 13a | 14 | Transverse shear stress map at 50 mm |
| Figure 13b | 14 | Transverse shear stress map at 80 mm |
| Numerical values in the text | 13 | Shear stress values at four stations and two solid-element extrema |

Figure 5 and Figures 6-7 describe the shared physical geometry and stiffnesses. This document covers the torsional response; it does not duplicate the common section-property analysis. The beam reference curves are reconstructed from the article's equations. The ANSYS Solid 185 values are recorded as published reference data; local rotations, interior-grid extrema and side-midpoint stresses are distinguished. ANSYS is the name of the external finite element software; Solid 185 identifies its solid element.

## 2. Physical model

The solver uses metres (m), newtons (N) and pascals (Pa). Reported stresses use megapascals (MPa, one million pascals), and rotations use radians (rad). Let $x$ denote the longitudinal coordinate, $y,z$ the transverse solver coordinates and $L=0.1\,\mathrm{m}$ the beam length.

The square side length $a(x)$, area $A(x)$, Young's modulus $E(x)$ and shear modulus $G(x)$ are

$$
a(x)=0.01-0.05x,\qquad A(x)=a(x)^2,
$$

$$
E(x)=4.8\times10^{11}-4.11\times10^{12}x\quad[\mathrm{Pa}],
$$

$$
G(x)=2.0\times10^{11}-1.74\times10^{12}x\quad[\mathrm{Pa}].
$$

| Position [mm] | Square side [mm] | Young's modulus [GPa] | Shear modulus [GPa] |
|---:|---:|---:|---:|
| 0 | 10 | 480 | 200 |
| 50 | 7.5 | 274.5 | 113 |
| 80 | 6 | 151.2 | 60.8 |
| 100 | 5 | 69 | 26 |

Here GPa denotes gigapascals, or one billion pascals. The longitudinal laws of Young's modulus $E(x)$ and shear modulus $G(x)$ are taken directly from Murín et al. (2025), pp. 10-11. The CSF model used in this benchmark adopts an uncoupled two-modulus elastic constitutive law. No Poisson coefficient is specified in the input. The six-component constitutive matrix is diagonal, with entries `diag(E, E, E, G, G, G)`: Young's modulus governs the three normal stress-strain relations and the shear modulus governs the three engineering shear stress-strain relations. All off-diagonal terms are zero, including the Poisson coupling terms. The isotropic relation between the two moduli and Poisson's ratio is not imposed. Table 1 of the article lists constituent Poisson ratios of 0.20 for tungsten and 0.33 for aluminium; the constitutive law stated here describes the present implementation, not the constitutive matrix used in the authors' solid-element simulations.

The section coordinates used in the geometry are $(X,Y,Z)$, with $Z$ longitudinal. The solver coordinates are $(x,y,z)=(Z,X,Y)$, without reversal of direction.

| Young's modulus | Shear modulus |
|---|---|
| ![Young modulus](../img/section_properties/young_modulus.webp) | ![Shear modulus](../img/section_properties/shear_modulus.webp) |

![Torsional stiffness](../img/section_properties/fig7b.webp)

### Torque and boundary conditions

The entire initial section is clamped. A pure terminal torque of $M_x=1\,\mathrm{N\,m}$ is applied at $x=L$ using continuous tangential tractions over the terminal section. The adapter recovers the surface geometry and normalizes its tractions to the prescribed torque. There is no resultant force and no applied bending moment.

Files:

- [Original physical geometry](../models/geometry.yaml) - one polygon.
- [Four-domain representation](../models/geometry_4domains.yaml).
- [Sixteen-domain representation](../models/geometry_16domains.yaml) - baseline.
- Terminal torque adapter (`physical_end_section_torque.py`, provided by the library).
- Physical clamp adapter (`physical_start_section_clamp.py`, provided by the library).
- [Problem definition](../problems/torsion.yaml).

The polygon subdivision does not alter the outer square or the modulus laws. In the baseline execution the terminal area is $2.5\times10^{-5}\,\mathrm{m^2}$, its polar second moment of area is $1.04166666667\times10^{-10}\,\mathrm{m^4}$, and the torque is exactly 1 N m to reported precision. The force resultant is numerically zero (transverse components below $1.2\times10^{-14}$ N).

The paper describes end loading using nodal forces in its solid model (p. 11). The continuous traction distribution used here has the same resultant torque, but an identical pointwise load distribution is not established. This distinction matters near the free end.

![Sixteen-polygon beam geometry](../img/geometry_16domains.webp)

## 3. Numerical approximation

The baseline is [cases/torsion.yaml](../cases/torsion.yaml).

| Parameter | Baseline |
|---|---|
| Cross-sectional expansion | Nine-node Lagrange (L9), polynomial order 2 |
| Cross-sectional domains | 16 quadrilaterals, 4 by 4 |
| Shared transverse interpolation points | 81 |
| Mapping | Isoparametric, continuously varying geometry |
| Longitudinal approximation | Lagrange finite element |
| Longitudinal elements | 1 |
| Longitudinal order | 20 |
| Longitudinal Gauss quadrature order | 23 |
| Section Gauss quadrature order | 12 |
| Longitudinal material polynomial degree | 1 |
| Mixed Interpolation of Tensorial Components (MITC) correction | Disabled |
| Equilibration iterations | 1 |
| Displacement degrees of freedom before constraints | 5,103 |
| Clamp constraints | 243 |

The 5,103 degrees of freedom are the product of 21 longitudinal interpolation points, 81 transverse interpolation points and three displacement components. The numerical discretization can be changed independently of the physical torque and geometry.

![Sixteen-domain section at 80 mm](../img/section_16domains_z_080mm.webp)

### Transverse refinement

| Domains | Degrees of freedom | Terminal twist from opposite corners [rad] |
|---:|---:|---:|
| 1 | 567 | 0.00496247 |
| 4 | 1,575 | 0.00589768 |
| 16 | 5,103 | 0.00600251 |

The first two rows are previously recorded refinement results, outside the three archived baseline workflows. The sixteen-domain representation is the baseline; the one- and four-domain configurations are retained for independent refinement runs.

| One polygon | Four domains |
|---|---|
| ![One-polygon geometry](../img/geometry_1domain.webp) | ![Four-domain section](../img/section_4domains_z_000mm.webp) |

In the complete baseline reproduction, the solver reported relative stiffness symmetry residual $7.16\times10^{-17}$, relative algebraic residual $6.59\times10^{-23}$ and constraint residual $3.46\times10^{-18}$. These are algebraic checks, not discretization error estimates.

## 4. Reproduction commands

Run from the root of the benchmark directory using the activated Python environment.

### Complete workflow

```bash
bash run_torsion.sh
```

[run_torsion.sh](../run_torsion.sh) reads the geometry, output location, case name and the single equilibration setting from the declared configuration files. It executes the solve, generates all four figures and produces the complete numerical validation. An alternative case may be supplied as its first argument. Changing the longitudinal mesh or polynomial order does not require changing the script. Use a distinct output directory if changing the case name and retaining previous results. The twist and shear scripts require the physical corners and side midpoints to be present in the exported vertex sampling; this holds for the four- and sixteen-domain models, but not for the single-domain vertex-only export.

### Step 1 - Solve

```bash
csf-cuf cases/torsion.yaml
```

- Station displacement report: `output/torsion/response_eq1.txt`
- Solved displacement-field checkpoint: `output/torsion/torsion_eq1.cuf.npz`

The commands below show the baseline paths explicitly. The complete script resolves them dynamically.

### Step 2 - Table 2 and Figure 8c

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry_16domains.yaml \
    --checkpoint output/torsion/torsion_eq1.cuf.npz \
    --points 201 --vertices unique --no-plots --no-figure-csv \
    --csv output/torsion/fig8c/fields.csv \
    --output-dir output/torsion/fig8c

python3 tools/plot_murin2025_torsion_rotation.py --fields output/torsion/fig8c/fields.csv
```

The extraction contains 25 distinct physical vertices per station and 5,025 samples in total.

- Extracted fields: `output/torsion/fig8c/fields.csv`
- Rotation curves: `output/torsion/fig8c/rotation.csv`
- Table 2 published terminal twists and computed local rotation measures: `output/torsion/fig8c/table2_rotation.csv`

![Longitudinal twist](../img/torsion/fig8c_rotation.png)

### Step 3 - Figure 12

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry_16domains.yaml \
    --checkpoint output/torsion/torsion_eq1.cuf.npz \
    --points 201 --vertices all --no-plots --no-figure-csv \
    --csv output/torsion/fig12/fields.csv \
    --output-dir output/torsion/fig12

python3 tools/plot_murin2025_torsion_stress.py --fields output/torsion/fig12/fields.csv
```

All 64 polygon-vertex identities are retained per station (12,864 samples), including coincident points belonging to neighbouring domains.

- Longitudinal shear stresses: `output/torsion/fig12/shear_along_beam.csv`
- Individual domain-side samples: `output/torsion/fig12/shear_interface_samples.csv`
- Beam comparison and separately recorded published solid-model section maxima: `output/torsion/fig12/fig12_comparison.csv`

![Longitudinal shear stress](../img/torsion/fig12_shear.png)

### Step 4 - Figures 13a and 13b

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry_16domains.yaml \
    --checkpoint output/torsion/torsion_eq1.cuf.npz \
    --transverse-x 0.05 --transverse-grid 120 \
    --output-dir output/torsion/fig13a

python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry_16domains.yaml \
    --checkpoint output/torsion/torsion_eq1.cuf.npz \
    --transverse-x 0.08 --transverse-grid 120 \
    --output-dir output/torsion/fig13b
```

The tool produces maps of all available field components. Only the shear stress component `tau_xy_transverse.png` is selected for the correspondence with Figure 13.

- Figure 13a numerical samples: `output/torsion/fig13a/torsion_eq1/transverse_x_0p05/figure_csv/tau_xy_transverse.csv`
- Figure 13b numerical samples: `output/torsion/fig13b/torsion_eq1/transverse_x_0p08/figure_csv/tau_xy_transverse.csv`

| Shear stress at 50 mm | Shear stress at 80 mm |
|---|---|
| ![Figure 13a](../img/torsion/fig13a_tau_xy.png) | ![Figure 13b](../img/torsion/fig13b_tau_xy.png) |

### Step 5 - Numerical validation

```bash
python3 tools/validate_murin2025_torsion.py --root output/torsion
```

The [validation script](../tools/validate_murin2025_torsion.py) generates `output/torsion/validation.csv`, containing 65 rows for the baseline. The `comparison_kind` column distinguishes beam stress comparisons, analytical stress comparisons, published and reconstructed reference values listed without an error, and local diagnostics. This step uses the existing sampled data without another solution. An alternative output location is supported through `--root`.

The original manual, individual and complete workflows produced identical numerical exports. The revised post-processing and validation were executed on those exports and produced identical revised validation tables.

## 5. Reference and comparison definitions

### Twist angle

Let $\varphi_x(x)$ denote the twist about the longitudinal axis and $I_T(x)$ the Saint-Venant torsion constant. The paper's equation (18) and square-section coefficient (pp. 5, 9-11) give

$$
I_T(x)=0.140\,a(x)^4,\qquad
\frac{d\varphi_x}{dx}=\frac{M_x}{G(x)I_T(x)}.
$$

With zero twist at the clamp, integration from zero to $x$ gives the reconstructed reference curve:

$$
\varphi_x(x)=\int_0^x\frac{M_x}{G(\xi)\,0.140\,a(\xi)^4}\,d\xi,
$$

where $\xi$ is the longitudinal integration coordinate and $M_x=1\,\mathrm{N\,m}$. The reconstructed terminal twist is 0.005910343826 rad, consistent with the rounded value 0.00591 rad in Table 2. The ordinate of Figure 8c appears to reach about 0.059 rad, a factor of ten larger than the tabulated beam value. The reconstructed curve uses equation (18) and the stated torque of 1 N m.

For the three-dimensional displacement field, let $u_y,u_z$ be the transverse displacements and $u_{y,c},u_{z,c}$ their values at the section centroid. At a noncentral point with coordinates $y,z$, the infinitesimal rotation equivalent is

$$
\theta(x,y,z)=\frac{y(u_z-u_{z,c})-z(u_y-u_{y,c})}{y^2+z^2}.
$$

The script reports the mean over the four outer corners and, separately, over the four side midpoints. A deformable cross-section need not have identical pointwise rotations. These two quantities are local kinematic diagnostics, not the generalized beam twist. The article does not report corresponding local rotation values and does not specify the extraction procedure for the solid-model twist. Published and reconstructed generalized rotations are listed separately from the local measures, without numerical errors between them.

### Shear stresses

Let $\tau_{xy}$ denote the shear stress component acting in the transverse $y$ direction on a section normal to $x$; $\tau_{xz}$ denotes the corresponding component in direction $z$. The article (p. 13) gives the maximum magnitude at the appropriate side midpoints as

$$
\tau_{\max}(x)=\frac{4.81M_x}{a(x)^3}.
$$

For positive applied torque, the solver convention gives positive $\tau_{xy}$ near the lower side and negative values near the upper side. The Figure 12 comparison uses magnitudes. At each longitudinal position, the two coincident polygon-side samples at each side midpoint are kept individually, and the mean of their magnitudes is compared with the beam reference. The other transverse shear component is checked on the remaining two sides.

The transverse maps use a 120 by 120 grid of cell-centre samples, not perimeter samples. Their extrema therefore need not coincide with the side-midpoint stresses used for Figure 12. The plotted orientations and colour scales of the original and reproduced maps differ; comparisons of spatial pattern use the corresponding physical directions.

For a nonzero reference stress $r$ and computed stress magnitude $v$ at the corresponding physical side midpoint, the signed relative magnitude difference is $100(|v|/|r|-1)$ percent. For the two sampled side-midpoint stress curves, the relative discrete Euclidean norm error is 100 times the Euclidean norm of their difference divided by the Euclidean norm of the analytical beam reference. All longitudinal stations are included unless a restricted interval is explicitly stated.

## 6. Baseline results

### Table 2 - published terminal torsional rotation

| Published model | Twist [rad] |
|---|---:|
| Murín, beam element | 0.005910 |
| ANSYS Solid 185 | 0.005830 |

### Figure 8c - analytical beam twist and local rotation measures

![Analytical beam twist and local rotation measures](../img/torsion/fig8c_rotation.png)

| Position [mm] | Analytical beam twist [rad] | Local corner mean [rad] | Local side-midpoint mean [rad] |
|---:|---:|---:|---:|
| 50 | 0.000451872 | 0.000448305 | 0.000448836 |
| 80 | 0.001788653 | 0.001775851 | 0.001779170 |
| 100 | 0.005910344 | 0.006002506 | 0.005811085 |

The maximum difference between the two computed local rotation measures is 0.000191421 rad, at the end. The figure displays the independently reconstructed beam twist and the two local diagnostics as distinct quantities. The ANSYS marker shows the value printed in Table 2.

### Figure 12 - longitudinal shear stress (article p. 13)

![Figure 12 reproduction: longitudinal shear stress](../img/torsion/fig12_shear.png)

| Position [mm] | Murín beam side-midpoint stress [MPa] | Computed mean magnitude [MPa] | Difference vs beam |
|---:|---:|---:|---:|
| 0 | 4.81 | 4.263241 | −11.367% |
| 50 | 11.40 | 11.741711 | +2.997% |
| 80 | 22.27 | 22.994098 | +3.251% |
| 100 | 38.48 | 34.698523 | −9.827% |

The article reports solid-model section maxima of 11.30 MPa at 50 mm and 22.30 MPa at 80 mm (p. 13, Figures 12 and 13). They are shown as separate published markers; they are not reference values at specified coincident sample points.

The relative error in the curve is 3.722% over the complete member and 2.687% over the interior interval from 5 to 95 mm. The maximum sampled side-midpoint magnitude is 39.683846 MPa at 99 mm. The maximum difference between the coincident domain-side samples at the four midpoints is $1.31\times10^{-7}$ MPa. This check is restricted to the sampled lines, not every interface.

Discrepancies near the ends can reflect local clamp and loading effects, differences from the uniform torsion beam theory, and numerical approximation. Their individual contributions have not been isolated.

### Figure 13a - shear stress map at 50 mm (article p. 14)

![Figure 13a reproduction: shear stress at 50 mm](../img/torsion/fig13a_tau_xy.png)

### Figure 13b - shear stress map at 80 mm (article p. 14)

![Figure 13b reproduction: shear stress at 80 mm](../img/torsion/fig13b_tau_xy.png)

| Quantity | Figure 13a | Figure 13b |
|---|---:|---:|
| Interior samples | 14,400 | 14,400 |
| Minimum [MPa] | −11.570939 | −22.657922 |
| Maximum [MPa] | +11.570937 | +22.657922 |
| Maximum reflection residual in $y$ [MPa] | 9.84 × 10⁻⁷ | 1.33 × 10⁻⁷ |
| Maximum antisymmetry residual in $z$ [MPa] | 2.40 × 10⁻⁶ | 7.93 × 10⁻⁸ |

For reflection in $y$, the check is the absolute difference of stress values at $(y,z)$ and $(-y,z)$; for antisymmetry in $z$, it is the absolute sum at $(y,z)$ and $(y,-z)$. The extrema are close to the expected opposite side midpoints. The maps reproduce the published distribution qualitatively. The published solid-model section maxima are listed in the Figure 12 section. The computed interior-grid extrema above are local samples and are reported separately.

## 7. Summary and reproducibility

The side-midpoint shear stress comparison against the analytical beam expression gives a relative discrete error of 3.722% over the complete member and 2.687% over the interior interval from 5 to 95 mm. The analytical generalized twist, the published terminal twist values, the two computed local rotation measures and the transverse stress maps are recorded as distinct quantities.

The revised rotation and shear post-processing scripts and the validation script were executed on the existing numerical exports of the three baseline workflows, without a new structural solution. They generated identical revised validation tables.
