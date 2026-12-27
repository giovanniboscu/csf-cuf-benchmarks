# Longitudinal displacement profiles of I-section beams with variable geometry and material

[Benchmark overview](../README.md) · [CSF–CUF reproducibility](CSF_CUF_reproducibility.md) · [FEM3D reproducibility](FEM3D_reproducibility.md)

## 1. Objective and benchmark definition

The longitudinal displacement profiles are investigated to assess the ability of CSF–CUF to represent the three-dimensional displacement field of an I-section beam with continuously varying elastic properties and cross-sectional geometry. The physical section is represented by three CSF polygonal domains (top flange, web and bottom flange). The transverse approximation uses scaled Maclaurin polynomials of order $N=18$ in bending and $N=21$ in torsion.

### 1.1 Geometry and material properties

Three physical configurations are considered. PC reproduces the constant-section reference problem of Carrera and Giunta [1], Tables 9 and 10, for $L/a=10$, where $a=100$ mm is the clear web height. PV introduces variation of the Young's modulus $E$ along the beam axis. TV retains the same material laws as PV and additionally introduces a linear reduction of the web height.

Let $Z$ be the longitudinal coordinate in the CSF model and let $s=Z/L$, with $L=1000$ mm and $0\leq s\leq1$.

| Model | Cross-sectional geometry | Young's modulus $E$ [MPa] | Poisson's ratio $\nu$ |
|---|---|---|---:|
| PC - Prismatic, Constant material | Constant web height: 100 mm | 71,700 in all three domains | 0.3 |
| PV - Prismatic, Variable material | Constant web height: 100 mm | Varies along the axis according to the three laws below | 0.3 |
| TV - Tapered, Variable material | Web height decreases linearly from 100 to 70 mm | Same three laws as PV | 0.3 |

The flange width is $200/3$ mm (approximately 66.667 mm), the flange thickness is 25 mm and the web thickness is 25 mm in all three models. These dimensions remain constant along the beam in TV as well as in PC and PV.

The clear web height $h_w(s)$ and the overall cross-sectional height $H(s)$ are:

| Model | Clear web height $h_w(s)$ [mm] | Overall height $H(s)=h_w(s)+50$ [mm] |
|---|---|---|
| PC and PV | 100 | 150 |
| TV | $100-30s$ | $150-30s$ |

The TV taper is symmetric with respect to the mid-height of the cross-section. The overall height decreases from 150 mm at $Z=0$ to 120 mm at $Z=L$.

The material is isotropic with constant Poisson's ratio $\nu=0.3$. Define $E_0=71700$ MPa. In PC, $E(s)=E_0$ in every domain. In PV and TV, the Young's modulus varies according to the following domain-specific laws:

| CSF domain | Young's modulus $E(s)$ [MPa] | $E(0)$ [MPa] | $E(0.5)$ [MPa] | $E(1)$ [MPa] |
|---|---|---:|---:|---:|
| Web | $E_0(1-0.28s^2)$ | 71,700 | 66,681 | 51,624 |
| Top flange | $E_0(1-0.4s^3)$ | 71,700 | 68,115 | 43,020 |
| Bottom flange | $E_0[1-1.2s(1-s)]$ | 71,700 | 50,190 | 71,700 |

The modulus decreases quadratically in the web and cubically in the top flange. In the bottom flange it follows a symmetric parabolic distribution with its minimum at midspan. Within each polygon, the modulus is uniform over the cross-section at a given longitudinal station. With constant Poisson's ratio, the isotropic shear modulus also varies according to $G(s)=E(s)/[2(1+\nu)]$.

The comparison PC–PV isolates the influence of the Young's modulus variation at fixed geometry. The comparison PV–TV isolates the additional influence of the web-height variation at fixed material laws.

### 1.2 Physical input and FEM3D reference

The model and problem files used for each configuration are:

| Model | CSF model | Bending problem | Torsion problem |
|---|---|---|---|
| PC | [Model](../models/double_t_PC.yaml) | [Problem](../problem/bending_PC.yaml) | [Problem](../problem/torsion_PC.yaml) |
| PV | [Model](../models/double_t_PV.yaml) | [Problem](../problem/bending_PV.yaml) | [Problem](../problem/torsion_PV.yaml) |
| TV | [Model](../models/double_t_TV.yaml) | [Problem](../problem/bending_TV.yaml) | [Problem](../problem/torsion_TV.yaml) |

The FEM3D reference is generated with eight-node hexahedral solid elements (H8) using the same CSF geometry, material laws, load and support definitions as the corresponding CSF–CUF calculation. All profiles use the FEM3D mesh with subdivisions `nx=320, nu=8, nv=8` (107,520 H8 elements, 122,943 nodes). The load definitions, transverse end supports and axial gauge are described in [CSF–CUF reproducibility, Section 2](CSF_CUF_reproducibility.md#2-loads-supports-and-numerical-input). The FEM3D mesh sensitivity and material sampling are described in [FEM3D reproducibility](FEM3D_reproducibility.md).

All plotted displacements are dimensional and expressed in mm. The conversion of the PC extrema to the dimensionless quantities of [1] is documented in [CSF–CUF reproducibility, Section 4.2](CSF_CUF_reproducibility.md#42-recover-the-published-dimensionless-displacement-quantities).

## 2. Selection of the longitudinal approximation

The PC bending and torsion analyses retain the nodal trigonometric basis (`navier_nodal`), with one longitudinal element of configured order 2, adapted to the half-wave response of the reference problem. The same approximation is first applied to PV.

The transition to Lagrange interpolation is motivated by the TV bending results. The longitudinal variation of the sectional stiffness allows the response to depart from the prescribed half-wave distribution. The nodal trigonometric approximation used here restricts this longitudinal distribution, whereas polynomial finite elements provide a larger approximation space with the same physical support conditions.

The table reports the signed differences of the global displacement extrema with respect to the TV bending FEM3D reference. These are obtained with [compare_displacement_tables.py](../compare_displacement_tables.py) using the dimensional displacement reports.

| TV bending approximation | $u_{x,\max}$ [%] | $\max \lvert u_y\rvert$ [%] | $u_{z,\max}$ [%] |
|---|---:|---:|---:|
| [Navier N18](../cases/bending_TV.yaml) | −2.277 | −6.589 | +3.933 |
| [Navier N20](../cases/bending_TV_N20.yaml) | −2.249 | −6.484 | +3.945 |
| [Lagrange N18 E2 P6](../cases/longitudinal_FE/bending_TV_N18_E2_P6.yaml) | −0.118 | −0.966 | +0.010 |

From the benchmark root, the data in the table are obtained with:

```bash
python compare_displacement_tables.py fem \
  output/TV/fem_bending/320_8_8/displacement.txt \
  output/TV/bending/displacement_eq3.txt \
  output/TV/bending_N20/displacement_eq3.txt \
  output/TV/longitudinal_FE/bending_N18_E2_P6/displacement.txt
```

Increasing the transverse order from 18 to 20 produces only a small change in the extrema. In particular, the relative difference in the transverse component $u_y$ remains above the 5% working comparison criterion. Changing the longitudinal approximation to Lagrange at the original transverse order $N=18$ reduces the differences in all three quantities.

Two uniform longitudinal finite elements of polynomial degree six (E2 P6) are adopted for TV bending and torsion. Refinement to three elements at fixed degree and transverse order changes the reported extrema by at most 0.015192% in bending and 0.008969% in torsion, below the adopted 0.1% refinement criterion. The calculations and criteria are documented in [Sections 6.1–6.3 of the CSF–CUF reproducibility document](CSF_CUF_reproducibility.md#61-tv---investigate-the-influence-of-transverse-order).

The Lagrange configuration is subsequently applied to PV, where both longitudinal approximations can be compared under identical physical conditions. Thus PC retains Navier, while PV and TV use Lagrange in the three-model comparison. The independent PV comparison includes both bases.

| Model | Bending CUF case | Torsion CUF case | Longitudinal basis |
|---|---|---|---|
| PC | [N18](../cases/bending_PC.yaml) | [N21](../cases/torsion_PC.yaml) | Navier |
| PV | [N18 E2 P6](../cases/longitudinal_FE/bending_PV_N18_E2_P6.yaml) | [N21 E2 P6](../cases/longitudinal_FE/torsion_PV_N21_E2_P6.yaml) | Lagrange |
| TV | [N18 E2 P6](../cases/longitudinal_FE/bending_TV_N18_E2_P6.yaml) | [N21 E2 P6](../cases/longitudinal_FE/torsion_TV_N21_E2_P6.yaml) | Lagrange |

The transverse Maclaurin basis and the number of physical CSF polygons are maintained in all these configurations. The basis comparison concerns the tested discretizations; the TV longitudinal refinement result applies to global extrema.

## 3. Evaluation of the displacement profiles

### 3.1 Sampling locations and displacement components

A profile is defined along the longitudinal trajectory of one geometric corner of a CSF polygon. For each of the three rectangular domains, the four corners are numbered in the local cross-sectional coordinates $(X,Y)$:

| Vertex | Cross-sectional coordinates |
|---|---|
| v0 | $(X_{\min},Y_{\min})$ |
| v1 | $(X_{\max},Y_{\min})$ |
| v2 | $(X_{\max},Y_{\max})$ |
| v3 | $(X_{\min},Y_{\max})$ |

The limits are the bounds of the individual polygon. Additional collinear points at the flange–web connections are excluded from the definition of the geometric corners. The labels `top_flange_v2`, `web_v0` and `bottom_flange_v3`, for example, identify distinct longitudinal trajectories.

Let $x_s$ be the solver longitudinal coordinate and $x_0,x_1$ its endpoints. The abscissa labelled `x/L` in the figures corresponds to the dimensionless coordinate

$$
s=\frac{x_s-x_0}{L},\qquad L=x_1-x_0.
$$

The sampled stations are $s_i=i/200$, for $i=0,\ldots,200$. At each station, the physical coordinates of a corner are taken from the corresponding longitudinal H8 edge trajectory. The FEM3D displacement and the transverse coordinates are linearly interpolated along that edge between its nodes. The CSF–CUF displacement field is evaluated at the same physical point. In TV the trajectory therefore follows the tapered geometry instead of a fixed transverse location.

The displacement components follow the convention in [1]. If $(u_x^s,u_y^s,u_z^s)$ denotes the solver displacement vector, the components plotted in the figures are

$$
u_x=-u_z^s,\qquad u_y=u_y^s,\qquad u_z=u_x^s.
$$

In this convention $u_z$ is the longitudinal displacement. Coordinates in the CSV files use the CSF convention $(X,Y,Z)=(y_s,z_s,x_s)$.

The sampling comprises 12 corner trajectories and 201 longitudinal stations, giving 2,412 samples for each displacement component and physical configuration.

### 3.2 Relative profile error

For a fixed load and model, let $u_{c,j,i}^{\mathrm{CUF}}$ and $u_{c,j,i}^{\mathrm{FEM}}$ denote the values of component $c\in\{x,y,z\}$ at trajectory $j$ and station $i$. The relative discrete $L_2$ error is

$$
e_c=100\sqrt{\frac{
\sum_{j=1}^{12}\sum_{i=0}^{200}(u_{c,j,i}^{\mathrm{CUF}}-u_{c,j,i}^{\mathrm{FEM}})^2
}{
\sum_{j=1}^{12}\sum_{i=0}^{200}(u_{c,j,i}^{\mathrm{FEM}})^2
}}.
$$

This quantity measures the discrepancy over the sampled corner profiles in percent. It is distinct from the relative difference of the global displacement extrema, which compares one extremum per component. It is a discrete sampling norm rather than a volume-integrated displacement norm.

## 4. Reproduction of the figures

Run the following commands from the benchmark root with the CSF–CUF Python environment active. From the repository root: The plotting scripts require NumPy, Matplotlib and Pillow with WebP support.

```bash
cd I-Shape_variable_geometry_material
```

Generate the required solution checkpoints following [CSF–CUF reproducibility](CSF_CUF_reproducibility.md) and [FEM3D reproducibility](FEM3D_reproducibility.md). The commands below use the saved displacement solutions directly.

The two Python scripts implement the sampling procedure of Section 3:

| Script | Comparison | Generated numerical data |
|---|---|---|
| [compare_PC_PV_TV.py](../compare_PC_PV_TV.py) | PC, PV and TV, each compared with its FEM3D reference | `vertex_profiles_PC.csv`, `vertex_profiles_PV.csv`, `vertex_profiles_TV.csv`, `vertex_profiles_PC_PV_TV.csv` |
| [compare_PV_longitudinal.py](../compare_PV_longitudinal.py) | PV Navier and Lagrange against a common FEM3D reference | `profiles.csv`, `errors.md` |

Both scripts evaluate the 12 trajectories and all three components. The option `--select` specifies the figure names to render. Numerical data and relative error calculations retain all 2,412 samples per component. Figures are generated directly in lossless WebP at 180 dpi.

### 4.1 PC–PV–TV: bending

```bash
python compare_PC_PV_TV.py bending \
  --pc-cuf output/PC/bending/bending_PC_eq3.cuf.npz \
  --pc-fem3d output/PC/fem_bending/320_8_8/solution.npz \
  --pv-cuf output/PV/longitudinal_FE/bending_N18_E2_P6/bending_PV_N18_E2_P6_eq1.cuf.npz \
  --pv-fem3d output/PV/fem_bending/320_8_8/solution.npz \
  --tv-cuf output/TV/longitudinal_FE/bending_N18_E2_P6/bending_TV_N18_E2_P6.cuf.npz \
  --tv-fem3d output/TV/fem_bending/320_8_8/solution.npz \
  --output-dir docs/figures/PC_PV_TV/bending \
  --select \
    bottom_flange_v2_ux \
    bottom_flange_v0_uy \
    top_flange_v2_uy \
    web_v0_uy \
    bottom_flange_v0_uz \
    top_flange_v2_uz
```

Solid lines represent FEM3D; dashed lines represent CSF–CUF. Colours distinguish the physical models.

| (a) Main flexural displacement, bottom flange v2 | (b) Transverse displacement, bottom flange v0 |
|---|---|
| ![Main flexural displacement, bottom flange v2](figures/PC_PV_TV/bending/bottom_flange_v2_ux.webp) | ![Transverse displacement, bottom flange v0](figures/PC_PV_TV/bending/bottom_flange_v0_uy.webp) |

| (c) Transverse displacement, top flange v2 | (d) Transverse displacement, web v0 |
|---|---|
| ![Transverse displacement, top flange v2](figures/PC_PV_TV/bending/top_flange_v2_uy.webp) | ![Transverse displacement, web v0](figures/PC_PV_TV/bending/web_v0_uy.webp) |

| (e) Longitudinal displacement, bottom flange v0 | (f) Longitudinal displacement, top flange v2 |
|---|---|
| ![Longitudinal displacement, bottom flange v0](figures/PC_PV_TV/bending/bottom_flange_v0_uz.webp) | ![Longitudinal displacement, top flange v2](figures/PC_PV_TV/bending/top_flange_v2_uz.webp) |

**Figure 1.** Selected longitudinal displacement profiles in bending. PC, PV and TV: CSF–CUF and FEM3D.

Numerical results: [PC](figures/PC_PV_TV/bending/vertex_profiles_PC.csv) · [PV](figures/PC_PV_TV/bending/vertex_profiles_PV.csv) · [TV](figures/PC_PV_TV/bending/vertex_profiles_TV.csv) · [combined profiles](figures/PC_PV_TV/bending/vertex_profiles_PC_PV_TV.csv).

### 4.2 PC–PV–TV: torsion

```bash
python compare_PC_PV_TV.py torsion \
  --pc-cuf output/PC/torsion/torsion_PC_eq3.cuf.npz \
  --pc-fem3d output/PC/fem_torsion/320_8_8/solution.npz \
  --pv-cuf output/PV/longitudinal_FE/torsion_N21_E2_P6/torsion_PV_N21_E2_P6_eq1.cuf.npz \
  --pv-fem3d output/PV/fem_torsion/320_8_8/solution.npz \
  --tv-cuf output/TV/longitudinal_FE/torsion_N21_E2_P6/torsion_TV_N21_E2_P6_eq1.cuf.npz \
  --tv-fem3d output/TV/fem_torsion/320_8_8/solution.npz \
  --output-dir docs/figures/PC_PV_TV/torsion \
  --select \
    bottom_flange_v2_ux \
    web_v1_ux \
    bottom_flange_v0_uy \
    top_flange_v2_uy \
    bottom_flange_v3_uz \
    top_flange_v0_uz
```

Solid lines represent FEM3D; dashed lines represent CSF–CUF. Colours distinguish the physical models.

| (a) Transverse displacement, bottom flange v2 | (b) Transverse displacement, web v1 |
|---|---|
| ![Transverse displacement, bottom flange v2](figures/PC_PV_TV/torsion/bottom_flange_v2_ux.webp) | ![Transverse displacement, web v1](figures/PC_PV_TV/torsion/web_v1_ux.webp) |

| (c) Transverse displacement, bottom flange v0 | (d) Transverse displacement, top flange v2 |
|---|---|
| ![Transverse displacement, bottom flange v0](figures/PC_PV_TV/torsion/bottom_flange_v0_uy.webp) | ![Transverse displacement, top flange v2](figures/PC_PV_TV/torsion/top_flange_v2_uy.webp) |

| (e) Warping displacement, bottom flange v3 | (f) Warping displacement, top flange v0 |
|---|---|
| ![Warping displacement, bottom flange v3](figures/PC_PV_TV/torsion/bottom_flange_v3_uz.webp) | ![Warping displacement, top flange v0](figures/PC_PV_TV/torsion/top_flange_v0_uz.webp) |

**Figure 2.** Selected longitudinal displacement profiles in torsion. PC, PV and TV: CSF–CUF and FEM3D.

Numerical results: [PC](figures/PC_PV_TV/torsion/vertex_profiles_PC.csv) · [PV](figures/PC_PV_TV/torsion/vertex_profiles_PV.csv) · [TV](figures/PC_PV_TV/torsion/vertex_profiles_TV.csv) · [combined profiles](figures/PC_PV_TV/torsion/vertex_profiles_PC_PV_TV.csv).

### 4.3 PV: Navier vs Lagrange: bending

The Navier solution is obtained from [the PV bending case](../cases/bending_PV.yaml) and the Lagrange solution from [N18 E2 P6](../cases/longitudinal_FE/bending_PV_N18_E2_P6.yaml). Both are compared with the FEM3D reference of the same physical problem.

```bash
python compare_PV_longitudinal.py bending \
  --output-dir docs/figures/PV_longitudinal/bending \
  --select \
    bottom_flange_v2_ux \
    bottom_flange_v0_uy \
    top_flange_v2_uy \
    web_v2_uy \
    bottom_flange_v0_uz \
    top_flange_v2_uz
```

The black solid line represents FEM3D; the blue dashed line represents Navier; the orange dash-dotted line represents Lagrange E2 P6.

| (a) Main flexural displacement, bottom flange v2 | (b) Transverse displacement, bottom flange v0 |
|---|---|
| ![Main flexural displacement, bottom flange v2](figures/PV_longitudinal/bending/bottom_flange_v2_ux.webp) | ![Transverse displacement, bottom flange v0](figures/PV_longitudinal/bending/bottom_flange_v0_uy.webp) |

| (c) Transverse displacement, top flange v2 | (d) Transverse displacement, web v2 |
|---|---|
| ![Transverse displacement, top flange v2](figures/PV_longitudinal/bending/top_flange_v2_uy.webp) | ![Transverse displacement, web v2](figures/PV_longitudinal/bending/web_v2_uy.webp) |

| (e) Longitudinal displacement, bottom flange v0 | (f) Longitudinal displacement, top flange v2 |
|---|---|
| ![Longitudinal displacement, bottom flange v0](figures/PV_longitudinal/bending/bottom_flange_v0_uz.webp) | ![Longitudinal displacement, top flange v2](figures/PV_longitudinal/bending/top_flange_v2_uz.webp) |

**Figure 3.** Selected longitudinal displacement profiles in bending. PV: Navier, Lagrange E2 P6 and FEM3D.

Numerical results: [sampled profiles](figures/PV_longitudinal/bending/profiles.csv) · [relative profile errors](figures/PV_longitudinal/bending/errors.md).

### 4.4 PV: Navier vs Lagrange: torsion

The Navier solution is obtained from [the PV torsion case](../cases/torsion_PV.yaml) and the Lagrange solution from [N21 E2 P6](../cases/longitudinal_FE/torsion_PV_N21_E2_P6.yaml). Both are compared with the FEM3D reference of the same physical problem.

```bash
python compare_PV_longitudinal.py torsion \
  --output-dir docs/figures/PV_longitudinal/torsion \
  --select \
    bottom_flange_v2_ux \
    bottom_flange_v0_uy \
    top_flange_v2_uy \
    bottom_flange_v3_uz \
    top_flange_v0_uz \
    web_v2_uz
```

The black solid line represents FEM3D; the blue dashed line represents Navier; the orange dash-dotted line represents Lagrange E2 P6.

| (a) Transverse displacement, bottom flange v2 | (b) Transverse displacement, bottom flange v0 |
|---|---|
| ![Transverse displacement, bottom flange v2](figures/PV_longitudinal/torsion/bottom_flange_v2_ux.webp) | ![Transverse displacement, bottom flange v0](figures/PV_longitudinal/torsion/bottom_flange_v0_uy.webp) |

| (c) Transverse displacement, top flange v2 | (d) Warping displacement, bottom flange v3 |
|---|---|
| ![Transverse displacement, top flange v2](figures/PV_longitudinal/torsion/top_flange_v2_uy.webp) | ![Warping displacement, bottom flange v3](figures/PV_longitudinal/torsion/bottom_flange_v3_uz.webp) |

| (e) Warping displacement, top flange v0 | (f) Warping displacement, web v2 |
|---|---|
| ![Warping displacement, top flange v0](figures/PV_longitudinal/torsion/top_flange_v0_uz.webp) | ![Warping displacement, web v2](figures/PV_longitudinal/torsion/web_v2_uz.webp) |

**Figure 4.** Selected longitudinal displacement profiles in torsion. PV: Navier, Lagrange E2 P6 and FEM3D.

Numerical results: [sampled profiles](figures/PV_longitudinal/torsion/profiles.csv) · [relative profile errors](figures/PV_longitudinal/torsion/errors.md).

### 4.5 Reproduced figure set

The commands generate six figures for each comparison and load, giving 24 WebP images:

```bash
find docs/figures -name '*.webp' -printf '%h\n' | sort | uniq -c
```

```text
      6 docs/figures/PC_PV_TV/bending
      6 docs/figures/PC_PV_TV/torsion
      6 docs/figures/PV_longitudinal/bending
      6 docs/figures/PV_longitudinal/torsion
```

## 5. Results and discussion

### 5.1 Effect of material and geometry variation

Figure 1 shows the increase of the principal flexural displacement from PC to PV and TV. Material variation increases the compliance of the prismatic beam, and the additional taper further changes the sectional stiffness. The CSF–CUF curves closely follow the FEM3D reference in all three configurations. Figure 2 illustrates the corresponding torsional transverse displacements and longitudinal warping. The effect of taper depends on the component and the trajectory; it is not a uniform increase of all displacement components.

The preceding dimensional validation yields the following signed differences in global extrema with respect to FEM3D. They are reported here to connect the profile study with [the extrema comparison](CSF_CUF_reproducibility.md#65-selected-configurations-and-dimensional-comparison).

| Model | Load | $u_x$ [%] | $u_y$ [%] | $u_z$ [%] |
|---|---|---:|---:|---:|
| PC | Bending | −0.116 | −1.103 | +0.034 |
| PV | Bending | −0.114 | −1.308 | +0.046 |
| TV | Bending | −0.118 | −0.966 | +0.010 |
| PC | Torsion | −2.141 | −2.669 | −3.865 |
| PV | Torsion | −1.979 | −2.682 | −4.050 |
| TV | Torsion | −2.280 | −2.865 | −3.990 |

Here the bending quantities are the signed maximum of $u_x$, the absolute maximum of $u_y$ and the signed maximum of $u_z$. Torsion uses the absolute maxima of $u_x$ and $u_y$ and the signed maximum of $u_z$. All reported global extrema differences are within the adopted 5% comparison criterion.

The relative discrete profile errors defined in Section 3.2, calculated from the six individual model CSV files generated in Sections 4.1 and 4.2, are:

| Model | Load | ux [%] | uy [%] | uz [%] |
|---|---|---:|---:|---:|
| PC | Bending | 0.094355 | 1.415988 | 0.101425 |
| PV | Bending | 0.087632 | 1.587579 | 0.105141 |
| TV | Bending | 0.097258 | 1.317025 | 0.109963 |
| PC | Torsion | 2.791264 | 2.828798 | 3.509148 |
| PV | Torsion | 2.793681 | 2.840937 | 3.528046 |
| TV | Torsion | 3.044613 | 3.041389 | 3.802992 |

The calculation of these six rows from the CSV files is given in [PC–PV–TV comparison, Section 5](PC_PV_TV_comparison.md#5-sampled-longitudinal-profile-accuracy). The bending errors are below 0.11% for the principal flexural and longitudinal components; the smaller transverse component has errors between 1.32% and 1.59%. Torsional profile errors range from 2.79% to 3.80%.

### 5.2 Effect of the longitudinal basis in PV

Figures 3 and 4 compare Navier and Lagrange at unchanged prismatic geometry, material laws, transverse expansion orders, loads and supports. The quantitative errors are produced by `compare_PV_longitudinal.py`:

```bash
cat docs/figures/PV_longitudinal/bending/errors.md
cat docs/figures/PV_longitudinal/torsion/errors.md
```

| Load | Component | Navier relative $L_2$ [%] | Lagrange relative $L_2$ [%] | Error reduction [%] |
|---|---|---:|---:|---:|
| Bending | ux | 1.228102 | 0.087632 | 92.86 |
| Bending | uy | 5.123662 | 1.587579 | 69.01 |
| Bending | uz | 2.055384 | 0.105141 | 94.88 |
| Torsion | ux | 4.221504 | 2.793681 | 33.82 |
| Torsion | uy | 4.227370 | 2.840937 | 32.80 |
| Torsion | uz | 6.653939 | 3.528046 | 46.98 |

The error reduction is computed as $100(1-e_c^{\mathrm{Lagrange}}/e_c^{\mathrm{Navier}})$.

In bending, Lagrange yields close agreement with the FEM3D profiles of the principal flexural and longitudinal displacements. The improvement in the transverse component is particularly visible where the stiffness variation induces a departure from the Navier half-wave distribution.

In torsion, the relative profile error decreases for all three components, with the largest reduction in longitudinal warping. Some local differences remain. In particular, the signed error of the global maximum of the longitudinal displacement changes from +0.042% (Navier) to −4.050% (Lagrange), although the sampled profile error decreases from 6.654% to 3.528%. The two observables therefore give complementary information about the displacement approximation.

## 6. Conclusions

The two-element Lagrange approximation provides a more accurate representation of the longitudinal displacement profiles for the tested variable-material model. The same longitudinal discretization yields close agreement with FEM3D for the tapered variable-material beam.

These results are obtained using three physical CSF polygons and unchanged transverse Maclaurin orders. The observed improvement is associated with the longitudinal discretization, rather than an increase in the number of physical section domains.

The evidence concerns the displacement extrema and sampled corner profiles; the longitudinal refinement check is performed for TV at fixed transverse order. A full stress-field or volume-norm convergence assessment would require separate calculations.

## Reference

[1] E. Carrera and G. Giunta, *Refined Beam Theories Based on a Unified Formulation*, International Journal of Applied Mechanics, 2(1), 117–143 (2010), Tables 9 and 10. [https://doi.org/10.1142/S1758825110000500](https://doi.org/10.1142/S1758825110000500).
