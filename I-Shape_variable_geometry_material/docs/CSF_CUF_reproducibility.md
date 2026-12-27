# CSF–CUF I-section: variable geometry and material

[Benchmark overview](../README.md) · [FEM3D model and reproducibility](FEM3D_reproducibility.md) · [Displacement profiles](Displacement_profiles.md)

## 1. Purpose and physical models

This study investigates the accuracy of the CSF–CUF displacement solution when the geometry and the elastic properties of an I-section beam vary along its axis. It uses three polygonal domains throughout: one for each flange and one for the web. The transverse displacement approximation is a scaled Maclaurin expansion. The longitudinal approximation is selected by comparing numerical results obtained with different basis functions and discretizations.

The starting point is the constant-section beam studied by E. Carrera and G. Giunta (2010), *Refined Beam Theories Based on a Unified Formulation*, International Journal of Applied Mechanics, 2(1), 117–143, [DOI: 10.1142/S1758825110000500](https://doi.org/10.1142/S1758825110000500), Section 6.2, Tables 9 (bending) and 10 (torsion), for the span-to-height ratio l/a = 10. The results published in those tables provide a reference for the initial validation.

The same beam is then studied with longitudinal material variation, followed by simultaneous material and geometry variation. An independent three-dimensional finite element solution (FEM3D) is obtained from the same CSF physical description for each model.

### 1.1 Model definitions

CSF describes the physical section geometry and material as functions of the longitudinal coordinate. Each CSF polygon represents a physical domain, not a longitudinal finite element.

| Model | CSF model file | Geometry | Young's modulus |
|---|---|---|---|
| PC — prismatic, constant material | [double_t_PC.yaml](../models/double_t_PC.yaml) | Constant | Constant |
| PV — prismatic, variable material | [double_t_PV.yaml](../models/double_t_PV.yaml) | Identical to PC | Variable along the axis |
| TV — tapered, variable material | [double_t_TV.yaml](../models/double_t_TV.yaml) | Variable along the axis | Identical laws to PV |

The span L is 1000 mm. The flange width b is 200/3 mm (approximately 66.667 mm), the flange thickness and web thickness are both 25 mm, and the clear web height a is 100 mm in PC and PV. The initial geometry of TV is identical to PC; its clear web height decreases linearly to 70 mm. Thus the overall section height decreases from 150 to 120 mm, while the flange width and thickness and the web thickness are unchanged. The number of CSF domains remains three.

### Material laws (PV and TV)

The Young's modulus is initially E₀ = 71700 MPa in all three domains. In PC it remains constant. In PV and TV, define s = z/L, where z is the longitudinal coordinate in the CSF model file. These two models use the same material functions:

| Domain | Young's modulus E(s) [MPa] | s = 0 | s = 0.5 | s = 1 |
|---|---|---:|---:|---:|
| Web | 71700(1 − 0.28s²) | 71700 | 66681 | 51624 |
| Top flange | 71700(1 − 0.4s³) | 71700 | 68115 | 43020 |
| Bottom flange | 71700[1 − 1.2s(1 − s)] | 71700 | 50190 | 71700 |

The `weight_laws` entries in [double_t_PV.yaml](../models/double_t_PV.yaml) and [double_t_TV.yaml](../models/double_t_TV.yaml) specify these absolute Young's modulus values in MPa. They are not dimensionless multipliers. Both models define:

```yaml
weight_laws:
  - 'web,web:71700.0 * (1.0 - 0.28 * (z / 1000.0)**2)'
  - 'top_flange,top_flange:71700.0 * (1.0 - 0.4 * (z / 1000.0)**3)'
  - 'bottom_flange,bottom_flange:71700.0 * (1.0 - 1.2 * (z / 1000.0) * (1.0 - z / 1000.0))'
shear_weight_laws: ['iso(0.3)']
```

Poisson's ratio ν is 0.3 throughout; the shear modulus is G = E/[2(1+ν)].

The sequence PC → PV isolates material variation. The sequence PV → TV introduces geometry variation at fixed material laws.

## 2. Loads, supports and numerical input

Each physical model is subjected to two loading conditions corresponding to Figure 9 of Carrera and Giunta (2010).

- **Bending:** a surface load with a longitudinal half-wave distribution acts on the exterior surface of the bottom flange, in the negative solver z direction. Its amplitude magnitude is 1 N/mm². The [surface_halfwave_transverse_supported adapter](https://github.com/giovanniboscu/continuous-section-field/blob/3612eb8b9287d53421cbe56edcf5b749e5114030/src/csf/cuf/adapters/problem/surface_halfwave_transverse_supported.py) implements the load and supports. The TV surface traction is integrated over the actual tapered surface.
- **Torsion:** two oppositely directed line loads with a longitudinal half-wave distribution act at diagonally opposite flange corners. Their amplitude magnitude is 1 N/mm. The [torsion_halfwave_transverse_supported adapter](https://github.com/giovanniboscu/continuous-section-field/blob/3612eb8b9287d53421cbe56edcf5b749e5114030/src/csf/cuf/adapters/problem/torsion_halfwave_transverse_supported.py) implements the load and supports.

The two transverse displacements are constrained at both ends. The axial displacement is not clamped. An additional gauge sets the mean axial displacement along the centroid line to zero, removing rigid axial translation without imposing an axial support.

| Model | Bending problem | Torsion problem |
|---|---|---|
| PC | [bending_PC.yaml](../problem/bending_PC.yaml) | [torsion_PC.yaml](../problem/torsion_PC.yaml) |
| PV | [bending_PV.yaml](../problem/bending_PV.yaml) | [torsion_PV.yaml](../problem/torsion_PV.yaml) |
| TV | [bending_TV.yaml](../problem/bending_TV.yaml) | [torsion_TV.yaml](../problem/torsion_TV.yaml) |

### 2.1 Input and output of a calculation

Three distinct YAML files are involved:

1. The CSF model defines geometry and material, as described in Section 1.
2. The problem file refers to the CSF model and defines the loading and support conditions.
3. The case file refers to the problem and selects the CUF basis, its order, the longitudinal finite elements, numerical integration and the output adapter.

For example, [cases/bending_PC.yaml](../cases/bending_PC.yaml) refers to [problem/bending_PC.yaml](../problem/bending_PC.yaml), which refers to [models/double_t_PC.yaml](../models/double_t_PC.yaml).

FEM3D consumes the same input chain. The [FEM3D reference document](FEM3D_reproducibility.md) explains how the physical problem is discretized with three-dimensional H8 elements.

### 2.2 Numerical approximation

The transverse basis is `scaled_maclaurin` (scaled Maclaurin polynomials). Its order N is 18 for bending and 21 for torsion, as in the two published CUF reference rows. The order defines the transverse approximation and is independent of the number of longitudinal finite elements.

The initial longitudinal basis is `navier_nodal`, a nodal trigonometric basis, with one finite element of configured order 2. It is not identical to the analytical one-mode Navier ansatz in the article. Its longitudinal shape functions are adapted to the half-wave response of the constant-coefficient problem.

A longitudinal Lagrange basis is investigated in Section 6. In a case name, E2 P6 means two longitudinal finite elements of polynomial degree six; E3 P6 means three elements of the same degree. This change does not replace the transverse Maclaurin expansion or the physical supports.

The cases request 30 Gauss points for longitudinal integration and polygon quadrature order 6 for sectional integration; the solver may increase these orders according to the basis and the material law. PV and TV specify a maximum longitudinal material polynomial degree of three.

### 2.3 Running the cases

All commands in this document are executed from the benchmark directory, with the project Python environment active. From the repository root:

```bash
cd I-Shape_variable_geometry_material
```

Before proceeding, generate the FEM3D reference reports and solution checkpoints using [FEM3D reproducibility, Sections 2–5](FEM3D_reproducibility.md#2-execution-and-post-processing). They are the inputs to the dimensional comparisons and the subsequent profile plots.

The case files are linked at the point where they are used. The following equilibration settings correspond to the reproduced runs:

| Cases | `solver.equilibration.iterations` | Displacement TXT used | Checkpoint suffix used |
|---|---|---|---|
| PC and PV Navier; TV bending Navier N18 and N20 | `[1, 2, 3]` | `displacement_eq3.txt` | `_eq3.cuf.npz` |
| TV bending Lagrange E2 and E3 | `1` | `displacement.txt` | `.cuf.npz` |
| PV bending and torsion Lagrange E2; TV torsion Lagrange E2 and E3 | `[1]` | `displacement_eq1.txt` | `_eq1.cuf.npz` |

The scalar setting `1` produces one solution with an unsuffixed filename. The single-entry list `[1]` produces one solution in sweep mode with the suffix `_eq1`. Both perform one equilibration. Use the files produced by the current execution.

## 3. Displacements: a common representation for all models

The solution of an elastic problem is a displacement field, here expressed in mm. In this study all numerical comparisons between PC, PV and TV, and between CSF–CUF and FEM3D, use these physical displacement values.

The existing [displacement_post.py](https://github.com/giovanniboscu/continuous-section-field/blob/3612eb8b9287d53421cbe56edcf5b749e5114030/src/csf/cuf/adapters/output/displacement_post.py) module evaluates the CSF–CUF solution and writes the dimensional displacement report. Every CSF–CUF case used in this document selects this adapter through the case configuration:

```yaml
output:
  adapter: csf.cuf.adapters.output.displacement_post
```

Every case file linked below uses this output adapter.

The output directory of each case contains the saved displacement field (`.cuf.npz`) and a dimensional report named according to the settings in Section 2.3. In sweep mode, the suffix identifies the number of KKT matrix equilibration iterations used for that solution. Equilibration is a numerical scaling procedure; it does not normalize the reported displacements or modify the physical model.

### 3.1 Components and extrema

The coordinate convention in Carrera and Giunta's article is retained in the displacement reports. The solver's x coordinate is longitudinal; the paper's z coordinate is longitudinal.

```text
ux = -uz_solver
uy =  uy_solver
uz =  ux_solver
```

The coordinates of extrema printed in the reports remain in the solver coordinate system.

The three reported displacement quantities are numerical estimates of global extrema of the displacement field. CSF–CUF evaluates the solution at 201 longitudinal search stations, with a transverse extrema search at each station. FEM3D extracts component extrema from its H8 nodal solution.

| Loading | First reported quantity | Second reported quantity | Third reported quantity |
|---|---|---|---|
| Bending | `ux_max` = maximum ux | `\|uy\|_max` = maximum absolute uy | `uz_max` = maximum uz |
| Torsion | `\|ux\|_max` = maximum absolute ux | `\|uy\|_max` = maximum absolute uy | `uz_max` = maximum uz |

These definitions follow the displacement quantities investigated in Tables 9 and 10 of Carrera and Giunta (2010), but the output values are physical displacements, not normalized values.

### 3.2 Reading the reports and computing comparisons

The numeric row immediately below the heading `GLOBAL MAXIMUM DISPLACEMENTS [mm]` and its column labels contains the three values used in every displacement comparison.

The [compare_displacement_tables.py](../compare_displacement_tables.py) script reads this row directly from the TXT reports, checks their dimensional format and their component labels, and prints Markdown tables. It uses the Python standard library.

For a comparison with FEM3D, the signed difference of each extremum U is expressed as a percentage of the corresponding FEM3D extremum:

```math
\varepsilon=100\frac{U_{\mathrm{CSF-CUF}}-U_{\mathrm{FEM3D}}}{U_{\mathrm{FEM3D}}}.
```

For this study, agreement is considered satisfactory when the absolute value of this difference is less than 5% for every reported component. This is a working comparison criterion, not a tolerance prescribed by Carrera and Giunta. Its scale is motivated by the CUF-versus-FEM3D comparison in their Tables 9 and 10 for l/a = 10. In Table 9, the differences of the N18 results relative to the published FEM3D results are approximately 0.20%, 2.00% and 0.03%; in Table 10, the corresponding differences at N21 are 4.78%, 4.36% and 4.00%. These percentages are calculated as 100 times the absolute difference divided by the published FEM3D value. The 5% threshold is adopted for the present benchmark; the paper does not define it as a general acceptance criterion.

To check longitudinal discretization convergence separately, compare the extrema U₂ and U₃ from two and three longitudinal elements:

```math
\Delta=100\frac{|U_3-U_2|}{|U_2|}.
```

The adopted convergence criterion is Δ < 0.1% for each component. This criterion tests the change under longitudinal refinement at fixed transverse approximation. Neither criterion establishes convergence of stresses or the complete displacement field.

The FEM3D report paths and the commands to generate them are given in [FEM3D_reproducibility.md](FEM3D_reproducibility.md). The reference mesh is 320 × 8 × 8 (107,520 H8 elements). Its axial refinement is documented for PV and TV.

## 4. PC — validation of the constant-section model

### 4.1 Compute the dimensional solution

The [bending PC case](../cases/bending_PC.yaml) uses N18 and the [torsion PC case](../cases/torsion_PC.yaml) uses N21, both with one longitudinal Navier nodal element. Both use the dimensional displacement adapter defined in Section 3.

```bash
time csf-cuf cases/bending_PC.yaml
cat output/PC/bending/displacement_eq3.txt

time csf-cuf cases/torsion_PC.yaml
cat output/PC/torsion/displacement_eq3.txt
```

The expected global extrema in mm are:

| PC bending — report | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [CSF–CUF EQ3](../output/PC/bending/displacement_eq3.txt) | 6.960042160e-01 | 5.222262640e-03 | 1.502563791e-01 |
| [FEM3D](../output/PC/fem_bending/320_8_8/displacement.txt) | 6.968127015e-01 | 5.280483913e-03 | 1.502046147e-01 |

| PC torsion — report | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [CSF–CUF EQ3](../output/PC/torsion/displacement_eq3.txt) | 5.905966764e-03 | 1.272279925e-02 | 1.204097897e-03 |
| [FEM3D](../output/PC/fem_torsion/320_8_8/displacement.txt) | 6.035189730e-03 | 1.307163832e-02 | 1.252506047e-03 |

### 4.2 Recover the published dimensionless displacement quantities

Carrera and Giunta (2010) express the maximum displacements of the constant-section, constant-material beam in dimensionless form, so that results can be reported relative to the geometry, material stiffness and load amplitude instead of in a particular system of units. Equations (6.4) and (6.5) define the scaling for bending and torsion, respectively.

Let U be any of the displacement extrema from the PC dimensional report. Its dimensionless value is U* = U/Uref, where Uref is a reference displacement having the same unit as U.

For bending (Equation 6.4),

```math
U_{\mathrm{ref},B}=\frac{12p_0 L^4}{\pi^4 E a^3},
\qquad U^*=\frac{\pi^4 E a^3}{12p_0 L^4}U.
```

For torsion (Equation 6.5),

```math
U_{\mathrm{ref},T}=\frac{12P_0 L^4}{\pi^4 E a^3 b},
\qquad U^*=\frac{\pi^4 E a^3 b}{12P_0 L^4}U.
```

All parameters are defined by the PC model and problem files:

| Parameter | Meaning | PC value | Source |
|---|---|---:|---|
| L | Beam length | 1000 mm | [CSF model](../models/double_t_PC.yaml) |
| a | Clear web height | 100 mm | [CSF model](../models/double_t_PC.yaml) |
| b | Flange width | 200/3 mm | [CSF model](../models/double_t_PC.yaml) |
| E | Constant Young's modulus | 71700 N/mm² | [CSF model](../models/double_t_PC.yaml) |
| p₀ | Peak surface pressure magnitude, P³⁺xx in Eq. (6.4) | 1 N/mm² | [Bending problem](../problem/bending_PC.yaml) |
| P₀ | Peak line load magnitude, L⁺xx in Eq. (6.5) | 1 N/mm | [Torsion problem](../problem/torsion_PC.yaml) |

Substituting the model and load parameters into the two equations gives reference displacements of approximately 1.718156026 mm (bending) and 0.02577234039 mm (torsion). The published tables apply additional presentation multipliers to the dimensionless quantities: (10, 1000, 100) in Table 9 and (10, 10, 100) in Table 10 for l/a = 10.

For example, in the PC torsion TXT, the maximum absolute transverse displacement ux is 0.005905966764 mm. Applying Equation (6.5) and the Table 10 presentation multiplier gives

```math
10\frac{0.005905966764}{0.02577234039}=2.291591.
```

For comparison, the value obtained in the reference calculation was 2.291586 using the dedicated [carrera_post.py](https://github.com/giovanniboscu/continuous-section-field/blob/3612eb8b9287d53421cbe56edcf5b749e5114030/src/csf/cuf/adapters/output/carrera_post.py) adapter. The latter implements the normalization and presentation convention of the two published tables. It is used here solely as a reference for checking the conversion; it is not selected by any case in this study.

Convert the dimensional TXT using the following commands:

```bash
python compare_displacement_tables.py pc-paper output/PC/bending/displacement_eq3.txt
python compare_displacement_tables.py pc-paper output/PC/torsion/displacement_eq3.txt
```

The `pc-paper` mode implements the two equations with the PC parameters defined above and prints the dimensional inputs, reference displacement, dimensionless quantities and table multipliers.

**Bending — Table 9, N = 18, l/a = 10**

| Source | 10 ux* max | 1000 abs(uy*) max | 100 uz* max |
|---|---:|---:|---:|
| Conversion of dimensional TXT | 4.050879 | 3.039458 | 8.745212 |
| Reference obtained with [carrera_post](../output/PC/bending/table9_style_eq3.txt) | 4.050879 | 3.039452 | 8.745212 |
| Carrera–Giunta (2010), N18 | 4.051 | 3.040 | 8.745 |

**Torsion — Table 10, N = 21, l/a = 10**

| Source | 10 abs(ux*) max | 10 abs(uy*) max | 100 uz* max |
|---|---:|---:|---:|
| Conversion of dimensional TXT | 2.291591 | 4.936610 | 4.672055 |
| Reference obtained with [carrera_post](../output/PC/torsion/table10_style_eq3.txt) | 2.291586 | 4.936618 | 4.672079 |
| Carrera–Giunta (2010), N21 | 2.293 | 4.939 | 4.675 |

The direct conversion agrees with the recorded `carrera_post` reference values; the largest absolute difference in the displayed quantities is 0.000024. The new PC calculations reproduce the published CUF results with the following signed relative differences:

| Published reference | First component [%] | Second component [%] | Third component [%] |
|---|---:|---:|---:|
| Table 9, N18 | -0.00299 | -0.01784 | +0.00242 |
| Table 10, N21 | -0.06144 | -0.04839 | -0.06300 |

The `carrera_post` column in the script contains recorded reference values. The dimensional input is read from the newly generated TXT. The difference from the published result is computed using the unrounded converted value.

### 4.3 Why use dimensional displacements for PC, PV and TV?

Equations (6.4) and (6.5) employ the constant modulus E and section dimensions a and b of the reference beam. For PV the modulus varies along the beam and differs between domains; for TV the section geometry also varies. Applying those same equations would require selecting additional reference values that are not prescribed for these variable models.

The validation in Section 4.2 establishes that the dimensional PC report contains the results needed to recover the published quantities. The subsequent comparisons therefore use the same dimensional quantities for **all three models**, including PC. The dimensionless validation numbers are not used in the convergence, FEM3D comparison or profile calculations.

### 4.4 Compare the dimensional PC solution with FEM3D

```bash
python compare_displacement_tables.py fem \
  output/PC/fem_bending/320_8_8/displacement.txt \
  output/PC/bending/displacement_eq3.txt \
  | tee output/PC/bending_fem_comparison.md

python compare_displacement_tables.py fem \
  output/PC/fem_torsion/320_8_8/displacement.txt \
  output/PC/torsion/displacement_eq3.txt \
  | tee output/PC/torsion_fem_comparison.md
```

The script computes the signed differences according to Section 3.2 and generates the input-value and percentage tables.

The generated Markdown contains the following differences:

| PC bending — difference [%] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| Navier | -0.116 | -1.103 | +0.034 |

| PC torsion — difference [%] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| Navier | -2.141 | -2.669 | -3.865 |

Both PC calculations satisfy the dimensional comparison criterion. These results establish the starting reference for material and geometry variation.

## 5. PV — influence of material variation

The geometry and load/support definitions of PC are retained; only the Young's modulus functions change as described in Section 1. Initially the same longitudinal Navier basis is retained, allowing the material variation to be investigated without changing the numerical approximation.

### 5.1 Bending, Navier N18

- [bending_PV.yaml](../cases/bending_PV.yaml) — [dimensional report](../output/PV/bending/displacement_eq3.txt).

```bash
time csf-cuf cases/bending_PV.yaml
cat output/PV/bending/displacement_eq3.txt
```

| PV bending — dimensional report [mm] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [Navier](../output/PV/bending/displacement_eq3.txt) | 8.227142718e-1 | 6.577604687e-3 | 1.831437215e-1 |
| [FEM3D](../output/PV/fem_bending/320_8_8/displacement.txt) | 8.265480527e-1 | 6.874696133e-3 | 1.848110668e-1 |

```bash
python compare_displacement_tables.py fem \
  output/PV/fem_bending/320_8_8/displacement.txt \
  output/PV/bending/displacement_eq3.txt \
  | tee output/PV/bending_navier_fem_comparison.md
```

| PV bending — difference [%] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| Navier | -0.464 | -4.322 | -0.902 |

### 5.2 Torsion, Navier N21

- [torsion_PV.yaml](../cases/torsion_PV.yaml) — [dimensional report](../output/PV/torsion/displacement_eq3.txt).

```bash
time csf-cuf cases/torsion_PV.yaml
cat output/PV/torsion/displacement_eq3.txt
```

| PV torsion — dimensional report [mm] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [Navier](../output/PV/torsion/displacement_eq3.txt) | 6.784205265e-3 | 1.572791943e-2 | 1.495919672e-3 |
| [FEM3D](../output/PV/fem_torsion/320_8_8/displacement.txt) | 7.013269604e-3 | 1.630937883e-2 | 1.495289670e-3 |

```bash
python compare_displacement_tables.py fem \
  output/PV/fem_torsion/320_8_8/displacement.txt \
  output/PV/torsion/displacement_eq3.txt \
  | tee output/PV/torsion_navier_fem_comparison.md
```

| PV torsion — difference [%] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| Navier | -3.266 | -3.565 | +0.042 |

The three extrema satisfy the 5% comparison criterion in both PV problems. This does not establish that the prescribed longitudinal shapes reproduce the full response; the longitudinal approximation will be revisited after the TV study in Section 6.4.

## 6. Numerical results

### 6.1 TV — investigate the influence of transverse order

In TV, the geometry varies along the beam as well as the material. The initial TV bending calculation uses the same longitudinal Navier approximation as in PC and PV. In bending, the N18 result is compared with the FEM3D reference and the transverse order is then increased to N20. This isolates the influence of the transverse approximation at fixed longitudinal basis.

- [bending_TV.yaml](../cases/bending_TV.yaml) — [dimensional report](../output/TV/bending/displacement_eq3.txt).
- [bending_TV_N20.yaml](../cases/bending_TV_N20.yaml) — [dimensional report](../output/TV/bending_N20/displacement_eq3.txt).

```bash
time csf-cuf cases/bending_TV.yaml
cat output/TV/bending/displacement_eq3.txt

time csf-cuf cases/bending_TV_N20.yaml
cat output/TV/bending_N20/displacement_eq3.txt
```

| TV bending — dimensional report [mm] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [Navier N18](../output/TV/bending/displacement_eq3.txt) | 1.069662447 | 7.599817344e-3 | 2.211802241e-1 |
| [Navier N20](../output/TV/bending_N20/displacement_eq3.txt) | 1.069969215 | 7.608342129e-3 | 2.212056783e-1 |
| [FEM3D](../output/TV/fem_bending/320_8_8/displacement.txt) | 1.094585785 | 8.135913688e-3 | 2.128107558e-1 |

```bash
python compare_displacement_tables.py fem \
  output/TV/fem_bending/320_8_8/displacement.txt \
  output/TV/bending/displacement_eq3.txt \
  output/TV/bending_N20/displacement_eq3.txt \
  | tee output/TV/bending_navier_fem_comparison.md
```

| TV bending — difference [%] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| Navier N18 | -2.277 | -6.589 | +3.933 |
| Navier N20 | -2.249 | -6.484 | +3.945 |

The increase from N18 to N20 has little effect on the displacement extrema. In particular, the magnitude of the uy difference remains above 6%. Increasing the transverse order alone does not resolve the discrepancy with FEM3D.

### 6.2 TV — change the longitudinal approximation to Lagrange

For constant geometry and material, a half-wave loading is compatible with the restricted longitudinal displacement shapes used in the PC Navier solution. When the geometry and material vary along the member, the resulting displacement distribution need not follow these same shapes. The longitudinal approximation can therefore be a limiting factor even when the transverse expansion is increased.

The following cases replace the one-element nodal trigonometric basis with two degree-six Lagrange elements. The transverse order returns to N18 for bending and remains N21 for torsion. Geometry, material laws, load, physical supports and the three polygonal domains are unchanged.

The comparison is between two different longitudinal discretizations, not between basis families at equal number of degrees of freedom.

**Bending**

- [bending_TV_N18_E2_P6.yaml](../cases/longitudinal_FE/bending_TV_N18_E2_P6.yaml) — [dimensional report](../output/TV/longitudinal_FE/bending_N18_E2_P6/displacement.txt).

```bash
time csf-cuf cases/longitudinal_FE/bending_TV_N18_E2_P6.yaml
cat output/TV/longitudinal_FE/bending_N18_E2_P6/displacement.txt
```

| TV bending — dimensional report [mm] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [E2 P6](../output/TV/longitudinal_FE/bending_N18_E2_P6/displacement.txt) | 1.093292900 | 8.057293726e-3 | 2.128312845e-1 |
| [FEM3D](../output/TV/fem_bending/320_8_8/displacement.txt) | 1.094585785 | 8.135913688e-3 | 2.128107558e-1 |

```bash
python compare_displacement_tables.py fem \
  output/TV/fem_bending/320_8_8/displacement.txt \
  output/TV/bending/displacement_eq3.txt \
  output/TV/bending_N20/displacement_eq3.txt \
  output/TV/longitudinal_FE/bending_N18_E2_P6/displacement.txt \
  | tee output/TV/bending_fem_comparison.md
```

| TV bending — difference [%] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| Navier N18 | -2.277 | -6.589 | +3.933 |
| Navier N20 | -2.249 | -6.484 | +3.945 |
| E2 P6 | -0.118 | -0.966 | +0.010 |

**Torsion**

- [torsion_TV_N21_E2_P6.yaml](../cases/longitudinal_FE/torsion_TV_N21_E2_P6.yaml) — [dimensional report](../output/TV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt).

```bash
time csf-cuf cases/longitudinal_FE/torsion_TV_N21_E2_P6.yaml
cat output/TV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt
```

| TV torsion — dimensional report [mm] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [E2 P6](../output/TV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt) | 7.368171721e-3 | 1.542539969e-2 | 1.428781210e-3 |
| [FEM3D](../output/TV/fem_torsion/320_8_8/displacement.txt) | 7.540077469e-3 | 1.588045402e-2 | 1.488166377e-3 |

```bash
python compare_displacement_tables.py fem \
  output/TV/fem_torsion/320_8_8/displacement.txt \
  output/TV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt \
  | tee output/TV/torsion_fem_comparison.md
```

| TV torsion — difference [%] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| E2 P6 | -2.280 | -2.865 | -3.990 |

The two-element Lagrange solution meets the 5% criterion for all components. In bending, the improvement relative to Navier is substantially larger than that obtained by increasing the transverse order from N18 to N20. This motivates the change in longitudinal approximation.

### 6.3 TV — check longitudinal refinement

The next calculations use three longitudinal Lagrange elements of the same degree six, at the same transverse expansion order. The purpose is to establish whether two elements are sufficient for the three global displacement quantities.

The script reads the two-element report first and the three-element report second. It computes the relative change Δ defined in Section 3.2 and prints it alongside the adopted 0.1% criterion.

**Bending**

- [bending_TV_N18_E3_P6.yaml](../cases/longitudinal_FE/bending_TV_N18_E3_P6.yaml) — [dimensional report](../output/TV/longitudinal_FE/bending_N18_E3_P6/displacement.txt).

```bash
time csf-cuf cases/longitudinal_FE/bending_TV_N18_E3_P6.yaml
cat output/TV/longitudinal_FE/bending_N18_E3_P6/displacement.txt
```

| TV bending — dimensional report [mm] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [E2 P6](../output/TV/longitudinal_FE/bending_N18_E2_P6/displacement.txt) | 1.093292900 | 8.057293726e-3 | 2.128312845e-1 |
| [E3 P6](../output/TV/longitudinal_FE/bending_N18_E3_P6/displacement.txt) | 1.093304230 | 8.058517773e-3 | 2.128312659e-1 |

```bash
python compare_displacement_tables.py refinement \
  output/TV/longitudinal_FE/bending_N18_E2_P6/displacement.txt \
  output/TV/longitudinal_FE/bending_N18_E3_P6/displacement.txt \
  | tee output/TV/bending_refinement_comparison.md
```

| TV bending — difference [%] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| E3 P6 | 0.001036319 | 0.015191788 | 0.000008739 |

**Torsion**

- [torsion_TV_N21_E3_P6.yaml](../cases/longitudinal_FE/torsion_TV_N21_E3_P6.yaml) — [dimensional report](../output/TV/longitudinal_FE/torsion_N21_E3_P6/displacement_eq1.txt).

```bash
time csf-cuf cases/longitudinal_FE/torsion_TV_N21_E3_P6.yaml
cat output/TV/longitudinal_FE/torsion_N21_E3_P6/displacement_eq1.txt
```

| TV torsion — dimensional report [mm] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [E2 P6](../output/TV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt) | 7.368171721e-3 | 1.542539969e-2 | 1.428781210e-3 |
| [E3 P6](../output/TV/longitudinal_FE/torsion_N21_E3_P6/displacement_eq1.txt) | 7.368136537e-3 | 1.542533888e-2 | 1.428653069e-3 |

```bash
python compare_displacement_tables.py refinement \
  output/TV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt \
  output/TV/longitudinal_FE/torsion_N21_E3_P6/displacement_eq1.txt \
  | tee output/TV/torsion_refinement_comparison.md
```

| TV torsion — difference [%] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| E3 P6 | 0.000477513 | 0.000394220 | 0.008968553 |

The relative change is below 0.1% for every reported quantity in both problems. The E2 P6 discretization is therefore selected for TV. This result is specific to the tested longitudinal refinement and the reported extrema at fixed transverse order.

### 6.4 PV — assess the Lagrange approximation at constant geometry

To evaluate whether the more general longitudinal approximation is also beneficial when only the material varies, repeat the PV calculations with two Lagrange elements of degree six. Compare Navier and Lagrange with the same FEM3D reference.

**Bending**

- [bending_PV_N18_E2_P6.yaml](../cases/longitudinal_FE/bending_PV_N18_E2_P6.yaml) — [dimensional report](../output/PV/longitudinal_FE/bending_N18_E2_P6/displacement_eq1.txt).

```bash
time csf-cuf cases/longitudinal_FE/bending_PV_N18_E2_P6.yaml
cat output/PV/longitudinal_FE/bending_N18_E2_P6/displacement_eq1.txt
```

| PV bending — dimensional report [mm] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [Navier](../output/PV/bending/displacement_eq3.txt) | 8.227142718e-1 | 6.577604687e-3 | 1.831437215e-1 |
| [E2 P6](../output/PV/longitudinal_FE/bending_N18_E2_P6/displacement_eq1.txt) | 8.256030302e-1 | 6.784759161e-3 | 1.848961263e-1 |
| [FEM3D](../output/PV/fem_bending/320_8_8/displacement.txt) | 8.265480527e-1 | 6.874696133e-3 | 1.848110668e-1 |

```bash
python compare_displacement_tables.py fem \
  output/PV/fem_bending/320_8_8/displacement.txt \
  output/PV/bending/displacement_eq3.txt \
  output/PV/longitudinal_FE/bending_N18_E2_P6/displacement_eq1.txt \
  | tee output/PV/bending_fem_comparison.md
```

| PV bending — difference [%] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| Navier | -0.464 | -4.322 | -0.902 |
| E2 P6 | -0.114 | -1.308 | +0.046 |

**Torsion**

- [torsion_PV_N21_E2_P6.yaml](../cases/longitudinal_FE/torsion_PV_N21_E2_P6.yaml) — [dimensional report](../output/PV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt).

```bash
time csf-cuf cases/longitudinal_FE/torsion_PV_N21_E2_P6.yaml
cat output/PV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt
```

| PV torsion — dimensional report [mm] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [Navier](../output/PV/torsion/displacement_eq3.txt) | 6.784205265e-3 | 1.572791943e-2 | 1.495919672e-3 |
| [E2 P6](../output/PV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt) | 6.874492435e-3 | 1.587194726e-2 | 1.434733629e-3 |
| [FEM3D](../output/PV/fem_torsion/320_8_8/displacement.txt) | 7.013269604e-3 | 1.630937883e-2 | 1.495289670e-3 |

```bash
python compare_displacement_tables.py fem \
  output/PV/fem_torsion/320_8_8/displacement.txt \
  output/PV/torsion/displacement_eq3.txt \
  output/PV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt \
  | tee output/PV/torsion_fem_comparison.md
```

| PV torsion — difference [%] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| Navier | -3.266 | -3.565 | +0.042 |
| E2 P6 | -1.979 | -2.682 | -4.050 |

Both PV discretizations meet the global-extrema criterion. To determine which approximation better represents the spatial displacement distribution, the [PV longitudinal approximation study](PV_longitudinal_basis.md) compares their dimensional displacement profiles.

From the benchmark directory, with all three solution checkpoints available for each load, execute the two PV profile commands in [Displacement profiles, Sections 4.3–4.4](Displacement_profiles.md#43-pv-navier-vs-lagrange-bending).

The [profile comparison script](../compare_PV_longitudinal.py) loads the Navier and Lagrange CUF checkpoints and the common FEM3D checkpoint. It samples 12 polygon corner tracks at 201 longitudinal stations, giving 2412 values per displacement component. For each component c, with sample index i and FEM3D reference values rᵢ, the sampled relative L2 error is

```math
e_c=100\frac{\sqrt{\sum_i(u_{c,i}-r_{c,i})^2}}{\sqrt{\sum_i r_{c,i}^2}}.
```

The two CUF approximations are evaluated on the same tracks as FEM3D. The results are written to [bending/errors.md](figures/PV_longitudinal/bending/errors.md) and [torsion/errors.md](figures/PV_longitudinal/torsion/errors.md), together with `profiles.csv` and six selected WebP plots per load. The loader identifies the harmonic (Navier) and polynomial longitudinal displacement fields.

| PV bending — relative sampled L2 error [%] | Navier | Lagrange E2 P6 |
|---|---:|---:|
| ux | 1.228102 | 0.087632 |
| uy | 5.123662 | 1.587579 |
| uz | 2.055384 | 0.105141 |

| PV torsion — relative sampled L2 error [%] | Navier | Lagrange E2 P6 |
|---|---:|---:|
| ux | 4.221504 | 2.793681 |
| uy | 4.227370 | 2.840937 |
| uz | 6.653939 | 3.528046 |

All six profile errors decrease with Lagrange. The maximum longitudinal displacement in PV torsion is less close to FEM3D with Lagrange than with Navier, even though its sampled profile error decreases. The two-element Lagrange configuration is therefore selected for PV on the basis of the global extrema and profile comparisons together. A separate PV E2 → E3 refinement test is not part of this study; the 0.1% longitudinal refinement result applies to TV only.

### 6.5 Selected configurations and dimensional comparison

| Model | Bending case | Torsion case | Longitudinal basis | Elements × order | Report |
|---|---|---|---|---|---|
| PC | [N18](../cases/bending_PC.yaml) | [N21](../cases/torsion_PC.yaml) | Navier nodal | 1 × 2 | EQ3 for both |
| PV | [N18](../cases/longitudinal_FE/bending_PV_N18_E2_P6.yaml) | [N21](../cases/longitudinal_FE/torsion_PV_N21_E2_P6.yaml) | Lagrange | 2 × 6 | EQ1 |
| TV | [N18](../cases/longitudinal_FE/bending_TV_N18_E2_P6.yaml) | [N21](../cases/longitudinal_FE/torsion_TV_N21_E2_P6.yaml) | Lagrange | 2 × 6 | Bending: unsuffixed; torsion: EQ1 |

All selected cases use `displacement_post`. The two tables below summarize the signed percentages generated by the six dimensional FEM3D comparisons in Sections 4.4, 6.2 and 6.4.

| Bending — difference from FEM3D [%] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [PC](../output/PC/bending_fem_comparison.md) | -0.116 | -1.103 | +0.034 |
| [PV](../output/PV/bending_fem_comparison.md) | -0.114 | -1.308 | +0.046 |
| [TV](../output/TV/bending_fem_comparison.md) | -0.118 | -0.966 | +0.010 |

| Torsion — difference from FEM3D [%] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [PC](../output/PC/torsion_fem_comparison.md) | -2.141 | -2.669 | -3.865 |
| [PV](../output/PV/torsion_fem_comparison.md) | -1.979 | -2.682 | -4.050 |
| [TV](../output/TV/torsion_fem_comparison.md) | -2.280 | -2.865 | -3.990 |

Every selected case meets the 5% criterion for the three global displacement extrema. The FEM3D reference and the profile comparisons provide independent numerical comparisons beyond the initial PC validation against Carrera–Giunta.

The complete PC/PV/TV displacement profile plots are generated with the workflow in [PC_PV_TV_comparison.md](PC_PV_TV_comparison.md). These plots use the selected solution checkpoints without displacement normalization.

## 7. Timing and numerical diagnostics

The table gives the shell `time` wall times (field assembly, solve, checkpoint writing and CSF–CUF report generation) from the reproduced cases. The FEM3D wall time covers the driver and checkpoint writing; the separate FEM3D TXT post-processing is outside that measurement. The last column is FEM3D wall time divided by CSF–CUF wall time. FEM3D uses 320 × 8 × 8 in all rows.

| Model / loading | CSF–CUF [s] | FEM3D [s] | Time ratio |
|---|---:|---:|---:|
| PC bending, Navier | 54.178 | 775.477 | 14.31 |
| PC torsion, Navier | 71.681 | 774.139 | 10.80 |
| PV bending, E2 P6 | 51.915 | 769.079 | 14.81 |
| PV torsion, E2 P6 | 82.825 | 752.496 | 9.09 |
| TV bending, E2 P6 | 61.277 | 782.448 | 12.77 |
| TV torsion, E2 P6 | 84.747 | 985.202 | 11.63 |

The comparison and refinement runs use the following wall times:

| Case | Wall time [s] |
|---|---:|
| PV bending, Navier N18 | 52.498 |
| PV torsion, Navier N21 | 67.580 |
| TV bending, Navier N18 | 54.759 |
| TV bending, Navier N20 | 56.513 |
| TV bending, Lagrange N18 E3 P6 | 71.542 |
| TV torsion, Lagrange N21 E3 P6 | 108.589 |

The Lagrange E2 P6 models have 7,410 primary displacement degrees of freedom in bending and 9,867 in torsion. FEM3D has 122,943 nodes and 368,829 primary displacement degrees of freedom before constraints. These counts exclude CSF–CUF Lagrange multipliers.

The PC torsion EQ3 KKT solve reported a reciprocal condition estimate of 1.25e−17. The PV torsion E2 KKT solve emitted an ill-conditioning warning (reciprocal condition estimate 1.93e−19); TV torsion E2 and E3 emitted corresponding estimates of 8.49e−19 and 6.97e−19. The longitudinal refinement results and dimensional comparisons are reported alongside these warnings. A small algebraic residual alone does not guarantee forward accuracy.

The timing ratios characterize the observed executions. Hardware, software versions, thread counts, solver options and equilibration settings should be recorded when repeating the performance comparison. The FEM3D reference has been checked under axial refinement for PV and TV at fixed transverse resolution; independent transverse and stress convergence are not established in this benchmark.
