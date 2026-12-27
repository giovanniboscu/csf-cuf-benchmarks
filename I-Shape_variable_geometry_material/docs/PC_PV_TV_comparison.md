# CSF–CUF I-section benchmarks: displacement accuracy and computational performance

[Benchmark overview](../README.md) · [CSF–CUF reproducibility](CSF_CUF_reproducibility.md) · [FEM3D reproducibility](FEM3D_reproducibility.md) · [PV: Navier vs Lagrange](PV_longitudinal_basis.md) · [Displacement profiles](Displacement_profiles.md)

## 1. Physical benchmark sequence

The original Carrera–Giunta (2010) I-section benchmark (L/a = 10) is extended progressively by introducing longitudinal material variation and then geometrical tapering. All configurations use exactly three physical CSF polygonal domains. The CUF transverse approximation is a scaled Maclaurin expansion, independent of the longitudinal interpolation.

![PC, PV and TV geometry, showing the three physical domains](figures/PC_PV_TV/geometry.png)

*Figure 1. Section shapes at S0 and S1 and longitudinal side elevations. The vertical scale of each elevation is expanded for clarity; colours denote physical domains, not material magnitude.*

| Case | Geometry | Young's modulus E | CSF model |
|---|---|---|---|
| PC | Prismatic | 71,700 MPa in all domains | [PC](../models/double_t_PC.yaml) |
| PV | Prismatic | Domain-specific laws along the beam axis | [PV](../models/double_t_PV.yaml) |
| TV | Symmetrically tapered | Same variation as PV | [TV](../models/double_t_TV.yaml) |

Beam length 1000 mm; flange width 66.667 mm; flange and web thickness 25 mm. In TV the clear web height decreases from 100 to 70 mm; overall depth changes from 150 to 120 mm. The three domains and Poisson ratio (0.30) remain unchanged. Let s = x/L, with x the solver longitudinal coordinate (z in the CSF YAML laws). The absolute material laws are:

- PC: E = 71.7 GPa throughout.
- PV and TV: top flange E = 71.7(1 − 0.4s³) GPa.
- PV and TV: web E = 71.7(1 − 0.28s²) GPa.
- PV and TV: bottom flange E = 71.7[1 − 1.2s(1 − s)] GPa.

![Young's modulus versus normalized longitudinal position](figures/PC_PV_TV/material_laws.png)

*Figure 2. Absolute Young's modulus laws for all three physical domains. The same laws are used in PV and TV. The model YAML defines these laws in MPa.*

The figures can be regenerated with:

```bash
python docs/figures/PC_PV_TV/generate_model_figures.py
```

## 2. Selected numerical configurations

| Case | Bending configuration | Torsion configuration |
|---|---|---|
| PC | [Navier N18](../cases/bending_PC.yaml) | [Navier N21](../cases/torsion_PC.yaml) |
| PV | [Lagrange N18 E2 P6](../cases/longitudinal_FE/bending_PV_N18_E2_P6.yaml) | [Lagrange N21 E2 P6](../cases/longitudinal_FE/torsion_PV_N21_E2_P6.yaml) |
| TV | [Lagrange N18 E2 P6](../cases/longitudinal_FE/bending_TV_N18_E2_P6.yaml) | [Lagrange N21 E2 P6](../cases/longitudinal_FE/torsion_TV_N21_E2_P6.yaml) |

N is the transverse Maclaurin order, E the number of longitudinal finite elements and P the polynomial degree. The Navier-nodal basis reproduces the original constitutive-constant half-wave benchmark with one trigonometric element. The two-element Lagrange configuration allows a more general longitudinal displacement distribution for PV and TV. See the [separate PV study](PV_longitudinal_basis.md) for a direct Navier–Lagrange comparison of the same physical problem.

All six FEM3D references use 320×8×8 mesh subdivisions, 107,520 H8 elements and 122,943 nodes (368,829 displacement DOFs before constraints). FEM3D and CSF–CUF share the same CSF geometry, material laws, load and boundary conditions, but use different numerical discretizations. The axial refinement study for PV and TV is documented separately; independent transverse FEM3D convergence is not established.

## 3. Longitudinal displacement profiles

The compared field components use the paper-axis convention: ux = −uz_solver, uy = uy_solver, uz = ux_solver. The solver longitudinal coordinate is x. All curves are dimensional in mm, including PC. No Young's-modulus normalization is applied to the plotted displacements.

Each plot contains three FEM3D curves (solid) and their three CSF–CUF counterparts (dashed), with PC blue, PV orange and TV green. The numerical comparison samples 12 corner tracks, 201 longitudinal stations and three displacement components. Six representative profiles per load are published in WebP format.

The complete [displacement profile methodology and generation procedure](Displacement_profiles.md#4-reproduction-of-the-figures) defines the selected profiles, the component and coordinate conventions, and the checkpoint inputs.

- [Bending: six profiles and generation command](Displacement_profiles.md#41-pcpvtv-bending).
- [Torsion: six profiles and generation command](Displacement_profiles.md#42-pcpvtv-torsion).

The CSV data for all 12 corner tracks are stored in [bending](figures/PC_PV_TV/bending/) and [torsion](figures/PC_PV_TV/torsion/). The plotted corner tracks sample the displacement field; they do not necessarily contain the global maximum of every component.

## 4. Global displacement extrema

Bending uses signed maximum ux, maximum absolute uy and signed maximum uz. Torsion uses maximum absolute ux and uy, and signed maximum uz. The signed difference is 100 × (CUF − FEM3D)/FEM3D. All dimensional values below are in mm.

### Bending

| Model | Method | ux | abs uy | uz |
|---|---|---:|---:|---:|
| PC | FEM3D | 0.696812702 | 0.005280484 | 0.150204615 |
| PC | CSF–CUF | 0.696004216 | 0.005222263 | 0.150256379 |
| PV | FEM3D | 0.826548053 | 0.006874696 | 0.184811067 |
| PV | CSF–CUF | 0.825603030 | 0.006784759 | 0.184896126 |
| TV | FEM3D | 1.094585785 | 0.008135914 | 0.212810756 |
| TV | CSF–CUF | 1.093292900 | 0.008057294 | 0.212831285 |

### Torsion

| Model | Method | abs ux | abs uy | uz |
|---|---|---:|---:|---:|
| PC | FEM3D | 0.006035190 | 0.013071638 | 0.001252506 |
| PC | CSF–CUF | 0.005905967 | 0.012722799 | 0.001204098 |
| PV | FEM3D | 0.007013270 | 0.016309379 | 0.001495290 |
| PV | CSF–CUF | 0.006874492 | 0.015871947 | 0.001434734 |
| TV | FEM3D | 0.007540077 | 0.015880454 | 0.001488166 |
| TV | CSF–CUF | 0.007368172 | 0.015425400 | 0.001428781 |

All values are the reported global extrema from the dimensional TXT files listed in [CSF–CUF reproducibility](CSF_CUF_reproducibility.md#65-selected-configurations-and-dimensional-comparison) and [FEM3D reproducibility](FEM3D_reproducibility.md#5-reference-reports-used-for-dimensional-comparison).

### Signed differences from FEM3D (%)

| Model | Bending ux / uy / uz | Torsion ux / uy / uz |
|---|---|---|
| PC | −0.116 / −1.103 / +0.034 | −2.141 / −2.669 / −3.865 |
| PV | −0.114 / −1.308 / +0.046 | −1.979 / −2.682 / −4.050 |
| TV | −0.118 / −0.966 / +0.010 | −2.280 / −2.865 / −3.990 |

The initial PC conversion to the dimensionless quantities published in Carrera and Giunta (2010), Tables 9 and 10, is documented in [CSF–CUF reproducibility, Section 4.2](CSF_CUF_reproducibility.md#42-recover-the-published-dimensionless-displacement-quantities).

## 5. Sampled longitudinal profile accuracy

For each component, relative L2 (%) is 100 times the Euclidean norm of the CUF/FEM sample differences divided by the Euclidean norm of the corresponding FEM samples. There are 12 × 201 = 2412 samples per component. This is a sampled corner-profile metric, not a volume-integrated field norm.

| Model | Load | ux [%] | uy [%] | uz [%] |
|---|---|---:|---:|---:|
| PC | Bending | 0.094355 | 1.415988 | 0.101425 |
| PV | Bending | 0.087632 | 1.587579 | 0.105141 |
| TV | Bending | 0.097258 | 1.317025 | 0.109963 |
| PC | Torsion | 2.791264 | 2.828798 | 3.509148 |
| PV | Torsion | 2.793681 | 2.840937 | 3.528046 |
| TV | Torsion | 3.044613 | 3.041389 | 3.802992 |

The entries are calculated from the definitive CSV files in `docs/figures/PC_PV_TV/`. The following command reproduces all six rows after generating the profiles as described in [Displacement profiles, Section 4](Displacement_profiles.md#4-reproduction-of-the-figures).

```bash
python - <<'PY'
from pathlib import Path
import csv
import numpy as np
for load in ('bending', 'torsion'):
    for model in ('PC','PV','TV'):
        p = Path('docs/figures/PC_PV_TV') / load / f'vertex_profiles_{model}.csv'
        with p.open() as f:
            rows = list(csv.DictReader(f))
        errors = []
        for c in ('ux','uy','uz'):
            u = np.array([float(r[f'cuf_{c}']) for r in rows])
            ref = np.array([float(r[f'fem3d_{c}']) for r in rows])
            den = np.linalg.norm(ref)
            errors.append(100*np.linalg.norm(u-ref)/den if den else float('nan'))
        print(load, model, *(f'{e:.6f}%' for e in errors))
PY
```

## 6. Computational performance

Measured wall times from shell `time` and primary displacement DOFs. FEM3D has 368,829 primary displacement DOFs before constraints in every row. The CUF counts exclude Lagrange multipliers.

| Model | Load | CUF primary DOFs | FEM3D wall s | CUF wall s | FEM3D / CUF |
|---|---|---:|---:|---:|---:|
| PC | Bending | 1,710 | 775.477 | 54.178 | 14.31× |
| PC | Torsion | 2,277 | 774.139 | 71.681 | 10.80× |
| PV | Bending | 7,410 | 769.079 | 51.915 | 14.81× |
| PV | Torsion | 9,867 | 752.496 | 82.825 | 9.09× |
| TV | Bending | 7,410 | 782.448 | 61.277 | 12.77× |
| TV | Torsion | 9,867 | 985.202 | 84.747 | 11.63× |

See the [timing and diagnostics section](CSF_CUF_reproducibility.md#7-timing-and-numerical-diagnostics) for the measurement scope, refinement timings and numerical conditioning.

## 7. Interpretation and scope

- The progressively variable physical models retain the same three polygonal domains and transverse expansion orders.
- The PV bending and TV bending selected configurations give very low sampled errors in the dominant flexural component and the longitudinal displacement.
- Torsion has larger discrepancies. The N21 approximation in the original literature benchmark also differs from FEM3D; direct comparison with its table is included in the companion documentation.
- The separate [PV study](PV_longitudinal_basis.md) shows that the more general longitudinal discretization improves all six sampled component/load errors, without changing geometry, material laws or transverse order.
- TV E2/E3 refinement was checked for global extrema. A corresponding PV E3 check, independent transverse FEM3D refinement and conditioning/equilibration sensitivity remain possible follow-up verifications. Small KKT residuals alone do not guarantee accurate forward solutions.
- The present results concern displacement fields. They do not establish stress-field convergence.

The central result is the separation of physical CSF representation from CUF kinematic approximation, allowing continuously varying geometry and material properties to be analysed without subdivision of the physical polygons.
