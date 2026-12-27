# FEM3D OpenSees H8: reference solution and mesh refinement

[Benchmark overview](../README.md) · [CSF–CUF model and reproducibility](CSF_CUF_reproducibility.md)

## 1. Physical model shared with CSF–CUF

The purpose of the FEM3D analysis is to obtain an independent three-dimensional displacement discretization for the same physical problem solved by CSF–CUF. It uses the geometry and constitutive laws defined by CSF and the load and support definitions of the same problem YAML. There is no separate manually reconstructed physical model.

The [FEM3D driver, version 2.2.0](../fem_driver_v2_2_0.py) reads the case → problem → CSF model input chain:

| Model | CSF model | Bending case / problem | Torsion case / problem |
|---|---|---|---|
| PC | [model](../models/double_t_PC.yaml) | [case](../cases/bending_PC.yaml) / [problem](../problem/bending_PC.yaml) | [case](../cases/torsion_PC.yaml) / [problem](../problem/torsion_PC.yaml) |
| PV | [model](../models/double_t_PV.yaml) | [case](../cases/bending_PV.yaml) / [problem](../problem/bending_PV.yaml) | [case](../cases/torsion_PV.yaml) / [problem](../problem/torsion_PV.yaml) |
| TV | [model](../models/double_t_TV.yaml) | [case](../cases/bending_TV.yaml) / [problem](../problem/bending_TV.yaml) | [case](../cases/torsion_TV.yaml) / [problem](../problem/torsion_TV.yaml) |

See the companion [physical model definitions](CSF_CUF_reproducibility.md#1-purpose-and-physical-models), [material laws](CSF_CUF_reproducibility.md#material-laws-pv-and-tv) and [loads and supports](CSF_CUF_reproducibility.md#2-loads-supports-and-numerical-input).

The FEM3D driver creates conforming quadrilateral subdivisions of the three CSF domains and extrudes them into eight-node hexahedral elements (H8). It checks positive element Jacobians. For each element the CSF constitutive matrix is evaluated at its volume centroid and used throughout that element. Continuous material variation is therefore approximated piecewise in FEM3D.

The physical load and support conditions are supplied by the problem adapters. The driver integrates equivalent nodal loads, applies the transverse end supports and enforces the axial gauge. It uses a temporary axial anchor to remove the rigid translation, followed by a uniform axial displacement shift to impose the gauge. This is not an end clamp.

The CUF basis and its order in the case file do not determine the H8 mesh. The FEM3D numerical subdivisions are controlled by `--nx` along the beam and `--nu`, `--nv` in the transverse subdivisions. Geometric and constitutive definitions are shared, while the numerical approximations and integration differ.

## 2. Execution and post-processing

Run from the benchmark root with the project Python environment, NumPy and OpenSeesPy available. From the repository root:

```bash
cd I-Shape_variable_geometry_material
```

The driver saves the solved mesh and nodal displacement field in `solution.npz`. The [fem_displacement_tables.py](../fem_displacement_tables.py) script reads this file and produces the dimensional TXT report.

For example, the PC bending reference is generated with:

```bash
mkdir -p output/PC/fem_bending/320_8_8
time python fem_driver_v2_2_0.py \
    cases/bending_PC.yaml \
    output/PC/fem_bending/320_8_8/solution.npz \
    --nx 320 --nu 8 --nv 8

python fem_displacement_tables.py \
    output/PC/fem_bending/320_8_8/solution.npz \
    | tee output/PC/fem_bending/320_8_8/displacement.txt
```

The global maximum table in the resulting TXT is:

```text
GLOBAL MAXIMUM DISPLACEMENTS [mm]
model                    ux_max           |uy|_max             uz_max
FEM3D           6.968127015e-01    5.280483913e-03    1.502046147e-01
```

The extrema are taken directly from the nodal displacement field. For H8 interpolation the shape functions are nonnegative in the reference element, so the component extrema occur at nodes. The same displacement component mapping and extrema definitions as CSF–CUF are used; see [displacement definitions](CSF_CUF_reproducibility.md#31-components-and-extrema).

No normalization is applied in any FEM3D report.

### PC torsion

```bash
mkdir -p output/PC/fem_torsion/320_8_8
time python fem_driver_v2_2_0.py \
    cases/torsion_PC.yaml \
    output/PC/fem_torsion/320_8_8/solution.npz \
    --nx 320 --nu 8 --nv 8

python fem_displacement_tables.py \
    output/PC/fem_torsion/320_8_8/solution.npz \
    | tee output/PC/fem_torsion/320_8_8/displacement.txt
```

PC uses the 320 × 8 × 8 reference mesh. No separate PC mesh refinement sequence is reported here.

## 3. PV and TV mesh refinement

Keep nu = nv = 8 and increase nx from 80 to 160 and then 320. This isolates refinement in the longitudinal direction. The same physical input models, load conditions and material laws are used at each mesh resolution.

| nx | nu | nv | H8 elements | Nodes | Primary displacement DOFs before constraints |
|---:|---:|---:|---:|---:|---:|
| 80 | 8 | 8 | 26880 | 31023 | 93069 |
| 160 | 8 | 8 | 53760 | 61663 | 184989 |
| 320 | 8 | 8 | 107520 | 122943 | 368829 |

The commands below generate a checkpoint, timing log and dimensional report for each of the twelve PV and TV configurations. The loop changes only the model, load and longitudinal mesh resolution.

```bash
set -o pipefail
for m in PV TV; do
  for p in bending torsion; do
    for nx in 80 160 320; do
      d=output/${m}/fem_${p}/${nx}_8_8
      mkdir -p "$d"
      { time python fem_driver_v2_2_0.py \
          cases/${p}_${m}.yaml "$d/solution.npz" \
          --nx "$nx" --nu 8 --nv 8; } 2>&1 | tee "$d/run.log" || exit 1
      python fem_displacement_tables.py "$d/solution.npz" \
          | tee "$d/displacement.txt" || exit 1
    done
  done
done
```

All twelve analyses solved in OpenSees, with three CSF domains, two CSF interface pairs and 1533 constrained DOFs reported. The integrated bending force Fz is approximately −42441.318 N for PV and −42446.093 N for TV. The difference is consistent with integration over the actual tapered surface. In torsion the net force is approximately zero and the resultant moment about the solver x axis is −42441.318 Nmm in both models.

## 4. Mesh refinement criterion and results

The three displacement quantities are taken from the numeric row of the global maximum table in each TXT report. The [compare_displacement_tables.py](../compare_displacement_tables.py) script computes the change between two successive meshes using the coarser of the two as the denominator:

```math
\Delta=100\frac{|U_{\mathrm{fine}}-U_{\mathrm{coarse}}|}{|U_{\mathrm{coarse}}|}.
```

The adopted criterion is Δ < 0.1% for each of the three displacement quantities. The comparison script prints the values and the threshold; the reader compares them. This is the adopted axial-refinement criterion, not a criterion for the complete displacement or stress field.

The following commands evaluate both refinement steps for each model and load, saving the generated Markdown tables:

```bash
for m in PV TV; do
  for p in bending torsion; do
    d=output/${m}/fem_${p}
    python compare_displacement_tables.py refinement \
      "$d/80_8_8/displacement.txt" "$d/160_8_8/displacement.txt" \
      | tee "$d/convergence_80_160.md"
    python compare_displacement_tables.py refinement \
      "$d/160_8_8/displacement.txt" "$d/320_8_8/displacement.txt" \
      | tee "$d/convergence_160_320.md"
  done
done
```

### Bending — dimensional extrema [mm]

| Model / nx | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [PV / 80](../output/PV/fem_bending/80_8_8/displacement.txt) | 8.247056085e-1 | 6.861645476e-3 | 1.844172845e-1 |
| [PV / 160](../output/PV/fem_bending/160_8_8/displacement.txt) | 8.262045781e-1 | 6.871819550e-3 | 1.847321873e-1 |
| [PV / 320](../output/PV/fem_bending/320_8_8/displacement.txt) | 8.265480527e-1 | 6.874696133e-3 | 1.848110668e-1 |
| [TV / 80](../output/TV/fem_bending/80_8_8/displacement.txt) | 1.091745087 | 8.117011748e-3 | 2.122852386e-1 |
| [TV / 160](../output/TV/fem_bending/160_8_8/displacement.txt) | 1.094000373 | 8.132125729e-3 | 2.127054788e-1 |
| [TV / 320](../output/TV/fem_bending/320_8_8/displacement.txt) | 1.094585785 | 8.135913688e-3 | 2.128107558e-1 |

| Model / refinement [%] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| PV / 80 → 160 | 0.1818 | 0.1483 | 0.1708 |
| PV / 160 → 320 | 0.0416 | 0.0419 | 0.0427 |
| TV / 80 → 160 | 0.2066 | 0.1862 | 0.1980 |
| TV / 160 → 320 | 0.0535 | 0.0466 | 0.0495 |

### Torsion — dimensional extrema [mm]

| Model / nx | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| [PV / 80](../output/PV/fem_torsion/80_8_8/displacement.txt) | 7.004840316e-3 | 1.627842476e-2 | 1.492565572e-3 |
| [PV / 160](../output/PV/fem_torsion/160_8_8/displacement.txt) | 7.011581822e-3 | 1.630264440e-2 | 1.494743400e-3 |
| [PV / 320](../output/PV/fem_torsion/320_8_8/displacement.txt) | 7.013269604e-3 | 1.630937883e-2 | 1.495289670e-3 |
| [TV / 80](../output/TV/fem_torsion/80_8_8/displacement.txt) | 7.532623155e-3 | 1.585570636e-2 | 1.485513905e-3 |
| [TV / 160](../output/TV/fem_torsion/160_8_8/displacement.txt) | 7.538577224e-3 | 1.587547413e-2 | 1.487642787e-3 |
| [TV / 320](../output/TV/fem_torsion/320_8_8/displacement.txt) | 7.540077469e-3 | 1.588045402e-2 | 1.488166377e-3 |

| Model / refinement [%] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| PV / 80 → 160 | 0.0962 | 0.1488 | 0.1459 |
| PV / 160 → 320 | 0.0241 | 0.0413 | 0.0365 |
| TV / 80 → 160 | 0.0790 | 0.1247 | 0.1433 |
| TV / 160 → 320 | 0.0199 | 0.0314 | 0.0352 |

The final 160 → 320 refinement meets the criterion for every quantity in both PV and TV. The 320 × 8 × 8 mesh is selected as the FEM3D reference. This establishes axial refinement stability at fixed transverse resolution; independent transverse and stress convergence have not been established.

## 5. Reference reports used for dimensional comparison

| Model | Bending reference TXT | Torsion reference TXT |
|---|---|---|
| PC | [320 × 8 × 8](../output/PC/fem_bending/320_8_8/displacement.txt) | [320 × 8 × 8](../output/PC/fem_torsion/320_8_8/displacement.txt) |
| PV | [320 × 8 × 8](../output/PV/fem_bending/320_8_8/displacement.txt) | [320 × 8 × 8](../output/PV/fem_torsion/320_8_8/displacement.txt) |
| TV | [320 × 8 × 8](../output/TV/fem_bending/320_8_8/displacement.txt) | [320 × 8 × 8](../output/TV/fem_torsion/320_8_8/displacement.txt) |

The two PC reference results are:

| PC bending [mm] | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| FEM3D | 6.968127015e-01 | 5.280483913e-03 | 1.502046147e-01 |

| PC torsion [mm] | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| FEM3D | 6.035189730e-03 | 1.307163832e-02 | 1.252506047e-03 |

All six reference reports are read directly by the comparison commands in [CSF_CUF_reproducibility.md](CSF_CUF_reproducibility.md). No normalized output is required, including for PC.

## 6. Execution times

The following times are in seconds, measured with shell `time`. The FEM3D solve includes the driver operations and saved solution; the separate TXT post-processing command is not included in the shell timing.

| Model / load | nx | Real | User | Sys |
|---|---:|---:|---:|---:|
| PC bending | 320 | 775.477 | 769.226 | 9.837 |
| PC torsion | 320 | 774.139 | 768.147 | 9.671 |
| PV bending | 80 | 128.404 | 130.979 | 1.561 |
| PV bending | 160 | 295.190 | 295.543 | 3.880 |
| PV bending | 320 | 769.079 | 763.034 | 10.240 |
| PV torsion | 80 | 129.590 | 132.168 | 1.662 |
| PV torsion | 160 | 294.669 | 295.708 | 3.181 |
| PV torsion | 320 | 752.496 | 747.563 | 9.164 |
| TV bending | 80 | 125.552 | 128.404 | 1.391 |
| TV bending | 160 | 301.856 | 302.915 | 3.180 |
| TV bending | 320 | 782.448 | 777.199 | 9.454 |
| TV torsion | 80 | 164.750 | 167.361 | 1.631 |
| TV torsion | 160 | 426.328 | 426.629 | 3.921 |
| TV torsion | 320 | 985.202 | 976.459 | 12.898 |


The selected CSF–CUF and FEM3D wall times and their ratios are presented in the companion [timing section](CSF_CUF_reproducibility.md#7-timing-and-numerical-diagnostics). Record hardware, thread settings, software versions and solver configuration for controlled performance measurements.
