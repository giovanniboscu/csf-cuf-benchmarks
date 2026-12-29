# OpenSees reference profiles for Figure 9

The reference is the converged FEM3D H20 model (NX118 T5 S50) of the
C-section benchmark, computed with OpenSees. The exported profiles replace
the digitized reference curves in subsequent numerical comparisons.

See the [FEM3D manual reproducibility procedure](https://github.com/giovanniboscu/csf-cuf-benchmarks/blob/main/C-Shape_local_volumetric_enrichment/docs/FEM3D_manual_reproducibility.md)
for mesh generation, solution and field recovery.

## Export the reference CSV files

Perform  `export_opensees_reference.py` in the benchmark's `tools/` directory.
From the root of `C-Shape_local_volumetric_enrichment`, execute:

```bash
python tools/export_opensees_reference.py \
  output/C_contour_graded118_t5_s50_profile.csv \
  --out output/opensees_reference
```

Only the Python standard library is required. The source profile is the
existing field-recovered CSV at transverse coordinates `y = 0.1 m` and
`z = 0.045 m`. No additional FEM3D solution is needed.

## Output

| File | Columns | Quantity |
|---|---|---|
| `opensees_w.csv` | `x_m,w_mm` | Vertical displacement |
| `opensees_stress.csv` | `x_m,sigma_MPa` | Axial stress, left-hand element trace |

Both files retain all 1,220 original samples over the full span
0–1 m, including the element-interface coordinates.
The values are copied without interpolation, smoothing or rounding.
At an element interface the stress export uses `sigma_left_MPa`.
The original four-column profile retains both one-sided stress traces.

The files can be placed alongside the corresponding two-column ABAQUS
references in `cuf/c-shape_t9t10/Fig9/fig9/`.

## Reference values at midspan

| Quantity | OpenSees H20 S50 |
|---|---:|
| Vertical displacement | -3.430925 mm |
| Axial stress (left limit) | 248.012733 MPa |

The S60-to-S50 relative profile differences are 0.088395% for displacement
and 0.485764% for axial stress, satisfying the specified tolerances of
0.1% and 1.0%, respectively.
