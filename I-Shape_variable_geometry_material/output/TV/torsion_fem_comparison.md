# Torsion — fem comparison

Reference: `output/TV/fem_torsion/320_8_8/displacement.txt`

Threshold: absolute percentage difference < 5% for every component.

## Global displacement extrema [mm]

| Report | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/TV/fem_torsion/320_8_8/displacement.txt` | 7.540077469e-03 | 1.588045402e-02 | 1.488166377e-03 |
| `output/TV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt` | 7.368171721e-03 | 1.542539969e-02 | 1.428781210e-03 |

## Signed error [%]

| Report | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/TV/longitudinal_FE/torsion_N21_E2_P6/displacement_eq1.txt` | -2.279893658 | -2.865499497 | -3.990492456 |
