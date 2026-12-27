# Bending — fem comparison

Reference: `output/PV/fem_bending/320_8_8/displacement.txt`

Threshold: absolute percentage difference < 5% for every component.

## Global displacement extrema [mm]

| Report | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/PV/fem_bending/320_8_8/displacement.txt` | 8.265480527e-01 | 6.874696133e-03 | 1.848110668e-01 |
| `output/PV/bending/displacement_eq3.txt` | 8.227142718e-01 | 6.577604687e-03 | 1.831437215e-01 |
| `output/PV/longitudinal_FE/bending_N18_E2_P6/displacement_eq1.txt` | 8.256030302e-01 | 6.784759161e-03 | 1.848961263e-01 |

## Signed error [%]

| Report | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/PV/bending/displacement_eq3.txt` | -0.463830371 | -4.321521130 | -0.902189100 |
| `output/PV/longitudinal_FE/bending_N18_E2_P6/displacement_eq1.txt` | -0.114333643 | -1.308231961 | 0.046025112 |
