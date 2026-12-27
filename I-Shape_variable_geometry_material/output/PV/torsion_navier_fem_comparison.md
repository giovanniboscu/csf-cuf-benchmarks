# Torsion - fem comparison

Reference: `output/PV/fem_torsion/320_8_8/displacement.txt`

Threshold: absolute percentage difference < 5% for every component.

## Global displacement extrema [mm]

| Report | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/PV/fem_torsion/320_8_8/displacement.txt` | 7.013269604e-03 | 1.630937883e-02 | 1.495289670e-03 |
| `output/PV/torsion/displacement_eq3.txt` | 6.784205265e-03 | 1.572791943e-02 | 1.495919672e-03 |

## Signed error [%]

| Report | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/PV/torsion/displacement_eq3.txt` | -3.266156186 | -3.565184217 | 0.042132438 |
