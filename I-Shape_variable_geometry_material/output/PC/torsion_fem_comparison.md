# Torsion - fem comparison

Reference: `output/PC/fem_torsion/320_8_8/displacement.txt`

Threshold: absolute percentage difference < 5% for every component.

## Global displacement extrema [mm]

| Report | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/PC/fem_torsion/320_8_8/displacement.txt` | 6.035189730e-03 | 1.307163832e-02 | 1.252506047e-03 |
| `output/PC/torsion/displacement_eq3.txt` | 5.905966764e-03 | 1.272279925e-02 | 1.204097897e-03 |

## Signed error [%]

| Report | \|ux\|_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/PC/torsion/displacement_eq3.txt` | -2.141158303 | -2.668671374 | -3.864903496 |
