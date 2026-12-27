# Bending — fem comparison

Reference: `output/PC/fem_bending/320_8_8/displacement.txt`

Threshold: absolute percentage difference < 5% for every component.

## Global displacement extrema [mm]

| Report | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/PC/fem_bending/320_8_8/displacement.txt` | 6.968127015e-01 | 5.280483913e-03 | 1.502046147e-01 |
| `output/PC/bending/displacement_eq3.txt` | 6.960042160e-01 | 5.222262640e-03 | 1.502563791e-01 |

## Signed error [%]

| Report | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/PC/bending/displacement_eq3.txt` | -0.116026229 | -1.102574574 | 0.034462590 |
