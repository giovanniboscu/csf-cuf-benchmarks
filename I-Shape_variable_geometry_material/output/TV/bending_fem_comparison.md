# Bending - fem comparison

Reference: `output/TV/fem_bending/320_8_8/displacement.txt`

Threshold: absolute percentage difference < 5% for every component.

## Global displacement extrema [mm]

| Report | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/TV/fem_bending/320_8_8/displacement.txt` | 1.094585785e+00 | 8.135913688e-03 | 2.128107558e-01 |
| `output/TV/bending/displacement_eq3.txt` | 1.069662447e+00 | 7.599817344e-03 | 2.211802241e-01 |
| `output/TV/bending_N20/displacement_eq3.txt` | 1.069969215e+00 | 7.608342129e-03 | 2.212056783e-01 |
| `output/TV/longitudinal_FE/bending_N18_E2_P6/displacement.txt` | 1.093292900e+00 | 8.057293726e-03 | 2.128312845e-01 |

## Signed error [%]

| Report | ux_max | \|uy\|_max | uz_max |
|---|---:|---:|---:|
| `output/TV/bending/displacement_eq3.txt` | -2.276965254 | -6.589258005 | 3.932822036 |
| `output/TV/bending_N20/displacement_eq3.txt` | -2.248939310 | -6.484478317 | 3.944782992 |
| `output/TV/longitudinal_FE/bending_N18_E2_P6/displacement.txt` | -0.118116370 | -0.966332302 | 0.009646458 |
