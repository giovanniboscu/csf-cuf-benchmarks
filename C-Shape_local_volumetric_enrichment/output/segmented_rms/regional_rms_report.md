# C-section benchmark - regional RMS comparison

## Method and coverage

Reference: FEM3D H20 S50. Models: CUF LE22 and CUF L150-L100.

The comparison integrates the supplied longitudinal line profiles, in metres, with displacement in mm and axial stress in MPa. Integration is exact for the piecewise-linear reconstruction of those CSV profiles; this is a line-profile norm, not a volume norm.

For each region $[a,b]$, define $e=f_{CUF}-f_{FEM3D}$:

$$\mathrm{RMS}(e)=\sqrt{\frac{\int_a^b e^2\,dx}{b-a}},\qquad E_{L^2}=100\sqrt{\frac{\int_a^b e^2\,dx}{\int_a^b f_{FEM3D}^2\,dx}}.$$

The reduction is 100 × (LE22 RMS − enriched RMS) / LE22 RMS. Positive values indicate improvement, negative values indicate an increase in error. Within the same region and field the percentage reduction in RMS equals the reduction in relative L2, since their denominators are shared.

Common integration grid: 1220 points, including region boundaries. Stress interpolation uses the right-hand trace of the left endpoint and the left-hand trace of the right endpoint of each original interval. No interpolation across stress jumps and no extrapolation are used.

The five elementary segments partition the span. L150 and the peak window overlap those segments and are reported separately; they must not be added to the global integral.

## Displacement - RMS [mm]

| Region | x start [m] | x end [m] | LE22 RMS | L150-L100 RMS | LE22 L2 [%] | L150-L100 L2 [%] | RMS reduction [%] |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full span | 0.000 | 1.000 | 0.047563 | 0.046275 | 3.319 | 3.229 | 2.708 |
| Left outer region | 0.000 | 0.425 | 0.032664 | 0.031996 | 3.562 | 3.489 | 2.046 |
| Left flange-only transition | 0.425 | 0.450 | 0.086455 | 0.084075 | 3.352 | 3.260 | 2.754 |
| Combined flange, web and corner support | 0.450 | 0.550 | 0.099078 | 0.095803 | 3.123 | 3.020 | 3.306 |
| Right flange-only transition | 0.550 | 0.575 | 0.086455 | 0.084075 | 3.352 | 3.260 | 2.754 |
| Right outer region | 0.575 | 1.000 | 0.032664 | 0.031996 | 3.562 | 3.489 | 2.046 |
| Full flange enrichment support | 0.425 | 0.575 | 0.095057 | 0.092059 | 3.182 | 3.081 | 3.153 |
| Central peak window | 0.475 | 0.525 | 0.102538 | 0.098968 | 3.073 | 2.966 | 3.482 |

## Axial stress - RMS [MPa]

| Region | x start [m] | x end [m] | LE22 RMS | L150-L100 RMS | LE22 L2 [%] | L150-L100 L2 [%] | RMS reduction [%] |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full span | 0.000 | 1.000 | 2.253253 | 2.253918 | 7.700 | 7.703 | -0.029 |
| Left outer region | 0.000 | 0.425 | 0.481701 | 0.481502 | 4.924 | 4.922 | 0.041 |
| Left flange-only transition | 0.425 | 0.450 | 0.694329 | 0.512533 | 7.245 | 5.348 | 26.183 |
| Combined flange, web and corner support | 0.450 | 0.550 | 6.967775 | 6.977905 | 7.939 | 7.951 | -0.145 |
| Right flange-only transition | 0.550 | 0.575 | 0.694331 | 0.512534 | 7.245 | 5.348 | 26.183 |
| Right outer region | 0.575 | 1.000 | 0.483717 | 0.483519 | 4.943 | 4.941 | 0.041 |
| Full flange enrichment support | 0.425 | 0.575 | 5.703270 | 5.705115 | 7.935 | 7.938 | -0.032 |
| Central peak window | 0.475 | 0.525 | 9.808069 | 9.814921 | 8.213 | 8.219 | -0.070 |

## Numerical outputs and reproducibility

- [Full regional metrics](regional_metrics.csv)
- [Paired improvements](regional_improvements.csv)

![Regional RMS comparison](regional_rms_comparison.webp)

Disjoint-segment squared-error and reference integrals: **PASS** (reconstructed global integrals agree to floating-point tolerance).

| Input | Path | SHA-256 |
|---|---|---|
| CUF LE22 | `output/fig9_cuf_profiles/LE_h1.csv` | `6db8521547fab608932342436a7e50d4e418736a4613a9cfb23252844cbf3863` |
| CUF L150-L100 | `output/fig9_cuf_profiles/LE_h1_p66_local_web1_corner_p4_L150_L100.csv` | `737dcb11e7ea6382bded6bc294c0276e645d0081726a4309c7a0fa3a430f91de` |
| FEM3D H20 S50 | `output/C_contour_graded118_t5_s50_profile.csv` | `76d1e3017ddca4415dabf2ad07c9fde0f30626c170d2725eefa111e405915f90` |
