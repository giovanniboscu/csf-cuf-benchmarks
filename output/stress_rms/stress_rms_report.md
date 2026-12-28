# C-section benchmark - stress RMS comparison

## Method and coverage

Reference: FEM3D H20 S50. Models: CUF LE22 and CUF L150-L100.
Observation line: y = 0.1 m, z = 0.045 m, x in [0, 1] m.
Common grid: 815 points, including all longitudinal element faces and region boundaries.

CSF solver axes are used (x longitudinal); both stress recovery paths use Voigt order xx, yy, zz, yz, xz, xy. H20 stresses are recovered directly from displacement derivatives and the stored constitutive matrices. CUF stresses are recovered from the saved continuous displacement field and the CSF constitutive law. Both traces are retained at longitudinal faces.

The comparison integrates the squared difference of piecewise-linear one-sided line profiles. Principal stresses are eigenvalues ordered algebraically at each sample; von Mises is evaluated before scalar interpolation. The tensor Frobenius metric integrates the squared tensor difference, weighting each physical shear component twice. These are line-profile norms, not volume norms.

Positive reduction means lower RMS error; negative reduction means higher RMS error. Relative L2 is undefined for a zero reference norm. The reference RMS is included because a small physical stress can make a relative percentage large.

The five elementary segments are disjoint; the L150 and peak rows are overlapping diagnostic windows. Sum squared integrals, not RMS values.

## Sampling check

Base uniform samples: 401; refined uniform samples: 801. Both grids also include all mesh faces and segment boundaries.
The reported metrics use the refined grid. Sampling sensitivity is available in [sampling_sensitivity.csv](sampling_sensitivity.csv).

The sampling check measures line-profile reconstruction sensitivity, not mesh refinement.

| Field | LE22 global RMS change [%] | L150-L100 global RMS change [%] |
|---|---:|---:|
| sigma_xx | 0.382 | 0.163 |
| sigma_xy | 0.005 | 0.011 |
| sigma_xz | 0.288 | 0.299 |
| sigma_yy | 3.058 | 0.677 |
| sigma_zz | 6.368 | 0.389 |
| sigma_yz | 0.113 | 0.060 |
| sigma_1 | 0.012 | 0.005 |
| sigma_2 | 1.639 | 0.259 |
| sigma_3 | 0.110 | 0.100 |
| von_mises | 0.021 | 0.020 |
| tensor_frobenius | 0.225 | 0.205 |

## Global and regional results

### Global overview

| Field | LE22 RMS [MPa] | L150-L100 RMS [MPa] | Reduction [%] |
|---|---:|---:|---:|
| sigma_xx | 2.264378 | 2.206966 | 2.535 |
| sigma_xy | 5.553971 | 5.511147 | 0.771 |
| sigma_xz | 6.744882 | 6.784834 | -0.592 |
| sigma_yy | 1.004124 | 2.165100 | -115.621 |
| sigma_zz | 0.954765 | 4.321751 | -352.651 |
| sigma_yz | 1.631352 | 1.752511 | -7.427 |
| sigma_1 | 6.342126 | 6.854947 | -8.086 |
| sigma_2 | 1.671573 | 4.918064 | -194.218 |
| sigma_3 | 7.152005 | 6.486219 | 9.309 |
| von_mises | 10.900364 | 10.779216 | 1.111 |
| tensor_frobenius | 12.847176 | 13.681809 | -6.497 |

### sigma xx - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 29.259105 | 2.264378 | 2.206966 | 7.739 | 7.543 | 2.535 |
| Outer left (0.000–0.425) | 9.781047 | 0.471029 | 0.470867 | 4.816 | 4.814 | 0.034 |
| Transition left (0.425–0.450) | 9.584884 | 0.698620 | 0.516973 | 7.289 | 5.394 | 26.001 |
| Combined support (0.450–0.550) | 87.760082 | 7.010289 | 6.832918 | 7.988 | 7.786 | 2.530 |
| Transition right (0.550–0.575) | 9.584884 | 0.698621 | 0.516973 | 7.289 | 5.394 | 26.001 |
| Outer right (0.575–1.000) | 9.781047 | 0.471029 | 0.470867 | 4.816 | 4.814 | 0.034 |
| L150 (0.425–0.575) | 71.869173 | 5.738071 | 5.587033 | 7.984 | 7.774 | 2.632 |
| Peak window (0.475–0.525) | 119.412302 | 9.867657 | 9.609930 | 8.264 | 8.048 | 2.612 |

### sigma xy - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 7.897846 | 5.553971 | 5.511147 | 70.323 | 69.780 | 0.771 |
| Outer left (0.000–0.425) | 4.750012 | 3.436342 | 3.444654 | 72.344 | 72.519 | -0.242 |
| Transition left (0.425–0.450) | 13.581856 | 10.058330 | 10.052121 | 74.057 | 74.011 | 0.062 |
| Combined support (0.450–0.550) | 18.432150 | 12.550266 | 12.342888 | 68.089 | 66.964 | 1.652 |
| Transition right (0.550–0.575) | 13.581856 | 10.058330 | 10.052121 | 74.057 | 74.011 | 0.062 |
| Outer right (0.575–1.000) | 4.750012 | 3.436342 | 3.444654 | 72.344 | 72.519 | -0.242 |
| L150 (0.425–0.575) | 16.970122 | 11.778347 | 11.629544 | 69.406 | 68.530 | 1.263 |
| Peak window (0.475–0.525) | 20.534074 | 13.077599 | 12.801501 | 63.687 | 62.343 | 2.111 |

### sigma xz - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 2.366226 | 6.744882 | 6.784834 | 285.048 | 286.737 | -0.592 |
| Outer left (0.000–0.425) | 1.403274 | 3.582220 | 3.587176 | 255.276 | 255.629 | -0.138 |
| Transition left (0.425–0.450) | 4.013516 | 10.622204 | 10.657538 | 264.661 | 265.541 | -0.333 |
| Combined support (0.450–0.550) | 5.585525 | 17.013060 | 17.151432 | 304.592 | 307.069 | -0.813 |
| Transition right (0.550–0.575) | 4.013516 | 10.622204 | 10.657538 | 264.661 | 265.541 | -0.333 |
| Outer right (0.575–1.000) | 1.403274 | 3.582220 | 3.587176 | 255.276 | 255.629 | -0.138 |
| L150 (0.425–0.575) | 5.115483 | 15.184637 | 15.296256 | 296.837 | 299.019 | -0.735 |
| Peak window (0.475–0.525) | 6.293851 | 20.059972 | 20.170900 | 318.723 | 320.486 | -0.553 |

### sigma yy - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 0.689146 | 1.004124 | 2.165100 | 145.705 | 314.171 | -115.621 |
| Outer left (0.000–0.425) | 0.651870 | 0.830178 | 0.830342 | 127.353 | 127.379 | -0.020 |
| Transition left (0.425–0.450) | 0.164589 | 0.583569 | 0.618510 | 354.561 | 375.790 | -5.987 |
| Combined support (0.450–0.550) | 1.060067 | 2.013509 | 6.389432 | 189.942 | 602.738 | -217.328 |
| Transition right (0.550–0.575) | 0.164589 | 0.583569 | 0.618510 | 354.561 | 375.790 | -5.987 |
| Outer right (0.575–1.000) | 0.651870 | 0.830178 | 0.830342 | 127.353 | 127.379 | -0.020 |
| L150 (0.425–0.575) | 0.870742 | 1.678192 | 5.229156 | 192.731 | 600.540 | -211.595 |
| Peak window (0.475–0.525) | 1.479488 | 2.668517 | 8.965942 | 180.368 | 606.017 | -235.990 |

### sigma zz - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 0.541158 | 0.954765 | 4.321751 | 176.430 | 798.612 | -352.651 |
| Outer left (0.000–0.425) | 0.575452 | 0.872591 | 0.872601 | 151.636 | 151.638 | -0.001 |
| Transition left (0.425–0.450) | 0.059199 | 0.387377 | 1.215743 | 654.362 | 2053.649 | -213.840 |
| Combined support (0.450–0.550) | 0.334719 | 1.602718 | 13.400153 | 478.826 | 4003.409 | -736.089 |
| Transition right (0.550–0.575) | 0.059199 | 0.387377 | 1.215743 | 654.362 | 2053.649 | -213.840 |
| Outer right (0.575–1.000) | 0.575452 | 0.872591 | 0.872601 | 151.636 | 151.638 | -0.001 |
| L150 (0.425–0.575) | 0.275425 | 1.327588 | 10.963671 | 482.014 | 3980.631 | -725.834 |
| Peak window (0.475–0.525) | 0.457954 | 1.882359 | 18.680580 | 411.036 | 4079.137 | -892.403 |

### sigma yz - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 0.098692 | 1.631352 | 1.752511 | 1652.980 | 1775.745 | -7.427 |
| Outer left (0.000–0.425) | 0.031790 | 0.290190 | 0.290679 | 912.821 | 914.362 | -0.169 |
| Transition left (0.425–0.450) | 0.073366 | 0.754194 | 0.815273 | 1027.988 | 1111.241 | -8.099 |
| Combined support (0.450–0.550) | 0.293460 | 5.060920 | 5.446322 | 1724.570 | 1855.900 | -7.615 |
| Transition right (0.550–0.575) | 0.073366 | 0.754194 | 0.815273 | 1027.988 | 1111.241 | -8.099 |
| Outer right (0.575–1.000) | 0.031790 | 0.290190 | 0.290679 | 912.821 | 914.362 | -0.169 |
| L150 (0.425–0.575) | 0.243324 | 4.155102 | 4.471746 | 1707.640 | 1837.773 | -7.621 |
| Peak window (0.475–0.525) | 0.405498 | 7.110345 | 7.605052 | 1753.484 | 1875.483 | -6.958 |

### sigma 1 - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 29.519866 | 6.342126 | 6.854947 | 21.484 | 23.221 | -8.086 |
| Outer left (0.000–0.425) | 3.715183 | 4.218022 | 4.222017 | 113.535 | 113.642 | -0.095 |
| Transition left (0.425–0.450) | 19.510155 | 12.469778 | 12.687890 | 63.914 | 65.032 | -1.749 |
| Combined support (0.450–0.550) | 91.687402 | 13.162387 | 15.423862 | 14.356 | 16.822 | -17.181 |
| Transition right (0.550–0.575) | 19.510155 | 12.469778 | 12.687890 | 63.914 | 65.032 | -1.749 |
| Outer right (0.575–1.000) | 3.715183 | 4.218022 | 4.222017 | 113.535 | 113.642 | -0.095 |
| L150 (0.425–0.575) | 75.705142 | 12.935639 | 14.569072 | 17.087 | 19.244 | -12.627 |
| Peak window (0.475–0.525) | 123.125775 | 13.406377 | 16.445610 | 10.888 | 13.357 | -22.670 |

### sigma 2 - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 0.581332 | 1.671573 | 4.918064 | 287.542 | 845.999 | -194.218 |
| Outer left (0.000–0.425) | 0.616206 | 0.805079 | 0.805167 | 130.651 | 130.665 | -0.011 |
| Transition left (0.425–0.450) | 0.094392 | 0.795124 | 1.511481 | 842.365 | 1601.284 | -90.094 |
| Combined support (0.450–0.550) | 0.384034 | 4.702782 | 15.336908 | 1224.576 | 3993.637 | -226.124 |
| Transition right (0.550–0.575) | 0.094392 | 0.795124 | 1.511481 | 842.365 | 1601.284 | -90.094 |
| Outer right (0.575–1.000) | 0.616206 | 0.805079 | 0.805167 | 130.651 | 130.665 | -0.011 |
| L150 (0.425–0.575) | 0.318263 | 3.867150 | 12.552902 | 1215.081 | 3944.195 | -224.603 |
| Peak window (0.475–0.525) | 0.521734 | 6.502635 | 21.371900 | 1246.350 | 4096.319 | -228.665 |

### sigma 3 - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 11.010412 | 7.152005 | 6.486219 | 64.957 | 58.910 | 9.309 |
| Outer left (0.000–0.425) | 11.460073 | 4.583360 | 4.600236 | 39.994 | 40.141 | -0.368 |
| Transition left (0.425–0.450) | 10.603852 | 14.157000 | 13.968378 | 133.508 | 131.729 | 1.332 |
| Combined support (0.450–0.550) | 6.303814 | 15.255830 | 11.969713 | 242.009 | 189.880 | 21.540 |
| Transition right (0.550–0.575) | 10.603852 | 14.157000 | 13.968378 | 133.508 | 131.729 | 1.332 |
| Outer right (0.575–1.000) | 11.460073 | 4.583360 | 4.600237 | 39.994 | 40.141 | -0.368 |
| L150 (0.425–0.575) | 7.998288 | 14.898561 | 12.671012 | 186.272 | 158.422 | 14.951 |
| Peak window (0.475–0.525) | 5.185972 | 15.584100 | 10.383442 | 300.505 | 200.222 | 33.372 |

### von mises - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 32.637504 | 10.900364 | 10.779216 | 33.398 | 33.027 | 1.111 |
| Outer left (0.000–0.425) | 12.957840 | 7.508173 | 7.527009 | 57.943 | 58.088 | -0.251 |
| Transition left (0.425–0.450) | 26.309187 | 22.752265 | 22.753707 | 86.480 | 86.486 | -0.006 |
| Combined support (0.450–0.550) | 94.227292 | 21.217419 | 20.529847 | 22.517 | 21.788 | 3.241 |
| Transition right (0.550–0.575) | 26.309187 | 22.752265 | 22.753707 | 86.480 | 86.486 | -0.006 |
| Outer right (0.575–1.000) | 12.957840 | 7.508173 | 7.527009 | 57.943 | 58.088 | -0.251 |
| L150 (0.425–0.575) | 78.421380 | 21.741077 | 21.296951 | 27.723 | 27.157 | 2.043 |
| Peak window (0.475–0.525) | 125.614729 | 19.670618 | 18.677502 | 15.659 | 14.869 | 5.049 |

### tensor frobenius - RMS [MPa]

| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |
|---|---:|---:|---:|---:|---:|---:|
| Full span (0.000–1.000) | 31.509245 | 12.847176 | 13.681809 | 40.773 | 43.422 | -6.497 |
| Outer left (0.000–0.425) | 12.061947 | 7.149993 | 7.162999 | 59.277 | 59.385 | -0.182 |
| Transition left (0.425–0.450) | 22.204991 | 20.739305 | 20.801771 | 93.399 | 93.681 | -0.301 |
| Combined support (0.450–0.550) | 91.897359 | 31.636998 | 34.920474 | 34.426 | 37.999 | -10.379 |
| Transition right (0.550–0.575) | 22.204991 | 20.739305 | 20.801771 | 93.399 | 93.681 | -0.301 |
| Outer right (0.575–1.000) | 12.061947 | 7.149993 | 7.162999 | 59.277 | 59.385 | -0.182 |
| L150 (0.425–0.575) | 76.121199 | 28.471729 | 30.938610 | 37.403 | 40.644 | -8.664 |
| Peak window (0.475–0.525) | 123.225593 | 36.823920 | 42.176580 | 29.883 | 34.227 | -14.536 |

## Figures

![longitudinal_stress_rms](longitudinal_stress_rms.webp)

![principal_stress_rms](principal_stress_rms.webp)

![transverse_stress_rms](transverse_stress_rms.webp)

![tensor_equivalent_rms](tensor_equivalent_rms.webp)

## Output and provenance

- [Regional metrics](stress_regional_metrics.csv)
- [Paired improvements](stress_regional_improvements.csv)
- [Sampling sensitivity](sampling_sensitivity.csv)
- [LE22 stress traces](LE22_stress_profiles.csv)
- [L150-L100 stress traces](L150_L100_stress_profiles.csv)
- [FEM3D stress traces](FEM3D_H20_S50_stress_profiles.csv)

Disjoint squared-integral additivity: **PASS**.

| Input | SHA-256 |
|---|---|
| LE_h1.cuf.npz | `87ee6bd573b6bda6e4abd50dc4b8636634957f4a2a6d39d6538525c82362a8a0` |
| LE_h1_p66_local_web1_corner_p4_L150_L100.cuf.npz | `02d83c0c6feb974dd11b664dbeca326fff4bb1662cf603f00f8114a1309d849b` |
| C_contour_graded118_t5_s50_solution.npz | `23b18a22a57770120d3e2c5ad61555a7075c834414f6e930e442566297e2819d` |
| C12_h1.yaml | `98f1c9750aaa09e984ff4bb608a3b282bc252b88d1a094610459eccb553365f8` |
