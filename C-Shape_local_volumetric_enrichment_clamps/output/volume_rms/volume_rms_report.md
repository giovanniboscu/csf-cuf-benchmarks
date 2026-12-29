# Volume-weighted CSF-CUF comparison against OpenSees H20 S50

## Method

The three displacement and six physical stress components are compared at identical physical points throughout the solid. Stresses are obtained by analytic differentiation of each saved displacement field followed by multiplication by the original constitutive matrix.
The common partition contains 43,920 nonoverlapping intersections of H20 bricks and CUF cells. Their volumes are verified against both meshes. Tensor-product Gauss integration uses 7 points per axis. The squared-error integrals are exact for the polynomial degrees of these affine cells, up to floating-point arithmetic.
RMS error = sqrt(integral(error^2 dV) / V). Relative L2 = 100 times the RMS error divided by the RMS of the FEM3D field in the same region. The vector metric uses the Euclidean norm; the tensor metric uses the Frobenius norm (shear contributions twice).
Maximum error is sampled at quadrature points; it is not a continuous extremum. No stress averaging across interfaces is applied. All fields are reported in mm or MPa.
Independent quadrature check: not requested.

## Volume RMS error

### u_x [mm]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 0.000152952 | 0.000148336 | 0.00014827 |
| A - left clamp | 5.91433e-05 | 5.9328e-05 | 5.77765e-05 |
| B - left intermediate | 0.000155105 | 0.000151763 | 0.000151845 |
| C - midspan | 0.000203226 | 0.000193394 | 0.000193419 |
| D - right intermediate | 0.000155105 | 0.000151763 | 0.000151845 |
| E - right clamp | 5.91433e-05 | 5.9328e-05 | 5.77765e-05 |

### u_y [mm]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 0.00105775 | 0.00102566 | 0.00102611 |
| A - left clamp | 0.0001559 | 0.000155895 | 0.000150194 |
| B - left intermediate | 0.000744357 | 0.000726939 | 0.000724397 |
| C - midspan | 0.00197679 | 0.00191056 | 0.00191513 |
| D - right intermediate | 0.000744357 | 0.000726939 | 0.000724397 |
| E - right clamp | 0.0001559 | 0.000155895 | 0.000150194 |

### u_z [mm]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 0.0179745 | 0.0175738 | 0.017551 |
| A - left clamp | 0.000652683 | 0.000650507 | 0.000629951 |
| B - left intermediate | 0.0117819 | 0.0116213 | 0.0115963 |
| C - midspan | 0.03462 | 0.0337434 | 0.0337101 |
| D - right intermediate | 0.0117819 | 0.0116213 | 0.0115963 |
| E - right clamp | 0.000652683 | 0.000650507 | 0.000629951 |

### sigma_xx [MPa]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 0.828327 | 0.814103 | 0.813726 |
| A - left clamp | 0.295202 | 0.295135 | 0.289911 |
| B - left intermediate | 0.360382 | 0.359946 | 0.359933 |
| C - midspan | 1.71868 | 1.68465 | 1.68465 |
| D - right intermediate | 0.360382 | 0.359946 | 0.359933 |
| E - right clamp | 0.295202 | 0.295135 | 0.289911 |

### sigma_yy [MPa]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 1.15056 | 1.1305 | 1.1299 |
| A - left clamp | 0.460686 | 0.460654 | 0.45327 |
| B - left intermediate | 0.555219 | 0.554878 | 0.554874 |
| C - midspan | 2.34135 | 2.29222 | 2.29222 |
| D - right intermediate | 0.555219 | 0.554878 | 0.554874 |
| E - right clamp | 0.460686 | 0.460654 | 0.45327 |

### sigma_zz [MPa]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 1.96917 | 1.95281 | 1.95253 |
| A - left clamp | 0.547926 | 0.547894 | 0.542864 |
| B - left intermediate | 0.808603 | 0.808373 | 0.80837 |
| C - midspan | 4.1384 | 4.0996 | 4.09961 |
| D - right intermediate | 0.808603 | 0.808373 | 0.80837 |
| E - right clamp | 0.547926 | 0.547894 | 0.542864 |

### tau_yz [MPa]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 0.735983 | 0.705123 | 0.705123 |
| A - left clamp | 0.0689601 | 0.0689585 | 0.0689106 |
| B - left intermediate | 0.33531 | 0.335547 | 0.335549 |
| C - midspan | 1.53828 | 1.46406 | 1.46406 |
| D - right intermediate | 0.33531 | 0.335547 | 0.335549 |
| E - right clamp | 0.0689601 | 0.0689585 | 0.0689106 |

### tau_xz [MPa]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 0.61195 | 0.602364 | 0.602208 |
| A - left clamp | 0.129996 | 0.129993 | 0.126361 |
| B - left intermediate | 0.231526 | 0.231605 | 0.2316 |
| C - midspan | 1.30181 | 1.27921 | 1.27921 |
| D - right intermediate | 0.231526 | 0.231605 | 0.2316 |
| E - right clamp | 0.129996 | 0.129993 | 0.126361 |

### tau_xy [MPa]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 0.392342 | 0.395832 | 0.395489 |
| A - left clamp | 0.140785 | 0.14077 | 0.135872 |
| B - left intermediate | 0.262341 | 0.260942 | 0.260942 |
| C - midspan | 0.737138 | 0.747881 | 0.747881 |
| D - right intermediate | 0.262341 | 0.260942 | 0.260942 |
| E - right clamp | 0.140785 | 0.14077 | 0.135872 |

### displacement_vector [mm]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 0.0180062 | 0.0176044 | 0.0175816 |
| A - left clamp | 0.000673645 | 0.000671552 | 0.00065018 |
| B - left intermediate | 0.0118064 | 0.011645 | 0.0116199 |
| C - midspan | 0.034677 | 0.033798 | 0.033765 |
| D - right intermediate | 0.0118064 | 0.011645 | 0.0116199 |
| E - right clamp | 0.000673646 | 0.000671552 | 0.00065018 |

### stress_tensor [MPa]

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 2.83332 | 2.79065 | 2.78993 |
| A - left clamp | 0.826165 | 0.826096 | 0.813976 |
| B - left intermediate | 1.24968 | 1.24883 | 1.24882 |
| C - midspan | 5.89668 | 5.7946 | 5.7946 |
| D - right intermediate | 1.24968 | 1.24883 | 1.24882 |
| E - right clamp | 0.826165 | 0.826096 | 0.813976 |

## Relative L2 error [%]

### u_x

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 1.35837 | 1.31737 | 1.31679 |
| A - left clamp | 1.00686 | 1.01 | 0.983591 |
| B - left intermediate | 1.1637 | 1.13863 | 1.13924 |
| C - midspan | 2.49261 | 2.37203 | 2.37233 |
| D - right intermediate | 1.1637 | 1.13863 | 1.13924 |
| E - right clamp | 1.00686 | 1.01 | 0.983591 |

### u_y

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 0.969704 | 0.940281 | 0.940699 |
| A - left clamp | 1.63155 | 1.63149 | 1.57184 |
| B - left intermediate | 0.766228 | 0.748299 | 0.745682 |
| C - midspan | 1.12113 | 1.08357 | 1.08616 |
| D - right intermediate | 0.766228 | 0.748299 | 0.745682 |
| E - right clamp | 1.63155 | 1.63149 | 1.57184 |

### u_z

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 3.78832 | 3.70388 | 3.69908 |
| A - left clamp | 2.83028 | 2.82085 | 2.73171 |
| B - left intermediate | 3.69673 | 3.64633 | 3.6385 |
| C - midspan | 3.82232 | 3.72554 | 3.72187 |
| D - right intermediate | 3.69673 | 3.64634 | 3.6385 |
| E - right clamp | 2.83028 | 2.82085 | 2.73171 |

### sigma_xx

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 12.4595 | 12.2455 | 12.2398 |
| A - left clamp | 4.18711 | 4.18616 | 4.11207 |
| B - left intermediate | 9.26893 | 9.25771 | 9.25739 |
| C - midspan | 15.3152 | 15.0119 | 15.012 |
| D - right intermediate | 9.26893 | 9.25771 | 9.25739 |
| E - right clamp | 4.18711 | 4.18616 | 4.11207 |

### sigma_yy

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 17.1078 | 16.8095 | 16.8006 |
| A - left clamp | 74.3315 | 74.3264 | 73.1349 |
| B - left intermediate | 15.7525 | 15.7428 | 15.7427 |
| C - midspan | 17.0535 | 16.6956 | 16.6956 |
| D - right intermediate | 15.7525 | 15.7428 | 15.7427 |
| E - right clamp | 74.3315 | 74.3264 | 73.1349 |

### sigma_zz

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 30.066 | 29.8163 | 29.812 |
| A - left clamp | 110.536 | 110.529 | 109.515 |
| B - left intermediate | 21.8409 | 21.8347 | 21.8346 |
| C - midspan | 31.4535 | 31.1586 | 31.1586 |
| D - right intermediate | 21.8409 | 21.8347 | 21.8346 |
| E - right clamp | 110.536 | 110.529 | 109.515 |

### tau_yz

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 71.0759 | 68.0957 | 68.0956 |
| A - left clamp | 111.286 | 111.283 | 111.206 |
| B - left intermediate | 68.7771 | 68.8259 | 68.8262 |
| C - midspan | 71.3798 | 67.9358 | 67.9357 |
| D - right intermediate | 68.7771 | 68.8259 | 68.8262 |
| E - right clamp | 111.286 | 111.283 | 111.206 |

### tau_xz

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 46.5256 | 45.7968 | 45.7849 |
| A - left clamp | 19.1475 | 19.1471 | 18.612 |
| B - left intermediate | 21.2007 | 21.2079 | 21.2074 |
| C - midspan | 60.623 | 59.5708 | 59.5708 |
| D - right intermediate | 21.2007 | 21.2079 | 21.2074 |
| E - right clamp | 19.1475 | 19.1471 | 18.612 |

### tau_xy

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 9.32587 | 9.40882 | 9.40068 |
| A - left clamp | 13.8977 | 13.8962 | 13.4126 |
| B - left intermediate | 7.84549 | 7.80364 | 7.80365 |
| C - midspan | 10.0381 | 10.1844 | 10.1844 |
| D - right intermediate | 7.84549 | 7.80364 | 7.80365 |
| E - right clamp | 13.8977 | 13.8962 | 13.4126 |

### displacement_vector

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 3.69754 | 3.61502 | 3.61035 |
| A - left clamp | 2.62693 | 2.61877 | 2.53543 |
| B - left intermediate | 3.54063 | 3.49223 | 3.48471 |
| C - midspan | 3.75792 | 3.66266 | 3.6591 |
| D - right intermediate | 3.54063 | 3.49223 | 3.48471 |
| E - right clamp | 2.62693 | 2.61877 | 2.53543 |

### stress_tensor

| Region | LE22 | L150-L100 | L150-L100 + clamps |
|---|---:|---:|---:|
| Global | 21.521 | 21.1969 | 21.1915 |
| A - left clamp | 11.3144 | 11.3134 | 11.1475 |
| B - left intermediate | 15.328 | 15.3175 | 15.3174 |
| C - midspan | 23.7989 | 23.3869 | 23.3869 |
| D - right intermediate | 15.328 | 15.3175 | 15.3174 |
| E - right clamp | 11.3144 | 11.3134 | 11.1475 |

## Numerical results

- [Volume metrics](volume_metrics.csv)
- [Displacement RMS](displacement_rms.webp)
- [Stress RMS](stress_rms.webp)
- [Displacement relative L2](displacement_l2.webp)
- [Stress relative L2](stress_l2.webp)
