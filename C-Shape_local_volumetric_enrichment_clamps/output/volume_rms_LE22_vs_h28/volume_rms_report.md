# Volume-weighted CSF-CUF comparison against OpenSees H20 S50

## Method

The three displacement and six physical stress components are compared at identical physical points throughout the solid. Stresses are obtained by analytic differentiation of each saved displacement field followed by multiplication by the original constitutive matrix.
The common partition contains 43,920 nonoverlapping intersections of H20 bricks and the finest nested CUF partition. The original parent polynomials of every CUF model are evaluated directly without projection. Their volumes are verified against both meshes. Tensor-product Gauss integration uses 7 points per axis. The squared-error integrals are exact for the polynomial degrees of these affine cells, up to floating-point arithmetic.
RMS error = sqrt(integral(error^2 dV) / V). Relative L2 = 100 times the RMS error divided by the RMS of the FEM3D field in the same region. The vector metric uses the Euclidean norm; the tensor metric uses the Frobenius norm (shear contributions twice).
Maximum error is sampled at quadrature points; it is not a continuous extremum. No stress averaging across interfaces is applied. All fields are reported in mm or MPa.
Independent quadrature check: not requested.

## Volume RMS error

### u_x [mm]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 0.000152952 | 0.000150891 |
| A - left clamp | 5.91433e-05 | 2.80922e-05 |
| B - left intermediate | 0.000155105 | 0.000158359 |
| C - midspan | 0.000203226 | 0.00019447 |
| D - right intermediate | 0.000155105 | 0.000158359 |
| E - right clamp | 5.91433e-05 | 2.80922e-05 |

### u_y [mm]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 0.00105775 | 0.0011536 |
| A - left clamp | 0.0001559 | 7.75333e-05 |
| B - left intermediate | 0.000744357 | 0.000840759 |
| C - midspan | 0.00197679 | 0.00212774 |
| D - right intermediate | 0.000744357 | 0.000840759 |
| E - right clamp | 0.0001559 | 7.75333e-05 |

### u_z [mm]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 0.0179745 | 0.0169458 |
| A - left clamp | 0.000652683 | 0.000372214 |
| B - left intermediate | 0.0117819 | 0.0109788 |
| C - midspan | 0.03462 | 0.0327728 |
| D - right intermediate | 0.0117819 | 0.0109788 |
| E - right clamp | 0.000652683 | 0.000372214 |

### sigma_xx [MPa]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 0.828327 | 0.806292 |
| A - left clamp | 0.295202 | 0.154435 |
| B - left intermediate | 0.360382 | 0.359676 |
| C - midspan | 1.71868 | 1.68481 |
| D - right intermediate | 0.360382 | 0.359676 |
| E - right clamp | 0.295202 | 0.154435 |

### sigma_yy [MPa]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 1.15056 | 1.11357 |
| A - left clamp | 0.460686 | 0.150007 |
| B - left intermediate | 0.555219 | 0.554923 |
| C - midspan | 2.34135 | 2.29214 |
| D - right intermediate | 0.555219 | 0.554923 |
| E - right clamp | 0.460686 | 0.150007 |

### sigma_zz [MPa]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 1.96917 | 1.93856 |
| A - left clamp | 0.547926 | 0.150475 |
| B - left intermediate | 0.808603 | 0.808409 |
| C - midspan | 4.1384 | 4.09962 |
| D - right intermediate | 0.808603 | 0.808409 |
| E - right clamp | 0.547926 | 0.150475 |

### tau_yz [MPa]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 0.735983 | 0.704931 |
| A - left clamp | 0.0689601 | 0.0592931 |
| B - left intermediate | 0.33531 | 0.335539 |
| C - midspan | 1.53828 | 1.46402 |
| D - right intermediate | 0.33531 | 0.335539 |
| E - right clamp | 0.0689601 | 0.0592931 |

### tau_xz [MPa]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 0.61195 | 0.600983 |
| A - left clamp | 0.129996 | 0.0924258 |
| B - left intermediate | 0.231526 | 0.231637 |
| C - midspan | 1.30181 | 1.27922 |
| D - right intermediate | 0.231526 | 0.231637 |
| E - right clamp | 0.129996 | 0.0924258 |

### tau_xy [MPa]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 0.392342 | 0.393235 |
| A - left clamp | 0.140785 | 0.101253 |
| B - left intermediate | 0.262341 | 0.260562 |
| C - midspan | 0.737138 | 0.747823 |
| D - right intermediate | 0.262341 | 0.260562 |
| E - right clamp | 0.140785 | 0.101253 |

### displacement_vector [mm]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 0.0180062 | 0.0169857 |
| A - left clamp | 0.000673645 | 0.00038124 |
| B - left intermediate | 0.0118064 | 0.0110121 |
| C - midspan | 0.034677 | 0.0328423 |
| D - right intermediate | 0.0118064 | 0.0110121 |
| E - right clamp | 0.000673646 | 0.00038124 |

### stress_tensor [MPa]

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 2.83332 | 2.77014 |
| A - left clamp | 0.826165 | 0.337069 |
| B - left intermediate | 1.24968 | 1.24864 |
| C - midspan | 5.89668 | 5.7946 |
| D - right intermediate | 1.24968 | 1.24864 |
| E - right clamp | 0.826165 | 0.337069 |

## Relative L2 error [%]

### u_x

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 1.35837 | 1.34006 |
| A - left clamp | 1.00686 | 0.478243 |
| B - left intermediate | 1.1637 | 1.18811 |
| C - midspan | 2.49261 | 2.38522 |
| D - right intermediate | 1.1637 | 1.18811 |
| E - right clamp | 1.00686 | 0.478243 |

### u_y

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 0.969704 | 1.05757 |
| A - left clamp | 1.63155 | 0.811415 |
| B - left intermediate | 0.766228 | 0.865463 |
| C - midspan | 1.12113 | 1.20675 |
| D - right intermediate | 0.766228 | 0.865463 |
| E - right clamp | 1.63155 | 0.811415 |

### u_z

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 3.78832 | 3.57151 |
| A - left clamp | 2.83028 | 1.61406 |
| B - left intermediate | 3.69673 | 3.44475 |
| C - midspan | 3.82232 | 3.61838 |
| D - right intermediate | 3.69673 | 3.44475 |
| E - right clamp | 2.83028 | 1.61406 |

### sigma_xx

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 12.4595 | 12.128 |
| A - left clamp | 4.18711 | 2.19049 |
| B - left intermediate | 9.26893 | 9.25078 |
| C - midspan | 15.3152 | 15.0134 |
| D - right intermediate | 9.26893 | 9.25078 |
| E - right clamp | 4.18711 | 2.19049 |

### sigma_yy

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 17.1078 | 16.5578 |
| A - left clamp | 74.3315 | 24.2036 |
| B - left intermediate | 15.7525 | 15.7441 |
| C - midspan | 17.0535 | 16.695 |
| D - right intermediate | 15.7525 | 15.7441 |
| E - right clamp | 74.3315 | 24.2036 |

### sigma_zz

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 30.066 | 29.5988 |
| A - left clamp | 110.536 | 30.3561 |
| B - left intermediate | 21.8409 | 21.8356 |
| C - midspan | 31.4535 | 31.1587 |
| D - right intermediate | 21.8409 | 21.8356 |
| E - right clamp | 110.536 | 30.3561 |

### tau_yz

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 71.0759 | 68.0771 |
| A - left clamp | 111.286 | 95.6853 |
| B - left intermediate | 68.7771 | 68.8241 |
| C - midspan | 71.3798 | 67.9342 |
| D - right intermediate | 68.7771 | 68.8241 |
| E - right clamp | 111.286 | 95.6853 |

### tau_xz

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 46.5256 | 45.6918 |
| A - left clamp | 19.1475 | 13.6137 |
| B - left intermediate | 21.2007 | 21.2108 |
| C - midspan | 60.623 | 59.5709 |
| D - right intermediate | 21.2007 | 21.2108 |
| E - right clamp | 19.1475 | 13.6137 |

### tau_xy

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 9.32587 | 9.3471 |
| A - left clamp | 13.8977 | 9.99518 |
| B - left intermediate | 7.84549 | 7.79229 |
| C - midspan | 10.0381 | 10.1836 |
| D - right intermediate | 7.84549 | 7.79229 |
| E - right clamp | 13.8977 | 9.99518 |

### displacement_vector

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 3.69754 | 3.48797 |
| A - left clamp | 2.62693 | 1.48668 |
| B - left intermediate | 3.54063 | 3.30243 |
| C - midspan | 3.75792 | 3.5591 |
| D - right intermediate | 3.54063 | 3.30243 |
| E - right clamp | 2.62693 | 1.48668 |

### stress_tensor

| Region | LE22 uniform | P4 h28 |
|---|---:|---:|
| Global | 21.521 | 21.0411 |
| A - left clamp | 11.3144 | 4.61618 |
| B - left intermediate | 15.328 | 15.3153 |
| C - midspan | 23.7989 | 23.3869 |
| D - right intermediate | 15.328 | 15.3153 |
| E - right clamp | 11.3144 | 4.61618 |

## Numerical results

- [Volume metrics](volume_metrics.csv)
- [Displacement RMS](displacement_rms.webp)
- [Stress RMS](stress_rms.webp)
- [Displacement relative L2](displacement_l2.webp)
- [Stress relative L2](stress_l2.webp)
