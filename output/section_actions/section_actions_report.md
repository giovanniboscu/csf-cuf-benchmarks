# Internal section actions - C-section benchmark

## Definition and scope

The positive-x section traction is integrated over the complete material area. In CSF coordinates x is longitudinal, and y,z are transverse. All moments use the same geometric centroid.
Area: 0.00145 m²; centroid (y,z): (0.03525862069, 1.168321307e-18) m.

$$\mathbf F=\int_A\boldsymbol\sigma\mathbf e_x\,dA,\qquad \mathbf M=\int_A(0,y-y_c,z-z_c)\times(\boldsymbol\sigma\mathbf e_x)\,dA.$$

The force components are N,Vy,Vz (N); moment components are T,My,Mz (N m). Positive-x traction convention applies on both sides. The FEM reaction equilibrium curve is a separate statics check, derived from the stored FEM support reactions and applied point force, not from recovered stresses. It is not a CUF reaction reconstruction.
The section integral is evaluated on the original displacement-derived stress field, without stress averaging. Each longitudinal segment retains its own polynomial; one-sided limits are retained at interfaces. Four-point axial Gauss integrates the squared cubic differences exactly. Relative RMS is omitted when the FEM reference RMS is below one millionth of the applied force or force times member length; absolute RMS remains available.

## Full-span comparison with FEM3D H20 S50

| Action | Unit | FEM RMS | LE22 error RMS | L150-L100 error RMS | Reduction [%] |
|---|---|---:|---:|---:|---:|
| N | N | 14.9538 | 8.18249 | 7.65131 | 6.492 |
| Vy | N | 2.45249 | 4.66591 | 4.15822 | 10.881 |
| Vz | N | 500.238 | 22.953 | 22.8983 | 0.238 |
| T | N m | 32.3752 | 1.16742 | 1.16847 | -0.090 |
| My | N m | 72.1696 | 1.18489 | 1.1762 | 0.734 |
| Mz | N m | 0.956085 | 0.528156 | 0.496879 | 5.922 |

## Central region (0.45-0.55 m): RMS against FEM3D

| Action | Unit | LE22 | L150-L100 |
|---|---|---:|---:|
| N | N | 25.8709 | 24.1908 |
| Vy | N | 12.3654 | 10.3809 |
| Vz | N | 44.5985 | 44.5735 |
| T | N m | 3.34724 | 3.35725 |
| My | N m | 1.27394 | 1.19067 |
| Mz | N m | 1.6669 | 1.56778 |

## Full-span RMS against equilibrium from FEM support reactions

| Action | Unit | LE22 | L150-L100 | FEM3D stress-integrated |
|---|---|---:|---:|---:|
| N | N | 8.05005 | 7.50944 | 1.47382 |
| Vy | N | 4.14634 | 3.56849 | 2.45249 |
| Vz | N | 17.3353 | 17.2602 | 15.4192 |
| T | N m | 1.03991 | 1.04106 | 0.540495 |
| My | N m | 1.13056 | 1.12146 | 0.374531 |
| Mz | N m | 0.51957 | 0.487737 | 0.095545 |

## Midspan point-load jump

Expected jump = negative applied point force and its moment about the section centroid. These are one-sided displacement-derived stress resultants, not assembled nodal forces; the finite-element weak equations do not impose an exact pointwise jump on the recovered stress field.
| Action | Unit | Expected | LE22 | L150-L100 | FEM3D |
|---|---|---:|---:|---:|---:|
| N | N | -0 | 1.28851e-06 | -1.05778e-09 | -8.58677e-10 |
| Vy | N | -0 | -91.8877 | -76.9825 | -15.6295 |
| Vz | N | 1000 | 1179.47 | 1179.9 | 991.544 |
| T | N m | 64.7414 | 87.0227 | 87.0761 | 64.9485 |
| My | N m | -0 | 6.06229e-08 | 7.41238e-11 | 3.26281e-11 |
| Mz | N m | -0 | -5.47611e-08 | 2.74536e-11 | 4.67423e-10 |

## Numerical checks

Force and moment checks use separate physical units (N and N m); the table reports the largest numerical component difference in those respective SI magnitudes.
| Model | Maximum section quadrature difference | Maximum polynomial verification difference |
|---|---:|---:|
| CUF LE22 | 2.9559e-12 | 2.7356e-12 |
| CUF L150-L100 | 2.9559e-12 | 2.3981e-12 |
| FEM3D H20 S50 | 5.6934e-09 | 2.3239e-08 |

Left/right FEM reaction equilibrium maximum numerical component difference: 1.6480e-05 (N or N m).

## Figures

![Section actions](section_actions_profiles.webp)

![Midspan detail](section_actions_midspan.webp)

![Global RMS](section_actions_rms.webp)

## Data

- [Section profiles](section_actions_profiles.csv)
- [Regional and global metrics](section_actions_metrics.csv)
- [Midspan jumps](section_actions_midspan_jump.csv)
