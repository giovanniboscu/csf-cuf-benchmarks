# C-section benchmark - Numerical comparisons

**Uniform CUF LE22, localized volumetric enrichment L150-L100 and FEM3D H20**

This document collects the ten final figures and the corresponding quantitative results of the C-section benchmark. The physical model, approximation, input files and execution commands are described in the [project README](../README.md). The independent three-dimensional reference is reproduced using the [FEM3D manual procedure](FEM3D_manual_reproducibility.md).

## 1. Comparison criteria

All profiles are evaluated on the same physical line, at transverse coordinates y = 0.1 m and z = 0.045 m, along the full beam length x = 0-1 m. The displacement component is the vertical displacement w, in mm. Axial stress is reported in MPa (in the profile figures, the stress axis is scaled by 100 MPa). The zoomed figures cover x = 0.4-0.6 m.

Three comparisons are distinguished:

- **External benchmark:** the FEM3D S50 profiles are compared with the digitized ABAQUS curves of Figure 9 and the published midspan values of Table 1 (Carrera, Zappino and Li, 2018).
- **FEM3D refinement:** successive numerical solutions are compared directly; the prescribed relative L2 tolerances are 0.1% for displacement and 1% for axial stress.
- **CUF enrichment:** both CUF solutions are compared directly with the final FEM3D H20 S50 solution, using line-integrated errors, maximum absolute errors and midspan values.

For direct numerical comparisons, the relative error for a quantity q is

$$
e_q=100\sqrt{\frac{\int_0^1(q_a-q_b)^2\,dx}{\int_0^1q_b^2\,dx}}.
$$

The reference is the finer solution in the refinement study and S50 in the CUF comparison. The integrals are evaluated exactly for the piecewise-linear reconstruction on the union of profile coordinates. The right stress limit is used at the beginning of each interval and the left limit at its end. At an interval with endpoint values p and q, the squared integral is $\Delta x(p^2+pq+q^2)/3$.

The external digitized-reference indicator instead uses trapezoidal integration on the available digitized coordinates, with stress gaps greater than 0.012 m excluded. The displacement comparison uses 199 reference samples and the stress comparison uses 504. The external indicators and the direct numerical line norms are reported separately. In numerical-only plotting mode (`--no-abaqus`), `metrics.csv` contains the computed midspan values only. The direct CUF-to-S50 norms are written to `metrics_vs_fem3d.csv`. The external validation retains its own error metrics.

## 2. External validation of the FEM3D reference

The final three-dimensional reference, NX118 T5 S50, is based on 38,940 quadratic H20 elements and 182,263 nodes. The mesh is generated from the single C-section contour and solved with OpenSees/MUMPS.

![FEM3D H20 S50 versus digitized ABAQUS - full beam](../output/fig9_final_fem3d_comparison/fig9_profiles.webp)

*Figure 1. Vertical displacement and axial stress along the entire beam. The FEM3D numerical solution is compared with the digitized published curves.*

![FEM3D H20 S50 versus digitized ABAQUS - midspan](../output/fig9_final_fem3d_comparison/fig9_midspan.webp)

*Figure 2. Detail of the central 200 mm, including the stress concentration at the observation section.*

| Indicator | FEM3D H20 S50 |
|---|---:|
| Displacement error relative to digitized Figure 9 | 0.345552% |
| Axial stress error relative to digitized Figure 9, left limit | 5.542400% |
| Axial stress error relative to digitized Figure 9, right limit | 5.542400% |

| Midspan quantity | Published Table 1 | FEM3D S50 | Relative point error |
|---|---:|---:|---:|
| Vertical displacement [mm] | -3.441 | -3.430925 | 0.292789% |
| Axial stress [MPa] | 259.8 | 248.012733 | 4.537054% |

The displacement profile closely follows the published curve throughout the span. The axial stress profile reproduces the localized increase in stress near midspan and the distribution away from the loaded section.

[External-reference metric table (CSV)](../output/fig9_final_fem3d_comparison/metrics.csv)

## 3. FEM3D profile convergence

The refinement study separates the longitudinal and transverse mesh parameters. NX denotes the number of longitudinal intervals, T the minimum divisions per contour interval, and S the maximum contour size in tenths of a millimetre. T5 is retained in all four cases.

| Mesh | H20 elements | Nodes | Free DOFs | Measured solution time |
|---|---:|---:|---:|---:|
| NX108 T5 S100 | 21,060 | 99,386 | 294,114 | 4 min 46.79 s |
| NX118 T5 S100 | 23,010 | 108,526 | 321,534 | 5 min 20.01 s |
| NX118 T5 S60 | 33,630 | 157,684 | 467,172 | 11 min 03.57 s |
| NX118 T5 S50 | 38,940 | 182,263 | 539,991 | 16 min 46.69 s |

All four solutions were executed on AMD Ryzen 7 8745HS, with 15 GiB of WSL2-visible RAM. The complete sequence required 37 min 57.06 s of measured solver workflow time.

![FEM3D refinement - full-length profiles](../output/convergence_no_abaqus/fig9_profiles.webp)

*Figure 3. Full-length profiles for the four FEM3D meshes, without external reference curves.*

![FEM3D refinement - midspan profiles](../output/convergence_no_abaqus/fig9_midspan.webp)

*Figure 4. Central-region detail of the four FEM3D meshes, showing the local stress response used in the refinement comparisons.*

| Direct refinement check | Common grid | Displacement L2 | Stress L2 | Result |
|---|---:|---:|---:|---|
| NX108 T5 S100 → NX118 T5 S100 | 1,232 points | 0.000095% | 0.804043% | PASS |
| NX118 T5 S60 → NX118 T5 S50 | 1,220 points | 0.088395% | 0.485764% | PASS |

Both prescribed criteria are satisfied for the two refinement pairs. NX118 T5 S50 is selected as the FEM3D reference for the CUF study.

## 4. Local volumetric enrichment

The uniform CUF model LE22 uses the same L9 sectional expansion at all 67 longitudinal nodes. L150-L100 retains the 12 sectional domains and 22 cubic longitudinal finite elements and adds hierarchical interior modes in two independently configured regions centred at midspan.

| Enriched region | Interior degree | Longitudinal support | Length |
|---|---:|---|---:|
| Two top-flange domains | 6 | 0.425-0.575 m | 150 mm |
| Upper web and web-flange corner | 4 | 0.450-0.550 m | 100 mm |

![L150-L100 volumetric kinematic assignments](../output/fig9_expansion_volumes.webp)

*Figure 5. Volumetric localization of the kinematic enrichment. The colours identify the sectional approximation active in each element-polygon volume, including transition elements containing different nodal expansions. Both bands share the same physical section and longitudinal mesh.*

The enriched configuration adds 2,208 assembled displacement DOFs to the ordinary 15,075 DOFs, an increase of **14.65%**.

## 5. Direct comparison: CUF LE22, CUF L150-L100 and FEM3D H20 S50

![CUF and FEM3D - full-length comparison](../output/fig9_final_comparison_fem3d/fig9_profiles.webp)

*Figure 6. Full-span vertical displacement and axial stress for the uniform CUF solution, the enriched CUF solution and the independent FEM3D reference.*

![CUF and FEM3D - midspan comparison](../output/fig9_final_comparison_fem3d/fig9_midspan.webp)

*Figure 7. Central-region detail. The enriched configuration substantially approaches the FEM3D axial stress at midspan, while preserving the general displacement response of LE22.*

| Midspan quantity | LE22 | L150-L100 | FEM3D H20 S50 |
|---|---:|---:|---:|
| Vertical displacement [mm] | -3.325693 | -3.329687 | -3.430925 |
| Axial stress, left limit [MPa] | 218.018389 | 245.599583 | 248.012733 |
| Absolute displacement error [mm] | 0.105232 | 0.101239 | Reference |
| Absolute axial stress error [MPa] | 29.994344 | 2.413150 | Reference |
| Relative axial stress error | 12.09% | 0.97% | Reference |

The axial stress difference at midspan decreases by **91.95%** relative to the ordinary LE22 approximation.

## 6. Spatial distribution of the CUF errors

![Absolute CUF errors relative to FEM3D - entire beam](../output/fig9_errors_vs_fem3d/errors_full_span.webp)

*Figure 8. Absolute displacement and axial stress differences relative to FEM3D S50 over the full span. The largest stress differences are concentrated in the central loaded region.*

![Absolute CUF errors relative to FEM3D - midspan](../output/fig9_errors_vs_fem3d/errors_midspan.webp)

*Figure 9. Detailed spatial distribution of the errors near midspan. L150-L100 substantially reduces the stress discrepancy at the central section and redistributes the error within the surrounding region.*

The error figures retain the one-sided stress values at interval boundaries. Their line integrals are computed on a common grid of 1,220 points.

| Full-length line error relative to FEM3D S50 | LE22 | L150-L100 |
|---|---:|---:|
| Displacement relative L2 [%] | 3.318871 | 3.229000 |
| Axial stress relative L2 [%] | 7.700348 | 7.702619 |
| Displacement RMS [mm] | 0.047563 | 0.046275 |
| Axial stress RMS [MPa] | 2.253253 | 2.253918 |
| Maximum absolute displacement error [mm] | 0.106998 | 0.103065 |
| Maximum absolute axial stress error [MPa] | 31.880941 | 24.284460 |

The displacement L2 error decreases by 2.71% and the maximum absolute displacement error decreases by 3.68%. The full-length axial stress L2 error remains approximately 7.70% for both configurations, while the maximum absolute stress error decreases by 23.83%.

[Direct numerical error data (CSV)](../output/fig9_errors_vs_fem3d/metrics_vs_fem3d.csv) · [Midspan numerical values (CSV)](../output/fig9_final_comparison_fem3d/metrics.csv)

## 7. Comparative summary

![Local and global accuracy of LE22 and L150-L100](../output/fig9_errors_vs_fem3d/fig9_fem3d_error_bars.webp)

*Figure 10. Comparative error indicators relative to FEM3D S50. The left panel quantifies local stress accuracy using midspan and maximum absolute errors. The right panel reports the full-length displacement and axial stress L2 norms.*

| Indicator | LE22 | L150-L100 | Change relative to LE22 |
|---|---:|---:|---:|
| Assembled displacement DOFs | 15,075 | 17,283 | +14.65% |
| Midspan absolute axial stress error [MPa] | 29.994 | 2.413 | -91.95% |
| Maximum absolute axial stress error [MPa] | 31.881 | 24.284 | -23.83% |
| Displacement L2 error [%] | 3.318871 | 3.229000 | -2.71% |
| Axial stress L2 error [%] | 7.700348 | 7.702619 | +0.03% |
| Measured CUF workflow wall time [s] | 19.41 | 27.32 | +40.75% |

The CUF workflow times include assembly, solution and output generation. Both models have 450 additional KKT constraint multipliers, which are excluded from the displacement DOF counts.

**The principal result is the improvement of local stress accuracy using a targeted increase of the approximation space.** With 14.65% more assembled displacement DOFs, L150-L100 reduces the midspan axial stress error from 29.994 MPa to 2.413 MPa and reduces the maximum absolute stress error along the beam by 23.83%. The two independently defined enrichment bands illustrate how the CSF-CUF framework can assign different interior orders and longitudinal supports to different sectional domains through the same declarative configuration, with the original physical model and longitudinal mesh unchanged.
