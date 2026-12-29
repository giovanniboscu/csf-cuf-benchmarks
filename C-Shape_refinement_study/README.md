# Where should a C-section beam model be refined?

**A CSF-CUF study of local volumetric enrichment and longitudinal mesh refinement**

A concentrated load bends the upper flange locally. The two clamps also create steep stress gradients. Can an approximation designed for the load recover the stresses near the supports? Five calculations answer this question by changing where the displacement field can vary while keeping the physical beam fixed.

![Three-dimensional view of the P4 h28 approximation, with distinct regions around the load and at both ends](img/expansion_volumes_clamps_p4_h28.webp)

*Figure 1. Final approximation, P4 h28. The colours identify the local expansion assigned to each volume. The short intervals at the ends represent longitudinal mesh refinement. The physical wall thickness remains constant.*

[Midspan benchmark](../C-Shape_local_volumetric_enrichment/README.md) · [Clamp benchmark](../C-Shape_local_volumetric_enrichment_clamps/README.md) · [Data and reproduction](REPRODUCE.md)

## 1. Fix the physical problem

The example builds on the C-section beam in Section 5.1 of [Carrera, Zappino and Li (2018)](https://doi.org/10.1016/j.compositesb.2017.08.008). The numerical reference used here is an OpenSees H20 solid model (S50). The five configurations below form a separate study of local refinement.

| Quantity | Value |
|---|---|
| Length and supports | 1,000 mm, fully clamped at both ends |
| Channel width, height and thickness | 100 mm, 100 mm and 5 mm |
| Isotropic material | Young's modulus 71.7 GPa, Poisson's ratio 0.30 |
| Point A | A downward force of 1,000 N at (500, 100, 50) mm |
| Point B | (500, 100, 45) mm, directly beneath A |
| Observation line | Lower face of the upper flange at its free edge, with y = 100 mm and z = 45 mm |

The CSF longitudinal axis is x. The paper calls this direction y. Consequently the axial stress plotted here as $\sigma_{xx}$ corresponds to the paper's $\sigma_{yy}$. Vertical displacement is $u_z$.

![OpenSees H20 solid mesh for the C-section reference](img/opensees3dmodel.webp)

*Figure 2. OpenSees solid reference. Compare the mesh of physical solid elements with the expansion map in Figure 1. The H20 model provides displacement and stress fields for both line and volume comparisons.*

The [CSF section](../C-Shape_local_volumetric_enrichment_clamps/models/C12_h1.yaml) contains twelve quadrilateral domains. All five CUF cases share this geometry, the material and the [loading and support definition](../C-Shape_local_volumetric_enrichment_clamps/problem/C12_h1_edge.yaml).

## 2. Read the five cases as a sequence of experiments

Open a case name to inspect its YAML. The **parent** column identifies the calculation to compare with each new case.

| Case | Parent | Change | Cubic elements | Displacement DOFs |
|---|---|---|---:|---:|
| [LE22](../C-Shape_local_volumetric_enrichment_clamps/cases/LE_h1.yaml) | Baseline | LE9 throughout the span | 22 | 15,075 |
| [L150-L100](../C-Shape_local_volumetric_enrichment_clamps/cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100.yaml) | LE22 | Two enrichment lengths beneath the force | 22 | 17,283 |
| [Clamps P4](../C-Shape_local_volumetric_enrichment_clamps/cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4.yaml) | L150-L100 | Order 4 interior enrichment at both ends | 22 | 20,163 |
| [Clamps P6](../C-Shape_local_volumetric_enrichment_clamps/cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p6.yaml) | Clamps P4 | Raise the end enrichment to order 6 | 22 | 25,923 |
| [P4 h28](../C-Shape_local_volumetric_enrichment_clamps/cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.yaml) | Clamps P4 | Subdivide the first and last 50 mm | 28 | 29,397 |

**Clamps P4 is the common starting point for the last two experiments.** P6 raises transverse order. P4 h28 keeps the P4 prescription and places more longitudinal nodes within its support. Comparing P6 directly with P4 h28 changes both choices.

### How the YAML produces a volume

At longitudinal node $i$, the functions $F_{i\tau}$ describe the cross-section. The longitudinal functions $N_i$ interpolate those contributions within each element.

$$
\mathbf u_h(x,y,z)=\sum_i N_i(x)\sum_{\tau=1}^{M_i}F_{i\tau}(y,z)\,\mathbf q_{i\tau}.
$$

The YAML catalogue `expansions` determines which functions are available on each polygon. The list `node_groups` selects a catalogue entry at each longitudinal node. The combination determines the volume in which an added function contributes. Interior enrichment functions vanish on polygon edges, preserving the shared LE9 boundary interpolation. A transition element can contain nodes with different expansions.

![Uniform LE9 basis throughout all 22 longitudinal elements](img/expansion_volumes_LE22.webp)

*Figure 3. LE22. Uniform refers to the transverse approximation. Longitudinal element lengths already vary along the span. The 22 cubic elements share endpoints, giving 67 nodes. Each section has 75 scalar functions, hence 67 × 75 × 3 = 15,075 displacement unknowns.*

![Midspan expansion map with a longer enriched region on the flange and a shorter one on the web and corner](img/expansion_volumes_L150_L100.webp)

*Figure 4. L150-L100. Two upper-flange polygons receive order 6 over 425–575 mm. A web polygon and its upper corner receive order 4 over 450–550 mm. The support lengths include the transition elements.*

To read the L150-L100 input, follow the zero-based nodes from left to right. Nodes 0–26 use E0 (LE9), 27–29 use E1 (flange), 30–36 use E2 (flange, web and corner), 37–39 return to E1 and 40–66 use E0. Node 33 is directly under the force. The clamp cases add E3 on all twelve polygons at selected internal nodes near each end.

## 3. What changes beneath the load?

![Free-edge deflection and a close view of axial stress around the load](img/midspan.webp)

*Figure 5. The left panel covers 200 mm around midspan. The right panel focuses on the central 30 mm to separate the stress peaks. Blue circles and the purple curve nearly coincide there.*

| Model | Vertical displacement at B [mm] | Axial stress at B [MPa] |
|---|---:|---:|
| LE22 | -3.32569 | 218.02 |
| L150-L100 | -3.32969 | 245.60 |
| P4 h28 | -3.33156 | 245.62 |
| OpenSees H20 S50 | -3.43093 | 248.01 |

At B, midspan enrichment reduces the absolute axial stress difference from about 30.0 MPa to 2.4 MPa. The displacement changes by only 0.0040 mm. The two quantities therefore give different impressions of the same refinement. Adding end refinement changes the stress at B by less than 0.02 MPa.

## 4. What changes at the clamps?

![LE22, L150-L100, P4 h28 and OpenSees axial stress profiles at the left and right clamps](img/clamps.webp)

*Figure 6. The dotted lines mark the inner edges of the original 50 mm end elements. The blue circles lie on the red curve. Each panel covers 100 mm and uses the same stress scale.*

Between approximately 20 and 50 mm from each clamp, LE22 and L150-L100 show a shallow plateau followed by a change in slope. The maximum difference between them is below 0.00041 MPa at the 41 common sample positions per end. Refining the middle of the beam has little effect on this feature.

In P4 h28 the original 50 mm end element becomes four elements of **5, 10, 15 and 20 mm**, measured from each clamp. The next 50 mm element stays in place. The number of internal E3 nodes per end rises from 5 to 14. Both constrained endpoint nodes retain E0.

The plateau disappears at the plotted scale. A difference remains at the end face itself. At x = 0 the axial stresses are about -28.18 MPa for LE22, -35.89 MPa for P4 h28 and -33.41 MPa for H20. The volume comparison below measures how much the solution improves throughout the end region.

## 5. Does the improvement extend through the solid?

For each region $R$, compare the CUF field $q_h$ with the H20 field $q_{ref}$ at common physical locations.

$$
e_R(q)=100\sqrt{\frac{\int_R\lVert q_h-q_{ref}\rVert^2\,dV}
{\int_R\lVert q_{ref}\rVert^2\,dV}}.
$$

Displacement uses the Euclidean norm of three components. Stress uses the Frobenius norm of the symmetric tensor, so each shear component contributes twice. The edge plots show one component along a line. The following errors cover the entire cross-section over each stated interval.

![Relative displacement and stress tensor errors for all five models over the leftmost 100 mm](img/regional_errors.webp)

*Figure 7. The two branches from Clamps P4 give substantially different results. Raising the end order to P6 changes the stress error from 11.147% to 11.111%. Refining the longitudinal mesh with P4 reduces it to 4.616%.*

| Model | Global displacement [%] | Global stress [%] | Left end displacement [%] | Left end stress [%] | Midspan stress [%] |
|---|---:|---:|---:|---:|---:|
| LE22 | 3.698 | 21.521 | 2.627 | 11.314 | 23.799 |
| L150-L100 | 3.615 | 21.197 | 2.619 | 11.313 | 23.387 |
| Clamps P4 | 3.610 | 21.191 | 2.535 | 11.147 | 23.387 |
| Clamps P6 | 3.609 | 21.190 | 2.512 | 11.111 | 23.387 |
| **P4 h28** | **3.488** | **21.041** | **1.487** | **4.616** | **23.387** |

The end regions cover 0–100 and 900–1,000 mm. The right end gives the same rounded values. Midspan covers 400–600 mm. The [full data](data/volume_metrics.csv) also include the two intermediate regions, individual components and RMS errors.

**What the study shows.** Relative to LE22, P4 h28 reduces the end-region displacement error by 43.4% and the stress tensor error by 59.2%. Over the whole beam the stress error falls by only 0.48 percentage points. The large stress differences around midspan still contribute to the global integral. Keeping the same physical section while varying the transverse basis and longitudinal mesh makes it possible to identify where each refinement helps.
