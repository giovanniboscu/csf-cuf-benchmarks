# Free lateral surface traction audit

Exact target: traction vector t = sigma n = 0 away from the point load. The clamped end faces are not free surfaces and are not integrated.
The applied concentrated force is at (0.5, 0.1, 0.05) m. An axial strip 0.49 < x < 0.51 m is excluded from all lateral faces. A second metric also excludes x < 0.025 and x > 0.975 m near the clamps.
The eight contour faces are checked individually. RMS = sqrt(integral(|t|^2 dA)/A), in MPa. Normal and tangential RMS are decomposed using the outward unit normal. Maximum is sampled, not an exact supremum.
CUF integration is split at longitudinal FE and transverse domain boundaries. H20 integration is split at brick faces. Both evaluate the displacement-derived stress at the boundary, with no averaging. Each physical face area and its partition are verified. Results use 5 x 9 Gauss points for CUF and 5 x 5 for H20; the CSV records the RMS difference from 4 x 7 and 3 x 3 respectively. This is quadrature verification on fixed solutions, not mesh convergence.

## Area-weighted RMS (MPa)

| Region | Face | LE22 | L150-L100 | FEM3D H20 S50 |
|---|---|---:|---:|---:|
| full_excluding_load_strip | all | 1.889344 | 1.908247 | 1.537246 |
| full_excluding_load_strip | bottom_outer | 0.418513 | 0.417834 | 0.227142 |
| full_excluding_load_strip | bottom_tip | 0.918802 | 0.918239 | 0.546322 |
| full_excluding_load_strip | bottom_inner | 0.389722 | 0.389710 | 0.235539 |
| full_excluding_load_strip | web_inner | 2.385706 | 2.431269 | 2.686299 |
| full_excluding_load_strip | top_inner | 2.673208 | 2.647737 | 2.622662 |
| full_excluding_load_strip | top_tip | 7.376994 | 7.521366 | 3.420155 |
| full_excluding_load_strip | top_outer | 1.737202 | 1.729267 | 0.330014 |
| full_excluding_load_strip | web_outer | 1.746155 | 1.823301 | 0.316876 |
| interior_excluding_load_and_ends | all | 1.900878 | 1.920676 | 1.561516 |
| interior_excluding_load_and_ends | bottom_outer | 0.201665 | 0.200199 | 0.020549 |
| interior_excluding_load_and_ends | bottom_tip | 0.482472 | 0.481430 | 0.105215 |
| interior_excluding_load_and_ends | bottom_inner | 0.210280 | 0.210327 | 0.163429 |
| interior_excluding_load_and_ends | web_inner | 2.434927 | 2.481966 | 2.754407 |
| interior_excluding_load_and_ends | top_inner | 2.713766 | 2.687322 | 2.683853 |
| interior_excluding_load_and_ends | top_tip | 7.529608 | 7.678646 | 3.465804 |
| interior_excluding_load_and_ends | top_outer | 1.745715 | 1.737396 | 0.252667 |
| interior_excluding_load_and_ends | web_outer | 1.734884 | 1.816594 | 0.156182 |
| outer | all | 1.124751 | 1.126380 | 0.920110 |
| outer | bottom_outer | 0.176181 | 0.176055 | 0.021110 |
| outer | bottom_tip | 0.476312 | 0.475356 | 0.106761 |
| outer | bottom_inner | 0.194948 | 0.194632 | 0.139522 |
| outer | web_inner | 1.398648 | 1.401051 | 1.613392 |
| outer | top_inner | 1.578704 | 1.580846 | 1.568972 |
| outer | top_tip | 4.879456 | 4.884381 | 2.271231 |
| outer | top_outer | 1.021864 | 1.023216 | 0.166507 |
| outer | web_outer | 1.011161 | 1.013232 | 0.092083 |
| transition | all | 3.606860 | 3.616027 | 3.015102 |
| transition | bottom_outer | 0.264872 | 0.264422 | 0.013690 |
| transition | bottom_tip | 0.549597 | 0.547534 | 0.125352 |
| transition | bottom_inner | 0.213686 | 0.212905 | 0.186553 |
| transition | web_inner | 4.739302 | 4.753471 | 5.334464 |
| transition | top_inner | 5.184613 | 5.191776 | 5.200539 |
| transition | top_tip | 13.676657 | 13.737374 | 6.317196 |
| transition | top_outer | 3.175580 | 3.180854 | 0.459659 |
| transition | web_outer | 3.382178 | 3.394407 | 0.301846 |
| enriched_core_excluding_load | all | 4.606896 | 4.693080 | 3.768000 |
| enriched_core_excluding_load | bottom_outer | 0.344279 | 0.335074 | 0.018322 |
| enriched_core_excluding_load | bottom_tip | 0.498535 | 0.497372 | 0.069935 |
| enriched_core_excluding_load | bottom_inner | 0.324728 | 0.327285 | 0.306719 |
| enriched_core_excluding_load | web_inner | 5.943298 | 6.153060 | 6.661862 |
| enriched_core_excluding_load | top_inner | 6.624908 | 6.489604 | 6.497339 |
| enriched_core_excluding_load | top_tip | 17.437935 | 18.135869 | 7.944204 |
| enriched_core_excluding_load | top_outer | 4.322345 | 4.277529 | 0.576929 |
| enriched_core_excluding_load | web_outer | 4.197054 | 4.571106 | 0.376603 |
| near_clamps | all | 1.660262 | 1.660192 | 0.981963 |
| near_clamps | bottom_outer | 1.636021 | 1.635970 | 1.001689 |
| near_clamps | bottom_tip | 3.495224 | 3.494994 | 2.375725 |
| near_clamps | bottom_inner | 1.467806 | 1.467622 | 0.768500 |
| near_clamps | web_inner | 1.130595 | 1.130542 | 0.569123 |
| near_clamps | top_inner | 1.755622 | 1.755660 | 0.915860 |
| near_clamps | top_tip | 3.479344 | 3.479176 | 2.418848 |
| near_clamps | top_outer | 1.570483 | 1.570402 | 0.973235 |
| near_clamps | web_outer | 1.943921 | 1.943837 | 1.230584 |

## Files

- [Full metrics and quadrature verification](free_surface_traction.csv)
