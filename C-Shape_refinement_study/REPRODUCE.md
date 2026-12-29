# Reproduce the figures

[Return to the worked example](README.md)

Place `C-Shape_refinement_study/` beside the two C-section directories at the root of `csf-cuf-benchmarks`. The figures and data can be read offline. Links to the original cases use the sibling directories. A standalone reader can open the [first benchmark](https://github.com/giovanniboscu/csf-cuf-benchmarks/tree/main/C-Shape_local_volumetric_enrichment) and [second benchmark](https://github.com/giovanniboscu/csf-cuf-benchmarks/tree/main/C-Shape_local_volumetric_enrichment_clamps) online.

## Replot the saved results

Run from `C-Shape_refinement_study/` in a Python environment with NumPy, Matplotlib and Pillow with WebP support.

```bash
python tools/figures.py
```

This rewrites Figures 5–7 in `img/` and prints the four midpoint samples. Figures 1–4 are the original 3D views from the second benchmark's `img/` directory. Its README, Section 12.2, gives the commands for the expansion maps.

| Local CSV in data/ | Source relative to the indicated benchmark |
|---|---|
| LE_h1.csv | First, `output/fig9_cuf_profiles/LE_h1.csv` |
| LE_h1_p66_local_web1_corner_p4_L150_L100.csv | First, same filename in `output/fig9_cuf_profiles/` |
| P4_h28.csv | Second, `output/fig9_cuf_profiles_h28/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.csv` |
| H20_S50.csv | First, `output/C_contour_graded118_t5_s50_profile.csv` |
| volume_metrics.csv | Second, `output/volume_rms_h28/volume_metrics.csv` |

The edge CSVs contain 401 samples for LE22 and L150-L100, 1,001 for P4 h28 and 1,220 for H20. Each curve retains its native coordinates. The script draws selected markers for readability. At a shared element boundary it uses `sigma_left_MPa`, the value approached from smaller x. At an exterior endpoint only the interior element contributes. Stress comes from the strain field and the material matrix. The plotter applies no stress smoothing.

## Recompute the fields

Follow the [midspan instructions](../C-Shape_local_volumetric_enrichment/README.md) for the original profiles and the [clamp study](../C-Shape_local_volumetric_enrichment_clamps/README.md) for the five solves, H20 inputs and volumetric integration. The second benchmark's Section 12 lists the commands. For example, from its directory run the following with the CSF-CUF environment active.

```bash
csf-cuf cases/local_enrichment/LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.yaml
```

Once all five CUF checkpoints and the H20 solution are present, run the volume comparison from the same directory.

```bash
python tools/compare_volume_rms_refined.py --out output/volume_rms_h28
```

The volume errors require the three-dimensional solutions. The edge CSVs alone describe only one line. To update the figures after a new solve, regenerate the profiles, replace the corresponding local CSVs using the table above, rerun the plotter and update the numerical tables in the worked example.
