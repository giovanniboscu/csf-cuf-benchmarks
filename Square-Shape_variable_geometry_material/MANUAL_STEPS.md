# Manual verification worksheet - Case 1

Run from the root of this directory in the same activated software environment used for the previous benchmark. The commands below are independent steps. Stop and inspect the result at each stage; do not run the complete workflow until manual verification is finished.

## 0. Environment and input files

```bash
pwd
command -v csf-cuf
command -v python3
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 --help
find models problems cases tools -type f | sort
```

Check that the visualizer supports `--longitudinal-line`, `--line-y`, `--line-z`, `--vertices`, `--csv` and `--transverse-x`. No output directory should exist before the first calculation.

## 1. Common geometry and material

Optional visual inspection of the three equivalent geometry representations using the native geometry tool:

```bash
csf-actions models/geometry.yaml models/actions.yaml
csf-actions models/geometry_4domains.yaml models/actions_4domains.yaml
csf-actions models/geometry_16domains.yaml models/actions_16domains.yaml
```

The main quantitative check and reproduction of Figures 6a-7b (article p. 9):

```bash
python3 tools/section_properties.py
```

Expected endpoint quantities: cross-section area 0.0001 and 0.000025 square metres; Young's modulus 480 and 69 gigapascals; shear modulus 200 and 26 gigapascals; axial stiffness 48,000,000 and 1,725,000 newtons; bending stiffness 400 and 3.59375 newton square metres. The Roark square torsion constant differs from the paper's rounded coefficient by about 0.595%.

Inspect `output/section_properties/validation.csv` and figures `fig6a.webp`, `fig6b.webp`, `fig7a.webp`, `fig7b.webp`.

## 2. Axial tension

### Solve

```bash
csf-cuf cases/axial.yaml
cat output/axial/response_eq1.txt
```

### Figure 8a, centreline displacement

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/axial/axial_eq1.cuf.npz \
    --longitudinal-line --line-y 0.0 --line-z 0.0 \
    --points 201 --output-dir output/axial/fig8a
```

### Section mean displacement and normal stress (Figures 8a and 9)

```bash
python3 tools/axial_section_average.py
```

### Supplementary terminal maps and final validation

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/axial/axial_eq1.cuf.npz \
    --transverse-x 0.1 --transverse-grid 120 \
    --output-dir output/axial/tip_map
```

```bash
python3 tools/validate_murin2025_axial.py
```

Baseline section-mean terminal displacement: approximately 0.001173764 mm. The printed Murín value is 0.001167 mm. The local centre displacement differs from the section average; the load is a point force rather than a distributed end traction.

Output: `output/axial/validation.csv`.

## 3. Uniaxial bending

### Solve

```bash
csf-cuf cases/bending.yaml
cat output/bending/response_eq1.txt
```

### Figure 8b

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/bending/bending_eq1.cuf.npz \
    --longitudinal-line --line-y 0.0 --line-z 0.0 \
    --points 201 --output-dir output/bending/fig8b
```

### Figure 10a

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/bending/bending_eq1.cuf.npz \
    --points 201 --vertices all --output-dir output/bending/fig10a
```

### Figure 11a

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/bending/bending_eq1.cuf.npz \
    --transverse-x 0.05 --transverse-grid 120 \
    --output-dir output/bending/fig11a
```

### Perimeter stresses

```bash
for x in 0.0 0.05; do
    python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
        --csf-yaml models/geometry.yaml \
        --checkpoint output/bending/bending_eq1.cuf.npz \
        --transverse-x "$x" --transverse-perimeter-only \
        --transverse-perimeter-points 201 --no-plots --no-figure-csv \
        --output-dir output/bending/perimeters || break
done
```

### Validate

```bash
python3 tools/validate_murin2025_bending.py
```

Baseline terminal transverse displacement: approximately 0.274478 mm. Output: `output/bending/validation.csv`.

## 4. Biaxial bending

### Solve

```bash
csf-cuf cases/biaxial_bending.yaml
cat output/biaxial_bending/response_eq1.txt
```

### Figure 10b

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/biaxial_bending/biaxial_bending_eq1.cuf.npz \
    --points 201 --vertices all --output-dir output/biaxial_bending/fig10b
```

### Figure 11b

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry.yaml \
    --checkpoint output/biaxial_bending/biaxial_bending_eq1.cuf.npz \
    --transverse-x 0.05 --transverse-grid 120 \
    --output-dir output/biaxial_bending/fig11b
```

### Perimeter stresses

```bash
for x in 0.0 0.05; do
    python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
        --csf-yaml models/geometry.yaml \
        --checkpoint output/biaxial_bending/biaxial_bending_eq1.cuf.npz \
        --transverse-x "$x" --transverse-perimeter-only \
        --transverse-perimeter-points 201 --no-plots --no-figure-csv \
        --output-dir output/biaxial_bending/perimeters || break
done
```

### Validate

```bash
python3 tools/validate_murin2025_biaxial_bending.py
```

Baseline transverse tip components: approximately 0.274477 and 0.274481 mm; midspan interior stress extrema approximately ±140.713 MPa. Output: `output/biaxial_bending/validation.csv`.

## 5. Torsion

### Optional transverse refinement solves

```bash
csf-cuf cases/torsion_1domain.yaml
cat output/torsion_1domain/response_eq1.txt
csf-cuf cases/torsion_4domains.yaml
cat output/torsion_4domains/response_eq1.txt
```

### Baseline solve (16 domains)

```bash
csf-cuf cases/torsion.yaml
cat output/torsion/response_eq1.txt
```

### Figure 8c and Table 2

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry_16domains.yaml \
    --checkpoint output/torsion/torsion_eq1.cuf.npz \
    --points 201 --vertices unique --no-plots --no-figure-csv \
    --csv output/torsion/fig8c/fields.csv --output-dir output/torsion/fig8c

wc -l output/torsion/fig8c/fields.csv
python3 tools/plot_murin2025_torsion_rotation.py
```

Expected 5,026 CSV lines (header included). Inspect `output/torsion/fig8c/fig8c_rotation.png`.

### Figure 12

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry_16domains.yaml \
    --checkpoint output/torsion/torsion_eq1.cuf.npz \
    --points 201 --vertices all --no-plots --no-figure-csv \
    --csv output/torsion/fig12/fields.csv --output-dir output/torsion/fig12

wc -l output/torsion/fig12/fields.csv
python3 tools/plot_murin2025_torsion_stress.py
```

Expected 12,865 CSV lines including header. Inspect `output/torsion/fig12/fig12_shear.png`.

### Figures 13a and 13b

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry_16domains.yaml \
    --checkpoint output/torsion/torsion_eq1.cuf.npz \
    --transverse-x 0.05 --transverse-grid 120 --output-dir output/torsion/fig13a
```

```bash
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
    --csf-yaml models/geometry_16domains.yaml \
    --checkpoint output/torsion/torsion_eq1.cuf.npz \
    --transverse-x 0.08 --transverse-grid 120 --output-dir output/torsion/fig13b
```

```bash
find output/torsion/fig13{a,b} -name 'tau_xy_transverse.*'
```

### Validate

```bash
python3 tools/validate_murin2025_torsion.py
```

Baseline terminal twist from corners: 0.006002506 rad; side-midpoint mean: 0.005811085 rad. Expected 72 comparison and diagnostic rows in `output/torsion/validation.csv`.

## 6. Automatic workflows, only after manual verification

Use a fresh extraction of this input archive for each independent clean test. Do not copy previous output directories into the fresh workspace.

Individual workflows:

```bash
bash run_axial.sh
bash run_bending.sh
bash run_biaxial_bending.sh
bash run_torsion.sh
```

Complete workflow (common section properties and the four baseline load cases):

```bash
bash run_all.sh
```

Check the five validation tables:

```bash
find output -name validation.csv | sort
```

The optional refinement solves and interactive geometry views are not part of the complete automatic baseline workflow.
