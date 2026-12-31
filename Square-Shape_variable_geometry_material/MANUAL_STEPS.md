# Manual reproduction - Case 1

Run from the root of the benchmark directory with the Python environment activated. The commands below reproduce the individual stages of the benchmark. See the [installation guide](../docs/Installation.md).

## 0. Environment and input files

```bash
pwd
command -v csf-cuf
command -v python3
python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 --help
find models problems cases tools -type f | sort
```

Check that the visualizer supports `--longitudinal-line`, `--line-y`, `--line-z`, `--vertices`, `--csv` and `--transverse-x`.

## 1. Common geometry and material

The longitudinal laws of Young's modulus $E(x)$ and shear modulus $G(x)$ are taken directly from Murín et al. (2025), pp. 10-11. The Continuous Section Field (CSF) model used in this benchmark adopts an uncoupled two-modulus elastic constitutive law. No Poisson coefficient is specified in the input. The six-component constitutive matrix is diagonal, with entries `diag(E, E, E, G, G, G)`: Young's modulus governs the three normal stress-strain relations and the shear modulus governs the three engineering shear stress-strain relations. All off-diagonal terms are zero, including the Poisson coupling terms. The isotropic relation between the two moduli and Poisson's ratio is not imposed. Table 1 of the article lists constituent Poisson ratios of 0.20 for tungsten and 0.33 for aluminium; the constitutive law stated here describes the present implementation, not the constitutive matrix used in the authors' solid-element simulations.

![geometry 1domain](img/geometry_1domain.webp)

![geometry 16domains](img/geometry_16domains.webp)

![section 4domains z 000mm](img/section_4domains_z_000mm.webp)

![section 16domains z 080mm](img/section_16domains_z_080mm.webp)

Optional visual inspection of the original geometry using the native geometry tool:

```bash
csf-actions models/geometry.yaml models/actions.yaml
```

The main quantitative check and reproduction of Figures 6a-7b (article p. 9):

```bash
python3 tools/section_properties.py
```

Expected endpoint quantities: cross-section area 0.0001 and 0.000025 square metres; Young's modulus 480 and 69 gigapascals; shear modulus 200 and 26 gigapascals; axial stiffness 48,000,000 and 1,725,000 newtons; bending stiffness 400 and 3.59375 newton square metres. The Roark square torsion constant differs from the paper's rounded coefficient by about 0.595%.

The `poisson_from_E_G` column in the section-property export is the value implied by an isotropic closure; it is not a constitutive coefficient used by this benchmark.

Inspect `output/section_properties/validation.csv` and figures `fig6a.webp`, `fig6b.webp`, `fig7a.webp`, `fig7b.webp`.

![Section properties fig6a](img/section_properties/fig6a.webp)

![Section properties fig6b](img/section_properties/fig6b.webp)

![Section properties fig7a](img/section_properties/fig7a.webp)

![Section properties fig7b](img/section_properties/fig7b.webp)

## 2. Axial tension

![fig8a mean ux](img/axial/fig8a_mean_ux.png)

![fig9 mean sigma xx](img/axial/fig9_mean_sigma_xx.png)

![ux along line](img/axial/ux_along_line.png)

![sigma xx along line](img/axial/sigma_xx_along_line.png)

![ux transverse](img/axial/ux_transverse.png)

![sigma xx transverse](img/axial/sigma_xx_transverse.png)

### Solve

```bash
csf-cuf cases/axial.yaml
cat output/axial/response_eq1.txt
```

### Supplementary centreline displacement and stress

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

![fig8b uy](img/bending/fig8b_uy.png)

![fig10a sigma xx](img/bending/fig10a_sigma_xx.png)

![fig11a sigma xx](img/bending/fig11a_sigma_xx.png)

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

Baseline terminal transverse displacement: approximately 0.274477 mm. Output: `output/bending/validation.csv`.

## 4. Biaxial bending

![fig10b sigma xx](img/biaxial_bending/fig10b_sigma_xx.png)

![fig11b sigma xx](img/biaxial_bending/fig11b_sigma_xx.png)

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

![fig8c rotation](img/torsion/fig8c_rotation.png)

![fig12 shear](img/torsion/fig12_shear.png)

![fig13a tau xy](img/torsion/fig13a_tau_xy.png)

![fig13b tau xy](img/torsion/fig13b_tau_xy.png)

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
python3 tools/plot_murin2025_torsion_rotation.py --fields output/torsion/fig8c/fields.csv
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
python3 tools/plot_murin2025_torsion_stress.py --fields output/torsion/fig12/fields.csv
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
python3 tools/validate_murin2025_torsion.py --root output/torsion
```

Baseline local rotation at the corners: 0.006002506 rad; local side-midpoint mean: 0.005811085 rad. These are distinct from the generalized beam twist. Expected 65 comparison, reference and diagnostic rows in `output/torsion/validation.csv`.

## 6. Automatic workflows

The individual and complete workflows can be executed directly from the benchmark directory.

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

Check the five validation tables. For the four load cases, `comparison_kind` distinguishes numerical comparisons from standalone published or reconstructed reference values and internal diagnostics:

```bash
find output -name validation.csv | sort
```

The optional refinement solves and interactive geometry views are not part of the complete automatic baseline workflow.
