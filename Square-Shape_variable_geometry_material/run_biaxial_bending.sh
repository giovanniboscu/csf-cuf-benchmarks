#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
checkpoint=output/biaxial_bending/biaxial_bending_eq1.cuf.npz
csf-cuf cases/biaxial_bending.yaml
test -f "$checkpoint"
post() {
    python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
        --csf-yaml models/geometry.yaml --checkpoint "$checkpoint" "$@"
}
post --points 201 --vertices all --output-dir output/biaxial_bending/fig10b
post --transverse-x 0.05 --transverse-grid 120 --output-dir output/biaxial_bending/fig11b
for x in 0.0 0.05; do
    post --transverse-x "$x" --transverse-perimeter-only \
        --transverse-perimeter-points 201 --no-plots --no-figure-csv \
        --output-dir output/biaxial_bending/perimeters
done
python3 tools/validate_murin2025_biaxial_bending.py
