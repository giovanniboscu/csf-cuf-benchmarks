#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
checkpoint=output/bending/bending_eq1.cuf.npz
csf-cuf cases/bending.yaml
test -f "$checkpoint"
post() {
    python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
        --csf-yaml models/geometry.yaml --checkpoint "$checkpoint" "$@"
}
post --longitudinal-line --line-y 0.0 --line-z 0.0 \
    --points 201 --output-dir output/bending/fig8b
post --points 201 --vertices all --output-dir output/bending/fig10a
post --transverse-x 0.05 --transverse-grid 120 --output-dir output/bending/fig11a
for x in 0.0 0.05; do
    post --transverse-x "$x" --transverse-perimeter-only \
        --transverse-perimeter-points 201 --no-plots --no-figure-csv \
        --output-dir output/bending/perimeters
done
python3 tools/validate_murin2025_bending.py
