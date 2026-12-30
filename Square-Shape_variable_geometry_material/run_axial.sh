#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
checkpoint=output/axial/axial_eq1.cuf.npz
csf-cuf cases/axial.yaml
test -f "$checkpoint"
post() {
    python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
        --csf-yaml models/geometry.yaml --checkpoint "$checkpoint" "$@"
}
post --longitudinal-line --line-y 0.0 --line-z 0.0 \
    --points 201 --output-dir output/axial/fig8a
post --transverse-x 0.1 --transverse-grid 120 --output-dir output/axial/tip_map
python3 tools/axial_section_average.py
python3 tools/validate_murin2025_axial.py
