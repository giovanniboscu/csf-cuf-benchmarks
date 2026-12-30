#!/usr/bin/env bash
# Murín 2025, Case 1: torsion. Run from an activated Python environment.
set -euo pipefail
cd "$(dirname "$0")"

case_file="${1:-cases/torsion.yaml}"
# Resolve paths relative to the YAML file that declares them.
config=$(python3 - "$case_file" <<'PY'
from pathlib import Path
import sys
import yaml

case_file=Path(sys.argv[1]).resolve()
case=yaml.safe_load(case_file.read_text())
problem_file=(case_file.parent / case["problem"]["yaml"]).resolve()
problem=yaml.safe_load(problem_file.read_text())
geometry=(problem_file.parent / problem["model"]["csf_yaml"]).resolve()
output=(case_file.parent / case["output"]["directory"]).resolve()
iterations=case["solver"]["equilibration"]["iterations"]
if not isinstance(iterations,list) or len(iterations)!=1:
    raise SystemExit("Select a single equilibration iteration in the case YAML.")
checkpoint=output / f'{case["case"]["name"]}_eq{iterations[0]}.cuf.npz'
if not geometry.is_file():
    raise SystemExit(f"Geometry not found: {geometry}")
for path in (geometry,output,checkpoint):
    print(path)
PY
)
config_lines=()
while IFS= read -r line; do config_lines+=("$line"); done <<< "$config"
geometry="${config_lines[0]}"
output="${config_lines[1]}"
checkpoint="${config_lines[2]}"

echo "Step 1: solve $case_file"
csf-cuf "$case_file"
test -f "$checkpoint"

post() {
    python3 -m csf.cuf.tools.plot_strain_stress_boundary_v10 \
        --csf-yaml "$geometry" --checkpoint "$checkpoint" "$@"
}

echo "Step 2: Figure 8c and Table 2"
post --points 201 --vertices unique --no-plots --no-figure-csv \
    --csv "$output/fig8c/fields.csv" --output-dir "$output/fig8c"
python3 tools/plot_murin2025_torsion_rotation.py --fields "$output/fig8c/fields.csv"

echo "Step 3: Figure 12"
post --points 201 --vertices all --no-plots --no-figure-csv \
    --csv "$output/fig12/fields.csv" --output-dir "$output/fig12"
python3 tools/plot_murin2025_torsion_stress.py --fields "$output/fig12/fields.csv"

echo "Step 4: Figures 13a and 13b"
post --transverse-x 0.05 --transverse-grid 120 --output-dir "$output/fig13a"
post --transverse-x 0.08 --transverse-grid 120 --output-dir "$output/fig13b"

echo "Step 5: numerical validation"
python3 tools/validate_murin2025_torsion.py --root "$output"
