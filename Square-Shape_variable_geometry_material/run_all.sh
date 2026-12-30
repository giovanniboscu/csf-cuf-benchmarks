#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 tools/section_properties.py
for case_name in axial bending biaxial_bending torsion; do
    echo "===== $case_name ====="
    bash "run_${case_name}.sh"
done
