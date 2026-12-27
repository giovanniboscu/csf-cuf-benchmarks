#!/usr/bin/env python3
"""Compare dimensional global displacement extrema from CSF-CUF/FEM3D TXT reports.

Reads the dimensional global maximum table. Only pc-paper converts PC values
for the initial Carrera–Giunta reference check; fem/refinement use mm.
Run from the benchmark root. Standard library only.
"""
import argparse
import math
from pathlib import Path

MARKER = "GLOBAL MAXIMUM DISPLACEMENTS [mm]"
HEADERS = {
    ("ux_max", "|uy|_max", "uz_max"): "bending",
    ("|ux|_max", "|uy|_max", "uz_max"): "torsion",
}

def read_report(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    if "No displacement normalization or material reference." not in lines:
        raise ValueError(f"{path}: expected a dimensional displacement report")
    if lines.count(MARKER) != 1:
        raise ValueError(f"{path}: expected exactly one global maximum table")
    i = lines.index(MARKER)
    if i + 2 >= len(lines):
        raise ValueError(f"{path}: incomplete table")
    header = lines[i+1].split()
    if len(header) != 4 or header[0] != "model" or tuple(header[1:]) not in HEADERS:
        raise ValueError(f"{path}: incompatible displacement criteria: {header}")
    row = lines[i+2].split()
    if len(row) != 4 or row[0] not in {"CSF-CUF", "FEM3D"}:
        raise ValueError(f"{path}: invalid data row: {row}")
    values = tuple(float(v) for v in row[1:])
    if not all(math.isfinite(v) for v in values):
        raise ValueError(f"{path}: non-finite displacement")
    if any(v < 0 for h, v in zip(header[1:], values) if h.startswith("|")):
        raise ValueError(f"{path}: negative absolute maximum")
    return row[0], tuple(header[1:]), values

def pc_paper_check(path):
    """PC validation only. Reference parameters are from double_t_PC.yaml
    and the PC problem YAMLs; Eq. (6.4)/(6.5), L/a = 10."""
    model, headers, raw = read_report(path)
    if model != "CSF-CUF":
        raise ValueError(f"{path}: PC validation requires a CSF-CUF report")
    kind = HEADERS[headers]
    a, b, length, young = 100.0, 200.0/3.0, 1000.0, 71700.0
    amplitude = 1.0  # N/mm² in bending; N/mm in torsion
    factor = math.pi**4 / 12 * a**3 / length**4 * young / amplitude
    if kind == "bending":
        scales = (10., 1000., 100.)
        legacy = (4.050879, 3.039452, 8.745212)
        published = (4.051, 3.040, 8.745)
        table, equation, order = 9, "6.4", 18
    else:
        factor *= b
        scales = (10., 10., 100.)
        legacy = (2.291586, 4.936618, 4.672079)
        published = (2.293, 4.939, 4.675)
        table, equation, order = 10, "6.5", 21
    print(f"# PC {kind} — Carrera–Giunta (2010), Table {table}, N={order}")
    print(f"\nInput: `{path}`")
    print(f"\nReference: a={a:g} mm, b={b:.12g} mm, L={length:g} mm, E={young:g} MPa, load amplitude={amplitude:g}.")
    print(f"\nEquation ({equation}): normalization factor = {factor:.12g} 1/mm; reference displacement = {1/factor:.12g} mm.")
    print("\n| Quantity | Dimensional [mm] | Dimensionless | Display multiplier | From dimensional TXT | carrera_post reference | Published CUF | Difference from published [%] |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    for h,v,m,old,paper in zip(headers,raw,scales,legacy,published):
        normalized = v*factor
        shown = normalized*m
        label = h.replace("|", r"\|")
        print(f"| {label} | {v:.9e} | {normalized:.12g} | {m:g} | {shown:.6f} | {old:.6f} | {paper:.3f} | {100*(shown-paper)/paper:+.5f} |")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("refinement", "fem", "pc-paper"),
                        help="refinement: relative change; fem: signed error; pc-paper: PC reference validation")
    parser.add_argument("reference", type=Path,
                        help="coarser CSF-CUF/FEM3D report or FEM3D reference report")
    parser.add_argument("candidates", type=Path, nargs="*")
    parser.add_argument("--threshold", type=float,
                        help="percent tolerance (default 0.1 for refinement; 5 for fem)")
    args = parser.parse_args()
    if args.mode == "pc-paper":
        if args.candidates or args.threshold is not None:
            parser.error("pc-paper takes a single PC dimensional report")
        try:
            pc_paper_check(args.reference)
        except (OSError, ValueError) as exc:
            parser.error(str(exc))
        return
    if not args.candidates:
        parser.error("fem and refinement require at least one candidate")
    threshold = args.threshold if args.threshold is not None else (0.1 if args.mode == "refinement" else 5.0)
    if not math.isfinite(threshold) or threshold <= 0:
        parser.error("threshold must be positive and finite")
    try:
        model, headers, ref = read_report(args.reference)
        if args.mode == "fem" and model != "FEM3D":
            raise ValueError("fem mode requires a FEM3D reference")
        if any(v == 0 for v in ref):
            raise ValueError("relative error is undefined for a zero reference component")
        rows = []
        for path in args.candidates:
            candidate_model, candidate_headers, values = read_report(path)
            if candidate_headers != headers:
                raise ValueError(f"{path}: displacement criteria differ from reference")
            expected = "CSF-CUF" if args.mode == "fem" else model
            if candidate_model != expected:
                raise ValueError(f"{path}: expected {expected}, found {candidate_model}")
            if args.mode == "fem":
                errors = tuple(100 * (v-r)/r for v,r in zip(values,ref))
            else:
                errors = tuple(100 * abs(v-r)/abs(r) for v,r in zip(values,ref))
            rows.append((path,values,errors))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))

    labels = [h.replace("|", r"\|") for h in headers]
    print(f"# {HEADERS[headers].capitalize()} — {args.mode} comparison")
    print(f"\nReference: `{args.reference}`")
    print(f"\nThreshold: absolute percentage difference < {threshold:g}% for every component.")
    print("\n## Global displacement extrema [mm]\n")
    print("| Report | " + " | ".join(labels) + " |")
    print("|---|---:|---:|---:|")
    print(f"| `{args.reference}` | " + " | ".join(f"{v:.9e}" for v in ref) + " |")
    for path,values,_ in rows:
        print(f"| `{path}` | " + " | ".join(f"{v:.9e}" for v in values) + " |")
    print("\n## " + ("Signed error [%]" if args.mode == "fem" else "Absolute relative change [%]") + "\n")
    print("| Report | " + " | ".join(labels) + " |")
    print("|---|---:|---:|---:|")
    for path,_,errors in rows:
        print(f"| `{path}` | " + " | ".join(f"{e:.9f}" for e in errors) + " |")

if __name__ == "__main__":
    main()
