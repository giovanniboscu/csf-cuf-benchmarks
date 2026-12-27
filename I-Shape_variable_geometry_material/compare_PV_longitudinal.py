#!/usr/bin/env python3
"""Compare PV Navier and Lagrange with the same FEM3D reference (mm)."""
from pathlib import Path
import argparse
import csv
import numpy as np
from compare_PC_PV_TV import (
    load_cuf_field, load_fem3d, build_rows, _index_rows, COMPONENTS, plt,
    add_figure_selection, selected_figures,
)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("load", choices=["bending", "torsion"])
    parser.add_argument("--points", type=int, default=201)
    parser.add_argument("--output-dir", type=Path)
    add_figure_selection(parser)
    args = parser.parse_args()
    selected = selected_figures(parser, args.select)
    if args.points < 2:
        parser.error("--points must be >= 2")
    root = Path(__file__).resolve().parent
    load = args.load
    order = 18 if load == "bending" else 21
    stem = f"{load}_N{order}_E2_P6"
    pv = root / "output/PV"
    paths = {
        "Navier": pv / load / f"{load}_PV_eq3.cuf.npz",
        "Lagrange": pv / "longitudinal_FE" / stem / f"{load}_PV_N{order}_E2_P6_eq1.cuf.npz",
        "FEM3D": pv / f"fem_{load}/320_8_8/solution.npz",
    }
    for method, path in paths.items():
        if not path.is_file():
            parser.error(f"{method} checkpoint missing: {path}")
    nodes, elements, u, _, x0, x1 = load_fem3d(paths["FEM3D"])
    cases = {}
    for method in ("Navier", "Lagrange"):
        field = load_cuf_field(paths[method])
        if not np.allclose([field.x_start, field.x_end], [x0, x1], atol=1e-8, rtol=0):
            raise ValueError(f"{method}: longitudinal range mismatch")
        cases[method] = _index_rows(build_rows(field, nodes, elements, u, x0=x0, x1=x1, points=args.points))
    a, b = cases["Navier"], cases["Lagrange"]
    if set(a) != set(b):
        raise ValueError("Different sampling grids")
    out = args.output_dir or root / "plots_PV_longitudinal" / load
    out.mkdir(parents=True, exist_ok=True)
    records = []
    for key in sorted(a):
        row = {k: a[key][k] for k in ("track", "polygon", "vertex_id", "x_over_L", "csf_X_mm", "csf_Y_mm", "csf_Z_mm")}
        for c in COMPONENTS:
            row[f"fem3d_{c}"] = a[key][f"fem3d_{c}"]
            row[f"navier_{c}"] = a[key][f"cuf_{c}"]
            row[f"lagrange_{c}"] = b[key][f"cuf_{c}"]
        records.append(row)
    with (out / "profiles.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    tracks = sorted({r["track"] for r in records})
    saved = 0
    for track in tracks:
        rr = [r for r in records if r["track"] == track]
        for c in COMPONENTS:
            if f"{track}_{c}" not in selected:
                continue
            fig, ax = plt.subplots(figsize=(8.5, 5.4))
            x = [r["x_over_L"] for r in rr]
            for key, label, style, color in [
                ("fem3d", "FEM3D", "-", "black"),
                ("navier", "CSF-CUF Navier", "--", "C0"),
                ("lagrange", "CSF-CUF Lagrange E2 P6", "-.", "C1"),
            ]:
                ax.plot(x, [r[f"{key}_{c}"] for r in rr], linestyle=style, color=color, label=label)
            ax.axhline(0, color="0.6", linewidth=.7)
            ax.set(xlim=(0, 1), xlabel="x/L", ylabel=f"{c} [mm]", title=f"PV {load} – {track}")
            ax.grid(alpha=.25)
            ax.legend()
            fig.tight_layout()
            fig.savefig(out / f"{track}_{c}.webp", dpi=180, pil_kwargs={"lossless": True})
            plt.close(fig)
            saved += 1
    lines = ["| Component | Navier relative L2 [%] | Lagrange relative L2 [%] |",
             "|---|---:|---:|"]
    for c in COMPONENTS:
        ref = np.array([r[f"fem3d_{c}"] for r in records])
        den = np.linalg.norm(ref)
        vals = [100*np.linalg.norm(np.array([r[f"{m}_{c}"] for r in records])-ref)/den if den else float("nan") for m in ("navier","lagrange")]
        lines.append(f"| {c} | {vals[0]:.6f} | {vals[1]:.6f} |")
    summary = "\n".join(lines)+"\n"
    (out / "errors.md").write_text(summary)
    print(summary)
    print(f"Saved {saved} WebP plots, profiles.csv and errors.md in {out}")

if __name__ == "__main__":
    main()
