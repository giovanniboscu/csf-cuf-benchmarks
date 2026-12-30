#!/usr/bin/env python3
"""Murín (2025), Case 1: physical model checks and Figures 6a–7b.

Only the reference curves use the paper's analytical definitions.
All computed geometry and material properties come from the CSF model.
No displacement checkpoint, load, constraint or solver case is required.
Units: metre, newton, pascal. CSF longitudinal z is the paper's x.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SHEAR_FACTOR = 5.0 / 6.0  # Murín's rectangular-section beam convention.
PAPER_TORSION_FACTOR = 0.140

PROPERTIES = (
    ("E_Pa", "young_modulus.webp", "Young's modulus E [GPa]", 1e-9),
    ("G_Pa", "shear_modulus.webp", "Shear modulus G [GPa]", 1e-9),
    ("A_m2", "area.webp", "Cross-sectional area [mm²]", 1e6),
    ("Iy_m4", "second_moment.webp", "Centroidal second moment [mm⁴]", 1e12),
    ("IT_m4", "torsion_constant.webp", "Saint-Venant torsion constant [mm⁴]", 1e12),
    ("EA_N", "fig6a.webp", "Axial stiffness EA [N]", 1.0),
    ("EIy_Nm2", "fig6b.webp", "Bending stiffness EI [N·m²]", 1.0),
    ("ksGA_N", "fig7a.webp", "Effective shear stiffness kₛGA [N]", 1.0),
    ("GIT_Nm2", "fig7b.webp", "Torsional stiffness GIₜ [N·m²]", 1.0),
)


def load_model(path):
    from csf.io.csf_reader import CSFReader
    from csf.io.csf_issues import CSFIssues
    result = CSFReader().read_file(str(path))
    if not result.ok or result.field is None:
        raise RuntimeError(CSFIssues.format_report(result.issues))
    return result.field


def sample_model(field, points):
    from csf.section_field import section_full_analysis

    start, end = float(field.s0.z), float(field.s1.z)
    if not np.allclose([start, end], [0.0, 0.1], atol=1e-12, rtol=0):
        raise ValueError("Murín Case 1 requires longitudinal stations 0 and 0.1 m")
    rows = []
    for x in np.linspace(start, end, points):
        x = float(x)
        section = field.section(x)
        entities = field.inspect_section_entities(x)
        if len(section.polygons) != 1 or len(entities) != 1:
            raise ValueError("This benchmark requires one homogeneous solid section")
        entity = entities[0]
        if entity.get("is_container", False):
            raise ValueError("This benchmark requires a solid section without holes")
        E = float(entity["weight_abs_z"])
        G = float(entity["shear_weight_abs_at_z"])
        area_data = field.section_area_by_weight(x)
        A = float(area_data["total_area_geometric"])
        EA = float(area_data["total_area"])
        analysis = section_full_analysis(section)
        # Native weighted properties: weight = E, shear_weight = G.
        # In this specific one-material section the weighted moments can
        # be divided by E (or G) to recover their geometric counterparts.
        # CSF transverse X,Y correspond to paper transverse y,z.
        EIy = float(analysis["Ix"])
        EIz = float(analysis["Iy"])
        GIT = float(analysis["J_s_vroark"])
        fidelity = float(analysis["J_s_vroark_fidelity"])
        if not np.isfinite([E, G, A, EA, EIy, EIz, GIT, fidelity]).all():
            raise ValueError(f"Nonfinite property at x={x:g}")
        if min(E, G, A, EA, EIy, EIz, GIT) <= 0:
            raise ValueError(f"Nonpositive property at x={x:g}")
        if not np.isclose(EA, E*A, rtol=1e-10, atol=0):
            raise ValueError(f"Area weighting is inconsistent with E at x={x:g}")
        if not np.isclose(float(analysis["A"]), EA, rtol=1e-10, atol=0):
            raise ValueError(f"Full sectional analysis uses inconsistent weighting at x={x:g}")
        if not np.isclose(fidelity, 1.0, atol=1e-10, rtol=0):
            raise ValueError(f"Roark equivalent-rectangle fidelity is not 1 at x={x:g}")
        rows.append(dict(
            x_m=x, E_Pa=E, G_Pa=G, A_m2=A, Iy_m4=EIy/E,
            Iz_m4=EIz/E, IT_m4=GIT/G,
            Cy_m=float(analysis["Cx"]), Cz_m=float(analysis["Cy"]),
            poisson_from_E_G=E/(2*G)-1,
            EA_N=EA, EIy_Nm2=EIy, EIz_Nm2=EIz, GA_N=G*A,
            ksGA_N=SHEAR_FACTOR*G*A, GIT_Nm2=GIT,
            roark_fidelity=fidelity,
        ))
    return rows


def add_reference(rows):
    """Independent paper formulas (unrounded products, not polynomial print rounding)."""
    for r in rows:
        x = r["x_m"]
        a = 0.01 - 0.05*x
        E = 4.8e11 - 4.11e12*x
        G = 2.0e11 - 1.74e12*x
        A = a*a
        I = a**4/12.0
        IT = PAPER_TORSION_FACTOR*a**4
        values = dict(
            E_Pa=E, G_Pa=G, A_m2=A, Iy_m4=I, Iz_m4=I, IT_m4=IT,
            Cy_m=0.0, Cz_m=0.0, poisson_from_E_G=E/(2*G)-1,
            EA_N=E*A, EIy_Nm2=E*I, EIz_Nm2=E*I, GA_N=G*A,
            ksGA_N=SHEAR_FACTOR*G*A, GIT_Nm2=G*IT,
        )
        for name, value in values.items():
            r["paper_"+name] = value
            if value != 0:
                r["error_pct_"+name] = 100*(r[name]-value)/abs(value)


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def save_outputs(rows, out):
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out/"section_properties.csv", rows)
    def series(name):
        return np.array([r[name] for r in rows])
    x = series("x_m")

    for key, filename, ylabel, scale in PROPERTIES:
        fig, ax = plt.subplots(figsize=(7, 4.3), constrained_layout=True)
        ax.plot(x, series(key)*scale, label="CSF (Roark)" if key in
                ("IT_m4", "GIT_Nm2") else "CSF", lw=2)
        ax.plot(x, series("paper_"+key)*scale, "--", lw=1.5,
                label="Murín (2025), analytical reference")
        ax.set(xlabel="x [m]", ylabel=ylabel, xlim=(x[0], x[-1]))
        ax.grid(True, alpha=0.25)
        ax.legend()
        fig.savefig(out/filename, dpi=240)
        plt.close(fig)

    validation = []
    for key in ("E_Pa", "G_Pa", "A_m2", "Iy_m4", "Iz_m4", "IT_m4",
                "EA_N", "EIy_Nm2", "EIz_Nm2", "GA_N", "ksGA_N", "GIT_Nm2"):
        computed, reference = series(key), series("paper_"+key)
        error = computed-reference
        rel = 100*error/np.abs(reference)
        worst = int(np.argmax(np.abs(rel)))
        validation.append(dict(
            quantity=key, computed_start=computed[0], published_formula_start=reference[0],
            computed_end=computed[-1], published_formula_end=reference[-1],
            relative_L2_pct=100*np.linalg.norm(error)/np.linalg.norm(reference),
            max_abs_relative_error_pct=abs(rel[worst]), max_error_x_m=x[worst],
            max_abs_error=np.max(np.abs(error)),
        ))
    write_csv(out/"validation.csv", validation)
    return validation


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", type=Path, default=Path("models/geometry.yaml"))
    parser.add_argument("--output-dir", type=Path, default=Path("output/section_properties"))
    parser.add_argument("--points", type=int, default=201)
    args = parser.parse_args()
    if args.points < 2:
        parser.error("--points must be at least 2")
    rows = sample_model(load_model(args.model), args.points)
    add_reference(rows)
    validation = save_outputs(rows, args.output_dir)
    print(f"{'Quantity':15s} {'Start':>15s} {'End':>15s} {'Max error [%]':>16s}")
    for r in validation:
        print(f'{r["quantity"]:15s} {r["computed_start"]:15.8g} '
              f'{r["computed_end"]:15.8g} {r["max_abs_relative_error_pct"]:16.8g}')
    print(f"Outputs: {args.output_dir}")


if __name__ == "__main__":
    main()
