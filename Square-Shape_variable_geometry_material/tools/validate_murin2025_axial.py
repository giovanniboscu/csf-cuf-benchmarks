#!/usr/bin/env python3
"""Validate Murin 2025 Case 1 axial-tension outputs; no structural re-solve."""
import argparse
import csv
import math
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--section-csv", type=Path, default=Path(
        "output/axial/section_average/axial_section_average.csv"))
    parser.add_argument("--tip-dir", type=Path, default=Path(
        "output/axial/tip_map/axial_eq1/transverse_x_0p1/figure_csv"))
    parser.add_argument("--output", type=Path, default=Path(
        "output/axial/validation.csv"))
    args = parser.parse_args()
    with args.section_csv.open() as f:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    if len(rows) != 201 or any(abs(r["x_m"] - i*0.0005) > 1e-10
                               for i, r in enumerate(rows)):
        raise ValueError("Expected 201 equally spaced stations from 0 to 0.1 m")
    if any(not math.isfinite(v) for r in rows for v in r.values()):
        raise ValueError("Non-finite sectional value")
    result = []

    def add(source, quantity, unit, computed=None, reference=None, *,
            kind=None, notes=""):
        if kind is None:
            kind = "comparison" if reference is not None else "diagnostic"
        if kind == "published_reference_only" and computed is not None:
            raise ValueError("A published-only value cannot have a computed counterpart")
        error = (None if computed is None or reference in (None, 0)
                 or kind in ("published_reference_only", "diagnostic")
                 else 100*(computed-reference)/abs(reference))
        result.append(dict(source=source, quantity=quantity, unit=unit,
                           reference=reference, computed=computed, signed_error_pct=error,
                           comparison_kind=kind, notes=notes))
        value = reference if computed is None else computed
        print(f"{source:28s} {quantity:46s} {value:.10g} {unit}"
              + (f"  (difference {error:+.6f}%)" if error is not None else "")
              + (f" [{kind}]" if kind != "comparison" else ""))

    tip = rows[-1]
    add("Murín, Table 2", "Tip section-mean displacement", "mm",
        tip["ux_mean_m"]*1e3, 0.001167, kind="beam_comparison")
    add("Analytical beam", "Tip section-mean displacement", "mm",
        tip["ux_mean_m"]*1e3, tip["ux_beam_reference_m"]*1e3,
        kind="analytical_comparison")
    add("ANSYS, Table 2", "Published terminal axial displacement", "mm",
        reference=0.00170, kind="published_reference_only",
        notes="The value is printed in Table 2; Fig. 8a ends near 0.0012 mm. No error is evaluated.")
    add("Local response", "Tip center displacement", "mm",
        tip["ux_center_m"]*1e3, kind="diagnostic",
        notes="Local point-load response; no published center-displacement reference.")

    for x, published in [(0,1.0), (0.05,1.78), (0.08,2.78), (0.1,4.0)]:
        r = rows[round(x/0.0005)]
        q = f"Section-mean stress at x={x:g} m"
        add("Murín, p. 13 / Fig. 9", q, "MPa", r["sigma_xx_mean_Pa"]/1e6, published,
            kind="beam_comparison")
        add("Analytical beam", q, "MPa", r["sigma_xx_mean_Pa"]/1e6,
            r["sigma_xx_beam_reference_Pa"]/1e6, kind="analytical_comparison")
        if x in (0.05,0.08):
            add("ANSYS, p. 13 / Fig. 9", q, "MPa", r["sigma_xx_mean_Pa"]/1e6,
                {0.05:1.77,0.08:2.79}[x], kind="published_solid_comparison",
                notes="Paper p. 13 reports uniform stress over these interior sections.")

    for q, key, ref, scale, unit in [
        ("Section-mean axial displacement", "ux_mean_m", "ux_beam_reference_m", 1e3, "mm"),
        ("Section-mean normal stress", "sigma_xx_mean_Pa", "sigma_xx_beam_reference_Pa", 1e-6, "MPa")]:
        d = [r[key]-r[ref] for r in rows]
        norm = math.sqrt(sum(v*v for v in d)/sum(r[ref]**2 for r in rows))*100
        i = max(range(len(d)), key=lambda j: abs(d[j]))
        add("201 stations / analytical", q+" relative L2 error", "%", norm, kind="analytical_comparison")
        add("201 stations / analytical", q+" max absolute error", unit, abs(d[i])*scale, kind="analytical_comparison")
        add("201 stations / analytical", q+" max error location", "m", rows[i]["x_m"], kind="analytical_comparison")

    forces = [r["axial_resultant_N"] for r in rows]
    add("Equilibrium, 201 stations", "Minimum axial resultant", "N", min(forces), 100, kind="equilibrium")
    add("Equilibrium, 201 stations", "Maximum axial resultant", "N", max(forces), 100, kind="equilibrium")
    add("Equilibrium, 201 stations", "Maximum absolute resultant error", "N",
        max(abs(v-100) for v in forces), kind="equilibrium")

    for name, scale, unit in [("ux",1e3,"mm"), ("sigma_xx",1e-6,"MPa")]:
        with (args.tip_dir / f"{name}_transverse.csv").open() as f:
            samples = [r for r in csv.DictReader(line for line in f if not line.startswith("#"))
                       if r["record_type"] == "sample"]
        if len(samples) != 14400 or any(abs(float(r["x"])-0.1)>1e-10 for r in samples):
            raise ValueError(f"Expected 14,400 free-end interior samples for {name}")
        values = [float(r["value"])*scale for r in samples]
        if not all(map(math.isfinite, values)):
            raise ValueError(f"Non-finite tip map values for {name}")
        for label, value in [("minimum",min(values)),("maximum",max(values)),
                             ("grid mean",sum(values)/len(values))]:
            add("Tip map / 14,400 samples", f"{name} {label}", unit, value)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(result[0]))
        writer.writeheader()
        writer.writerows(result)
    print("Written:", args.output)


if __name__ == "__main__":
    main()
