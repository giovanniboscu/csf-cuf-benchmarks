#!/usr/bin/env python3
"""Murín (2025), Case 1, uniaxial bending: reproducible numerical validation.

Run from the benchmark directory after generating figures 8b, 10a, 11a and
the boundary perimeter exports at x=0 and x=0.05 m.
No curve digitization, no new solve, no interpolated stress recovery.
"""
import argparse
import csv
from pathlib import Path
import numpy as np

CASE = "bending_eq1"
L, F = 0.1, 100.0

def read_samples(path):
    with path.open(newline="") as stream:
        return [r for r in csv.DictReader(line for line in stream if not line.startswith("#"))
                if r.get("record_type", "sample") == "sample"]

def column(rows, name):
    return np.array([float(r[name]) for r in rows])

def stress_reference(x, y):
    # Paper p. 13: M=F(L-x); square I=a^4/12; our load is +y.
    a = 0.01 - 0.05*x
    return -F*(L-x)*y/(a**4/12)/1e6  # MPa

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--perimeter-dir", type=Path, default=Path("output/bending/perimeters"))
    parser.add_argument("--figures-only", action="store_true",
                        help="Skip the separate perimeter validation explicitly")
    args = parser.parse_args()
    root = args.root
    out = root/"output"/"bending"/"validation.csv"
    results = []

    def add(source, quantity, unit, value=None, ref=None, reference="", notes="", *, kind=None):
        value = None if value is None else float(value)
        if kind is None:
            kind = "beam_comparison" if ref is not None else "diagnostic"
        if kind == "published_reference_only" and value is not None:
            raise ValueError("A published-only value cannot have a computed counterpart")
        comparable = value is not None and ref is not None and kind != "diagnostic"
        results.append(dict(source=source, quantity=quantity, unit=unit,
                            reference=reference, published_or_analytical=ref,
                            computed=value, absolute_error=abs(value-ref) if comparable else None,
                            relative_magnitude_error_pct=100*(abs(value)/abs(ref)-1)
                            if comparable and ref != 0 else None, notes=notes,
                            comparison_kind=kind))

    def error_metrics(source, label, values, reference):
        delta = values-reference
        add(source, label+" relative L2 error", "%", 100*np.linalg.norm(delta)/np.linalg.norm(reference),
            reference="Paper p. 13, exact square section", kind="analytical_comparison")
        add(source, label+" maximum absolute error", "MPa", np.max(np.abs(delta)),
            reference="Paper p. 13, exact square section", kind="analytical_comparison")

    r = read_samples(root/"output/bending/fig8b"/CASE/"longitudinal_line_y_0.0_z_0.0"/
                     "sampled_longitudinal_line_fields.csv")
    x, u = column(r,"x"), column(r,"uy")*1000
    assert len(r)==201 and np.allclose(x,np.linspace(0,L,201))
    assert np.allclose(column(r,"y"),0) and np.allclose(column(r,"z"),0)
    add("Table 2 / Fig. 8b", "Tip transverse displacement", "mm", u[-1], 0.2743, "Murin, Table 2 p. 10")
    add("Table 2 / Fig. 8b", "Published solid-model terminal deflection", "mm",
        ref=0.2740, reference="ANSYS, Table 2 p. 10", kind="published_reference_only",
        notes="Distributed end load; external displacement extraction is not specified.")

    r = read_samples(root/"output/bending/fig10a"/CASE/"figure_csv/sigma_xx_along_boundary.csv")
    for vertex in (1,2):
        v = [a for a in r if int(a["vertex_index"])==vertex]
        x, y, s = column(v,"x"), column(v,"y"), column(v,"value")/1e6
        assert len(v)==201 and np.allclose(x,np.linspace(0,L,201))
        assert np.allclose(y,(0.01-0.05*x)/2)
        ref = stress_reference(x,y)
        source = f"Fig. 10a vertex {vertex}"
        mid = np.argmin(abs(x-0.05))
        idx = np.argmin(s)
        add(source,"Clamp compressive stress","MPa",s[0],-60.0,"Murin, p. 13")
        add(source,"Midspan compressive stress","MPa",s[mid],-71.1,"Murin, p. 13")
        add(source,"Free tip stress","MPa",s[-1],0.0,"Paper formula, p. 13",
            "Local end effect; relative percentage undefined for zero reference")
        add(source,"Minimum sampled stress","MPa",s[idx],-71.1,"Murin, p. 13")
        add(source,"Location of minimum sampled stress","m",x[idx],0.05,"Murin, p. 13")
        error_metrics(source,"All 201 stations",s,ref)

    r = read_samples(root/"output/bending/fig11a"/CASE/"transverse_x_0p05/figure_csv/sigma_xx_transverse.csv")
    x,y,z,s = (column(r,k) for k in ("x","y","z","value")); s/=1e6
    assert len(r)==120*120 and np.allclose(x,0.05)
    ref = stress_reference(x,y)
    source = "Fig. 11a interior grid"
    add(source,"Minimum interior cell stress","MPa",min(s),min(ref),"Paper formula, same sampled coordinates", kind="analytical_comparison")
    add(source,"Maximum interior cell stress","MPa",max(s),max(ref),"Paper formula, same sampled coordinates", kind="analytical_comparison")
    error_metrics(source,"All 14400 interior samples",s,ref)
    # Pair points with reflected y and unchanged z. Sorting avoids reliance
    # on the traversal order of the file.
    coords = np.round(np.column_stack((y,z)),12)
    index = {tuple(p):i for i,p in enumerate(coords)}
    assert len(index)==len(r)
    mirrored = np.array([index[(-a,b)] for a,b in coords])
    add(source,"Maximum antisymmetry residual","MPa",np.max(abs(s+s[mirrored])),
        notes="sigma(y,z)+sigma(-y,z); ideal zero")
    add(source,"Mean interior stress","MPa",np.mean(s),notes="Ideal zero for pure bending")

    if not args.figures_only:
        for station, tag in ((0.0,"0"),(0.05,"0p05")):
            path=root/args.perimeter_dir/CASE/f"transverse_x_{tag}/perimeter/boundary/sampled_perimeter_fields.csv"
            r=read_samples(path)
            assert np.allclose(column(r,"x"),station)
            s=column(r,"sigma_xx")/1e6
            label=f"Perimeter at x={station:g} m"
            add(label,"Minimum sampled compressive stress","MPa",min(s),
                notes="Perimeter extremum, not the vertex trace of Fig. 10a")
            add(label,"Maximum sampled tensile stress","MPa",max(s),
                notes="Computed perimeter extremum")
            if station==0.05:
                add(label, "Published solid-model minimum stress", "MPa",
                    ref=-70.97, reference="ANSYS, p. 13 / Fig. 11a",
                    kind="published_reference_only", notes="Section extremum; different sampling.")
                add(label, "Published solid-model maximum stress", "MPa",
                    ref=70.97, reference="ANSYS, p. 13 / Fig. 11a",
                    kind="published_reference_only", notes="Section extremum; different sampling.")
    else:
        print("Perimeter validation explicitly skipped (--figures-only).")

    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(results[0]))
        writer.writeheader(); writer.writerows(results)
    for r in results:
        value = r["computed"] if r["computed"] is not None else r["published_or_analytical"]
        print(f"{r['source']:28s} {r['quantity']:33s} {value: .9g} {r['unit']} [{r['comparison_kind']}]")
    print(f"Written: {out}")

if __name__=="__main__":
    main()
