#!/usr/bin/env python3
"""Murín 2025, Case 1: validate biaxial bending without a new solve."""
import argparse
import csv
from pathlib import Path
import numpy as np

L = 0.1
F = 100.0
STEM = "biaxial_bending_eq1"


def samples(path):
    with path.open(newline="") as f:
        rows = [r for r in csv.DictReader(line for line in f if not line.startswith("#"))
                if r.get("record_type", "sample") == "sample"]
    if not rows:
        raise ValueError(f"No samples: {path}")
    return rows


def col(rows, key):
    a = np.array([float(r[key]) for r in rows])
    if not np.isfinite(a).all():
        raise ValueError(f"Nonfinite values in {key}")
    return a


def stress(x, y, z):
    # Both transverse loads are +100 N. Solver positive y,z are compressive.
    a = 0.01 - 0.05*x
    return -12*F*(L-x)*(y+z)/a**4/1e6  # MPa


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("output/biaxial_bending"))
    args = parser.parse_args()
    root = args.root
    result = []

    def add(source, quantity, unit, value=None, ref=None, reference="", notes="", *, kind=None):
        value = None if value is None else float(value)
        if kind is None:
            kind = "beam_comparison" if ref is not None else "diagnostic"
        if kind == "published_reference_only" and value is not None:
            raise ValueError("A published-only value cannot have a computed counterpart")
        comparable = value is not None and ref is not None and kind != "diagnostic"
        result.append(dict(source=source, quantity=quantity, unit=unit,
                           reference=reference, published_or_analytical=ref,
                           computed=value, absolute_error=abs(value-ref) if comparable else None,
                           relative_magnitude_error_pct=100*(abs(value)/abs(ref)-1)
                           if comparable and ref != 0 else None, notes=notes, comparison_kind=kind))
        shown = ref if value is None else value
        error = result[-1]["relative_magnitude_error_pct"]
        print(f"{source:28s} {quantity:44s} {shown: .10g} {unit}"
              + (f"  (difference {error:+.6f}%)" if error is not None else "")
              + f" [{kind}]")

    def metrics(source, s, ref):
        delta = s-ref
        add(source, "Relative discrete L2 error", "%", 100*np.linalg.norm(delta)/np.linalg.norm(ref),
            reference="Exact analytical biaxial beam stress, same coordinates", kind="analytical_comparison")
        add(source, "Maximum absolute error", "MPa", np.max(abs(delta)),
            reference="Exact analytical biaxial beam stress, same coordinates", kind="analytical_comparison")

    # The paper reports the two independent transverse load cases, which
    # are symmetry-equivalent. Linear superposition gives the same center
    # displacement component for the simultaneous pair of loads.
    centers = []
    for line in (root/"response_eq1.txt").read_text().splitlines():
        p = line.split()
        if len(p)==8 and p[4]=="center":
            centers.append(tuple(map(float, [p[1],p[2],p[3],p[5],p[6],p[7]])))
    tip = [r for r in centers if abs(r[0]-L)<1e-10 and abs(r[1])+abs(r[2])<1e-10]
    if len(tip)!=1 or not np.isfinite(tip).all():
        raise ValueError("Expected one finite centroidal free-end response")
    _,_,_,ux,uy,uz = tip[0]
    for name,value in (("y",uy),("z",uz)):
        add("Beam superposition", f"Tip displacement {name}", "mm", value*1000, 0.2743,
            reference="Derived from Murín Table 2, individual transverse loads",
            notes="Symmetry and linear superposition; not a published biaxial displacement.",
            kind="derived_beam_comparison")
    add("ANSYS, Table 2", "Published individual-load terminal deflection", "mm",
        ref=0.2740, reference="ANSYS, Table 2 p. 10", kind="published_reference_only",
        notes="No directly published biaxial displacement or extraction procedure.")
    add("Tip symmetry", "Absolute transverse component difference", "mm", abs(uy-uz)*1000, 0, kind="diagnostic")
    add("Tip symmetry", "Relative transverse component difference", "%", 100*abs(uy-uz)/((abs(uy)+abs(uz))/2), 0, kind="diagnostic")
    add("Tip symmetry", "Centroidal axial displacement", "mm", ux*1000, 0, kind="diagnostic")

    r = samples(root/"fig10b"/STEM/"figure_csv/sigma_xx_along_boundary.csv")
    ids = sorted({int(a["vertex_index"]) for a in r})
    if len(ids)!=4:
        raise ValueError("Expected four physical corner traces")
    roles = []
    for v in ids:
        rr = sorted((a for a in r if int(a["vertex_index"])==v), key=lambda a:float(a["x"]))
        x,y,z,s = (col(rr,k) for k in ("x","y","z","value")); s/=1e6
        if len(rr)!=201 or not np.allclose(x,np.linspace(0,L,201),rtol=0,atol=1e-10):
            raise ValueError("Expected 201 longitudinal samples per corner")
        half = (0.01-0.05*x)/2
        if not (np.allclose(abs(y),half) and np.allclose(abs(z),half)):
            raise ValueError("Vertex samples do not lie on the physical corners")
        ref = stress(x,y,z)
        if np.allclose(y+z,2*half):
            role, sign = "compression", -1
        elif np.allclose(y+z,-2*half):
            role, sign = "tension", 1
        elif np.allclose(y+z,0):
            role, sign = "neutral", 0
        else:
            raise ValueError("Unrecognized corner orientation")
        roles.append(role)
        source = f"Fig. 10b vertex {v} ({role})"
        if sign:
            mid = np.argmin(abs(x-0.05))
            peak = np.argmax(abs(s))
            label = "Murín p. 13" if sign<0 else "Symmetry of Murín p. 13"
            add(source,"Clamp stress","MPa",s[0],sign*120.,label)
            add(source,"Midspan stress","MPa",s[mid],sign*142.2,label)
            add(source,"Extreme sampled stress","MPa",s[peak],sign*142.2,label)
            add(source,"Position of extreme sampled stress","m",x[peak],0.05,label)
            add(source,"Free tip stress","MPa",s[-1],0,"Analytical beam")
            metrics(source,s,ref)
        else:
            add(source,"Maximum absolute neutral-corner stress","MPa",max(abs(s)),0,"Analytical beam")
    if sorted(roles)!=["compression","neutral","neutral","tension"]:
        raise ValueError("Missing physical corner roles")

    r = samples(root/"fig11b"/STEM/"transverse_x_0p05/figure_csv/sigma_xx_transverse.csv")
    x,y,z,s = (col(r,k) for k in ("x","y","z","value")); s/=1e6
    if len(r)!=14400 or not np.allclose(x,0.05):
        raise ValueError("Expected 14,400 interior midspan samples")
    ref = stress(x,y,z)
    source="Fig. 11b interior grid"
    for label,value,exact in (("Minimum",min(s),min(ref)),
                              ("Maximum",max(s),max(ref))):
        add(source,label+" interior stress","MPa",value,exact,
            "Exact analytical reference on the same sampled grid", kind="analytical_comparison")
    for label, published in (("minimum", -140.7), ("maximum", 140.7)):
        add(source, "Published solid-model "+label+" stress", "MPa",
            ref=published, reference="ANSYS p. 13 / Fig. 11b",
            kind="published_reference_only", notes="Section extrema; external sampling is not available.")
    metrics(source,s,ref)
    coords=np.round(np.column_stack((y,z)),12)
    index={tuple(p):i for i,p in enumerate(coords)}
    if len(index)!=len(r):
        raise ValueError("Duplicate map sample coordinate")
    mirrored=np.array([index[(-a,-b)] for a,b in coords])
    swapped=np.array([index[(b,a)] for a,b in coords])
    add(source,"Maximum central antisymmetry residual","MPa",max(abs(s+s[mirrored])),0, kind="diagnostic")
    add(source,"Maximum y-z interchange residual","MPa",max(abs(s-s[swapped])),0, kind="diagnostic")
    add(source,"Mean interior stress","MPa",np.mean(s),0, kind="diagnostic")

    for station,tag in ((0.0,"0"),(0.05,"0p05")):
        r=samples(root/"perimeters"/STEM/f"transverse_x_{tag}/perimeter/boundary/sampled_perimeter_fields.csv")
        x,y,z,s=(col(r,k) for k in ("x","y","z","sigma_xx")); s/=1e6
        if not np.allclose(x,station):
            raise ValueError("Incorrect perimeter station")
        source=f"Perimeter at x={station:g} m"
        # Exact analytical stress is evaluated on the same perimeter samples.
        # Solid-model extrema are reported separately above, without an error.
        ref=stress(x,y,z)
        for label,value,exact in (("Minimum",min(s),min(ref)),("Maximum",max(s),max(ref))):
            add(source,label+" sampled stress vs exact beam","MPa",value,exact,
                "Exact analytical reference at sampled perimeter points", kind="analytical_comparison")
        metrics(source,s,ref)

    output=root/"validation.csv"
    with output.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(result[0]))
        writer.writeheader(); writer.writerows(result)
    print("Written:",output)


if __name__=="__main__":
    main()
