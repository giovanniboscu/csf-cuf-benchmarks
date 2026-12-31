#!/usr/bin/env python3
"""Murín 2025 Case 1, Fig. 8c and Table 2, from exported CSF-CUF fields."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def reference(x):
    # Equation (18), M=1 N m and I_T=0.140 a^4 (paper).
    q, w = np.polynomial.legendre.leggauss(64)
    t = x * (q + 1) / 2
    return x / 2 * np.sum(w / ((2e11 - 1.74e12*t)*0.140*(0.01-0.05*t)**4))


def extract(path):
    stations = defaultdict(dict)
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            x, y, z, uy, uz = (float(r[k]) for k in ("x","y","z","uy","uz"))
            if not np.isfinite([x,y,z,uy,uz]).all():
                raise ValueError("Nonfinite field sample")
            key = (round(y, 12), round(z, 12))
            u = np.array([uy, uz])
            if key in stations[x] and not np.allclose(stations[x][key],u,rtol=1e-5,atol=1e-10):
                raise ValueError(f"Inconsistent coincident displacement at x={x}, {key}")
            stations[x][key] = u
    xs = sorted(stations)
    if len(xs) < 2 or not np.isclose(xs[0],0) or not np.isclose(xs[-1],0.1):
        raise ValueError("Expected complete longitudinal sampling from 0 to 0.1 m")
    rows = []
    for x in xs:
        pts = stations[x]
        h = (0.01-0.05*x)/2
        center = pts.get((0.,0.))
        if center is None:
            raise ValueError(f"Missing section center at x={x}")
        def angle(y,z):
            key = (round(y,12),round(z,12))
            if key not in pts:
                raise ValueError(f"Missing physical point {key} at x={x}")
            uy,uz = pts[key]-center
            return (y*uz-z*uy)/(y*y+z*z)
        corners = np.array([angle(y,z) for y,z in [(-h,-h),(h,-h),(h,h),(-h,h)]])
        mids = np.array([angle(y,z) for y,z in [(0,-h),(h,0),(0,h),(-h,0)]])
        rows.append([x,x/0.1,reference(x),corners.mean(),mids.mean(),*corners,*mids])
    return np.array(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fields", type=Path, default=Path("output/torsion/fig8c/fields.csv"))
    p.add_argument("--output-dir", type=Path)
    a = p.parse_args()
    out = a.output_dir or a.fields.parent
    out.mkdir(parents=True,exist_ok=True)
    data = extract(a.fields)
    headers = ["x_m","x_over_L","murin_rad","corners_mean_rad","side_midpoints_mean_rad",
               "corner_SW_rad","corner_SE_rad","corner_NE_rad","corner_NW_rad",
               "mid_bottom_rad","mid_right_rad","mid_top_rad","mid_left_rad"]
    np.savetxt(out/"rotation.csv",data,delimiter=",",header=",".join(headers),comments="",fmt="%.15g")
    fig,ax = plt.subplots(figsize=(8,5))
    x = data[:,0]
    ax.plot(x,data[:,2],color="black",linestyle="--",label="Murín, Eq. (18)")
    ax.plot(x,data[:,3],label="CSF-CUF - local corner mean")
    ax.plot(x,data[:,4],label="CSF-CUF - local side-midpoint mean")
    ax.scatter([0.1],[0.00583],marker="o",facecolors="none",edgecolors="red",zorder=4,label="ANSYS - published tip twist (Table 2)")
    ax.set(xlabel="x [m]",ylabel="Angle [rad]",title="Beam twist and local rotation measures")
    ax.ticklabel_format(axis="y",style="sci",scilimits=(0,0))
    ax.grid(alpha=.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out/"fig8c_rotation.png",dpi=220)
    plt.close(fig)
    with (out/"table2_rotation.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["quantity","reference","published_rad","computed_rad",
                    "relative_error_pct","comparison_kind"])
        for ref,r in (("Murín, Table 2",0.00591),("ANSYS, Table 2",0.00583)):
            w.writerow(["Published terminal twist",ref,r,None,None,"published_reference_only"])
            print(f"{ref:18s}: {r:.10g} rad [published reference]")
        for label,i in (("Local corner mean",3),("Local side-midpoint mean",4)):
            v=data[-1,i]
            w.writerow([label,None,None,v,None,"diagnostic"])
            print(f"{label:25s}: {v:.10g} rad [local rotation]")
    print(f"Stations: {len(data)}")
    print(f"Outputs: {out}")


if __name__ == "__main__":
    main()
