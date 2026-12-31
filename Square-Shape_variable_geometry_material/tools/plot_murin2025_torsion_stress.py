#!/usr/bin/env python3
"""Murín 2025, Case 1, Fig. 12 from all polygon-side field samples."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SIDES = ("bottom_xy", "top_xy", "left_xz", "right_xz")
PUBLISHED = {"Murín, p. 13": {0.:4.81, .05:11.40, .08:22.27, .1:38.48},
             "ANSYS, Fig. 12/13": {.05:11.3, .08:22.3}}


def extract(path):
    stations = defaultdict(lambda: defaultdict(list))
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            x,y,z,txy,txz = (float(r[k]) for k in ("x","y","z","tau_xy","tau_xz"))
            if not np.isfinite([x,y,z,txy,txz]).all():
                raise ValueError("Nonfinite field sample")
            h = (.01-.05*x)/2
            side = None
            if abs(y)<1e-10 and abs(z+h)<1e-10: side,t = SIDES[0],txy
            elif abs(y)<1e-10 and abs(z-h)<1e-10: side,t = SIDES[1],txy
            elif abs(z)<1e-10 and abs(y+h)<1e-10: side,t = SIDES[2],txz
            elif abs(z)<1e-10 and abs(y-h)<1e-10: side,t = SIDES[3],txz
            if side: stations[x][side].append((r["point"],r["polygon_index"],t/1e6))
    xs=sorted(stations)
    if len(xs)<2 or not np.isclose(xs[0],0) or not np.isclose(xs[-1],.1):
        raise ValueError("Expected complete longitudinal sampling")
    rows=[]; raw=[]
    for x in xs:
        side_data=stations[x]
        values=[]
        for side in SIDES:
            samples=side_data.get(side,[])
            if not samples or len({p for p,_,_ in samples})!=len(samples):
                raise ValueError(f"Missing or duplicate polygon-side identities at x={x}, {side}")
            t=np.array([v for _,_,v in samples])
            for point,polygon,v in samples:
                raw.append([x,side,point,polygon,v])
            values.append(t)
        xy=np.concatenate([abs(t) for t in values[:2]])
        xz=np.concatenate([abs(t) for t in values[2:]])
        means=[np.mean(t) for t in values]
        jumps=[np.ptp(t) for t in values]
        ref=4.81/(.01-.05*x)**3/1e6
        rows.append([x,ref,np.mean([np.mean(abs(t)) for t in values[:2]]),xy.min(),xy.max(),
                     np.mean([np.mean(abs(t)) for t in values[2:]]),xz.min(),xz.max(),*means,*jumps,
                     *[len(t) for t in values]])
    return np.array(rows),raw


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fields",type=Path,default=Path("output/torsion/fig12/fields.csv"))
    p.add_argument("--output-dir",type=Path)
    a=p.parse_args()
    out=a.output_dir or a.fields.parent
    out.mkdir(parents=True,exist_ok=True)
    d,raw=extract(a.fields)
    x=d[:,0]
    names=["x_m","murin_MPa","tau_xy_mean_abs_MPa","tau_xy_min_abs_MPa","tau_xy_max_abs_MPa",
           "tau_xz_mean_abs_MPa","tau_xz_min_abs_MPa","tau_xz_max_abs_MPa",
           *[s+"_signed_mean_MPa" for s in SIDES],*[s+"_jump_MPa" for s in SIDES],
           *[s+"_count" for s in SIDES]]
    np.savetxt(out/"shear_along_beam.csv",d,header=",".join(names),comments="",delimiter=",",fmt="%.15g")
    with (out/"shear_interface_samples.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["x_m","side","point","polygon_index","signed_stress_MPa"]);w.writerows(raw)
    fig,ax=plt.subplots(figsize=(8,5))
    ax.plot(x,d[:,1],"k--",label="Murín - beam solution")
    ax.plot(x,d[:,2],label="CSF-CUF - mean |τxy| at side midpoints")
    ax.fill_between(x,d[:,3],d[:,4],alpha=.2,label="CSF-CUF - sampled range")
    ax.scatter([.05,.08],[11.3,22.3],facecolors="none",edgecolors="red",zorder=4,label="ANSYS - published section maxima")
    ax.set(xlabel="x [m]",ylabel="Shear stress magnitude [MPa]",title="Case 1 - torsion, Fig. 12")
    ax.grid(alpha=.25);ax.legend();fig.tight_layout()
    fig.savefig(out/"fig12_shear.png",dpi=220);plt.close(fig)
    with (out/"fig12_comparison.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["reference","x_m","published_MPa","computed_mean_MPa","computed_min_MPa","computed_max_MPa","relative_error_pct","comparison_kind"])
        for src,refs in PUBLISHED.items():
            for pos,ref in refs.items():
                j=np.argmin(abs(x-pos))
                if not np.isclose(x[j],pos,rtol=0,atol=1e-10):
                    raise ValueError(f"Missing station {pos}")
                if src.startswith("ANSYS"):
                    w.writerow([src,pos,ref,None,None,None,None,"published_reference_only"])
                    print(f"{src:22s} x={pos:.3f} m: {ref:.6f} MPa [published section maximum]")
                    continue
                v=d[j,2];err=100*(v/ref-1)
                w.writerow([src,pos,ref,v,d[j,3],d[j,4],err,"beam_comparison"])
                print(f"{src:22s} x={pos:.3f} m: {v:.6f} MPa ({err:+.4f}%), range [{d[j,3]:.6f}, {d[j,4]:.6f}]")
    print("Stations:",len(x))
    print("Polygon-side samples per side:",np.unique(d[:,16:20]).astype(int))
    if np.min(d[:,16:20])<2:
        print("NOTE: some midpoints have only one sampled polygon side; no interface jump assessment there.")
    print("Relative discrete L2 error vs Murín:",100*np.linalg.norm(d[:,2]-d[:,1])/np.linalg.norm(d[:,1]),"%")
    print("Maximum interface jump |tau_xy|:",np.max(d[:,12:14]),"MPa")
    print("Maximum interface jump |tau_xz|:",np.max(d[:,14:16]),"MPa")
    print("Maximum difference of xy/xz mean magnitudes:",np.max(abs(d[:,2]-d[:,5])),"MPa")
    print("Outputs:",out)


if __name__=="__main__":
    main()
