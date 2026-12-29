#!/usr/bin/env python3
"""Compare LE22, L150-L100 and optional additional cases against FEM3D.

CSV columns: x_m, w_mm, sigma_left_MPa, sigma_right_MPa.
The norms integrate the piecewise-linear one-sided fields on a common grid.
Figures show absolute errors; numerical output retains mm and MPa.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FormatStrFormatter

HEADER = ["x_m", "w_mm", "sigma_left_MPa", "sigma_right_MPa"]

def read_profile(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        header = [s.strip().lstrip("# ").strip() for s in next(csv.reader(f))]
    if header != HEADER:
        raise ValueError(f"{path}: expected {HEADER}, found {header}")
    a = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    if a.shape[0] < 2 or a.shape[1] != 4 or not np.isfinite(a).all():
        raise ValueError(f"{path}: invalid profile")
    if np.any(np.diff(a[:,0]) <= 0):
        raise ValueError(f"{path}: longitudinal coordinates must be strictly increasing")
    if not np.allclose(a[[0,-1],0], [0.,1.], rtol=0, atol=1e-12):
        raise ValueError(f"{path}: expected complete C-beam profile on [0,1] m")
    # Normalize endpoint round-off only; interior coordinates stay unchanged.
    a[[0,-1],0] = [0.,1.]
    return a

def endpoints(p, x):
    """Traces of (w, axial stress) at both ends of each common interval."""
    xp = p[:,0]
    i = np.searchsorted(xp, x[:-1], side="right") - 1
    if np.any(i < 0) or np.any(i >= len(xp)-1):
        raise ValueError("Common grid outside profile coverage")
    h = xp[i+1] - xp[i]
    t0 = (x[:-1]-xp[i])/h
    t1 = (x[1:]-xp[i])/h
    left = p[i][:,[1,3]]      # displacement and RIGHT stress limit
    right = p[i+1][:,[1,2]]   # displacement and LEFT stress limit
    return (left+(right-left)*t0[:,None],
            left+(right-left)*t1[:,None])

def integral_sq(x, a, b):
    """Exact integral of the squared piecewise-linear reconstruction."""
    return np.sum(np.diff(x)[:,None]*(a*a+a*b+b*b)/3, axis=0)

def absolute_polyline(x, a, b):
    """Exact absolute value of interval-wise linear differences.

    Insert zero crossings and break each interval with NaN, avoiding
    visual interpolation between the two one-sided stress limits.
    """
    crosses = ((a < 0) & (b > 0)) | ((a > 0) & (b < 0))
    u = np.full(a.shape, .5)
    u[crosses] = a[crosses]/(a[crosses]-b[crosses])
    midx = x[:-1] + np.diff(x)*u
    midy = np.abs(a+(b-a)*u)
    midy[crosses] = 0.
    gap = np.full(a.shape, np.nan)
    return (np.column_stack((x[:-1],midx,x[1:],gap)).ravel(),
            np.column_stack((np.abs(a),midy,np.abs(b),gap)).ravel())

def calculate(profiles, reference):
    x = np.unique(np.concatenate([reference[:,0],*[p[:,0] for p in profiles]]))
    r0,r1 = endpoints(reference,x)
    denominator = integral_sq(x,r0,r1)
    if np.any(denominator <= 0):
        raise ValueError("Zero reference norm")
    results = []
    for p in profiles:
        a,b = endpoints(p,x)
        d0,d1 = a-r0,b-r1
        e2 = integral_sq(x,d0,d1)
        rel = 100*np.sqrt(e2/denominator)
        rms = np.sqrt(e2/(x[-1]-x[0]))
        maximum = np.maximum(np.max(np.abs(d0),axis=0),
                             np.max(np.abs(d1),axis=0))
        results.append((d0,d1,rel,rms,maximum))
    return x,results

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("le22",type=Path)
    parser.add_argument("enriched",type=Path)
    parser.add_argument("fem3d",type=Path)
    parser.add_argument("--out",type=Path,default=Path("output/fig9_errors_vs_fem3d"))
    parser.add_argument("--add-case", nargs=2, action="append", default=[],
                        metavar=("LABEL", "CSV"), help="Append a CUF profile (repeatable)")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    x,results=calculate([read_profile(args.le22),read_profile(args.enriched)] +
                        [read_profile(path) for _,path in args.add_case],
                        read_profile(args.fem3d))
    labels=["CUF LE22","CUF L150-L100"] + [label for label,_ in args.add_case]
    palette=[("#cc3743","-"),("#2254bf",(0,(3,2))),("#8a489b","-."),("#058145",":")]
    styles=[palette[i % len(palette)] for i in range(len(labels))]
    rows=[]
    for label,(_,_,rel,rms,maximum) in zip(labels,results):
        row={"model":label,"reference":"FEM3D H20 S50",
             "w_L2_pct":rel[0],"stress_L2_pct":rel[1],
             "w_RMS_mm":rms[0],"stress_RMS_MPa":rms[1],
             "w_max_abs_mm":maximum[0],"stress_max_abs_MPa":maximum[1]}
        rows.append(row)
        print(f"{label}: displacement L2 = {rel[0]:.6f}%; stress L2 = {rel[1]:.6f}%")
    with (args.out/"metrics_vs_fem3d.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    for k,key in enumerate(("displacement","axial stress")):
        base=results[0][2][k]
        for label, result in zip(labels[1:],results[1:]):
            enriched=result[2][k]
            if base>0:
                print(f"{label}: {key} L2 error reduction vs LE22: {100*(base-enriched)/base:.6f}%")
    print(f"Common grid: {len(x)} points")
    with matplotlib.rc_context({"font.family":"DejaVu Sans","font.size":10,
                                 "axes.linewidth":.65,"pdf.fonttype":42}):
        for name,limits in [("errors_full_span",(0.,1.)),("errors_midspan",(.4,.6))]:
            fig,axes=plt.subplots(2,1,figsize=(5.9,8.85),layout="constrained")
            for j,ax in enumerate(axes):
                for label,(color,ls),(d0,d1,*_) in zip(labels,styles,results):
                    xx,yy=absolute_polyline(x,d0[:,j],d1[:,j])
                    ax.plot(xx,yy,color=color,ls=ls,lw=1.1,label=label)
                ax.set_xlim(limits)
                # Zoom y limits to the actual visible absolute differences.
                active=(x[:-1]<limits[1])&(x[1:]>limits[0])
                vals=[]
                for d0,d1,*_ in results:
                    t0=np.clip((limits[0]-x[:-1])/np.diff(x),0.,1.)
                    t1=np.clip((limits[1]-x[:-1])/np.diff(x),0.,1.)
                    v0=d0[:,j]+(d1[:,j]-d0[:,j])*t0
                    v1=d0[:,j]+(d1[:,j]-d0[:,j])*t1
                    vals.extend([np.abs(v0[active]),np.abs(v1[active])])
                ymax=max(float(v.max()) for v in vals if len(v))
                ax.set_ylim(0,1.08*ymax if ymax>0 else 1.)
                zoom=name=="errors_midspan"
                step=.025 if zoom else .1
                ax.xaxis.set_major_locator(MultipleLocator(step))
                ax.xaxis.set_minor_locator(MultipleLocator(step/2))
                ax.xaxis.set_major_formatter(FormatStrFormatter("%.3f" if zoom else "%.1f"))
                ax.grid(ls=(0,(2.5,2.5)),color="#a0a0a0",lw=.45)
                ax.set_axisbelow(True)
                ax.tick_params(which="major",length=4,width=.65,labelsize=9.4)
                ax.tick_params(which="minor",length=2.1,width=.55)
                ax.set_xlabel("CSF longitudinal x [m]")
                ax.set_ylabel(r"$|w_{CUF}-w_{FEM3D}|$ [mm]" if j==0
                              else r"$|\sigma_{CUF}-\sigma_{FEM3D}|$ [MPa]")
                ax.set_title("(a) Absolute displacement error" if j==0
                             else "(b) Absolute axial stress error",
                             fontsize=10.4,fontfamily="DejaVu Serif",loc="left")
            # Same legend in both panels, above the plots.
            axes[0].legend(loc="lower center",bbox_to_anchor=(.5,1.13),
                           ncol=2,frameon=False,fontsize=9)
            fig.suptitle("C-section benchmark - error relative to FEM3D",fontsize=11.5)
            for ext in ("webp",):
                fig.savefig(args.out/(name+"."+ext),dpi=160,pil_kwargs={"quality":85,"method":6})
            plt.close(fig)

if __name__=="__main__":
    main()
