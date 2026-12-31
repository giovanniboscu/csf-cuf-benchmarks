#!/usr/bin/env python3
"""Murín 2025, Case 1: complete torsion comparison from existing post-processing."""
import argparse
import csv
from pathlib import Path
import numpy as np


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path("output/torsion"))
    a=p.parse_args()
    root=a.root
    result=[]
    def add(source,quantity,unit,value=None,ref=None,reference="",notes="", *, kind=None):
        value = None if value is None else float(value)
        if value is not None and not np.isfinite(value):
            raise ValueError(f"Nonfinite {quantity}")
        if kind is None:
            kind = "beam_comparison" if ref is not None else "diagnostic"
        if kind in ("published_reference_only", "analytical_reference_only") and value is not None:
            raise ValueError("A reference-only row cannot have a computed counterpart")
        comparable = value is not None and ref is not None and kind != "diagnostic"
        err = 100*(abs(value)/abs(ref)-1) if comparable and ref != 0 else None
        result.append(dict(source=source,quantity=quantity,unit=unit,reference=reference,
                           published_or_reconstructed=ref,computed=value,
                           absolute_error=abs(value-ref) if comparable else None,
                           relative_magnitude_error_pct=err,notes=notes,comparison_kind=kind))
        shown = ref if value is None else value
        print(f"{source:22s} {quantity:44s} {shown: .10g} {unit}"
              + (f" ({err:+.6f}%)" if err is not None else "") + f" [{kind}]")
    def metrics(source,v,ref,unit,reference,mask=None):
        if mask is not None: v,ref=v[mask],ref[mask]
        d=v-ref
        add(source,"Relative discrete L2 error","%",100*np.linalg.norm(d)/np.linalg.norm(ref),reference=reference,kind="analytical_comparison")
        add(source,"Maximum absolute error",unit,max(abs(d)),reference=reference,kind="analytical_comparison")
    def table(path):
        data=np.genfromtxt(path,delimiter=",",names=True)
        if not np.isfinite(np.array(data.tolist(),dtype=float)).all():
            raise ValueError(f"Nonfinite samples: {path}")
        return data
    def stations(d):
        x=d["x_m"]
        if len(x)<2 or not np.all(np.diff(x)>0) or not np.isclose(x[0],0) or not np.isclose(x[-1],.1):
            raise ValueError("Invalid longitudinal stations")
        return x
    def station(x,pos):
        j=np.argmin(abs(x-pos))
        if not np.isclose(x[j],pos,rtol=0,atol=1e-10): raise ValueError(f"Missing x={pos}")
        return j

    rot=table(root/"fig8c/rotation.csv")
    xr=stations(rot); ref=rot["murin_rad"]
    add("Table 2","Published terminal beam twist","rad",ref=.00591,
        reference="Murín, Table 2",kind="published_reference_only")
    add("Table 2","Published terminal solid-model twist","rad",ref=.00583,
        reference="ANSYS, Table 2",kind="published_reference_only",
        notes="External rotation extraction is not specified.")
    for pos in (.05,.08,.1):
        j=station(xr,pos)
        add("Analytical beam",f"Reconstructed section twist, x={pos:g} m","rad",
            ref=ref[j],reference="Murín Eq. (18), reconstructed",
            kind="analytical_reference_only",notes="Generalized beam twist, not a local rotation.")
        for k,label in (("corners_mean_rad","Corner mean"),("side_midpoints_mean_rad","Side midpoint mean")):
            add("Local rotation",f"{label}, x={pos:g} m","rad",rot[k][j],
                notes="Local kinematic diagnostic; no equivalent published reference.")
    add("Local rotation","Maximum corner/midpoint rotation difference","rad",
        max(abs(rot["corners_mean_rad"]-rot["side_midpoints_mean_rad"])))

    sh=table(root/"fig12/shear_along_beam.csv"); xs=stations(sh)
    v=sh["tau_xy_mean_abs_MPa"]; ref=sh["murin_MPa"]
    for pos,m in ((0.,4.81),(.05,11.40),(.08,22.27),(.1,38.48)):
        j=station(xs,pos)
        add("Fig. 12",f"Side midpoint mean at x={pos:g} m","MPa",v[j],m,"Murín, p. 13")
        for side in ("bottom_xy","top_xy","left_xz","right_xz"):
            add("Fig. 12",f"{side} at x={pos:g} m","MPa",abs(sh[side+"_signed_mean_MPa"][j]),m,
                "Murín, p. 13; square section symmetry")
    for pos,m in ((.05,11.3),(.08,22.3)):
        add("Fig. 12/13",f"Published solid-model section maximum at x={pos:g} m","MPa",
            ref=m,reference="ANSYS, p. 13 / Fig. 13",kind="published_reference_only",
            notes="Section maximum; no same-point solid-model reference at the side midpoint.")
    metrics("Fig. 12 all stations",v,ref,"MPa","Murín beam formula")
    metrics("Fig. 12 interior",v,ref,"MPa","Murín beam formula; x in [0.005, 0.095] m",
            (xs>=.005-1e-12)&(xs<=.095+1e-12))
    add("Fig. 12","Maximum sampled side-midpoint stress","MPa",max(v))
    add("Fig. 12","Position of maximum sampled stress","m",xs[np.argmax(v)])
    for side in ("bottom_xy","top_xy","left_xz","right_xz"):
        mask=sh[side+"_count"]>=2
        if mask.any():
            add("Fig. 12",side+" maximum interface jump","MPa",max(sh[side+"_jump_MPa"][mask]),0,kind="diagnostic")
        else:
            print("No duplicated interface samples:",side)
    add("Fig. 12","Maximum xy/xz magnitude difference","MPa",max(abs(v-sh["tau_xz_mean_abs_MPa"])),0,kind="diagnostic")

    for name,pos in (("fig13a",.05),("fig13b",.08)):
        paths=list((root/name).rglob("tau_xy_transverse.csv"))
        if len(paths)!=1:
            raise ValueError(f"Expected one tau_xy_transverse.csv under {root/name}; found {len(paths)}")
        with paths[0].open() as f:
            d=np.array([[float(r[k]) for k in ("x","y","z","value")]
                        for r in csv.DictReader(l for l in f if not l.startswith("#"))
                        if r["record_type"]=="sample"])
        if not len(d) or not np.isfinite(d).all() or not np.allclose(d[:,0],pos):
            raise ValueError(f"Invalid map samples: {paths[0]}")
        _,y,z,t=d.T;t=t/1e6
        source=name.replace("fig","Fig. ")
        add(source,"Interior samples","count",len(t))
        for label,j in (("Minimum",int(np.argmin(t))),("Maximum",int(np.argmax(t)))):
            add(source,label+" interior stress","MPa",t[j],
                notes="Interior cell-centre sample; not a section maximum over the entire area.")
            add(source,label+" location y","m",y[j])
            add(source,label+" location z","m",z[j])
        key=lambda b,c:(round(float(b),10),round(float(c),10))
        index={key(b,c):i for i,(b,c) in enumerate(zip(y,z))}
        if len(index)!=len(t): raise ValueError("Duplicate map coordinates")
        iy=[index[key(-b,c)] for b,c in zip(y,z)]
        iz=[index[key(b,-c)] for b,c in zip(y,z)]
        add(source,"Maximum y-reflection residual","MPa",max(abs(t-t[iy])),0,kind="diagnostic")
        add(source,"Maximum z-antisymmetry residual","MPa",max(abs(t+t[iz])),0,kind="diagnostic")
        add(source,"Mean interior stress","MPa",np.mean(t),0,kind="diagnostic")
    out=root/"validation.csv"
    with out.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(result[0]));w.writeheader();w.writerows(result)
    print("Written:",out)


if __name__=="__main__":
    main()
