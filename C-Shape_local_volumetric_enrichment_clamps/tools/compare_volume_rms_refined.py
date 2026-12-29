#!/usr/bin/env python3
"""Compare CSF-CUF and OpenSees displacement/stress over the complete C-section volume.

Run from the benchmark root:
    python tools/compare_volume_rms_refined.py

The common integration cells are exact intersections of the affine H20 bricks
and the prismatic rectangular CUF cells. No stress averaging, nodal
extrapolation, spatial interpolation between meshes or new structural solve.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from math import comb
from pathlib import Path
import sys
import numpy as np
import yaml

CASES = (
    ("LE_h1", "LE22"),
    ("LE_h1_p66_local_web1_corner_p4_L150_L100", "L150-L100"),
    ("LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4", "Clamps P4"),
    ("LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p6", "Clamps P6"),
    ("LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28", "Clamps P4 h28"),
)
CUTS = np.array([0., .1, .4, .6, .9, 1.])
REGIONS = ("A - left clamp", "B - left intermediate", "C - midspan",
           "D - right intermediate", "E - right clamp")
FIELDS = ("u_x", "u_y", "u_z", "sigma_xx", "sigma_yy", "sigma_zz",
          "tau_yz", "tau_xz", "tau_xy", "displacement_vector", "stress_tensor")
UNITS = ("mm",)*3 + ("MPa",)*6 + ("mm", "MPa")
VOIGT = ("xx", "yy", "zz", "yz", "xz", "xy")
TOL = 2e-12
AREA = .00145

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def close(a, b):
    return np.allclose(a, b, atol=TOL, rtol=0)

def transform(n, center, half):
    """Expand physical-coordinate monomials in local [-1,1] coordinates."""
    t = np.zeros((n,n), np.longdouble)
    for k in range(n):
        for j in range(k+1):
            t[j,k] = comb(k,j)*np.longdouble(center)**(k-j)*np.longdouble(half)**j
    return t

def derivative(p, axis, half):
    """Differentiate the coefficient array along a physical coordinate."""
    q = np.zeros_like(p)
    a, b = np.moveaxis(p,axis,0), np.moveaxis(q,axis,0)
    b[:-1] = a[1:]*np.arange(1,len(a)).reshape((-1,)+(1,)*(a.ndim-1))/half
    return q

def strain_from_gradient(g):
    """Engineering strain order matches the constitutive matrix."""
    return np.stack((g[...,0,0],g[...,1,1],g[...,2,2],
                     g[...,1,2]+g[...,2,1],g[...,0,2]+g[...,2,0],
                     g[...,0,1]+g[...,1,0]),axis=-1)

def scalar_poly(p, coord):
    """Evaluate vector polynomial at one point."""
    return np.einsum("i,j,k,ijkc->c",*[x**np.arange(n) for x,n in zip(coord,p.shape[:3])],p)

def load_cuf(root, tag, bridge, helper, field_type):
    """Read the real saved polynomials, verify geometry, material and gradients."""
    path = root/"output"/tag/(tag+".cuf.npz")
    model = root/"models/C12_h1.yaml"
    manifest = json.loads(path.with_name(tag+".cuf.manifest.json").read_text())
    if manifest["checkpoint"]["sha256"] != sha(path) or manifest["inputs"]["model"]["sha256"] != sha(model):
        raise ValueError(f"{tag}: checkpoint/model integrity mismatch")
    field = field_type.load(path)
    with np.load(path,allow_pickle=False) as d:
        a,b = d["element_x_starts"],d["element_x_ends"]
        if not close(a[1:],b[:-1]) or not close([a[0],b[-1]],[0,1]):
            raise ValueError("Invalid CUF longitudinal mesh")
        sh = d["longitudinal_shape_coefficients"]
        if "solved_nodal_domain_natural_coefficients" in d:
            coeff = d["solved_nodal_domain_natural_coefficients"]
            vv = d["moving_domain_vertex_endpoints"]
            if not close(vv[0],vv[1]): raise ValueError("Nonprismatic geometry unsupported")
            vertices,local = vv[0],True
        else:
            coeff = d["solved_nodal_domain_power_coefficients"]
            vertices,local = d["solved_domain_vertices"],False
    polygons = yaml.safe_load(model.read_text())["CSF"]["sections"]
    if polygons["S0"]["polygons"] != polygons["S1"]["polygons"]:
        raise ValueError("Variable section/material unsupported")
    cells=[]
    for j,v in enumerate(vertices):
        lo,hi=v.min(0),v.max(0); mid=(lo+hi)/2
        if not close(v,[lo,[hi[0],lo[1]],hi,[lo[0],hi[1]]]):
            raise ValueError("Expected axis-aligned Q4 domains")
        names=[p["name"] for p in polygons["S0"]["polygons"] if close(p["vertices"],v)]
        if len(names)!=1: raise ValueError("Unknown CUF domain geometry")
        domain,idx=helper.observation_domain(bridge,field,.3,*mid)
        if idx!=j: raise ValueError("Checkpoint domain mismatch")
        C=bridge.constitutive_provider.matrix(x=.3,domain_id=domain,y=mid[0],z=mid[1])
        for x in (0.,1.):
            np.testing.assert_allclose(bridge.constitutive_provider.matrix(
                x=x,domain_id=domain,y=mid[0],z=mid[1]),C,rtol=1e-12,atol=1e-3)
        for i,(l,r) in enumerate(zip(a,b)):
            center=np.r_[(l+r)/2,mid]; h=np.r_[(r-l)/2,(hi-lo)/2]
            # Contract longitudinal shape functions with the nodal section coefficients.
            p=np.einsum("ni,njkc->ijkc",sh,coeff[i,:,j])
            if not local:
                ty=transform(p.shape[1],mid[0],h[1]); tz=transform(p.shape[2],mid[1],h[2])
                p=np.einsum("aj,bk,ijkc->iabc",ty,tz,p.astype(np.longdouble),optimize=False).astype(float)
            g=np.stack([derivative(p,k,h[k]) for k in range(3)],axis=-1)
            stress=np.einsum("ij,...j->...i",C,strain_from_gradient(g))
            # Independent pointwise check against the public field evaluator.
            for q in ([.213,-.327,.415],[-.531,.49,-.271]):
                q=np.array(q)
                check=np.column_stack([scalar_poly(g[...,k],q) for k in range(3)])
                ref=field.displacement_gradient(*(center+h*q),domain_index=j)
                np.testing.assert_allclose(check,ref,rtol=2e-6,atol=1e-9)
                np.testing.assert_allclose(scalar_poly(p,q),
                    field(*(center+h*q)),rtol=2e-6,atol=1e-10)
            cells.append(dict(i=i,j=j,name=names[0],center=center,h=h,C=C,
                              lo=center-h,hi=center+h,poly=np.concatenate((p*1000,stress/1e6),-1)))
    if len(vertices)!=12 or len(cells)!=12*len(a): raise ValueError("Expected 12 CUF domains per longitudinal element")
    return cells

def batch_eval(p, coords):
    """Evaluate each box's polynomial on its tensor-product quadrature grid.

    p: (box,degree_x+1,degree_y+1,degree_z+1,field)
    coords: three arrays (box,quadrature order).
    Staged contractions keep memory bounded.
    """
    a,b,c=[q[...,None]**np.arange(n) for q,n in zip(coords,p.shape[1:4])]
    v=np.einsum("bai,bijkf->bajkf",a,p,optimize=True)
    v=np.einsum("bdj,bajkf->badkf",b,v,optimize=True)
    return np.einsum("bek,badkf->badef",c,v,optimize=True)

class Fem:
    """H20 displacement polynomial and constitutive stress, in SI coordinates."""
    def __init__(self,path,h20):
        with np.load(path,allow_pickle=False) as d:
            if (str(d["status"])!="solved_opensees" or str(d["element_type"])!="H20"
                or float(d["length_to_m"])!=1 or float(d["stress_to_MPa"])!=1e-6
                or tuple(d["element_C_component_order"])!=VOIGT):
                raise ValueError("Expected original SI H20 S50 checkpoint")
            X=d["nodes"]; e=d["elements"]; U=d["displacement"][e]; self.C=d["element_C"]
        xyz=X[e]; self.lo=xyz.min(1); self.hi=xyz.max(1)
        self.center=(self.lo+self.hi)/2; self.h=(self.hi-self.lo)/2
        if np.any(self.h<=0): raise ValueError("Invalid brick")
        np.testing.assert_allclose(xyz,self.center[:,None,:]+self.h[:,None,:]*h20.NATURAL,atol=TOL,rtol=0)
        self.volume=8*np.prod(self.h,axis=1)
        np.testing.assert_allclose(self.volume.sum(),AREA,atol=1e-13,rtol=0)
        # Each H20 shape is a polynomial of degree at most two along each
        # natural axis. Recover its 27 coefficients exactly on {-1,0,1}^3.
        q=np.array([-1.,0.,1.]); inv=np.linalg.inv(np.polynomial.polynomial.polyvander(q,2))
        N=np.array([h20.shapes((x,y,z))[0] for x in q for y in q for z in q]).reshape(3,3,3,20)
        coeff=np.einsum("ia,jb,kc,abcn->ijkn",inv,inv,inv,N)
        # Verify the polynomial representation and its natural derivatives.
        for point in (np.array([.213,-.327,.415]),np.array([-.531,.49,-.271])):
            n,D=h20.shapes(point)
            np.testing.assert_allclose(scalar_poly(coeff,point),n,atol=1e-13,rtol=0)
            for k in range(3):
                np.testing.assert_allclose(scalar_poly(derivative(coeff,k,1.),point),D[:,k],atol=1e-13,rtol=0)
        p=np.einsum("ijkn,bnc->bijkc",coeff,U,optimize=True)
        g=np.stack([np.moveaxis(derivative(np.moveaxis(p,0,-1),k,1.),-1,0)
                    /self.h[:,k,None,None,None,None] for k in range(3)],axis=-1)
        stress=np.einsum("bij,b...j->b...i",self.C,strain_from_gradient(g),optimize=True)
        self.poly=np.concatenate((p*1000,stress/1e6),axis=-1)

def squared(v):
    """Individual squared components plus Euclidean and Frobenius norms."""
    a=v*v
    return np.concatenate((a,a[...,:3].sum(-1,keepdims=True),
        (a[...,3:6].sum(-1)+2*a[...,6:9].sum(-1))[...,None]),axis=-1)

def align_nested(models):
    """Use the finest nested CUF partition, preserving each parent polynomial.

    No solution is projected or interpolated. The parent polynomial is
    evaluated in its original coordinates at the shared integration points.
    Check that each model covers every fine cell exactly once, and that
    all the parent cells are recovered in full by summing child volumes.
    """
    finest=max(models,key=len)
    aligned=[]
    for model in models:
        by_domain={}
        for i,c in enumerate(model):
            by_domain.setdefault(c["name"],[]).append((i,c))
        coverage=np.zeros(len(model)); result=[]
        for child in finest:
            parents=[(i,c) for i,c in by_domain.get(child["name"],[])
                     if close(c["lo"][1:],child["lo"][1:])
                     and close(c["hi"][1:],child["hi"][1:])
                     and c["lo"][0]<=child["lo"][0]+TOL
                     and c["hi"][0]>=child["hi"][0]-TOL]
            if len(parents)!=1:
                raise ValueError("CUF longitudinal meshes are not nested or geometry differs")
            i,c=parents[0]
            coverage[i]+=8*np.prod(child["h"])
            result.append(c)
        np.testing.assert_allclose(coverage,[8*np.prod(c["h"]) for c in model],
                                   atol=1e-14,rtol=1e-10)
        aligned.append(result)
    return finest,aligned


def overlay(cells,fem):
    """Intersect the two partitions, and verify exact coverage in both directions."""
    coverage=np.zeros(len(fem.h)); parts=[]
    for cell in cells:
        lo=np.maximum(fem.lo,cell["lo"]); hi=np.minimum(fem.hi,cell["hi"])
        ids=np.flatnonzero(np.all(hi-lo>TOL,axis=1))
        lo,hi=lo[ids],hi[ids]
        vol=np.prod(hi-lo,axis=1)
        np.testing.assert_allclose(vol.sum(),8*np.prod(cell["h"]),rtol=1e-10,atol=1e-14)
        coverage[ids]+=vol
        np.testing.assert_allclose(fem.C[ids],np.broadcast_to(cell["C"],fem.C[ids].shape),rtol=1e-12,atol=1e-3)
        region=np.searchsorted(CUTS[1:-1],cell["center"][0])
        if cell["lo"][0]<CUTS[region]-TOL or cell["hi"][0]>CUTS[region+1]+TOL:
            raise ValueError("Region boundary must coincide with CUF element boundary")
        parts.append((ids,(lo+hi)/2,(hi-lo)/2,region))
    np.testing.assert_allclose(coverage,fem.volume,rtol=1e-10,atol=1e-14)
    return parts

def compare(models,fem,parts,order,batch):
    """Integrate all models on the same physical quadrature points."""
    q,w=np.polynomial.legendre.leggauss(order); w3=w[:,None,None]*w[None,:,None]*w[None,None,:]
    count=len(models); shape=(count,5,len(FIELDS))
    err=np.zeros(shape); mx=np.zeros(shape); ref=np.zeros((5,len(FIELDS))); vol=np.zeros(5)
    for k,(ids,cent,half,r) in enumerate(parts):
        for start in range(0,len(ids),batch):
            sel=slice(start,start+batch); ii=ids[sel]; c=cent[sel]; h=half[sel]
            jac=np.prod(h,axis=1); weight=jac[:,None,None,None]*w3[None,...]
            vol[r]+=8*jac.sum()
            points=[c[:,a,None]+h[:,a,None]*q for a in range(3)]
            fq=[(points[a]-fem.center[ii,a,None])/fem.h[ii,a,None] for a in range(3)]
            fv=batch_eval(fem.poly[ii],fq)
            ref[r]+=np.sum(squared(fv)*weight[...,None],axis=(0,1,2,3))
            for m,model in enumerate(models):
                cell=model[k]; cq=[(points[a]-cell["center"][a])/cell["h"][a] for a in range(3)]
                p=np.broadcast_to(cell["poly"],(len(ii),)+cell["poly"].shape)
                diff=batch_eval(p,cq)-fv
                ds=squared(diff)
                err[m,r]+=np.sum(ds*weight[...,None],axis=(0,1,2,3))
                mx[m,r]=np.maximum(mx[m,r],np.sqrt(ds.max(axis=(0,1,2,3))))
        if (k+1)%44==0 or k+1==len(parts): print(f"Integrated {k+1}/{len(parts)} CUF cells",flush=True)
    np.testing.assert_allclose(vol,AREA*np.diff(CUTS),rtol=1e-10,atol=1e-14)
    return vol,ref,err,mx

def metrics(cases,vol,ref,err,mx):
    rows=[]
    for r,region in enumerate(("Global",)+REGIONS):
        v=vol.sum() if r==0 else vol[r-1]
        r2=ref.sum(0) if r==0 else ref[r-1]
        for m,(_,label) in enumerate(cases):
            e2=err[m].sum(0) if r==0 else err[m,r-1]
            peak=mx[m].max(0) if r==0 else mx[m,r-1]
            for i,(field,unit) in enumerate(zip(FIELDS,UNITS)):
                rms=np.sqrt(e2[i]/v); rr=np.sqrt(r2[i]/v)
                rows.append(dict(region=region,x_start_m=0. if r==0 else CUTS[r-1],
                    x_end_m=1. if r==0 else CUTS[r],volume_m3=v,model=label,
                    field=field,unit=unit,reference_rms=rr,rms_error=rms,
                    relative_L2_pct=100*rms/rr if rr>0 else np.nan,
                    sampled_max_abs_error=peak[i],error_squared_integral=e2[i]))
    return rows

def write_csv(p,rows):
    with p.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def report(out,rows,cases,parts,order,change):
    lookup={(r["region"],r["model"],r["field"]):r for r in rows}
    labels=[label for _,label in cases]; regions=("Global",)+REGIONS
    lines=["# Volume-weighted CSF-CUF comparison against OpenSees H20 S50","",
        "## Method","",
        "The three displacement and six physical stress components are compared at identical physical points throughout the solid. Stresses are obtained by analytic differentiation of each saved displacement field followed by multiplication by the original constitutive matrix.",
        f"The common partition contains {sum(len(p[0]) for p in parts):,} nonoverlapping intersections of H20 bricks and the finest nested CUF partition. The original parent polynomials of every CUF model are evaluated directly without projection. Their volumes are verified against both meshes. Tensor-product Gauss integration uses {order} points per axis. The squared-error integrals are exact for the polynomial degrees of these affine cells, up to floating-point arithmetic.",
        "RMS error = sqrt(integral(error^2 dV) / V). Relative L2 = 100 times the RMS error divided by the RMS of the FEM3D field in the same region. The vector metric uses the Euclidean norm; the tensor metric uses the Frobenius norm (shear contributions twice).",
        "Maximum error is sampled at quadrature points; it is not a continuous extremum. No stress averaging across interfaces is applied. All fields are reported in mm or MPa.",
        f"Independent quadrature check: {change}.","",
        "## Volume RMS error",""]
    for field in FIELDS:
        unit=UNITS[FIELDS.index(field)]
        lines += [f"### {field} [{unit}]","",
                  "| Region | "+" | ".join(labels)+" |",
                  "|---|"+"---:|"*len(labels)]
        for r in regions:
            lines.append("| "+r+" | "+" | ".join(f"{lookup[r,m,field]['rms_error']:.6g}" for m in labels)+" |")
        lines.append("")
    lines += ["## Relative L2 error [%]",""]
    for field in FIELDS:
        lines += [f"### {field}","", "| Region | "+" | ".join(labels)+" |",
                  "|---|"+"---:|"*len(labels)]
        for r in regions:
            lines.append("| "+r+" | "+" | ".join(f"{lookup[r,m,field]['relative_L2_pct']:.6g}" for m in labels)+" |")
        lines.append("")
    lines += ["## Numerical results","", "- [Volume metrics](volume_metrics.csv)",
              "- [Displacement RMS](displacement_rms.webp)","- [Stress RMS](stress_rms.webp)",
              "- [Displacement relative L2](displacement_l2.webp)","- [Stress relative L2](stress_l2.webp)"]
    (out/"volume_rms_report.md").write_text("\n".join(lines)+"\n",encoding="utf-8")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    colors=["#bc293b","#2456aa","#8a489b","#00875a","#da8a18"]
    for metric,suffix in (("rms_error","rms"),("relative_L2_pct","l2")):
        for name,fields,ncols in (("displacement",FIELDS[:3]+("displacement_vector",),2),
                                  ("stress",FIELDS[3:9]+("stress_tensor",),3)):
            fig,axs=plt.subplots(int(np.ceil(len(fields)/ncols)),ncols,figsize=(4.8*ncols,3.8*int(np.ceil(len(fields)/ncols))),squeeze=False)
            x=np.arange(len(regions)); width=.8/len(labels)
            for field,ax in zip(fields,axs.flat):
                for i,m in enumerate(labels):
                    ax.bar(x+(i-(len(labels)-1)/2)*width,[lookup[r,m,field][metric] for r in regions],
                           width,color=colors[i%len(colors)],label=m)
                ax.set_xticks(x,("Global","A","B","C","D","E"))
                ax.set_title(field.replace("_"," "),loc="left")
                ax.set_ylabel("%" if suffix=="l2" else UNITS[FIELDS.index(field)])
                ax.grid(axis="y",ls=":",alpha=.55);ax.set_axisbelow(True)
                ax.set_ylim(bottom=0)
            for ax in axs.flat[len(fields):]: ax.axis("off")
            fig.suptitle(f"{name.capitalize()} - {'volume RMS error' if suffix=='rms' else 'relative L2 error'} vs FEM3D",fontsize=15)
            fig.legend(*axs.flat[0].get_legend_handles_labels(),loc="upper center",bbox_to_anchor=(.5,.95),ncol=len(labels),frameon=False)
            fig.tight_layout(rect=(0,0,1,.90));fig.savefig(out/f"{name}_{suffix}.webp",dpi=150,pil_kwargs={"quality":88});plt.close(fig)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path("."))
    parser.add_argument("--out",type=Path,default=Path("output/volume_rms_h28"))
    parser.add_argument("--case",nargs=2,action="append",metavar=("TAG","LABEL"))
    parser.add_argument("--gauss",type=int,default=7,help="At least 7 for degree-6 CUF fields")
    parser.add_argument("--verify-quadrature",action="store_true",help="Repeat with one additional Gauss point per axis")
    parser.add_argument("--batch",type=int,default=128)
    args=parser.parse_args(); root=args.root.resolve()
    if args.gauss<7 or args.batch<1: parser.error("Require --gauss >= 7 and --batch >= 1")
    cases=args.case or CASES
    sys.path[:0]=[str(root/"tools"),str(root/"fem3d")]
    import generate_fig9_uniform_LE as helper
    import h20
    from csf.cuf.csf_bridge import CSFCUFModelBridge
    from csf.cuf.solver.compiled_field import CompiledDisplacementField
    bridge=CSFCUFModelBridge.from_yaml(root/"models/C12_h1.yaml")
    models=[]
    for tag,label in cases:
        print("Reading",label,flush=True)
        models.append(load_cuf(root,tag,bridge,helper,CompiledDisplacementField))
    partition,models=align_nested(models)
    maxdegree=max(max(c["poly"].shape[:3])-1 for model in models for c in model)
    if args.gauss<maxdegree+1: raise ValueError("Increase Gauss order for this polynomial degree")
    fem=Fem(root/"output/C_contour_graded118_t5_s50_solution.npz",h20)
    parts=overlay(partition,fem)
    print(f"Verified common partition: {sum(len(p[0]) for p in parts):,} intersections",flush=True)
    vol,ref,err,mx=compare(models,fem,parts,args.gauss,args.batch)
    change="not requested"
    if args.verify_quadrature:
        v2,r2,e2,_=compare(models,fem,parts,args.gauss+1,args.batch)
        np.testing.assert_allclose(v2,vol,rtol=1e-12,atol=1e-14)
        np.testing.assert_allclose(r2,ref,rtol=2e-8,atol=1e-13)
        np.testing.assert_allclose(e2,err,rtol=2e-8,atol=1e-13)
        change=f"PASS ({args.gauss} vs {args.gauss+1} points per axis)"
    rows=metrics(cases,vol,ref,err,mx)
    out=args.out;out.mkdir(parents=True,exist_ok=True)
    write_csv(out/"volume_metrics.csv",rows)
    report(out,rows,cases,parts,args.gauss,change)
    for r in rows:
        if r["field"] in ("displacement_vector","stress_tensor"):
            print(f"{r['region']:24} {r['model']:24} {r['field']:20} RMS={r['rms_error']:.6g} {r['unit']}; L2={r['relative_L2_pct']:.6f}%")
    print(out.resolve())
if __name__=="__main__": main()
