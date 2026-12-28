#!/usr/bin/env python3
"""Strong equilibrium and traction jumps on the original CSF-CUF subvolumes.

Run from benchmark root: python tools/check_volume_residual.py.
This implementation is deliberately restricted to the homogeneous,
isotropic, prismatic rectangular-domain C-section checkpoint. It evaluates
analytic polynomial derivatives, not finite differences. No new solve.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from math import comb
import sys
import numpy as np
import yaml

TAGS=("LE_h1","LE_h1_p66_local_web1_corner_p4_L150_L100")
MODELS=("LE22","L150-L100")
VOIGT=("xx","yy","zz","yz","xz","xy")
REGIONS=("outer_left","transition_left","core","transition_right","outer_right")
CUTS=np.array([0.,.425,.45,.55,.575,1.])
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def close(a,b): return np.allclose(a,b,rtol=0,atol=1e-12)

def transform(n,c,h):
    """Expand physical monomials (c+h*q)^k in reference monomials q^j."""
    t=np.zeros((n,n),np.longdouble)
    for k in range(n):
        for j in range(k+1):
            t[j,k]=comb(k,j)*np.longdouble(c)**(k-j)*np.longdouble(h)**j
    return t

def derivative(p,axis,h):
    """Physical derivative of a tensor-product polynomial in [-1,1]^3."""
    q=np.zeros_like(p)
    a=np.moveaxis(p,axis,0); b=np.moveaxis(q,axis,0)
    b[:-1]=a[1:]*np.arange(1,len(a)).reshape((-1,)+(1,)*(a.ndim-1))/h[axis]
    return q

def evaluate(p,qs):
    """Evaluates vector/tensor coefficients on a tensor-product grid."""
    a,b,c=[np.asarray(q)[:,None]**np.arange(n)[None,:] for q,n in zip(qs,p.shape[:3])]
    return np.einsum("ai,bj,ck,ijk...->abc...",a,b,c,p,optimize=True)

def stress_coeff(p,h,C):
    g=[derivative(p,k,h) for k in range(3)]
    eps=np.stack((g[0][...,0],g[1][...,1],g[2][...,2],
        g[2][...,1]+g[1][...,2],g[2][...,0]+g[0][...,2],
        g[1][...,0]+g[0][...,1]),axis=-1)
    s=np.einsum("ij,...j->...i",C,eps)
    xx,yy,zz,yz,xz,xy=np.moveaxis(s,-1,0)
    return np.stack((xx,xy,xz,xy,yy,yz,xz,yz,zz),axis=-1).reshape(s.shape[:-1]+(3,3))

def div_coeff(s,h):
    return sum(derivative(s,j,h)[...,j] for j in range(3))

def gauss(n):
    q,w=np.polynomial.legendre.leggauss(n)
    return q,w

def integrate(v,weights,h):
    return np.einsum("a,b,c,abc...->...",*weights,v,optimize=True)*np.prod(h)

def face(stress,h,axis,side,q,w):
    qs=[q,q,q]; qs[axis]=np.array([side])
    weights=[w,w,w]; weights[axis]=np.ones(1)
    hf=h.copy(); hf[axis]=1.
    v=evaluate(stress,qs)[...,axis]*side
    return v,weights,hf

def metrics(stress,h,n):
    q,w=gauss(n); r=evaluate(div_coeff(stress,h),[q]*3)
    v=8*np.prod(h)
    sq=integrate(r*r,[w]*3,h)
    f=integrate(r,[w]*3,h)
    flux=np.zeros(3); scale=0.
    for a in range(3):
        for side in (-1,1):
            t,ws,hf=face(stress,h,a,side,q,w)
            flux+=integrate(t,ws,hf)
            scale+=integrate(np.linalg.norm(t,axis=-1),ws,hf)
    # Independent surface integration of stress tests the analytic residual.
    mismatch=np.linalg.norm(f-flux)
    assert mismatch<=1e-8*max(1.,scale), (f,flux,mismatch,scale)
    return dict(volume_m3=v,residual_squared_integral_N2_m3=float(sq.sum()),
        rx_rms_MPa_per_m=np.sqrt(sq[0]/v)/1e6,
        ry_rms_MPa_per_m=np.sqrt(sq[1]/v)/1e6,
        rz_rms_MPa_per_m=np.sqrt(sq[2]/v)/1e6,
        rms_MPa_per_m=np.sqrt(sq.sum()/v)/1e6,
        sampled_max_MPa_per_m=np.max(np.linalg.norm(r,axis=-1))/1e6,
        net_residual_force_N=np.linalg.norm(f),
        net_force_x_N=f[0],net_force_y_N=f[1],net_force_z_N=f[2],
        divergence_theorem_mismatch_N=mismatch)

def load(root,tag,bridge,field_type,helper):
    path=root/"output"/tag/(tag+".cuf.npz")
    model=root/"models/C12_h1.yaml"
    m=json.loads(path.with_name(tag+".cuf.manifest.json").read_text())
    assert m["checkpoint"]["sha256"]==sha(path)
    assert m["inputs"]["model"]["sha256"]==sha(model)
    field=field_type.load(path)
    with np.load(path,allow_pickle=False) as d:
        a,b=d["element_x_starts"],d["element_x_ends"]
        assert close(a[1:],b[:-1]) and close([a[0],b[-1]],[0,1])
        sh=d["longitudinal_shape_coefficients"]
        if "solved_nodal_domain_natural_coefficients" in d:
            coeff=d["solved_nodal_domain_natural_coefficients"]
            vv=d["moving_domain_vertex_endpoints"]
            assert close(vv[0],vv[1]),"Moving geometry unsupported"
            vertices=vv[0]; local=True
        else:
            coeff=d["solved_nodal_domain_power_coefficients"]
            vertices=d["solved_domain_vertices"]; local=False
    names=[]; materials=[]
    section=yaml.safe_load(model.read_text())["CSF"]["sections"]
    polygons=section["S0"]["polygons"]
    assert polygons==section["S1"]["polygons"]
    cells=[]
    for j,v in enumerate(vertices):
        lo=v.min(axis=0); hi=v.max(axis=0); mid=(lo+hi)/2
        assert close(v,[lo,[hi[0],lo[1]],hi,[lo[0],hi[1]]]),"Expected axis-aligned Q4"
        dom,idx=helper.observation_domain(bridge,field,.3,*mid)
        assert idx==j
        matches=[p["name"] for p in polygons if close(np.asarray(p["vertices"]),v)]
        assert len(matches)==1
        names.append(matches[0])
        C=bridge.constitutive_provider.matrix(x=.3,domain_id=dom,y=mid[0],z=mid[1])
        E=71.7e9; nu=.3; mu=E/(2*(1+nu)); la=E*nu/((1+nu)*(1-2*nu))
        expected=np.zeros((6,6));expected[:3,:3]=la;expected[:3,:3]+=2*mu*np.eye(3);expected[3:,3:]=mu*np.eye(3)
        np.testing.assert_allclose(C,expected,rtol=1e-12,atol=1e-3)
        # Homogeneity and prismatic geometry are checked on both endpoints.
        for x in (0.,1.):
            np.testing.assert_allclose(bridge.constitutive_provider.matrix(x=x,domain_id=dom,y=mid[0],z=mid[1]),C,rtol=1e-12,atol=1e-3)
        materials.append(C)
        for i,(l,r) in enumerate(zip(a,b)):
            center=np.r_[(l+r)/2,mid]; h=np.r_[(r-l)/2,(hi-lo)/2]
            # The longitudinal checkpoint stores shape functions by rows.
            # Contract nodal amplitudes to polynomial coefficients.
            p=np.einsum("ni,njkc->ijkc",sh,coeff[i,:,j])
            if not local:
                ty=transform(p.shape[1],mid[0],h[1]); tz=transform(p.shape[2],mid[1],h[2])
                p=np.einsum("aj,bk,ijkc->iabc",ty,tz,p.astype(np.longdouble),optimize=False).astype(float)
            stress=stress_coeff(p,h,C)
            # Cross-check analytical gradient against the public field on
            # two interior points of every cell, before any residual.
            for coord in (np.array([.213,-.327,.415]),np.array([-.531,.49,-.271])):
                qp=[np.array([v]) for v in coord]
                g=np.column_stack([evaluate(derivative(p,k,h),qp).reshape(3) for k in range(3)])
                ref=field.displacement_gradient(*(center+h*coord),domain_index=j)
                np.testing.assert_allclose(g,ref,rtol=2e-6,atol=1e-9)
            # Check Hessian residual independently via the isotropic Navier operator.
            lap=sum(derivative(derivative(p,k,h),k,h) for k in range(3))
            du=sum(derivative(p,k,h)[...,k] for k in range(3))
            graddiv=np.stack([derivative(du,k,h) for k in range(3)],axis=-1)
            np.testing.assert_allclose(div_coeff(stress,h),mu*lap+(la+mu)*graddiv,rtol=1e-8,atol=1e-4)
            cells.append(dict(i=i,j=j,name=names[-1],center=center,h=h,stress=stress,lo=center-h,hi=center+h))
    assert len(cells)==264
    return cells

def region(x): return REGIONS[np.searchsorted(CUTS[1:-1],x,side="right")]

def jump(a,b,axis,n=9):
    # Compare stress traces on the same physical face, using a common
    # positive normal along the selected coordinate; no averaging.
    q,w=gauss(n)
    ta,ws,hf=face(a["stress"],a["h"],axis,1,q,w)
    tb,_,_=face(b["stress"],b["h"],axis,-1,q,w)
    r=ta+tb
    area=4*np.prod(hf)
    v=integrate(r*r,ws,hf).sum()
    return dict(area_m2=area,jump_rms_MPa=np.sqrt(v/area)/1e6,
               jump_squared_integral_MPa2_m2=v/1e12,
               sampled_max_MPa=np.linalg.norm(r,axis=-1).max()/1e6)

def compare(root,cells,label):
    rows=[]; jumps=[]
    for c in cells:
        m=metrics(c["stress"],c["h"],9); m7=metrics(c["stress"],c["h"],7)
        assert abs(m["rms_MPa_per_m"]-m7["rms_MPa_per_m"])<1e-8*max(1.,m["rms_MPa_per_m"])
        rows.append(dict(model=label,domain=c["name"],element=c["i"]+1,region=region(c["center"][0]),
            x_start_m=c["lo"][0],x_end_m=c["hi"][0],**m,
            quadrature_change_MPa_per_m=abs(m["rms_MPa_per_m"]-m7["rms_MPa_per_m"])))
    for i,a in enumerate(cells):
        for b in cells[i+1:]:
            for ax in range(3):
                oth=[k for k in range(3) if k!=ax]
                if not(close(a["lo"][oth],b["lo"][oth]) and close(a["hi"][oth],b["hi"][oth])): continue
                if close(a["hi"][ax],b["lo"][ax]): l,r=a,b
                elif close(b["hi"][ax],a["lo"][ax]): l,r=b,a
                else: continue
                m=jump(l,r,ax)
                jumps.append(dict(model=label,type="longitudinal" if ax==0 else "transverse",
                    axis="xyz"[ax],domain_minus=l["name"],domain_plus=r["name"],
                    element_minus=l["i"]+1,element_plus=r["i"]+1,
                    x_start_m=max(l["lo"][0],r["lo"][0]),x_end_m=min(l["hi"][0],r["hi"][0]),
                    **m))
    assert len(jumps)==12*21+11*22,(len(jumps))
    return rows,jumps

def summarize(rows,keys):
    out=[]
    for k in sorted(set(tuple(r[a] for a in keys) for r in rows)):
        rr=[r for r in rows if tuple(r[a] for a in keys)==k]
        vol=sum(r["volume_m3"] for r in rr); sq=sum(r["residual_squared_integral_N2_m3"] for r in rr)
        out.append(dict(zip(keys,k))|dict(cells=len(rr),volume_m3=vol,rms_MPa_per_m=np.sqrt(sq/vol)/1e6))
    return out

def write(p,rows):
    with p.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--root",type=Path,default=Path("."))
    parser.add_argument("--out",type=Path,default=Path("output/volume_residual"))
    args=parser.parse_args();root=args.root.resolve()
    sys.path[:0]=[str(root/"tools")]
    import generate_fig9_uniform_LE as helper
    from csf.cuf.csf_bridge import CSFCUFModelBridge
    from csf.cuf.solver.compiled_field import CompiledDisplacementField
    bridge=CSFCUFModelBridge.from_yaml(root/"models/C12_h1.yaml")
    problem=yaml.safe_load((root/"problem/C12_h1_edge.yaml").read_text())["problem"]
    assert problem["type"]=="double_clamped_point_load" and problem["x_fraction"]==.5
    rr=[];jj=[]
    for tag,label in zip(TAGS,MODELS):
        print("Checking",label,flush=True)
        cells=load(root,tag,bridge,CompiledDisplacementField,helper)
        r,j=compare(root,cells,label);rr+=r;jj+=j
    out=args.out;out.mkdir(parents=True,exist_ok=True)
    by_domain=summarize(rr,["model","domain"]);by_region=summarize(rr,["model","region"])
    by_both=summarize(rr,["model","domain","region"]);whole=summarize(rr,["model"])
    write(out/"cell_residuals.csv",rr);write(out/"interface_jumps.csv",jj)
    write(out/"domain_residuals.csv",by_domain);write(out/"region_residuals.csv",by_region)
    write(out/"domain_region_residuals.csv",by_both);write(out/"global_residuals.csv",whole)
    jumps=[]
    for label in MODELS:
        for t in ("longitudinal","transverse"):
            s=[r for r in jj if r["model"]==label and r["type"]==t]
            area=sum(r["area_m2"] for r in s)
            jumps.append(dict(model=label,type=t,interfaces=len(s),area_m2=area,
                rms_MPa=np.sqrt(sum(r["jump_squared_integral_MPa2_m2"] for r in s)/area)))
    write(out/"interface_summary.csv",jumps)
    lines=["# Element-wise strong equilibrium and traction jumps","",
        "No volume body force acts in this benchmark. The analytical strong residual is r = div(sigma). "
        "RMS = sqrt(integral(|r|^2 dV)/V), reported in MPa/m (1 MPa/m = 1e6 N/m^3). "
        "The 12 original cross-sectional domains and 22 axial elements give 264 physical subvolumes per model. "
        "The point load lies on the boundary of the cells, not in their interior; its distributional contribution is not included in the bulk RMS.",
        "The original saved displacement polynomials are differentiated analytically. "
        "For each cell, the gradient is verified against the public checkpoint evaluator and the stress divergence against the isotropic Navier operator. "
        "The volume integral of the residual is checked against the signed surface traction integral (divergence theorem). "
        "The cell RMS integral is checked with 7 and 9 Gauss points per dimension. "
        "The net residual force is not an assembled nodal residual or a substitute for the RMS; signed cancellation is possible.",
        "The interface jump is the sum of the two opposite outward traction traces, evaluated at identical physical points. "
        "It is a surface RMS in MPa, not a bulk residual. The distributional point force is not included in the jump metric; the regular traction traces on the midspan plane are included. Clamped boundaries and free external faces are excluded. The CSV type longitudinal denotes interfaces normal to x; transverse denotes interfaces normal to y or z. "
        "No FEM3D stress-divergence comparison is made here; the two CUF models share the same 264-cell partition.",
        "", "## Volume-weighted residual RMS (MPa/m)","",
        "| Domain | LE22 | L150-L100 | Change [%] |","|---|---:|---:|---:|"]
    for row in by_domain:
        if row["model"]!=MODELS[0]:continue
        other=next(r for r in by_domain if r["model"]==MODELS[1] and r["domain"]==row["domain"])
        a,b=row["rms_MPa_per_m"],other["rms_MPa_per_m"]
        lines.append(f"| {row['domain']} | {a:.6f} | {b:.6f} | {100*(b-a)/a:.3f} |")
    for title,rs,key in [("Longitudinal regions",by_region,"region"),("Full volume",whole,None)]:
        lines+=["",f"## {title}","", "| Region | LE22 | L150-L100 |","|---|---:|---:|"]
        for r in rs:
            if r["model"]!=MODELS[0]:continue
            t=next(s for s in rs if s["model"]==MODELS[1] and (key is None or s[key]==r[key]))
            lines.append(f"| {r[key] if key else 'all'} | {r['rms_MPa_per_m']:.6f} | {t['rms_MPa_per_m']:.6f} |")
    lines+=["","## Traction jumps (MPa)","","| Type | LE22 | L150-L100 |","|---|---:|---:|"]
    for t in ("longitudinal","transverse"):
        v=[next(r["rms_MPa"] for r in jumps if r["model"]==m and r["type"]==t) for m in MODELS]
        lines.append(f"| {t} | {v[0]:.6f} | {v[1]:.6f} |")
    lines+=["","## Core region (0.45-0.55 m): enriched domains","",
        "| Domain | LE22 [MPa/m] | L150-L100 [MPa/m] | Change [%] |","|---|---:|---:|---:|"]
    for d in ("top_flange_4_0","top_flange_5_0","web_0_1","top_web_corner_0_0"):
        a,b=[next(r["rms_MPa_per_m"] for r in by_both if r["domain"]==d and r["region"]=="core" and r["model"]==m) for m in MODELS]
        lines.append(f"| {d} | {a:.6f} | {b:.6f} | {100*(b-a)/a:.3f} |")
    lines+=["","## Numerical verification","",
        f"- Maximum divergence theorem mismatch: {max(r['divergence_theorem_mismatch_N'] for r in rr):.6e} N.",
        f"- Maximum 7-to-9-point quadrature RMS difference: {max(r['quadrature_change_MPa_per_m'] for r in rr):.6e} MPa/m.",
        "- Analytical gradient and Navier operator checks: PASS on all cells.",
        "- Internal interfaces checked: 494 per model."]
    lines+=["","## Data",""]+[f"- [{f.name}]({f.name})" for f in sorted(out.glob("*.csv"))]
    (out/"volume_residual_report.md").write_text("\n".join(lines)+"\n")
    for r in whole+by_domain+by_region+jumps: print(r)
    print("Maximum divergence theorem difference (N):",max(r["divergence_theorem_mismatch_N"] for r in rr))
    print("Maximum quadrature difference (MPa/m):",max(r["quadrature_change_MPa_per_m"] for r in rr))
if __name__=="__main__": main()
