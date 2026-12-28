#!/usr/bin/env python3
"""Check traction-free lateral boundary conditions for the prismatic C benchmark.

Run from the benchmark root: python tools/check_free_surface_traction.py
No solution is recomputed. The six-component stresses are evaluated directly
from the saved displacement field, not extrapolated from nodal stress.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import yaml

TAGS = ("LE_h1", "LE_h1_p66_local_web1_corner_p4_L150_L100")
MODELS = ("LE22", "L150-L100", "FEM3D H20 S50")
VOIGT = ("xx", "yy", "zz", "yz", "xz", "xy")
NAMES = ("bottom_outer", "bottom_tip", "bottom_inner", "web_inner",
         "top_inner", "top_tip", "top_outer", "web_outer")
# Fixed physical strips, identical for all models. The concentrated load
# is at x=.5. Remove a 10 mm half-width strip on all eight lateral faces.
# The additional 25 mm end strips are reported separately.
CUTS = np.array([0., .025, .425, .45, .49, .51, .55, .575, .975, 1.])
REGIONS = {"full_excluding_load_strip": (0,1,2,3,5,6,7,8),
           "interior_excluding_load_and_ends": (1,2,3,5,6,7),
           "outer": (1,7), "transition": (2,6),
           "enriched_core_excluding_load": (3,5), "near_clamps": (0,8)}

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def close(a,b):
    return np.allclose(a,b,rtol=0,atol=1e-12)

def contour(root):
    data=yaml.safe_load((root/"models/C_single_polygon.yaml").read_text())["CSF"]["sections"]
    v=np.asarray(data["S0"]["polygons"][0]["vertices"],float)
    assert close(v,data["S1"]["polygons"][0]["vertices"])
    assert v.shape==(8,2)
    assert np.sum(v[:,0]*np.roll(v[:,1],-1)-v[:,1]*np.roll(v[:,0],-1))>0
    result=[]
    for a,b,name in zip(v,np.roll(v,-1,axis=0),NAMES):
        d=b-a; length=np.linalg.norm(d)
        n=np.r_[0.,d[1],-d[0]]/length
        axis=int(np.argmax(abs(n))) # physical y or z
        tang=3-axis              # other transverse coordinate
        assert abs(n[axis])==1
        result.append((name,axis,tang,float(a[axis-1]),
                       min(a[tang-1],b[tang-1]),max(a[tang-1],b[tang-1]),n))
    return result

def traction(s,n):
    xx,yy,zz,yz,xz,xy=np.moveaxis(s,-1,0)
    return np.stack((n[0]*xx+n[1]*xy+n[2]*xz,
                     n[0]*xy+n[1]*yy+n[2]*yz,
                     n[0]*xz+n[1]*yz+n[2]*zz),axis=-1)

def add(acc,w,t,n):
    # Store surface area, squared global components, squared normal and
    # tangential traction, and sampled maximum. No signed cancellation.
    t=np.asarray(t).reshape(-1,3)
    w=np.broadcast_to(w,(len(t),))
    tn=t@n; tt=t-tn[:,None]*n
    acc[:6]+=np.r_[w.sum(),np.sum(w[:,None]*t*t,axis=0),
                   np.dot(w,tn*tn),np.sum(w[:,None]*tt*tt)]
    acc[6]=max(acc[6],np.linalg.norm(t,axis=1).max())

def rect_parts(xs):
    for k,(a,b) in enumerate(zip(CUTS[:-1],CUTS[1:])):
        if k==4: continue
        for left,right in zip(xs[:-1],xs[1:]):
            lo=max(a,left); hi=min(b,right)
            if hi-lo>1e-13: yield k,lo,hi

def gauss(a,b,n):
    q,w=np.polynomial.legendre.leggauss(n)
    return (a+b)/2+(b-a)*q/2,w*(b-a)/2

def cuf(root,faces,tag,nx,ns,bridge,helper,field_type):
    p=root/"output"/tag/(tag+".cuf.npz")
    m=json.loads(p.with_name(tag+".cuf.manifest.json").read_text())
    assert m["checkpoint"]["sha256"]==sha(p)
    assert m["inputs"]["model"]["sha256"]==sha(root/"models/C12_h1.yaml")
    f=field_type.load(p)
    with np.load(p,allow_pickle=False) as d:
        a,b=d["element_x_starts"],d["element_x_ends"]
        assert close(a[1:],b[:-1]) and close([a[0],b[-1]],[0,1])
        xs=np.r_[a[0],b]
    vertices=np.asarray(f.domain_vertices_at(.25))
    assert close(vertices,f.domain_vertices_at(.75)), "Prismatic case only"
    out=np.zeros((8,9,7))
    for j,(_,axis,tang,c,lo,hi,n) in enumerate(faces):
        # Split every contour edge at the actual CUF transverse-domain edges.
        segments=[]
        for i,v in enumerate(vertices):
            for p0,p1 in zip(v,np.roll(v,-1,axis=0)):
                if close([p0[axis-1],p1[axis-1]],[c,c]):
                    a=max(lo,min(p0[tang-1],p1[tang-1]))
                    b=min(hi,max(p0[tang-1],p1[tang-1]))
                    if b-a>1e-13:
                        yz=np.zeros(2); yz[axis-1]=c; yz[tang-1]=(a+b)/2
                        dom,idx=helper.observation_domain(bridge,f,.25,*yz)
                        assert idx==i
                        segments.append((a,b,dom,i))
        segments.sort()
        assert close([segments[0][0],segments[-1][1]],[lo,hi])
        assert all(close(s[1],t[0]) for s,t in zip(segments,segments[1:]))
        for a,b,dom,i in segments:
            ss,ws=gauss(a,b,ns)
            for k,l,r in rect_parts(xs):
                xx,wx=gauss(l,r,nx)
                for x,w in zip(xx,wx):
                    for s,v in zip(ss,ws):
                        yz=np.zeros(2); yz[axis-1]=c; yz[tang-1]=s
                        C=bridge.constitutive_provider.matrix(x=x,domain_id=dom,y=yz[0],z=yz[1])
                        stress=C@f.strain(x,*yz,domain_index=i)/1e6
                        add(out[j,k],w*v,traction(stress,n),n)
    return out

def fem(root,faces,ng,h20):
    p=root/"output/C_contour_graded118_t5_s50_solution.npz"
    with np.load(p,allow_pickle=False) as d:
        assert str(d["status"])=="solved_opensees"
        assert tuple(d["element_C_component_order"])==VOIGT
        assert d["length_to_m"]==1. and d["stress_to_MPa"]==1e-6
        assert close(d["point_load_locations"],[[.5,.1,.05]])
        assert close(d["point_load_forces_N"],[[0,0,-1000]])
        assert not len(d["loaded_faces"]) and not len(d["loaded_line_names"])
        X=d["nodes"][d["elements"]]; U=d["displacement"][d["elements"]]; C=d["element_C"]
    assert X.shape[1:]==(20,3)
    lo=X.min(axis=1); hi=X.max(axis=1); h=hi-lo
    # This benchmark's brick map is affine with x,y,z natural axes
    # aligned. Validate every node before exploiting that property.
    assert np.all(h>0)
    assert close(X,lo[:,None,:]+(h20.NATURAL[None,:,:]+1)*h[:,None,:]/2)
    out=np.zeros((8,9,7))
    qg,wg=np.polynomial.legendre.leggauss(ng)
    for j,(_,axis,tang,c,a,b,n) in enumerate(faces):
        side=int(n[axis])
        boundary=hi[:,axis] if side==1 else lo[:,axis]
        ids=np.flatnonzero((abs(boundary-c)<1e-12)&(lo[:,tang]>=a-1e-12)&(hi[:,tang]<=b+1e-12))
        # Confirm full face area; check every axial slab's transverse tiling.
        xs=np.unique(np.r_[lo[ids,0],hi[ids,0]])
        for l,r in zip(xs[:-1],xs[1:]):
            es=ids[(abs(lo[ids,0]-l)<1e-12)&(abs(hi[ids,0]-r)<1e-12)]
            es=es[np.argsort(lo[es,tang])]
            assert close([lo[es[0],tang],hi[es[-1],tang]],[a,b])
            assert close(hi[es[:-1],tang],lo[es[1:],tang])
        for k,l,r in rect_parts(xs):
            es=ids[(lo[ids,0]<r-1e-13)&(hi[ids,0]>l+1e-13)]
            assert len(es)>0 and close(lo[es,0],lo[es[0],0]) and close(hi[es,0],hi[es[0],0])
            xx,wx=gauss(l,r,ng)
            for x,w in zip(xx,wx):
                for q,v in zip(qg,wg):
                    natural=np.zeros(3); natural[axis]=side; natural[tang]=q
                    natural[0]=2*(x-lo[es[0],0])/h[es[0],0]-1
                    _,D=h20.shapes(natural)
                    grad=np.einsum("eni,nj->eij",U[es],D)*2/h[es,None,:]
                    eps=np.stack((grad[:,0,0],grad[:,1,1],grad[:,2,2],
                        grad[:,1,2]+grad[:,2,1],grad[:,0,2]+grad[:,2,0],
                        grad[:,0,1]+grad[:,1,0]),axis=1)
                    t=traction(np.einsum("eij,ej->ei",C[es],eps)/1e6,n)
                    add(out[j,k],w*v*h[es,tang]/2,t,n)
    return out

def rows(arrays,faces):
    rs=[]
    for label,arr in zip(MODELS,arrays):
        for reg,ks in REGIONS.items():
            span=sum(CUTS[k+1]-CUTS[k] for k in ks)
            for j in range(9):
                selected=arr[:,ks,:] if j==8 else arr[j:j+1,ks,:]
                vals=selected.sum(axis=(0,1)); vals[6]=selected[:,:,6].max()
                width=sum(f[5]-f[4] for f in faces) if j==8 else faces[j][5]-faces[j][4]
                assert close(vals[0],span*width),(label,reg,j,vals[0],span*width)
                vals[1:6]=np.sqrt(vals[1:6]/vals[0])
                rms=np.linalg.norm(vals[1:4])
                assert close(rms,np.hypot(*vals[4:6]))
                rs.append(dict(model=label,region=reg,face="all" if j==8 else faces[j][0],
                    area_m2=vals[0],rms_MPa=rms,tx_rms_MPa=vals[1],ty_rms_MPa=vals[2],
                    tz_rms_MPa=vals[3],normal_rms_MPa=vals[4],tangential_rms_MPa=vals[5],
                    sampled_max_MPa=vals[6]))
    return rs

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path("."))
    parser.add_argument("--out",type=Path,default=Path("output/free_surface_traction"))
    args=parser.parse_args(); root=args.root.resolve()
    sys.path[:0]=[str(root/"fem3d"),str(root/"tools")]
    import h20
    import generate_fig9_uniform_LE as helper
    from csf.cuf.csf_bridge import CSFCUFModelBridge
    from csf.cuf.solver.compiled_field import CompiledDisplacementField
    bridge=CSFCUFModelBridge.from_yaml(root/"models/C12_h1.yaml")
    faces=contour(root)
    problem=yaml.safe_load((root/"problem/C12_h1_edge.yaml").read_text())["problem"]
    assert problem["type"]=="double_clamped_point_load" and problem["x_fraction"]==.5
    assert problem["point"]=={"y":.1,"z":.05} and problem["components"]=={"z":-1000.}
    results=[]
    for nx,ns,ng in ((4,7,3),(5,9,5)):
        arrays=[]
        for tag in TAGS:
            print("Recovering",tag,nx,ns,flush=True)
            arrays.append(cuf(root,faces,tag,nx,ns,bridge,helper,CompiledDisplacementField))
        print("Recovering FEM3D",ng,flush=True)
        arrays.append(fem(root,faces,ng,h20))
        results.append(rows(arrays,faces))
    coarse,fine=results
    for a,b in zip(coarse,fine):
        assert (a["model"],a["region"],a["face"])==(b["model"],b["region"],b["face"])
        b["quadrature_change_MPa"]=abs(a["rms_MPa"]-b["rms_MPa"])
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/"free_surface_traction.csv").open("w",newline="") as fp:
        w=csv.DictWriter(fp,fieldnames=list(fine[0]));w.writeheader();w.writerows(fine)
    for r in fine:
        if r["face"]=="all" or r["region"]=="interior_excluding_load_and_ends":
            print(r["model"],r["region"],r["face"],format(r["rms_MPa"],".6f"),
                  "normal",format(r["normal_rms_MPa"],".6f"),"tangent",format(r["tangential_rms_MPa"],".6f"))
    lines=["# Free lateral surface traction audit","",
        "Exact target: traction vector t = sigma n = 0 away from the point load. "
        "The clamped end faces are not free surfaces and are not integrated.",
        "The applied concentrated force is at (0.5, 0.1, 0.05) m. "
        "An axial strip 0.49 < x < 0.51 m is excluded from all lateral faces. "
        "A second metric also excludes x < 0.025 and x > 0.975 m near the clamps.",
        "The eight contour faces are checked individually. RMS = sqrt(integral(|t|^2 dA)/A), in MPa. "
        "Normal and tangential RMS are decomposed using the outward unit normal. Maximum is sampled, not an exact supremum.",
        "CUF integration is split at longitudinal FE and transverse domain boundaries. H20 integration is split at brick faces. "
        "Both evaluate the displacement-derived stress at the boundary, with no averaging. "
        "Each physical face area and its partition are verified. Results use 5 x 9 Gauss points for CUF and 5 x 5 for H20; "
        "the CSV records the RMS difference from 4 x 7 and 3 x 3 respectively. This is quadrature verification on fixed solutions, not mesh convergence.",
        "", "## Area-weighted RMS (MPa)", "",
        "| Region | Face | LE22 | L150-L100 | FEM3D H20 S50 |","|---|---|---:|---:|---:|"]
    for reg in REGIONS:
        for face in ["all",*NAMES]:
            q=[next(r for r in fine if r["model"]==m and r["region"]==reg and r["face"]==face) for m in MODELS]
            lines.append(f"| {reg} | {face} | "+" | ".join(f"{r['rms_MPa']:.6f}" for r in q)+" |")
    lines+=["","## Files","","- [Full metrics and quadrature verification](free_surface_traction.csv)"]
    (args.out/"free_surface_traction.md").write_text("\n".join(lines)+"\n")
    print("Maximum RMS quadrature change:",max(r["quadrature_change_MPa"] for r in fine))

if __name__=="__main__":
    main()
