#!/usr/bin/env python3
"""Compare cross-sectional force/moment resultants of the C-section benchmark.

Run from benchmark root after placing both Python files in tools:
    python tools/compare_section_actions.py

No new structural analyses. All stresses are recovered from the original
displacement fields. The implementation is for the homogeneous prismatic
benchmark, with affine H20 bricks and axis-aligned CSF rectangles.
"""
from pathlib import Path
import argparse, csv, sys
import numpy as np
from check_volume_residual import load, evaluate, gauss, TAGS

LABELS = ("CUF LE22", "CUF L150-L100", "FEM3D H20 S50")
FIELDS = ("N", "Vy", "Vz", "T", "My", "Mz")
UNITS = ("N", "N", "N", "N m", "N m", "N m")
REGIONS = (("global",0.,1.),("outer_left",0.,.425),("transition_left",.425,.45),
           ("core",.45,.55),("transition_right",.55,.575),("outer_right",.575,1.))
TOL=2e-12
# A cubic CUF longitudinal displacement can produce a cubic stress
# resultant through transverse derivatives. H20 has axial degree at most
# two on affine bricks. Four samples recover both exactly; a fifth
# independent point checks the polynomial reconstruction.
QX=np.array([-1.,-1/3,1/3,1.])
VAND=np.linalg.inv(np.polynomial.polynomial.polyvander(QX,3))
CHECK_X=.217

def write(path, rows):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)

def polygon_props(cells):
    # Take a single axial element; physical transverse areas do not vary.
    c=[v for v in cells if v["i"]==0]
    a=np.array([4*np.prod(v["h"][1:]) for v in c])
    yz=np.array([v["center"][1:] for v in c])
    return a.sum(), np.sum(a[:,None]*yz,axis=0)/a.sum()

def cuf_sections(cells, origin, n, qx):
    """Integrate each of 12 disjoint CSF domains; sum to whole section."""
    q,w=gauss(n); total=np.zeros((22,len(qx),6))
    for c in cells:
        h=c["h"]; center=c["center"]
        # Positive x cut normal: traction = (sigma_xx, sigma_yx, sigma_zx).
        t=evaluate(c["stress"],[qx,q,q])[...,0]
        y=center[1]+h[1]*q[:,None]-origin[0]
        z=center[2]+h[2]*q[None,:]-origin[1]
        # r=(0,y,z); moments are r cross traction, all about centroid.
        moments=np.stack((y*t[...,2]-z*t[...,1],z*t[...,0],-y*t[...,0]),axis=-1)
        total[c["i"]]+=np.einsum("i,j,qijc->qc",w,w,np.concatenate((t,moments),axis=-1))*h[1]*h[2]
    first=sorted([c for c in cells if c["j"]==0],key=lambda c:c["i"])
    edges=np.r_[first[0]["lo"][0],[c["hi"][0] for c in first]]
    edges[[0,-1]]=[0.,1.]
    return edges,total

class FemSections:
    """Direct H20 stress integration, not Gauss-stress extrapolation."""
    def __init__(self,path,h20,origin,expected_area,Cref):
        self.h20=h20;self.origin=origin
        with np.load(path,allow_pickle=False) as d:
            assert str(d["status"])=="solved_opensees" and str(d["element_type"])=="H20"
            assert float(d["length_to_m"])==1 and float(d["stress_to_MPa"])==1e-6
            assert tuple(d["element_C_component_order"])==("xx","yy","zz","yz","xz","xy")
            X=d["nodes"]; e=d["elements"]; self.U=d["displacement"][e]; self.C=d["element_C"]
            self.edges=d["axial_stations"]
            p=X[e]; self.center=(p.min(1)+p.max(1))/2;self.h=(p.max(1)-p.min(1))/2
            # Verify actual affine geometry, node ordering and constant material.
            np.testing.assert_allclose(p,self.center[:,None,:]+self.h[:,None,:]*h20.NATURAL,rtol=0,atol=TOL)
            np.testing.assert_allclose(self.C,np.broadcast_to(Cref,self.C.shape),rtol=1e-12,atol=1e-3)
            assert np.all(self.h>0)
            self.slab=np.searchsorted(self.edges,self.center[:,0])-1
            np.testing.assert_allclose(self.center[:,0]-self.h[:,0],self.edges[self.slab],atol=TOL,rtol=0)
            np.testing.assert_allclose(self.center[:,0]+self.h[:,0],self.edges[self.slab+1],atol=TOL,rtol=0)
            # Check geometric equivalence by section area and first moments.
            a=4*self.h[:,1]*self.h[:,2]
            for k in range(len(self.edges)-1):
                ids=self.slab==k
                np.testing.assert_allclose(a[ids].sum(),expected_area,rtol=1e-12)
                np.testing.assert_allclose(a[ids]@self.center[ids,1:]/a[ids].sum(),origin,atol=TOL)
            self.load_x=d["point_load_locations"][0];self.force=d["point_load_forces_N"][0]
            assert len(d["point_load_locations"])==1
            # Independent reference from the actual support reactions.
            ids=d["support_nodes"];R=d["support_reactions"]
            self.left_pos=X[ids][np.isclose(X[ids,0],0,atol=TOL,rtol=0)]
            self.left_R=R[np.isclose(X[ids,0],0,atol=TOL,rtol=0)]
            self.right_pos=X[ids][np.isclose(X[ids,0],1,atol=TOL,rtol=0)]
            self.right_R=R[np.isclose(X[ids,0],1,atol=TOL,rtol=0)]
            assert len(self.left_R)+len(self.right_R)==len(R)
    def integrate(self,n,qx):
        q,w=gauss(n);out=np.zeros((len(self.edges)-1,len(qx),6))
        for k,r in enumerate(qx):
            acc=np.zeros((len(self.h),6))
            for s,ws in zip(q,w):
                for t,wt in zip(q,w):
                    _,D=self.h20.shapes((r,s,t))
                    # For affine brick J=diag(h), the physical gradient is
                    # the natural derivative divided by each half-length.
                    g=np.einsum("eni,nj->eij",self.U,D)/self.h[:,None,:]
                    eps=np.stack((g[:,0,0],g[:,1,1],g[:,2,2],
                        g[:,1,2]+g[:,2,1],g[:,0,2]+g[:,2,0],g[:,0,1]+g[:,1,0]),axis=-1)
                    tr=np.einsum("eij,ej->ei",self.C,eps)[:,[0,5,4]]
                    y=self.center[:,1]+s*self.h[:,1]-self.origin[0]
                    z=self.center[:,2]+t*self.h[:,2]-self.origin[1]
                    m=np.stack((y*tr[:,2]-z*tr[:,1],z*tr[:,0],-y*tr[:,0]),axis=-1)
                    acc+=np.column_stack((tr,m))*(ws*wt*self.h[:,1]*self.h[:,2])[:,None]
            np.add.at(out[:,k,:],self.slab,acc)
        return out
    def static(self,x,include_load):
        # Left free body: internal positive-x traction balances ALL
        # applied forces and moments on its left. No stress recovery used.
        ref=np.r_[x,self.origin]
        F=self.left_R.sum(0);M=np.cross(self.left_pos-ref,self.left_R).sum(0)
        if include_load:
            F+=self.force; M+=np.cross(self.load_x-ref,self.force)
        return -np.r_[F,M]
    def static_right(self,x,include_load):
        ref=np.r_[x,self.origin]
        F=self.right_R.sum(0);M=np.cross(self.right_pos-ref,self.right_R).sum(0)
        if include_load:
            F+=self.force; M+=np.cross(self.load_x-ref,self.force)
        return np.r_[F,M]

class Profile:
    def __init__(self,edges,vals):
        self.edges=edges
        self.coeff=np.einsum("ij,ejk->eik",VAND,vals)
    def value(self,x,side):
        j=np.argmin(abs(self.edges-x))
        if abs(self.edges[j]-x)<TOL:
            x=self.edges[j]; i=j-1 if side=="left" else j
        else:i=np.searchsorted(self.edges,x)-1
        i=np.clip(i,0,len(self.edges)-2)
        q=(2*x-self.edges[i]-self.edges[i+1])/(self.edges[i+1]-self.edges[i])
        return np.array([1,q,q*q,q*q*q])@self.coeff[i]
    def inside(self,x,i):
        q=(2*x-self.edges[i]-self.edges[i+1])/(self.edges[i+1]-self.edges[i])
        return np.array([1,q,q*q,q*q*q])@self.coeff[i]

def merge(*arrays):
    v=np.sort(np.concatenate(arrays));out=[v[0]]
    for x in v[1:]:
        if x-out[-1]>TOL:out.append(x)
    return np.array(out)

def metrics(profiles,fem,grid):
    # Four-point longitudinal Gauss integrates squared cubic exactly.
    q,w=gauss(4); rows=[]
    for region,a,b in REGIONS:
        g=grid[(grid>=a-TOL)&(grid<=b+TOL)]
        assert abs(g[0]-a)<TOL and abs(g[-1]-b)<TOL
        squares=np.zeros((3,6)); eq=np.zeros((3,6));ref2=np.zeros(6)
        for l,r in zip(g[:-1],g[1:]):
            for qq,ww in zip(q,w):
                x=(l+r)/2+qq*(r-l)/2;weight=ww*(r-l)/2
                vs=np.array([p.value(x,"right") for p in profiles]);ref=vs[2]
                squares+=weight*(vs-ref)**2
                ref2+=weight*ref**2
                eq+=weight*(vs-fem.static(x,x>fem.load_x[0]))**2
        for i,label in enumerate(LABELS):
            for k,field in enumerate(FIELDS):
                ref_rms=np.sqrt(ref2[k]/(b-a)); rms=np.sqrt(squares[i,k]/(b-a))
                # Near-zero reference fields: use absolute errors only.
                floor=1e-6*(np.linalg.norm(fem.force) if k<3 else np.linalg.norm(fem.force)*(grid[-1]-grid[0]))
                rows.append(dict(region=region,x_start_m=a,x_end_m=b,model=label,field=field,unit=UNITS[k],
                    reference_rms=ref_rms,rms_vs_fem=rms,relative_L2_pct=100*rms/ref_rms if ref_rms>floor else "",
                    rms_vs_fem_reaction_equilibrium=np.sqrt(eq[i,k]/(b-a))))
    return rows

def chart(out,profiles,fem,grid,rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11})
    colors=("#b63240","#285b9d","#167253")
    # Keep both traces at every genuine boundary: vertical jumps are visible.
    xx=np.repeat(merge(grid,np.linspace(0,1,1001)),2)
    sides=np.tile(["left","right"],len(xx)//2)
    values=np.array([[p.value(x,s) for x,s in zip(xx,sides)] for p in profiles])
    stat=np.array([fem.static(x,x>fem.load_x[0]+TOL or abs(x-fem.load_x[0])<TOL and s=="right") for x,s in zip(xx,sides)])
    titles=("Axial force N","Shear force Vy","Shear force Vz","Torsional moment T","Bending moment My","Bending moment Mz")
    for zoom in (False,True):
        fig,axs=plt.subplots(3,2,figsize=(12,10),sharex=True)
        for k,ax in enumerate(axs.flat):
            ax.axvspan(.425,.575,color="#e8eef5",alpha=.7);ax.axvspan(.45,.55,color="#d8e6f4",alpha=.7)
            for i,label in enumerate(LABELS):
                ax.plot(xx,values[i,:,k],color=colors[i],lw=1.5,ls=("-","--","-.")[i],label=label)
            ax.plot(xx,stat[:,k],color="#444444",lw=1,ls=":",label="Equilibrium from FEM reactions")
            ax.axhline(0,color="#aaaaaa",lw=.6);ax.set_title(titles[k],loc="left");ax.set_ylabel(UNITS[k]);ax.grid(ls=":",alpha=.45)
            ax.set_xlim((.4,.6) if zoom else (0,1))
            if zoom:
                subset=(xx>=.4)&(xx<=.6)
                yy=np.r_[values[:,:,k][:,subset].ravel(),stat[subset,k]]
                dy=max(np.ptp(yy)*.08,1e-9);ax.set_ylim(yy.min()-dy,yy.max()+dy)
        for ax in axs[-1]:ax.set_xlabel("Longitudinal coordinate x [m]")
        fig.suptitle("C-section - internal section actions"+(" (midspan detail)" if zoom else ""),fontsize=18)
        fig.legend(*axs[0,0].get_legend_handles_labels(),loc="upper center",bbox_to_anchor=(.5,.95),ncol=2,frameon=False)
        fig.tight_layout(rect=(0,0,1,.88));fig.savefig(out/("section_actions_midspan.webp" if zoom else "section_actions_profiles.webp"),dpi=170);plt.close(fig)
    fig,axs=plt.subplots(2,3,figsize=(13,7.5))
    for k,ax in enumerate(axs.flat):
        vals=[next(r["rms_vs_fem"] for r in rows if r["region"]=="global" and r["model"]==m and r["field"]==FIELDS[k]) for m in LABELS[:2]]
        ax.bar([0,1],vals,color=colors[:2],width=.55)
        ax.set_xticks([0,1],["LE22","L150-L100"]);ax.set_title(titles[k]);ax.set_ylabel("RMS ["+UNITS[k]+"]")
        ax.set_ylim(0,max(max(vals)*1.25,1e-12));ax.grid(axis="y",ls=":",alpha=.4);ax.set_axisbelow(True)
        for j,v in enumerate(vals):ax.text(j,v,f"{v:.4g}",ha="center",va="bottom")
    fig.suptitle("Full-span RMS of section actions vs FEM3D H20 S50",fontsize=17)
    fig.tight_layout(rect=(0,0,1,.94));fig.savefig(out/"section_actions_rms.webp",dpi=170);plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,default=Path("."));p.add_argument("--out",type=Path,default=Path("output/section_actions"))
    args=p.parse_args();root=args.root.resolve();out=args.out;out.mkdir(parents=True,exist_ok=True)
    sys.path[:0]=[str(root/"tools"),str(root/"fem3d")]
    import h20, generate_fig9_uniform_LE as helper
    from csf.cuf.csf_bridge import CSFCUFModelBridge
    from csf.cuf.solver.compiled_field import CompiledDisplacementField
    bridge=CSFCUFModelBridge.from_yaml(root/"models/C12_h1.yaml")
    profiles=[];checks=[]
    for tag,label in zip(TAGS,LABELS):
        print("Integrating",label,flush=True)
        cells=load(root,tag,bridge,CompiledDisplacementField,helper)
        area,origin=polygon_props(cells)
        if profiles:
            np.testing.assert_allclose(area,area_first,rtol=1e-12)
            np.testing.assert_allclose(origin,origin_first,atol=TOL,rtol=0)
        else: area_first,origin_first=area,origin.copy()
        e,v=cuf_sections(cells,origin,9,QX)
        _,v7=cuf_sections(cells,origin,7,QX)
        profile=Profile(e,v);_,test=cuf_sections(cells,origin,9,np.array([CHECK_X]))
        expected=np.einsum("i,eik->ek",[1,CHECK_X,CHECK_X**2,CHECK_X**3],profile.coeff)
        np.testing.assert_allclose(test[:,0],expected,atol=1e-6,rtol=1e-9)
        np.testing.assert_allclose(v,v7,atol=1e-6,rtol=1e-9)
        checks.append((label,np.max(abs(v-v7)),np.max(abs(test[:,0]-expected))))
        profiles.append(profile)
    print("Integrating FEM3D",flush=True)
    dom,_=helper.observation_domain(bridge,CompiledDisplacementField.load(root/"output"/TAGS[0]/(TAGS[0]+".cuf.npz")),.3,*cells[0]["center"][1:])
    C=bridge.constitutive_provider.matrix(x=.3,domain_id=dom,y=cells[0]["center"][1],z=cells[0]["center"][2])
    fem=FemSections(root/"output/C_contour_graded118_t5_s50_solution.npz",h20,origin,area,C)
    v=fem.integrate(3,QX);v5=fem.integrate(5,QX);profile=Profile(fem.edges,v)
    test=fem.integrate(3,np.array([CHECK_X]))[:,0]
    expected=np.einsum("i,eik->ek",[1,CHECK_X,CHECK_X**2,CHECK_X**3],profile.coeff)
    np.testing.assert_allclose(v,v5,atol=1e-6,rtol=1e-9);np.testing.assert_allclose(test,expected,atol=1e-6,rtol=1e-9)
    checks.append((LABELS[2],np.max(abs(v-v5)),np.max(abs(test-expected))));profiles.append(profile)
    grid=merge(*[p.edges for p in profiles],np.array([a for _,a,b in REGIONS]+[b for _,a,b in REGIONS]))
    rows=metrics(profiles,fem,grid);write(out/"section_actions_metrics.csv",rows)
    # Store dense profiles with both one-sided limits; never smooth across a cut.
    data=[]
    for x in merge(grid,np.linspace(0,1,1001)):
        for side in ("left","right"):
            for label,p in zip(LABELS,profiles):
                data.append(dict(x_m=x,side=side,model=label,**dict(zip(FIELDS,p.value(x,side)))))
            data.append(dict(x_m=x,side=side,model="FEM reaction equilibrium",**dict(zip(FIELDS,fem.static(x,x>fem.load_x[0]+TOL or abs(x-fem.load_x[0])<TOL and side=="right")))))
    write(out/"section_actions_profiles.csv",data)
    x=fem.load_x[0]; expected_jump=-np.r_[fem.force,np.cross(fem.load_x-np.r_[x,origin],fem.force)]
    jumps=[]
    for label,p in zip(LABELS,profiles):
        actual=p.value(x,"right")-p.value(x,"left")
        for field,unit,a,b in zip(FIELDS,UNITS,actual,expected_jump):
            jumps.append(dict(model=label,field=field,unit=unit,actual_jump=a,expected_jump=b,error=a-b))
    write(out/"section_actions_midspan_jump.csv",jumps)
    chart(out,profiles,fem,grid,rows)
    # External statics cross-check; both support reactions independently
    # produce the same equilibrium solution to numerical solve tolerance.
    balance=max(np.max(abs(fem.static(x,x>.5)-fem.static_right(x,x<.5))) for x in (.1,.4,.6,.9))
    lines=["# Internal section actions - C-section benchmark","",
        "## Definition and scope","",
        "The positive-x section traction is integrated over the complete material area. In CSF coordinates x is longitudinal, and y,z are transverse. All moments use the same geometric centroid.",
        f"Area: {area:.10g} m²; centroid (y,z): ({origin[0]:.10g}, {origin[1]:.10g}) m.",
        "",r"$$\mathbf F=\int_A\boldsymbol\sigma\mathbf e_x\,dA,\qquad \mathbf M=\int_A(0,y-y_c,z-z_c)\times(\boldsymbol\sigma\mathbf e_x)\,dA.$$",
        "","The force components are N,Vy,Vz (N); moment components are T,My,Mz (N m). Positive-x traction convention applies on both sides. The FEM reaction equilibrium curve is a separate statics check, derived from the stored FEM support reactions and applied point force, not from recovered stresses. It is not a CUF reaction reconstruction.",
        "The section integral is evaluated on the original displacement-derived stress field, without stress averaging. Each longitudinal segment retains its own polynomial; one-sided limits are retained at interfaces. Four-point axial Gauss integrates the squared cubic differences exactly. Relative RMS is omitted when the FEM reference RMS is below one millionth of the applied force or force times member length; absolute RMS remains available.",
        "","## Full-span comparison with FEM3D H20 S50","",
        "| Action | Unit | FEM RMS | LE22 error RMS | L150-L100 error RMS | Reduction [%] |","|---|---|---:|---:|---:|---:|"]
    for k,f in enumerate(FIELDS):
        a,b=[next(r for r in rows if r["model"]==m and r["field"]==f and r["region"]=="global") for m in LABELS[:2]]
        av,bv=a["rms_vs_fem"],b["rms_vs_fem"]
        lines.append(f"| {f} | {UNITS[k]} | {a['reference_rms']:.6g} | {av:.6g} | {bv:.6g} | {100*(av-bv)/av:.3f} |")
    lines+=["","## Central region (0.45-0.55 m): RMS against FEM3D","",
        "| Action | Unit | LE22 | L150-L100 |","|---|---|---:|---:|"]
    for k,f in enumerate(FIELDS):
        a,b=[next(r["rms_vs_fem"] for r in rows if r["model"]==m and r["field"]==f and r["region"]=="core") for m in LABELS[:2]]
        lines.append(f"| {f} | {UNITS[k]} | {a:.6g} | {b:.6g} |")
    lines+=["","## Full-span RMS against equilibrium from FEM support reactions","",
        "| Action | Unit | LE22 | L150-L100 | FEM3D stress-integrated |","|---|---|---:|---:|---:|"]
    for k,f in enumerate(FIELDS):
        a=[next(r["rms_vs_fem_reaction_equilibrium"] for r in rows if r["model"]==m and r["field"]==f and r["region"]=="global") for m in LABELS]
        lines.append(f"| {f} | {UNITS[k]} | {a[0]:.6g} | {a[1]:.6g} | {a[2]:.6g} |")
    lines+=["","## Midspan point-load jump","",
        "Expected jump = negative applied point force and its moment about the section centroid. These are one-sided displacement-derived stress resultants, not assembled nodal forces; the finite-element weak equations do not impose an exact pointwise jump on the recovered stress field.",
        "| Action | Unit | Expected | LE22 | L150-L100 | FEM3D |","|---|---|---:|---:|---:|---:|"]
    for k,f in enumerate(FIELDS):
        a=[r["actual_jump"] for r in jumps if r["field"]==f]
        lines.append(f"| {f} | {UNITS[k]} | {expected_jump[k]:.6g} | {a[0]:.6g} | {a[1]:.6g} | {a[2]:.6g} |")
    lines+=["","## Numerical checks","",
        "Force and moment checks use separate physical units (N and N m); the table reports the largest numerical component difference in those respective SI magnitudes.",
        "| Model | Maximum section quadrature difference | Maximum polynomial verification difference |","|---|---:|---:|"]
    for label,a,b in checks:lines.append(f"| {label} | {a:.4e} | {b:.4e} |")
    lines += ["",f"Left/right FEM reaction equilibrium maximum numerical component difference: {balance:.4e} (N or N m).","",
        "## Figures","", "![Section actions](section_actions_profiles.webp)","",
        "![Midspan detail](section_actions_midspan.webp)","","![Global RMS](section_actions_rms.webp)","",
        "## Data","","- [Section profiles](section_actions_profiles.csv)","- [Regional and global metrics](section_actions_metrics.csv)","- [Midspan jumps](section_actions_midspan_jump.csv)",""]
    (out/"section_actions_report.md").write_text("\n".join(lines))
    print("\n".join(lines[:40]))
if __name__=="__main__":main()
