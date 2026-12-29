"""Recover Figure 9 profiles from a solved H8 or H20 checkpoint in physical coordinates."""
import argparse
from pathlib import Path
import numpy as np
from h8_recovery import locate,recover_gauss,bounding_boxes,stress_from_field

def run(checkpoint,output,y_m=.1,z_m=.045,samples=201,reference_dir=None,stress_source="auto",sample_coordinates=None):
    with np.load(checkpoint,allow_pickle=False) as d:
        if str(d["status"])!="solved_opensees": raise ValueError("Expected solved checkpoint")
        X=d["nodes"]; e=d["elements"]; u=d["displacement"]; stress=d["gauss_stress"]
        l=float(d["length_to_m"]); st=float(d["stress_to_MPa"])
        nnode=e.shape[1]
        if stress_source=="auto": stress_source="gauss" if nnode==8 else "field"
        if stress_source=="gauss" and (nnode!=8 or list(d["gauss_stress_component_order"])!=["xx","yy","zz","xy","yz","xz"]):
            raise ValueError("Gauss extrapolation is currently verified only for H8")
        C=d["element_C"] if stress_source=="field" else None
        if C is not None and list(d["element_C_component_order"])!=["xx","yy","zz","yz","xz","xy"]:
            raise ValueError("Unexpected constitutive order")
        boxes=bounding_boxes(X,e)
        def sigma(i,q):
            return (stress_from_field(X[e[i]],u[e[i]],q,C[i])[0] if C is not None
                    else recover_gauss(stress[i],q)[0])*st
        xs=np.unique(np.r_[np.linspace(float(d["x0"]),float(d["x1"]),samples),X[:,0]])
        if reference_dir is not None:
            for name in ("abaqus_w.csv","abaqus_stress.csv"):
                xp=np.loadtxt(Path(reference_dir)/name,delimiter=",",skiprows=1)[:,0]/l
                xs=np.unique(np.r_[xs,xp[(xp>=xs[0])&(xp<=xs[-1])]])
        # Optional geometry-only sampling grid, in physical metres.
        # Retains the verified Figure 9 sampling without digitized responses.
        if sample_coordinates is not None:
            xp=np.loadtxt(sample_coordinates,delimiter=",",skiprows=1,ndmin=1)/l
            if xp.ndim!=1 or not np.isfinite(xp).all():
                raise ValueError("Expected finite, one-column sample coordinates")
            xs=np.unique(np.r_[xs,xp[(xp>=xs[0])&(xp<=xs[-1])]])
        out=[]
        for x in xs:
            p=[x,y_m/l,z_m/l]
            i,q,N=locate(X,e,p,"left",boxes)
            j,r,_=locate(X,e,p,"right",boxes)
            out.append([x*l,(N@u[e[i]])[2]*l*1000,sigma(i,q),sigma(j,r)])
    output=Path(output);output.parent.mkdir(parents=True,exist_ok=True)
    np.savetxt(output,out,delimiter=",",header="x_m,w_mm,sigma_left_MPa,sigma_right_MPa",comments="")
    return np.asarray(out)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("checkpoint");p.add_argument("output")
    p.add_argument("--y-m",type=float,default=.1);p.add_argument("--z-m",type=float,default=.045);p.add_argument("--samples",type=int,default=201)
    p.add_argument("--reference-dir",type=Path,help="Also evaluate at digitized reference coordinates")
    p.add_argument("--sample-coordinates",type=Path,help="Also evaluate at coordinates from a one-column x_m CSV")
    p.add_argument("--stress-source",choices=["auto","field","gauss"],default="auto")
    a=p.parse_args();run(a.checkpoint,a.output,a.y_m,a.z_m,a.samples,a.reference_dir,a.stress_source,a.sample_coordinates)
