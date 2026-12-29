"""Plot numerical Figure 9 profiles and optionally validate against the published curves."""
import argparse,csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FormatStrFormatter

ROOT=Path(__file__).resolve().parents[1]

# Display labels only; preserve original profile identifiers in metrics.csv.
PLOT_LABELS = {
    "LE_h1": "CUF LE22",
    "LE_h1_p66_local_web1_corner_p4_L150_L100": "CUF L150-L100",
    "C_contour_graded108_t5_profile": "FEM3D NX108 T5 S100",
    "C_contour_graded118_t5_profile": "FEM3D NX118 T5 S100",
    "C_contour_graded118_t5_s60_profile": "FEM3D NX118 T5 S60",
    "C_contour_graded118_t5_s50_profile": "FEM3D H20 (S50)",
}
def read_ref(path):
    a=np.loadtxt(path,delimiter=",",skiprows=1)
    if a.ndim!=2 or a.shape[1]!=2 or not np.isfinite(a).all() or np.any(np.diff(a[:,0])<=0):
        raise ValueError(f"Invalid reference {path}")
    return a
def read_profile(path):
    a=np.loadtxt(path,delimiter=",",skiprows=1)
    if a.ndim!=2 or a.shape[1]!=4 or not np.isfinite(a).all() or np.any(np.diff(a[:,0])<=0):
        raise ValueError(f"Invalid profile {path}")
    return a
def segments(a,gap):
    return [s for s in np.split(a,np.flatnonzero(np.diff(a[:,0])>gap)+1) if len(s)>1]
def errors(d,ref,k,gap):
    # Evaluate on actual digitized coordinates, no extrapolation or gap bridging.
    num=den=0.; count=0
    for seg in segments(ref,gap):
        s=seg[(seg[:,0]>=d[0,0])&(seg[:,0]<=d[-1,0])]
        if len(s)<2: continue
        x,b=s.T; a=np.interp(x,d[:,0],d[:,k])
        w=np.diff(x)/2
        v=(a-b)**2
        num+=np.sum(w*(v[:-1]+v[1:]))
        den+=np.sum(w*(b[:-1]**2+b[1:]**2))
        count+=len(x)
    return (100*np.sqrt(num/den) if den>0 else np.nan),count
def run(profiles,output,refdir=ROOT/"reference/abaqus",show_abaqus=True):
    output=Path(output); output.mkdir(parents=True,exist_ok=True)
    refs=[read_ref(Path(refdir)/n) for n in ("abaqus_w.csv","abaqus_stress.csv")] if show_abaqus else None
    data=[(str(Path(p).parent.name)+"/"+Path(p).stem,read_profile(p)) for p in profiles]
    rows=[]
    for name,d in data:
        row={"profile":name}
        # Midspan values are physical results from the numerical profile.
        # The published-reference error fields belong solely to external validation.
        for k,key in [(1,"w"),(2,"sigma_left"),(3,"sigma_right")]:
            if show_abaqus:
                r=refs[0 if k==1 else 1]
                row[key+"_L2_pct"],row[key+"_samples"]=errors(d,r,k,np.inf if k==1 else .012)
            row[key+"_midspan"]=np.interp(.5,d[:,0],d[:,k]) if d[0,0]<=.5<=d[-1,0] else np.nan
        if show_abaqus:
            row["table1_w_error_pct"]=100*abs(row["w_midspan"]+3.441)/3.441
            row["table1_sigma_left_error_pct"]=100*abs(row["sigma_left_midspan"]-259.8)/259.8
        rows.append(row)
    if rows:
        with (output/"metrics.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    # Paper-style rendering. Only presentation changes; CSV and norms above
    # retain the original units, sample coordinates and numerical calculations.
    styles = {
        "LE_h1": ("#cc3743","o","-"),
        "LE_h1_p66_local_web1_corner_p4_L150_L100": ("#2254bf","^",(0,(3,2))),
        "C_contour_graded108_t5_profile": ("#cc3743","o","-"),
        "C_contour_graded118_t5_profile": ("#2254bf","^",(0,(3,2))),
        "C_contour_graded118_t5_s60_profile": ("#ad309a","s","-"),
        "C_contour_graded118_t5_s50_profile": ("#058145","D",(0,(2.5,2))),
    }
    fallback = [("#cc3743","o","-"),("#2254bf","^","--"),
                ("#ad309a","s","-"),("#058145","D","--")]
    with matplotlib.rc_context({
        "font.family":"DejaVu Sans",
        "font.size":10, "pdf.fonttype":42,
        "axes.linewidth":.65, "axes.unicode_minus":False,
        "mathtext.fontset":"dejavusans",
    }):
        for name,limits in [("fig9_profiles",(0,1)),("fig9_midspan",(.4,.6))]:
            zoom = name == "fig9_midspan"
            fig,axes = plt.subplots(2,1,figsize=(5.9,8.85),layout="constrained")
            for j,k in enumerate((1,2)):
                ax=axes[j]
                scale=100.0 if j else 1.0
                if show_abaqus:
                    for idx,s in enumerate(segments(refs[j],np.inf if j==0 else .012)):
                        ax.plot(s[:,0],s[:,1]/scale,color="black",lw=1.05,
                                label="ABAQUS (digitized)" if idx==0 else None)
                for i,(tag,d) in enumerate(data):
                    key=Path(tag).name
                    col,marker,ls=styles.get(key,fallback[i%len(fallback)])
                    # Mark a subset of real sample points evenly over the
                    # visible length. The complete profile is still plotted.
                    xx=d[:,0]
                    target=np.linspace(limits[0],limits[1],19 if zoom else 33)
                    m=np.clip(np.searchsorted(xx,target),0,len(xx)-1)
                    prev=np.maximum(m-1,0)
                    m=np.where(abs(xx[prev]-target)<abs(xx[m]-target),prev,m)
                    m=np.unique(m[(xx[m]>=limits[0])&(xx[m]<=limits[1])])
                    ax.plot(xx,d[:,k]/scale,c=col,marker=marker,ms=3.0 if j else 2.8,
                            mew=.65,mfc="white",markevery=m.tolist(),
                            ls=ls,lw=.8,label=PLOT_LABELS.get(key,tag))
                ax.set_xlim(limits if zoom else (-.01,1.01))
                step=.025 if zoom else .1
                ax.xaxis.set_major_locator(MultipleLocator(step))
                ax.xaxis.set_minor_locator(MultipleLocator(step/2))
                ax.xaxis.set_major_formatter(FormatStrFormatter("%.3f" if zoom else "%.1f"))
                ax.yaxis.set_major_locator(MultipleLocator(.5))
                ax.yaxis.set_minor_locator(MultipleLocator(.25))
                ax.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
                ax.tick_params(which="major",length=4,width=.65,labelsize=9.4)
                ax.tick_params(which="minor",length=2.1,width=.55)
                ax.grid(ls=(0,(2.5,2.5)),color="#a0a0a0" if j else "#777777",lw=.45)
                ax.set_axisbelow(True)
                ax.set_xlabel("CSF longitudinal x [m]",fontsize=10.5)
                ax.set_ylabel(r"$\sigma_{yy}$ / [100 MPa]" if j else "w / [mm]",fontsize=11)
                ax.set_title(r"(b) Axial stress, $\sigma_{yy}$ (left limit)" if j
                             else r"(a) Vertical displacement, $w$",loc="left",
                             fontfamily="DejaVu Serif",fontsize=10.4)
                if zoom and not j:
                    # Choose limits from the entire visible data range, not
                    # from the full-span displacement extrema.
                    fields=([(refs[0][:,0],refs[0][:,1])] if show_abaqus else [])+[(d[:,0],d[:,1]) for _,d in data]
                    vals=np.concatenate([v[(x>=limits[0])&(x<=limits[1])] for x,v in fields])
                    if len(vals):
                        lo,hi=float(vals.min()),float(vals.max())
                        pad=max(.05*(hi-lo),.02)
                        ax.set_ylim(lo-pad,hi+pad)
                else:
                    # Use the source figure's scales where possible, and
                    # expand rather than clip if a supplied model exceeds them.
                    lo,hi=ax.get_ylim()
                    nominal=(-.5,2.75) if j else (-3.75,.5)
                    ax.set_ylim(min(lo,nominal[0]),max(hi,nominal[1]))
            axes[0].legend(loc="lower center",bbox_to_anchor=(.5,1.15),ncol=2,
                           fontsize=9,frameon=False,borderaxespad=0,
                           labelspacing=.35,handletextpad=.45,handlelength=2.2)
            fig.suptitle("C-section benchmark - Figure 9",fontsize=12)
            for ext in ("webp",):
                fig.savefig(output/(name+"."+ext),dpi=160,pil_kwargs={"quality":85,"method":6})
            plt.close(fig)
    return rows
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("profiles",nargs="*");p.add_argument("--out",type=Path,default=ROOT/"fem3d/output/fig9")
    p.add_argument("--reference-only",action="store_true")
    p.add_argument("--no-abaqus",action="store_true",help="Plot numerical profiles and export midspan values only; do not read published reference data")
    a=p.parse_args()
    if not a.profiles and not a.reference_only: p.error("Supply profiles or --reference-only")
    if a.profiles and a.reference_only: p.error("Select profiles OR --reference-only")
    if a.reference_only and a.no_abaqus: p.error("--no-abaqus requires numerical profiles")
    for row in run(a.profiles,a.out,show_abaqus=not a.no_abaqus): print(row)
