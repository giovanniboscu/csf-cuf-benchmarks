"""Plot recovered CSF-CUF and OpenSees FEM3D profiles."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FormatStrFormatter, MaxNLocator, AutoMinorLocator, ScalarFormatter

ROOT=Path(__file__).resolve().parents[1]

# Display labels only; preserve original profile identifiers in metrics.csv.
PLOT_LABELS = {
    "LE_h1": "CUF LE22",
    "LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28": "CUF P4 h28",
    "LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4": "CUF L150-L100 + end100",
    "LE_h1_p66_local_web1_corner_p4_L150_L100": "CUF L150-L100",
    "C_contour_graded108_t5_profile": "FEM3D NX108 T5 S100",
    "C_contour_graded118_t5_profile": "FEM3D NX118 T5 S100",
    "C_contour_graded118_t5_s60_profile": "FEM3D NX118 T5 S60",
    "C_contour_graded118_t5_s50_profile": "FEM3D H20 (S50)",
}
def read_profile(path):
    a=np.loadtxt(path,delimiter=",",skiprows=1)
    if a.ndim!=2 or a.shape[1]!=4 or not np.isfinite(a).all() or np.any(np.diff(a[:,0])<=0):
        raise ValueError(f"Invalid profile {path}")
    return a
def run(profiles,output):
    output=Path(output); output.mkdir(parents=True,exist_ok=True)
    data=[(str(Path(p).parent.name)+"/"+Path(p).stem,read_profile(p)) for p in profiles]
    # Paper-style rendering. Only presentation changes; CSV and norms above
    # retain the original units, sample coordinates and numerical calculations.
    styles = {
        "LE_h1": ("#cc3743","o","-"),
        "LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4": ("#ad309a","s","-."),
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
        for name,limits in [("fig9_profiles",(0,1)),("fig9_midspan",(.4,.6)),("fig9_left_clamp",(0,.1)),("fig9_right_clamp",(.9,1))]:
            zoom = name != "fig9_profiles"
            clamp_zoom = name in ("fig9_left_clamp", "fig9_right_clamp")
            fig,axes = plt.subplots(2,1,figsize=(5.9,8.85),layout="constrained")
            for j,k in enumerate((1,2)):
                ax=axes[j]
                scale=100.0 if j else 1.0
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
                step=.02 if clamp_zoom else (.025 if zoom else .1)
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
                if (zoom and not j) or clamp_zoom:
                    # Choose limits from the entire visible data range, not
                    # from the full-span displacement extrema.
                    fields=[(d[:,0],d[:,k]/scale) for _,d in data]
                    vals=np.concatenate([v[(x>=limits[0])&(x<=limits[1])] for x,v in fields])
                    if len(vals):
                        lo,hi=float(vals.min()),float(vals.max())
                        pad=max(.05*(hi-lo), .0001 if clamp_zoom else .02)
                        ax.set_ylim(lo-pad,hi+pad)
                        if clamp_zoom:
                            ax.yaxis.set_major_locator(MaxNLocator(nbins=6))
                            ax.yaxis.set_minor_locator(AutoMinorLocator(2))
                            ax.yaxis.set_major_formatter(ScalarFormatter(useOffset=False))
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
    return None
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("profiles",nargs="*");p.add_argument("--out",type=Path,default=ROOT/"fem3d/output/fig9")
    a=p.parse_args()
    if not a.profiles: p.error("Supply profiles")
    run(a.profiles,a.out)
