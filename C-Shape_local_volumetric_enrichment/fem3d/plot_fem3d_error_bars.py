#!/usr/bin/env python3
"""Bar-chart comparison of CUF accuracy relative to the FEM3D S50 reference.

Inputs are the two existing numerical comparison CSV files. The ABAQUS
comparison file supplies only the three computed midspan stress values;
no digitized ABAQUS data, norms or curves are used by this plot.
"""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

def read_index(path,key):
    with open(path,newline="",encoding="utf-8-sig") as f:
        rows=list(csv.DictReader(f))
    keyed={r[key]:r for r in rows}
    if len(keyed)!=len(rows):
        raise ValueError(f"Duplicate {key} in {path}")
    return keyed

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--errors",type=Path,default=Path("output/fig9_errors_vs_fem3d/metrics_vs_fem3d.csv"))
    p.add_argument("--midspan",type=Path,default=Path("output/fig9_final_comparison_fem3d/metrics.csv"))
    p.add_argument("--out",type=Path,default=Path("output/fig9_errors_vs_fem3d"))
    args=p.parse_args()
    errors=read_index(args.errors,"model")
    mid=read_index(args.midspan,"profile")
    profiles={Path(k).name:v for k,v in mid.items()}
    models=["CUF LE22","CUF L150-L100"]
    stems=["LE_h1","LE_h1_p66_local_web1_corner_p4_L150_L100"]
    fem=float(profiles["C_contour_graded118_t5_s50_profile"]["sigma_left_midspan"])
    local=np.array([[abs(float(profiles[s]["sigma_left_midspan"])-fem),
                     float(errors[m]["stress_max_abs_MPa"])] for m,s in zip(models,stems)])
    glob=np.array([[float(errors[m]["w_L2_pct"]),
                    float(errors[m]["stress_L2_pct"])] for m in models])
    if not np.isfinite(local).all() or not np.isfinite(glob).all() or np.any(local<0) or np.any(glob<0):
        raise ValueError("Invalid error values")
    colors=["#cc3743","#2254bf"]
    reductions=100*(local[0]-local[1])/local[0]
    with matplotlib.rc_context({"font.family":"DejaVu Sans","font.size":10,
                                 "pdf.fonttype":42,"axes.linewidth":.7}):
        fig,axes=plt.subplots(1,2,figsize=(8.4,4.6))
        fig.subplots_adjust(left=.085,right=.98,bottom=.22,top=.76,wspace=.31)
        fig.suptitle("CUF enrichment - error relative to FEM3D H20",fontsize=13,y=.975)
        x=np.arange(2); width=.34
        for j,(ax,vals,categories,ylabel,title) in enumerate(zip(
            axes,(local,glob),
            (["Midspan error","Maximum error"],["Displacement","Axial stress"]),
            ("Absolute stress error [MPa]","Relative $L_2$ error [%]"),
            ("(a) Local stress accuracy","(b) Global profile accuracy"))):
            for i,model in enumerate(models):
                bars=ax.bar(x+(i-.5)*width,vals[i],width,color=colors[i],label=model,
                            edgecolor=colors[i],linewidth=.5)
                ax.bar_label(bars,labels=[f"{v:.2f}" if j==0 else f"{v:.3f}" for v in vals[i]],
                             fontsize=9,padding=3)
            if j==0:
                ticks=[f"{c}\n{r:.2f}% reduction" for c,r in zip(categories,reductions)]
            else: ticks=categories
            ax.set_xticks(x,ticks,fontsize=9)
            ax.set_ylim(0,1.20*max(float(vals.max()),1e-12))
            ax.yaxis.set_major_locator(MultipleLocator(5 if j==0 else 2))
            ax.set_ylabel(ylabel,fontsize=10)
            ax.set_title(title,loc="left",fontfamily="DejaVu Serif",fontsize=10.4,pad=10)
            ax.grid(axis="y",ls=(0,(2.5,2.5)),color="#a0a0a0",lw=.45)
            ax.set_axisbelow(True)
            ax.spines[["top","right"]].set_visible(False)
        handles,labels=axes[0].get_legend_handles_labels()
        fig.legend(handles,labels,ncol=2,loc="upper center",bbox_to_anchor=(.5,.9),
                   frameon=False,fontsize=10)
        fig.text(.5,.07,"Primary DOFs: LE22 = 15,075; L150-L100 = 17,283 (+14.65%)",
                 ha="center",fontsize=9)
        args.out.mkdir(parents=True,exist_ok=True)
        for ext in ("webp",):
            fig.savefig(args.out/("fig9_fem3d_error_bars."+ext),dpi=160,pil_kwargs={"quality":85,"method":6})
        plt.close(fig)
    print(f"Midspan stress error reduction: {reductions[0]:.6f}%")
    print(f"Maximum stress error reduction: {reductions[1]:.6f}%")
    print(args.out.resolve())

if __name__=="__main__":
    main()
