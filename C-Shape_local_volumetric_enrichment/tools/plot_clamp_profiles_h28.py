"""Run from the C-section benchmark root with python tools/plot_clamp_profiles_h28.py."""
from pathlib import Path
import argparse
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

# The first three profiles come from the original C-section benchmark.
# Use the refined CSV from its sibling benchmark or a user-supplied path.
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--h28", type=Path, default=Path(
    "../C-Shape_local_volumetric_enrichment_clamps/output/fig9_cuf_profiles_h28/"
    "LE_h1_p66_local_web1_corner_p4_L150_L100_end100_p4_h28.csv"))
args = parser.parse_args()
root = Path("output")
profiles = root / "fig9_cuf_profiles"
def load(path):
    a = np.loadtxt(path, delimiter=",", skiprows=1)
    if a.shape[1] != 4 or not np.isfinite(a).all() or not np.all(np.diff(a[:,0]) > 0):
        raise ValueError(path)
    return a

le = load(profiles / "LE_h1.csv")
local = load(profiles / "LE_h1_p66_local_web1_corner_p4_L150_L100.csv")
fem = load(root / "C_contour_graded118_t5_s50_profile.csv")
h28 = load(args.h28)
np.testing.assert_array_equal(le[:,0], local[:,0])
fig, axes = plt.subplots(1,2,figsize=(12,5.1),sharey=True)
fig.subplots_adjust(left=.085,right=.98,bottom=.15,top=.75,wspace=.10)
fig.suptitle("Axial stress along the free edge near the clamps", fontsize=16,y=.98)
for ax,(lo,hi),title in zip(axes,[(0,.1),(.9,1)],["Left clamp","Right clamp"]):
    # Column 2 stores the left stress limit. Keep the two original grids.
    mask = (le[:,0]>=lo-1e-12)&(le[:,0]<=hi+1e-12)
    print(title, "samples", mask.sum(), "max |LE22 - L150-L100| [MPa]",
          np.max(np.abs(le[mask,2]-local[mask,2])))
    ax.plot(le[:,0],le[:,2],color="#bd3040",lw=1.8,label="CUF LE22")
    ax.plot(local[:,0],local[:,2],ls="none",marker="o",mfc="none",ms=5,
            color="#2254bf",markevery=2,label="CUF L150-L100")
    # Plot the refined profile at its own 1 mm spacing without smoothing.
    ax.plot(h28[:,0],h28[:,2],color="#8c36ab",lw=1.5,marker="^",
            markevery=10,ms=4.8,mfc="white",label="CUF P4 h28")
    ax.plot(fem[:,0],fem[:,2],ls="--",color="#058145",lw=1.6,label="OpenSees H20 S50")
    ax.axvline((lo+hi)/2,ls=":",color=".35",lw=1.2,label="Boundary at 50 mm")
    ax.set(xlim=(lo,hi),ylim=(-37.5,-9),xlabel="Longitudinal coordinate x [m]")
    ax.set_title(title,loc="left",fontsize=12)
    ax.xaxis.set_major_locator(MultipleLocator(.02))
    ax.grid(ls=":",alpha=.55)
axes[0].set_ylabel(r"Axial stress $\sigma_{xx}$ [MPa], left limit")
fig.legend(*axes[0].get_legend_handles_labels(),loc="upper center",bbox_to_anchor=(.5,.91),ncol=5,frameon=False)
out=Path("img/fig9_clamp_profiles_h28.webp")
out.parent.mkdir(exist_ok=True)
fig.savefig(out,dpi=160,pil_kwargs={"quality":93})
plt.close(fig)
