"""Plot the external mesh of an affine OpenSees H20 solid checkpoint.

From the benchmark root:
    python tools/plot_fem3d_volume.py

The original 20-node connectivity is used to identify exterior faces.
No structural solve, CSF import, or geometric reconstruction is required.
For a longitudinal detail only complete axial layers are selected.
The geometry is undeformed and displayed with equal physical scales.
"""
import argparse
from pathlib import Path
import numpy as np

# OpenSees H20 node convention, matching fem3d/h20.py.
EDGES = ((0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),
         (0,4),(1,5),(2,6),(3,7))
# Outward-oriented corner sequences, with four edge midside nodes appended.
CORNERS = ((0,3,2,1),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7))
MID = {tuple(sorted(e)):8+i for i,e in enumerate(EDGES)}
FACES = np.asarray([f+tuple(MID[tuple(sorted((j,k)))] for j,k in zip(f,f[1:]+f[:1]))
                    for f in CORNERS], dtype=np.int64)

def load(path):
    """Read both mesh-only and solved H20 NPZ files; convert to metres."""
    with np.load(path,allow_pickle=False) as d:
        if str(d["element_type"])!="H20":
            raise ValueError("This plotter supports H20 elements only.")
        x=np.asarray(d["nodes"],float)*float(d["length_to_m"])
        raw=d["elements"]
        if not np.issubdtype(raw.dtype,np.integer):
            raise ValueError("Non-integer connectivity.")
        e=np.asarray(raw,np.int64)
    if x.ndim!=2 or x.shape[1]!=3 or not np.isfinite(x).all():
        raise ValueError("Invalid coordinates.")
    if e.ndim!=2 or e.shape[1]!=20 or not len(e) or e.min()<0 or e.max()>=len(x):
        raise ValueError("Invalid H20 connectivity.")
    if np.any(np.diff(np.sort(e,axis=1),axis=1)==0):
        raise ValueError("Repeated nodes in an element.")
    # Four corner points per face are sufficient for rendering ONLY because
    # the geometry of this mesh is affine, which must be checked first.
    p=x[e]
    o=p[:,0]; a=p[:,1]-o; b=p[:,3]-o; c=p[:,4]-o
    scale=max(1.,np.ptp(x,axis=0).max())
    tol=1e-10*scale
    expected=o[:,None]+np.stack([np.zeros_like(a),a,a+b,b,c,a+c,a+b+c,b+c],axis=1)
    np.testing.assert_allclose(p[:,:8],expected,atol=tol,rtol=0.)
    for i,(j,k) in enumerate(EDGES):
        np.testing.assert_allclose(p[:,8+i],(p[:,j]+p[:,k])/2,atol=tol,rtol=0.)
    v=np.einsum("ij,ij->i",a,np.cross(b,c))
    if np.any(v<=0): raise ValueError("Nonpositive element volume.")
    return x,e,v,tol

def exterior(e):
    """A face shared by exactly two elements is internal.

    All 8 H20 face-node IDs participate in the matching, not just corners.
    Retain the original outward orientation of each exterior face.
    Check corner-only ownership too, to reject mismatched H20 face nodes.
    """
    f=e[:,FACES].reshape(-1,8)
    keys=np.sort(f,axis=1)
    _,inv,counts=np.unique(keys,axis=0,return_inverse=True,return_counts=True)
    if counts.max()>2: raise ValueError("Non-manifold face connectivity.")
    _,corner_counts=np.unique(np.sort(f[:,:4],axis=1),axis=0,return_counts=True)
    if not np.array_equal(np.sort(counts),np.sort(corner_counts)):
        raise ValueError("Mismatched higher-order nodes across a shared face.")
    return f[counts[inv]==1]

def select_layers(x,e,limits,tol):
    """Select complete elements intersecting the requested x interval.

    Actual limits are printed and shown in the figure. No elements are
    split or interpolated. The benchmark's axis-aligned extrusion is checked.
    """
    p=x[e[:,:8],0]
    lo=p.min(1); hi=p.max(1)
    if not (np.allclose(p[:,[0,3,4,7]],lo[:,None],atol=tol,rtol=0) and
            np.allclose(p[:,[1,2,5,6]],hi[:,None],atol=tol,rtol=0)):
        raise ValueError("Longitudinal detail requires an x-aligned extrusion.")
    a,b=limits
    if not np.isfinite([a,b]).all() or a>=b:
        raise ValueError("Require finite increasing x limits.")
    keep=(hi>a+tol)&(lo<b-tol)
    if not np.any(keep):raise ValueError("No complete layer intersects the interval.")
    return e[keep],keep

def draw(x,e,v,output,title,elev,azim,dpi,show,cut=None):
    """Render the actual boundary quads with a simple directional light."""
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    from matplotlib.colors import to_rgb
    faces=exterior(e)
    xyz=x[faces[:,:4]]
    n=np.cross(xyz[:,1]-xyz[:,0],xyz[:,2]-xyz[:,0])
    n/=np.linalg.norm(n,axis=1)[:,None]
    light=np.array([.35,.55,.76]);light/=np.linalg.norm(light)
    strength=.60+.40*np.maximum(n@light,0)
    colors=np.array(to_rgb("#76b7bf"))[None,:]*strength[:,None]
    xyz_mm=1000*xyz
    lo=xyz_mm.min(axis=(0,1));hi=xyz_mm.max(axis=(0,1))
    extent=hi-lo
    # Orthographic rendering avoids perspective distortion. All three axes
    # use the same physical scale; the full beam is genuinely slender.
    fig=plt.figure(figsize=(12,4.7 if cut is None else 7),facecolor="white")
    ax=fig.add_subplot(111,projection="3d",proj_type="ortho")
    ax.add_collection3d(Poly3DCollection(xyz_mm,facecolors=colors,
                       edgecolors="#254650",linewidths=.19 if cut is None else .25,
                       antialiased=True,zsort="average"))
    for setter,a,b in zip((ax.set_xlim,ax.set_ylim,ax.set_zlim),lo,hi):
        pad=.025*(b-a)
        setter(a-pad,b+pad)
    ax.set_box_aspect(extent.copy(), zoom=1.0 if cut is None else 1.22)
    ax.view_init(elev=elev,azim=azim)
    ax.set(xlabel="x [mm]",ylabel="y [mm]",zlabel="z [mm]")
    ax.tick_params(labelsize=8,pad=1)
    from matplotlib.ticker import MaxNLocator
    ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.yaxis.set_major_locator(MaxNLocator(3))
    ax.zaxis.set_major_locator(MaxNLocator(3))
    for axis in (ax.xaxis,ax.yaxis,ax.zaxis):
        axis.pane.fill=False
        axis.pane.set_edgecolor("#d8e1e4")
    ax.grid(False)
    if cut is None:
        # Avoid overlapping tick labels on the slender full-span view.
        ax.set_axis_off()
    fig.suptitle(title,fontsize=17,fontweight="semibold",y=.98 if cut is None else .96)
    count=len(np.unique(e));volume=float(np.sum(v))
    subtitle=f"{len(e):,} H20 elements  |  {count:,} nodes  |  {len(faces):,} exterior faces"
    if cut is not None: subtitle+=f"  |  x = {lo[0]:g}–{hi[0]:g} mm"
    else: subtitle+=f"  |  length = {extent[0]:g} mm"
    fig.text(.5,.885 if cut is None else .895,subtitle,ha="center",fontsize=10,color="#314b57")
    fig.text(.5,.065,"Undeformed mesh · equal physical scales"+(" · cut faces expose the solid cross-section" if cut is not None else ""),
             ha="center",fontsize=10,color="#314b57")
    fig.subplots_adjust(left=.03,right=.96,bottom=.12,top=.88)
    if cut is None:
        # Enlarge the square 3-D viewport across the landscape canvas.
        # Only the empty space above and below the beam is cropped.
        ax.set_position([.07,-.61,.86,2.2])
    output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output,dpi=dpi,facecolor="white",
                **({"pil_kwargs":{"lossless":True}} if output.suffix.lower()==".webp" else {}))
    print(f"Saved {output}: elements={len(e)}, nodes={count}, exterior_faces={len(faces)}, volume={volume:.12g} m^3")
    if show:plt.show()
    plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("checkpoint",nargs="?",type=Path,default=Path("output/C_contour_graded118_t5_s50_solution.npz"))
    p.add_argument("--out",type=Path,default=Path("output/fem3d_volume.webp"))
    p.add_argument("--detail-out",type=Path,default=Path("output/fem3d_volume_midspan.webp"))
    p.add_argument("--x-range",nargs=2,type=float,default=(.4,.6),metavar=("X0","X1"),help="Detail interval in metres; snapped outward to whole layers.")
    p.add_argument("--no-detail",action="store_true")
    p.add_argument("--elev",type=float,default=24.)
    p.add_argument("--azim",type=float,default=65.)
    p.add_argument("--dpi",type=int,default=180)
    p.add_argument("--show",action="store_true")
    args=p.parse_args()
    import matplotlib
    if not args.show:matplotlib.use("Agg")
    x,e,v,tol=load(args.checkpoint)
    draw(x,e,v,args.out,"OpenSees FEM3D - H20 solid mesh",args.elev,args.azim,args.dpi,args.show)
    if not args.no_detail:
        subset,keep=select_layers(x,e,args.x_range,tol)
        draw(x,subset,v[keep],args.detail_out,"OpenSees FEM3D - longitudinal mesh detail",
             args.elev,args.azim,args.dpi,args.show,cut=args.x_range)

if __name__=="__main__":main()
