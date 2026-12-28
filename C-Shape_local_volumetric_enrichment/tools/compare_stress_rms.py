#!/usr/bin/env python3
"""Component and principal-stress RMS against FEM3D, without new solves.

From the C-section benchmark root:
    python tools/compare_stress_rms.py

Uses the existing CSF-CUF checkpoints and FEM3D H20 S50 solution,
the original CSF model and the benchmark's tested recovery helpers.
Outputs CSV profiles, regional CSV metrics, Markdown and lossless WebP.
Coordinates follow the CSF solver convention: x longitudinal, y,z transverse.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import sys

import numpy as np

# Import the benchmark's existing recovery routines, not another solver.
# The path is anchored to the benchmark root selected by --root.
REGIONS = (
    ("global", "Full span", 0., 1., "global"),
    ("outer_left", "Outer left", 0., .425, "partition"),
    ("transition_left", "Transition left", .425, .45, "partition"),
    ("combined", "Combined support", .45, .55, "partition"),
    ("transition_right", "Transition right", .55, .575, "partition"),
    ("outer_right", "Outer right", .575, 1., "partition"),
    ("L150", "L150", .425, .575, "window"),
    ("peak", "Peak window", .475, .525, "window"),
)
MODELS = ("CUF LE22", "CUF L150-L100")
REFERENCE = "FEM3D H20 S50"
TAGS = ("LE_h1", "LE_h1_p66_local_web1_corner_p4_L150_L100")
# Both recovery paths use this stress Voigt order (engineering shear
# strains become physical shear stresses after multiplication by C).
VOIGT = ("xx", "yy", "zz", "yz", "xz", "xy")
FIELDS = ("sigma_xx", "sigma_xy", "sigma_xz", "sigma_yy",
          "sigma_zz", "sigma_yz", "sigma_1", "sigma_2", "sigma_3",
          "von_mises", "tensor_frobenius")
TOL = 8 * np.finfo(float).eps


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def merge_grid(*arrays):
    """Collapse only round-off-scale duplicate longitudinal coordinates.

    All genuine FE boundaries are included: no integration interval
    straddles a displacement-derivative discontinuity.
    """
    x = np.sort(np.concatenate([np.asarray(a, float) for a in arrays]))
    keep = [float(x[0])]
    for value in x[1:]:
        if value - keep[-1] > TOL:
            keep.append(float(value))
    x = np.asarray(keep)
    x[0], x[-1] = 0., 1.
    if np.any(np.diff(x) <= 0):
        raise ValueError("Invalid common grid")
    return x


def snap_index(x, edges):
    """Find an interface only within floating-point round-off."""
    j = int(np.argmin(np.abs(edges-x)))
    return j if abs(edges[j]-x) <= TOL else None


class FemLine:
    """Recover the exact H20 displacement-derived stress at the line.

    For the benchmark's outer flange edge, there is exactly one brick
    per axial slab intersecting the transverse point. We check that
    property explicitly and reject an ambiguous transverse trace.
    At axial interfaces the requested left/right brick is selected
    explicitly, instead of averaging stresses across the interface.
    """
    def __init__(self, path, y, z, recovery):
        self.recovery = recovery
        with np.load(path, allow_pickle=False) as d:
            if str(d["status"]) != "solved_opensees":
                raise ValueError("FEM checkpoint is not a solved OpenSees model")
            if tuple(d["element_C_component_order"]) != VOIGT:
                raise ValueError("Unexpected FEM constitutive Voigt order")
            length = float(d["length_to_m"])
            self.scale = float(d["stress_to_MPa"])
            self.X, self.e, self.u, self.C = (
                d["nodes"], d["elements"], d["displacement"], d["element_C"]
            )
        if self.e.shape[1] != 20:
            raise ValueError("This benchmark requires H20 elements")
        self.length = length
        self.yz = np.array([y, z]) / length
        lo, hi = recovery.bounding_boxes(self.X, self.e)
        mask = np.all((self.yz >= lo[:, 1:] - 1e-10) &
                      (self.yz <= hi[:, 1:] + 1e-10), axis=1)
        ids = np.flatnonzero(mask)
        if not len(ids):
            raise ValueError("Observation point outside FEM mesh")
        self.ids = ids[np.argsort(lo[ids, 0], kind="stable")]
        a = lo[self.ids, 0] * length
        b = hi[self.ids, 0] * length
        # The selected line must form a single nonoverlapping chain of
        # bricks. This also prevents arbitrary transverse-side selection.
        if (np.any(b <= a) or not np.allclose(a[1:], b[:-1], atol=1e-12, rtol=0)
                or not np.allclose([a[0], b[-1]], [0, 1], atol=1e-12, rtol=0)):
            raise ValueError("Line not covered by a unique chain of FEM bricks")
        self.edges = np.r_[a[0], b]
        self.lo, self.hi = lo, hi

    def trace(self, x, side):
        j = snap_index(x, self.edges)
        if j is not None:
            x = self.edges[j]
            i = j-1 if side == "left" else j
        else:
            i = np.searchsorted(self.edges, x, side="right")-1
        i = int(np.clip(i, 0, len(self.ids)-1))
        eid = self.ids[i]
        p = np.r_[x/self.length, self.yz]
        # Locate only in the selected brick, then differentiate the
        # original element shape functions using the stored material C.
        _, q, _ = self.recovery.locate(
            self.X, self.e[eid:eid+1], p, side,
            (self.lo[eid:eid+1], self.hi[eid:eid+1]),
        )
        return self.recovery.stress_from_field(
            self.X[self.e[eid]], self.u[self.e[eid]], q, self.C[eid]
        ) * self.scale

    def recover(self, grid):
        return np.asarray([[self.trace(x, "left"), self.trace(x, "right")]
                           for x in grid])


class CufLine:
    """Recover C @ strain using the original CSF model and saved field."""
    def __init__(self, path, model, y, z, bridge, helper, field_class):
        # The renamed case YAML is not needed for this operation. Verify
        # the checkpoint and the physical model against its manifest.
        manifest = path.with_name(path.name.replace(".cuf.npz", ".cuf.manifest.json"))
        if not manifest.is_file():
            raise FileNotFoundError(f"Missing checkpoint manifest: {manifest}")
        info = json.loads(manifest.read_text())
        if info["checkpoint"]["sha256"] != sha(path):
            raise ValueError(f"{path}: checkpoint hash mismatch")
        if info["inputs"]["model"]["sha256"] != sha(model):
            raise ValueError(f"{path}: model hash mismatch")
        self.field = field_class.load(path)
        self.bridge, self.helper, self.y, self.z = bridge, helper, y, z
        with np.load(path, allow_pickle=False) as d:
            self.starts, self.ends = d["element_x_starts"], d["element_x_ends"]
        if (not np.allclose(self.starts[1:], self.ends[:-1], atol=1e-12, rtol=0)
                or not np.allclose([self.starts[0], self.ends[-1]], [0, 1],
                                   atol=1e-12, rtol=0)):
            raise ValueError("Invalid CUF mesh coverage")
        self.edges = np.r_[self.starts[0], self.ends]

    def recover(self, grid):
        values = []
        for x in grid:
            j = snap_index(x, self.edges)
            if j is not None:
                x = self.edges[j]
            pair = []
            for xx in self.helper.stress_sample_coordinates(x, self.starts, self.ends):
                domain_id, idx = self.helper.observation_domain(
                    self.bridge, self.field, xx, self.y, self.z)
                eps = self.field.strain(xx, self.y, self.z, domain_index=idx)
                C = self.bridge.constitutive_provider.matrix(
                    x=xx, domain_id=domain_id, y=self.y, z=self.z)
                pair.append((C @ eps)/1e6)
            values.append(pair)
        return np.asarray(values)


def tensor(s):
    """Map physical shear stresses to both symmetric tensor positions."""
    xx, yy, zz, yz, xz, xy = np.moveaxis(s, -1, 0)
    return np.stack((xx, xy, xz, xy, yy, yz, xz, yz, zz),
                    axis=-1).reshape(s.shape[:-1] + (3, 3))


def observables(s):
    """Six signed components, ordered principal values and von Mises.

    Principal stresses are algebraically ordered sigma1 >= sigma2 >=
    sigma3 independently at every trace. They are not tracked directions.
    Eigenvalues and von Mises are evaluated before interpolation.
    """
    t = tensor(s)
    principal = np.linalg.eigvalsh(t)[..., ::-1]
    dev = t - np.trace(t, axis1=-2, axis2=-1)[..., None, None] * np.eye(3)/3
    vm = np.sqrt(1.5*np.sum(dev*dev, axis=(-2,-1)))
    # Reorder components to put the three axial-associated stresses first.
    return np.concatenate((s[..., [0, 5, 4, 1, 2, 3]], principal, vm[..., None]), axis=-1)


def integrate(grid, a, b):
    """Exact integral of a squared piecewise-linear scalar reconstruction."""
    return np.sum(np.diff(grid)[:,None]*(a*a+a*b+b*b)/3, axis=0)


def squared_norms(grid, left, right):
    s = integrate(grid, left, right)
    # Frobenius norm is a tensor difference norm, NOT the difference of
    # scalar tensor magnitudes. Diagonal weights are one; shear weights
    # are two because each off-diagonal entry occurs twice.
    frob = s[0]+2*s[1]+2*s[2]+s[3]+s[4]+2*s[5]
    return np.r_[s, frob]


def compare(grid, recovered):
    fields = [observables(s) for s in recovered]
    rows = []
    for key, desc, a, b, kind in REGIONS:
        i = snap_index(a, grid)
        j = snap_index(b, grid)
        if i is None or j is None or j <= i:
            raise ValueError(f"Missing region boundary {key}")
        g = grid[i:j+1]
        # Use the right trace at each interval start, left at its end.
        r0, r1 = fields[2][i:j,1], fields[2][i+1:j+1,0]
        ref2 = squared_norms(g, r0, r1)
        for label, f in zip(MODELS, fields[:2]):
            d0 = f[i:j,1]-r0
            d1 = f[i+1:j+1,0]-r1
            err2 = squared_norms(g, d0, d1)
            for k, field in enumerate(FIELDS):
                e, r = float(err2[k]), float(ref2[k])
                rows.append(dict(region=key, description=desc, region_type=kind,
                                 x_start_m=a, x_end_m=b, length_m=b-a,
                                 intervals=j-i, field=field, unit="MPa",
                                 model=label, reference=REFERENCE,
                                 error_squared_integral=e, reference_squared_integral=r,
                                 rms=float(np.sqrt(e/(b-a))),
                                 reference_rms=float(np.sqrt(r/(b-a))),
                                 relative_L2_pct=100*float(np.sqrt(e/r)) if r>0 else None))
    for model in MODELS:
        for field in FIELDS:
            subset = [r for r in rows if r["model"]==model and r["field"]==field]
            full = next(r for r in subset if r["region_type"]=="global")
            for key in ("error_squared_integral","reference_squared_integral"):
                np.testing.assert_allclose(sum(r[key] for r in subset
                                              if r["region_type"]=="partition"),
                                           full[key], rtol=1e-12, atol=1e-12)
    return rows


def pair(rows):
    result=[]
    for region, desc, a, b, kind in REGIONS:
        for field in FIELDS:
            p,q=[next(r for r in rows if r["region"]==region and r["field"]==field
                      and r["model"]==model) for model in MODELS]
            r=p["rms"]
            result.append(dict(region=region,description=desc,region_type=kind,
                               x_start_m=a,x_end_m=b,field=field,unit="MPa",
                               reference_rms=p["reference_rms"],
                               le22_rms=r,enriched_rms=q["rms"],
                               le22_relative_L2_pct=p["relative_L2_pct"],
                               enriched_relative_L2_pct=q["relative_L2_pct"],
                               rms_reduction_pct=100*(r-q["rms"])/r if r>0 else None))
    return result


def write_csv(path, rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)


def write_profiles(out, grid, values):
    """Preserve both one-sided tensor traces for independent reuse."""
    header=["x_m"]+[f"sigma_{v}_{side}_MPa" for side in ("left","right") for v in VOIGT]
    for name,s in zip(("LE22","L150_L100","FEM3D_H20_S50"),values):
        np.savetxt(out/f"{name}_stress_profiles.csv",np.column_stack((grid,s.reshape(-1,12))),
                   delimiter=",",header=",".join(header),comments="")


def fmt(v,n=3):
    return "N/A" if v is None else f"{v:.{n}f}"


def plot(path, rows, fields, labels, title):
    """Same paired horizontal bars and signed reductions as the RMS figure."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from PIL import Image
    red,blue,ink,green="#b63240","#285b9d","#203547","#116b56"
    style={"font.family":"DejaVu Sans","font.size":10,"axes.spines.top":False,
           "axes.spines.right":False,"text.color":ink,"axes.labelcolor":ink,
           "xtick.color":ink,"ytick.color":ink,"axes.edgecolor":"#a0adb6",
           "savefig.facecolor":"white"}
    with plt.rc_context(style):
        fig,axs=plt.subplots(1,len(fields),figsize=(18,7),sharey=True,
                             gridspec_kw={"wspace":.25})
        fig.subplots_adjust(left=.19,right=.97,top=.76,bottom=.15)
        y=np.arange(len(REGIONS));h=.28
        names=[f"{label} ({a:.3f}–{b:.3f})" for _,label,a,b,_ in REGIONS]
        for j,(ax,field,label) in enumerate(zip(axs,fields,labels)):
            data=[next(r for r in rows if r["region"]==key and r["field"]==field)
                  for key,*_ in REGIONS]
            a=np.array([r["le22_rms"] for r in data]);b=np.array([r["enriched_rms"] for r in data])
            v=max(a.max(),b.max()) or 1.
            ax.set_xlim(0,v*1.65)
            for k in (2,4): ax.axhspan(k-.45,k+.45,color="#edf5fa",zorder=0)
            ax.barh(y-h/2,a,h,color=red,zorder=3)
            ax.barh(y+h/2,b,h,color=blue,zorder=3)
            for i,r in enumerate(data):
                ax.text(a[i]+v*.016,y[i]-h/2,fmt(a[i],3),va="center",fontsize=8)
                ax.text(b[i]+v*.016,y[i]+h/2,fmt(b[i],3),va="center",fontsize=8)
                q=r["rms_reduction_pct"]
                ax.text(v*1.63,y[i],f"{q:+.2f}%" if q is not None else "N/A",
                        ha="right",va="center",fontsize=9,
                        color=(green if q>0 else red if q<0 else ink) if q is not None else ink,
                        weight="bold" if i in (2,4) else "normal")
            ax.set_yticks(y,names)
            if j: ax.tick_params(labelleft=False)
            ax.tick_params(axis="y",length=0);ax.grid(axis="x",ls=":",alpha=.45,zorder=0)
            for k in (.5,5.5):ax.axhline(k,color="#9aabb7",lw=.8,ls="--")
            ax.set_xlabel("RMS error [MPa]")
            ax.set_title(label,loc="left",fontweight="bold",pad=22)
            ax.text(1,1.02,"Reduction",transform=ax.transAxes,ha="right",fontsize=9)
            ax.set_ylim(len(REGIONS)-.4,-.6)
            # Scientific notation for very small stress components rather
            # than forcing an unreadable fixed tick format.
            ax.ticklabel_format(axis="x",style="sci",scilimits=(-3,4))
        fig.suptitle(title,fontsize=18,fontweight="bold",y=.975)
        fig.legend(handles=[Patch(fc=red,label=MODELS[0]),Patch(fc=blue,label=MODELS[1])],
                   loc="upper center",bbox_to_anchor=(.58,.91),ncol=2,frameon=False,fontsize=11)
        fig.text(.19,.055,"Positive reduction = lower RMS error. Highlighted rows: flange-only transition regions.",fontsize=10)
        fig.text(.19,.023,"Longitudinal line profiles; diagnostic windows overlap the disjoint elementary segments.",fontsize=9,color="#536675")
        with io.BytesIO() as buf:
            fig.savefig(buf,format="png",dpi=180);plt.close(fig);buf.seek(0)
            im=Image.open(buf).convert("RGB")
            im.save(path,format="WEBP",lossless=True,method=6)
            with Image.open(path) as check:
                assert check.size==im.size and check.tobytes()==im.tobytes()


def write_report(path, paired, grid, args, inputs, plots, sensitivity):
    lines=["# C-section benchmark - stress RMS comparison","",
           "## Method and coverage","",
           f"Reference: {REFERENCE}. Models: CUF LE22 and CUF L150-L100.",
           f"Observation line: y = {args.y:.6g} m, z = {args.z:.6g} m, x in [0, 1] m.",
           f"Common grid: {len(grid)} points, including all longitudinal element faces and region boundaries.","",
           "CSF solver axes are used (x longitudinal); both stress recovery paths use "
           "Voigt order xx, yy, zz, yz, xz, xy. H20 stresses are recovered directly "
           "from displacement derivatives and the stored constitutive matrices. "
           "CUF stresses are recovered from the saved continuous displacement field "
           "and the CSF constitutive law. Both traces are retained at longitudinal faces.","",
           "The comparison integrates the squared difference of piecewise-linear "
           "one-sided line profiles. Principal stresses are eigenvalues ordered "
           "algebraically at each sample; von Mises is evaluated before scalar "
           "interpolation. The tensor Frobenius metric integrates the squared "
           "tensor difference, weighting each physical shear component twice. "
           "These are line-profile norms, not volume norms.","",
           "Positive reduction means lower RMS error; negative reduction means "
           "higher RMS error. Relative L2 is undefined for a zero reference norm. "
           "The reference RMS is included because a small physical stress can "
           "make a relative percentage large.","",
           "The five elementary segments are disjoint; the L150 and peak rows "
           "are overlapping diagnostic windows. Sum squared integrals, not RMS values.","",
           "## Sampling check","",
           f"Base uniform samples: {args.samples}; refined uniform samples: {2*(args.samples-1)+1}. "
           "Both grids also include all mesh faces and segment boundaries.",
           "The reported metrics use the refined grid. Sampling sensitivity is "
           "available in [sampling_sensitivity.csv](sampling_sensitivity.csv).","",
           "The sampling check measures line-profile reconstruction sensitivity, not mesh refinement.","",
           "| Field | LE22 global RMS change [%] | L150-L100 global RMS change [%] |",
           "|---|---:|---:|"]
    for field in FIELDS:
        checks=[next(r for r in sensitivity if r["region"]=="global" and
                     r["field"]==field and r["model"]==m) for m in MODELS]
        lines.append(f"| {field} | {fmt(checks[0]['change_pct'])} | {fmt(checks[1]['change_pct'])} |")
    lines += ["", "## Global and regional results","",
              "### Global overview","",
              "| Field | LE22 RMS [MPa] | L150-L100 RMS [MPa] | Reduction [%] |",
              "|---|---:|---:|---:|"]
    for r in paired:
        if r["region"]=="global":
            lines.append(f"| {r['field']} | {fmt(r['le22_rms'],6)} | {fmt(r['enriched_rms'],6)} | {fmt(r['rms_reduction_pct'])} |")
    lines.append("")
    for field in FIELDS:
        lines += [f"### {field.replace('_',' ')} - RMS [MPa]","",
                  "| Region | FEM3D RMS | LE22 RMS error | L150-L100 RMS error | LE22 L2 [%] | L150-L100 L2 [%] | Reduction [%] |",
                  "|---|---:|---:|---:|---:|---:|---:|"]
        for r in paired:
            if r["field"]!=field:continue
            lines.append(f"| {r['description']} ({r['x_start_m']:.3f}–{r['x_end_m']:.3f}) | "
                         f"{fmt(r['reference_rms'],6)} | {fmt(r['le22_rms'],6)} | {fmt(r['enriched_rms'],6)} | "
                         f"{fmt(r['le22_relative_L2_pct'])} | {fmt(r['enriched_relative_L2_pct'])} | {fmt(r['rms_reduction_pct'])} |")
        lines.append("")
    if plots:
        lines+=["## Figures",""]+[f"![{f.stem}]({f.name})\n" for f in plots]
    lines+=["## Output and provenance","","- [Regional metrics](stress_regional_metrics.csv)",
            "- [Paired improvements](stress_regional_improvements.csv)",
            "- [Sampling sensitivity](sampling_sensitivity.csv)",
            "- [LE22 stress traces](LE22_stress_profiles.csv)",
            "- [L150-L100 stress traces](L150_L100_stress_profiles.csv)",
            "- [FEM3D stress traces](FEM3D_H20_S50_stress_profiles.csv)","",
            "Disjoint squared-integral additivity: **PASS**.",
            "", "| Input | SHA-256 |","|---|---|"]
    lines += [f"| {p.name} | `{sha(p)}` |" for p in inputs]
    path.write_text("\n".join(lines)+"\n",encoding="utf-8")


def self_test():
    """Check shear mapping, eigenvalues, von Mises and exact squared integrals."""
    s=np.array([0.,0.,0.,0.,0.,3.])
    np.testing.assert_allclose(tensor(s),[[0,3,0],[3,0,0],[0,0,0]])
    v=observables(s)
    np.testing.assert_allclose(v[6:9],[3,0,-3])
    np.testing.assert_allclose(v[9],np.sqrt(27))
    n=squared_norms(np.array([0.,1.]),v[None,:],v[None,:])
    np.testing.assert_allclose(n[-1],18.)
    print("Stress tensor analytic checks: PASS")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path("."))
    parser.add_argument("--out",type=Path,default=Path("output/stress_rms"))
    parser.add_argument("--y",type=float,default=.1);parser.add_argument("--z",type=float,default=.045)
    parser.add_argument("--samples",type=int,default=401)
    parser.add_argument("--no-plot",action="store_true")
    parser.add_argument("--self-test",action="store_true")
    args=parser.parse_args();self_test()
    if args.self_test:return
    if args.samples<2:parser.error("--samples must be >= 2")
    root=args.root.resolve()
    sys.path[:0]=[str(root/"fem3d"),str(root/"tools")]
    import h8_recovery
    import generate_fig9_uniform_LE as helper
    from csf.cuf.csf_bridge import CSFCUFModelBridge
    from csf.cuf.solver.compiled_field import CompiledDisplacementField
    model=root/"models/C12_h1.yaml"
    paths=[root/"output"/tag/f"{tag}.cuf.npz" for tag in TAGS]
    fem=root/"output/C_contour_graded118_t5_s50_solution.npz"
    bridge=CSFCUFModelBridge.from_yaml(model)
    recoverers=[CufLine(p,model,args.y,args.z,bridge,helper,CompiledDisplacementField)
                for p in paths]+[FemLine(fem,args.y,args.z,h8_recovery)]
    # Confirm that both independent material paths use the same material
    # at the observation point. For this homogeneous prismatic benchmark
    # the complete selected brick chain must have that same C.
    dom=bridge.section_provider.domain_at_point(.5,args.y,args.z)
    C=bridge.constitutive_provider.matrix(x=.5,domain_id=dom.domain_id,y=args.y,z=args.z)
    np.testing.assert_allclose(recoverers[-1].C[recoverers[-1].ids],
                               np.broadcast_to(C,(len(recoverers[-1].ids),6,6)),rtol=1e-11,atol=1e-3)
    print("CSF / FEM constitutive agreement: PASS")
    cuts=[v for _,_,a,b,_ in REGIONS for v in (a,b)]
    grids=[merge_grid(np.linspace(0,1,n),cuts,*(r.edges for r in recoverers))
           for n in (args.samples,2*(args.samples-1)+1)]
    # Recover independently at each resolution. This checks profile
    # reconstruction sensitivity, not mesh-convergence or discretization error.
    results=[]
    for grid in grids:
        print(f"Recovering six stress components at {len(grid)} coordinates",flush=True)
        recovered=[r.recover(grid) for r in recoverers]
        if not all(np.isfinite(s).all() for s in recovered):
            raise ValueError("Nonfinite recovered stress")
        results.append(compare(grid,recovered))
    coarse,fine=results
    paired=pair(fine)
    sensitivity=[]
    for a,b in zip(coarse,fine):
        assert (a["region"],a["model"],a["field"])==(b["region"],b["model"],b["field"])
        sensitivity.append(dict(region=a["region"],model=a["model"],field=a["field"],
                                coarse_rms_MPa=a["rms"],refined_rms_MPa=b["rms"],
                                absolute_change_MPa=abs(a["rms"]-b["rms"]),
                                change_pct=100*abs(a["rms"]-b["rms"])/b["rms"] if b["rms"]>0 else None))
    out=args.out;out.mkdir(parents=True,exist_ok=True)
    write_csv(out/"stress_regional_metrics.csv",fine)
    write_csv(out/"stress_regional_improvements.csv",paired)
    write_csv(out/"sampling_sensitivity.csv",sensitivity)
    write_profiles(out,grids[-1],recovered)
    plots=[]
    if not args.no_plot:
        for name,fields,labels,title in [
            ("longitudinal_stress_rms.webp",FIELDS[:3],[r"(a) $\sigma_{xx}$",r"(b) $\sigma_{xy}$",r"(c) $\sigma_{xz}$"],
             "C-section benchmark - longitudinal stress RMS relative to FEM3D"),
            ("principal_stress_rms.webp",FIELDS[6:9],[r"(a) $\sigma_1$",r"(b) $\sigma_2$",r"(c) $\sigma_3$"],
             "C-section benchmark - principal stress RMS relative to FEM3D"),
            ("transverse_stress_rms.webp",FIELDS[3:6],[r"(a) $\sigma_{yy}$",r"(b) $\sigma_{zz}$",r"(c) $\sigma_{yz}$"],
             "C-section benchmark - transverse stress RMS relative to FEM3D"),
            ("tensor_equivalent_rms.webp",FIELDS[9:],["(a) von Mises","(b) Tensor Frobenius"],
             "C-section benchmark - equivalent and tensor stress RMS relative to FEM3D")]:
            p=out/name;plot(p,paired,fields,labels,title);plots.append(p)
    write_report(out/"stress_rms_report.md",paired,grids[-1],args,[*paths,fem,model],plots,sensitivity)
    for r in paired:
        if r["region"]=="global":print(f"{r['field']:20s}: {r['le22_rms']:.6g} -> {r['enriched_rms']:.6g} MPa; reduction {fmt(r['rms_reduction_pct'])}%")
    print(f"Reports and figures: {out}")

if __name__=="__main__":
    main()
