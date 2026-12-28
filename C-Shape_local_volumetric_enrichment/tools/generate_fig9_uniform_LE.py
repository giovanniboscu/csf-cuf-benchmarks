"""Figure 9 comparison directly from CSF-CUF NPZ fields and the physical CSF model."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import zipfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from csf.cuf.csf_bridge import CSFCUFModelBridge
from csf.cuf.solver.compiled_field import CompiledDisplacementField

DEFAULT_CASES = [
    ("uniform_LE", "Uniform LE - nodal_te_le9"),
    ("uniform_LE_lagrangeL9", "Uniform LE - lagrangeL9"),
]


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def checkpoint(source, tag, temporary):
    """Use only the NPZ and optional integrity manifest, never profile.csv."""
    name = f"{tag}.cuf.npz"
    manifest_name = f"{tag}.cuf.manifest.json"
    if source.is_file():
        with zipfile.ZipFile(source) as archive:
            members = archive.namelist()
            matches = [p for p in members if p == f"{tag}/{name}"
                       or p.endswith(f"/{tag}/{name}")]
            if len(matches) != 1:
                raise ValueError(f"{tag}: expected exactly one checkpoint in {source}")
            directory = temporary / tag
            directory.mkdir(exist_ok=True)
            path = directory / name
            path.write_bytes(archive.read(matches[0]))
            member = str(Path(matches[0]).with_name(manifest_name))
            if member in members:
                (directory / manifest_name).write_bytes(archive.read(member))
    else:
        path = source / tag / name
    if not path.is_file():
        raise FileNotFoundError(path)
    return path, path.with_name(manifest_name)


def observation_domain(bridge, field, x, y, z):
    """CSF owns material and topology; match its domain to checkpoint geometry."""
    domain = bridge.section_provider.domain_at_point(x, y, z)
    vertices = field.domain_vertices_at(x)
    if vertices is None:
        return domain.domain_id, None
    target = np.asarray(sorted(map(tuple, domain.vertices)))
    matches = [
        i for i, v in enumerate(vertices)
        if np.shape(v) == target.shape and
        np.allclose(np.asarray(sorted(map(tuple, v))), target, rtol=0, atol=1e-10)
    ]
    if len(matches) != 1:
        raise ValueError(f"CSF/checkpoint domain mismatch at x={x}: {matches}")
    return domain.domain_id, matches[0]


def stress_sample_coordinates(x, starts, ends):
    """Return coordinates for the left/right limits of the FE stress field.

    A uniform sampling grid can miss an exact mesh interface by a few ULPs.
    Snap only within a roundoff-scale tolerance, then approach the interface
    from the corresponding element. The public field API selects the
    longitudinal element from x (it has no explicit element-index argument).
    At the physical endpoints there is only one adjacent element.
    """
    x = float(x)
    edges = ends[:-1]
    if edges.size:
        j = int(np.argmin(np.abs(edges - x)))
        edge = float(edges[j])
        scale = max(abs(float(starts[0])), abs(float(ends[-1])),
                    float(ends[-1] - starts[0]))
        tolerance = min(8 * np.finfo(float).eps * scale,
                        0.25 * min(ends[j] - starts[j],
                                   ends[j + 1] - starts[j + 1]))
        if abs(x - edge) <= tolerance:
            left = float(np.nextafter(edge, starts[j]))
            right = float(np.nextafter(edge, ends[j + 1]))
            # Mirror the compiled field's longitudinal element selection
            # and fail rather than silently sample the wrong side.
            indices = np.searchsorted(ends, [left, right], side="right")
            indices = np.minimum(indices, len(ends) - 1)
            if tuple(indices) != (j, j + 1):
                raise ValueError(f"Cannot resolve both FE limits at x={edge}")
            return left, right
    # Preserve the original coordinates away from interior interfaces.
    return (float(np.nextafter(x, starts[0])),
            float(np.nextafter(x, ends[-1])))


def recover(path, manifest, bridge, model, y, z, samples=None):
    if manifest.is_file():
        metadata = json.loads(manifest.read_text())
        if metadata["checkpoint"]["sha256"] != sha256(path):
            raise ValueError(f"{path}: checkpoint SHA256 mismatch")
        if metadata["inputs"]["model"]["sha256"] != sha256(model):
            raise ValueError(f"{path}: physical model SHA256 mismatch")
    else:
        print(f"Warning: no integrity manifest for {path.name}")
    field = CompiledDisplacementField.load(path)
    with np.load(path, allow_pickle=False) as archive:
        starts, ends = archive["element_x_starts"], archive["element_x_ends"]
        if "longitudinal_shape_coefficients" not in archive:
            raise ValueError("This Figure 9 workflow requires longitudinal FE polynomials")
        n = archive["longitudinal_shape_coefficients"].shape[0]
    if len(starts) == 0 or np.any(ends <= starts) or not np.allclose(starts[1:], ends[:-1], atol=1e-12, rtol=0):
        raise ValueError("Invalid longitudinal mesh")
    if not np.allclose([starts[0], ends[-1]], bridge.longitudinal_domain(), atol=1e-12, rtol=0):
        raise ValueError("CSF/NPZ longitudinal domain mismatch")
    nodes = (np.linspace(starts[0], ends[-1], samples) if samples is not None else
             np.r_[starts[0], np.concatenate([np.linspace(a, b, n)[1:]
                                                for a, b in zip(starts, ends)])])
    rows = []
    for x in nodes:
        w = field(float(x), y, z)[2] * 1000
        stress = []
        for xx in stress_sample_coordinates(x, starts, ends):
            domain_id, index = observation_domain(bridge, field, xx, y, z)
            eps = field.strain(xx, y, z, domain_index=index)
            C = bridge.constitutive_provider.matrix(x=xx, domain_id=domain_id, y=y, z=z)
            stress.append(float((C @ eps)[0]) / 1e6)
        rows.append((x, w, *stress))
    a = np.asarray(rows)
    if not np.isfinite(a).all():
        raise ValueError(f"Nonfinite recovered data: {path}")
    return a


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="ZIP or output directory containing case folders")
    parser.add_argument("--model", type=Path, default=Path("models/C12_h1.yaml"))
    parser.add_argument("--abaqus", type=Path, default=Path("reference/abaqus"))
    parser.add_argument("--out", type=Path, default=Path("Fig9_uniform_LE_ABAQUS.png"))
    parser.add_argument("--case", nargs=2, action="append", metavar=("TAG", "LABEL"),
                        help="Select comparison curves explicitly (repeatable)")
    parser.add_argument("--add-case", nargs=2, action="append", default=[], metavar=("TAG", "LABEL"),
                        help="Append a curve to the default or explicitly selected cases")
    parser.add_argument("--no-abaqus", action="store_true", help="Omit the published reference for other observation lines")
    parser.add_argument("--y", type=float, default=.1)
    parser.add_argument("--z", type=float, default=.045)
    parser.add_argument("--samples", type=int, help="Use a uniform sampling grid instead of FE nodes")
    parser.add_argument("--csv-dir", type=Path, help="Optionally export newly recovered profiles")
    args = parser.parse_args()
    if args.samples is not None and args.samples < 2:
        parser.error("--samples must be >= 2")
    if not args.no_abaqus and not np.allclose([args.y, args.z], [.1, .045], rtol=0, atol=1e-12):
        parser.error("Other observation lines require --no-abaqus; the reference is specific to Figure 9")
    cases = (args.case or DEFAULT_CASES) + args.add_case
    bridge = CSFCUFModelBridge.from_yaml(args.model)
    data = []
    with TemporaryDirectory() as temp:
        for tag, label in cases:
            if Path(tag).name != tag or tag in ("", ".", ".."):
                parser.error("TAG must be a case folder name")
            path, manifest = checkpoint(args.source, tag, Path(temp))
            a = recover(path, manifest, bridge, args.model, args.y, args.z, args.samples)
            data.append((label, a))
            if args.csv_dir:
                args.csv_dir.mkdir(parents=True, exist_ok=True)
                np.savetxt(args.csv_dir / f"{tag}.csv", a, delimiter=",",
                           header="x_m,w_mm,sigma_left_MPa,sigma_right_MPa", comments="")
            print(f"{tag}: recovered {len(a)} points from NPZ")

    fig, axs = plt.subplots(2, 1, figsize=(7.1, 8.5), sharex=True, layout="constrained")
    colors = ["#b52d36", "#1261a0", "#238443", "#7a5195", "#b66b11"]
    markers = ["o", "+", "^", "s", "D"]
    for j, ax in enumerate(axs):
        scale = 100 if j else 1
        if not args.no_abaqus:
            ref = np.loadtxt(args.abaqus / ("abaqus_w.csv" if j == 0 else "abaqus_stress.csv"),
                             delimiter=",", skiprows=1)
            breaks = np.flatnonzero(np.diff(ref[:, 0]) > .012) + 1 if j else []
            for i, s in enumerate(np.split(ref, breaks)):
                ax.plot(s[:, 0], s[:, 1]/scale, color="black", lw=1.45,
                        label="ABAQUS (digitized)" if i == 0 else None)
        for i, (label, a) in enumerate(data):
            ax.plot(a[:, 0], a[:, j+1]/scale, color=colors[i % len(colors)],
                    lw=1.2, ls="-" if i % 2 == 0 else "--",
                    marker=markers[i % len(markers)], ms=4, mfc="white",
                    markevery=max(1, len(a)//100), label=label)
        ax.set_ylabel("w [mm]" if j == 0 else r"$\sigma_{yy}$ [100 MPa]")
        ax.set_title("(a) Vertical displacement" if j == 0 else "(b) Axial stress",
                     loc="left", fontsize=11)
        ax.grid(True, ls=":", alpha=.55)
        ax.legend(loc="lower left" if j == 0 else "upper right", fontsize=9)
        ax.set_xlim(0, 1)
        ax.set_xticks(np.arange(0, 1.01, .1))
    axs[-1].set_xlabel("Longitudinal coordinate (paper y) [m]")
    fig.suptitle("Figure 9 - CSF-CUF comparison", fontsize=15)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=180, facecolor="white")
    plt.close(fig)
    print(args.out)


if __name__ == "__main__":
    main()
