#!/usr/bin/env python3
"""Dimensional vertex profiles for PC/PV/TV I-section benchmarks.\nPaper displacement axes; CSF physical coordinates.\nInputs must be matching solved checkpoints.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

try:
    from csf.cuf.solver.compiled_field import CompiledDisplacementField
except ImportError:
    try:
        from cuf.solver.compiled_field import CompiledDisplacementField
    except ImportError:
        CompiledDisplacementField = None


VERSION = "v3.2"
REFERENCE_A = 100.0
REFERENCE_E = 71700.0
DEFAULT_FEM3D = Path(__file__).resolve().parent / "output" / "taper80_bending_fem3d.npz"
DEFAULT_OUTPUT_DIR = Path("plots_table9_polygon_vertices")
DEFAULT_POINTS = 201
DEFAULT_LINE_WIDTH_SCALE = 0.7
BASE_PROFILE_LINE_WIDTH = 1.7
BASE_ZERO_LINE_WIDTH = 0.8

POLYGON_ORDER = ("top_flange", "web", "bottom_flange")
VERTEX_COUNT = {"top_flange": 4, "web": 4, "bottom_flange": 4}
COMPONENTS = ("ux", "uy", "uz")

FIGURE_NAMES = tuple(
    f"{polygon}_v{vertex}_{component}"
    for polygon in POLYGON_ORDER
    for vertex in range(VERTEX_COUNT[polygon])
    for component in COMPONENTS
)


def add_figure_selection(parser):
    parser.add_argument(
        "--select", nargs="+", metavar="FIGURE",
        help="Generate only the listed figure names (with or without .webp). "
             "Default: all 36 figures.",
    )


def selected_figures(parser, names):
    if names is None:
        return set(FIGURE_NAMES)
    selected = {name.removesuffix(".webp") for name in names}
    invalid = sorted(selected - set(FIGURE_NAMES))
    if invalid:
        parser.error("Unknown figure name(s): " + ", ".join(invalid)
                     + ". Valid names: " + ", ".join(FIGURE_NAMES))
    return selected

COMPONENT_COLUMNS = {"ux": 0, "uy": 1, "uz": 2}
SCALES = {"ux": 10.0, "uy": 1000.0, "uz": 100.0}
Y_LABELS = {
    "ux": r"$10\,u_x^*$",
    "uy": r"$10^3\,u_y^*$",
    "uz": r"$10^2\,u_z^*$",
}

# HEXA8 longitudinal edge pairs used by run_bending_fem3d_v2.py.
_HEX_X_EDGE_PAIRS = ((0, 1), (3, 2), (4, 5), (7, 6))


class _LegacyStaticCompiledField:
    """Read legacy static compiled CUF NPZ files without top-level format_version."""

    def __init__(self, path: Path) -> None:
        with np.load(path, allow_pickle=False) as data:
            required = {
                "element_x_starts",
                "element_x_ends",
                "element_coefficients",
                "longitudinal_shape_coefficients",
                "transverse_power_coefficients",
            }
            missing = sorted(required - set(data.files))
            if missing:
                raise ValueError(
                    "legacy CUF NPZ is missing required arrays: " + ", ".join(missing)
                )
            self._starts = np.asarray(data["element_x_starts"], dtype=float).copy()
            self._ends = np.asarray(data["element_x_ends"], dtype=float).copy()
            self._ecoef = np.asarray(data["element_coefficients"], dtype=float).copy()
            self._lcoef = np.asarray(
                data["longitudinal_shape_coefficients"], dtype=float
            ).copy()
            self._omega = (np.asarray(data["longitudinal_harmonic_frequencies"], dtype=float).copy()
                           if "longitudinal_harmonic_frequencies" in data.files else None)
            self._tcoef = np.asarray(
                data["transverse_power_coefficients"], dtype=float
            ).copy()

        if self._starts.ndim != 1 or self._ends.shape != self._starts.shape:
            raise ValueError("invalid legacy CUF element ranges")
        if self._starts.size == 0:
            raise ValueError("legacy CUF NPZ contains no elements")
        if self._omega is not None:
            omega = self._omega
            if (omega.ndim != 1 or omega.size == 0 or not np.all(np.isfinite(omega))
                    or np.any(omega <= 0) or np.any(np.diff(omega) <= 0)
                    or self._lcoef.shape[1] != 1 + 2 * omega.size):
                raise ValueError("invalid CUF longitudinal harmonic representation")

    @property
    def x_start(self) -> float:
        return float(self._starts[0])

    @property
    def x_end(self) -> float:
        return float(self._ends[-1])

    def _element_index(self, x: float) -> int:
        x = float(x)
        tol = 1.0e-12 * max(1.0, abs(self.x_start), abs(self.x_end))
        if math.isclose(x, self.x_end, rel_tol=0.0, abs_tol=tol):
            return int(self._starts.size - 1)
        hits = np.flatnonzero((x >= self._starts - tol) & (x < self._ends - tol))
        if hits.size != 1:
            raise ValueError(f"cannot identify CUF element for x={x}")
        return int(hits[0])

    def section_evaluator(self, x: float):
        e = self._element_index(float(x))
        x0 = float(self._starts[e])
        x1 = float(self._ends[e])
        xi = 2.0 * (float(x) - x0) / (x1 - x0) - 1.0

        if self._omega is None:
            values = np.asarray([xi**k for k in range(self._lcoef.shape[1])], dtype=float)
        else:
            phase = self._omega * (xi + 1.0) / 2.0
            values = np.concatenate(([1.0], np.cos(phase), np.sin(phase)))
        N = self._lcoef @ values

        def evaluate(y: float, z: float) -> np.ndarray:
            yp = np.asarray(
                [float(y) ** i for i in range(self._tcoef.shape[1])], dtype=float
            )
            zp = np.asarray(
                [float(z) ** j for j in range(self._tcoef.shape[2])], dtype=float
            )
            F = np.einsum("tij,i,j->t", self._tcoef, yp, zp)
            return np.einsum("i,t,itc->c", N, F, self._ecoef[e])

        return evaluate


def load_cuf_field(path: Path):
    """Load current compiled fields and the older static coefficient NPZ format."""
    with np.load(path, allow_pickle=False) as data:
        keys = set(data.files)

    # The official loader identifies the representation from the arrays, not
    # format_version, which can be absent even in harmonic v6 checkpoints.
    if CompiledDisplacementField is not None:
        representation = ("harmonic (Navier)" if "longitudinal_harmonic_frequencies" in keys
                          else "polynomial longitudinal")
        print(f"[CUF] Loaded displacement field: {representation}")
        return CompiledDisplacementField.load(path)

    legacy_required = {
        "element_x_starts",
        "element_x_ends",
        "element_coefficients",
        "longitudinal_shape_coefficients",
        "transverse_power_coefficients",
    }
    if legacy_required.issubset(keys):
        representation = ("harmonic (Navier)" if "longitudinal_harmonic_frequencies" in keys
                          else "polynomial longitudinal")
        print(f"[CUF] standalone static compiled-field loader: {representation}")
        return _LegacyStaticCompiledField(path)

    raise ValueError(
        "CUF NPZ is neither a current CompiledDisplacementField checkpoint nor "
        "the supported legacy static compiled format. Available keys: "
        + ", ".join(sorted(keys))
    )


def _scalar(data: np.lib.npyio.NpzFile, key: str) -> float:
    if key not in data.files:
        raise ValueError(f"FEM3D NPZ is missing required key {key!r}")
    value = np.asarray(data[key])
    if value.size != 1:
        raise ValueError(f"FEM3D NPZ key {key!r} must contain one scalar")
    return float(value.reshape(-1)[0])


def load_fem3d(path: Path):
    with np.load(path, allow_pickle=False) as data:
        required = {"nodes", "elements", "displacement", "x0", "x1"}
        missing = sorted(required - set(data.files))
        if missing:
            raise ValueError(f"FEM3D NPZ is missing keys: {', '.join(missing)}")

        nodes = np.asarray(data["nodes"], dtype=float)
        elements = np.asarray(data["elements"], dtype=int)
        displacement = np.asarray(data["displacement"], dtype=float)
        if "status" in data.files and str(data["status"].item()) == "mesh_only":
            raise ValueError("FEM checkpoint is mesh-only")
        amplitude = 1.0
        x0 = _scalar(data, "x0")
        x1 = _scalar(data, "x1")

    if nodes.ndim != 2 or nodes.shape[1] != 3:
        raise ValueError("FEM3D 'nodes' must have shape (n, 3)")
    if displacement.shape != nodes.shape:
        raise ValueError("FEM3D 'displacement' must have the same shape as 'nodes'")
    if elements.ndim != 2 or elements.shape[1] != 8:
        raise ValueError("FEM3D 'elements' must have shape (n, 8)")
    if x1 <= x0:
        raise ValueError(f"invalid FEM3D beam range: x0={x0}, x1={x1}")

    return nodes, elements, displacement, amplitude, x0, x1


def paper_components(displacement: np.ndarray) -> np.ndarray:
    displacement = np.asarray(displacement, dtype=float)
    if displacement.ndim == 1:
        if displacement.shape != (3,):
            raise ValueError("displacement vector must have shape (3,)")
        return np.asarray((-displacement[2], displacement[1], displacement[0]), dtype=float)
    if displacement.ndim == 2 and displacement.shape[1] == 3:
        return np.column_stack((-displacement[:, 2], displacement[:, 1], displacement[:, 0]))
    raise ValueError("displacement must have shape (3,) or (n,3)")


def _unique_tol(values: np.ndarray, decimals: int = 10) -> np.ndarray:
    return np.unique(np.round(np.asarray(values, dtype=float), decimals=decimals))


def infer_i_section_bounds(section_xyz: np.ndarray) -> dict[str, tuple[float, float, float, float]]:
    """Infer the three rectangular CSF polygon bounds from one structured FEM section."""
    # Solver section coordinates = CSF (X,Y).
    X = np.asarray(section_xyz[:, 1], dtype=float)
    Y = np.asarray(section_xyz[:, 2], dtype=float)

    X_levels = _unique_tol(X)
    Y_levels = _unique_tol(Y)
    X_min = float(np.min(X_levels))
    X_max = float(np.max(X_levels))
    Y_min = float(np.min(Y_levels))
    Y_max = float(np.max(Y_levels))

    tol = 1.0e-8 * max(1.0, abs(X_min), abs(X_max), abs(Y_min), abs(Y_max))

    # The row closest to Y=0 belongs only to the web and gives its X bounds.
    Y_mid = float(Y_levels[np.argmin(np.abs(Y_levels))])
    mid_mask = np.isclose(Y, Y_mid, rtol=0.0, atol=tol)
    if np.count_nonzero(mid_mask) < 2:
        raise RuntimeError("cannot identify the web row near CSF Y=0")
    web_X_min = float(np.min(X[mid_mask]))
    web_X_max = float(np.max(X[mid_mask]))

    # Full-width rows belong to the flanges.  The two rows closest to Y=0 are
    # the web/flange interfaces.
    full_width_Y: list[float] = []
    for y_level in Y_levels:
        row = np.isclose(Y, y_level, rtol=0.0, atol=tol)
        row_X_min = float(np.min(X[row]))
        row_X_max = float(np.max(X[row]))
        if math.isclose(row_X_min, X_min, rel_tol=0.0, abs_tol=tol) and math.isclose(
            row_X_max, X_max, rel_tol=0.0, abs_tol=tol
        ):
            full_width_Y.append(float(y_level))

    below = [v for v in full_width_Y if v <= Y_mid + tol]
    above = [v for v in full_width_Y if v >= Y_mid - tol]
    if not below or not above:
        raise RuntimeError("cannot identify the web/flange interface rows")

    web_Y_min = max(below)
    web_Y_max = min(above)
    if not (Y_min < web_Y_min < web_Y_max < Y_max):
        raise RuntimeError(
            "invalid inferred I-section topology: "
            f"Y=[{Y_min},{Y_max}], web Y=[{web_Y_min},{web_Y_max}]"
        )

    return {
        "top_flange": (X_min, X_max, web_Y_max, Y_max),
        "web": (web_X_min, web_X_max, web_Y_min, web_Y_max),
        "bottom_flange": (X_min, X_max, Y_min, web_Y_min),
    }


def polygon_vertices_from_bounds(
    bounds_by_polygon: dict[str, tuple[float, float, float, float]]
) -> dict[str, tuple[tuple[float, float], ...]]:
    """Return the four geometric corners of each CSF polygon.

    The top and bottom flange YAML polygons contain two additional collinear
    interface points.  Those points do not create additional geometric
    corners and are deliberately omitted here, giving exactly 4 x 3 tracks.
    """
    result: dict[str, tuple[tuple[float, float], ...]] = {}
    for polygon in POLYGON_ORDER:
        X0, X1, Y0, Y1 = bounds_by_polygon[polygon]
        result[polygon] = (
            (X0, Y0),
            (X1, Y0),
            (X1, Y1),
            (X0, Y1),
        )
    return result


def _single_section_node(
    section_xyz: np.ndarray,
    *,
    csf_X: float,
    csf_Y: float,
    label: str,
) -> int:
    """Return the unique FEM section node at one CSF section coordinate."""
    X = np.asarray(section_xyz[:, 1], dtype=float)
    Y = np.asarray(section_xyz[:, 2], dtype=float)
    scale = max(1.0, abs(csf_X), abs(csf_Y))
    tol = 1.0e-8 * scale
    mask = np.isclose(X, csf_X, rtol=0.0, atol=tol) & np.isclose(
        Y, csf_Y, rtol=0.0, atol=tol
    )
    matches = np.flatnonzero(mask)
    if matches.size != 1:
        raise ValueError(
            f"expected exactly one FEM3D section node for {label} at "
            f"CSF(X,Y)=({csf_X:.12g},{csf_Y:.12g}); found {matches.size}"
        )
    return int(matches[0])


def build_rows(field, nodes, elements, fem_displacement, *, x0, x1, points, **unused):
    if not np.isfinite(nodes).all() or not np.isfinite(fem_displacement).all():
        raise ValueError("Non-finite FEM data")
    if elements.min() < 0 or elements.max() >= len(nodes):
        raise ValueError("Invalid zero-based H8 connectivity")
    edges = np.concatenate([elements[:, [a,b]] for a,b in _HEX_X_EDGE_PAIRS])
    reverse = nodes[edges[:,0],0] > nodes[edges[:,1],0]
    edges[reverse] = edges[reverse, ::-1]
    edges = np.unique(edges, axis=0)
    if np.any(nodes[edges[:,1],0] <= nodes[edges[:,0],0]):
        raise ValueError("Invalid longitudinal H8 edges")
    successors = dict(edges.tolist())
    if len(successors) != len(edges):
        raise ValueError("Ambiguous longitudinal H8 tracks")
    tol = 1e-8 * max(1., abs(x0), abs(x1))
    ids = np.flatnonzero(np.isclose(nodes[:,0], x0, atol=tol, rtol=0))
    end_ids = np.flatnonzero(np.isclose(nodes[:,0], x1, atol=tol, rtol=0))
    vertices = polygon_vertices_from_bounds(infer_i_section_bounds(nodes[ids]))
    end_vertices = polygon_vertices_from_bounds(infer_i_section_bounds(nodes[end_ids]))
    fractions = np.linspace(0, 1, points)
    xs = x0 + fractions*(x1-x0)
    tracks = []
    for polygon in POLYGON_ORDER:
        for vertex_id, (y,z) in enumerate(vertices[polygon]):
            label = f"{polygon}_v{vertex_id}"
            start = ids[_single_section_node(nodes[ids], csf_X=y, csf_Y=z, label=label)]
            chain = [int(start)]
            while chain[-1] in successors:
                chain.append(successors[chain[-1]])
            xyz = nodes[chain]
            if not np.isclose(xyz[-1,0], x1, atol=tol, rtol=0):
                raise ValueError(f"Incomplete track {label}")
            if not np.allclose(xyz[-1,1:], end_vertices[polygon][vertex_id], atol=tol, rtol=0):
                raise ValueError(f"Wrong end corner for {label}")
            coords = np.column_stack([np.interp(xs, xyz[:,0], xyz[:,j]) for j in (1,2)])
            u = paper_components(fem_displacement[chain])
            values = np.column_stack([np.interp(xs, xyz[:,0], u[:,j]) for j in range(3)])
            tracks.append((polygon, vertex_id, label, coords, values))
    rows = []
    for i, x in enumerate(xs):
        evaluator = field.section_evaluator(float(x))
        for polygon, vertex_id, label, coords, values in tracks:
            y,z = coords[i]
            cuf = paper_components(np.asarray(evaluator(float(y),float(z)), dtype=float))
            if not np.isfinite(cuf).all():
                raise ValueError(f"Non-finite CUF displacement at {label}, x={x}")
            row = dict(track=label, polygon=polygon, vertex_id=vertex_id, x_over_L=float(fractions[i]), csf_X_mm=float(y), csf_Y_mm=float(z), csf_Z_mm=float(x))
            for j, component in enumerate(COMPONENTS):
                row[f"cuf_{component}"] = float(cuf[j])
                row[f"fem3d_{component}"] = float(values[i,j])
                row[f"fem_minus_cuf_{component}"] = float(values[i,j]-cuf[j])
            rows.append(row)
    return rows


def write_csv(rows: list[dict[str, float | int | str]], path: Path) -> None:
    fieldnames = [
        "track",
        "polygon",
        "vertex_id",
        "x_over_L",
        "csf_X_mm",
        "csf_Y_mm",
        "csf_Z_mm",
    ]
    for component in COMPONENTS:
        fieldnames.extend(
            (
                f"cuf_{component}",
                f"fem3d_{component}",
                f"fem_minus_cuf_{component}",
            )
        )

    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _fmt_coord(value: float) -> str:
    if math.isclose(value, round(value), rel_tol=0.0, abs_tol=1.0e-10):
        return str(int(round(value)))
    return f"{value:.6g}"


def print_summary(rows: list[dict[str, float | int | str]]) -> None:
    print("\nPolygon-vertex CSF-CUF vs FEM3D comparison")
    print("==========================================")
    for polygon in POLYGON_ORDER:
        for vertex_id in range(VERTEX_COUNT[polygon]):
            track = f"{polygon}_v{vertex_id}"
            track_rows = [r for r in rows if r["track"] == track]
            track_rows.sort(key=lambda r: float(r["x_over_L"]))
            if not track_rows:
                continue

            first = track_rows[0]
            last = track_rows[-1]
            print(
                f"\n{track}: "
                f"CSF S0=({float(first['csf_X_mm']):.6g},"
                f"{float(first['csf_Y_mm']):.6g},"
                f"{float(first['csf_Z_mm']):.6g}) -> "
                f"S1=({float(last['csf_X_mm']):.6g},"
                f"{float(last['csf_Y_mm']):.6g},"
                f"{float(last['csf_Z_mm']):.6g})"
            )
            for component in COMPONENTS:
                diff = np.asarray(
                    [float(r[f"fem_minus_cuf_{component}"]) for r in track_rows],
                    dtype=float,
                )
                print(
                    f"  {component}: max |FEM3D-CUF| = "
                    f"{float(np.max(np.abs(diff))):.6e}"
                )



def _index_rows(rows: list[dict[str, float | int | str]]) -> dict[tuple[str, float], dict[str, float | int | str]]:
    result: dict[tuple[str, float], dict[str, float | int | str]] = {}
    for row in rows:
        key = (str(row["track"]), round(float(row["x_over_L"]), 12))
        if key in result:
            raise RuntimeError(f"duplicate profile row for {key}")
        result[key] = row
    return result


MODELS = ("PC", "PV", "TV")


def main():
    parser = argparse.ArgumentParser(description="Compare dimensional PC/PV/TV vertex displacement profiles for one load case.")
    parser.add_argument("load", choices=("bending", "torsion"))
    for model in MODELS:
        parser.add_argument(f"--{model.lower()}-cuf", type=Path, required=True)
        parser.add_argument(f"--{model.lower()}-fem3d", type=Path, required=True)
    parser.add_argument("--points", type=int, default=201)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--line-width-scale", type=float, default=0.7)
    add_figure_selection(parser)
    args = parser.parse_args()
    selected = selected_figures(parser, args.select)
    if args.points < 2 or not math.isfinite(args.line_width_scale) or args.line_width_scale <= 0:
        parser.error("Require points >= 2 and positive finite line width scale")
    out = args.output_dir or Path("plots_PC_PV_TV") / args.load
    cases = {}
    domain = None
    for model in MODELS:
        cp = getattr(args, model.lower()+"_cuf")
        fp = getattr(args, model.lower()+"_fem3d")
        print(f"[{model}] CUF={cp} FEM3D={fp}")
        field = load_cuf_field(cp)
        nodes, elements, u, _, x0, x1 = load_fem3d(fp)
        if not np.allclose([field.x_start, field.x_end], [x0,x1], rtol=0, atol=1e-8):
            raise ValueError(f"{model}: CUF/FEM longitudinal range mismatch")
        if domain is not None and not np.allclose(domain,[x0,x1],rtol=0,atol=1e-8):
            raise ValueError("Different longitudinal ranges across models")
        domain = [x0,x1]
        cases[model] = build_rows(field,nodes,elements,u,x0=x0,x1=x1,points=args.points)
    out.mkdir(parents=True, exist_ok=True)
    indexed = {m:_index_rows(rows) for m,rows in cases.items()}
    keys = sorted(indexed["PC"])
    if any(set(indexed[m]) != set(keys) for m in MODELS):
        raise ValueError("Profile grids differ")
    combined = []
    for key in keys:
        base = indexed["PC"][key]
        row = {k:base[k] for k in ("track","polygon","vertex_id","x_over_L")}
        for m in MODELS:
            row.update({f"{m}_{k}":v for k,v in indexed[m][key].items() if k not in row and k not in ("track","polygon","vertex_id","x_over_L")})
        combined.append(row)
    with (out / "vertex_profiles_PC_PV_TV.csv").open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(combined[0]))
        writer.writeheader(); writer.writerows(combined)
    for m in MODELS:
        write_csv(cases[m],out / f"vertex_profiles_{m}.csv")
        print(f"\n[{m}] displacement differences in mm")
        print_summary(cases[m])
    saved = 0
    for track in sorted({k[0] for k in keys}):
        kk = [k for k in keys if k[0]==track]
        for component in COMPONENTS:
            if f"{track}_{component}" not in selected:
                continue
            fig, ax = plt.subplots(figsize=(8.5,5.4))
            for m,color in zip(MODELS,("C0","C1","C2")):
                rr=[indexed[m][k] for k in kk]
                for method,style,label in (("fem3d","-","FEM3D"),("cuf","--","CSF-CUF")):
                    ax.plot([r["x_over_L"] for r in rr],[r[f"{method}_{component}"] for r in rr],color=color,linestyle=style,linewidth=1.7*args.line_width_scale,label=f"{m} {label}")
            ax.axhline(0,color="0.5",linewidth=.8*args.line_width_scale)
            ax.set(xlim=(0,1),xlabel="x/L",ylabel=rf"$u_{{{component[-1]}}}$ [mm]",title=f"{args.load.capitalize()} - {track} - {component}")
            ax.grid(True,alpha=.25); ax.legend(ncol=2); fig.tight_layout()
            fig.savefig(out / f"{track}_{component}.webp", dpi=180, pil_kwargs={"lossless": True})
            plt.close(fig)
            saved += 1
    print(f"\nSaved {saved} WebP plots and 4 CSV files in {out}")

if __name__ == "__main__":
    main()
