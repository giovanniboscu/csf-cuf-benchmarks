#!/usr/bin/env python3
"""Compare CSF-CUF displacement and axial stress profiles with FEM3D.

Run from the C-section benchmark root:

    python tools/compare_segmented_rms.py

The default inputs are the three existing Figure 9 profile CSV files.
No solver, checkpoint or Abaqus data is required.
NumPy performs the numerical integration. Matplotlib and Pillow render
the lossless WebP comparison by default; use --no-plot for CSV/Markdown only.

The profile schema is:
    x_m,w_mm,sigma_left_MPa,sigma_right_MPa

Exact integrals are computed for the piecewise-linear reconstruction of
the supplied profiles, not for the underlying continuous 3D fields.
The integration is along the sampled longitudinal line, not over volume.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np


HEADER = ["x_m", "w_mm", "sigma_left_MPa", "sigma_right_MPa"]
MODELS = ("CUF LE22", "CUF L150-L100")
REFERENCE = "FEM3D H20 S50"
FIELDS = (("displacement", "mm"), ("axial_stress", "MPa"))

# The first five elementary segments (after the global row) form a
# non-overlapping partition of the complete beam. The last two are
# additional, overlapping diagnostic windows; do not sum them.
REGIONS = (
    ("global", "Full span", 0.000, 1.000, "global"),
    ("outer_left", "Left outer region", 0.000, 0.425, "partition"),
    ("transition_left", "Left flange-only transition", 0.425, 0.450, "partition"),
    ("combined", "Combined flange, web and corner support", 0.450, 0.550, "partition"),
    ("transition_right", "Right flange-only transition", 0.550, 0.575, "partition"),
    ("outer_right", "Right outer region", 0.575, 1.000, "partition"),
    ("L150", "Full flange enrichment support", 0.425, 0.575, "window"),
    ("peak", "Central peak window", 0.475, 0.525, "window"),
)


def read_profile(path: Path) -> np.ndarray:
    """Check schema, physical units, finiteness and full-span coverage."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        header = next(csv.reader(stream), [])
    header = [item.strip().lstrip("#").strip() for item in header]
    if header != HEADER:
        raise ValueError(f"{path}: expected CSV header {HEADER}, got {header}")
    data = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    if data.shape[0] < 2 or data.shape[1] != 4 or not np.isfinite(data).all():
        raise ValueError(f"{path}: invalid or non-finite profile")
    if np.any(np.diff(data[:, 0]) <= 0):
        raise ValueError(f"{path}: x coordinates must be strictly increasing")
    if not np.allclose(data[[0, -1], 0], [0.0, 1.0], rtol=0, atol=1e-12):
        raise ValueError(f"{path}: expected complete coverage of [0, 1] m")
    # Correct only negligible endpoint round-off. Do not merge or alter
    # interior coordinates, since they may represent different stress traces.
    data[[0, -1], 0] = [0.0, 1.0]
    if np.any(np.diff(data[:, 0]) <= 0):
        raise ValueError(f"{path}: endpoint normalization produced duplicate x")
    return data


def interval_traces(profile: np.ndarray, grid: np.ndarray):
    """Return displacement/stress at both ends of each integration interval.

    On an original profile interval [x_i, x_(i+1)], interpolate axial
    stress from sigma_right(x_i) to sigma_left(x_(i+1)). This preserves
    a possible jump at an interface. Interpolation of a single stress
    column across an interface would mix incompatible one-sided traces.

    The common grid contains every original knot. Each common interval
    is therefore wholly contained within one interval of each profile.
    """
    xp = profile[:, 0]
    i = np.searchsorted(xp, grid[:-1], side="right") - 1
    if np.any(i < 0) or np.any(i >= len(xp) - 1):
        raise ValueError("Integration interval outside profile coverage")
    if np.any(grid[1:] > xp[i + 1]):
        raise ValueError("Integration grid omitted an original profile knot")

    h = xp[i + 1] - xp[i]
    t0 = (grid[:-1] - xp[i]) / h
    t1 = (grid[1:] - xp[i]) / h
    a = profile[i][:, [1, 3]]       # displacement, right stress trace
    b = profile[i + 1][:, [1, 2]]   # displacement, left stress trace
    return a + (b - a) * t0[:, None], a + (b - a) * t1[:, None]


def integral_squared(grid: np.ndarray, a: np.ndarray, b: np.ndarray):
    """Integrate a squared linear function exactly on every interval.

    For endpoint values a and b and interval length h:
        integral(f**2 dx) = h * (a*a + a*b + b*b) / 3

    This is exact for each linear reconstruction and is not the
    unweighted arithmetic mean of sampled squared errors.
    """
    return np.sum(
        np.diff(grid)[:, None] * (a * a + a * b + b * b) / 3.0, axis=0
    )


def compare(profiles, reference):
    """Return metric rows for both models in all declared regions."""
    # Include every evaluation coordinate and all region boundaries.
    # This avoids extrapolation and makes segment integrals additive.
    cuts = [bound for _, _, a, b, _ in REGIONS for bound in (a, b)]
    grid = np.unique(np.concatenate(
        [reference[:, 0], *(p[:, 0] for p in profiles), cuts]
    ))
    r0, r1 = interval_traces(reference, grid)
    errors = []
    for p in profiles:
        u0, u1 = interval_traces(p, grid)
        errors.append((u0 - r0, u1 - r1))

    rows = []
    for key, label, a, b, kind in REGIONS:
        # A slice of this common grid gives exact region endpoints and
        # includes every original knot in that region.
        i, j = np.searchsorted(grid, [a, b])
        assert grid[i] == a and grid[j] == b and j > i
        g = grid[i:j + 1]
        ref2 = integral_squared(g, r0[i:j], r1[i:j])
        for model, (d0, d1) in zip(MODELS, errors):
            err2 = integral_squared(g, d0[i:j], d1[i:j])
            # An absolute RMS is defined even for an identically zero
            # reference. A relative L2 norm is not; leave that cell blank.
            for k, (field, unit) in enumerate(FIELDS):
                e = float(err2[k])
                r = float(ref2[k])
                rows.append(dict(
                    region=key, description=label, region_type=kind,
                    x_start_m=a, x_end_m=b, length_m=b-a,
                    integration_intervals=j-i, field=field, unit=unit,
                    model=model, reference=REFERENCE,
                    error_squared_integral=e,
                    reference_squared_integral=r,
                    rms=float(np.sqrt(e / (b-a))),
                    reference_rms=float(np.sqrt(r / (b-a))),
                    relative_L2_pct=100.0 * float(np.sqrt(e/r)) if r > 0 else None,
                    max_abs_error=float(max(np.max(np.abs(d0[i:j, k])),
                                            np.max(np.abs(d1[i:j, k])))),
                ))

    # Verify integration additivity on the disjoint elementary segments.
    # RMS values themselves are NOT additive: their *squared integrals*
    # are additive. Overlapping diagnostic windows are excluded.
    for model in MODELS:
        for field, _ in FIELDS:
            subset = [r for r in rows if r["model"] == model and r["field"] == field]
            whole = next(r for r in subset if r["region_type"] == "global")
            parts = [r for r in subset if r["region_type"] == "partition"]
            for name in ("error_squared_integral", "reference_squared_integral"):
                np.testing.assert_allclose(
                    sum(r[name] for r in parts), whole[name], rtol=1e-12, atol=1e-14
                )
    return rows, len(grid)


def improvements(rows):
    """Pair the two models against the identical FEM3D reference."""
    pairs = {}
    for row in rows:
        pairs.setdefault((row["region"], row["field"]), {})[row["model"]] = row
    result = []
    for (region, field), pair in pairs.items():
        a, b = (pair[m] for m in MODELS)
        base, enriched = a["rms"], b["rms"]
        # Positive: enrichment reduces the error. Negative: it increases
        # the error. Do not use absolute values or suppress negative results.
        reduction = 100.0 * (base - enriched) / base if base > 0 else None
        result.append(dict(
            region=region, description=a["description"], region_type=a["region_type"],
            x_start_m=a["x_start_m"], x_end_m=a["x_end_m"], length_m=a["length_m"],
            field=field, unit=a["unit"], le22_rms=base, enriched_rms=enriched,
            le22_relative_L2_pct=a["relative_L2_pct"],
            enriched_relative_L2_pct=b["relative_L2_pct"],
            rms_reduction_pct=reduction,
            le22_max_abs_error=a["max_abs_error"],
            enriched_max_abs_error=b["max_abs_error"],
        ))
    return result


def write_csv(path, rows):
    """Preserve full floating-point precision and use blank undefined cells."""
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fmt(value, digits=6):
    return "N/A" if value is None else f"{value:.{digits}f}"


def write_report(path, data, paths, grid_count, *, plot_generated=False):
    """Generate an English Markdown report with explicit units and scope."""
    lines = [
        "# C-section benchmark - regional RMS comparison",
        "",
        "## Method and coverage",
        "",
        "Reference: FEM3D H20 S50. Models: CUF LE22 and CUF L150-L100.",
        "",
        "The comparison integrates the supplied longitudinal line profiles, "
        "in metres, with displacement in mm and axial stress in MPa. "
        "Integration is exact for the piecewise-linear reconstruction of "
        "those CSV profiles; this is a line-profile norm, not a volume norm.",
        "",
        r"For each region $[a,b]$, define $e=f_{CUF}-f_{FEM3D}$:",
        "",
        r"$$\mathrm{RMS}(e)=\sqrt{\frac{\int_a^b e^2\,dx}{b-a}},\qquad "
        r"E_{L^2}=100\sqrt{\frac{\int_a^b e^2\,dx}{\int_a^b f_{FEM3D}^2\,dx}}.$$",
        "",
        "The reduction is 100 × (LE22 RMS − enriched RMS) / LE22 RMS. "
        "Positive values indicate improvement, negative values indicate an increase "
        "in error. Within the same region and field the percentage reduction in RMS "
        "equals the reduction in relative L2, since their denominators are shared.",
        "",
        f"Common integration grid: {grid_count} points, including region boundaries. "
        "Stress interpolation uses the right-hand trace of the left endpoint and "
        "the left-hand trace of the right endpoint of each original interval. "
        "No interpolation across stress jumps and no extrapolation are used.",
        "",
        "The five elementary segments partition the span. L150 and the peak "
        "window overlap those segments and are reported separately; they must not "
        "be added to the global integral.",
        "",
        "## Displacement - RMS [mm]",
        "",
    ]
    for field, unit in FIELDS:
        if field == "axial_stress":
            lines += ["", "## Axial stress - RMS [MPa]", ""]
        lines += [
            "| Region | x start [m] | x end [m] | LE22 RMS | L150-L100 RMS | "
            "LE22 L2 [%] | L150-L100 L2 [%] | RMS reduction [%] |",
            "|---|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for row in data:
            if row["field"] != field:
                continue
            lines.append(
                f"| {row['description']} | {row['x_start_m']:.3f} | {row['x_end_m']:.3f} | "
                f"{fmt(row['le22_rms'])} | {fmt(row['enriched_rms'])} | "
                f"{fmt(row['le22_relative_L2_pct'],3)} | {fmt(row['enriched_relative_L2_pct'],3)} | "
                f"{fmt(row['rms_reduction_pct'],3)} |"
            )
    lines += ["", "## Numerical outputs and reproducibility", "",
              "- [Full regional metrics](regional_metrics.csv)",
              "- [Paired improvements](regional_improvements.csv)", "",
              *(["![Regional RMS comparison](regional_rms_comparison.webp)", ""]
                if plot_generated else []),
              "Disjoint-segment squared-error and reference integrals: **PASS** "
              "(reconstructed global integrals agree to floating-point tolerance).",
              "", "| Input | Path | SHA-256 |", "|---|---|---|"]
    for label, p in zip((*MODELS, REFERENCE), paths):
        digest = hashlib.sha256(p.read_bytes()).hexdigest()
        lines.append(f"| {label} | `{p.as_posix()}` | `{digest}` |")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_plot(path, rows):
    """Render the regional comparison as a lossless, publication-ready WebP.

    Both panels use the same region ordering and model colours. The bars
    show absolute RMS errors; the right-hand annotations report the
    signed percentage reduction. Highlighting identifies the two flange-
    only transition regions, without concealing negative reductions.

    The output has fixed dimensions (2520 x 1260 pixels). Rendering uses
    Matplotlib's bundled DejaVu Sans font, not an external system font.
    Pillow encodes the rendered RGB image as lossless WebP. No PNG or PDF
    is written to disk.
    """
    import io
    import matplotlib

    # Select a non-interactive backend before importing pyplot so the
    # script can run on a headless Linux machine or inside WSL.
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from PIL import Image

    keys = [
        "global", "outer_left", "transition_left", "combined",
        "transition_right", "outer_right", "L150", "peak",
    ]
    names = [
        "Full span (0–1)",
        "Outer left (0–0.425)",
        "Transition left (0.425–0.450)",
        "Combined support (0.450–0.550)",
        "Transition right (0.550–0.575)",
        "Outer right (0.575–1)",
        "L150 (0.425–0.575)",
        "Peak window (0.475–0.525)",
    ]
    red, blue, ink, green = "#b63240", "#285b9d", "#203547", "#116b56"
    style = {
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "text.color": ink, "axes.labelcolor": ink,
        "xtick.color": ink, "ytick.color": ink,
        "axes.edgecolor": "#a0adb6", "savefig.facecolor": "white",
    }

    # Keep plot styling local; do not modify any other figures created
    # by the user or by a caller importing this module.
    with plt.rc_context(style):
        fig, axs = plt.subplots(
            1, 2, figsize=(14, 7), sharey=True,
            gridspec_kw={"wspace": .23},
        )
        fig.subplots_adjust(left=.25, right=.96, top=.76, bottom=.15)
        y = np.arange(8)
        height = .28

        for j, (ax, field) in enumerate(zip(axs, ["displacement", "axial_stress"])):
            # Use calculated values directly, never rounded CSV display
            # values or hard-coded benchmark results.
            d = [next(r for r in rows if r["field"] == field and r["region"] == key)
                 for key in keys]
            a = np.array([float(r["le22_rms"]) for r in d])
            b = np.array([float(r["enriched_rms"]) for r in d])
            q = [r["rms_reduction_pct"] for r in d]
            m = max(a.max(), b.max())
            if m == 0:
                m = 1.0   # A zero-error field still needs a nonzero axis range.

            # Reserve space on the right for the reduction column so the
            # percentages never overlap the physical-unit bar labels.
            ax.set_xlim(0, m * 1.48)
            for k in [2, 4]:
                ax.axhspan(k - .45, k + .45, color="#edf5fa", zorder=0)
            ax.barh(y - height/2, a, height, color=red, zorder=3)
            ax.barh(y + height/2, b, height, color=blue, zorder=3)

            for i in range(len(y)):
                precision = ".4f" if j == 0 else ".3f"
                ax.text(a[i] + m*.018, y[i] - height/2,
                        format(a[i], precision), va="center", fontsize=8.6)
                ax.text(b[i] + m*.018, y[i] + height/2,
                        format(b[i], precision), va="center", fontsize=8.6)
                reduction = q[i]
                colour = (green if reduction > 0 else red if reduction < 0 else ink
                          ) if reduction is not None else ink
                label = f"{reduction:+.2f}%" if reduction is not None else "N/A"
                ax.text(m*1.46, y[i], label, ha="right", va="center",
                        fontsize=10, color=colour,
                        weight="bold" if i in (2, 4) and j == 1 else "normal")

            ax.set_yticks(y, names)
            if j:
                ax.tick_params(labelleft=False)
            ax.tick_params(axis="y", length=0)
            ax.grid(axis="x", ls=":", alpha=.45, zorder=0)

            # Separate the global row and overlapping diagnostic windows
            # from the five disjoint segments of the beam.
            for k in [.5, 5.5]:
                ax.axhline(k, color="#9aabb7", lw=.8, ls="--")
            ax.set_xlabel("RMS error [mm]" if j == 0 else "RMS error [MPa]")
            ax.set_title("(a) Vertical displacement" if j == 0 else "(b) Axial stress",
                         loc="left", fontweight="bold", pad=22)
            ax.text(1, 1.02, "Reduction", transform=ax.transAxes,
                    ha="right", fontsize=9, color=ink)
            ax.set_ylim(7.6, -.6)

        fig.suptitle("C-section benchmark - regional RMS error relative to FEM3D",
                     fontsize=18, fontweight="bold", y=.975)
        fig.legend(handles=[Patch(fc=red, label="CUF LE22"),
                            Patch(fc=blue, label="CUF L150-L100")],
                   loc="upper center", bbox_to_anchor=(.60, .91),
                   ncol=2, frameon=False, fontsize=11)
        fig.text(.25, .055,
                 "Positive reduction indicates lower RMS error. Highlighted rows: flange-only transition regions.",
                 fontsize=10)
        fig.text(.25, .023,
                 "RMS integrated along the longitudinal profile; L150 and peak windows overlap the elementary segments.",
                 fontsize=9, color="#536675")

        # Render to an in-memory PNG, then encode to a WebP without any
        # compression loss. The intermediate raster never reaches disk.
        with io.BytesIO() as buffer:
            fig.savefig(buffer, format="png", dpi=180)
            plt.close(fig)
            buffer.seek(0)
            with Image.open(buffer) as rendered:
                image = rendered.convert("RGB")
                image.save(path, format="WEBP", lossless=True, method=6)
                with Image.open(path) as check:
                    if check.size != image.size or check.tobytes() != image.tobytes():
                        raise RuntimeError("Lossless WebP verification failed")
    print(f"WebP chart saved to {path}")


def self_test():
    """Analytic regression tests: constant, linear and discontinuous fields."""
    grid = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    # Displacement w=x, stress = 1 on left half and 3 on right half.
    # The left/right stress columns at x=.5 intentionally differ.
    profile = np.array([[0, 0, 1, 1], [.5, .5, 1, 3], [1, 1, 3, 3]], dtype=float)
    a, b = interval_traces(profile, grid)
    np.testing.assert_allclose(integral_squared(grid, a, b), [1/3, 5])
    np.testing.assert_allclose(b[1], [.5, 1])
    np.testing.assert_allclose(a[2], [.5, 3])
    # Nonmatching grids, exact linear difference, and zero-error model.
    r = np.array([[0, 0, 2, 2], [1, 0, 2, 2]], dtype=float)
    p = np.array([[0, 0, 3, 3], [.2, .2, 3, 3], [1, 1, 3, 3]], dtype=float)
    rows, _ = compare([p, r], r)
    q = improvements(rows)
    g = {x["field"]: x for x in q if x["region"] == "global"}
    np.testing.assert_allclose(g["displacement"]["le22_rms"], np.sqrt(1/3))
    np.testing.assert_allclose(g["axial_stress"]["le22_rms"], 1.)
    np.testing.assert_allclose(g["axial_stress"]["le22_relative_L2_pct"], 50.)
    assert g["displacement"]["le22_relative_L2_pct"] is None
    assert g["axial_stress"]["rms_reduction_pct"] == 100.
    assert g["displacement"]["enriched_rms"] == 0.
    print("Analytic self-tests: PASS")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("le22", type=Path, nargs="?",
                        default=Path("output/fig9_cuf_profiles/LE_h1.csv"))
    parser.add_argument("enriched", type=Path, nargs="?",
                        default=Path("output/fig9_cuf_profiles/LE_h1_p66_local_web1_corner_p4_L150_L100.csv"))
    parser.add_argument("fem3d", type=Path, nargs="?",
                        default=Path("output/C_contour_graded118_t5_s50_profile.csv"))
    parser.add_argument("--out", type=Path, default=Path("output/segmented_rms"))
    parser.add_argument("--self-test", action="store_true", help="Run analytical tests only")
    parser.add_argument("--no-plot", action="store_true",
                        help="Write CSV and Markdown without generating the WebP chart")
    args = parser.parse_args()
    self_test()
    if args.self_test:
        return
    paths = (args.le22, args.enriched, args.fem3d)
    p0, p1, ref = [read_profile(p) for p in paths]
    rows, grid_count = compare([p0, p1], ref)
    paired = improvements(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    write_csv(args.out / "regional_metrics.csv", rows)
    write_csv(args.out / "regional_improvements.csv", paired)
    if not args.no_plot:
        write_plot(args.out / "regional_rms_comparison.webp", paired)
    write_report(args.out / "regional_rms_report.md", paired, paths, grid_count,
                 plot_generated=not args.no_plot)
    print(f"Common grid: {grid_count} points")
    print("Segment additivity: PASS")
    for row in paired:
        print(f"{row['region']:18s} {row['field']:14s} "
              f"LE22 {row['le22_rms']:.6f} -> L150-L100 {row['enriched_rms']:.6f} "
              f"{row['unit']}; reduction {fmt(row['rms_reduction_pct'],3)}%")
    print(f"Reports written to {args.out}")


if __name__ == "__main__":
    main()
