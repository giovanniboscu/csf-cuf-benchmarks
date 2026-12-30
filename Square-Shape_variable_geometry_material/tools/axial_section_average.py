#!/usr/bin/env python3
"""Murín 2025, Case 1 axial tension: section-average displacement and stress.

Use the existing solved field, CSF geometry/material providers and polygon
Gauss integration. The independent beam reference is evaluated separately.
Run from the root of the benchmark directory; no structural re-solve.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import quad
import matplotlib.pyplot as plt


def sample_sections(field, bridge, *, points=201, gauss_order=3):
    from csf.cuf.numerics.integration import FixedGaussPolygonIntegrator
    from csf.cuf.tools.plot_strain_stress_boundary_v10 import validate_checkpoint_domain_lookups

    start, end = bridge.longitudinal_domain()
    if points < 2 or not np.allclose([start, end], [field.x_start, field.x_end],
                                     atol=1e-12, rtol=0):
        raise ValueError("Invalid sample count or checkpoint/model longitudinal mismatch")
    xs = np.linspace(start, end, points)
    lookups = validate_checkpoint_domain_lookups(field, bridge.field, xs)
    integrator = FixedGaussPolygonIntegrator(gauss_order)
    provider = bridge.constitutive_provider
    rows = []
    for x in map(float, xs):
        area = integrated_u = axial_force = 0.0
        for domain in bridge.section_provider.domains(x):
            pi = int(domain.domain_id)
            ys, zs, ws = integrator.quadrature_points(domain)
            lookup = lookups[x]
            for y, z, w in zip(ys, zs, ws):
                y, z, w = float(y), float(z), float(w)
                u = field(x, y, z)
                eps = (field.strain(x, y, z) if lookup is None else
                       field.strain(x, y, z, domain_index=lookup[pi]))
                C = provider.matrix(x=x, domain_id=pi, y=y, z=z)
                sigma = (C @ eps)[0]
                if not np.isfinite([u[0], sigma, w]).all() or w <= 0:
                    raise ValueError(f"Invalid sectional quadrature value at x={x:g}")
                area += w
                integrated_u += w*u[0]
                axial_force += w*sigma
        if area <= 0:
            raise ValueError(f"No material area at x={x:g}")
        rows.append(dict(x_m=x, area_m2=area, ux_mean_m=integrated_u/area,
                         ux_center_m=float(field(x, 0.0, 0.0)[0]),
                         sigma_xx_mean_Pa=axial_force/area, axial_resultant_N=axial_force))
    return rows


def add_paper_reference(rows):
    # Independent reference, exact square area and paper E(x) law.
    if not np.allclose([rows[0]["x_m"], rows[-1]["x_m"]], [0.0, 0.1],
                       rtol=0, atol=1e-12):
        raise ValueError("Murín Case 1 reference requires x in [0,0.1] m")
    def area(x):
        return (0.01-0.05*x)**2
    def E(x):
        return 4.8e11-4.11e12*x
    for row in rows:
        x = row["x_m"]
        if not np.isclose(row["area_m2"], area(x), rtol=1e-10, atol=0):
            raise ValueError(f"Model area does not match the paper at x={x:g}")
        row["ux_beam_reference_m"] = quad(lambda t:100/(E(t)*area(t)), 0, x,
                                         epsabs=1e-16, epsrel=1e-10)[0]
        row["sigma_xx_beam_reference_Pa"] = 100/area(x)


def save_outputs(rows, out):
    out.mkdir(parents=True, exist_ok=True)
    with (out/"axial_section_average.csv").open("w", newline="") as f:
        writer=csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    def series(key):
        return np.array([r[key] for r in rows])

    x=series("x_m")
    for computed, reference, name, ylabel, scale in (
        ("ux_mean_m", "ux_beam_reference_m", "fig8a_mean_ux.png", "Axial displacement [m]", 1.0),
        ("sigma_xx_mean_Pa", "sigma_xx_beam_reference_Pa", "fig9_mean_sigma_xx.png", "Normal stress [Pa]", 1.0),
    ):
        fig, ax=plt.subplots(figsize=(7,4.2), constrained_layout=True)
        ax.plot(x, series(computed)*scale, label="CSF-CUF, section mean")
        ax.plot(x, series(reference)*scale, "--", label="Murín, analytical beam reference")
        if computed=="sigma_xx_mean_Pa":
            ax.scatter([0.05,0.08], [1.77e6,2.79e6], color="tab:red", zorder=3,
                       label="ANSYS, published values")
        ax.set_xlabel("x [m]")
        ax.set_ylabel(ylabel)
        ax.grid(True, alpha=0.25)
        ax.legend()
        fig.savefig(out/name, dpi=300)
        plt.close(fig)


def main():
    from csf.cuf.csf_bridge import CSFCUFModelBridge
    from csf.cuf.solver.compiled_field import CompiledDisplacementField
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", default=Path("models/geometry.yaml"), type=Path)
    parser.add_argument("--checkpoint", default=Path("output/axial/axial_eq1.cuf.npz"), type=Path)
    parser.add_argument("--output-dir", default=Path("output/axial/section_average"), type=Path)
    parser.add_argument("--points", default=201, type=int)
    parser.add_argument("--gauss-order", default=3, type=int)
    args=parser.parse_args()
    field=CompiledDisplacementField.load(args.checkpoint)
    bridge=CSFCUFModelBridge.from_yaml(args.model)
    rows=sample_sections(field, bridge, points=args.points, gauss_order=args.gauss_order)
    add_paper_reference(rows)
    save_outputs(rows, args.output_dir)
    print("x [m]     mean ux [mm]    mean stress [MPa]    axial resultant [N]")
    for station in (0.0,0.05,0.08,0.1):
        row=min(rows,key=lambda a:abs(a["x_m"]-station))
        print(f'{row["x_m"]:7.4f}  {row["ux_mean_m"]*1000:14.9f}  '
              f'{row["sigma_xx_mean_Pa"]/1e6:17.9f}  {row["axial_resultant_N"]:18.9f}')
    print(f"Outputs: {args.output_dir}")


if __name__=="__main__":
    main()
