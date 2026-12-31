"""Sample the initial physical displacement trace of the square tutorial."""
import argparse
from pathlib import Path

import numpy as np
from csf.cuf.solver.compiled_field import CompiledDisplacementField


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--route", choices=("builtin", "split", "combined"),
                        action="append", help="Repeat to select more than one route")
    parser.add_argument("--tolerance", type=float, default=1e-10,
                        help="Maximum absolute sampled displacement, in metres")
    args = parser.parse_args()
    if not np.isfinite(args.tolerance) or args.tolerance <= 0:
        raise ValueError("A positive finite tolerance is required")
    root = Path(__file__).resolve().parents[1] / "results"
    grid = np.linspace(-0.005, 0.005, 11)
    for route in args.route or ("split", "combined"):
        path = root / route / f"square_axial_{route}_eq1.cuf.npz"
        field = CompiledDisplacementField.load(path)
        # 11 by 11 physical points including the edges of the initial square.
        values = np.array([field(0., float(y), float(z)) for y in grid for z in grid])
        if not np.isfinite(values).all():
            raise AssertionError(f"{route}: nonfinite initial-section field")
        maximum = float(np.max(np.abs(values)))
        print(f"{route}: 121 start points; maximum displacement = {maximum:.12e} m")
        print(f"{route}: tip-centre displacement vector = {field(.1, 0., 0.)} m")
        if maximum > args.tolerance:
            raise AssertionError(f"{route}: sampled clamp trace exceeds tolerance")
    print("All selected sampled initial-section traces passed.")


if __name__ == "__main__":
    main()
