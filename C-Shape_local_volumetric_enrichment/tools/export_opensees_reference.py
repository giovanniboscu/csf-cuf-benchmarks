"""Export Figure 9 reference CSV files from the OpenSees H20 field profile."""

import argparse
import csv
import math
from pathlib import Path

DEFAULT_PROFILE = Path("output/C_contour_graded118_t5_s50_profile.csv")
DEFAULT_OUTPUT = Path("output/opensees_reference")

EXPECTED_HEADER = [
    "x_m", "w_mm", "sigma_left_MPa", "sigma_right_MPa"
]


def export_reference(profile: Path, output: Path) -> None:
    """Preserve the original sample coordinates and numerical text."""

    # Read and validate the entire source before writing either output.
    # Retain the CSV strings so that no rounding or interpolation is introduced.
    with profile.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream)
        if next(reader, None) != EXPECTED_HEADER:
            raise ValueError(f"{profile}: expected header {EXPECTED_HEADER}")

        rows = []
        previous_x = -math.inf

        for line, row in enumerate(reader, start=2):
            if len(row) != 4:
                raise ValueError(f"{profile}:{line}: expected four columns")
            try:
                values = [float(value) for value in row]
            except ValueError as exc:
                raise ValueError(f"{profile}:{line}: invalid number") from exc

            if not all(math.isfinite(value) for value in values):
                raise ValueError(f"{profile}:{line}: non-finite value")

            x = values[0]
            if x <= previous_x:
                raise ValueError(f"{profile}:{line}: x must be strictly increasing")
            previous_x = x
            rows.append(row)

    if len(rows) < 2:
        raise ValueError("The reference profile must contain at least two samples.")

    # This is the one-metre C-section benchmark; verify full-span coverage.
    if not (math.isclose(float(rows[0][0]), 0.0, abs_tol=1e-12)
            and math.isclose(float(rows[-1][0]), 1.0, rel_tol=0.0, abs_tol=1e-12)):
        raise ValueError("Expected complete longitudinal coverage from 0 to 1 m.")

    output.mkdir(parents=True, exist_ok=True)

    # Match the two-column format of the digitized ABAQUS references.
    # For axial stress use the left-hand element trace, as in Figure 9.
    # The right-hand trace remains available in the original four-column CSV.
    for filename, column, header in (
        ("opensees_w.csv", 1, "w_mm"),
        ("opensees_stress.csv", 2, "sigma_MPa"),
    ):
        destination = output / filename
        if destination.resolve() == profile.resolve():
            raise ValueError("The output must not overwrite the source profile.")
        with destination.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["x_m", header])
            writer.writerows((row[0], row[column]) for row in rows)
        print(f"Saved {destination} ({len(rows)} samples)")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", type=Path, nargs="?", default=DEFAULT_PROFILE,
                        help="Four-column OpenSees field profile CSV")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUTPUT,
                        help="Destination directory for the two reference CSVs")
    args = parser.parse_args()
    export_reference(args.profile, args.out)


if __name__ == "__main__":
    main()
