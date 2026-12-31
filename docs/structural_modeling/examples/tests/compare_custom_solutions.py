"""Compare the numerical field arrays of the two custom tutorial results."""
from pathlib import Path
import numpy as np


def main():
    directory = Path(__file__).resolve().parents[1] / "results"
    paths = [
        directory / route / f"square_axial_{route}_eq1.cuf.npz"
        for route in ("split", "combined")
    ]
    with np.load(paths[0], allow_pickle=False) as left,          np.load(paths[1], allow_pickle=False) as right:
        if set(left.files) != set(right.files):
            raise AssertionError("Saved field array names differ")
        identical = True
        for key in left.files:
            a = left[key]
            b = right[key]
            if a.shape != b.shape:
                raise AssertionError(f"Different shape for {key}")
            if not (np.isfinite(a).all() and np.isfinite(b).all()):
                raise AssertionError(f"Nonfinite numerical values in {key}")
            same = np.array_equal(a, b)
            identical &= same
            maximum = float(np.max(np.abs(a-b))) if a.size else 0.0
            print(f"{key}: exact={same}, maximum absolute difference={maximum:.6e}")
            np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-14)
        print(f"All numerical arrays passed; exactly identical={identical}")


if __name__ == "__main__":
    main()
