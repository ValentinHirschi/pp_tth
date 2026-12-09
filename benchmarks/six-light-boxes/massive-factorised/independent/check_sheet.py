"""Check the production logarithm at the cut and infinitesimally below it."""

import cmath
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from moments import physical_log


def run():
    inputs = np.array(
        [
            complex(-2.0, +0.0),
            complex(-2.0, -0.0),
            complex(2.0, +0.0),
            complex(2.0, -0.0),
            complex(-2.0, -1e-10),
            complex(2.0, -1e-10),
            complex(-2.0, 1e-16),
        ]
    )
    got = physical_log(inputs)
    expected = (
        [complex(math.log(2.0), -math.pi)] * 2
        + [complex(math.log(2.0), -0.0)] * 2
        + [cmath.log(complex(inputs[4])), cmath.log(complex(inputs[5])), complex(math.log(2.0), -math.pi)]
    )
    if not all(abs(a - b) < 4e-15 for a, b in zip(got, expected, strict=True)) or not all(
        np.signbit(got.imag)
    ):
        raise ValueError("The lower-side logarithm must preserve the -i0 sign")
    if cmath.log(complex(-2.0, 0.0)).imag - got[0].imag != 2 * math.pi:
        raise ValueError("Upper-side branch reversal went undetected")
    return {
        "negative_real_from_both_zero_signs_imag": got.imag[:2].tolist(),
        "cut_side_difference": 2 * math.pi,
        "cases_checked": len(inputs),
        "positive_roundoff_clipped_after_contour_guard": float(got[-1].imag),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
