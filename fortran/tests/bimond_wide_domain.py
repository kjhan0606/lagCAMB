"""Compare the compiled interaction with an independent high-precision oracle.

Run on a CPU worker against a frozen lagCAMB build, not on a login node.
This probes numerical range only; it does not test physical viability.
"""

import math

import mpmath as mp
import numpy as np

from camb.bimond import interaction_function


def main():
    checked = 0
    maximum_relative_error = np.zeros(3)
    # Extra precision is necessary because the closed form subtracts two
    # terms that become nearly equal at small |Z|.
    with mp.workdps(500):
        for exponent in range(-240, 309, 3):
            for sign in (-1, 1):
                z = sign * 10.0**exponent
                x = abs(mp.mpf(z))
                y = mp.sqrt(x)
                r = mp.sqrt(1 + 4 / y)
                t = mp.sqrt(y)
                reference = (
                    sign * (y * (r + 2 / (r + 1)) - 4 * mp.asinh(t / 2)),
                    2 / (y * (r + 1)),
                    -sign / (2 * r * y * x),
                )
                actual = interaction_function(z, zmin=1e-250)
                for index, exact in enumerate(reference):
                    expected = float(exact)
                    error = abs(actual[index] - expected)
                    if abs(expected) >= np.finfo(float).tiny:
                        relative = error / abs(expected)
                        maximum_relative_error[index] = max(maximum_relative_error[index], relative)
                        if not math.isfinite(relative) or relative > 2e-11:
                            raise AssertionError((z, index, actual[index], expected, relative))
                    elif error > 2 * np.nextafter(0.0, 1.0):
                        raise AssertionError((z, index, actual[index], expected, error))
                checked += 1
    print(f"PASS: {checked} signed inputs; max normal relative error {maximum_relative_error.tolist()}")


if __name__ == "__main__":
    main()
