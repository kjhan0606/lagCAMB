"""Measure cancellation in the original BIMOND lapse-constraint expression."""

import mpmath as mp

from camb.bimond import interaction_function

with mp.workdps(100):
    failed = 0
    for z in (1e12, -1e12, 1e24, -1e24, 1e40, -1e40):
        x = abs(mp.mpf(z))
        y = mp.sqrt(x)
        root = mp.sqrt(1 + 4 / y)
        primitive = y * (root + 2 / (root + 1)) - 4 * mp.asinh(mp.sqrt(y) / 2)
        reference = float(mp.sign(z) * (4 * y / (root + 1) - primitive))
        m, derivative, _ = interaction_function(z)
        original = 2 * z * derivative - m
        relative = abs(original - reference) / abs(reference)
        print(f"Z={z:.0e} original={original:.16e} reference={reference:.16e} relerr={relative:.3e}")
        failed += relative > 1e-6
    if not failed:
        raise AssertionError("Original lapse-constraint cancellation was not reproduced")
    print(f"Reproduced loss of precision at {failed} signed inputs")
