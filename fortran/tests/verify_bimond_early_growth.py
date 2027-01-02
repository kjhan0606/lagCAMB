"""Compare lagCAMB with lagRamses RK4 for arbitrarily normalized linear differences."""

import ctypes as ct
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_dust_growth import RegularMatterMode  # noqa: E402
from bimond_early_growth import early_growth  # noqa: E402
from bimond_shared_dust import SharedDust  # noqa: E402


def propagate(native, model, box, cycles, start, end, initial, segments, steps):
    # Reset the count at each boundary. Linearity leaves W/D unchanged.
    momentum = initial
    gains = []
    a = start
    for j in range(1, segments + 1):
        b = end if j == segments else start * (end / start) ** (j / segments)
        state = (ct.c_double * 4)(0, 0, 1, momentum)
        status = native(
            a,
            b,
            float(model.mass),
            float(model.vacuum),
            box,
            8192,
            (ct.c_int * 3)(cycles, 0, 0),
            steps,
            state,
            (ct.c_double * 6)(),
        )
        if status or not all(map(math.isfinite, state)) or state[2] <= 0 or state[3] <= 0:
            raise ArithmeticError(f"Native failure {status} for {cycles} cycles, segment {j}")
        gains.append(math.log(state[2]))
        momentum = state[3] / state[2]
        a = b
    return math.fsum(gains), momentum


def verify():
    native = ct.CDLL(str(Path("shared.so").resolve())).bimond_shared_mode
    native.argtypes = [ct.c_double] * 5 + [ct.c_int, ct.POINTER(ct.c_int), ct.c_int] + [ct.POINTER(ct.c_double)] * 2
    native.restype = ct.c_int
    box = 25 * 100 / 67.36
    scale = 3 * (67.36 / 299792.458) ** 2
    mass, vacuum = scale * 0.0493017, scale * 0.9506983
    start, end = 0.01, 0.011699877790578905
    rows = []
    for cycles in (1, 8, 64, 512, 2048):
        k = 2 * math.pi * cycles / box
        model = SharedDust(mass, vacuum, k)
        control = SharedDust(mass, 0, k)
        ref = early_growth(model, start, end)
        zero = float(RegularMatterMode.at(control, end).log_gain_from(RegularMatterMode.at(control, start)))
        segments = max(1, math.ceil(ref.log_gain / 100))
        errors = []
        for density in (32, 64):
            steps = math.ceil(density * ref.log_gain / segments)
            gain, ratio = propagate(native, model, box, cycles, start, end, ref.initial_w_over_d, segments, steps)
            errors.append(
                dict(
                    steps=steps * segments,
                    log_error=abs(gain - ref.log_gain),
                    momentum_error=abs(ratio / ref.final_w_over_d - 1),
                )
            )
        if not (
            errors[1]["log_error"] < 1e-8 * ref.log_gain
            and errors[1]["momentum_error"] < 1e-8
            and errors[1]["log_error"] < errors[0]["log_error"] / 5
        ):
            raise AssertionError((cycles, errors))
        rows.append(
            dict(
                cycles=cycles,
                log10_gain=ref.log_gain / math.log(10),
                delta_log10_vs_zero=(ref.log_gain - zero) / math.log(10),
                segments=segments,
                errors=errors,
            )
        )
    return dict(box_mpc=box, mass=mass, vacuum=vacuum, start=start, end=end, rows=rows)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2, allow_nan=False))
