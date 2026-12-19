"""Separate a singular shift elimination from a zero of the coupled scalar matrix."""

import json
from pathlib import Path

import mpmath as mp
from bimond_evolving_resume import validate
from verify_bimond_evolving_dust import (
    END,
    BackgroundHistory,
    K,
    make_action,
    reduction,
    serialized,
    validate_corrections,
)


def sample(bg, fraction):
    op = bg.operator(bg.end_time * fraction)
    ay, coupling, kd = (op.blocks[key] for key in ("Ay", "C", "Kd"))
    assert (ay.rows, ay.cols, kd.rows, kd.cols, coupling.rows, coupling.cols) == (1, 1, 7, 7, 7, 1)
    joint = mp.matrix(8)
    joint[:7, :7] = kd
    joint[:7, 7:8] = coupling
    joint[7:8, :7] = coupling.T
    joint[7, 7] = ay[0, 0]
    assert mp.norm(joint - joint.T) < mp.mpf("1e-30") * mp.norm(joint)
    reduced = mp.eigsy(op.kinetic, eigvals_only=True)
    coupled = mp.eigsy(joint, eigvals_only=True)
    negatives = sum(x < 0 for x in reduced)
    count = sum(x < 0 for x in coupled)
    assert count == negatives + int(ay[0, 0] < 0)
    det_joint = mp.det(joint)
    det_k = mp.det(op.kinetic)
    error = abs(det_k * ay[0, 0] / det_joint - 1)
    assert error < mp.mpf("1e-30")
    print(mp.nstr(fraction, 13), mp.nstr(ay[0, 0], 10), mp.nstr(det_joint, 10), negatives, flush=True)
    return dict(
        fraction=fraction,
        time=bg.end_time * fraction,
        shift=ay[0, 0],
        shift_rate=op.derivatives["Ay"][0, 0],
        coupling_norm=mp.norm(coupling),
        joint_det=det_joint,
        reduced_det=det_k,
        reduced_negative=negatives,
        joint_negative=count,
        min_reduced=min(reduced),
        max_reduced=max(reduced),
        closest_joint=min(coupled, key=abs),
        determinant_error=error,
        diagnostics=op.diagnostics,
    )


def run():
    source = json.loads(Path("case_01.json").read_text())
    rows = [r for r in json.loads(Path("fixed_jet.json").read_text()) if r["status"] == "candidate"]
    validate(1, rows[1], source)
    action = make_action("scalar", include_matter=True)
    validate_corrections(action)
    system, algebraic = reduction(action, trace=True)
    assert algebraic
    bg = BackgroundHistory(
        system,
        source["parameters"],
        k=K,
        end_time=END,
        dps=80,
        degree=32,
        background_tolerance="1e-52",
        on_shell_tolerance="1e-30",
        max_condition="1e40",
    )
    grid = [sample(bg, mp.mpf(i) / 16) for i in range(17)]
    assert grid[0]["reduced_negative"] == 0 and grid[-1]["reduced_negative"] > 0
    assert abs(grid[-1]["min_reduced"] / mp.mpf(source["min_kinetic_final"]) - 1) < mp.mpf("1e-20")
    brackets = []
    for key in ("shift", "joint_det"):
        for left, right in zip(grid, grid[1:]):
            if left[key] * right[key] >= 0:
                continue
            for _ in range(24):
                mid = sample(bg, (left["fraction"] + right["fraction"]) / 2)
                if left[key] * mid[key] < 0:
                    right = mid
                else:
                    left = mid
            assert left[key] * right[key] < 0
            assert right["fraction"] - left["fraction"] == mp.mpf(2) ** -28
            brackets.append(dict(quantity=key, left=left, right=right))
    assert brackets
    report = dict(
        candidate=1,
        k=K,
        end=END,
        samples=grid,
        brackets=brackets,
        constraint=bg.maximum_constraint,
        tadpole=bg.maximum_tadpole,
    )
    Path("crossing.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")


if __name__ == "__main__":
    with mp.workdps(80):
        run()
