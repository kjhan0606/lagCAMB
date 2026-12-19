"""Reintegrate the background independently of scalar time stepping and sample scalar kinetic inertia."""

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


def run(system, index, row):
    source = json.loads(Path(f"case_{index:02d}.json").read_text())
    validate(index, row, source)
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
    samples = []
    for i in range(17):
        time = bg.end_time * i / 16
        state = bg.state(time)
        op = bg.operator(time)
        values = mp.eigsy(op.kinetic, eigvals_only=True)
        assert len(values) == 7 and all(mp.isfinite(x) for x in values)
        relative = mp.norm(op.kinetic - op.kinetic.T) / mp.norm(op.kinetic)
        assert relative < mp.mpf("1e-30")
        sample = dict(
            time=time,
            minimum=min(values),
            negative=sum(x < 0 for x in values),
            eigenvalues=list(values),
            conditions=bg.maximum_conditions.copy(),
            symmetry_error=relative,
            background=list(state),
        )
        print(index, i, mp.nstr(min(values), 10), sample["negative"], flush=True)
        samples.append(sample)
    assert samples[0]["minimum"] > 0
    delta = max(abs(a - mp.mpf(b)) for a, b in zip(state, source["final_background"], strict=True))
    kinetic_change = abs(samples[-1]["minimum"] / mp.mpf(source["min_kinetic_final"]) - 1)
    assert delta < mp.mpf("1e-28") and kinetic_change < mp.mpf("1e-20")
    result = dict(
        candidate=index,
        k=K,
        samples=samples,
        state_change=delta,
        kinetic_change=kinetic_change,
        constraint=bg.maximum_constraint,
        tadpole=bg.maximum_tadpole,
        evaluations=bg.background_evaluations,
    )
    Path(f"path_{index:02d}.json").write_text(json.dumps(serialized(result, 45), indent=2) + "\n")


with mp.workdps(80):
    rows = [r for r in json.loads(Path("fixed_jet.json").read_text()) if r["status"] == "candidate"]
    action = make_action("scalar", include_matter=True)
    validate_corrections(action)
    system, algebraic = reduction(action, trace=True)
    assert algebraic
    for index in (0, 1):
        run(system, index, rows[index])
