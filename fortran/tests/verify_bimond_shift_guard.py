"""Check scalar-history rejection on the archived pole-bearing background."""

import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory, HistoryDomainError, ScalarHistory
from verify_bimond_evolving_dust import END, K, make_action, reduction, validate_corrections

with mp.workdps(80):
    case = json.loads(Path("case_01.json").read_text())
    action = make_action("scalar", include_matter=True)
    validate_corrections(action)
    system, algebraic = reduction(action, trace=True)
    assert algebraic
    background = BackgroundHistory(
        system,
        case["parameters"],
        k=K,
        end_time=END,
        dps=80,
        degree=32,
        background_tolerance="1e-52",
        on_shell_tolerance="1e-30",
        max_condition="1e40",
    )
    start = background.operator(0).blocks["Ay"][0, 0]
    end = background.operator(background.end_time).blocks["Ay"][0, 0]
    assert start < 0 < end
    try:
        ScalarHistory(background, steps=1, stages=2)
    except HistoryDomainError as error:
        assert "Shift determinant changes sign" in str(error)
    else:
        raise AssertionError("Scalar history crossed the known shift pole")
    Path("guard.json").write_text(
        json.dumps(
            {
                "candidate": 1,
                "k": K,
                "end": END,
                "initial_shift": mp.nstr(start, 40),
                "final_shift": mp.nstr(end, 40),
                "sampled_crossing_rejected": True,
                "limitation": "Sign sampling cannot exclude all singularities between samples.",
            },
            indent=2,
        )
        + "\n"
    )
