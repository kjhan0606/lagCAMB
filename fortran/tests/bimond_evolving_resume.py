"""Recover complete local BIMOND trajectories after a scheduler time limit."""

import hashlib
import json
import multiprocessing
import sys
from decimal import Decimal
from pathlib import Path

from bimond_evolving_summary import summarize


def validate(i, row, data):
    assert data["candidate"] == i
    p = data["parameters"]
    names = ("trace_curvature", "sq_curvature", "mixed_curvature")
    assert [Decimal(p[key]) for key in names] == list(map(Decimal, row["weights"]))
    assert len(data["final_background"]) == 6
    for key in ("coarse", "fine"):
        assert len(data[key]["state"]) == 14 and len(data[key]["final_rates"]) == 3
    return summarize(data)


def recover(path, i, row):
    if not path.is_file():
        return None
    content = path.read_bytes()
    try:
        data = json.loads(content)
    except json.JSONDecodeError:
        if content.rstrip().endswith(b"}"):
            raise
        return None
    validate(i, row, data)
    return content


def compute(i):
    import verify_bimond_evolving_dust as probe

    print("START", i, flush=True)
    with probe.mp.workdps(90):
        result = probe.run_case(action, system, rows[i], priors[i])
        result.update(candidate=i, k=probe.K, end_time=probe.END)
        data = probe.serialized(result, 45)
        validate(i, rows[i], data)
        temp = Path(f"case_{i:02d}.partial")
        temp.write_text(json.dumps(data, indent=2) + "\n")
        temp.rename(temp.with_suffix(".json"))
    print("DONE", i, flush=True)
    return i


if __name__ == "__main__":
    import verify_bimond_evolving_dust as probe

    rows = [r for r in json.loads(Path("fixed_jet.json").read_text()) if r["status"] == "candidate"]
    priors = json.loads(Path("prior.json").read_text())
    assert len(rows) == len(priors) == 12
    parent = Path(sys.argv[1])
    workers = int(sys.argv[2])
    assert 0 <= workers <= 6
    missing = []
    with Path("reused.sha256").open("x") as manifest:
        for i, row in enumerate(rows):
            name = f"case_{i:02d}.json"
            content = recover(parent / name, i, row)
            if content is None:
                missing.append(i)
            else:
                with open(name, "xb") as f:
                    f.write(content)
                print(hashlib.sha256(content).hexdigest(), name, sep="  ", file=manifest)
    print("MISSING", missing, flush=True)
    if workers == 0:
        assert 0 not in missing
        truncated = Path("truncated.json")
        truncated.write_bytes(Path("case_00.json").read_bytes()[:100])
        assert recover(truncated, 0, rows[0]) is None
        wrong = json.loads(Path("case_00.json").read_text())
        wrong["parameters"]["trace_curvature"] = "123456"
        try:
            validate(0, rows[0], wrong)
        except AssertionError:
            print("REJECTED_WRONG_CURVATURE", flush=True)
        else:
            raise AssertionError("Wrong coefficients were accepted")
    elif missing:
        # Fork after symbolic reduction. Each process has a private precision context.
        with probe.mp.workdps(90):
            action = probe.make_action("scalar", include_matter=True)
            probe.validate_corrections(action)
            system, algebraic = probe.reduction(action, trace=True)
            assert algebraic
            with multiprocessing.get_context("fork").Pool(min(workers, len(missing))) as pool:
                assert sorted(pool.imap_unordered(compute, missing)) == missing
