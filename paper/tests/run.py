"""Run every finite check and both exploratory probes. No third-party modules."""
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def report(name):
    data = subprocess.check_output([sys.executable, "-B", name], cwd=HERE)
    return json.loads(data)


def check(name, expected, field=None):
    result = report(name)
    if field:
        result = result[field]
    target = json.loads((HERE / expected).read_text(encoding="utf-8"))
    if result != target:
        raise AssertionError(f"{name} differs from {expected}. Observed {result!r}")
    print("PASS", name, flush=True)


def main():
    if not __debug__ or sys.flags.optimize:
        raise RuntimeError("Run without -O and unset PYTHONOPTIMIZE")
    if sys.version_info < (3, 10):
        raise RuntimeError("Python 3.10 or later is required")
    check("check_differencing.py", "differencing.json")
    check("check_linear_filter.py", "filter.json", "checks")
    check("check_simple.py", "validation.json")
    check("earlier/check_halving.py", "earlier/halving.json")
    check("earlier/check_residue_rows.py", "earlier/residue.json")
    for name, count in [("overlap_probe.py", 15), ("persistent_overlap_probe.py", 6)]:
        rows = report(name)
        assert len(rows) == count
        for row in rows:
            assert 0 < row["best_support"] <= row["n"]
            assert row["history"]
        print("PASS", name, count, "exploratory runs", flush=True)


if __name__ == "__main__":
    main()
