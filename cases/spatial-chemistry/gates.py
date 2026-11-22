#!/usr/bin/env python3
"""driver for the spatial chemistry gates, matching the case_gates.sh contract.

run from the repository root:

    python3 cases/spatial-chemistry/gates.py

the suite is three gates that share one lane: the scheme-width spatial
composition seam, the finite-rate spatial reaction pass, and the
per-cell reaction-set selection. each gate is its own script writing
its own artifact, so this driver runs them in order and reports a single
verdict to the case gate loop.
"""

import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]

GATES = [
    ("spatial-chemistry", "seam_gate.py"),
    ("spatial-reaction", "reaction_gate.py"),
    ("spatial-selection", "selection_gate.py"),
]


def main():
    for tag, script in GATES:
        run = subprocess.run(
            [sys.executable, str(HERE / script)],
            cwd=ROOT,
            capture_output=True,
            text=True,
        )
        if run.returncode != 0:
            print(f"FAIL {tag}")
            print(run.stdout)
            print(run.stderr, file=sys.stderr)
            return 1
    for tag, _ in GATES:
        print(f"PASS {tag}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
