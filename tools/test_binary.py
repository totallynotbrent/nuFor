#!/usr/bin/env python3
"""print the path of a cargo integration-test binary.

cargo 1.100 moved integration-test executables out of target/debug/deps
and into target/debug/build/<package>/<hash>/out, so a shell glob over
the old directory finds nothing on a newer runner even though cargo just
ran the test. cargo reports the executable path in its json output on
every version, so ask cargo where the file is instead of guessing.

a test target can live in any workspace package, so the locator asks
cargo for the whole workspace and picks the one whose name matches.

usage: test_binary.py <test-target>

prints the absolute path on stdout, or exits 1 with the cargo error on
stderr.
"""

from __future__ import annotations

import json
import subprocess
import sys


def find_executable(target: str) -> str | None:
    """ask cargo for the built test binary and return its path."""
    cmd = [
        "cargo",
        "test",
        "--no-run",
        "--message-format=json",
        "--workspace",
        "--test",
        target,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    path: str | None = None
    for line in proc.stdout.splitlines():
        try:
            msg = json.loads(line)
        except json.JSONDecodeError:
            continue
        if msg.get("reason") != "compiler-artifact":
            continue
        artifact = msg.get("target", {})
        if artifact.get("name") != target:
            continue
        executable = msg.get("executable")
        if executable:
            path = executable
    if path is None:
        sys.stderr.write(proc.stderr)
    return path


def main(argv: list[str]) -> int:
    if len(argv) < 2 or argv[1] in {"-h", "--help"}:
        print("usage: test_binary.py <test-target>", file=sys.stderr)
        return 2
    target = argv[1]
    path = find_executable(target)
    if path is None:
        print(f"no executable found for test target {target}", file=sys.stderr)
        return 1
    print(path)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
