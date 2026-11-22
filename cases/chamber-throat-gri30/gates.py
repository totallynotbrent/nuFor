#!/usr/bin/env python3
"""gate the chamber-throat-gri30 GRI-Mech chamber case.

run from the repository root:

    python3 cases/chamber-throat-gri30/gates.py

this gate reads the committed run record and checks the evidence the
gri-mech lane adds to rung 8a: the 53-species mechanism reacts in the
marched duct rather than holding its initial composition. methane is
consumed across the chamber, water and carbon dioxide appear, and the
feed fraction is transported in from the injector.

scope note. the gri30 duct has no converged field: the committed vtk is
an early two-step snapshot and the run record describes a separate
short march whose field was not kept. the thrust statement and the cea
chamber agreement for rung 8a are therefore gated by the li2004
chamber-throat lane (cases/chamber-throat/gates.py) and by the three
combustion_cea_gates unit tests, not by this case. this gate asserts
only the species-transport evidence the record actually carries.
"""

import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
RECORDED = pathlib.Path("cases/chamber-throat-gri30/recorded-run.json")
FEED_CH4 = 0.05518752254387764


def main():
    path = ROOT / RECORDED
    if not path.exists():
        print("SKIP chamber-throat-gri30: no run record in repository")
        return 0

    rec = json.loads(path.read_text())
    obs = rec.get("observed_mass_fractions", {})
    ch4 = obs.get("y_CH4", {})
    h2o = obs.get("y_H2O", {})
    co2 = obs.get("y_CO2", {})

    checks = {}
    failures = []

    def check(name, ok, detail):
        checks[name] = bool(ok)
        if not ok:
            failures.append(f"{name}: {detail}")

    check("mechanism_is_gri30", rec.get("mechanism") == "gri30",
          f"mechanism={rec.get('mechanism')}")
    check("full_mechanism_written", rec.get("species_written") == 53,
          f"species_written={rec.get('species_written')}")
    check("march_advanced", rec.get("steps", 0) > 0,
          f"steps={rec.get('steps')}")

    # methane is consumed: the smallest value seen anywhere falls far
    # below the injector feed fraction.
    check("methane_consumed", ch4.get("min_seen", 1.0) < 0.5 * FEED_CH4,
          f"ch4 min_seen={ch4.get('min_seen')}")
    # the feed fraction itself is transported in from the injector.
    check("methane_feed_transported",
          abs(ch4.get("max_seen", 0.0) - FEED_CH4) < 1.0e-4,
          f"ch4 max_seen={ch4.get('max_seen')} feed={FEED_CH4}")
    # products of methane combustion appear.
    check("water_appears", h2o.get("max_seen", 0.0) > 0.0,
          f"h2o max_seen={h2o.get('max_seen')}")
    check("carbon_dioxide_appears", co2.get("max_seen", 0.0) > 0.0,
          f"co2 max_seen={co2.get('max_seen')}")

    artifact = {
        "tag": "chamber-throat-gri30",
        "measured": {
            "mechanism": rec.get("mechanism"),
            "species_written": rec.get("species_written"),
            "steps": rec.get("steps"),
            "ch4_min_seen": ch4.get("min_seen"),
            "ch4_max_seen": ch4.get("max_seen"),
            "h2o_max_seen": h2o.get("max_seen"),
            "co2_max_seen": co2.get("max_seen"),
        },
        "checks": checks,
        "passed": all(checks.values()) and not failures,
    }
    print(json.dumps(artifact, indent=2))
    if failures:
        print("failures:", failures, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
