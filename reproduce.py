"""Rebuild catalog results from PDC tables. No private workspace or credentials needed."""

import json
from fetch import BASE, WORK, save, fetch
from rosters import PROGRAMS, generate
from analysis import discovery, taiwan, followup
from estimates import assemble
from sequences import verify
from verify_results import verify_calculations


def main():
    if not __debug__:
        raise RuntimeError("Run Python without -O to keep validation enabled")
    fetch()
    verify()
    rosters = generate()
    # Verify that record identity and eligibility match before scoring.
    from fetch import digest

    keys = json.loads((BASE / "roster-hashes.json").read_text())
    for name in PROGRAMS:
        assert digest(WORK / (name + "-roster.json")) == keys[name], (
            name + " sample roster changed"
        )
    print("Replaying discovery screen and Taiwan validation", flush=True)
    discovery.main()
    taiwan.main()
    counts = {}
    for name in ("confirmatory", "icpc_b"):
        print("Calculating", name, flush=True)
        _, counts[name] = followup.additional(name, rosters[name])
    save(WORK / "centers.json", counts)
    qualified = [r for r in rosters["icpc_b"] if r["qualified"]]
    _, restricted = followup.additional("icpc_b", qualified, "restricted")
    save(WORK / "restricted-centers.json", restricted)
    actual = assemble()
    verify_calculations(actual)
    expected = json.loads((BASE / "docs/evidence.json").read_text())
    if expected != actual:
        raise ValueError(
            "Computed aggregate differs from the published receipt. Inspect work/evidence.json."
        )
    print("All release checks passed. See work/evidence.json.")


if __name__ == "__main__":
    main()
