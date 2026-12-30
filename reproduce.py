"""Rebuild the published study from public PDC reports and sequence references."""

import argparse
import sys
from progress import Progress, terminal
import receipt


STAGES = [
    ("Preparing computing environment", "Computing environment prepared", 3),
    ("Retrieving and verifying PDC reports", "PDC reports verified", 46),
    ("Checking sequences and identities", "Reference sequences and sample identities verified", 6),
    ("Processing measurements", "Measurements processed", 32),
    ("Statistical analysis", "Statistical analysis complete", 6),
    ("Verifying published results", "Published results verified", 5),
    ("Generating figures and report", "Figures and report generated", 2),
]


def reproduce(progress):
    from fetch import BASE, WORK, digest, save, fetch
    from rosters import PROGRAMS, generate
    from analysis import discovery, taiwan, followup
    from estimates import assemble
    from sequences import verify
    from verify_results import verify_calculations
    from build_page import main as report

    progress.advance()
    fetch(progress)
    expected = receipt.load(BASE / "docs/evidence.json")
    receipt.compare(verify(), expected["sequences"], "sequences")
    rosters = generate()
    keys = receipt.load(BASE / "roster-hashes.json")
    for name in PROGRAMS:
        if digest(WORK / (name + "-roster.json")) != keys[name]:
            raise ValueError(name + " sample roster changed")
    progress.advance(f"{len(rosters)} sample sets")
    discovery.main()
    progress.update(0.4, "CPTAC-A site screen")
    taiwan.main()
    progress.update(0.6, "ICPC-A validation")
    counts = {}
    for j, name in enumerate(("confirmatory", "icpc_b")):
        _, counts[name] = followup.additional(name, rosters[name])
        progress.update(0.75 + j * 0.15, f"{j + 1}/2 follow-up sets")
    save(WORK / "centers.json", counts)
    qualified = [r for r in rosters["icpc_b"] if r["qualified"]]
    _, restricted = followup.additional("icpc_b", qualified, "restricted")
    save(WORK / "restricted-centers.json", restricted)
    progress.advance(f"{len(qualified)} qualified ICPC-B pairs in sensitivity check")
    actual = assemble()
    verify_calculations(actual)
    progress.advance()
    matched = receipt.compare(actual, expected)
    progress.advance(f"{matched} fields")
    report(WORK, actual)
    samples = " / ".join(str(actual["cohorts"][name]["adjusted"]["n"]) for name in
                         ("discovery", "taiwan", "confirmatory", "icpc_b"))
    receipt.finish(progress, WORK, "Processed-data reproduction", "NCI PDC, RefSeq and Ensembl",
                   samples + " complete pairs (CPTAC-A / ICPC-A / CPTAC-B / ICPC-B)", matched)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plain", action="store_true", help="Print a log instead of a live dashboard.")
    args = parser.parse_args()
    with terminal(sys.stdout) as live:
        progress = Progress(STAGES, live and not args.plain)
        try:
            progress.start()
            if not __debug__:
                raise RuntimeError("Run without -O to keep validation enabled")
            reproduce(progress)
        except KeyboardInterrupt:
            progress.fail(interrupted=True)
            raise SystemExit(130) from None
        except Exception:
            progress.fail()
            raise


if __name__ == "__main__":
    main()
