"""Cross-check paired estimates and confidence limits using a second calculation."""

import math
import csv
from collections import defaultdict
import numpy as np
from scipy.stats import t, false_discovery_control
from estimates import data, records
from fetch import WORK
from rosters import report


def assert_interval(xs, est):
    x = np.array(xs, dtype=float)
    se = np.std(x, ddof=1) / math.sqrt(len(x))
    lo, hi = t.interval(est["level"] / 100, len(x) - 1, loc=x.mean(), scale=se)
    assert est["n"] == len(x) and est["positive"] == int((x > 0).sum())
    np.testing.assert_allclose(
        [x.mean(), lo, hi],
        [est[k] for k in ("mean", "low", "high")],
        rtol=2e-8,
        atol=1e-10,
    )


def direct(stage):
    # Use report headers and text labels, independently of the fitting column index.
    ix, jx = ("489", "490") if stage == "confirmatory" else ("563", "564")
    decoded = {}
    for n in (ix, jx):
        with (WORK / report(n)["name"]).open() as f:
            h = f.readline().rstrip().split("\t")
            (target,) = [
                l.rstrip("\r\n").split("\t")
                for l in f
                if (
                    l.startswith("DYNC1LI2\t")
                    if n == ix
                    else "\tDYNC1LI2\t" in l and "DFQDYMEPEEGCQGsPQR" in l
                )
            ]
        decoded[n] = [
            (name, float(x) if x else None)
            for name, x in zip(h, target, strict=True)
            if "Log" in name and ("Unshared" in name) == (n == ix)
        ]

    def measure(n, sample, b):
        if ix == "489":
            refs = list(dict.fromkeys(k.split("/")[-1] for k, v in decoded[n]))
            (v,) = [
                x
                for h, x in decoded[n]
                if h.split("/")[-1] == refs[b - 26]
                and h.split("/")[-2].split()[-1].split(".")[0] == sample
            ]
        else:
            (v,) = [x for h, x in decoded[n] if h.split(":")[0] == sample]
        return v

    result = {}
    for row in data(stage + "-roster.json"):
        values = [
            measure(n, row[k], row["plex"])
            for k in ("tumor", "normal")
            for n in (jx, ix)
        ]
        if None not in values:
            a, b, c, d = values
            result[row["donor"]] = (a - b) - (c - d)
    return result


def independently_center(stage, evidence, restricted=False):
    """Rebuild the B-set channel medians from text headers and scalar observations."""
    from collections import Counter
    import re
    from statistics import median

    rows = data(stage + "-roster.json")
    if restricted:
        rows = [r for r in rows if r["qualified"]]
    specs = ("489", "490") if stage == "confirmatory" else ("563", "564")

    def assay(n, protein):
        with (WORK / report(n)["name"]).open(
            encoding="utf-8-sig", newline=""
        ) as handle:
            src = csv.reader(handle, delimiter="\t")
            h = next(src)
            cols = [
                i
                for i, k in enumerate(h)
                if "Log" in k and ("Unshared" in k) == protein
            ]
            if n.startswith("4"):
                refs = list(dict.fromkeys(h[i].split("/")[-1] for i in cols))
                names = {
                    (
                        h[i].split("/")[-2].split()[-1].split(".")[0],
                        refs.index(h[i].split("/")[-1]) + 26,
                    ): i
                    for i in cols
                }
                locate = lambda r, key: names[r[key], r["plex"]]
            else:
                names = {h[i].split(":")[0]: i for i in cols}
                locate = lambda r, key: names[r[key]]
            jj = [locate(r, key) for r in rows for key in ("tumor", "normal")]
            assert len(set(jj)) == len(jj)
            count = Counter()
            features = {}
            for x in src:
                if x[h.index("Organism")] != "Homo sapiens" or not re.fullmatch(
                    r"[A-Za-z0-9][A-Za-z0-9.-]*", x[h.index("Gene")]
                ):
                    continue
                key = x[h.index("Gene" if protein else "Phosphosite")]
                count[key] += 1
                if not protein:
                    m = re.fullmatch(r"(?:(?:X|N)P_|ENSP)\d+\.\d+:([sty])\d+", key)
                    if not m or not any(
                        re.fullmatch("[A-Z]*" + m[1] + "[A-Z]*", p)
                        for p in x[h.index("Peptide")].split(";")
                    ):
                        continue
                v = [
                    float(x[j]) if x[j] not in {"", "NA", "NaN", "N/A"} else None
                    for j in jj
                ]
                if (len(v) - v.count(None)) * 5 >= 4 * len(jj):
                    features[key] = v
        panel = [v for k, v in features.items() if count[k] == 1]
        ref = evidence["centering"]["recentered" if restricted else stage]
        assert len(panel) == ref["protein" if protein else "site"]
        centers = [median(x for x in col if x is not None) for col in zip(*panel)]
        return {
            r["donor"]: centers[2 * i] - centers[2 * i + 1] for i, r in enumerate(rows)
        }

    parent = assay(specs[0], True)
    site = assay(specs[1], False)
    raw = direct(stage)
    for key in (
        ["recentered"]
        if restricted
        else (["icpc_b", "qualified"] if stage == "icpc_b" else [stage])
    ):
        use = [
            r
            for r in rows
            if r["donor"] in raw and (key != "qualified" or r["qualified"])
        ]
        for k in ("adjusted", "centered"):
            groups = defaultdict(list)
            for r in use:
                d = r["donor"]
                groups[r["plex"]].append(
                    raw[d] if k == "adjusted" else raw[d] + parent[d] - site[d]
                )
            check = evidence["cohorts"][key]
            assert_interval([x for xs in groups.values() for x in xs], check[k])
            assert_interval([np.mean(xs) for xs in groups.values()], check[k + "Plex"])


def verify_reference(ref):
    """Read report labels by name. Verify the acquisition-averaged difference."""
    averages = {}
    for tag, n in [("parent", "154"), ("site", "155")]:
        with (WORK / report(n)["name"]).open(encoding="utf-8-sig", newline="") as f:
            rows = csv.DictReader(f, delimiter="\t")
            (target,) = [
                row
                for row in rows
                if row["Gene"] == "DYNC1LI2"
                and (tag == "parent" or "DFQDYMEPEEGCQGsPQR" in row["Peptide"])
            ]
        prefix = "Unshared " if tag == "parent" else ""

        def ratio(j):
            return float(target[f"{prefix}Log P93.{j}/P94.{j}"])

        points = [
            0.5 * (ratio(j + 2) + ratio(j + 4)) - ratio(j + 3) for j in range(0, 20, 5)
        ]
        np.testing.assert_allclose(points, ref[tag], rtol=1e-8)
        averages[tag] = np.mean(points)
    assert math.isclose(
        averages["site"] - averages["parent"], ref["difference"], abs_tol=1e-8
    )


def verify_calculations(evidence):
    rows = records("discovery/coverage-eligible.tsv")
    expect = false_discovery_control([float(r["p_magnitude"]) for r in rows])
    np.testing.assert_allclose(
        expect, [float(r["q"]) for r in rows], rtol=1e-10, atol=1e-40
    )
    assert len(rows) == 7178 and sum(expect <= 0.05) == 5081
    assert (
        sum(q <= 0.05 and d["consistency_gate"] == "1" for q, d in zip(expect, rows))
        == 1207
    )
    values = [
        float(r["site_log2_difference"]) - float(r["parent_log2_difference"])
        for r in records("discovery/shortlist-pair-values.tsv")
        if r["gene"] == "DYNC1LI2" and r["site"] == "S155"
    ]
    assert_interval(values, evidence["cohorts"]["discovery"]["adjusted"])
    diffs = defaultdict(lambda: defaultdict(list))
    for r in records("taiwan/donor-source-ratios.tsv"):
        if r["tumor_value"] and r["normal_value"]:
            diffs[r["case_id"]][r["assay"]].append(
                float(r["tumor_value"]) - float(r["normal_value"])
            )
    values = [np.mean(d["phospho"]) - np.mean(d["proteome"]) for d in diffs.values()]
    assert_interval(values, evidence["cohorts"]["taiwan"]["adjusted"])
    for stage in ("confirmatory", "icpc_b"):
        d = direct(stage)
        assert_interval(list(d.values()), evidence["cohorts"][stage]["adjusted"])
        for row in data(stage + "-rows.json"):
            assert math.isclose(row["adjusted"], d[row["donor"]], abs_tol=1e-10)
    selected = {x["donor"] for x in data("icpc_b-roster.json") if x["qualified"]}
    assert_interval(
        [v for k, v in d.items() if k in selected],
        evidence["cohorts"]["qualified"]["adjusted"],
    )
    for stage in ("confirmatory", "icpc_b"):
        independently_center(stage, evidence)
    independently_center("icpc_b", evidence, restricted=True)
    r = evidence["reference"]
    verify_reference(r)
    assert math.isclose(np.mean(r["ordinal"]), r["difference"], abs_tol=1e-8)
    print(
        "Verified discovery FDR, paired estimates, intervals, signs, centering, plex weighting, status restriction and reference contrast."
    )


if __name__ == "__main__":
    verify_calculations(data("evidence.json"))
