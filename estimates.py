"""Recalculate summary measures and assemble an aggregate-only, deterministic report."""

from collections import Counter, defaultdict
import csv
import json
import math
import statistics as st
from scipy.stats import t
from fetch import WORK, save
from rosters import PROGRAMS
from analysis.followup import references
import sequences


def data(name):
    return json.loads((WORK / name).read_text())


def records(name):
    with (WORK / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def interval(vals, level):
    n = len(vals)
    if n < 2:
        raise ValueError("Too few independent units")
    mean = st.mean(vals)
    half = float(t.ppf(0.5 + level / 200, n - 1)) * st.stdev(vals) / math.sqrt(n)
    return dict(
        n=n,
        level=level,
        mean=mean,
        low=mean - half,
        high=mean + half,
        positive=sum(v > 0 for v in vals),
    )


def plex_values(rows, key):
    groups = defaultdict(list)
    for r in rows:
        groups[r["plex"]].append(r[key])
    return [st.mean(group) for group in groups.values()]


def summary(rows, roster, level):
    assert len({x["donor"] for x in rows}) == len(rows)
    assert all(
        math.isclose(x["site"] - x["parent"], x["adjusted"], abs_tol=1e-10)
        for x in rows
    )
    omitted = [r for r in roster if r["donor"] not in {v["donor"] for v in rows}]
    complete = {r["plex"] for r in rows}
    assert not complete.intersection(r["plex"] for r in omitted)
    output = {
        k: interval([x[k] for x in rows], level)
        for k in ("site", "parent", "adjusted", "centered")
    }
    for k in ["adjusted", "centered"]:
        output[k + "Plex"] = interval(plex_values(rows, k), level)
    output["eligible"] = len(roster)
    output["missingByPlex"] = sorted(Counter(r["plex"] for r in omitted).values())
    output["assignment"] = dict(
        Counter(r["tChannel"] + "/" + r["nChannel"] for r in rows)
    )
    output["sameSuffix"] = [
        x["adjusted"] for x in rows if x["tChannel"][-1] == x["nChannel"][-1]
    ]
    output["leaveOnePlexOut"] = [
        min(st.mean(x["adjusted"] for x in rows if x["plex"] != b) for b in complete),
        max(st.mean(x["adjusted"] for x in rows if x["plex"] != b) for b in complete),
    ]
    return output


def original(label, roster):
    lookup = {r["donor"]: r for r in roster}
    rows = []
    if label == "discovery":
        for d in records("discovery/shortlist-pair-values.tsv"):
            if d["gene"] != "DYNC1LI2" or d["site"] != "S155":
                continue
            x = lookup[d["case_id"]]
            assert int(d["plex"]) == x["plex"]
            site = float(d["site_log2_difference"])
            parent = float(d["parent_log2_difference"])
            rows.append(
                dict(
                    **x,
                    site=site,
                    parent=parent,
                    adjusted=site - parent,
                    centered=site - parent - float(d["center_adjustment"]),
                )
            )
    else:
        for d in records("taiwan/donor-estimates.tsv"):
            x = lookup[d["case_id"]]
            assert int(d["plex"]) == x["plex"]
            rows.append(
                dict(
                    **x,
                    site=float(d["phosphosite_difference"]),
                    parent=float(d["parent_protein_difference"]),
                    adjusted=float(d["adjusted_difference"]),
                    centered=float(d["centered_adjusted_difference"]),
                )
            )
    return rows


def rounded(obj):
    if isinstance(obj, dict):
        return {k: rounded(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [rounded(v) for v in obj]
    if isinstance(obj, float):
        return float(f"{obj:.9g}")
    return obj


def assemble():
    scan = data("discovery/results.json")
    val = data("taiwan/results.json")
    lead = scan["prior_art_queue"][0]
    assert (lead["gene"], lead["accession"], lead["site"]) == (
        "DYNC1LI2",
        "NP_001310884.1",
        "S155",
    )
    tested = records("discovery/coverage-eligible.tsv")
    screen = {
        k: scan[k]
        for k in (
            "registered_pairs",
            "same_plex_pairs",
            "matched_plexes",
            "tested_sites",
            "passed_q",
            "passed_all",
            "distinct_passing_genes",
        )
    }
    screen.update(
        q=lead["q"],
        positive=sum(float(r["adjusted_mean"]) > 0 for r in tested),
        median=st.median(float(r["adjusted_mean"]) for r in tested),
        medianCentered=st.median(float(r["centered_adjusted_mean"]) for r in tested),
    )
    cohorts = {}
    for name in PROGRAMS:
        roster = data(name + "-roster.json")
        first = name in ("discovery", "taiwan")
        rows = original(name, roster) if first else data(name + "-rows.json")
        cohorts[name] = summary(rows, roster, 95 if first else 97.5)
        cohorts[name]["selection"] = data(name + "-selection.json")
        if name == "icpc_b":
            eligible = [r for r in roster if r["qualified"]]
            cohorts["qualified"] = summary(
                [r for r in rows if r["qualified"]], eligible, 97.5
            )
            cohorts["recentered"] = summary(
                data("restricted-rows.json"), eligible, 97.5
            )
    centers = data("centers.json")
    centers.update(
        discovery=dict(
            protein=scan["protein_center_rows"], site=scan["site_center_rows"]
        ),
        taiwan=val["center_feature_counts"],
        recentered=data("restricted-centers.json"),
    )
    assert math.isclose(
        lead["adjusted_mean"], cohorts["discovery"]["adjusted"]["mean"], abs_tol=1e-11
    )
    assert math.isclose(
        val["primary"]["mean"], cohorts["taiwan"]["adjusted"]["mean"], abs_tol=1e-11
    )
    out = rounded(
        dict(
            cohorts=cohorts,
            screen=screen,
            centering=centers,
            reference=references(),
            sequences=sequences.verify(),
            taiwanSensitivity=val["sensitivity"],
        )
    )
    save(WORK / "evidence.json", out)
    return out


if __name__ == "__main__":
    assemble()
