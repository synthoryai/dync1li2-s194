"""Rebuild the paired study populations from PDC metadata."""

import csv
import json
import re
from collections import defaultdict, Counter
from fetch import INDEX, WORK, digest, save

PROGRAMS = {
    "discovery": ("153", "149"),
    "taiwan": ("219", "220"),
    "confirmatory": ("489", "490"),
    "icpc_b": ("563", "564"),
}


def get(group, n):
    p = WORK / f"{group}{n}.json"
    if digest(p) != INDEX[n][group + "_sha256"]:
        raise ValueError("Metadata drift: " + p.name + " requires review")
    return json.loads(p.read_text())


def report(n):
    return next(x for x in INDEX[n]["files"] if x["name"].endswith(".tsv"))


def table(n):
    (path,) = [
        WORK / x["name"] for x in INDEX[n]["files"] if x["name"].endswith(".sample.txt")
    ]
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def batch(name):
    if "Batch" in name:
        return int(re.search("Batch([0-9]+)", name)[1])
    return int(name.lstrip("L")[:2])


def channel(n):
    found = defaultdict(set)
    for row in table(n):
        for ratio in row["Ratios"].split(","):
            ch, ref = ratio.split("/")
            found[row[ch].split(":")[0]].add((batch(row["AnalyticalSample"]), ch))
    return found


def generate():
    used = defaultdict(set)
    stages = {}
    earlier = set()
    for label, (p, s) in PROGRAMS.items():
        original = label in ("taiwan", "discovery")
        dx = defaultdict(set)
        for r in get("dx", p):
            dx[r["aliquot_id"]].add(r["primary_diagnosis"])
        loc, second = channel(p), channel(s)
        other = {r["aliquot_id"]: r for r in get("bio", s)}
        pairs = defaultdict(lambda: defaultdict(list))
        for r in get("bio", p):
            if r["sample_type"] == "Not Reported":
                continue
            if original:
                earlier.add(r["case_id"])
            x = other.get(r["aliquot_id"])
            if not x:
                assert label == "taiwan"
                continue
            assert all(
                r[k] == x[k]
                for k in [
                    "sample_id",
                    "case_id",
                    "sample_type",
                    "aliquot_submitter_id",
                    "case_submitter_id",
                    "case_status",
                    "aliquot_status",
                ]
            )
            ok = r["case_status"] == r["aliquot_status"] == "Qualified"
            if original and not ok:
                continue
            side = {
                "Normal Adjacent Tissue": "normal",
                "Solid Tissue Normal": "normal",
                "Primary Tumor": "tumor",
                "Tumor": "tumor",
            }[r["sample_type"]]
            pairs[r["case_submitter_id"]][side].append(dict(r, qualified=ok))
        roster = []
        counts = Counter()
        for donor, sides in sorted(pairs.items()):
            if len(sides["tumor"]) != 1 or len(sides["normal"]) != 1:
                counts["unpaired"] += 1
                continue
            tumor, normal = sides["tumor"][0], sides["normal"][0]
            assert tumor["case_id"] == normal["case_id"]
            if not original and tumor["case_id"] in earlier:
                counts["prior"] += 1
                continue
            dt, dn = dx[tumor["aliquot_id"]], dx[normal["aliquot_id"]]
            if not (
                dt == {"Adenocarcinoma, NOS"}
                or (not original and dt == {"Invasive mucinous adenocarcinoma"})
            ) or (original and dt != dn):
                counts["diagnosis"] += 1
                continue
            a, b = [x["aliquot_submitter_id"] for x in [tumor, normal]]
            assert loc[a] and loc[b] and loc[a] == second[a] and loc[b] == second[b], (
                label,
                "channel mismatch",
            )
            cross = [(j, c, d) for j, c in loc[a] for k, d in loc[b] if j == k]
            if not cross:
                counts["different_plex"] += 1
                continue
            ((plex, tc, nc),) = cross
            for key in ("case_id", "sample_id", "aliquot_id"):
                for tok in {tumor[key], normal[key]}:
                    assert tok not in used[key], (label, "overlap")
                    used[key].add(tok)
            qualified = tumor["qualified"] and normal["qualified"]
            counts["eligible"] += 1
            counts["qualified"] += int(qualified)
            counts["case_flag"] += int(
                tumor["case_status"] != "Qualified"
                or normal["case_status"] != "Qualified"
            )
            roster.append(
                dict(
                    donor=donor,
                    tumor=a,
                    normal=b,
                    plex=plex,
                    tChannel=tc,
                    nChannel=nc,
                    qualified=qualified,
                )
            )
        stages[label] = roster
        print(label, dict(counts))
        save(WORK / (label + "-selection.json"), dict(counts))
        save(WORK / (label + "-roster.json"), roster)
    return stages


if __name__ == "__main__":
    generate()
