"""Additional paired cohorts and CompRef controls. Calculate post hoc centering separately."""

import math
import statistics as stats
from itertools import permutations
from fetch import WORK, save
from rosters import PROGRAMS, table, report, batch
from analysis.taiwan import center_channels, target


def read_study(n):
    path = WORK / report(n)["name"]
    protein = n in ("489", "563", "154")
    assay = "proteome" if protein else "phospho"
    row, identity = target(path, assay)
    with path.open() as f:
        head = f.readline().rstrip().split("\t")

    def accept(h):
        if n.startswith("5"):
            return (
                h.endswith(" Unshared Log Ratio" if protein else " Log Ratio")
                and (" Unshared " in h) == protein
            )
        return h.startswith("Unshared Log " if protein else "Log ")

    ids = [j for j, name in enumerate(head) if accept(name)]
    mapping = {}
    if n.startswith("1"):
        assert len(ids) == 20 and len(table(n)) == 4
        for i, design in enumerate(table(n), 1):
            assert batch(design["AnalyticalSample"]) == i
            assert design["Ratios"] == "126/127N,127C/128C,128N/129C,129N/130N,130C/131"
            for ch in design["Ratios"].split(","):
                l, r = ch.split("/")
                assert design[l] == "P93" and design[r] == "P94"
        for i, j in enumerate(ids, 1):
            assert head[j] == ("Unshared " if protein else "") + f"Log P93.{i}/P94.{i}"
        return [float(row[j]) for j in ids]
    for design in table(n):
        block = batch(design["AnalyticalSample"])
        for offset, ratio in enumerate(design["Ratios"].split(",")):
            ch, den = ratio.split("/")
            ref = design[den]
            sample = design[ch]
            if n.startswith("4"):
                assert den == "131C" and len(ids) == 270
                if not sample.startswith("CPT"):
                    continue
                j = ids[10 * (block - 26) + offset]
                label, control = head[j].split()[-1].split("/")
                assert (
                    label.split(".")[0] == sample and control.rsplit(".", 1)[0] == ref
                )
            else:
                assert den == "126" and ref == "POOL"
                if not sample.startswith("P") or ":" not in sample:
                    continue
                name = sample + (" Unshared" if protein else "") + " Log Ratio"
                assert head.count(name) == 1
                j = head.index(name)
            key = (sample.split(":")[0], block, ch)
            assert mapping.setdefault(key, j) == j
    return path, assay, row, mapping


def arm(n, roster):
    path, assay, row, idx = read_study(n)
    linked = []
    for pair in roster:
        a = idx[pair["tumor"], pair["plex"], pair["tChannel"]]
        b = idx[pair["normal"], pair["plex"], pair["nChannel"]]
        linked.append((a, b))
    columns = sorted({v for pair in linked for v in pair})
    assert len(columns) == len(roster) * 2
    centers, kept = center_channels(path, assay, columns)
    values = []
    for a, b in linked:
        if not row[a] or not row[b]:
            values.append((None, None))
            continue
        diff = float(row[a]) - float(row[b])
        assert math.isfinite(diff)
        values.append((diff, centers[a] - centers[b]))
    return values, kept


def additional(stage, roster, output=None):
    p, s = PROGRAMS[stage]
    protein, np = arm(p, roster)
    site, ns = arm(s, roster)
    rows = []
    for d, (px, pc), (sx, sc) in zip(roster, protein, site, strict=True):
        assert px is not None
        if sx is None:
            continue
        rows.append(
            dict(**d, site=sx, parent=px, adjusted=sx - px, centered=sx - px - sc + pc)
        )
    save(WORK / ((output or stage) + "-rows.json"), rows)
    return rows, {"protein": np, "site": ns}


def references():
    site = read_study("155")
    parent = read_study("154")

    def contrasts(data):
        return [(data[i + 1] + data[i + 3]) / 2 - data[i + 2] for i in range(0, 20, 5)]

    sx, px = contrasts(site), contrasts(parent)
    delta = stats.mean(sx) - stats.mean(px)
    assert all(
        math.isclose(delta, stats.mean(x - y for x, y in zip(sx, ys)), abs_tol=1e-12)
        for ys in permutations(px)
    )
    return dict(
        site=sx,
        parent=px,
        ordinal=[x - y for x, y in zip(sx, px)],
        siteMean=stats.mean(sx),
        parentMean=stats.mean(px),
        difference=delta,
    )
