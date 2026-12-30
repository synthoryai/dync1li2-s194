"""Build the article and the downloadable table from the aggregate results."""

from pathlib import Path
import csv
import json

ROOT = Path(__file__).resolve().parent
DOC = ROOT / "docs"
data = json.loads((DOC / "evidence.json").read_text())
cohorts = data["cohorts"]
labels = {
    "discovery": "CPTAC-A",
    "taiwan": "ICPC-A",
    "confirmatory": "CPTAC-B",
    "icpc_b": "ICPC-B",
    "qualified": "ICPC-B · qualified",
    "recentered": "ICPC-B · refitted centers",
}


def signed(x):
    return f"{x:+.3f}".replace("-", "−")


def limits(a):
    return signed(a["low"]) + " to " + signed(a["high"])


def line(a, style):
    left = 50 * a["low"]
    width = 50 * (a["high"] - a["low"])
    mid = 50 * a["mean"]
    assert left >= 0 and left + width <= 100
    return f'<div class="line {style}" aria-hidden="true"><i style="left:{left:.4f}%;width:{width:.4f}%"></i><b style="left:{mid:.4f}%"></b></div>'


def forest(plex, cohorts=cohorts):
    suffix = "Plex" if plex else ""
    slices = []
    for key, label in list(labels.items())[:5]:
        r = cohorts[key]
        ests = [r["adjusted" + suffix], r["centered" + suffix]]
        n = ests[0]["n"]
        kind = "plexes" if plex else "pairs"
        cell = f'<div class="series"><strong>{label}</strong><span>{n} {kind} · {ests[0]["level"]}% CI</span></div>'
        body = "".join(line(a, c) for a, c in zip(ests, ["primary", "secondary"]))
        text = "".join(
            f'<div class="num {c}"><em>{tag}</em><strong>{signed(a["mean"])}</strong> <span>({limits(a)})</span></div>'
            for a, c, tag in zip(
                ests, ["primary", "secondary"], ["Deposited", "Centered"]
            )
        )
        slices.append(
            f'<div class="cohort">{cell}<div class="tracks">{body}</div><div class="means">{text}</div></div>'
        )
    return "".join(slices)


def components(cohorts=cohorts):
    rows = []
    for k, label in list(labels.items())[:5]:
        r = cohorts[k]
        cells = [
            label,
            f"{r['adjusted']['n']}/{r['eligible']}",
            signed(r["site"]["mean"]),
            signed(r["parent"]["mean"]),
            f"{r['adjusted']['positive']}/{r['adjusted']['n']}",
            f"{r['centered']['positive']}/{r['centered']['n']}",
        ]
        keys = [
            "Sample set",
            "Complete",
            "Site",
            "Parent",
            "Positive · deposited",
            "Positive · centered",
        ]
        rows.append(
            '<tr><th scope="row">'
            + cells[0]
            + "</th>"
            + "".join(
                f'<td data-label="{key}">{value}</td>'
                for key, value in zip(keys[1:], cells[1:])
            )
            + "</tr>"
        )
    return "".join(rows)


def main(output=DOC, data=data):
    cohorts = data["cohorts"]
    doc = (ROOT / "article.html").read_text(encoding="utf8")
    ref = data["reference"]
    tags = {
        "PAIRS": forest(False, cohorts),
        "PLEXES": forest(True, cohorts),
        "TABLE": components(cohorts),
        "CONTROL": signed(ref["difference"]),
        "ORDINAL": ", ".join(signed(x) for x in ref["ordinal"]),
        "CSITE": signed(ref["siteMean"]),
        "CPARENT": signed(ref["parentMean"]),
        "CENTERS": signed(cohorts["recentered"]["centered"]["mean"]),
        "RECI": limits(cohorts["recentered"]["centered"]),
        "LINK": "https://github.com/synthoryai/dync1li2-s194",
    }
    for n in (153, 149, 219, 220, 489, 490, 563, 564, 154, 155):
        tags[str(n)] = (
            f'<a href="https://proteomic.datacommons.cancer.gov/pdc/study/PDC000{n}">PDC000{n}</a>'
        )
    for k, v in tags.items():
        doc = doc.replace("@@" + k + "@@", v)
    assert "@@" not in doc
    if output != DOC:
        (output / "prior.json").write_bytes((DOC / "prior.json").read_bytes())
    (output / "index.html").write_bytes(doc.encode())
    with (output / "estimates.csv").open("w", newline="", encoding="utf8") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(
            [
                "sample_set",
                "contrast",
                "weighting",
                "units",
                "positive",
                "mean_log2",
                "confidence_percent",
                "low_log2",
                "high_log2",
            ]
        )
        for key, label in labels.items():
            for measure in (
                "site",
                "parent",
                "adjusted",
                "adjustedPlex",
                "centered",
                "centeredPlex",
            ):
                r = cohorts[key][measure]
                w.writerow(
                    [
                        label,
                        measure.removesuffix("Plex"),
                        "plex" if measure.endswith("Plex") else "donor",
                        r["n"],
                        r["positive"],
                        r["mean"],
                        r["level"],
                        r["low"],
                        r["high"],
                    ]
                )


if __name__ == "__main__":
    main()
