import csv
import hashlib
import json
import re
import sys
import zipfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import scipy
from scipy.stats import t

from fetch import WORK, BASE
from rosters import report

RUN = WORK / "taiwan"
GENE = re.compile(r"[A-Za-z0-9][A-Za-z0-9.-]*")
SITE = re.compile(r"((?:(?:NP|XP)_|ENSP)\d+\.\d+):([sty])(\d+)")
SINGLE = re.compile(r"[A-Z]*([sty])[A-Z]*")
SITE_CODES = {
    "ENSP00000258198.2:s194",
    "NP_001310884.1:s155",
    "NP_006132.1:s194",
    "NP_001273086.1:s117",
}
PEPTIDES = {"DFQDYMEPEEGCQGsPQR", "DFQDYMEPEEGCQGsPQRR"}
CHANNELS = ("127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131")
LATE_POOL = "QC2_LateStageTumor_pool"
COMMON_POOL = "QC1_(Tumor+Adjacent Normal)pool"
DESIGNS = {
    "proteome": (
        "PDC000219",
        "Proteome",
        "Academia_Sinica_LUAD100_Proteome_v2.sample.txt",
        COMMON_POOL,
        54,
    ),
    "phospho": (
        "PDC000220",
        "Phosphoproteome",
        "Academia_Sinica_LUAD100_Phosphoproteome.sample.txt",
        "POOL",
        42,
    ),
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def get_table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_rows(filename, rows):
    if not rows:
        raise ValueError(f"Missing rows for {filename}")
    with (RUN / filename).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def write_json(filename, row):
    (RUN / filename).write_text(
        json.dumps(row, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def read_workbook(path):
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as z:
        shared = [
            "".join(c.text or "" for c in s.findall(".//s:t", ns))
            for s in ET.fromstring(z.read("xl/sharedStrings.xml"))
        ]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    records = {}
    for row in sheet.findall(".//s:row", ns):
        cells = {}
        for cell in row:
            value = cell.find("s:v", ns)
            if value is not None:
                col = re.sub(r"\d+", "", cell.get("r"))
                cells[col] = (
                    shared[int(value.text)] if cell.get("t") == "s" else value.text
                )
        if cells.get("A") not in {"PDC000219", "PDC000220"}:
            continue
        key = (cells["A"], cells["E"])
        if key in records or cells["F"] != "TMT10":
            raise ValueError("Duplicated run or non-TMT10 record in workbook")
        records[key] = tuple(cells[c] for c in "GHIJKLMNOP")
    return records


def runs_by_block(assay, book):
    study, name, file, expected_ref, expected_runs = DESIGNS[assay]
    runs = defaultdict(set)
    denominators = ",".join(c + "/126" for c in CHANNELS)
    for row in get_table(WORK / file):
        sample = row["AnalyticalSample"]
        if row["126"] != expected_ref or row["Ratios"] != denominators:
            raise ValueError(f"{assay} missing verified 126 reporter reference")
        if row["131"] != LATE_POOL:
            raise ValueError(f"{assay} missing 131 QC channel")
        run = tuple(row[x] for x in CHANNELS)
        declared = book[(study, sample)]
        if declared[0] != COMMON_POOL or declared[1:] != run:
            raise ValueError(f"CDAP and original workbook disagree on {sample}")
        runs[run].add(sample)
    if len({r for rr in runs.values() for r in rr}) != expected_runs:
        raise ValueError(f"Unexpected number of verified {assay} runs")
    verified = {}
    for key, members in runs.items():
        source = [re.fullmatch(name + r"_Batch(\d+)-R(\d+)", v) for v in members]
        if any(m is None for m in source):
            raise ValueError(f"Unrecognized {assay} analytical-run ID")
        same_batch = {int(m.group(1)) for m in source}
        if len(same_batch) != 1 or sorted(int(m.group(2)) for m in source) != [1, 2]:
            raise ValueError(
                f"{assay} repeat columns cannot be placed in one verified TMT batch"
            )
        verified[key] = (same_batch.pop(), sorted(members))
    if len(verified) * 2 != expected_runs:
        raise ValueError(
            f"{assay} repeated mixes are not uniquely ordered by channel IDs"
        )
    return verified


def header_runs(header, assay, book):
    positions = []
    for index, h in enumerate(header):
        if assay == "proteome":
            match = re.fullmatch(r" Unshared Log (.+?)/(.+)", h)
            if match:
                if match.group(2) != COMMON_POOL:
                    raise ValueError(
                        "Report names a different unshared ratio reference"
                    )
                positions.append((index, match.group(1)))
        elif h.endswith(" Log Ratio"):
            positions.append((index, h.removesuffix(" Log Ratio")))
    blocks = []
    for i in range(0, len(positions), 9):
        run = positions[i : i + 9]
        if len(run) != 9 or run[-1][1] != LATE_POOL:
            raise ValueError(f"Cannot segment {assay} header into verified TMT mixes")
        blocks.append(
            (
                tuple(aliquot for _, aliquot in run),
                dict((aliquot, j) for j, aliquot in run),
            )
        )
    design = runs_by_block(assay, book)
    if Counter(b for b, _ in blocks) != Counter(
        {b: len(run_ids) for b, (_, run_ids) in design.items()}
    ):
        raise ValueError(
            f"{assay} report and design analytical mix multiplicities differ"
        )
    index = defaultdict(list)
    for nth, (key, col) in enumerate(blocks, 1):
        batch, run_ids = design[key]
        for aliquot in key[:-1]:
            index[aliquot].append((batch, nth, col[aliquot], ",".join(run_ids)))
    return index, len(blocks)


def match_pairs(roster, indices):
    plan = []
    for donor in roster:
        case_id = donor["case_submitter_id"]
        t_id = donor["tumor_aliquot_submitter_id"]
        n_id = donor["adjacent_aliquot_submitter_id"]
        pair = {"case": case_id, "tumor": t_id, "adjacent": n_id}
        for assay, index in indices.items():
            c_t = {
                (batch, block): (col, names) for batch, block, col, names in index[t_id]
            }
            c_n = {
                (batch, block): (col, names) for batch, block, col, names in index[n_id]
            }
            pair[assay] = [
                (
                    batch,
                    block,
                    c_t[(batch, block)][0],
                    c_n[(batch, block)][0],
                    c_t[(batch, block)][1],
                )
                for batch, block in sorted(c_t.keys() & c_n.keys())
            ]
        both = {r[0] for r in pair["phospho"]} & {r[0] for r in pair["proteome"]}
        if len(both) != 1:
            pair["batch"] = None
        else:
            (pair["batch"],) = both
            for assay in indices:
                options = [r for r in pair[assay] if r[0] == pair["batch"]]
                if len(options) != 2:
                    raise ValueError(
                        f"Could not identify two verified {assay} repeats in {case_id}"
                    )
                pair[assay] = options
        plan.append(pair)
    return plan


def target(path, assay):
    matches = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        head = next(rows)
        gene = head.index("Gene")
        org = head.index("Organism")
        if assay == "phospho":
            pos = head.index("Phosphosite")
            pep = head.index("Peptide")
        for n, row in enumerate(rows, 2):
            if assay == "phospho":
                if row[pos] not in SITE_CODES and not (
                    set(row[pep].split(";")) & PEPTIDES
                ):
                    continue
                if (
                    row[gene] != "DYNC1LI2"
                    or row[org] != "Homo sapiens"
                    or row[pos] not in SITE_CODES
                    or not set(row[pep].split(";")) & PEPTIDES
                ):
                    raise ValueError(
                        "Ambiguous site or peptide identity in the registered report"
                    )
                identity = {"code": row[pos], "peptides": row[pep].split(";"), "row": n}
            else:
                if row[gene] != "DYNC1LI2":
                    continue
                if (
                    row[org] != "Homo sapiens"
                    or row[head.index("NCBIGeneID")] != "1783"
                ):
                    raise ValueError(
                        "Parent gene row annotation disagrees with frozen identity"
                    )
                identity = {
                    "gene": row[gene],
                    "ncbi_gene_id": row[head.index("NCBIGeneID")],
                    "row": n,
                }
            matches.append((row, identity))
    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one {assay} target row, found {len(matches)}"
        )
    return matches[0]


def value(x):
    y = float(x) if x not in ("", "NA", "NaN", "N/A") else np.nan
    if np.isinf(y):
        raise ValueError("Nonfinite ratio outside recognized missing fields")
    return y


def center_channels(path, assay, cols):
    before = Counter()
    selected = {}
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.reader(f, delimiter="\t")
        h = next(rows)
        gene = h.index("Gene")
        org = h.index("Organism")
        if assay == "phospho":
            pi = h.index("Peptide")
            si = h.index("Phosphosite")
        min_hits = np.ceil(len(cols) * 0.80)
        for r in rows:
            if r[org] != "Homo sapiens" or not GENE.fullmatch(r[gene]):
                continue
            if assay == "phospho":
                m = SITE.fullmatch(r[si])
                if not m:
                    continue
                key = m.groups()
                before[key] += 1
                if not any(
                    (p := SINGLE.fullmatch(v)) and p.group(1) == key[1]
                    for v in r[pi].split(";")
                ):
                    continue
            else:
                key = r[gene]
                before[key] += 1
            vals = np.array([value(r[j]) for j in cols])
            if np.isfinite(vals).sum() >= min_hits:
                selected[key] = vals
    mat = np.stack([v for k, v in selected.items() if before[k] == 1])
    center = np.nanmedian(mat, axis=0)
    if not np.isfinite(center).all():
        raise ValueError("Failed to estimate a baseline for one or more samples")
    return dict(zip(cols, center)), int(mat.shape[0])


def interval(vals):
    vals = np.array(vals, dtype=float)
    n = len(vals)
    mean = float(vals.mean())
    half = float(t.ppf(0.975, n - 1) * vals.std(ddof=1) / np.sqrt(n))
    return {"n": n, "mean": mean, "low": mean - half, "high": mean + half}


def measurements(donor, assay, target_row):
    selected = []
    for batch, block, t_col, n_col, run_ids in donor[assay]:
        t_val = value(target_row[t_col])
        n_val = value(target_row[n_col])
        selected.append(
            {
                "block": block,
                "tumor_col": t_col,
                "normal_col": n_col,
                "tumor_value": t_val,
                "normal_value": n_val,
                "complete": bool(np.isfinite(t_val) and np.isfinite(n_val)),
            }
        )
    return selected


def effects(records, centers):
    return [
        r["tumor_value"]
        - r["normal_value"]
        - (centers.get(r["tumor_col"], 0) - centers.get(r["normal_col"], 0))
        for r in records
        if r["complete"]
    ]


def main():
    RUN.mkdir(exist_ok=True)
    manifest = BASE / "inputs.json"
    paths = {
        a: WORK / report(i)["name"]
        for a, i in [("proteome", "219"), ("phospho", "220")]
    }
    roster = [
        dict(
            case_submitter_id=r["donor"],
            tumor_aliquot_submitter_id=r["tumor"],
            adjacent_aliquot_submitter_id=r["normal"],
        )
        for r in json.loads((WORK / "taiwan-roster.json").read_text())
    ]
    if len(roster) != 74 or len({d["case_submitter_id"] for d in roster}) != 74:
        raise ValueError("Frozen cohort is not 74 distinct donors")
    book = read_workbook(
        WORK / "PDC000219_PDC000220_TMT10_Label_to_Sample_Mapping_File.xlsx"
    )
    cols = {}
    row_info = {}
    for a, path in paths.items():
        with path.open(encoding="utf-8-sig", newline="") as f:
            head = next(csv.reader(f, delimiter="\t"))
        cols[a], blocks = header_runs(head, a, book)
        assert blocks == DESIGNS[a][-1]
        row_info[a] = target(path, a)
    plan = match_pairs(roster, cols)
    design_rows = []
    coverage_rows = []
    for donor in plan:
        batch = donor["batch"]
        records_by_assay = {}
        if batch is not None:
            for a in paths:
                records_by_assay[a] = measurements(donor, a, row_info[a][0])
                for rep in records_by_assay[a]:
                    design_rows.append(
                        dict(
                            case_id=donor["case"],
                            batch=batch,
                            assay=a,
                            block=rep["block"],
                            tumor=donor["tumor"],
                            adjacent=donor["adjacent"],
                            tumor_col_zero_based=rep["tumor_col"],
                            adjacent_col_zero_based=rep["normal_col"],
                            complete=int(rep["complete"]),
                        )
                    )
        donor["records"] = records_by_assay
        hit = {
            a: sum(x["complete"] for x in records_by_assay.get(a, [])) for a in paths
        }
        donor["complete"] = all(hit.values())
        coverage_rows.append(
            dict(
                case_id=donor["case"],
                batch=batch if batch is not None else "",
                protein_complete_runs=hit["proteome"],
                phosphosite_complete_runs=hit["phospho"],
                primary_complete=int(donor["complete"]),
            )
        )
    passed = [d for d in plan if d["complete"]]
    coverage = {
        "n_roster": len(roster),
        "n_same_verified_plex_in_both_assays": sum(
            d["batch"] is not None for d in plan
        ),
        "n_complete": len(passed),
        "minimum_complete_pairs": 45,
        "coverage_passed": len(passed) >= 45,
        "n_complete_batches": len({d["batch"] for d in passed}),
        "coverage_by_assay_and_repeat_count": dict(
            Counter(
                (
                    str(r["protein_complete_runs"])
                    + "/"
                    + str(r["phosphosite_complete_runs"])
                )
                for r in coverage_rows
            )
        ),
        "site": row_info["phospho"][1],
        "parent": row_info["proteome"][1],
        "audited_utc": datetime.now(timezone.utc).isoformat(),
        "input_manifest": sha(manifest),
        "sha256_analysis": sha(Path(__file__)),
    }
    write_rows("channel-mapping.tsv", design_rows)
    write_rows("pair-coverage.tsv", coverage_rows)
    write_json("coverage-gate.json", coverage)

    if len(passed) < 45:
        write_json("results.json", dict(coverage=coverage, verdict="blocked"))
        return

    centers = {}
    n_centers = {}
    for a, path in paths.items():
        picked = sorted(
            {
                c
                for d in plan
                if d["batch"] is not None
                for _, _, tc, nc, _ in d[a]
                for c in (tc, nc)
            }
        )
        centers[a], n_centers[a] = center_channels(path, a, picked)
    donors = []
    raw_runs = []
    for donor in passed:
        runs = donor["records"]
        plain = {a: float(np.mean(effects(runs[a], {}))) for a in paths}
        centered = {a: float(np.mean(effects(runs[a], centers[a]))) for a in paths}
        row = {
            "case_id": donor["case"],
            "plex": donor["batch"],
            "phosphosite_difference": plain["phospho"],
            "parent_protein_difference": plain["proteome"],
            "adjusted_difference": plain["phospho"] - plain["proteome"],
            "centered_adjusted_difference": centered["phospho"] - centered["proteome"],
        }
        for a in paths:
            for i, r in enumerate(runs[a], 1):
                raw_runs.append(
                    dict(
                        case_id=donor["case"],
                        batch=donor["batch"],
                        assay=a,
                        block_order_within_mix=i,
                        tumor_value=r["tumor_value"] if r["complete"] else "",
                        normal_value=r["normal_value"] if r["complete"] else "",
                        tumor_center=centers[a][r["tumor_col"]],
                        normal_center=centers[a][r["normal_col"]],
                    )
                )
        for idx in range(2):
            one = {a: effects([runs[a][idx]], {}) for a in paths}
            row[f"block_{idx + 1}_adjusted_difference"] = (
                one["phospho"][0] - one["proteome"][0] if all(one.values()) else ""
            )
        donors.append(row)
    write_rows("donor-estimates.tsv", donors)
    write_rows("donor-source-ratios.tsv", raw_runs)
    runs_out = [
        dict(
            omitted_plex=batch,
            **interval(
                [d["adjusted_difference"] for d in donors if d["plex"] != batch]
            ),
        )
        for batch in sorted({d["plex"] for d in donors})
    ]
    write_rows("leave-one-plex-out.tsv", runs_out)
    prim = interval([d["adjusted_difference"] for d in donors])
    sensitivity = {
        key: interval([d[key] for d in donors if d[key] != ""])
        for key in (
            "centered_adjusted_difference",
            "block_1_adjusted_difference",
            "block_2_adjusted_difference",
        )
    }
    verdict = (
        "supported"
        if prim["low"] > 0.5
        else ("weakened" if prim["high"] < 0.5 else "inconclusive")
    )
    summary = {
        "coverage": coverage,
        "verdict": verdict,
        "margin_log2": 0.5,
        "primary": prim,
        "positive_donors": sum(d["adjusted_difference"] > 0 for d in donors),
        "raw_site": interval([d["phosphosite_difference"] for d in donors]),
        "parent_protein": interval([d["parent_protein_difference"] for d in donors]),
        "sensitivity": sensitivity,
        "center_feature_counts": n_centers,
        "leave_out_mean_range": [
            min(x["mean"] for x in runs_out),
            max(x["mean"] for x in runs_out),
        ],
        "leave_out_lowest_ci_lower_bound": min(x["low"] for x in runs_out),
        "python": sys.version.split()[0],
        "numpy": np.__version__,
        "scipy": scipy.__version__,
    }
    write_json("results.json", summary)
    return summary


if __name__ == "__main__":
    main()
