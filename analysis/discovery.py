import csv
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import t

from fetch import WORK, BASE, digest
from rosters import report, table

RUN = WORK / "discovery"
SITE = re.compile(r"((?:NP|XP)_\d+\.\d+):([sty])(\d+)")
GENE = re.compile(r"[A-Za-z0-9][A-Za-z0-9.-]*")
PEPTIDE = re.compile(r"[A-Z]*([sty])[A-Z]*")


def get_receipt(assay):
    n = "153" if assay == "proteome" else "149"
    r = report(n)
    return dict(study="PDC000" + n, file=r["name"], sha256=r["sha256"])


def roster():
    rows = json.loads((WORK / "discovery-roster.json").read_text())
    assert len(rows) == 99
    return [dict(p, case_id=p["donor"], tumor_plex=p["plex"]) for p in rows]


def sample_columns(header, assay, pairs):
    n = "153" if assay == "proteome" else "149"
    labels = list(table(n)[0])[2:11]
    suffix = " Unshared Log Ratio" if assay == "proteome" else " Log Ratio"
    available = [j for j, name in enumerate(header) if name.endswith(suffix)]
    assert len(available) == 25 * 9
    cols = []
    mappings = []
    for pair in pairs:
        entry = {"case_id": pair["case_id"], "plex": pair["tumor_plex"]}
        for tissue, channel in [("tumor", "tChannel"), ("normal", "nChannel")]:
            # CDAP suffixes repeated labels by occurrence. Match by plex and channel.
            j = available[(pair["plex"] - 1) * 9 + labels.index(pair[channel])]
            assert header[j].removesuffix(suffix).split(".")[0] == pair[tissue]
            cols.append(j)
            entry[tissue] = header[j]
        mappings.append(entry)
    assert len(set(cols)) == len(cols)
    return cols, mappings


def rows_for(assay, receipt, pairs):
    count = Counter()
    occurrences = Counter()
    features = {}
    with (WORK / receipt["file"]).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        cols, mapping = sample_columns(header, assay, pairs)
        organism = header.index("Organism")
        symbol = header.index("Gene")
        if assay == "phospho":
            si = header.index("Phosphosite")
            pi = header.index("Peptide")
        for row in reader:
            if len(row) != len(header):
                raise ValueError(f"Row {reader.line_num} size mismatch in {assay}")
            count["report_rows"] += 1
            if row[organism] != "Homo sapiens":
                count["nonhuman_or_summary"] += 1
                continue
            gene = row[symbol]
            if not GENE.fullmatch(gene):
                count["non_singleton_gene"] += 1
                continue
            if assay == "phospho":
                site = SITE.fullmatch(row[si])
                if site is None:
                    count["non_singleton_site_or_unversioned_identity"] += 1
                    continue
                accession, residue, position = site.groups()
                key = (accession, residue.upper(), int(position))
                occurrences[key] += 1
                peptides = [
                    p
                    for p in row[pi].split(";")
                    if (hit := PEPTIDE.fullmatch(p)) and hit.group(1) == residue
                ]
                if not peptides:
                    count["no_single_localized_peptide"] += 1
                    continue
                feature = (gene, tuple(peptides))
            else:
                key = gene
                occurrences[key] += 1
                feature = (gene, ())
            values = np.array(
                [
                    float(row[i]) if row[i] not in ("", "NA", "NaN", "N/A") else np.nan
                    for i in cols
                ]
            )
            if np.isinf(values).any():
                raise ValueError(f"Unexpected infinite reported ratio in {assay}")
            features[key] = (feature, values)
    duplicates = {key for key, n in occurrences.items() if n > 1}
    count["duplicate_keys_excluded"] = len(duplicates)
    features = {k: v for k, v in features.items() if k not in duplicates}
    count["unique_features"] = len(features)
    return features, mapping, count


def centers(features):
    eligible = [
        a
        for _, a in features.values()
        if np.isfinite(a).sum() >= np.ceil(0.80 * a.size)
    ]
    if not eligible:
        raise ValueError("No high-coverage rows for centering")
    center = np.nanmedian(np.stack(eligible), axis=0)
    if not np.isfinite(center).all():
        raise ValueError("Missing within-channel center")
    return center, len(eligible)


def paired(values):
    return values[::2] - values[1::2]


def estimate(values):
    n = len(values)
    mean = float(np.mean(values))
    se = float(np.std(values, ddof=1) / np.sqrt(n))
    half = float(t.ppf(0.975, n - 1) * se)
    return mean, mean - half, mean + half, se


def bh(rows):
    ordered = sorted(rows, key=lambda row: row["p_magnitude"])
    q = 1.0
    for j in range(len(ordered), 0, -1):
        row = ordered[j - 1]
        q = min(q, row["p_magnitude"] * len(ordered) / j)
        row["q"] = q


def write_tsv(path, rows):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    RUN.mkdir(exist_ok=True)
    prot, phos = map(get_receipt, ("proteome", "phospho"))
    pairs = roster()
    protein, prot_map, prot_count = rows_for("proteome", prot, pairs)
    sites, site_map, site_count = rows_for("phospho", phos, pairs)
    write_tsv(RUN / "proteome-column-map.tsv", prot_map)
    write_tsv(RUN / "phospho-column-map.tsv", site_map)
    site_center, n_site_center = centers(sites)
    protein_center, n_protein_center = centers(protein)
    center_adjustment = paired(site_center - protein_center)
    plexes = np.array([p["tumor_plex"] for p in pairs])
    rows = []
    gate = Counter()
    shortlist_pairs = {}
    for (accession, residue, position), ((gene, peptides), z) in sites.items():
        if gene not in protein:
            gate["parent_not_resolved"] += 1
            continue
        parent = paired(protein[gene][1])
        raw = paired(z)
        ok = np.isfinite(parent) & np.isfinite(raw)
        n = int(ok.sum())
        if n < 60:
            gate["fewer_than_60_complete"] += 1
            continue
        raw_mean, raw_low, raw_high, _ = estimate(raw[ok])
        par_mean, par_low, par_high, _ = estimate(parent[ok])
        r = (raw - parent)[ok]
        mean, low, high, se = estimate(r)
        direction = 1 if mean >= 0 else -1
        signed_plex_min = min(
            np.mean(direction * r[plexes[ok] != plex]) for plex in np.unique(plexes[ok])
        )
        centered = float(np.mean(r - center_adjustment[ok]))
        agreed = int(np.count_nonzero(direction * r > 0))
        p = min(1.0, 2 * float(t.sf((abs(mean) - 0.50) / se, n - 1))) if se > 0 else 1.0
        rows.append(
            dict(
                gene=gene,
                accession=accession,
                site=residue + str(position),
                site_position=position,
                peptides=";".join(peptides),
                n=n,
                n_direction=agreed,
                n_plex=len(set(plexes[ok])),
                site_mean=raw_mean,
                site_ci_low=raw_low,
                site_ci_high=raw_high,
                protein_mean=par_mean,
                protein_ci_low=par_low,
                protein_ci_high=par_high,
                adjusted_mean=mean,
                adjusted_ci_low=low,
                adjusted_ci_high=high,
                centered_adjusted_mean=centered,
                min_directional_leave_one_plex_out=float(signed_plex_min),
                p_magnitude=p,
                consistency_gate=int(
                    3 * agreed >= 2 * n
                    and direction * raw_mean >= 0.25
                    and signed_plex_min >= 0.50
                    and direction * centered >= 0.50
                ),
            )
        )
        shortlist_pairs[(accession, residue + str(position))] = (raw, parent, ok)
    bh(rows)
    rows.sort(
        key=lambda r: (
            r["q"],
            -abs(r["adjusted_mean"]),
            r["gene"],
            r["accession"],
            r["site_position"],
        )
    )
    passed = [r for r in rows if r["q"] <= 0.05 and r["consistency_gate"]]
    genes = set()
    shortlist = []
    for r in passed:
        if r["gene"] in genes:
            continue
        genes.add(r["gene"])
        shortlist.append(r)
        if len(shortlist) == 8:
            break
    details = []
    for r in shortlist:
        raw, parent, ok = shortlist_pairs[(r["accession"], r["site"])]
        for i in np.flatnonzero(ok):
            details.append(
                {
                    "gene": r["gene"],
                    "accession": r["accession"],
                    "site": r["site"],
                    "case_id": pairs[i]["case_id"],
                    "plex": int(plexes[i]),
                    "site_log2_difference": raw[i],
                    "parent_log2_difference": parent[i],
                    "center_adjustment": center_adjustment[i],
                }
            )
    write_tsv(RUN / "coverage-eligible.tsv", rows)
    write_tsv(RUN / "discovery-passing.tsv", passed)
    write_tsv(RUN / "prior-art-queue.tsv", shortlist)
    write_tsv(RUN / "shortlist-pair-values.tsv", details)
    counts = json.loads((WORK / "discovery-selection.json").read_text())
    summary = {
        "registered_pairs": counts["eligible"] + counts["different_plex"],
        "same_plex_pairs": len(pairs),
        "matched_plexes": len(set(plexes)),
        "site_qc": dict(site_count),
        "protein_qc": dict(prot_count),
        "site_center_rows": n_site_center,
        "protein_center_rows": n_protein_center,
        "pretest_exclusions": dict(gate),
        "tested_sites": len(rows),
        "passed_q": sum(r["q"] <= 0.05 for r in rows),
        "passed_all": len(passed),
        "distinct_passing_genes": len({r["gene"] for r in passed}),
        "input_manifest": digest(BASE / "inputs.json"),
        "script_sha256": digest(Path(__file__)),
        "assay_receipts": [prot, phos],
        "prior_art_queue": shortlist,
    }
    (RUN / "results.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


if __name__ == "__main__":
    main()
