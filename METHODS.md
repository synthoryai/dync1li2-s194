# Methods and analysis decisions

## Chronology and estimand

The three [working plans](protocols/) retain their original forward-looking language. They document internal decisions made before reading the relevant reports. These copies were published retrospectively. Their digests identify the original files and do not establish independent registration dates. We removed donor IDs and links to local files. The public implementation reconstructs the same four rosters directly from PDC.

For each complete patient, let S denote the deposited site Log Ratio and P the gene-level Unshared Log Ratio. We calculate

```
D = (S_tumor - S_adjacent) - (P_tumor - P_adjacent)
D_centered = D - (medianS_tumor - medianS_adjacent) + (medianP_tumor - medianP_adjacent)
```

S and P are separately processed log₂ signals. A shared reference cancels within each same-plex tissue difference. Subtraction fixes the parent coefficient at one. Tumor and adjacent tissue are paired within patient. Adjacent lung may itself be altered. We include one same-plex contrast per patient, average available matched technical repeats within assay in ICPC-A, and use complete values without imputation.

## Study membership

PDC study pairs below list total proteome first. [The manifest](inputs.json) pins file IDs and sizes, MD5 and SHA-256 digests, study IDs and metadata. The [API queries](fetch.py) retrieve biospecimen and diagnosis fields. [Roster construction](rosters.py) requires cross-assay agreement on status, tissue, case, sample and aliquot IDs and reporter assignments. No selected sets share a case, sample or aliquot UUID. This check cannot detect an unrecorded identity under unrelated IDs.

| Phase | PDC studies | Selection and coverage |
|---|---|---|
| [Discovery](protocols/DISCOVERY_PROTOCOL.md) | 000153 / 000149 | 101 qualified pairs with adenocarcinoma NOS, two split across plexes excluded. All 99 remaining pairs were complete. |
| [Taiwan validation](protocols/TAIWAN_PREDICTION.md) | 000219 / 000220 | 74 separately recruited qualified NOS pairs. Four missing from one entire plex. The analysis checked the sample map against the deposited workbook. |
| [Additional CPTAC-B](protocols/LUNG_PLAN.md) | 000489 / 000490 | 112 same-plex pairs. Site missing for three entire plexes (4, 4, 5 patients), with protein measured. 99 complete in 24 plexes. |
| [Additional ICPC-B](protocols/LUNG_PLAN.md) | 000563 / 000564 | 101 complete pairs in 31 plexes under the original selection. See qualification check below. |
| Technical references | 000154 / 000155 | P93/P94 pooled breast xenograft references, four technical acquisitions per assay. |

For B we accepted adenocarcinoma NOS or invasive mucinous adenocarcinoma on the tumor record, excluding prior case UUIDs. The B plans did not require qualified status. All CPTAC-B pairs qualified. Both aliquots in 18 ICPC-B pairs were marked Disqualified across assays and nine also had disqualified cases. Status alone gives no reason. See the PDC [aliquot](https://proteomic.datacommons.cancer.gov/pdc/data-dictionary/Aliquot) and [case](https://proteomic.datacommons.cancer.gov/pdc/data-dictionary/Case) definitions. In a post hoc restriction we required qualified aliquots and cases in both assays. The 83 retained pairs are a subset. Our PDC rosters and filters differ from those in the [integrated publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC12393171/).

## Site identity and inference

The singly modified peptide DFQDYMEPEEGCQGsPQR with optional terminal R identifies the serine at NP_006132.1 S194, NP_001310884.1 S155, NP_001273086.1 S117 or ENSP00000258198.2 S194. The last identifier extends the original B plan’s RefSeq list by exact 492-residue sequence identity to NP_006132.1. The shorter isoform coordinates refer to the same local sequence. This cannot identify the expressed isoform. See [sequence checks](sequences.py) and [CDAP processing and ratio conventions](https://pdc.cancer.gov/data-dictionary/CDAP_ProteinReports_description_20180914.pdf#page=8).

* Discovery screened unique human single-site rows with a matched unique parent and at least 60 complete pairs. We tested the absolute mean against 0.50 using twice the Student t upper-tail probability at (|mean| − 0.50)/SE, capped at one. We controlled Benjamini–Hochberg FDR across the 7,178 tested sites before applying the [consistency gates](protocols/DISCOVERY_PROTOCOL.md). Of 5,081 passing q ≤ 0.05, 1,207 passed all gates. The leading site was selected by q. Its interval is descriptive.
* ICPC-A tested one candidate using a two-sided 95% t interval and required at least 45 complete pairs. The two additional prespecified estimates each used 97.5% intervals (Bonferroni for two) and required ≥45 pairs and ≥12 contributing plexes per set. The planned lower bounds exceeded +0.50. This is a study-specific magnitude threshold without clinical calibration.
* Ordinary t intervals use the sample standard deviation across independent units divided by the square root of their count. Plex-level estimates first average patients within a plex, then give each contributing plex equal weight. This changes both weighting and assumed independent units. It cannot remove a systematic channel offset. We did not pool sets. The [results](docs/evidence.json) include leave-one-plex-out ranges.
* Median centering was part of the discovery and ICPC-A plans. The B-set centering and quality checks were added after seeing results. Their intervals are pointwise. Within each assay, select eligible unique human features observed in ≥80% of selected channels before requiring a complete target value. Subtract the corresponding channel median. The 83-pair check first kept the full ICPC-B panel. Repeating feature selection in the subset gave +0.371 (97.5% CI +0.260 to +0.482). Median centering can remove biological and technical shifts. Neither scale establishes the true biological magnitude.

## Interpretation

There are no patient pairs with reversed C/N reporter assignment. A repeated-material check computes ½(CC + NN) − NC using log₂ P93/P94 ratios 127C/128C, 129N/130N and 128N/129C, respectively. We subtract the mean protein contrast from the mean site contrast. The acquisition dates differ. Ordinal differences are bookkeeping only and permuting the four runs leaves the mean unchanged. The result of −0.104 tests a constant additive suffix effect common across masses under those conditions. It cannot calibrate lung samples, exclude mass-specific interference or establish occupancy. Technical replicates are not patients.

[Gillette et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7373300/) reported separate site and protein comparisons. The initial literature screen missed the prior [PhosCancer](https://pmc.ncbi.nlm.nih.gov/articles/PMC11530918/) adjusted LUAD result identified after the Taiwan analysis. The [exact source row and digest](docs/prior.json) document that unpaired analysis of regression residuals. It reuses CPTAC and provides no extra cohort. We therefore describe replication and sensitivity analyses without claiming priority. The archived row is contextual evidence, outside the PDC pipeline.

[Chen et al.](https://pubmed.ncbi.nlm.nih.gov/32649875/) and [Satpathy et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12393171/) provide study context. [Sharma et al.](https://pubmed.ncbi.nlm.nih.gov/32467330/) studied spindle orientation in cultured cells. Cell mixture, mitotic fraction and reporter interference remain plausible explanations. A counterbalanced assay or orthogonal measurement of both analytes in matched tissues would help separate those contributions.
