"""Offline regression checks for the aggregate release. Full recalculation runs separately."""

import csv
from itertools import permutations
import json
import re
import unittest
import tempfile
from pathlib import Path
from statistics import mean
from fetch import check, INDEX, digest
import build_page as page


class Publication(unittest.TestCase):
    def test_inputs_and_corruption(self):
        files = [item for study in INDEX.values() for item in study["files"]]
        self.assertEqual((len(files), sum(x["bytes"] for x in files)), (23, 865103745))
        with tempfile.TemporaryDirectory() as temp:
            p = Path(temp) / "example"
            p.write_bytes(b"v1")
            record = {"bytes": 2, "sha256": digest(p), "md5": digest(p, "md5")}
            check(p, record)
            p.write_bytes(b"v2")
            with self.assertRaises(ValueError):
                check(p, record)

    def test_discovery(self):
        s = page.data["screen"]
        self.assertEqual(
            [s[k] for k in ["tested_sites", "passed_q", "passed_all", "positive"]],
            [7178, 5081, 1207, 6882],
        )
        self.assertEqual(
            page.data["sequences"]["NP_006132.1"],
            page.data["sequences"]["ENSP00000258198.2"],
        )

    def test_inference(self):
        for key, n, complete, signs in [
            ("discovery", 99, 99, 99),
            ("taiwan", 74, 70, 66),
            ("confirmatory", 112, 99, 98),
            ("icpc_b", 101, 101, 93),
            ("qualified", 83, 83, 79),
            ("recentered", 83, 83, 79),
        ]:
            r = page.cohorts[key]
            self.assertEqual(
                (r["eligible"], r["adjusted"]["n"], r["adjusted"]["positive"]),
                (n, complete, signs),
            )
            self.assertAlmostEqual(
                r["site"]["mean"] - r["parent"]["mean"], r["adjusted"]["mean"]
            )
            self.assertGreater(r["adjusted"]["low"], 0.5)
            self.assertGreater(r["centered"]["low"], 0)
            if key in {"icpc_b", "qualified", "recentered"}:
                self.assertLess(r["centered"]["high"], 0.5)
                self.assertGreater(r["centeredPlex"]["high"], 0.5)
            else:
                self.assertGreater(r["centered"]["low"], 0.5)
        self.assertEqual(page.cohorts["confirmatory"]["missingByPlex"], [4, 4, 5])
        self.assertEqual(page.cohorts["taiwan"]["missingByPlex"], [4])
        selection = page.cohorts["icpc_b"]["selection"]
        self.assertEqual(
            (selection["case_flag"], selection["eligible"] - selection["qualified"]),
            (9, 18),
        )

    def test_reference_order(self):
        r = page.data["reference"]
        for perm in permutations(r["parent"]):
            self.assertAlmostEqual(
                mean(a - b for a, b in zip(r["site"], perm)), r["difference"]
            )

    def test_release(self):
        html = (page.DOC / "index.html").read_text(encoding="utf-8")
        readme = (page.ROOT / "README.md").read_text(encoding="utf-8")
        self.assertNotIn("@@", html)
        for fragment in re.findall('href="#([^"]+)"', html):
            self.assertIn(f'id="{fragment}"', html)
        for phrase in (
            "post hoc",
            "disqualified",
            "PhosCancer",
            "occupancy",
            "reporter",
            "97.5%",
        ):
            self.assertIn(phrase, html)
        for key, r in page.cohorts.items():
            if key == "recentered":
                continue
            for measure in ("adjusted", "centered"):
                stats = r[measure]
                self.assertIn(page.signed(stats["mean"]), html)
                self.assertIn(
                    f"+{stats['mean']:.3f} ({stats['low']:.3f}–{stats['high']:.3f})",
                    readme,
                )
        with (page.DOC / "estimates.csv").open(encoding="utf-8") as f:
            self.assertEqual(len(list(csv.DictReader(f))), 36)
        for file in page.DOC.glob("*.*"):
            self.assertNotRegex(
                file.read_text(encoding="utf-8"),
                r"C3[NLP]-\d+|[A-Z]:\\|X-Amz-Signature|case_submitter_id",
            )
        self.assertEqual(
            json.loads((page.DOC / "prior.json").read_text())["exact_row"][0],
            "sp|O43237|DC1L2_HUMAN|pS194",
        )
