"""Check the published bacterial tables using only the files in a clone."""

import csv
import json
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COHORT = ROOT / "figures/cohort"
PHASE6 = ROOT / "tables/phase6"


def read(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class TestBacterialExports(unittest.TestCase):
    def test_thresholds(self) -> None:
        rows = read(COHORT / "bacterial_thresholds.tsv")
        accepted = {"validated", "high_confidence"}
        self.assertEqual(
            len(rows), len({(r["sample_id"], r["target_id"]) for r in rows})
        )
        self.assertEqual(
            [r for r in rows if r["grade"] in accepted],
            read(COHORT / "bacterial_detections.tsv"),
        )
        summaries = {
            r["breadth_threshold"]: r
            for r in read(PHASE6 / "sensitivity/threshold_sensitivity.tsv")
        }
        for r in rows:
            self.assertNotEqual(r["role"], "decoy")
            self.assertIn(r["grade_at_5pct"], accepted)
            self.assertEqual(
                r["biological_include"] == "true",
                r["excluded_library"] == "false" and r["contaminant_taxon"] == "false",
            )
        for label, folder, column in (
            ("5%", "breadth_5pct", "grade_at_5pct"),
            ("10% (primary)", "primary", "grade"),
            ("20%", "breadth_20pct", "grade_at_20pct"),
        ):
            with self.subTest(threshold=label):
                calls = [
                    r
                    for r in rows
                    if r["biological_include"] == "true" and r[column] in accepted
                ]
                targets = Counter(r["target_id"] for r in calls)
                self.assertEqual(len(calls), int(summaries[label]["present_pairs"]))
                self.assertEqual(len(targets), int(summaries[label]["genomes"]))
                self.assertEqual(
                    len({r["sample_id"] for r in calls}),
                    int(summaries[label]["libraries"]),
                )
                incidence = read(PHASE6 / folder / "bacterial_incidence.tsv")
                self.assertEqual(
                    targets,
                    Counter(
                        {r["target_id"]: int(r["present_libraries"]) for r in incidence}
                    ),
                )

    def test_nanomia(self) -> None:
        hits = read(COHORT / "nanomia_detritus.tsv")
        summary = json.loads((COHORT / "nanomia_summary.json").read_text())
        expected = {
            "Pseudoalteromonas": ["NA35", "NA37", "NA38"],
            "Alteromonas": ["NA33", "NA37", "NA38"],
            "Vibrio": ["NA33", "NA37"],
        }
        self.assertEqual(set(summary), set(expected))
        self.assertEqual(len(hits), 16)
        primary = {
            (r["sample_id"], r["target_id"]): r
            for r in read(COHORT / "bacterial_detections.tsv")
        }
        for hit in hits:
            source = primary[hit["sample_id"], hit["target_id"]]
            self.assertEqual(source["biological_include"], "true")
            self.assertIn(hit["genus"], expected)
            self.assertTrue(hit["species"].startswith("Nanomia "))
            for key in ("grade", "taxonomy", "breadth", "mag_from_library"):
                self.assertEqual(hit[key], source[key])
        for genus, ids in expected.items():
            samples = sorted({r["sample_id"] for r in hits if r["genus"] == genus})
            self.assertEqual(samples, ["Ahuja2026__" + name for name in ids])
            self.assertEqual(summary[genus]["samples"], samples)
            self.assertEqual(summary[genus]["validated_specimens"], len(ids))
            self.assertFalse(summary[genus]["recovered_MAG"])


if __name__ == "__main__":
    unittest.main()
