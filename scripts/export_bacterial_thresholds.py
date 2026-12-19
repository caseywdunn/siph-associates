"""Export the union of bacterial detections across the three Table A thresholds."""

import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COHORT = ROOT / "figures/cohort"
COLUMNS = ("grade_at_5pct", "grade", "grade_at_20pct")
ACCEPTED = {"validated", "high_confidence"}


def main() -> None:
    settings = json.loads((ROOT / "config/reporting_sources.json").read_text())
    source = Path(settings["analysis_root"]) / "grades/bacterial_grades.tsv"
    with (COHORT / "source_checksums.tsv").open() as handle:
        hashes = {
            r["path"]: r["sha256"] for r in csv.DictReader(handle, delimiter="\t")
        }
    path = ROOT / source
    if hashlib.sha256(path.read_bytes()).hexdigest() != hashes[str(source)]:
        raise ValueError(f"{source} does not match the published cohort")

    # Use the recorded grades, which include the read count criterion.
    # Retain exclusion flags so the biological subset can be selected separately.
    with path.open() as handle:
        rows = [
            r
            for r in csv.DictReader(handle, delimiter="\t")
            if r["role"] != "decoy" and any(r[c] in ACCEPTED for c in COLUMNS)
        ]
    if len({(r["sample_id"], r["target_id"]) for r in rows}) != len(rows):
        raise ValueError("Duplicate library and target pair")
    with (COHORT / "bacterial_detections.tsv").open() as handle:
        primary = list(csv.DictReader(handle, delimiter="\t"))
    if [r for r in rows if r["grade"] in ACCEPTED] != primary:
        raise ValueError("The 10% subset differs from the published primary detections")

    with (COHORT / "bacterial_thresholds.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
