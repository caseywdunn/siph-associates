"""Summarize primary Nanomia detections of the three detritus-associated genera."""

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COHORT = ROOT / "figures/cohort"
FIELDS = (
    "genus",
    "sample_id",
    "species",
    "target_id",
    "grade",
    "breadth",
    "mag_from_library",
    "taxonomy",
)


def main() -> None:
    settings = json.loads((ROOT / "config/physalia_detritus.json").read_text())
    genera = settings["omit_genera"]
    with (COHORT / "sample_metadata.tsv").open() as handle:
        hosts = {
            r["analysis_sample_id"]: r["species_current"]
            for r in csv.DictReader(handle, delimiter="\t")
            if r["biological_include"] == "true"
        }

    hits = []
    with (COHORT / "bacterial_detections.tsv").open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["biological_include"] != "true" or row["grade"] not in {
                "validated",
                "high_confidence",
            }:
                continue
            host = hosts[row["sample_id"]]
            if host.split()[0] != "Nanomia":
                continue
            # Collapse GTDB genus suffixes consistently with the Physalia comparison.
            genus = next(
                (
                    part[3:].split("_")[0]
                    for part in row["taxonomy"].split(";")
                    if part.startswith("g__")
                ),
                "",
            )
            if genus in genera:
                hits.append(
                    {
                        "genus": genus,
                        "species": host,
                        **{k: row[k] for k in FIELDS if k in row},
                    }
                )

    with (COHORT / "nanomia_detritus.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(hits)

    summary = {}
    for genus in genera:
        rows = [r for r in hits if r["genus"] == genus]
        # Several reference genomes can match the same specimen.
        samples = sorted({r["sample_id"] for r in rows})
        summary[genus] = {
            "validated_specimens": len(samples),
            "hosts": sorted({r["species"] for r in rows}),
            "samples": samples,
            "recovered_MAG": any(r["mag_from_library"] == "true" for r in rows),
        }
    (COHORT / "nanomia_summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
