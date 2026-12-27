"""Index local audit results for the stage-two analysis command."""

import argparse
import csv
import json
from pathlib import Path

FIELDS = ("case", "seed", "attempt", "attempt_path", "audit_status", "prefix_status")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = {}
    for report in sorted(args.reports.rglob("result.json")):
        result = json.loads(report.read_text(encoding="utf-8"))
        row = {field: result[field] for field in FIELDS}
        attempt = Path(row["attempt_path"]).resolve(strict=True)
        row["attempt_path"] = str(attempt)
        key = row["case"], int(row["seed"]), int(row["attempt"])
        if key in rows:
            parser.error(f"multiple audit reports for {key}")
        if (
            row["audit_status"] == "passed"
            and not (report.parent / "integrity_audit.json").is_file()
        ):
            parser.error(f"missing integrity report for {key}")
        if (
            row["prefix_status"] == "passed"
            and not (report.parent / "stage1-prefix.json").is_file()
        ):
            parser.error(f"missing prefix report for {key}")
        rows[key] = row
    if not rows:
        parser.error("the reports directory contains no audit results")
    with args.out.open("x", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows.values())


if __name__ == "__main__":
    main()
