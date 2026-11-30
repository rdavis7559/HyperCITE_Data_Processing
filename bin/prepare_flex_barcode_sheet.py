#!/usr/bin/env python3
"""Generate the canonical Flex Meta-to-multiplexed-sample barcode sheet."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


REQUIRED = {
    "experiment_id",
    "meta_id",
    "pool_id",
    "sample_id",
    "protocol",
    "hto_enabled",
    "probe_barcode",
}
FIELDS = ["sample", "multiplexed_sample_id", "probe_barcode_ids", "cmo_ids", "description"]


class PrepError(ValueError):
    pass


def read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = sorted(REQUIRED - set(reader.fieldnames or []))
        if missing:
            raise PrepError("experiment manifest is missing: " + ", ".join(missing))
        rows = [{key: (value or "").strip() for key, value in row.items()} for row in reader]
    if not rows:
        raise PrepError("experiment manifest contains no rows")
    experiments = {row["experiment_id"] for row in rows}
    protocols = {row["protocol"].lower() for row in rows}
    if len(experiments) != 1 or not next(iter(experiments)):
        raise PrepError("experiment manifest must contain one experiment_id")
    if protocols != {"flex"}:
        raise PrepError("Flex barcode generation requires a Flex manifest")
    return rows


def build_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    output: list[dict[str, str]] = []
    seen: set[tuple[str, str, str]] = set()
    for line, row in enumerate(rows, start=2):
        meta = row["meta_id"].strip()
        sample_id = row["sample_id"].strip()
        probe = row["probe_barcode"].strip()
        enabled = row["hto_enabled"].lower()
        if not meta or meta.upper() == "NA":
            meta = sample_id
        if not meta:
            raise PrepError(f"Flex manifest line {line} requires meta_id or sample_id")
        if enabled not in {"true", "false"}:
            raise PrepError(f"hto_enabled must be true or false on manifest line {line}")
        if not probe:
            raise PrepError(f"Flex manifest line {line} requires probe_barcode")
        if enabled == "true":
            multiplexed = row["pool_id"].strip()
            if not multiplexed or multiplexed.upper() == "NA":
                raise PrepError(f"HTO-enabled Flex manifest line {line} requires pool_id")
        else:
            multiplexed = sample_id
        key = (meta, multiplexed, probe)
        if key in seen:
            continue
        seen.add(key)
        output.append(
            {
                "sample": meta,
                "multiplexed_sample_id": multiplexed,
                "probe_barcode_ids": probe,
                "cmo_ids": "",
                "description": f"{row['experiment_id']} {multiplexed}",
            }
        )
    output.sort(key=lambda row: (row["sample"], row["multiplexed_sample_id"], row["probe_barcode_ids"]))
    return output


def write_sheet(manifest: Path, output: Path) -> None:
    rows = build_rows(read_manifest(manifest))
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        write_sheet(args.manifest.expanduser().resolve(strict=True), args.output.expanduser().resolve())
        print(f"Created {args.output.expanduser().resolve()}")
        return 0
    except (OSError, PrepError) as error:
        print(f"ERROR: {error}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
