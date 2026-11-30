#!/usr/bin/env python3
"""Resolve canonical experiment rows to pool- or sample-level scdownstream inputs."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path


SAFE_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
REQUIRED = {
    "experiment_id",
    "meta_id",
    "pool_id",
    "sample_id",
    "protocol",
    "hto_enabled",
}


class PrepError(ValueError):
    pass


def technical_name(row: dict[str, str]) -> tuple[str, str]:
    enabled = row["hto_enabled"].lower() == "true"
    if enabled:
        meta = row["meta_id"]
        pool = row["pool_id"]
        if not meta or meta.upper() == "NA" or not pool or pool.upper() == "NA":
            raise PrepError("HTO-enabled rows require non-NA meta_id and pool_id")
        return f"{meta}__{pool}", "pool"
    sample = row["sample_id"]
    if not sample:
        raise PrepError("HTO-disabled rows require sample_id")
    return sample, "sample"


def read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        missing = sorted(REQUIRED - set(reader.fieldnames or []))
        if missing:
            raise PrepError("experiment manifest is missing: " + ", ".join(missing))
        rows = [
            {key: (value or "").strip() for key, value in row.items()}
            for row in reader
        ]
    if not rows:
        raise PrepError("experiment manifest contains no rows")
    experiments = {row["experiment_id"] for row in rows}
    protocols = {row["protocol"].lower() for row in rows}
    if len(experiments) != 1 or not next(iter(experiments)):
        raise PrepError("experiment manifest must contain one experiment_id")
    if len(protocols) != 1 or protocols - {"flex", "universal"}:
        raise PrepError("experiment manifest must contain one protocol: flex or universal")
    samples = [row["sample_id"] for row in rows]
    if len(samples) != len(set(samples)) or any(not SAFE_ID.fullmatch(value) for value in samples):
        raise PrepError("sample_id values must be non-empty, unique, and use safe identifiers")
    for line, row in enumerate(rows, start=2):
        if row["hto_enabled"].lower() not in {"true", "false"}:
            raise PrepError(f"hto_enabled must be true or false on line {line}")
        if row["hto_enabled"].lower() == "false" and row["pool_id"].upper() != "NA":
            raise PrepError(f"HTO-disabled rows must use pool_id=NA on line {line}")
        if (
            row["hto_enabled"].lower() == "false"
            and row["protocol"].lower() == "universal"
            and row["meta_id"].upper() != "NA"
        ):
            raise PrepError(f"HTO-disabled Universal rows must use meta_id=NA on line {line}")
        name, _ = technical_name(row)
        if "__" in row["sample_id"] or "__" in row["meta_id"] or "__" in row["pool_id"]:
            raise PrepError(f"manifest identifiers cannot contain '__' on line {line}")
        if not SAFE_ID.fullmatch(name):
            raise PrepError(f"invalid derived scdownstream sample name on line {line}: {name}")
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--mtx-conversions", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        rows = read_manifest(args.manifest.expanduser().resolve(strict=True))
        conversions = args.mtx_conversions.expanduser().resolve(strict=True)
        if not conversions.is_dir():
            raise PrepError(f"mtx_conversions directory does not exist: {conversions}")

        grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
        levels: dict[str, str] = {}
        for row in rows:
            name, level = technical_name(row)
            grouped[name].append(row)
            if name in levels and levels[name] != level:
                raise PrepError(f"derived name has mixed pool/sample levels: {name}")
            levels[name] = level

        resolved: list[dict[str, str]] = []
        for name in sorted(grouped):
            sample_dir = conversions / name
            filtered = sample_dir / f"{name}_filtered_matrix.h5ad"
            raw = sample_dir / f"{name}_raw_matrix.h5ad"
            if not filtered.is_file() or not raw.is_file():
                missing = [str(path) for path in (filtered, raw) if not path.is_file()]
                raise PrepError(
                    f"missing expected {levels[name]}-level H5AD pair for {name}: "
                    + ", ".join(missing)
                )
            first = grouped[name][0]
            resolved.append(
                {
                    "name": name,
                    "level": levels[name],
                    "meta_id": first["meta_id"],
                    "pool_id": first["pool_id"],
                    "n_manifest_samples": str(len(grouped[name])),
                    "filtered": str(filtered.resolve()),
                    "raw": str(raw.resolve()),
                }
            )

        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", encoding="utf-8") as handle:
            for row in resolved:
                handle.write(
                    "\t".join(
                        row[key]
                        for key in (
                            "name",
                            "level",
                            "meta_id",
                            "pool_id",
                            "n_manifest_samples",
                            "filtered",
                            "raw",
                        )
                    )
                    + "\n"
                )
        print(f"Resolved {len(resolved)} scdownstream input object(s)")
        return 0
    except (OSError, PrepError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
