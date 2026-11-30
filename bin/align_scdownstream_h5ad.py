#!/usr/bin/env python3
"""Align scdownstream raw H5AD feature axes to finalized filtered H5AD axes.

Cell Ranger Flex filtered matrices can contain a reduced feature set while the
raw matrix retains the full feature set.  SoupX requires the droplet and
filtered count tables to contain the same genes in the same order.  This
helper preserves the full raw-cell axis and subsets/reorders only the raw
feature axis when the two H5AD files differ.
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
import tempfile
from pathlib import Path

import anndata as ad


SAMPLESHEET_FIELDS = [
    "sample",
    "filtered",
    "unfiltered",
    "max_mito_percentage",
    "log1p_total_counts_nmads",
    "symbol_col",
]
REPORT_FIELDS = [
    "sample",
    "status",
    "filtered_genes",
    "raw_genes",
    "raw_cells",
    "aligned_raw",
    "missing_filtered_genes",
]


def fail(message: str) -> "NoReturn":
    raise SystemExit(f"ERROR: {message}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-samplesheet", required=True, type=Path)
    parser.add_argument("--output-samplesheet", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    return parser.parse_args()


def ensure_absolute_existing_file(path: Path, label: str) -> Path:
    resolved = path.resolve(strict=False)
    if not resolved.is_file():
        fail(f"{label} does not exist: {path}")
    return resolved


def validate_samplesheet(fieldnames: list[str] | None) -> None:
    if fieldnames != SAMPLESHEET_FIELDS:
        fail(
            "samplesheet header must exactly match "
            + ",".join(SAMPLESHEET_FIELDS)
        )


def write_aligned_h5ad(raw: ad.AnnData, output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary_name = tempfile.mkstemp(
        prefix=f".{output_path.stem}.",
        suffix=".h5ad",
        dir=output_path.parent,
    )
    os.close(fd)
    temporary_path = Path(temporary_name)
    try:
        raw.write_h5ad(temporary_path, compression="gzip")
        os.replace(temporary_path, output_path)
    finally:
        temporary_path.unlink(missing_ok=True)


def close_backed(adata: ad.AnnData) -> None:
    file_handle = getattr(adata, "file", None)
    if file_handle is not None:
        file_handle.close()


def main() -> int:
    args = parse_args()
    input_samplesheet = ensure_absolute_existing_file(
        args.input_samplesheet, "input samplesheet"
    )
    output_samplesheet = args.output_samplesheet.resolve(strict=False)
    output_dir = args.output_dir.resolve(strict=False)
    report_path = args.report.resolve(strict=False)
    output_dir.mkdir(parents=True, exist_ok=True)
    output_samplesheet.parent.mkdir(parents=True, exist_ok=True)
    report_path.parent.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, str]] = []
    with input_samplesheet.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        validate_samplesheet(reader.fieldnames)
        for row_number, row in enumerate(reader, start=2):
            if not row.get("sample"):
                fail(f"row {row_number} has an empty sample identifier")
            if any(sep in row["sample"] for sep in ("/", "\\")):
                fail(f"row {row_number} has an unsafe sample identifier: {row['sample']}")
            if not row.get("filtered") or not row.get("unfiltered"):
                fail(f"row {row_number} is missing filtered or unfiltered H5AD path")
            rows.append(row)
    if not rows:
        fail("input samplesheet contains no rows")

    report_rows: list[dict[str, str]] = []
    aligned_count = 0
    unchanged_count = 0
    with output_samplesheet.open("w", newline="", encoding="utf-8") as output_handle:
        writer = csv.DictWriter(output_handle, fieldnames=SAMPLESHEET_FIELDS)
        writer.writeheader()

        for row in rows:
            sample = row["sample"]
            filtered_path = ensure_absolute_existing_file(
                Path(row["filtered"]), f"filtered H5AD for {sample}"
            )
            raw_path = ensure_absolute_existing_file(
                Path(row["unfiltered"]), f"raw H5AD for {sample}"
            )
            print(f"[{sample}] Checking H5AD feature axes", flush=True)

            filtered = ad.read_h5ad(filtered_path)
            raw = ad.read_h5ad(raw_path, backed="r")
            try:
                filtered_genes = [str(value) for value in filtered.var_names]
                raw_genes = [str(value) for value in raw.var_names]
                if len(set(filtered_genes)) != len(filtered_genes):
                    fail(f"{sample} finalized H5AD has duplicate feature identifiers")
                if len(set(raw_genes)) != len(raw_genes):
                    fail(f"{sample} raw H5AD has duplicate feature identifiers")

                missing = [gene for gene in filtered_genes if gene not in set(raw_genes)]
                if missing:
                    preview = ", ".join(missing[:10])
                    suffix = "" if len(missing) <= 10 else ", ..."
                    fail(
                        f"{sample} finalized H5AD contains {len(missing)} feature(s) "
                        f"missing from raw H5AD: {preview}{suffix}"
                    )

                unchanged = filtered_genes == raw_genes
                if unchanged:
                    row["unfiltered"] = str(raw_path)
                    status = "unchanged"
                    aligned_path = ""
                    unchanged_count += 1
                else:
                    raw_positions = {gene: index for index, gene in enumerate(raw_genes)}
                    positions = [raw_positions[gene] for gene in filtered_genes]
                    aligned = raw[:, positions].to_memory()
                    aligned.var_names = filtered.var_names.copy()
                    aligned_path = output_dir / f"{sample}_raw_matrix_aligned.h5ad"
                    write_aligned_h5ad(aligned, aligned_path)
                    row["unfiltered"] = str(aligned_path)
                    status = "aligned"
                    aligned_count += 1
                    print(
                        f"[{sample}] Aligned raw features {len(raw_genes)} -> "
                        f"{len(filtered_genes)}: {aligned_path}",
                        flush=True,
                    )

                report_rows.append(
                    {
                        "sample": sample,
                        "status": status,
                        "filtered_genes": str(len(filtered_genes)),
                        "raw_genes": str(len(raw_genes)),
                        "raw_cells": str(raw.n_obs),
                        "aligned_raw": aligned_path,
                        "missing_filtered_genes": str(len(missing)),
                    }
                )
            finally:
                close_backed(raw)
                del filtered

            writer.writerow(row)

    with report_path.open("w", newline="", encoding="utf-8") as report_handle:
        writer = csv.DictWriter(report_handle, fieldnames=REPORT_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(report_rows)

    print(
        f"Feature alignment complete: {aligned_count} aligned, "
        f"{unchanged_count} unchanged",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
