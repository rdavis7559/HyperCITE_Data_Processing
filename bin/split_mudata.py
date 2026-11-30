#!/usr/bin/env python3
"""Calculate HADGE consensus and split all HTO pool MuData objects."""

from __future__ import annotations

import argparse
import csv
import importlib.metadata
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import mudata as md
import numpy as np
import pandas as pd


VERSION = "1.1.0"
SAMPLE_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
ID_PATTERN = re.compile(r"^[^/\\,]+$")
SEPARATOR = "__"
UNASSIGNED_LABELS = {"negative", "doublet", "unresolved"}
UNASSIGNED_CATEGORIES = ("unresolved", "negative", "doublet", "unexpected")
DEFAULT_EXCLUDED_METHODS = {
    "hadge_bff_raw",
    "hadge_bff_cluster",
    "hadge_consensus",
    "hadge_consensus_votes",
    "hadge_consensus_n_methods",
}
EXPLICITLY_FORBIDDEN_METHODS = set(DEFAULT_EXCLUDED_METHODS)
CONSENSUS_COLUMNS = (
    "hadge_consensus",
    "hadge_consensus_votes",
    "hadge_consensus_n_methods",
    "sample_id",
    "assignment_category",
)
MANIFEST_COLUMNS = {
    "experiment_id",
    "meta_id",
    "pool_id",
    "sample_id",
    "protocol",
    "hto_enabled",
    "hashing_assignment",
}


class SplitError(RuntimeError):
    """A user-correctable input or splitting error."""


def fail(message: str) -> None:
    raise SplitError(message)


def package_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unavailable"


def parse_csv_list(value: str) -> list[str]:
    return [item.strip() for item in value.split(",") if item.strip()]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Calculate HADGE consensus and split all pool-level MuData files."
    )
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--experiment-manifest", type=Path, required=True)
    parser.add_argument("--hashing-reference", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--method-columns")
    parser.add_argument(
        "--exclude-methods",
        default="",
        help="Additional comma-separated method columns to exclude.",
    )
    parser.add_argument("--min-methods", type=int, default=1)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--version", action="version", version=VERSION)
    args = parser.parse_args(argv)
    if args.min_methods < 1:
        parser.error("--min-methods must be a positive integer")
    return args


def clean_label(value: object) -> str | None:
    if value is None or pd.isna(value):
        return None
    label = str(value).strip()
    if not label or label.lower() in {"na", "nan", "none", "null"}:
        return None
    return label


def read_hashing_reference(path: Path) -> set[str]:
    try:
        reference = pd.read_csv(path, dtype=str, keep_default_na=False)
    except Exception as error:  # pragma: no cover
        fail(f"Could not read hashing reference {path}: {error}")
    if "name" not in reference.columns:
        fail(f"Hashing reference must contain a name column: {path}")
    labels = [str(value).strip() for value in reference["name"]]
    if not labels or any(not label for label in labels):
        fail(f"Hashing reference contains blank names: {path}")
    if len(labels) != len(set(labels)):
        duplicates = sorted(label for label, count in Counter(labels).items() if count > 1)
        fail(f"Hashing reference contains duplicate names: {duplicates[:10]}")
    return set(labels)


def read_manifest(path: Path, reference_labels: set[str]) -> tuple[str, dict[tuple[str, str], dict[str, str]], set[str]]:
    try:
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            columns = set(reader.fieldnames or [])
            missing = sorted(MANIFEST_COLUMNS - columns)
            if missing:
                fail(f"Experiment manifest is missing required columns: {', '.join(missing)}")
            rows = list(reader)
    except OSError as error:
        fail(f"Could not read experiment manifest {path}: {error}")
    if not rows:
        fail(f"Experiment manifest contains no rows: {path}")

    experiment_ids = {str(row.get("experiment_id", "")).strip() for row in rows}
    if len(experiment_ids) != 1 or "" in experiment_ids:
        fail("Experiment manifest must contain exactly one non-empty experiment_id")
    experiment_id = next(iter(experiment_ids))
    all_samples: set[str] = set()
    mappings: dict[tuple[str, str], dict[str, str]] = defaultdict(dict)
    sample_locations: dict[str, tuple[str, str]] = {}

    for line_number, raw in enumerate(rows, start=2):
        row = {key: str(value or "").strip() for key, value in raw.items()}
        sample = row["sample_id"]
        meta = row["meta_id"]
        pool = row["pool_id"]
        assignment = row["hashing_assignment"]
        if not SAMPLE_PATTERN.fullmatch(sample):
            fail(f"Invalid sample_id on manifest line {line_number}: {sample}")
        if SEPARATOR in sample or SEPARATOR in meta or SEPARATOR in pool or SEPARATOR in experiment_id:
            fail(f"Identifiers cannot contain reserved separator '__' (manifest line {line_number})")
        if sample in all_samples:
            fail(f"sample_id is not globally unique: {sample}")
        all_samples.add(sample)
        if row["hto_enabled"].lower() not in {"true", "false"}:
            fail(f"hto_enabled must be true or false on manifest line {line_number}")
        if row["hto_enabled"].lower() != "true":
            continue
        if not meta or meta.upper() == "NA" or not pool or pool.upper() == "NA":
            fail(f"HTO-enabled sample requires meta_id and pool_id on line {line_number}")
        if not assignment:
            fail(f"HTO-enabled sample requires hashing_assignment on line {line_number}")
        if assignment not in reference_labels:
            fail(
                f"Manifest hashing_assignment '{assignment}' is not present in the hashing reference "
                f"name column (line {line_number})"
            )
        key = (meta, pool)
        if assignment in mappings[key]:
            fail(f"Duplicate hashing assignment {assignment} in {meta}/{pool}")
        if sample in sample_locations:
            fail(f"Sample {sample} has multiple HTO assignments")
        mappings[key][assignment] = sample
        sample_locations[sample] = key

    return experiment_id, dict(mappings), all_samples


def discover_pool_files(input_dir: Path) -> list[Path]:
    if not input_dir.is_dir():
        fail(f"Input directory does not exist: {input_dir}")
    files = sorted(
        path
        for path in input_dir.iterdir()
        if path.is_file() and path.suffix == ".h5mu" and SEPARATOR in path.stem
    )
    if not files:
        fail(f"No pool H5MU files named <Meta_ID>__<Pool_ID>.h5mu found in {input_dir}")
    return files


def pool_key(path: Path) -> tuple[str, str]:
    pieces = path.stem.split(SEPARATOR)
    if len(pieces) != 2 or any(not piece for piece in pieces):
        fail(f"Pool H5MU filename must be <Meta_ID>__<Pool_ID>.h5mu: {path.name}")
    return pieces[0], pieces[1]


def discover_methods(obs_columns: list[str], explicit: str | None, extra_excluded: set[str]) -> list[str]:
    excluded = DEFAULT_EXCLUDED_METHODS | extra_excluded
    if explicit:
        methods = parse_csv_list(explicit)
        if not methods:
            fail("--method-columns did not specify any columns")
        missing = [column for column in methods if column not in obs_columns]
        if missing:
            fail(f"Requested HADGE method columns are missing: {', '.join(missing)}")
        forbidden = [column for column in methods if column in EXPLICITLY_FORBIDDEN_METHODS]
        if forbidden:
            fail("Forbidden intermediate/derived consensus columns: " + ", ".join(forbidden))
        if len(set(methods)) != len(methods):
            fail("--method-columns contains duplicate columns")
        return methods
    methods = [column for column in obs_columns if column.startswith("hadge_") and column not in excluded]
    if not methods:
        fail("No HADGE method columns were found in mdata.obs")
    return methods


def consensus_for_row(values: list[object], min_methods: int) -> tuple[str, int, int]:
    calls = [label for value in values if (label := clean_label(value)) is not None]
    n_methods = len(calls)
    if n_methods < min_methods:
        return "unresolved", 0, n_methods
    counts = Counter(calls)
    votes = max(counts.values())
    winners = [label for label, count in counts.items() if count == votes]
    return (winners[0], votes, n_methods) if len(winners) == 1 else ("unresolved", votes, n_methods)


def add_consensus(
    mdata: md.MuData,
    methods: list[str],
    mapping: dict[str, str],
    min_methods: int,
) -> tuple[dict[str, int], dict[str, int]]:
    results = [consensus_for_row(list(row), min_methods) for row in mdata.obs[methods].to_numpy(dtype=object)]
    consensus = [result[0] for result in results]
    votes = [result[1] for result in results]
    n_methods = [result[2] for result in results]
    categories: list[str] = []
    sample_ids: list[object] = []
    unexpected: Counter[str] = Counter()
    for label in consensus:
        if label in mapping:
            categories.append("sample")
            sample_ids.append(mapping[label])
        elif label in UNASSIGNED_LABELS:
            categories.append(label)
            sample_ids.append(pd.NA)
        else:
            categories.append("unexpectedHTO")
            sample_ids.append(pd.NA)
            unexpected[label] += 1

    mdata.obs["hadge_consensus"] = pd.Series(consensus, index=mdata.obs.index, dtype="object")
    mdata.obs["hadge_consensus_votes"] = pd.Series(votes, index=mdata.obs.index, dtype="int64")
    mdata.obs["hadge_consensus_n_methods"] = pd.Series(n_methods, index=mdata.obs.index, dtype="int64")
    mdata.obs["assignment_category"] = pd.Series(categories, index=mdata.obs.index, dtype="object")
    mdata.obs["sample_id"] = pd.Series(sample_ids, index=mdata.obs.index, dtype="object")
    return dict(Counter(consensus)), dict(unexpected)


def set_global_cell_ids(mdata: md.MuData, experiment_id: str, meta_id: str, pool_id: str) -> None:
    current = [str(value) for value in mdata.obs_names]
    if "original_barcode" in mdata.obs.columns:
        original = [str(value) for value in mdata.obs["original_barcode"]]
    else:
        original = current
        mdata.obs["original_barcode"] = original
    sample_values = mdata.obs["sample_id"].tolist()
    categories = mdata.obs["assignment_category"].tolist()
    components = [
        str(sample) if sample is not None and not pd.isna(sample) else str(category)
        for sample, category in zip(sample_values, categories, strict=True)
    ]
    new_ids = [
        SEPARATOR.join((experiment_id, meta_id, pool_id, component, barcode))
        for component, barcode in zip(components, original, strict=True)
    ]
    if len(new_ids) != len(set(new_ids)):
        fail(f"Global cell IDs are not unique for {meta_id}/{pool_id}")
    mdata.obs["pre_split_cell_id"] = current
    mdata.obs.index = pd.Index(new_ids, name="cell_id")
    for modality in mdata.mod.values():
        modality.obs["original_barcode"] = original
        modality.obs.index = pd.Index(new_ids, name="cell_id")


def make_hdf5_safe(mdata: md.MuData) -> None:
    """Convert pandas extension/string observation columns to plain strings."""

    frames = [mdata.obs, *(modality.obs for modality in mdata.mod.values())]
    for frame in frames:
        for column in frame.columns:
            dtype = frame[column].dtype
            if pd.api.types.is_object_dtype(dtype) or pd.api.types.is_string_dtype(dtype) or isinstance(dtype, pd.CategoricalDtype):
                frame[column] = frame[column].map(
                    lambda value: "" if value is None or pd.isna(value) else str(value)
                ).astype(object)


def write_h5mu(mdata: md.MuData, path: Path, overwrite: bool) -> None:
    if path.exists() and not overwrite:
        fail(f"Output already exists; use --overwrite: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    make_hdf5_safe(mdata)
    with tempfile.NamedTemporaryFile(prefix=f".{path.stem}.", suffix=".h5mu", dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
    try:
        mdata.write_h5mu(temporary)
        check = md.read_h5mu(temporary)
        if check.n_obs != mdata.n_obs:
            fail(f"Written {path.name} has {check.n_obs} cells; expected {mdata.n_obs}")
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def write_multiqc(
    report_dir: Path,
    rows: list[dict[str, object]],
    statuses: list[dict[str, object]],
    unassigned_counts: dict[tuple[str, str], dict[str, int]],
) -> None:
    report_dir.mkdir(parents=True, exist_ok=True)
    summary = report_dir / "split_mudata_summary.tsv"
    # MultiQC reserves the first table column for the row/sample name. Keep it
    # unique per pool and assignment so repeated Meta/Pool values do not
    # collapse rows in the rendered report.
    fields = ["sample", "meta_id", "pool_id", "sample_id", "status", "cells", "unexpected_hto", "message"]
    with summary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows + statuses:
            writer.writerow({field: row.get(field, "") for field in fields})
    versions = report_dir / "software_versions.tsv"
    with versions.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["software", "version"])
        writer.writerows([
            ("split_mudata", VERSION),
            ("python", sys.version.split()[0]),
            ("mudata", package_version("mudata")),
            ("anndata", package_version("anndata")),
            ("pandas", package_version("pandas")),
        ])
    custom_sections = [
        "  split_mudata_summary:\n"
        "    file_format: 'tsv'\n"
        "    section_name: 'split_mudata assignment audit'\n"
        "    plot_type: 'table'\n"
        "    headers:\n"
        "      meta_id:\n"
        "        title: 'Meta ID'\n"
        "      pool_id:\n"
        "        title: 'Pool ID'\n"
        "      sample_id:\n"
        "        title: 'Sample ID'\n"
        "      status:\n"
        "        title: 'Status'\n"
        "      cells:\n"
        "        title: 'Cells'\n"
        "      unexpected_hto:\n"
        "        title: 'Unexpected HTO cells'\n"
        "      message:\n"
        "        title: 'Message'\n",
        "  split_mudata_versions:\n"
        "    file_format: 'tsv'\n"
        "    section_name: 'split_mudata software versions'\n"
        "    plot_type: 'table'\n",
    ]
    sp_sections = [
        "  split_mudata_summary:\n    fn: 'split_mudata_summary.tsv'\n",
        "  split_mudata_versions:\n    fn: 'software_versions.tsv'\n",
    ]
    unassigned_inputs: list[Path] = []

    for (meta_id, pool_id), counts in sorted(unassigned_counts.items()):
        slug = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{meta_id}_{pool_id}")
        key = f"split_mudata_unassigned_{slug}"
        filename = f"{key}.tsv"
        unassigned_tsv = report_dir / filename
        with unassigned_tsv.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["assignment_category", "cells"])
            for category in UNASSIGNED_CATEGORIES:
                writer.writerow([category, int(counts.get(category, 0))])
        unassigned_inputs.append(unassigned_tsv)

        title = f"{meta_id}/{pool_id} unassigned cell categories".replace("'", "''")
        custom_sections.append(
            f"  {key}:\n"
            "    file_format: 'tsv'\n"
            f"    section_name: '{title}'\n"
            "    plot_type: 'table'\n"
            "    pconfig:\n"
            "      col1_header: 'Assignment category'\n"
            "    headers:\n"
            "      cells:\n"
            "        title: 'Cells'\n"
        )
        sp_sections.append(f"  {key}:\n    fn: '{filename}'\n")

    config = report_dir / "multiqc_config.yml"
    config.write_text(
        "custom_data:\n" + "".join(custom_sections) + "sp:\n" + "".join(sp_sections),
        encoding="utf-8",
    )
    if shutil.which("multiqc"):
        # Keep MultiQC's input separate from its output. Otherwise rerunning
        # in the same directory can make prior multiqc_data files eligible for
        # rescanning and duplicate rows in the custom table.
        with tempfile.TemporaryDirectory(prefix=".multiqc_input.", dir=report_dir) as input_dir:
            input_path = Path(input_dir)
            shutil.copy2(summary, input_path / summary.name)
            shutil.copy2(versions, input_path / versions.name)
            for source in unassigned_inputs:
                shutil.copy2(source, input_path / source.name)
            result = subprocess.run(
                ["multiqc", str(input_path), "--config", str(config), "--outdir", str(report_dir),
                 "--filename", "split_mudata_multiqc_report.html", "--title", "split_mudata", "--no-ansi", "--force"],
                check=False,
            )
        if result.returncode != 0:
            print("WARNING: MultiQC failed; TSV audit files were retained", file=sys.stderr)
    else:
        print("WARNING: multiqc executable unavailable; TSV audit files were retained", file=sys.stderr)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        input_dir = args.input_dir.expanduser().resolve(strict=True)
        manifest = args.experiment_manifest.expanduser().resolve(strict=True)
        reference = args.hashing_reference.expanduser().resolve(strict=True)
        output_root = args.output_dir.expanduser().resolve()
        reference_labels = read_hashing_reference(reference)
        experiment_id, mappings, _all_samples = read_manifest(manifest, reference_labels)
        pool_files = discover_pool_files(input_dir)
        output_dir = output_root / "processed_objects" / "Samples"
        report_dir = output_root / "processed_objects" / "split_mudata" / "multiqc"
        output_dir.mkdir(parents=True, exist_ok=True)

        audit_rows: list[dict[str, object]] = []
        status_rows: list[dict[str, object]] = []
        unassigned_counts: dict[tuple[str, str], dict[str, int]] = {}
        zero_cell_samples: list[str] = []
        print(f"Processing {len(pool_files)} pool H5MU file(s)")

        for input_path in pool_files:
            meta_id, pool_id = pool_key(input_path)
            if (meta_id, pool_id) not in mappings:
                fail(f"No HTO manifest rows found for pool {meta_id}/{pool_id}")
            pool_mapping = mappings[(meta_id, pool_id)]
            md.set_options(pull_on_update=False)
            mdata = md.read_h5mu(input_path)
            if mdata.n_obs == 0:
                fail(f"Input MuData contains no cells: {input_path}")
            methods = discover_methods(list(mdata.obs.columns), args.method_columns, set(parse_csv_list(args.exclude_methods)))
            print(f"[{meta_id}/{pool_id}] Input cells: {mdata.n_obs}")
            print(f"[{meta_id}/{pool_id}] Consensus methods ({len(methods)}): {', '.join(methods)}")
            counts, unexpected = add_consensus(mdata, methods, pool_mapping, args.min_methods)
            category_counts = Counter(
                "unexpected" if value == "unexpectedHTO" else str(value)
                for value in mdata.obs["assignment_category"].tolist()
            )
            unassigned_counts[(meta_id, pool_id)] = {
                category: int(category_counts.get(category, 0))
                for category in UNASSIGNED_CATEGORIES
            }
            set_global_cell_ids(mdata, experiment_id, meta_id, pool_id)
            mdata.uns["split_mudata"] = {
                "module_version": VERSION,
                "created_utc": datetime.now(timezone.utc).isoformat(),
                "experiment_id": experiment_id,
                "meta_id": meta_id,
                "pool_id": pool_id,
                "experiment_manifest": str(manifest),
                "hashing_reference": str(reference),
                "hashing_reference_names": sorted(reference_labels),
                "consensus_methods": methods,
                "excluded_methods": sorted(DEFAULT_EXCLUDED_METHODS | set(parse_csv_list(args.exclude_methods))),
                "min_methods": int(args.min_methods),
                "consensus_rule": "maximum agreement among non-missing method calls; ties unresolved; one call accepted",
                "unexpected_hto_behavior": "warning-only; category unexpectedHTO",
                "consensus_counts": {key: int(value) for key, value in sorted(counts.items())},
                "unexpected_hto_counts": unexpected,
                "software_mudata": package_version("mudata"),
                "software_anndata": package_version("anndata"),
            }

            sample_series = mdata.obs["sample_id"]
            for sample_id in sorted(pool_mapping.values()):
                mask = sample_series.eq(sample_id).to_numpy()
                count = int(mask.sum())
                audit_rows.append({"sample": f"{meta_id}__{pool_id}__{sample_id}", "meta_id": meta_id, "pool_id": pool_id, "sample_id": sample_id, "status": "PASS" if count else "FAIL", "cells": count, "unexpected_hto": 0, "message": "" if count else "expected sample received zero cells"})
                if not count:
                    zero_cell_samples.append(sample_id)
                if count:
                    write_h5mu(mdata[mask].copy(), output_dir / f"{sample_id}.h5mu", args.overwrite)

            unassigned_mask = ~sample_series.notna().to_numpy()
            unassigned_count = int(unassigned_mask.sum())
            audit_rows.append({
                "sample": f"{meta_id}__{pool_id}__unassigned",
                "meta_id": meta_id,
                "pool_id": pool_id,
                "sample_id": "unassigned",
                "status": "INFO",
                "cells": unassigned_count,
                "unexpected_hto": 0,
                "message": "unresolved, negative, doublet, or unexpected HTO assignments",
            })
            if unassigned_mask.any():
                unassigned_path = output_dir / f"{meta_id}__{pool_id}_unassigned.h5mu"
                write_h5mu(mdata[unassigned_mask].copy(), unassigned_path, args.overwrite)
                print(f"[{meta_id}/{pool_id}] Created {unassigned_path.name} ({unassigned_count} cells)")
            for label, count in sorted(unexpected.items()):
                status_rows.append({"sample": f"{meta_id}__{pool_id}__unexpectedHTO__{label}", "meta_id": meta_id, "pool_id": pool_id, "sample_id": "", "status": "WARN", "cells": "", "unexpected_hto": count, "message": f"unexpected HADGE label: {label}"})
            write_h5mu(mdata, input_path, args.overwrite)
            print(f"[{meta_id}/{pool_id}] Updated pool with consensus columns")

        write_multiqc(report_dir, audit_rows, status_rows, unassigned_counts)
        print(f"MultiQC audit: {report_dir}")
        if zero_cell_samples:
            print("ERROR: expected samples received zero cells: " + ", ".join(sorted(set(zero_cell_samples))), file=sys.stderr)
            return 1
        return 0
    except SplitError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    except Exception as error:  # pragma: no cover
        print(f"ERROR: unexpected split_mudata failure: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
