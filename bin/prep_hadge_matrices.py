#!/usr/bin/env python3
"""Subset Cell Ranger MEX inputs to the finalized scdownstream cell set."""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

import anndata as ad


MEX_FILES = ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cellranger-mex", type=Path, required=True)
    parser.add_argument("--hto-mex-raw", type=Path, required=True)
    parser.add_argument("--finalized-rna", type=Path, required=True)
    parser.add_argument("--output-rna", type=Path, required=True)
    parser.add_argument("--output-hto", type=Path, required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument(
        "--hto-features",
        default="",
        help="Pipe- or comma-separated HTO feature names to retain; empty retains all features",
    )
    return parser.parse_args()


def fail(message: str) -> None:
    raise RuntimeError(message)


def check_mex_dir(path: Path, label: str) -> None:
    if not path.is_dir():
        fail(f"{label} is not a directory: {path}")
    for name in MEX_FILES:
        if not (path / name).is_file():
            fail(f"missing {label} file: {path / name}")


def read_gzip_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        return [line.rstrip("\r\n") for line in handle]


def canonical_barcode(value: str, sample_id: str) -> str:
    prefix = f"{sample_id}_"
    return value[len(prefix) :] if value.startswith(prefix) else value


def read_matrix_header(path: Path) -> tuple[str, list[str], tuple[int, int, int]]:
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\r\n")
        if not header.startswith("%%MatrixMarket matrix coordinate"):
            fail(f"{path} is not a coordinate Matrix Market file")

        comments: list[str] = []
        for line in handle:
            line = line.rstrip("\r\n")
            if line.startswith("%"):
                comments.append(line)
                continue
            if not line.strip():
                continue
            fields = line.split()
            if len(fields) < 3:
                fail(f"invalid Matrix Market dimensions in {path}")
            try:
                dimensions = tuple(int(value) for value in fields[:3])
            except ValueError:
                fail(f"invalid Matrix Market dimensions in {path}: {line}")
            return header, comments, dimensions  # type: ignore[return-value]

    fail(f"no Matrix Market dimensions found in {path}")


def iter_matrix_entries(path: Path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        handle.readline()
        dimensions_seen = False
        for line in handle:
            if line.startswith("%") or not line.strip():
                continue
            if not dimensions_seen:
                dimensions_seen = True
                continue
            fields = line.split()
            if len(fields) < 3:
                fail(f"invalid Matrix Market entry in {path}: {line!r}")
            try:
                yield int(fields[0]), int(fields[1]), fields[2]
            except ValueError:
                fail(f"invalid Matrix Market entry in {path}: {line!r}")


def feature_rows(path: Path, wanted_type: str) -> tuple[list[str], list[int]]:
    features = read_gzip_lines(path)
    selected: list[int] = []
    for index, line in enumerate(features):
        fields = line.split("\t")
        if len(fields) >= 3 and fields[2] == wanted_type:
            selected.append(index)
    return features, selected


def feature_name(line: str) -> str:
    fields = line.split("\t")
    if len(fields) < 2:
        fail(f"HTO feature row has fewer than two columns: {line!r}")
    return fields[1].strip()


def requested_hto_rows(
    features: list[str], requested: str, candidate_rows: list[int] | None = None
) -> list[int]:
    candidate_rows = list(range(len(features))) if candidate_rows is None else candidate_rows
    if not requested.strip():
        return candidate_rows

    names = [value.strip() for value in re.split(r"[|,]", requested) if value.strip()]
    if not names:
        fail("--hto-features was provided but did not contain any feature names")
    if len(names) != len(set(names)):
        fail("--hto-features contains duplicate feature names")

    name_to_rows: dict[str, list[int]] = {}
    for index in candidate_rows:
        line = features[index]
        name_to_rows.setdefault(feature_name(line), []).append(index)

    missing = sorted(set(names) - set(name_to_rows))
    if missing:
        fail(
            "requested HTO feature(s) are absent from the raw HTO MEX: "
            + ", ".join(missing)
        )

    duplicate_rows = sorted(name for name in names if len(name_to_rows[name]) != 1)
    if duplicate_rows:
        fail(
            "requested HTO feature name(s) are duplicated in the raw HTO MEX: "
            + ", ".join(duplicate_rows)
        )

    requested_set = set(names)
    return [
        index for index in candidate_rows if feature_name(features[index]) in requested_set
    ]


def validate_matrix_dimensions(path: Path, n_rows: int, n_columns: int, label: str) -> None:
    _header, _comments, dimensions = read_matrix_header(path)
    matrix_rows, matrix_columns, _entries = dimensions
    if matrix_rows != n_rows:
        fail(f"{label} matrix rows ({matrix_rows}) do not match features ({n_rows})")
    if matrix_columns != n_columns:
        fail(f"{label} matrix columns ({matrix_columns}) do not match barcodes ({n_columns})")


def write_subset_matrix(
    source: Path,
    destination: Path,
    row_map: dict[int, int] | None,
    column_map: dict[int, int],
    n_rows: int,
    n_columns: int,
) -> int:
    header, comments, dimensions = read_matrix_header(source)
    source_rows, source_columns, _source_entries = dimensions
    if source_rows < n_rows or source_columns < max(column_map, default=0):
        fail(f"{source} dimensions are smaller than the requested subset")

    selected_entries = 0
    for row, column, _value in iter_matrix_entries(source):
        if (row_map is None or row in row_map) and column in column_map:
            selected_entries += 1

    with gzip.open(destination, "wt", encoding="utf-8", newline="") as output:
        output.write(f"{header}\n")
        for comment in comments:
            output.write(f"{comment}\n")
        output.write(f"{n_rows} {n_columns} {selected_entries}\n")
        for row, column, value in iter_matrix_entries(source):
            new_row = row if row_map is None else row_map.get(row)
            new_column = column_map.get(column)
            if new_row is not None and new_column is not None:
                output.write(f"{new_row} {new_column} {value}\n")

    return selected_entries


def write_lines(path: Path, lines: list[str]) -> None:
    with gzip.open(path, "wt", encoding="utf-8", newline="") as output:
        for line in lines:
            output.write(f"{line}\n")


def source_column_map(
    source_barcodes: list[str], finalized_set: set[str], sample_id: str, label: str
) -> tuple[list[str], dict[int, int], set[str]]:
    canonical = [canonical_barcode(value, sample_id) for value in source_barcodes]
    if len(set(canonical)) != len(canonical):
        fail(f"{label} contains duplicate barcodes after sample-prefix normalization")

    selected = [
        (index + 1, value)
        for index, value in enumerate(canonical)
        if value in finalized_set
    ]
    selected_barcodes = [value for _index, value in selected]
    column_map = {old: new for new, (old, _value) in enumerate(selected, start=1)}
    extras = set(canonical) - finalized_set
    return selected_barcodes, column_map, extras


def main() -> None:
    args = parse_args()
    check_mex_dir(args.cellranger_mex, "Cell Ranger MEX")
    check_mex_dir(args.hto_mex_raw, "raw HTO MEX")
    if not args.finalized_rna.is_file():
        fail(f"finalized H5AD does not exist: {args.finalized_rna}")

    finalized = ad.read_h5ad(args.finalized_rna, backed="r")
    try:
        finalized_raw = [str(value) for value in finalized.obs_names]
    finally:
        if getattr(finalized, "file", None) is not None:
            finalized.file.close()

    finalized_barcodes = [
        canonical_barcode(value, args.sample_id) for value in finalized_raw
    ]
    if not finalized_barcodes or any(not value for value in finalized_barcodes):
        fail("finalized H5AD contains no usable cell barcodes")
    if len(set(finalized_barcodes)) != len(finalized_barcodes):
        fail("finalized H5AD contains duplicate barcodes after sample-prefix normalization")
    finalized_set = set(finalized_barcodes)

    cellranger_barcodes = read_gzip_lines(args.cellranger_mex / "barcodes.tsv.gz")
    hto_barcodes = read_gzip_lines(args.hto_mex_raw / "barcodes.tsv.gz")
    gex_features, gex_rows_zero_based = feature_rows(
        args.cellranger_mex / "features.tsv.gz", "Gene Expression"
    )
    hto_features = read_gzip_lines(args.hto_mex_raw / "features.tsv.gz")
    if not gex_rows_zero_based:
        fail("Cell Ranger MEX contains no Gene Expression features")

    if not hto_features:
        fail("raw HTO MEX contains no features")

    hto_rows_zero_based = [
        index
        for index, line in enumerate(hto_features)
        if len(line.split("\t")) >= 3 and line.split("\t")[2] == "Antibody Capture"
    ]
    if not hto_rows_zero_based:
        fail("raw HTO MEX contains no Antibody Capture features")
    hto_rows_zero_based = requested_hto_rows(
        hto_features, args.hto_features, hto_rows_zero_based
    )
    if not hto_rows_zero_based:
        fail("no requested HTO features were selected")

    validate_matrix_dimensions(
        args.cellranger_mex / "matrix.mtx.gz",
        len(gex_features),
        len(cellranger_barcodes),
        "Cell Ranger",
    )
    validate_matrix_dimensions(
        args.hto_mex_raw / "matrix.mtx.gz",
        len(hto_features),
        len(hto_barcodes),
        "raw HTO",
    )

    rna_barcodes, rna_columns, rna_extras = source_column_map(
        cellranger_barcodes, finalized_set, args.sample_id, "Cell Ranger"
    )
    hto_selected_barcodes, hto_columns, hto_extras = source_column_map(
        hto_barcodes, finalized_set, args.sample_id, "raw HTO"
    )
    rna_missing = finalized_set - set(rna_barcodes)
    hto_missing = finalized_set - set(hto_selected_barcodes)
    if rna_missing:
        fail(
            f"Cell Ranger RNA is missing {len(rna_missing)} finalized cells: "
            + ", ".join(sorted(rna_missing)[:20])
        )
    if hto_missing:
        fail(
            f"raw HTO matrix is missing {len(hto_missing)} finalized cells: "
            + ", ".join(sorted(hto_missing)[:20])
        )

    args.output_rna.mkdir(parents=True, exist_ok=True)
    args.output_hto.mkdir(parents=True, exist_ok=True)
    gex_rows = {old + 1: new + 1 for new, old in enumerate(gex_rows_zero_based)}
    write_lines(args.output_rna / "barcodes.tsv.gz", rna_barcodes)
    write_lines(
        args.output_rna / "features.tsv.gz",
        [gex_features[index] for index in gex_rows_zero_based],
    )
    write_subset_matrix(
        args.cellranger_mex / "matrix.mtx.gz",
        args.output_rna / "matrix.mtx.gz",
        gex_rows,
        rna_columns,
        len(gex_rows),
        len(rna_barcodes),
    )

    write_lines(args.output_hto / "barcodes.tsv.gz", hto_selected_barcodes)
    write_lines(
        args.output_hto / "features.tsv.gz",
        [hto_features[index] for index in hto_rows_zero_based],
    )
    hto_rows = {old + 1: new + 1 for new, old in enumerate(hto_rows_zero_based)}
    write_subset_matrix(
        args.hto_mex_raw / "matrix.mtx.gz",
        args.output_hto / "matrix.mtx.gz",
        hto_rows,
        hto_columns,
        len(hto_rows),
        len(hto_selected_barcodes),
    )

    print(f"Finalized cells: {len(finalized_set)}")
    print(f"RNA cells retained: {len(rna_barcodes)}")
    print(f"HTO cells retained: {len(hto_selected_barcodes)}")
    print(f"Extra RNA source cells discarded: {len(rna_extras)}")
    print(f"Extra HTO source cells discarded: {len(hto_extras)}")
    print(f"GEX features written: {len(gex_rows)}")
    print(f"HTO features written: {len(hto_rows)}")


if __name__ == "__main__":
    main()
