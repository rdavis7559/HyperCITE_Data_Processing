#!/usr/bin/env python3
"""Assemble per-sample RNA, ADT, HTO, and HADGE data into MuData."""

from __future__ import annotations

import argparse
import csv
import gzip
import importlib.metadata
import os
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

import anndata as ad
import h5py
import mudata as md
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread


VERSION = "1.1.3"
DEFAULT_SOUPX_LAYER = "ambient_corrected_soupx"
REQUIRED_MANIFEST_COLUMNS = (
    "sample",
    "finalized_rna",
    "adt_matrix",
)
OPTIONAL_MANIFEST_COLUMNS = (
    "hla_matrix",
    "hla_annotation",
    "hto_matrix",
    "hadge_assignments",
    "hto_features",
    "experiment_id",
    "meta_id",
    "pool_id",
    "protocol",
    "hto_enabled",
)
SAMPLE_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
COMPOSITE_SEPARATOR = "__"


class GenerationError(RuntimeError):
    """A user-correctable input or assembly error."""


def fail(message: str) -> None:
    raise GenerationError(message)


def valid_sample_name(value: str) -> bool:
    """Accept ordinary sample IDs and the Meta__Pool technical identifier."""

    if SAMPLE_PATTERN.fullmatch(value):
        return True
    parts = value.split(COMPOSITE_SEPARATOR)
    return len(parts) == 2 and all(SAMPLE_PATTERN.fullmatch(part) for part in parts)


def package_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unavailable"


def open_text(path: Path):
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def open_binary(path: Path):
    if path.name.endswith(".gz"):
        return gzip.open(path, "rb")
    return path.open("rb")


def read_lines(path: Path) -> list[str]:
    with open_text(path) as handle:
        return [line.rstrip("\r\n") for line in handle]


def read_mex_matrix(directory: Path, role: str) -> ad.AnnData:
    """Read a 10x Matrix Market directory as cells x features AnnData."""

    required = (
        directory / "matrix.mtx.gz",
        directory / "barcodes.tsv.gz",
        directory / "features.tsv.gz",
    )
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        fail(f"{role} Matrix Market directory is missing: {', '.join(missing)}")

    barcodes = read_lines(required[1])
    if not barcodes or any(not barcode for barcode in barcodes):
        fail(f"{role} barcode file is empty or contains blank barcodes: {required[1]}")
    if len(set(barcodes)) != len(barcodes):
        fail(f"{role} barcode file contains duplicate barcodes: {required[1]}")

    feature_rows: list[list[str]] = []
    with open_text(required[2]) as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if row:
                feature_rows.append(row)
    if not feature_rows or any(len(row) < 3 for row in feature_rows):
        fail(f"{role} features.tsv.gz must contain at least three tab-separated columns")

    feature_ids = [row[0] for row in feature_rows]
    if any(not feature_id for feature_id in feature_ids):
        fail(f"{role} features.tsv.gz contains blank feature IDs")
    if len(set(feature_ids)) != len(feature_ids):
        duplicates = pd.Series(feature_ids)[pd.Series(feature_ids).duplicated()].unique()
        fail(f"{role} features.tsv.gz contains duplicate feature IDs: {list(duplicates[:10])}")

    with open_binary(required[0]) as handle:
        matrix = mmread(handle)
    matrix = sparse.csr_matrix(matrix).transpose().tocsr()
    if matrix.shape != (len(barcodes), len(feature_rows)):
        fail(
            f"{role} matrix dimensions {matrix.shape} do not match "
            f"{len(barcodes)} barcodes x {len(feature_rows)} features"
        )

    var = pd.DataFrame(index=pd.Index(feature_ids, name="feature_id"))
    var["feature_name"] = [row[1] for row in feature_rows]
    var["feature_type"] = [row[2] for row in feature_rows]
    for column_index in range(3, max(len(row) for row in feature_rows)):
        var[f"feature_extra_{column_index + 1}"] = [
            row[column_index] if len(row) > column_index else "" for row in feature_rows
        ]

    return ad.AnnData(
        X=matrix,
        obs=pd.DataFrame(index=pd.Index(barcodes, name="cell_barcode")),
        var=var,
    )


def read_hla_h5(path: Path, role: str) -> ad.AnnData:
    """Read Cell Ranger raw_probe_bc_matrix.h5 as cells x probe AnnData."""
    try:
        with h5py.File(path, "r") as handle:
            matrix_group = handle["matrix"]
            shape = tuple(int(value) for value in matrix_group["shape"][()])
            counts = sparse.csc_matrix(
                (
                    matrix_group["data"][()],
                    matrix_group["indices"][()],
                    matrix_group["indptr"][()],
                ),
                shape=shape,
            ).T.tocsr()
            barcodes = [
                value.decode() if isinstance(value, bytes) else str(value)
                for value in matrix_group["barcodes"][()]
            ]
            features = matrix_group["features"]
            feature_ids = [
                value.decode() if isinstance(value, bytes) else str(value)
                for value in features["id"][()]
            ]
            feature_names = [
                value.decode() if isinstance(value, bytes) else str(value)
                for value in features["name"][()]
            ]
            feature_types_key = "feature_type" if "feature_type" in features else "feature_types"
            feature_types = [
                value.decode() if isinstance(value, bytes) else str(value)
                for value in features[feature_types_key][()]
            ]
            var = pd.DataFrame(
                {
                    "feature_name": feature_names,
                    "feature_type": feature_types,
                },
                index=pd.Index(feature_ids, name="feature_id"),
            )
            matrix = ad.AnnData(
                X=counts,
                obs=pd.DataFrame(index=pd.Index(barcodes, name="cell_barcode")),
                var=var,
            )
    except Exception as error:
        fail(f"could not read {role} probe HDF5 {path}: {error}")
    if matrix.n_vars == 0:
        fail(f"{role} HDF5 contains no probe features: {path}")
    return matrix


def add_hla_annotation(matrix: ad.AnnData, path: Path) -> ad.AnnData:
    """Join the supplied probe annotation table to HLA feature metadata."""
    try:
        annotation = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    except Exception as error:
        fail(f"could not read HLA probe annotation {path}: {error}")
    if annotation.empty or "probe_id" not in annotation.columns:
        fail(f"HLA probe annotation must be non-empty and contain a probe_id column: {path}")
    if annotation["probe_id"].duplicated().any():
        fail(f"HLA probe annotation contains duplicate probe_id values: {path}")
    annotation = annotation.set_index("probe_id")
    missing = matrix.var_names.difference(annotation.index)
    if len(missing):
        fail(f"HLA annotation is missing {len(missing)} matrix probe IDs, including {list(missing[:10])}")
    joined = annotation.reindex(matrix.var_names)
    for column in joined.columns:
        matrix.var[column] = joined[column].to_numpy()
    return matrix


def canonicalize_barcodes(barcodes: Iterable[str], sample: str) -> list[str]:
    prefix = f"{sample}_"
    return [barcode[len(prefix) :] if barcode.startswith(prefix) else barcode for barcode in barcodes]


def validate_unique(values: Iterable[str], label: str) -> list[str]:
    values = [str(value) for value in values]
    if any(not value for value in values):
        fail(f"{label} contains blank identifiers")
    series = pd.Series(values)
    duplicates = series[series.duplicated()].unique()
    if len(duplicates):
        fail(f"{label} contains duplicate identifiers: {list(duplicates[:10])}")
    return values


def ensure_unique_var_names(adata: ad.AnnData) -> None:
    """Make feature names HDF5/AnnData-safe while preserving the original names."""

    if not adata.var_names.has_duplicates:
        return
    original = pd.Index(adata.var_names.astype(str), name="original_var_name")
    if "original_var_name" not in adata.var.columns:
        adata.var["original_var_name"] = original.to_numpy()
    adata.var_names_make_unique()


def subset_to_cells(
    matrix: ad.AnnData,
    target_cells: list[str],
    sample: str,
    role: str,
) -> tuple[ad.AnnData, int]:
    source_cells = canonicalize_barcodes(map(str, matrix.obs_names), sample)
    validate_unique(source_cells, f"{role} barcodes after sample-prefix normalization")
    source_positions = {cell: index for index, cell in enumerate(source_cells)}
    missing = [cell for cell in target_cells if cell not in source_positions]
    if missing:
        preview = ", ".join(missing[:20])
        suffix = " ..." if len(missing) > 20 else ""
        fail(
            f"{role} is missing {len(missing)} finalized RNA cells for sample {sample}: "
            f"{preview}{suffix}"
        )
    selected = [source_positions[cell] for cell in target_cells]
    extras = len(set(source_cells) - set(target_cells))
    result = matrix[selected, :].copy()
    result.obs_names = pd.Index(target_cells, name="cell_barcode")
    return result, extras


def select_gene_ids(adata: ad.AnnData, label: str) -> tuple[list[str], str]:
    for column in ("gene_versions", "gene_ids", "gene_id"):
        if column in adata.var.columns:
            values = [str(value) for value in adata.var[column].tolist()]
            if all(value and value.lower() != "nan" for value in values):
                return validate_unique(values, f"{label} {column}"), column
    values = [str(value) for value in adata.var_names]
    return validate_unique(values, f"{label} var_names"), "var_names"


def add_soupx_layer(
    rna: ad.AnnData,
    soupx: ad.AnnData,
    sample: str,
    layer_name: str,
) -> tuple[int, int, str, str]:
    if layer_name not in soupx.layers:
        fail(
            f"SoupX H5AD for {sample} does not contain layer '{layer_name}'. "
            f"Available layers: {list(soupx.layers.keys())}"
        )

    target_cells = [str(value) for value in rna.obs_names]
    soupx_cells = canonicalize_barcodes(map(str, soupx.obs_names), sample)
    validate_unique(soupx_cells, "SoupX barcodes after sample-prefix normalization")
    cell_positions = {cell: index for index, cell in enumerate(soupx_cells)}
    missing_cells = [cell for cell in target_cells if cell not in cell_positions]
    if missing_cells:
        fail(
            f"SoupX is missing {len(missing_cells)} finalized RNA cells for sample {sample}: "
            f"{', '.join(missing_cells[:20])}"
        )
    cell_indices = [cell_positions[cell] for cell in target_cells]
    extra_cells = len(set(soupx_cells) - set(target_cells))

    rna_gene_ids, rna_gene_source = select_gene_ids(rna, "finalized RNA")
    soupx_gene_ids, soupx_gene_source = select_gene_ids(soupx, "SoupX")
    soupx_gene_positions = {gene: index for index, gene in enumerate(soupx_gene_ids)}
    missing_genes = [gene for gene in rna_gene_ids if gene not in soupx_gene_positions]
    if missing_genes:
        fail(
            f"SoupX is missing {len(missing_genes)} finalized RNA genes for sample {sample} "
            f"when matched by {rna_gene_source}/{soupx_gene_source}: "
            f"{', '.join(missing_genes[:20])}"
        )
    gene_indices = [soupx_gene_positions[gene] for gene in rna_gene_ids]

    layer = soupx.layers[layer_name]
    corrected = layer[cell_indices, :][:, gene_indices]
    if sparse.issparse(corrected):
        corrected = corrected.tocsr()
    else:
        corrected = np.asarray(corrected)
    if corrected.shape != rna.shape:
        fail(f"Aligned SoupX layer has dimensions {corrected.shape}, expected {rna.shape}")
    rna.layers[layer_name] = corrected
    return extra_cells, len(set(soupx_gene_ids) - set(rna_gene_ids)), rna_gene_source, soupx_gene_source


def select_antibody_features(matrix: ad.AnnData, role: str) -> ad.AnnData:
    feature_types = matrix.var["feature_type"].astype(str)
    normalized = feature_types.str.strip().str.lower()
    antibody_mask = normalized.eq("antibody capture").to_numpy()
    gex_mask = normalized.eq("gene expression").to_numpy()

    if role == "ADT":
        if not gex_mask.any() or not antibody_mask.any():
            fail(
                "ADT input must contain both Gene Expression and Antibody Capture "
                f"features; found {sorted(feature_types.unique().tolist())}"
            )
    elif role == "HTO":
        if not antibody_mask.any():
            fail(
                "HTO input must contain Antibody Capture features; "
                f"found {sorted(feature_types.unique().tolist())}"
            )
    else:
        fail(f"Unknown modality role: {role}")

    selected = matrix[:, antibody_mask].copy()
    feature_ids = [str(value) for value in selected.var_names]
    feature_names = [str(value) for value in selected.var["feature_name"].tolist()]
    validate_unique(feature_names, f"{role} feature names")
    selected.var["feature_id"] = feature_ids
    selected.var_names = pd.Index(feature_names, name="feature_name")
    ensure_unique_var_names(selected)
    return selected


def select_hto_features(matrix: ad.AnnData, requested: str, sample: str) -> ad.AnnData:
    """Restrict HTO data to the tags declared for this pool."""

    if not requested.strip():
        return matrix

    names = [value.strip() for value in re.split(r"[|,]", requested) if value.strip()]
    if not names or len(names) != len(set(names)):
        fail(f"invalid or duplicate HTO feature list for sample {sample}: {requested}")

    feature_names = matrix.var["feature_name"].astype(str)
    duplicated = feature_names[feature_names.duplicated()].unique().tolist()
    if duplicated:
        fail(
            f"HTO feature names are duplicated for sample {sample}: "
            + ", ".join(map(str, duplicated[:20]))
        )

    missing = sorted(set(names) - set(feature_names))
    if missing:
        fail(
            f"HTO matrix is missing declared feature(s) for sample {sample}: "
            + ", ".join(missing)
        )

    selected = matrix[:, feature_names.isin(names)].copy()
    if selected.n_vars != len(names):
        fail(f"HTO feature selection produced an unexpected feature count for sample {sample}")
    return selected


def read_hadge_assignments(
    path: Path, target_cells: list[str], sample: str
) -> tuple[pd.DataFrame, int]:
    try:
        assignments = pd.read_csv(path, dtype=str, keep_default_na=False)
    except Exception as error:  # pragma: no cover - pandas supplies the detail
        fail(f"Could not read HADGE assignment CSV {path}: {error}")
    if "Barcode" not in assignments.columns:
        fail(f"HADGE assignment CSV lacks required Barcode column: {path}")
    hadge_barcodes = canonicalize_barcodes(assignments.pop("Barcode").astype(str), sample)
    validate_unique(hadge_barcodes, "HADGE assignment barcodes after sample-prefix normalization")
    assignments.index = pd.Index(hadge_barcodes, name="cell_barcode")
    if assignments.columns.duplicated().any():
        fail(f"HADGE assignment CSV contains duplicate column names: {path}")
    assignments.columns = [f"hadge_{column}" for column in assignments.columns]
    extra = len(set(assignments.index) - set(target_cells))
    assignments = assignments.reindex(target_cells)
    return assignments, extra


def read_manifest(path: Path) -> list[dict[str, str]]:
    try:
        with path.open("r", newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames is None:
                fail(f"Manifest is empty: {path}")
            fieldnames = set(reader.fieldnames)
            missing_columns = [column for column in REQUIRED_MANIFEST_COLUMNS if column not in fieldnames]
            if "sample" in missing_columns and "sample_id" in fieldnames:
                missing_columns.remove("sample")
            if missing_columns:
                fail(f"Manifest is missing required columns: {', '.join(missing_columns)}")
            rows = list(reader)
    except OSError as error:
        fail(f"Could not read manifest {path}: {error}")

    if not rows:
        fail(f"Manifest contains no sample rows: {path}")

    seen_samples: set[str] = set()
    normalized_rows: list[dict[str, str]] = []
    for row_number, row in enumerate(rows, start=2):
        if not (row.get("sample") or "").strip() and (row.get("sample_id") or "").strip():
            row["sample"] = row["sample_id"]
        values = {
            column: (row.get(column) or "").strip()
            for column in (*REQUIRED_MANIFEST_COLUMNS, *OPTIONAL_MANIFEST_COLUMNS)
        }
        sample = values["sample"]
        if not valid_sample_name(sample):
            fail(
                f"Invalid sample '{sample}' on manifest line {row_number}; "
                "use letters, numbers, dot, underscore, and hyphen, or Meta__Pool format"
            )
        if sample in seen_samples:
            fail(f"Duplicate sample in manifest: {sample}")
        seen_samples.add(sample)
        values["experiment_id"] = values["experiment_id"] or sample
        values["meta_id"] = values["meta_id"] or "NA"
        values["pool_id"] = values["pool_id"] or "NA"
        values["protocol"] = values["protocol"] or "universal"
        values["hto_enabled"] = values["hto_enabled"].lower() or (
            "true" if values["hto_matrix"] or values["hadge_assignments"] else "false"
        )
        if values["hto_enabled"] not in {"true", "false"}:
            fail(f"hto_enabled must be true or false for sample {sample}")
        if values["hto_enabled"] == "true" and (not values["hto_matrix"] or not values["hadge_assignments"]):
            fail(f"HTO-enabled sample {sample} requires hto_matrix and hadge_assignments")
        if values["hto_enabled"] == "false" and (values["hto_matrix"] or values["hadge_assignments"]):
            fail(f"HTO-disabled sample {sample} cannot provide HTO/HADGE inputs")
        for identifier in (values["experiment_id"], values["meta_id"], values["pool_id"]):
            if COMPOSITE_SEPARATOR in identifier:
                fail(f"Identifiers cannot contain reserved separator '__': {identifier}")
        for column in (*REQUIRED_MANIFEST_COLUMNS[1:], "hto_matrix", "hadge_assignments"):
            if not values[column]:
                if column in {"hto_matrix", "hadge_assignments"}:
                    continue
                fail(f"Blank {column} for sample {sample} on manifest line {row_number}")
        for column in REQUIRED_MANIFEST_COLUMNS[1:]:
            if not values[column]:
                fail(f"Blank {column} for sample {sample} on manifest line {row_number}")
            values[column] = str(Path(values[column]).expanduser().resolve(strict=True))
        for column in ("hto_matrix", "hadge_assignments"):
            if values[column]:
                values[column] = str(Path(values[column]).expanduser().resolve(strict=True))
        if values["hla_matrix"]:
            values["hla_matrix"] = str(Path(values["hla_matrix"]).expanduser().resolve(strict=True))
        normalized_rows.append(values)
    return normalized_rows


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


def validate_paths(rows: list[dict[str, str]]) -> None:
    for row in rows:
        for column in REQUIRED_MANIFEST_COLUMNS[1:]:
            path = Path(row[column])
            if column == "adt_matrix":
                if not path.is_dir():
                    fail(f"{column} is not a directory for {row['sample']}: {path}")
            elif not path.is_file():
                fail(f"{column} is not a file for {row['sample']}: {path}")
        for column in ("hto_matrix",):
            if row[column] and not Path(row[column]).is_dir():
                fail(f"{column} is not a directory for {row['sample']}: {row[column]}")
        if row["hla_matrix"] and not Path(row["hla_matrix"]).is_file():
            fail(f"hla_matrix is not a file for {row['sample']}: {row['hla_matrix']}")
        if row["hla_annotation"] and not Path(row["hla_annotation"]).is_file():
            fail(f"hla_annotation is not a file for {row['sample']}: {row['hla_annotation']}")
        if row["hadge_assignments"] and not Path(row["hadge_assignments"]).is_file():
            fail(f"hadge_assignments is not a file for {row['sample']}: {row['hadge_assignments']}")


def build_sample(row: dict[str, str], output_path: Path, soupx_layer: str) -> dict[str, object]:
    sample = row["sample"]
    print(f"[{sample}] Reading finalized RNA", flush=True)
    rna = ad.read_h5ad(row["finalized_rna"])
    original_cells = validate_unique(map(str, rna.obs_names), f"finalized RNA cell IDs for {sample}")
    canonical_cells = canonicalize_barcodes(original_cells, sample)
    validate_unique(canonical_cells, f"finalized RNA canonical cell IDs for {sample}")
    rna.obs_names = pd.Index(canonical_cells, name="cell_barcode")
    rna.obs["original_cell_id"] = original_cells
    rna.obs["original_barcode"] = canonical_cells

    soupx_extra_cells = 0
    soupx_extra_genes = 0
    rna_gene_source = ""
    soupx_gene_source = ""
    ambient_layer = ""
    if row.get("soupx_h5ad", ""):
        print(f"[{sample}] Reading ambient-correction H5AD", flush=True)
        soupx = ad.read_h5ad(row["soupx_h5ad"])
        if soupx_layer in soupx.layers:
            ambient_layer = soupx_layer
        else:
            candidates = sorted(
                name for name in soupx.layers if str(name).startswith("ambient_corrected_")
            )
            if len(candidates) == 1:
                ambient_layer = candidates[0]
            else:
                fail(
                    f"Ambient-correction H5AD for {sample} does not contain '{soupx_layer}' "
                    f"or exactly one ambient_corrected_* layer; available layers: {list(soupx.layers)}"
                )
        soupx_extra_cells, soupx_extra_genes, rna_gene_source, soupx_gene_source = add_soupx_layer(
            rna, soupx, sample, ambient_layer
        )
    else:
        print(f"[{sample}] No ambient-correction H5AD; retaining finalized RNA", flush=True)
    ensure_unique_var_names(rna)

    print(f"[{sample}] Reading ADT Matrix Market", flush=True)
    adt_all = select_antibody_features(read_mex_matrix(Path(row["adt_matrix"]), "ADT"), "ADT")
    adt, adt_extra_cells = subset_to_cells(adt_all, canonical_cells, sample, "ADT")
    adt.var["modality"] = "ADT"

    hto_extra_cells = 0
    hadge_extra_cells = 0
    modalities = {"rna": rna, "adt": adt}
    hla_extra_cells = 0
    if row["hla_matrix"]:
        print(f"[{sample}] Reading HLA probe matrix", flush=True)
        hla_all = read_hla_h5(Path(row["hla_matrix"]), "HLA")
        if not row["hla_annotation"]:
            fail(f"HLA sample {sample} requires hla_annotation")
        hla_all = add_hla_annotation(hla_all, Path(row["hla_annotation"]))
        hla, hla_extra_cells = subset_to_cells(hla_all, canonical_cells, sample, "HLA")
        hla.var["modality"] = "HLA"
        modalities["hla"] = hla
    if row["hto_enabled"] == "true":
        print(f"[{sample}] Reading HTO Matrix Market", flush=True)
        hto_all = select_antibody_features(read_mex_matrix(Path(row["hto_matrix"]), "HTO"), "HTO")
        hto_all = select_hto_features(hto_all, row["hto_features"], sample)
        hto, hto_extra_cells = subset_to_cells(hto_all, canonical_cells, sample, "HTO")
        hto.var["modality"] = "HTO"
        modalities["hto"] = hto

        print(f"[{sample}] Reading HADGE assignments", flush=True)
        hadge, hadge_extra_cells = read_hadge_assignments(
            Path(row["hadge_assignments"]), canonical_cells, sample
        )
        rna.obs = rna.obs.join(hadge, how="left")

    experiment_id = row["experiment_id"]
    meta_id = row["meta_id"]
    pool_id = row["pool_id"]
    # Apply the same identifiers to the actual modality objects before constructing MuData.
    global_ids = pd.Index(
        [
            COMPOSITE_SEPARATOR.join(
                (experiment_id, meta_id, pool_id, "pool" if row["hto_enabled"] == "true" else sample, barcode)
            )
            for barcode in canonical_cells
        ],
        name="cell_id",
    )
    rna.obs_names = global_ids
    adt.obs_names = global_ids
    if "hla" in modalities:
        modalities["hla"].obs_names = global_ids
    if "hto" in modalities:
        modalities["hto"].obs_names = global_ids
    md.set_options(pull_on_update=False)
    mdata = md.MuData(modalities)
    mdata.update()
    # RNA QC and HADGE columns belong to the RNA modality and are not
    # guaranteed to be promoted to top-level MuData.obs by update() in MuData
    # 0.3.x. Keep an explicit top-level copy of every RNA observation column
    # so cell-level metadata survives write/read round trips and remains
    # available to downstream consumers such as Seurat.
    for column in rna.obs.columns:
        mdata.obs[column] = rna.obs[column].reindex(mdata.obs_names)
    mdata.obs["experiment_id"] = experiment_id
    mdata.obs["meta_id"] = meta_id
    mdata.obs["pool_id"] = pool_id
    mdata.obs["sample_id"] = pd.NA if row["hto_enabled"] == "true" else sample
    mdata.uns["mudata_generation"] = {
        "module_version": VERSION,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "sample": sample,
        "experiment_id": experiment_id,
        "meta_id": meta_id,
        "pool_id": pool_id,
        "protocol": row["protocol"],
        "hto_enabled": row["hto_enabled"] == "true",
        "finalized_rna": row["finalized_rna"],
        "soupx_h5ad": row.get("soupx_h5ad", "") or None,
        "soupx_layer": ambient_layer or None,
        "adt_matrix": row["adt_matrix"],
        "hla_matrix": row["hla_matrix"] or None,
        "hla_annotation": row["hla_annotation"] or None,
        "hto_matrix": row["hto_matrix"],
        "hto_features": row["hto_features"] or None,
        "hadge_assignments": row["hadge_assignments"] or None,
        "barcode_normalization": f"remove exact {sample}_ prefix; preserve 10x suffix",
        "rna_gene_match_finalized": rna_gene_source,
        "rna_gene_match_soupx": soupx_gene_source or None,
        "finalized_cells": int(len(canonical_cells)),
        "soupx_extra_cells": int(soupx_extra_cells),
        "soupx_extra_genes": int(soupx_extra_genes),
        "adt_extra_cells": int(adt_extra_cells),
        "hla_extra_cells": int(hla_extra_cells),
        "hto_extra_cells": int(hto_extra_cells),
        "hadge_extra_cells": int(hadge_extra_cells),
        "software_anndata": package_version("anndata"),
        "software_mudata": package_version("mudata"),
        "software_pandas": package_version("pandas"),
        "software_scipy": package_version("scipy"),
    }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    make_hdf5_safe(mdata)
    with tempfile.NamedTemporaryFile(
        prefix=f".{sample}.", suffix=".h5mu", dir=output_path.parent, delete=False
    ) as temporary:
        temporary_path = Path(temporary.name)
    try:
        mdata.write_h5mu(temporary_path)
        check = md.read_h5mu(temporary_path)
        expected_modalities = {"rna", "adt"}
        if row["hla_matrix"]:
            expected_modalities.add("hla")
        if row["hto_enabled"] == "true":
            expected_modalities.add("hto")
        if set(check.mod.keys()) != expected_modalities:
            fail(f"Written MuData has modalities {set(check.mod.keys())}, expected {expected_modalities}")
        if check.n_obs != len(canonical_cells):
            fail(f"Written MuData has {check.n_obs} cells, expected {len(canonical_cells)}")
        if ambient_layer and ambient_layer not in check["rna"].layers:
            fail(f"Written MuData is missing RNA layer '{ambient_layer}'")
        missing_rna_columns = [column for column in rna.obs.columns if column not in check.obs.columns]
        if missing_rna_columns:
            fail(
                "Written MuData is missing RNA observation columns: "
                + ", ".join(missing_rna_columns)
            )
        os.replace(temporary_path, output_path)
    finally:
        if temporary_path.exists():
            temporary_path.unlink()

    hto_features = modalities["hto"].n_vars if "hto" in modalities else 0
    hla_features = modalities["hla"].n_vars if "hla" in modalities else 0
    print(
        f"[{sample}] Created {output_path} "
        f"({len(canonical_cells)} cells; RNA {rna.n_vars}, ADT {adt.n_vars}, HLA {hla_features}, HTO {hto_features}; "
        f"extra cells ambient={soupx_extra_cells}, ADT={adt_extra_cells}, "
        f"HLA={hla_extra_cells}, HTO={hto_extra_cells}, HADGE={hadge_extra_cells})",
        flush=True,
    )
    return {
        "sample": sample,
        "status": "PASS",
        "cells": len(canonical_cells),
        "rna_features": rna.n_vars,
        "adt_features": adt.n_vars,
        "hto_features": modalities["hto"].n_vars if "hto" in modalities else "",
        "hla_features": hla_features,
        "modalities": ",".join(sorted(modalities)),
        "rna_layers": ",".join(sorted(map(str, rna.layers.keys()))),
        "extra_soupx": soupx_extra_cells,
        "extra_adt": adt_extra_cells,
        "extra_hto": hto_extra_cells,
        "extra_hla": hla_extra_cells,
        "extra_hadge": hadge_extra_cells,
        "message": "",
    }


def write_multiqc(report_dir: Path, summaries: list[dict[str, object]], manifest: Path) -> None:
    report_dir.mkdir(parents=True, exist_ok=True)
    summary = report_dir / "mudata_generation_summary.tsv"
    fields = [
        "sample", "status", "cells", "rna_features", "adt_features", "hla_features", "hto_features",
        "modalities", "rna_layers", "extra_soupx", "extra_adt", "extra_hla", "extra_hto",
        "extra_hadge", "message",
    ]
    with summary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in summaries:
            writer.writerow({field: row.get(field, "") for field in fields})
    versions = report_dir / "software_versions.tsv"
    with versions.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["software", "version"])
        writer.writerows([
            ("mudata_generation", VERSION),
            ("python", sys.version.split()[0]),
            ("anndata", package_version("anndata")),
            ("mudata", package_version("mudata")),
            ("numpy", package_version("numpy")),
            ("pandas", package_version("pandas")),
            ("scipy", package_version("scipy")),
            ("manifest", str(manifest)),
        ])
    config = report_dir / "multiqc_config.yml"
    config.write_text(
        """custom_data:\n  mudata_generation_summary:\n    file_format: 'tsv'\n    section_name: 'MuData generation'\n    plot_type: 'table'\n    headers:\n      status:\n        title: 'Status'\n      cells:\n        title: 'Cells'\n      modalities:\n        title: 'Modalities'\n      rna_layers:\n        title: 'RNA layers'\n      extra_soupx:\n        title: 'Extra SoupX cells'\n      extra_adt:\n        title: 'Extra ADT cells'\n      extra_hto:\n        title: 'Extra HTO cells'\n      extra_hadge:\n        title: 'Extra HADGE cells'\n      message:\n        title: 'Message'\n  mudata_generation_versions:\n    file_format: 'tsv'\n    section_name: 'MuData generation software'\n    plot_type: 'table'\nsp:\n  mudata_generation_summary:\n    fn: 'mudata_generation_summary.tsv'\n  mudata_generation_versions:\n    fn: 'software_versions.tsv'\n""",
        encoding="utf-8",
    )
    if shutil.which("multiqc"):
        result = subprocess.run(
            ["multiqc", str(report_dir), "--config", str(config), "--outdir", str(report_dir),
             "--filename", "mudata_generation_multiqc_report.html", "--title", "MuData generation", "--no-ansi", "--force"],
            check=False,
        )
        if result.returncode != 0:
            print("WARNING: MultiQC failed; TSV audit files were retained", file=sys.stderr)
    else:
        print("WARNING: multiqc executable unavailable; TSV audit files were retained", file=sys.stderr)


def parse_args(argv: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Assemble per-sample finalized RNA, SoupX, ADT, HTO, and HADGE data into MuData."
    )
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--soupx-layer", default=DEFAULT_SOUPX_LAYER)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--version", action="version", version=VERSION)
    args = parser.parse_args(argv)
    if args.manifest is None or args.output_dir is None:
        parser.error("--manifest and --output-dir are required")
    return args


def main(argv: list[str] | None = None) -> int:
    try:
        args = parse_args(argv or sys.argv[1:])
        manifest = args.manifest.expanduser().resolve(strict=True)
        output_root = args.output_dir.expanduser().resolve()
        output_dir = output_root / "processed_objects"
        rows = read_manifest(manifest)
        validate_paths(rows)

        outputs = [
            output_dir / (
                f"{row['meta_id']}{COMPOSITE_SEPARATOR}{row['pool_id']}.h5mu"
                if row["hto_enabled"] == "true"
                else f"{row['sample']}.h5mu"
            )
            for row in rows
        ]
        if len(outputs) != len(set(outputs)):
            fail("manifest rows resolve to duplicate MuData output names; use one row per sample/pool")
        conflicts = [str(path) for path in outputs if path.exists()]
        if conflicts and not args.overwrite:
            fail(
                "Output file(s) already exist; use --overwrite to replace them:\n  "
                + "\n  ".join(conflicts)
            )

        print(f"Processing {len(rows)} sample(s)", flush=True)
        summaries = []
        for row, output_path in zip(rows, outputs):
            summaries.append(build_sample(row, output_path, args.soupx_layer))
        write_multiqc(output_dir / "mudata_generation" / "multiqc", summaries, manifest)
        print(f"Completed {len(rows)} sample(s). Output directory: {output_dir}", flush=True)
        return 0
    except GenerationError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1
    except Exception as error:  # keep unexpected tracebacks actionable in the container log
        print(f"ERROR: unexpected MuData generation failure: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
