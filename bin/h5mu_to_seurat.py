#!/usr/bin/env python3
"""Convert every H5MU file in a directory to a Seurat RDS object.

The Python side reads MuData and exports a temporary, explicit interchange
directory.  The R side consumes that directory and constructs the Seurat
object.  Keeping the two stages separate makes the matrix orientation and
layer mapping auditable without relying on an H5MU-to-Seurat bridge package.
"""

from __future__ import annotations

import argparse
import csv
import importlib.metadata
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
from collections import OrderedDict
from pathlib import Path

import mudata as md
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse


VERSION = "1.0.2"
REPORT_NAME = "h5mu_to_seurat_multiqc_report.html"
DATA_DIR_NAME = "h5mu_to_seurat_multiqc_data"
NA_SENTINEL = "__NA__"
SAFE_SAMPLE_RE = re.compile(r"^[^/\\]+$")


def fail(message: str) -> None:
    raise RuntimeError(message)


def package_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unavailable"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Convert top-level and Samples/ .h5mu inputs to Seurat .seurat.rds files and create a MultiQC report."
    )
    parser.add_argument("--version", action="version", version=VERSION)
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument(
        "--report-dir",
        type=Path,
        help="Directory for the module MultiQC report; defaults to ../h5mu_to_seurat/multiqc.",
    )
    parser.add_argument("--overwrite", action="store_true")
    return parser.parse_args()


def validate_input_directory(path: Path) -> Path:
    if not path.exists():
        fail(f"input directory does not exist: {path}")
    if not path.is_dir():
        fail(f"input path is not a directory: {path}")
    return path.resolve()


def validate_output_conflicts(
    input_dir: Path, report_dir: Path, inputs: list[Path], overwrite: bool
) -> None:
    targets = [p.with_suffix(".seurat.rds") for p in inputs]
    targets.extend([report_dir / REPORT_NAME, report_dir / DATA_DIR_NAME])
    conflicts = [str(path) for path in targets if path.exists()]
    if conflicts and not overwrite:
        fail(
            "output already exists; rerun with --overwrite or remove the existing output(s):\n"
            + "\n".join(f"  {path}" for path in conflicts)
        )


def discover_inputs(input_dir: Path) -> list[Path]:
    discovered = {
        path.resolve()
        for path in input_dir.iterdir()
        if path.is_file() and path.name.endswith(".h5mu")
    }
    samples_dir = input_dir / "Samples"
    if samples_dir.is_dir():
        discovered.update(
            path.resolve()
            for path in samples_dir.rglob("*.h5mu")
            if path.is_file()
        )
    inputs = sorted(
        discovered,
        key=lambda path: path.relative_to(input_dir).as_posix(),
    )
    if not inputs:
        fail(f"no .h5mu files found in input directory or its Samples/ subdirectory: {input_dir}")
    return inputs


def as_dense_or_sparse(matrix):
    if scipy.sparse.issparse(matrix):
        return matrix.tocoo()
    return scipy.sparse.coo_matrix(np.asarray(matrix))


def write_matrix(path: Path, matrix, row_count: int, column_count: int, label: str) -> None:
    converted = as_dense_or_sparse(matrix)
    if converted.shape != (row_count, column_count):
        fail(
            f"{label} has dimensions {converted.shape}, expected "
            f"({row_count}, {column_count})"
        )
    scipy.io.mmwrite(str(path), converted)


def classify_series(series: pd.Series) -> str:
    dtype = series.dtype
    if pd.api.types.is_bool_dtype(dtype):
        return "logical"
    if pd.api.types.is_integer_dtype(dtype):
        return "integer"
    if pd.api.types.is_float_dtype(dtype):
        return "numeric"
    return "character"


def scalar_to_text(value, kind: str) -> str:
    if pd.isna(value):
        return NA_SENTINEL
    if kind == "logical":
        return "TRUE" if bool(value) else "FALSE"
    if kind == "integer":
        return str(int(value))
    if kind == "numeric":
        return repr(float(value))
    return str(value)


def write_obs(obs: pd.DataFrame, output_path: Path, schema_path: Path) -> None:
    if not obs.index.is_unique:
        fail("top-level MuData observation identifiers are not unique")
    schema: OrderedDict[str, str] = OrderedDict()
    rows: dict[str, list[str]] = {}
    for column in map(str, obs.columns):
        if column in schema:
            fail(f"duplicate top-level observation column: {column}")
        series = obs[column]
        kind = classify_series(series)
        schema[column] = kind
        rows[column] = [scalar_to_text(value, kind) for value in series.tolist()]

    with output_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["cell_id", *schema.keys()])
        for row_index, cell_id in enumerate(map(str, obs.index)):
            writer.writerow([cell_id, *(rows[column][row_index] for column in schema)])
    schema_path.write_text(json.dumps(schema, indent=2) + "\n")


def write_var(var: pd.DataFrame, var_names: list[str], output_path: Path) -> None:
    if len(var_names) != len(set(var_names)):
        fail(f"duplicate feature identifiers in modality: {output_path.parent.name}")
    if len(var.index) != len(var_names):
        fail(f"feature metadata length does not match feature identifiers: {output_path}")

    columns = [str(column) for column in var.columns]
    if len(columns) != len(set(columns)):
        fail(f"duplicate feature metadata column names in {output_path}")

    with output_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id", *columns])
        for row_index, feature_id in enumerate(var_names):
            values = []
            for column in var.columns:
                value = var.iloc[row_index][column]
                values.append(NA_SENTINEL if pd.isna(value) else str(value))
            writer.writerow([feature_id, *values])


def align_modality(modality_name: str, modality, cell_ids: list[str]):
    modality_cells = list(map(str, modality.obs_names))
    if len(modality_cells) != len(set(modality_cells)):
        fail(f"modality {modality_name} has duplicate cell identifiers")
    index_by_cell = {cell: index for index, cell in enumerate(modality_cells)}
    missing = [cell for cell in cell_ids if cell not in index_by_cell]
    extra = [cell for cell in modality_cells if cell not in set(cell_ids)]
    if missing or extra:
        details = []
        if missing:
            details.append(f"missing {len(missing)} top-level cells")
        if extra:
            details.append(f"contains {len(extra)} extra cells")
        fail(f"modality {modality_name} cell identifiers do not match top-level MuData: " + "; ".join(details))
    return [index_by_cell[cell] for cell in cell_ids]


def export_h5mu(input_path: Path, stage: Path) -> tuple[int, list[str], list[str]]:
    md.set_options(pull_on_update=False)
    mdata = md.read_h5mu(input_path)
    cell_ids = list(map(str, mdata.obs_names))
    if not cell_ids or len(cell_ids) != len(set(cell_ids)):
        fail("top-level MuData must have nonempty, unique observation identifiers")
    if not mdata.mod:
        fail("H5MU contains no modalities")

    obs = mdata.obs.copy()
    obs.index = cell_ids
    write_obs(obs, stage / "obs.tsv", stage / "obs_schema.json")

    manifest_rows: list[dict[str, str]] = []
    layer_summary: list[str] = []
    top_cell_set = set(cell_ids)
    for modality_name in sorted(map(str, mdata.mod.keys())):
        modality = mdata.mod[modality_name]
        indices = align_modality(modality_name, modality, cell_ids)
        feature_ids = list(map(str, modality.var_names))
        if len(feature_ids) != len(set(feature_ids)):
            fail(f"modality {modality_name} has duplicate feature identifiers")
        modality_dir = stage / "modalities" / modality_name
        modality_dir.mkdir(parents=True, exist_ok=True)
        var_path = modality_dir / "var.tsv"
        write_var(modality.var.copy(), feature_ids, var_path)

        x = modality.X[indices, :]
        x_path = modality_dir / "counts.mtx"
        write_matrix(x_path, x.T, len(feature_ids), len(cell_ids), f"{modality_name} X")
        manifest_rows.append(
            {
                "modality": modality_name,
                "layer": "counts",
                "source": "X",
                "matrix": str(x_path.relative_to(stage)),
                "var": str(var_path.relative_to(stage)),
            }
        )
        layer_summary.append(f"{modality_name}:counts")

        for layer_name in sorted(map(str, modality.layers.keys())):
            if layer_name == "counts":
                fail(
                    f"modality {modality_name} has an AnnData layer named 'counts'; "
                    "X is exported as the Seurat counts layer and collisions are not overwritten"
                )
            layer_matrix = modality.layers[layer_name][indices, :]
            layer_path = modality_dir / f"layer_{len(layer_summary):04d}.mtx"
            write_matrix(
                layer_path,
                layer_matrix.T,
                len(feature_ids),
                len(cell_ids),
                f"{modality_name} layer {layer_name}",
            )
            manifest_rows.append(
                {
                    "modality": modality_name,
                    "layer": layer_name,
                    "source": "layer",
                    "matrix": str(layer_path.relative_to(stage)),
                    "var": str(var_path.relative_to(stage)),
                }
            )
            layer_summary.append(f"{modality_name}:{layer_name}")

    with (stage / "manifest.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["modality", "layer", "source", "matrix", "var"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(manifest_rows)

    if top_cell_set != set(cell_ids):
        fail("internal cell identifier validation failed")
    return len(cell_ids), sorted(map(str, mdata.mod.keys())), layer_summary


def r_software_versions() -> dict[str, str]:
    expression = r'''
packages <- c("Seurat", "SeuratObject", "SingleCellExperiment", "anndataR", "rhdf5", "Matrix", "jsonlite")
cat("R\t", as.character(getRversion()), "\n", sep = "")
for (package in packages) {
  value <- tryCatch(as.character(packageVersion(package)), error = function(e) "unavailable")
  cat(package, "\t", value, "\n", sep = "")
}
'''
    try:
        result = subprocess.run(
            ["Rscript", "--vanilla", "-e", expression],
            check=False,
            capture_output=True,
            text=True,
        )
    except OSError:
        return {"R": "unavailable", "Seurat": "unavailable", "SeuratObject": "unavailable", "SingleCellExperiment": "unavailable", "anndataR": "unavailable", "rhdf5": "unavailable", "Matrix": "unavailable", "jsonlite": "unavailable"}
    versions = {}
    for line in result.stdout.splitlines():
        if "\t" in line:
            key, value = line.split("\t", 1)
            versions[key] = value
    for package in ["R", "Seurat", "SeuratObject", "SingleCellExperiment", "anndataR", "rhdf5", "Matrix", "jsonlite"]:
        versions.setdefault(package, "unavailable")
    return versions


def write_report_inputs(report_stage: Path, rows: list[dict[str, object]], r_versions: dict[str, str]) -> Path:
    report_stage.mkdir(parents=True, exist_ok=True)
    summary_path = report_stage / "conversion_summary.tsv"
    summary_fields = [
        "sample",
        "status",
        "input_h5mu",
        "output_seurat_rds",
        "n_cells",
        "modalities",
        "layers",
        "error",
    ]
    with summary_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in summary_fields})

    versions = OrderedDict(
        [
            ("module", VERSION),
            ("python", platform.python_version()),
            ("anndata", package_version("anndata")),
            ("mudata", package_version("mudata")),
            ("numpy", package_version("numpy")),
            ("pandas", package_version("pandas")),
            ("scipy", package_version("scipy")),
            ("multiqc", package_version("multiqc")),
            *[(f"R {key}", value) for key, value in r_versions.items()],
        ]
    )
    versions_path = report_stage / "software_versions.tsv"
    with versions_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["software", "version"])
        writer.writerows(versions.items())

    config_path = report_stage / "multiqc_config.yml"
    config_path.write_text(
        """custom_data:
  h5mu_to_seurat_conversion:
    file_format: 'tsv'
    section_name: 'H5MU to Seurat conversion'
    description: 'One row per H5MU input; failures are retained in the table.'
    plot_type: 'table'
    headers:
      status:
        title: 'Status'
      n_cells:
        title: 'Cells'
      modalities:
        title: 'Modalities'
      layers:
        title: 'Converted layers'
      error:
        title: 'Error'
  h5mu_to_seurat_versions:
    file_format: 'tsv'
    section_name: 'H5MU to Seurat software versions'
    plot_type: 'table'
    headers:
      software:
        title: 'Software'
      version:
        title: 'Version'
sp:
  h5mu_to_seurat_conversion:
    fn: 'conversion_summary.tsv'
  h5mu_to_seurat_versions:
    fn: 'software_versions.tsv'
data_dir_name: '"""
        + DATA_DIR_NAME
        + "'\n"
    )
    return config_path


def run_multiqc(report_dir: Path, report_stage: Path, config_path: Path, overwrite: bool) -> None:
    command = [
        "multiqc",
        str(report_stage),
        "--config",
        str(config_path),
        "--outdir",
        str(report_dir),
        "--filename",
        REPORT_NAME,
        "--title",
        "H5MU to Seurat conversion",
        "--no-ansi",
    ]
    if overwrite:
        command.append("--force")
    result = subprocess.run(command, check=False)
    if result.returncode != 0:
        fail(f"MultiQC failed with exit code {result.returncode}")


def convert_one(input_path: Path, overwrite: bool) -> dict[str, object]:
    sample = input_path.name[: -len(".h5mu")]
    if not SAFE_SAMPLE_RE.match(sample) or not sample:
        return {
            "sample": sample or input_path.name,
            "status": "FAIL",
            "input_h5mu": str(input_path),
            "output_seurat_rds": str(input_path.with_suffix(".seurat.rds")),
            "n_cells": "",
            "modalities": "",
            "layers": "",
            "error": "invalid sample identifier derived from input filename",
        }

    output_path = input_path.with_suffix(".seurat.rds")
    try:
        # The final RDS is written into the bind-mounted input directory. Keep
        # the temporary conversion directory on that same filesystem so the
        # final rename remains atomic and does not fail with EXDEV when /tmp is
        # a different Docker mount/filesystem.
        with tempfile.TemporaryDirectory(
            prefix=f".h5mu_to_seurat_{sample}_",
            dir=str(input_path.parent),
        ) as temporary:
            stage = Path(temporary) / "stage"
            stage.mkdir()
            n_cells, modalities, layers = export_h5mu(input_path, stage)
            temporary_output = Path(temporary) / output_path.name
            command = [
                "Rscript",
                "--vanilla",
                "/usr/local/bin/h5mu_to_seurat.R",
                "--manifest",
                str(stage / "manifest.tsv"),
                "--obs",
                str(stage / "obs.tsv"),
                "--obs-schema",
                str(stage / "obs_schema.json"),
                "--output",
                str(temporary_output),
                "--sample",
                sample,
            ]
            result = subprocess.run(command, check=False)
            if result.returncode != 0:
                fail(f"R conversion failed with exit code {result.returncode}")
            if not temporary_output.is_file():
                fail("R conversion completed without creating the expected RDS output")
            os.replace(temporary_output, output_path)
            return {
                "sample": sample,
                "status": "PASS",
                "input_h5mu": str(input_path),
                "output_seurat_rds": str(output_path),
                "n_cells": n_cells,
                "modalities": ", ".join(modalities),
                "layers": ", ".join(layers),
                "error": "",
            }
    except Exception as error:  # noqa: BLE001 - continue the batch and report the sample failure
        if output_path.exists() and not overwrite:
            return {
                "sample": sample,
                "status": "FAIL",
                "input_h5mu": str(input_path),
                "output_seurat_rds": str(output_path),
                "n_cells": "",
                "modalities": "",
                "layers": "",
                "error": str(error),
            }
        return {
            "sample": sample,
            "status": "FAIL",
            "input_h5mu": str(input_path),
            "output_seurat_rds": str(output_path),
            "n_cells": "",
            "modalities": "",
            "layers": "",
            "error": str(error),
        }


def main() -> int:
    args = parse_args()
    try:
        input_dir = validate_input_directory(args.input_dir)
        inputs = discover_inputs(input_dir)
        report_dir = (
            args.report_dir.expanduser().resolve()
            if args.report_dir is not None
            else input_dir.parent / "h5mu_to_seurat" / "multiqc"
        )
        validate_output_conflicts(input_dir, report_dir, inputs, args.overwrite)
    except RuntimeError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2

    print(f"Processing {len(inputs)} H5MU file(s)", flush=True)
    rows: list[dict[str, object]] = []
    for input_path in inputs:
        print(f"Converting {input_path.name}", flush=True)
        row = convert_one(input_path, args.overwrite)
        rows.append(row)
        if row["status"] == "PASS":
            print(
                f"PASS: {row['sample']} ({row['n_cells']} cells; "
                f"modalities: {row['modalities']}; layers: {row['layers']})",
                flush=True,
            )
        else:
            print(f"FAIL: {row['sample']}: {row['error']}", file=sys.stderr, flush=True)

    report_stage_parent = Path(tempfile.mkdtemp(prefix="h5mu_to_seurat_multiqc_"))
    try:
        r_versions = r_software_versions()
        config_path = write_report_inputs(report_stage_parent, rows, r_versions)
        try:
            report_dir.mkdir(parents=True, exist_ok=True)
            run_multiqc(report_dir, report_stage_parent, config_path, args.overwrite)
        except RuntimeError as error:
            print(f"ERROR: {error}", file=sys.stderr)
            return 1
    finally:
        shutil.rmtree(report_stage_parent, ignore_errors=True)

    failed = [row for row in rows if row["status"] != "PASS"]
    print(f"MultiQC report: {report_dir / REPORT_NAME}", flush=True)
    print(f"Completed {len(rows) - len(failed)}/{len(rows)} conversion(s)", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
