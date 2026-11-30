#!/usr/bin/env python3
"""Generate nf-core/scrnaseq sheets from the canonical experiment manifest."""

from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from validate_experiment_config import (  # noqa: E402
    ConfigError,
    parse_yaml_map,
    require,
    resolve_config_path,
)
from prepare_flex_barcode_sheet import write_sheet as write_flex_barcode_sheet  # noqa: E402


FASTQ_RE = re.compile(r"^(?P<prefix>.+)_R(?P<read>[12])_(?P<suffix>[^/]*)\.(?:fastq|fq)\.gz$")
SAFE_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


class PrepError(ValueError):
    pass


def config_value(data: dict, path: str, default=None):
    current = data
    for part in path.split("."):
        if not isinstance(current, dict) or part not in current:
            return default
        current = current[part]
    return current


def resolve_required_reference(config: Path, value, label: str, directory: bool = False) -> Path:
    if value in (None, "", "null"):
        raise PrepError(f"config key must not be empty: {label}")
    resolved = resolve_config_path(config, str(value))
    if directory:
        valid = resolved.is_dir()
        kind = "directory"
    else:
        valid = resolved.is_file()
        kind = "file"
    if not valid:
        raise PrepError(f"configured {label} {kind} does not exist: {resolved}")
    return resolved


def load_config(config: Path, manifest_override: Path | None, output_override: Path | None,
                genome_override: str | None, adt_override: str | None,
                probe_override: str | None) -> tuple[dict, Path, Path, dict]:
    try:
        data = parse_yaml_map(config)
        experiment_id = str(require(data, "experiment.experiment_id"))
        protocol = str(require(data, "experiment.protocol")).lower()
        if protocol not in {"flex", "universal"}:
            raise PrepError("experiment.protocol must be 'flex' or 'universal'")
        manifest_value = manifest_override or resolve_config_path(config, str(require(data, "experiment.manifest")))
        manifest = manifest_value.expanduser().resolve(strict=True)
        configured_output = resolve_config_path(config, str(require(data, "experiment.output_root")))
        output_dir = (output_override.expanduser().resolve() if output_override else configured_output)

        genome_value = genome_override if genome_override is not None else require(data, "references.genome_index")
        genome = resolve_required_reference(config, genome_value, "references.genome_index", directory=True)

        ab_values = []
        with manifest.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            ab_values = [(row.get("ab_fastqs") or "").strip() for row in reader]
        has_antibody = any(ab_values)
        adt_value = adt_override if adt_override is not None else config_value(data, "references.adt_feature_reference")
        adt = None
        if has_antibody:
            adt = resolve_required_reference(config, adt_value, "references.adt_feature_reference")

        probe_value = probe_override if probe_override is not None else config_value(data, "references.gex_frna_probe_set")
        probe = None
        if protocol == "flex":
            probe = resolve_required_reference(config, probe_value, "references.gex_frna_probe_set")

        params = {
            "aligner": str(require(data, "workflows.scrnaseq.aligner")),
            "skip_cellrangermulti_vdjref": config_value(data, "workflows.scrnaseq.skip_cellrangermulti_vdjref", True),
            "skip_cellbender": config_value(data, "workflows.scrnaseq.skip_cellbender", True),
            "cellranger_index": str(genome),
        }
        if adt is not None:
            params["fb_reference"] = str(adt)
        if probe is not None:
            params["gex_frna_probe_set"] = str(probe)
        metadata = {
            "experiment_id": experiment_id,
            "protocol": protocol,
            "has_antibody": has_antibody,
            "params": params,
        }
        return data, manifest, output_dir, metadata
    except (OSError, ConfigError) as error:
        raise PrepError(str(error)) from error


def discover_fastq_pairs(directory: Path, label: str) -> list[tuple[Path, Path]]:
    if not directory.is_dir():
        raise PrepError(f"{label} directory does not exist: {directory}")
    reads: dict[tuple[str, str, str], dict[str, Path]] = defaultdict(dict)
    for path in sorted(directory.rglob("*.gz")):
        if not path.is_file():
            continue
        match = FASTQ_RE.match(path.name)
        if match:
            key = (str(path.parent), match.group("prefix"), match.group("suffix"))
            reads[key][match.group("read")] = path
    pairs = []
    for key in sorted(reads):
        pair = reads[key]
        if set(pair) != {"1", "2"}:
            raise PrepError(f"{label} FASTQ pair is incomplete for {key}")
        pairs.append((pair["1"].resolve(), pair["2"].resolve()))
    if not pairs:
        raise PrepError(f"no R1/R2 FASTQ pairs found under {directory} for {label}")
    return pairs


def read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = {
            "experiment_id", "meta_id", "pool_id", "sample_id", "protocol",
            "hto_enabled", "gex_fastqs", "ab_fastqs", "probe_barcode", "hashing_assignment",
        }
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise PrepError("experiment manifest is missing: " + ", ".join(missing))
        rows = [{key: (value or "").strip() for key, value in row.items()} for row in reader]
    if not rows:
        raise PrepError("experiment manifest contains no rows")
    experiments = {row["experiment_id"] for row in rows}
    protocols = {row["protocol"].lower() for row in rows}
    samples = [row["sample_id"] for row in rows]
    if len(experiments) != 1 or not next(iter(experiments)):
        raise PrepError("experiment manifest must contain one non-empty experiment_id")
    if len(protocols) != 1 or protocols - {"flex", "universal"}:
        raise PrepError("experiment manifest must contain one protocol: flex or universal")
    if len(samples) != len(set(samples)) or any(not SAFE_ID.fullmatch(sample) for sample in samples):
        raise PrepError("sample_id values must be non-empty, unique, and use safe identifiers")
    for line, row in enumerate(rows, start=2):
        if row["hto_enabled"].lower() not in {"true", "false"}:
            raise PrepError(f"hto_enabled must be true or false on manifest line {line}")
        if row["protocol"].lower() == "flex" and not row["probe_barcode"]:
            raise PrepError(f"Flex manifest line {line} requires probe_barcode")
        if row["protocol"].lower() == "universal" and row["probe_barcode"]:
            raise PrepError(f"Universal manifest line {line} must leave probe_barcode blank")
        if row["hto_enabled"].lower() == "true" and row["pool_id"].upper() == "NA":
            raise PrepError(f"HTO-enabled manifest line {line} requires pool_id")
        if row["hto_enabled"].lower() == "false" and row["pool_id"].upper() != "NA":
            raise PrepError(f"HTO-disabled manifest line {line} must use pool_id=NA")
        if (
            row["hto_enabled"].lower() == "false"
            and row["protocol"].lower() == "universal"
            and row["meta_id"].upper() != "NA"
        ):
            raise PrepError(f"HTO-disabled Universal manifest line {line} must use meta_id=NA")
    return rows


def input_name(row: dict[str, str]) -> str:
    """Return the nf-core technical input name for this manifest row.

    Flex data are grouped at the Meta_ID level so Cell Ranger can apply the
    multiplexed-sample barcode sheet. Universal HTO data retain their
    pool-level technical name; non-HTO data retain their existing behavior.
    """

    if row["hto_enabled"].lower() == "true" and row["protocol"].lower() == "universal":
        return f"{row['meta_id']}__{row['pool_id']}"
    meta = row["meta_id"].strip()
    return meta if meta and meta.upper() != "NA" else row["sample_id"]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--genome-index")
    parser.add_argument("--adt-feature-reference")
    parser.add_argument("--gex-frna-probe-set")
    parser.add_argument("--version", action="version", version="1.2.0")
    args = parser.parse_args()
    try:
        if args.config:
            config = args.config.expanduser().resolve(strict=True)
            _, manifest, output_dir, config_metadata = load_config(
                config,
                args.manifest.expanduser().resolve() if args.manifest else None,
                args.output_dir,
                args.genome_index,
                args.adt_feature_reference,
                args.gex_frna_probe_set,
            )
        else:
            if not args.manifest:
                raise PrepError("--config or --manifest is required")
            if not args.output_dir:
                raise PrepError("--output-dir is required when --config is not used")
            manifest = args.manifest.expanduser().resolve(strict=True)
            output_dir = args.output_dir.expanduser().resolve()
            config_metadata = None
        rows = read_manifest(manifest)
        if config_metadata:
            if {row["experiment_id"] for row in rows} != {config_metadata["experiment_id"]}:
                raise PrepError("manifest experiment_id does not match experiment_config.yaml")
            if {row["protocol"].lower() for row in rows} != {config_metadata["protocol"]}:
                raise PrepError("manifest protocol does not match experiment_config.yaml")
        output_dir.mkdir(parents=True, exist_ok=True)
        grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
        for row in rows:
            grouped[input_name(row)].append(row)
        input_rows: list[dict[str, str]] = []
        for name in sorted(grouped):
            group = grouped[name]
            for key in ("gex_fastqs", "ab_fastqs"):
                values = {row[key] for row in group if row[key]}
                if len(values) > 1:
                    raise PrepError(f"all rows for {name} must use one {key} directory")
            gex = Path(group[0]["gex_fastqs"]).expanduser().resolve()
            for r1, r2 in discover_fastq_pairs(gex, f"{name} GEX"):
                input_rows.append({"sample": name, "fastq_1": str(r1), "fastq_2": str(r2), "feature_type": "gex"})
            ab_value = group[0]["ab_fastqs"]
            if ab_value:
                ab = Path(ab_value).expanduser().resolve()
                for r1, r2 in discover_fastq_pairs(ab, f"{name} antibody"):
                    input_rows.append({"sample": name, "fastq_1": str(r1), "fastq_2": str(r2), "feature_type": "ab"})

        samplesheet = output_dir / "scrnaseq_samplesheet.csv"
        with samplesheet.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=["sample", "fastq_1", "fastq_2", "feature_type"], lineterminator="\n")
            writer.writeheader()
            writer.writerows(input_rows)

        protocol = rows[0]["protocol"].lower()
        barcode_path = None
        if protocol == "flex":
            barcode_path = output_dir / "cellranger_multi_barcodes.csv"
            write_flex_barcode_sheet(manifest, barcode_path)

        params_path = None
        if config_metadata:
            params_path = output_dir / "params_scrnaseq.json"
            params_path.write_text(
                json.dumps(config_metadata["params"], indent=2) + "\n",
                encoding="utf-8",
            )

        report_dir = output_dir / "prep_scrnaseq" / "multiqc"
        report_dir.mkdir(parents=True, exist_ok=True)
        with (report_dir / "prep_scrnaseq_summary.tsv").open("w", encoding="utf-8") as handle:
            handle.write("status\tprotocol\tmeta_inputs\tfastq_rows\tsamplesheet\tbarcode_sheet\tparams_file\n")
            handle.write(f"PASS\t{protocol}\t{len(grouped)}\t{len(input_rows)}\t{samplesheet}\t{barcode_path or ''}\t{params_path or ''}\n")
        (report_dir / "multiqc_config.yml").write_text(
            "custom_data:\n  prep_scrnaseq_summary:\n    file_format: 'tsv'\n    section_name: 'scrnaseq samplesheet preparation'\n    plot_type: 'table'\nsp:\n  prep_scrnaseq_summary:\n    fn: 'prep_scrnaseq_summary.tsv'\n",
            encoding="utf-8",
        )
        multiqc_runner = Path(__file__).with_name("run_multiqc.sh")
        if multiqc_runner.is_file():
            result = subprocess.run(
                [str(multiqc_runner), "--input-dir", str(report_dir),
                 "--config", str(report_dir / "multiqc_config.yml"),
                 "--outdir", str(report_dir), "--filename", "prep_scrnaseq_multiqc_report.html",
                 "--title", "prep_scrnaseq"],
                check=False,
            )
            if result.returncode != 0:
                print("WARNING: MultiQC unavailable or failed; summary TSV retained", file=sys.stderr)
        else:
            print("WARNING: MultiQC runner unavailable; summary TSV retained", file=sys.stderr)
        print(f"Created {samplesheet}")
        if barcode_path:
            print(f"Created {barcode_path}")
        if params_path:
            print(f"Created {params_path}")
        return 0
    except (OSError, PrepError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
