#!/usr/bin/env python3
"""Resolve paths from the repository's experiment_config.yaml."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from validate_experiment_config import ConfigError, parse_yaml_map, require, resolve_config_path  # noqa: E402


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument(
        "--field",
        choices=(
            "manifest",
            "hashing_reference",
            "genome_index",
            "hla_genome_index",
            "gex_frna_probe_set",
            "hla_probe_set",
            "hla_probe_annotation",
            "output_root",
            "protocol",
            "scrnaseq_revision",
            "profile",
            "scrnaseq_input",
            "scrnaseq_params",
            "scrnaseq_barcodes",
            "scdownstream_revision",
            "scdownstream_input",
            "scdownstream_params",
            "hadge_revision",
            "hadge_input",
            "hadge_params",
        ),
        required=True,
    )
    args = parser.parse_args()

    try:
        config = args.config.expanduser().resolve(strict=True)
        data = parse_yaml_map(config)
        if args.field == "manifest":
            value = str(require(data, "experiment.manifest"))
            resolved = resolve_config_path(config, value)
            if not resolved.is_file():
                raise ConfigError(f"experiment manifest does not exist: {resolved}")
            print(resolved)
            return 0
        if args.field == "hashing_reference":
            references = data.get("references")
            if not isinstance(references, dict):
                raise ConfigError("missing required config section: references")
            value = references.get("hashing_reference")
            if value in (None, "", "null"):
                raise ConfigError("config key must not be empty: references.hashing_reference")
            value = str(value)
            resolved = resolve_config_path(config, value)
            if not resolved.is_file():
                raise ConfigError(f"hashing reference does not exist: {resolved}")
            print(resolved)
            return 0

        if args.field in {"genome_index", "hla_genome_index", "gex_frna_probe_set", "hla_probe_set", "hla_probe_annotation"}:
            references = data.get("references")
            if not isinstance(references, dict):
                raise ConfigError("missing required config section: references")
            key = args.field
            value = references.get(key)
            if value in (None, "", "null"):
                raise ConfigError(f"config key must not be empty: references.{key}")
            resolved = resolve_config_path(config, str(value))
            expected = "directory" if key in {"genome_index", "hla_genome_index"} else "file"
            if expected == "directory" and not resolved.is_dir():
                raise ConfigError(f"genome index does not exist: {resolved}")
            if expected == "file" and not resolved.is_file():
                raise ConfigError(f"configured reference does not exist: {resolved}")
            print(resolved)
            return 0

        output_root = resolve_config_path(config, str(require(data, "experiment.output_root")))
        if args.field == "output_root":
            print(output_root)
        elif args.field == "protocol":
            print(str(require(data, "experiment.protocol")).lower())
        elif args.field == "scrnaseq_revision":
            print(str(require(data, "workflows.scrnaseq.revision")))
        elif args.field == "profile":
            print(str(require(data, "execution.profile")))
        elif args.field == "scrnaseq_input":
            print(output_root / "scrnaseq_samplesheet.csv")
        elif args.field == "scrnaseq_params":
            print(output_root / "params_scrnaseq.json")
        elif args.field == "scrnaseq_barcodes":
            protocol = str(require(data, "experiment.protocol")).lower()
            if protocol != "flex":
                raise ConfigError("cellranger_multi_barcodes.csv is only generated for Flex experiments")
            print(output_root / "cellranger_multi_barcodes.csv")
        elif args.field == "scdownstream_revision":
            print(str(require(data, "workflows.scdownstream.revision")))
        elif args.field == "scdownstream_input":
            print(output_root / "scdownstream_samplesheet.csv")
        elif args.field == "scdownstream_params":
            print(output_root / "params_scdownstream.json")
        elif args.field == "hadge_revision":
            print(str(require(data, "workflows.hadge.revision")))
        elif args.field == "hadge_input":
            print(output_root / "hadge" / "prep_hadge" / "hadge_samplesheet.csv")
        elif args.field == "hadge_params":
            print(output_root / "params_hadge.json")
        return 0
    except (OSError, ConfigError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
