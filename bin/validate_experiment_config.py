#!/usr/bin/env python3
"""Validate the config-first YAML contract used by this repository.

This intentionally supports the scalar/nested-map subset used by the checked-in
examples, so validation does not require PyYAML on the host. Workflow wrappers
remain responsible for validating the full nf-core parameter schema.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path


SEPARATOR = "__"
IDENTIFIER = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
PROTOCOLS = {"flex", "universal"}


class ConfigError(ValueError):
    pass


def scalar(value: str):
    value = value.strip()
    if not value:
        return {}
    if value.lower() in {"null", "~"}:
        return None
    if value.lower() in {"true", "false"}:
        return value.lower() == "true"
    if (value.startswith("\"") and value.endswith("\"")) or (
        value.startswith("'") and value.endswith("'")
    ):
        return value[1:-1]
    return value


def parse_yaml_map(path: Path) -> dict:
    root: dict = {}
    stack: list[tuple[int, dict]] = [(-1, root)]
    for line_number, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        if "\t" in raw:
            raise ConfigError(f"line {line_number}: tabs are not supported; use spaces")
        indent = len(raw) - len(raw.lstrip(" "))
        text = raw.strip()
        if ":" not in text or text.startswith("-"):
            raise ConfigError(f"line {line_number}: expected a YAML mapping entry")
        key, value = text.split(":", 1)
        key = key.strip()
        if not key or any(character in key for character in "{}[]"):
            raise ConfigError(f"line {line_number}: invalid mapping key: {key!r}")
        while stack[-1][0] >= indent:
            stack.pop()
        parent = stack[-1][1]
        if key in parent:
            raise ConfigError(f"line {line_number}: duplicate key: {key}")
        parsed = scalar(value)
        parent[key] = parsed
        if parsed == {}:
            stack.append((indent, parsed))
    return root


def require(mapping: dict, path: str):
    current = mapping
    for part in path.split("."):
        if not isinstance(current, dict) or part not in current:
            raise ConfigError(f"missing required config key: {path}")
        current = current[part]
    if current in (None, ""):
        raise ConfigError(f"config key must not be empty: {path}")
    return current


def resolve_config_path(config: Path, value: str) -> Path:
    path = Path(value).expanduser()
    return path if path.is_absolute() else (config.parent / path).resolve()


def validate_manifest(config: Path, value: str, experiment_id: str, protocol: str, check_paths: bool) -> tuple[bool, set[str], bool]:
    path = resolve_config_path(config, value)
    if not path.is_file():
        if check_paths:
            raise ConfigError(f"experiment manifest does not exist: {path}")
        print(f"WARNING: manifest path does not exist yet: {path}", file=sys.stderr)
        return False, set(), False
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        required = {
            "experiment_id", "meta_id", "pool_id", "sample_id", "protocol",
            "hto_enabled", "gex_fastqs", "ab_fastqs", "probe_barcode", "hashing_assignment",
        }
        missing = sorted(required - set(reader.fieldnames or []))
        if missing:
            raise ConfigError(f"manifest is missing required columns: {', '.join(missing)}")
        rows = list(reader)
    if not rows:
        raise ConfigError("experiment manifest contains no sample rows")
    sample_ids: set[str] = set()
    hto_labels: set[str] = set()
    protocols: set[str] = set()
    manifest_experiments: set[str] = set()
    assignments: dict[tuple[str, str], set[str]] = {}
    has_antibody = False
    for line, row in enumerate(rows, start=2):
        sample = (row.get("sample_id") or "").strip()
        if not IDENTIFIER.fullmatch(sample) or SEPARATOR in sample:
            raise ConfigError(f"invalid sample_id on manifest line {line}: {sample!r}")
        if sample in sample_ids:
            raise ConfigError(f"sample_id is not globally unique: {sample}")
        sample_ids.add(sample)
        manifest_experiments.add((row.get("experiment_id") or "").strip())
        row_protocol = (row.get("protocol") or "").strip().lower()
        protocols.add(row_protocol)
        if row_protocol != protocol:
            raise ConfigError(f"manifest line {line} uses protocol {row_protocol!r}; expected {protocol!r}")
        enabled = (row.get("hto_enabled") or "").strip().lower()
        if enabled not in {"true", "false"}:
            raise ConfigError(f"hto_enabled must be true or false on manifest line {line}")
        for key in ("experiment_id", "meta_id", "pool_id"):
            if SEPARATOR in (row.get(key) or ""):
                raise ConfigError(f"{key} contains reserved separator '__' on line {line}")
        if enabled == "true":
            meta = (row.get("meta_id") or "").strip()
            pool = (row.get("pool_id") or "").strip()
            label = (row.get("hashing_assignment") or "").strip()
            if not meta or meta.upper() == "NA" or not pool or pool.upper() == "NA" or not label:
                raise ConfigError(f"HTO-enabled manifest line {line} requires meta_id, pool_id, and hashing_assignment")
            hto_labels.add(label)
            assignments.setdefault((meta, pool), set())
            if label in assignments[(meta, pool)]:
                raise ConfigError(f"hashing_assignment {label!r} is duplicated within {meta}/{pool}")
            assignments[(meta, pool)].add(label)
        elif (row.get("pool_id") or "").strip().upper() != "NA":
            raise ConfigError(f"HTO-disabled manifest line {line} must use pool_id=NA")
        elif protocol == "universal" and (row.get("meta_id") or "").strip().upper() != "NA":
            raise ConfigError(f"HTO-disabled Universal manifest line {line} must use meta_id=NA")
        probe = (row.get("probe_barcode") or "").strip()
        has_antibody = has_antibody or bool((row.get("ab_fastqs") or "").strip())
        if protocol == "flex" and not probe:
            raise ConfigError(f"Flex manifest line {line} requires probe_barcode")
        if protocol == "universal" and probe:
            raise ConfigError(f"Universal manifest line {line} must leave probe_barcode blank")
    if manifest_experiments != {experiment_id}:
        raise ConfigError(
            f"manifest experiment_id values {sorted(manifest_experiments)} do not match config experiment_id {experiment_id!r}"
        )
    if len(protocols) != 1:
        raise ConfigError("one protocol is required per experiment")
    return bool(hto_labels), hto_labels, has_antibody


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--check-paths", action="store_true", help="also require referenced files/directories to exist")
    args = parser.parse_args()
    config = args.config.expanduser().resolve()
    try:
        if not config.is_file():
            raise ConfigError(f"config does not exist: {config}")
        data = parse_yaml_map(config)
        experiment_id = str(require(data, "experiment.experiment_id"))
        protocol = str(require(data, "experiment.protocol")).lower()
        if not IDENTIFIER.fullmatch(experiment_id) or SEPARATOR in experiment_id:
            raise ConfigError("experiment.experiment_id must use safe identifiers and cannot contain '__'")
        if protocol not in PROTOCOLS:
            raise ConfigError("experiment.protocol must be 'flex' or 'universal'")
        manifest = str(require(data, "experiment.manifest"))
        require(data, "experiment.output_root")
        require(data, "references.genome_index")
        references = data.get("references")
        if not isinstance(references, dict):
            raise ConfigError("missing required config section: references")
        probe_value = references.get("gex_frna_probe_set")
        if protocol == "flex" and probe_value in (None, "", "null"):
            raise ConfigError("Flex experiments require references.gex_frna_probe_set")
        require(data, "workflows.scrnaseq.revision")
        require(data, "workflows.scrnaseq.aligner")
        doublets = str(require(data, "workflows.scdownstream.doublet_detection"))
        profile = str(require(data, "execution.profile"))
        if "solo" in {item.strip() for item in doublets.split(",")} and "gpu" not in profile:
            raise ConfigError("Solo doublet detection requires a profile containing gpu")
        hto_enabled, labels, has_antibody = validate_manifest(config, manifest, experiment_id, protocol, args.check_paths)
        hashing_reference = references.get("hashing_reference")
        adt_reference = references.get("adt_feature_reference")
        if has_antibody and adt_reference in (None, "", "null"):
            raise ConfigError("manifest contains antibody FASTQs but references.adt_feature_reference is empty")
        if hto_enabled and not hashing_reference:
            raise ConfigError("HTO-enabled manifest requires references.hashing_reference")
        if not hto_enabled and hashing_reference not in (None, "", "null"):
            print("WARNING: hashing_reference is configured although no manifest row enables HTO", file=sys.stderr)
        if args.check_paths:
            genome = resolve_config_path(config, str(require(data, "references.genome_index")))
            if not genome.is_dir():
                raise ConfigError(f"configured genome_index directory does not exist: {genome}")
            if has_antibody:
                adt = resolve_config_path(config, str(adt_reference))
                if not adt.is_file():
                    raise ConfigError(f"configured adt_feature_reference does not exist: {adt}")
            if protocol == "flex":
                probe = resolve_config_path(config, str(probe_value))
                if not probe.is_file():
                    raise ConfigError(f"configured gex_frna_probe_set does not exist: {probe}")
            if hto_enabled:
                ref = resolve_config_path(config, str(hashing_reference))
                if not ref.is_file():
                    raise ConfigError(f"hashing reference does not exist: {ref}")
                with ref.open(newline="", encoding="utf-8") as handle:
                    names = {str(row.get("name", "")).strip() for row in csv.DictReader(handle)}
                missing = sorted(labels - names)
                if missing:
                    raise ConfigError("manifest hashing assignments absent from hashing reference name column: " + ", ".join(missing))
        print(f"PASS: validated {config}")
        print(f"Experiment: {experiment_id}")
        print(f"Protocol: {protocol}")
        print(f"HTO enabled: {'yes' if hto_enabled else 'no'}")
        if labels:
            print(f"Manifest HTO labels: {', '.join(sorted(labels))}")
        return 0
    except (OSError, ConfigError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
