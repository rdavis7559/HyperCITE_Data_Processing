#!/usr/bin/env python3
"""Generate the MuData input manifest from the canonical experiment outputs."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import shutil
import sys
import tempfile
from collections import defaultdict
from pathlib import Path


SAFE_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
MEX_NAMES = {"filtered_feature_bc_matrix", "sample_filtered_feature_bc_matrix"}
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


def valid_mex(path: Path) -> bool:
    return path.is_dir() and all(
        (path / name).is_file()
        for name in ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")
    )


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
    samples = [row["sample_id"] for row in rows]
    if len(experiments) != 1 or not next(iter(experiments)):
        raise PrepError("experiment manifest must contain one experiment_id")
    if len(protocols) != 1 or protocols - {"flex", "universal"}:
        raise PrepError("experiment manifest must contain one protocol: flex or universal")
    if len(samples) != len(set(samples)) or any(not SAFE_ID.fullmatch(value) for value in samples):
        raise PrepError("sample_id values must be non-empty, unique, and use safe identifiers")

    for line, row in enumerate(rows, start=2):
        enabled = row["hto_enabled"].lower()
        if enabled not in {"true", "false"}:
            raise PrepError(f"hto_enabled must be true or false on line {line}")
        if any("__" in row[key] for key in ("experiment_id", "meta_id", "pool_id", "sample_id")):
            raise PrepError(f"manifest identifiers cannot contain reserved separator '__' on line {line}")
        if enabled == "true":
            if not row["meta_id"] or row["meta_id"].upper() == "NA" or not row["pool_id"] or row["pool_id"].upper() == "NA":
                raise PrepError(f"HTO-enabled line {line} requires meta_id and pool_id")
        elif row["pool_id"].upper() != "NA":
            raise PrepError(f"HTO-disabled line {line} must use pool_id=NA")
    return rows


def output_name(row: dict[str, str]) -> tuple[str, str]:
    if row["hto_enabled"].lower() == "true":
        return f"{row['meta_id']}__{row['pool_id']}", "pool"
    return row["sample_id"], "sample"


def resolve_adt(root: Path, row: dict[str, str], name: str) -> Path:
    meta = row["meta_id"]
    pool = row["pool_id"]
    sample = row["sample_id"]
    technical = name

    # Prefer the matrix at the same biological level as the finalized H5AD.
    # Flex Cell Ranger Multi can emit both a Meta-level combined matrix and a
    # per-sample matrix; the combined matrix must not be selected for a
    # sample-level finalized object.
    preferred: list[Path] = []
    if row["hto_enabled"].lower() == "true":
        preferred.append(
            root
            / "cellrangermulti"
            / "count"
            / meta
            / "outs"
            / "per_sample_outs"
            / pool
            / "sample_filtered_feature_bc_matrix"
        )
    count_names = (meta, technical, sample) if meta and meta.upper() != "NA" else (sample, technical)
    for count_name in count_names:
        if count_name and count_name.upper() != "NA":
            for per_sample_name in (sample, technical, pool):
                if per_sample_name and per_sample_name.upper() != "NA":
                    preferred.append(
                        root
                        / "cellrangermulti"
                        / "count"
                        / count_name
                        / "outs"
                        / "per_sample_outs"
                        / per_sample_name
                        / "sample_filtered_feature_bc_matrix"
                    )
            preferred.extend(
                [
                    root / "cellrangermulti" / "count" / count_name / "outs" / "filtered_feature_bc_matrix",
                    root / "cellrangermulti" / "count" / count_name / "outs" / "sample_filtered_feature_bc_matrix",
                ]
            )

    for path in preferred:
        if valid_mex(path):
            return path.resolve()

    candidates: list[tuple[int, Path]] = []
    for path in root.rglob("*"):
        if not valid_mex(path) or path.name not in MEX_NAMES:
            continue
        parts = set(path.parts)
        score = 0
        if technical in parts:
            score += 500
        if pool and pool.upper() != "NA" and pool in parts:
            score += 400
        if sample and sample in parts:
            score += 300
        if meta and meta.upper() != "NA" and meta in parts:
            score += 200
        if path.name == "sample_filtered_feature_bc_matrix":
            score += 25
        if score:
            candidates.append((score, path.resolve()))
    if not candidates:
        raise PrepError(f"could not find an ADT Matrix Market output for {name} under {root}")
    best_score = max(score for score, _ in candidates)
    best = sorted({path for score, path in candidates if score == best_score})
    if len(best) != 1:
        raise PrepError(f"ambiguous ADT Matrix Market output for {name}: " + ", ".join(map(str, best)))
    return best[0]


def resolve_hla(root: Path, row: dict[str, str], name: str) -> Path | None:
    """Resolve an optional native Cell Ranger raw probe matrix."""
    if (row.get("hla", "false") or "").lower() != "true":
        return None
    meta = row["meta_id"]
    pool = row["pool_id"]
    sample_names = [pool] if row["hto_enabled"].lower() == "true" else [row["sample_id"]]
    candidates = []
    for sample_name in sample_names:
        base = root / "hla" / meta / "outs" / "per_sample_outs" / sample_name
        candidates.extend([
            base / "sample_raw_probe_bc_matrix.h5",
            base / "raw_probe_bc_matrix.h5",
        ])
    valid = [path.resolve() for path in candidates if path.is_file()]
    if len(valid) != 1:
        raise PrepError(f"HLA raw probe matrix is missing or ambiguous for {name}: " + ", ".join(map(str, candidates)))
    return valid[0]


def resolve_hla_annotation(root: Path, row: dict[str, str]) -> Path | None:
    if (row.get("hla", "false") or "").lower() != "true":
        return None
    path = root / "hla" / "hla_probe_annotation.tsv"
    if not path.is_file():
        raise PrepError(f"HLA probe annotation does not exist: {path}")
    return path.resolve()


def require_file(path: Path, label: str) -> Path:
    path = path.resolve()
    if not path.is_file():
        raise PrepError(f"{label} does not exist: {path}")
    return path


def require_mex(path: Path, label: str) -> Path:
    path = path.resolve()
    if not valid_mex(path):
        raise PrepError(
            f"{label} is not a complete Matrix Market directory: {path} "
            "(expected barcodes.tsv.gz, features.tsv.gz, and matrix.mtx.gz)"
        )
    return path


def extract_hto_mex(source: Path, destination: Path, label: str) -> Path:
    """Create/reuse MEX containing only Antibody Capture features."""
    if destination.exists():
        if not valid_mex(destination):
            raise PrepError(f"existing HTO MEX is incomplete: {destination}")
        with gzip.open(destination / "features.tsv.gz", "rt", encoding="utf-8") as handle:
            types = [row.rstrip("\n").split("\t")[2] for row in handle if row.strip()]
        if not types or any(value != "Antibody Capture" for value in types):
            raise PrepError(f"existing HTO MEX contains non-HTO features: {destination}")
        return destination.resolve()
    if not valid_mex(source):
        raise PrepError(f"{label} is not a complete Matrix Market directory: {source}")

    selected: list[tuple[int, str]] = []
    with gzip.open(source / "features.tsv.gz", "rt", encoding="utf-8") as handle:
        for index, line in enumerate(handle, start=1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                raise PrepError(f"{label} features.tsv.gz has fewer than 3 columns")
            if fields[2] == "Antibody Capture":
                selected.append((index, line.rstrip("\r\n")))
    if not selected:
        raise PrepError(f"{label} contains no Antibody Capture features")

    destination.mkdir(parents=True)
    try:
        with gzip.open(destination / "features.tsv.gz", "wt", encoding="utf-8") as handle:
            for _, line in selected:
                handle.write(line + "\n")
        shutil.copyfile(source / "barcodes.tsv.gz", destination / "barcodes.tsv.gz")

        selected_rows = {source_row: output_row for output_row, (source_row, _) in enumerate(selected, start=1)}
        body = tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", delete=False, dir=destination.parent)
        body_path = Path(body.name)
        nnz = 0
        try:
            with gzip.open(source / "matrix.mtx.gz", "rt", encoding="utf-8") as matrix:
                header_seen = False
                n_columns = None
                for line in matrix:
                    if line.startswith("%"):
                        continue
                    fields = line.split()
                    if not header_seen:
                        if len(fields) != 3:
                            raise PrepError(f"{label} Matrix Market header malformed")
                        _, n_columns, _ = map(int, fields)
                        header_seen = True
                        continue
                    source_row = int(fields[0])
                    if source_row in selected_rows:
                        body.write(f"{selected_rows[source_row]} {fields[1]} {fields[2]}\n")
                        nnz += 1
            if n_columns is None:
                raise PrepError(f"{label} Matrix Market file has no header")
            body.close()
            with gzip.open(destination / "matrix.mtx.gz", "wt", encoding="utf-8") as output:
                output.write("%%MatrixMarket matrix coordinate integer general\n")
                output.write("%\n")
                output.write(f"{len(selected)} {n_columns} {nnz}\n")
                with body_path.open(encoding="utf-8") as source_body:
                    shutil.copyfileobj(source_body, output)
        finally:
            if body_path.exists():
                body_path.unlink()
    except Exception:
        shutil.rmtree(destination, ignore_errors=True)
        raise
    return destination.resolve()


def resolve_hto_mex(root: Path, protocol: str, meta: str, pool: str, technical: str) -> Path:
    if protocol == "flex":
        base = root / "hto" / meta / "outs" / "per_sample_outs" / pool
        candidates = [base / name for name in ("sample_raw_feature_bc_matrix", "raw_feature_bc_matrix")]
        valid = [path.resolve() for path in candidates if valid_mex(path)]
        if len(valid) != 1:
            raise PrepError(f"raw HTO Matrix Market output is missing or ambiguous for {technical}: " + ", ".join(map(str, candidates)))
        return extract_hto_mex(valid[0], root / "hto_only_matrices" / technical, f"raw HTO matrix for {technical}")
    else:
        base = root / "hto" / technical / "outs"
        candidates = [base / "raw_feature_bc_matrix"]
    valid = [path.resolve() for path in candidates if valid_mex(path)]
    if len(valid) == 1:
        return valid[0]
    if len(valid) > 1:
        raise PrepError(f"ambiguous raw HTO Matrix Market output for {technical}: " + ", ".join(map(str, valid)))
    raise PrepError(
        f"raw HTO Matrix Market output does not exist for {technical}; checked "
        + ", ".join(str(path) for path in candidates)
    )


def resolve_hadge_assignments(hadge_root: Path, technical: str) -> Path:
    """Resolve HADGE assignment output in flat or nested summary layouts."""

    summary = hadge_root / "hashing" / "summary"
    flat = summary / f"{technical}_hashing_summary_assignment.csv"
    if flat.is_file():
        return flat.resolve()

    nested = summary / technical
    if not nested.is_dir():
        raise PrepError(
            f"HADGE assignment CSV for {technical} does not exist; checked "
            f"{flat} and {nested}"
        )

    csv_files = sorted(path.resolve() for path in nested.rglob("*.csv") if path.is_file())
    if not csv_files:
        raise PrepError(f"HADGE summary directory for {technical} contains no CSV files: {nested}")

    named = [
        path
        for path in csv_files
        if "hashing_summary_assignment" in path.name
    ]
    candidates = named or csv_files
    if len(candidates) != 1:
        raise PrepError(
            f"ambiguous HADGE assignment CSV for {technical}: "
            + ", ".join(map(str, candidates))
        )
    return candidates[0]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--scrnaseq-outdir", type=Path, required=True)
    parser.add_argument("--scdownstream-outdir", type=Path, required=True)
    parser.add_argument("--experiment-root", type=Path, required=True)
    parser.add_argument("--hadge-outdir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    try:
        manifest = args.manifest.expanduser().resolve(strict=True)
        scrnaseq = args.scrnaseq_outdir.expanduser().resolve(strict=True)
        scdownstream = args.scdownstream_outdir.expanduser().resolve(strict=True)
        experiment_root = args.experiment_root.expanduser().resolve(strict=True)
        # HADGE is only required for HTO-enabled rows. Resolve the configured
        # location without requiring it to exist so non-HTO experiments do not
        # need to create an unused hadge directory.
        hadge = args.hadge_outdir.expanduser().resolve()
        rows = read_manifest(manifest)

        grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
        levels: dict[str, str] = {}
        for row in rows:
            name, level = output_name(row)
            grouped[name].append(row)
            if name in levels and levels[name] != level:
                raise PrepError(f"derived output name has mixed sample/pool levels: {name}")
            levels[name] = level

        output_rows: list[dict[str, str]] = []
        for name in sorted(grouped):
            group = grouped[name]
            first = group[0]
            if len({row["experiment_id"] for row in group}) != 1:
                raise PrepError(f"group {name} contains multiple experiment IDs")

            technical = name
            finalized = require_file(
                scdownstream / "02_quality_control" / "finalized" / f"{technical}_qc.h5ad",
                f"finalized H5AD for {name}",
            )
            ambient_dir = scdownstream / "02_quality_control" / "ambient_rna_removal"
            soupx_candidate = ambient_dir / f"{technical}_soupX.h5ad"
            ambient_candidates = sorted(ambient_dir.glob(f"{technical}_*.h5ad"))
            # Ambient correction is optional in nf-core/scdownstream. Keep the
            # path when present, but allow MuData generation to use finalized
            # RNA alone when correction was disabled or produced no artifact.
            if soupx_candidate.is_file():
                soupx = soupx_candidate.resolve()
            elif len(ambient_candidates) == 1:
                soupx = ambient_candidates[0].resolve()
            else:
                soupx = ""
            adt = resolve_adt(scrnaseq, first, name)
            hla = resolve_hla(experiment_root, first, name)
            hla_annotation = resolve_hla_annotation(experiment_root, first)

            hto = ""
            assignments = ""
            hto_features = ""
            if first["hto_enabled"].lower() == "true":
                pool_assignments = [
                    (row.get("hashing_assignment") or "").strip()
                    for row in group
                ]
                if any(not assignment for assignment in pool_assignments):
                    raise PrepError(f"HTO-enabled group {name} requires hashing_assignment values")
                if len(pool_assignments) != len(set(pool_assignments)):
                    raise PrepError(f"HTO assignments are duplicated within {name}")
                hto_features = "|".join(sorted(pool_assignments))
                hto = str(
                    resolve_hto_mex(
                        experiment_root,
                        first["protocol"].lower(),
                        first["meta_id"],
                        first["pool_id"],
                        technical,
                    )
                )
                assignments = str(
                    resolve_hadge_assignments(hadge, technical)
                )

            values = {
                "sample": name,
                "finalized_rna": str(finalized),
                "soupx_h5ad": str(soupx),
                "adt_matrix": str(adt),
                "hla_matrix": str(hla) if hla else "",
                "hla_annotation": str(hla_annotation) if hla_annotation else "",
                "hto_matrix": hto,
                "hadge_assignments": assignments,
                "experiment_id": first["experiment_id"],
                "meta_id": first["meta_id"],
                "pool_id": first["pool_id"],
                "protocol": first["protocol"],
                "hto_enabled": first["hto_enabled"].lower(),
                "hto_features": hto_features,
            }
            if any("," in value for value in values.values()):
                raise PrepError(f"generated manifest values cannot contain commas: {name}")
            output_rows.append(values)

        args.output.parent.mkdir(parents=True, exist_ok=True)
        fields = [
            "sample", "finalized_rna", "soupx_h5ad", "adt_matrix", "hla_matrix", "hla_annotation", "hto_matrix",
            "hadge_assignments", "hto_features", "experiment_id", "meta_id", "pool_id", "protocol", "hto_enabled",
        ]
        with args.output.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(output_rows)
        print(f"Generated {len(output_rows)} MuData manifest row(s): {args.output}")
        return 0
    except (OSError, PrepError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
