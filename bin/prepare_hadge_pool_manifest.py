#!/usr/bin/env python3
"""Resolve canonical HTO pool rows to HADGE preparation inputs."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path


REQUIRED = {
    "experiment_id",
    "meta_id",
    "pool_id",
    "sample_id",
    "protocol",
    "hto_enabled",
    "hashing_assignment",
}
MEX_NAMES = {"filtered_feature_bc_matrix", "sample_filtered_feature_bc_matrix"}


class PrepError(ValueError):
    pass


def valid_mex(path: Path) -> bool:
    return path.is_dir() and all((path / name).is_file() for name in ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"))


def resolve_cellranger_mex(root: Path, meta: str, pool: str, technical: str) -> Path:
    candidates: list[tuple[int, Path]] = []
    for path in root.rglob("*"):
        if path.is_dir() and path.name in MEX_NAMES and valid_mex(path):
            parent_names = set(path.parts)
            parent = path.parent.name
            if parent == technical:
                score = 300
            elif parent == pool and meta in parent_names:
                score = 250
            elif parent == pool:
                score = 200
            elif parent == meta:
                score = 150
            else:
                continue
            candidates.append((score, path.resolve()))
    if not candidates:
        raise PrepError(
            f"could not find a Cell Ranger filtered MEX for {technical} under {root}; "
            f"expected a {technical}, {pool}, or {meta} output directory"
        )
    best_score = max(score for score, _ in candidates)
    best = sorted({path for score, path in candidates if score == best_score})
    if len(best) != 1:
        raise PrepError(
            f"ambiguous Cell Ranger filtered MEX for {technical}: "
            + ", ".join(str(path) for path in best)
        )
    return best[0]


def read_reference(path: Path) -> set[str]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows or "name" not in rows[0]:
        raise PrepError("hashing reference must contain a non-empty name column")
    names = [str(row.get("name", "")).strip() for row in rows]
    if any(not name for name in names) or len(names) != len(set(names)):
        raise PrepError("hashing reference name values must be non-empty and unique")
    return set(names)


def resolve_hto_mex(root: Path, protocol: str, meta: str, pool: str, technical: str) -> Path:
    if protocol == "flex":
        base = root / "hto" / meta / "outs" / "per_sample_outs" / pool
        candidates = [base / name for name in ("sample_raw_feature_bc_matrix", "raw_feature_bc_matrix")]
    else:
        base = root / "hto" / technical / "outs"
        candidates = [base / "raw_feature_bc_matrix"]
    valid = [path.resolve() for path in candidates if valid_mex(path)]
    if len(valid) == 1:
        return valid[0]
    if len(valid) > 1:
        raise PrepError(f"ambiguous raw HTO MEX for {technical}: " + ", ".join(map(str, valid)))
    raise PrepError(
        f"raw HTO MEX does not exist for {technical}; checked "
        + ", ".join(str(path) for path in candidates)
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--scrnaseq-outdir", type=Path, required=True)
    parser.add_argument("--scdownstream-outdir", type=Path, required=True)
    parser.add_argument("--experiment-root", type=Path, required=True)
    parser.add_argument("--hashing-reference", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    try:
        manifest = args.manifest.expanduser().resolve(strict=True)
        scrnaseq = args.scrnaseq_outdir.expanduser().resolve(strict=True)
        scdownstream = args.scdownstream_outdir.expanduser().resolve(strict=True)
        experiment_root = args.experiment_root.expanduser().resolve(strict=True)
        reference_names = read_reference(args.hashing_reference.expanduser().resolve(strict=True))
        with manifest.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            missing = sorted(REQUIRED - set(reader.fieldnames or []))
            if missing:
                raise PrepError("experiment manifest is missing: " + ", ".join(missing))
            rows = [{key: (value or "").strip() for key, value in row.items()} for row in reader]
        if not rows:
            raise PrepError("experiment manifest contains no rows")
        experiments = {row["experiment_id"] for row in rows}
        protocols = {row["protocol"].lower() for row in rows}
        if len(experiments) != 1 or not next(iter(experiments)):
            raise PrepError("experiment manifest must contain one experiment_id")
        if len(protocols) != 1 or protocols - {"flex", "universal"}:
            raise PrepError("experiment manifest must contain one protocol: flex or universal")

        pools: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
        for line, row in enumerate(rows, start=2):
            if row["hto_enabled"].lower() != "true":
                continue
            meta = row["meta_id"]
            pool = row["pool_id"]
            assignment = row["hashing_assignment"]
            if not meta or meta.upper() == "NA" or not pool or pool.upper() == "NA":
                raise PrepError(f"HTO-enabled row {line} requires meta_id and pool_id")
            if assignment not in reference_names:
                raise PrepError(f"manifest hashing_assignment {assignment!r} is absent from the hashing reference on line {line}")
            pools[(meta, pool)].append(row)

        output_rows: list[tuple[str, str, str, str, str, str, str]] = []
        for (meta, pool), pool_rows in sorted(pools.items()):
            assignments = [row["hashing_assignment"] for row in pool_rows]
            if len(assignments) != len(set(assignments)):
                raise PrepError(f"duplicate hashing_assignment within {meta}/{pool}")
            technical = f"{meta}__{pool}"
            hto_mex = resolve_hto_mex(experiment_root, next(iter(protocols)), meta, pool, technical)
            finalized = scdownstream / "02_quality_control" / "finalized" / f"{technical}_qc.h5ad"
            if not finalized.is_file():
                raise PrepError(f"pool-level finalized H5AD does not exist for {technical}: {finalized}")
            cellranger_mex = resolve_cellranger_mex(scrnaseq, meta, pool, technical)
            output_rows.append(
                (
                    technical,
                    meta,
                    pool,
                    str(cellranger_mex),
                    str(hto_mex.resolve()),
                    str(finalized.resolve()),
                    "|".join(sorted(assignments)),
                )
            )

        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", encoding="utf-8") as handle:
            for row in output_rows:
                handle.write("\t".join(row) + "\n")
        print(f"Resolved {len(output_rows)} HTO pool(s)")
        return 0
    except (OSError, PrepError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
