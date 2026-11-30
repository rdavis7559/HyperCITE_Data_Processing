#!/usr/bin/env python3
"""Create canonical Meta__Pool links for Flex Cell Ranger Multi outputs."""

from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from pathlib import Path


SAFE_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
H5AD_SUFFIXES = ("_filtered_matrix.h5ad", "_raw_matrix.h5ad")


class CanonicalizationError(ValueError):
    pass


def read_flex_pools(manifest: Path) -> list[tuple[str, str]]:
    with manifest.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        return []
    protocol = {(row.get("protocol") or "").strip().lower() for row in rows}
    if protocol != {"flex"}:
        return []
    pools = set()
    for line, row in enumerate(rows, start=2):
        if (row.get("hto_enabled") or "").strip().lower() != "true":
            continue
        meta = (row.get("meta_id") or "").strip()
        pool = (row.get("pool_id") or "").strip()
        if not SAFE_ID.fullmatch(meta) or not SAFE_ID.fullmatch(pool):
            raise CanonicalizationError(f"invalid Meta_ID/Pool_ID on manifest line {line}")
        pools.add((meta, pool))
    return sorted(pools)


def canonicalize(manifest: Path, scrnaseq_outdir: Path) -> int:
    pools = read_flex_pools(manifest)
    if not pools:
        print("No Flex HTO pools require canonicalization")
        return 0
    conversions = scrnaseq_outdir / "cellrangermulti" / "mtx_conversions"
    if not conversions.is_dir():
        raise CanonicalizationError(f"conversion directory does not exist: {conversions}")

    for meta, pool in pools:
        technical = f"{meta}__{pool}"
        source_dir = conversions / pool
        destination_dir = conversions / technical
        source_pair = [source_dir / f"{pool}{suffix}" for suffix in H5AD_SUFFIXES]
        destination_pair = [destination_dir / f"{technical}{suffix}" for suffix in H5AD_SUFFIXES]
        if not all(path.is_file() for path in source_pair):
            missing = [str(path) for path in source_pair if not path.is_file()]
            raise CanonicalizationError(
                f"missing legacy H5AD pair for {technical}: " + ", ".join(missing)
            )
        if destination_dir.exists() and not destination_dir.is_dir():
            raise CanonicalizationError(f"canonical path is not a directory: {destination_dir}")
        destination_dir.mkdir(exist_ok=True)
        for source, destination in zip(source_pair, destination_pair):
            if destination.exists() or destination.is_symlink():
                if not destination.is_file():
                    raise CanonicalizationError(f"canonical output is not a file: {destination}")
                continue
            destination.symlink_to(os.path.relpath(source, destination.parent))
        print(f"Canonicalized {technical}: {destination_dir}")
    return len(pools)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--scrnaseq-outdir", type=Path, required=True)
    args = parser.parse_args()
    try:
        return 0 if canonicalize(
            args.manifest.expanduser().resolve(strict=True),
            args.scrnaseq_outdir.expanduser().resolve(strict=True),
        ) >= 0 else 1
    except (OSError, CanonicalizationError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
