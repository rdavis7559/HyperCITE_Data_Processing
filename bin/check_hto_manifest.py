#!/usr/bin/env python3
"""Report whether a canonical experiment manifest contains HTO samples."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    args = parser.parse_args()
    try:
        path = args.manifest.expanduser().resolve(strict=True)
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            if "hto_enabled" not in (reader.fieldnames or []):
                raise ValueError(f"manifest is missing required hto_enabled column: {path}")
            rows = list(reader)
        if not rows:
            raise ValueError(f"manifest contains no rows: {path}")

        enabled = []
        for line, row in enumerate(rows, start=2):
            value = (row.get("hto_enabled") or "").strip().lower()
            if value not in {"true", "false"}:
                raise ValueError(f"hto_enabled must be true or false on manifest line {line}")
            enabled.append(value == "true")

        print("HAS_HTO" if any(enabled) else "NO_HTO")
        return 0
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
