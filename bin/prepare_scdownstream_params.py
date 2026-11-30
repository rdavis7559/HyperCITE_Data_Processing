#!/usr/bin/env python3
"""Generate experiment-specific nf-core/scdownstream parameters."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from validate_experiment_config import ConfigError, parse_yaml_map, require  # noqa: E402


DEFAULTS = {
    "qc_only": True,
    "unify_gene_symbols": False,
    "aggregate_isoforms": False,
    "doublet_detection": "solo,doubletdetection,scdblfinder",
    "ambient_correction": "soupx",
    "cell_cycle_scoring": False,
    "doublet_detection_threshold": 2,
    "ambient_corrected_integration": False,
    "tords": True,
    "save_intermediates": True,
}


def coerce_value(value, default):
    """Preserve the JSON type declared by the stable workflow defaults."""
    if isinstance(default, bool):
        if isinstance(value, bool):
            return value
        text = str(value).strip().lower()
        if text in {"true", "false"}:
            return text == "true"
        raise ConfigError(f"invalid boolean value: {value!r}")
    if isinstance(default, int) and not isinstance(default, bool):
        try:
            return int(value)
        except (TypeError, ValueError) as error:
            raise ConfigError(f"invalid integer value: {value!r}") from error
    return value


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    try:
        config = args.config.expanduser().resolve(strict=True)
        data = parse_yaml_map(config)
        require(data, "experiment.experiment_id")
        workflow = data.get("workflows", {}).get("scdownstream")
        if not isinstance(workflow, dict):
            raise ConfigError("missing required config section: workflows.scdownstream")

        params = dict(DEFAULTS)
        for key in DEFAULTS:
            if key in workflow and workflow[key] not in (None, ""):
                params[key] = coerce_value(workflow[key], DEFAULTS[key])

        output = args.output.expanduser().resolve()
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(params, indent=2) + "\n", encoding="utf-8")
        print(output)
        return 0
    except (OSError, ConfigError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
