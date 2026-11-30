#!/usr/bin/env python3
"""Create an experiment-specific nf-core/hadge params JSON file."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from validate_experiment_config import ConfigError, parse_yaml_map


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--defaults", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    try:
        config_path = args.config.expanduser().resolve(strict=True)
        defaults_path = args.defaults.expanduser().resolve(strict=True)
        config = parse_yaml_map(config_path)
        defaults = json.loads(defaults_path.read_text(encoding="utf-8"))
        if not isinstance(defaults, dict):
            raise ConfigError(f"HADGE defaults must be a JSON object: {defaults_path}")

        workflows = config.get("workflows", {})
        hadge = workflows.get("hadge", {}) if isinstance(workflows, dict) else {}
        if hadge is None:
            hadge = {}
        if not isinstance(hadge, dict):
            raise ConfigError("workflows.hadge must be a mapping")

        params = dict(defaults)
        for key in ("mode", "hash_tools"):
            value = hadge.get(key)
            if value not in (None, "", "null"):
                params[key] = value

        output = args.output.expanduser().resolve()
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(params, indent=2) + "\n", encoding="utf-8")
        print(output)
        return 0
    except (OSError, ConfigError, json.JSONDecodeError) as error:
        print(f"ERROR: {error}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
