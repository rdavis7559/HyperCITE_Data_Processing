#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage:
  validate_experiment_config.sh --config <experiment_config.yaml> [--check-paths]

The checked-in examples use portable placeholder paths. Use --check-paths for a
production config after replacing those placeholders with real references and
input locations.
USAGE
}

die() { echo "ERROR: $*" >&2; exit 2; }

config=''
check_paths=false
while [[ $# -gt 0 ]]; do
    case "$1" in
        --config) [[ $# -ge 2 ]] || die "--config requires a value"; config=$2; shift 2 ;;
        --check-paths) check_paths=true; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown argument: $1" ;;
    esac
done

[[ -n "$config" ]] || die "--config is required"
command -v python3 >/dev/null 2>&1 || die "python3 executable was not found"
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
helper="$script_dir/../bin/validate_experiment_config.py"
[[ -f "$helper" ]] || die "missing helper script: $helper"

args=("$helper" --config "$config")
[[ "$check_paths" == true ]] && args+=(--check-paths)
exec python3 "${args[@]}"
