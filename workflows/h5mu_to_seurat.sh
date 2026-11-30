#!/usr/bin/env bash
set -Eeuo pipefail

usage() {
    cat <<'USAGE'
Usage:
  h5mu_to_seurat.sh --config <experiment_config.yaml> [options]
  h5mu_to_seurat.sh --input-dir <directory> [options]

Input selection:
  --config <file>          Derive <output_root>/processed_objects from the
                           experiment configuration
  --input-dir <directory>  Explicit input directory; overrides --config

Options:
  --container <image>      Container image
                           default: hypercite/h5mu-to-seurat:1.0.2
  --report-dir <directory> Module MultiQC directory
                           default: ../h5mu_to_seurat/multiqc relative to input
  --overwrite              Replace existing .seurat.rds and MultiQC outputs
  -h, --help               Show this help message
USAGE
}

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
resolver="$script_dir/../bin/resolve_experiment_config.py"
python_helper="$(cd "$script_dir/../bin" && pwd -P)/h5mu_to_seurat.py"
r_helper="$(cd "$script_dir/../bin" && pwd -P)/h5mu_to_seurat.R"

[[ -f "$python_helper" ]] || { echo "ERROR: Python helper not found: $python_helper" >&2; exit 1; }
[[ -f "$r_helper" ]] || { echo "ERROR: R helper not found: $r_helper" >&2; exit 1; }

CONFIG=""
INPUT_DIR=""
CONTAINER="hypercite/h5mu-to-seurat:1.0.2"
REPORT_DIR=""
OVERWRITE=0

while (($#)); do
    case "$1" in
        --config)
            [[ $# -ge 2 ]] || { echo "ERROR: --config requires a value" >&2; exit 2; }
            CONFIG=$2
            shift 2
            ;;
        --input-dir)
            [[ $# -ge 2 ]] || { echo "ERROR: --input-dir requires a value" >&2; exit 2; }
            INPUT_DIR=$2
            shift 2
            ;;
        --container)
            [[ $# -ge 2 ]] || { echo "ERROR: --container requires a value" >&2; exit 2; }
            CONTAINER=$2
            shift 2
            ;;
        --report-dir)
            [[ $# -ge 2 ]] || { echo "ERROR: --report-dir requires a value" >&2; exit 2; }
            REPORT_DIR=$2
            shift 2
            ;;
        --overwrite)
            OVERWRITE=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "ERROR: Unknown argument: $1" >&2
            usage >&2
            exit 2
            ;;
    esac
done

if [[ -n "$CONFIG" ]]; then
    [[ -f "$resolver" ]] || { echo "ERROR: config resolver not found: $resolver" >&2; exit 1; }
    command -v python3 >/dev/null 2>&1 || { echo "ERROR: python3 is required with --config" >&2; exit 1; }
    output_root=$(python3 "$resolver" --config "$CONFIG" --field output_root) || exit $?
    if [[ -z "$INPUT_DIR" ]]; then
        INPUT_DIR="$output_root/processed_objects"
    fi
fi

[[ -n "$INPUT_DIR" ]] || { echo "ERROR: --config or --input-dir is required" >&2; usage >&2; exit 2; }
[[ -d "$INPUT_DIR" ]] || { echo "ERROR: input directory does not exist: $INPUT_DIR" >&2; exit 1; }
command -v docker >/dev/null 2>&1 || { echo "ERROR: docker is required" >&2; exit 1; }

INPUT_DIR=$(cd "$INPUT_DIR" && pwd -P)
if [[ -z "$REPORT_DIR" ]]; then
    REPORT_DIR="$(dirname "$INPUT_DIR")/h5mu_to_seurat/multiqc"
fi
mkdir -p "$REPORT_DIR" || { echo "ERROR: could not create report directory: $REPORT_DIR" >&2; exit 1; }
REPORT_DIR=$(cd "$REPORT_DIR" && pwd -P)

DOCKER_ARGS=(
    run --rm
    --security-opt seccomp=unconfined
    --user "$(id -u):$(id -g)"
    --volume "$INPUT_DIR:/input:rw"
    --volume "$REPORT_DIR:/report:rw"
    --volume "$python_helper:/usr/local/bin/h5mu_to_seurat.py:ro"
    --volume "$r_helper:/usr/local/bin/h5mu_to_seurat.R:ro"
    "$CONTAINER"
    --input-dir /input
    --report-dir /report
)

if ((OVERWRITE)); then
    DOCKER_ARGS+=(--overwrite)
fi

exec docker "${DOCKER_ARGS[@]}"
