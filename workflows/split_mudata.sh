#!/usr/bin/env bash
set -euo pipefail

DEFAULT_CONTAINER="hypercite/split-mudata:1.1.0"

usage() {
    cat <<'USAGE'
Usage:
  split_mudata.sh \
    --config <experiment_config.yaml> \
    [--input-dir <processed_objects>] \
    [--output-dir <experiment-root>] \
    [--method-columns <comma-separated-columns>] \
    [--exclude-methods <comma-separated-columns>] \
    [--min-methods <integer>] \
    [--container <image>] \
    [--overwrite]

Testing overrides:
  --input-dir <processed_objects>
      Default in config mode: <output_root>/processed_objects
  --output-dir <experiment-root>
      Default in config mode: <output_root>
  --experiment-manifest <csv>  Override experiment.manifest
  --hashing-reference <csv>    Override references.hashing_reference

The experiment manifest is the source of truth for HTO-to-sample mappings.
The separate hashing_to_sample.csv input is intentionally not supported.

Pool files must be named <Meta_ID>__<Pool_ID>.h5mu. The input pool files are
updated with consensus columns before sample-level outputs are written.
USAGE
}

die() {
    echo "ERROR: $*" >&2
    exit 2
}

resolve_dir() {
    [[ -d "$1" ]] || die "directory does not exist: $1"
    (cd "$1" && pwd -P)
}

resolve_file() {
    [[ -f "$1" ]] || die "file does not exist: $1"
    local parent
    parent=$(cd "$(dirname "$1")" && pwd -P) || die "cannot resolve parent: $1"
    printf '%s/%s\n' "$parent" "$(basename "$1")"
}

input_dir=''
manifest=''
hashing_reference=''
experiment_config=''
output_dir=''
method_columns=''
exclude_methods=''
min_methods='1'
container_image=$DEFAULT_CONTAINER
overwrite=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input-dir) [[ $# -ge 2 ]] || die "$1 requires a value"; input_dir=$2; shift 2 ;;
        --config) [[ $# -ge 2 ]] || die "$1 requires a value"; experiment_config=$2; shift 2 ;;
        --experiment-manifest) [[ $# -ge 2 ]] || die "$1 requires a value"; manifest=$2; shift 2 ;;
        --hashing-reference) [[ $# -ge 2 ]] || die "$1 requires a value"; hashing_reference=$2; shift 2 ;;
        --output-dir) [[ $# -ge 2 ]] || die "$1 requires a value"; output_dir=$2; shift 2 ;;
        --method-columns) [[ $# -ge 2 ]] || die "$1 requires a value"; method_columns=$2; shift 2 ;;
        --exclude-methods) [[ $# -ge 2 ]] || die "$1 requires a value"; exclude_methods=$2; shift 2 ;;
        --min-methods) [[ $# -ge 2 ]] || die "$1 requires a value"; min_methods=$2; shift 2 ;;
        --container) [[ $# -ge 2 ]] || die "$1 requires a value"; container_image=$2; shift 2 ;;
        --overwrite) overwrite=true; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown argument: $1" ;;
    esac
done

[[ "$min_methods" =~ ^[1-9][0-9]*$ ]] || die "--min-methods must be a positive integer"
command -v python3 >/dev/null 2>&1 || die "python3 executable was not found"

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
resolver="$script_dir/../bin/resolve_experiment_config.py"
[[ -f "$resolver" ]] || die "missing config resolver: $resolver"
hto_checker="$script_dir/../bin/check_hto_manifest.py"
[[ -f "$hto_checker" ]] || die "missing HTO manifest checker: $hto_checker"
if [[ -n "$experiment_config" ]]; then
    [[ -n "$manifest" ]] || manifest=$(python3 "$resolver" --config "$experiment_config" --field manifest) \
        || die "could not resolve experiment.manifest from config"
    output_root=$(python3 "$resolver" --config "$experiment_config" --field output_root) \
        || die "could not resolve experiment.output_root from config"
    [[ -n "$input_dir" ]] || input_dir="$output_root/processed_objects"
    [[ -n "$output_dir" ]] || output_dir="$output_root"
fi
[[ -n "$manifest" ]] || die "--config or --experiment-manifest is required"

manifest=$(resolve_file "$manifest")
hto_status=$(python3 "$hto_checker" "$manifest") || die "could not inspect HTO status in manifest"
if [[ "$hto_status" == "NO_HTO" ]]; then
    echo "No HTO-enabled samples are present in the manifest; skipping split_mudata."
    exit 0
fi

[[ -n "$input_dir" ]] || die "--input-dir is required without --config"
[[ -n "$output_dir" ]] || die "--output-dir is required without --config"
input_dir=$(resolve_dir "$input_dir")
if [[ -z "$hashing_reference" ]]; then
    [[ -n "$experiment_config" ]] || die "--config or --hashing-reference is required for HTO-enabled samples"
    hashing_reference=$(python3 "$resolver" \
        --config "$experiment_config" --field hashing_reference) \
        || die "could not resolve references.hashing_reference from config"
fi
[[ -n "$hashing_reference" ]] || die "--config or --hashing-reference is required"
hashing_reference=$(resolve_file "$hashing_reference")
output_dir=$(mkdir -p "$output_dir" && cd "$output_dir" && pwd -P)

command -v docker >/dev/null 2>&1 || die "docker executable was not found"

[[ "$overwrite" == true ]] || die "--overwrite is required because pool H5MU files are updated in place"

helper=${script_dir}/../bin/split_mudata.py
[[ -f "$helper" ]] || die "missing helper script: $helper"

docker_args=(
    run --rm
    --security-opt seccomp=unconfined
    --user "$(id -u):$(id -g)"
    --volume "$input_dir:/input:rw"
    --volume "$manifest:/manifest/experiment_manifest.csv:ro"
    --volume "$hashing_reference:/manifest/hashing_reference.csv:ro"
    --volume "$output_dir:/output:rw"
    --volume "$helper:/usr/local/bin/split_mudata.py:ro"
    --entrypoint python
    "$container_image"
    /usr/local/bin/split_mudata.py
    --input-dir /input
    --experiment-manifest /manifest/experiment_manifest.csv
    --hashing-reference /manifest/hashing_reference.csv
    --output-dir /output
    --min-methods "$min_methods"
)

[[ -n "$method_columns" ]] && docker_args+=(--method-columns "$method_columns")
[[ -n "$exclude_methods" ]] && docker_args+=(--exclude-methods "$exclude_methods")
[[ "$overwrite" == true ]] && docker_args+=(--overwrite)

exec docker "${docker_args[@]}"
