#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  mudata_generation.sh \
    --config <experiment_config.yaml> \
    [--output-dir <experiment-root>] \
    [--experiment-manifest <experiment_manifest.csv>] \
    [--manifest <mudata_manifest.csv>] \
    [--soupx-layer <layer>] \
    [--container <image>] \
    [--overwrite]

Legacy/manual mode:
  mudata_generation.sh \
    --manifest <mudata_manifest.csv> \
    --output-dir <experiment-root> \
    [--soupx-layer <layer>] \
    [--container <image>] \
    [--overwrite]

The output is written to:
  <output-dir>/processed_objects/<sample>.h5mu for no-HTO rows
  <output-dir>/processed_objects/<meta_id>__<pool_id>.h5mu for HTO rows

Manifest columns:
  sample (or sample_id),finalized_rna,soupx_h5ad,adt_matrix,hto_matrix,hadge_assignments,hto_features

Optional metadata columns:
  experiment_id,meta_id,pool_id,protocol,hto_enabled,hto_features

When hto_enabled=false, hto_matrix and hadge_assignments are blank and the
sample-level H5MU is written directly. When hto_enabled=true, both inputs are
required and the output is a pool-level H5MU for split_mudata.

In config-first mode, the canonical experiment manifest and output tree are
resolved from experiment_config.yaml. The wrapper generates
<output_root>/mudata_generation_manifest.csv from the completed scrnaseq,
scdownstream, HTO, and HADGE outputs unless --manifest supplies a complete
MuData manifest as an explicit testing override.
EOF
}

die() {
    echo "ERROR: $*" >&2
    exit 1
}

absolute_existing_file() {
    local path=$1
    [[ -f "$path" ]] || die "file does not exist: $path"
    local parent
    parent=$(cd "$(dirname "$path")" && pwd -P) || die "could not resolve file: $path"
    printf '%s/%s\n' "$parent" "$(basename "$path")"
}

absolute_existing_path() {
    local path=$1
    [[ -e "$path" ]] || die "path does not exist: $path"
    if [[ -d "$path" ]]; then
        (cd "$path" && pwd -P)
    else
        absolute_existing_file "$path"
    fi
}

manifest=''
experiment_manifest=''
experiment_config=''
output_dir=''
soupx_layer='ambient_corrected_soupx'
container_image='hypercite/mudata-generation:1.1.3'
overwrite=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --config)
            [[ $# -ge 2 ]] || die "--config requires a value"
            experiment_config=$2
            shift 2
            ;;
        --experiment-manifest)
            [[ $# -ge 2 ]] || die "--experiment-manifest requires a value"
            experiment_manifest=$2
            shift 2
            ;;
        --manifest)
            [[ $# -ge 2 ]] || die "--manifest requires a value"
            manifest=$2
            shift 2
            ;;
        --output-dir)
            [[ $# -ge 2 ]] || die "--output-dir requires a value"
            output_dir=$2
            shift 2
            ;;
        --soupx-layer)
            [[ $# -ge 2 ]] || die "--soupx-layer requires a value"
            soupx_layer=$2
            shift 2
            ;;
        --container)
            [[ $# -ge 2 ]] || die "--container requires a value"
            container_image=$2
            shift 2
            ;;
        --overwrite)
            overwrite=true
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            die "unknown argument: $1"
            ;;
    esac
done

command -v docker >/dev/null 2>&1 || die "docker executable was not found"

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
resolver="$script_dir/../bin/resolve_experiment_config.py"
manifest_helper="$script_dir/../bin/prepare_mudata_manifest.py"
[[ -f "$resolver" ]] || die "missing config resolver: $resolver"
[[ -f "$manifest_helper" ]] || die "missing MuData manifest helper: $manifest_helper"

output_root=''
if [[ -n "$experiment_config" ]]; then
    output_root=$(python3 "$resolver" --config "$experiment_config" --field output_root) \
        || die "could not resolve experiment.output_root from config"
    [[ -n "$output_dir" ]] || output_dir="$output_root"
    if [[ -z "$manifest" ]]; then
        [[ -n "$experiment_manifest" ]] || experiment_manifest=$(python3 "$resolver" \
            --config "$experiment_config" --field manifest) \
            || die "could not resolve experiment.manifest from config"
    fi
fi

[[ -n "$output_dir" ]] || die "--output-dir is required without --config"

if [[ -z "$manifest" ]]; then
    [[ -n "$experiment_config" ]] || die "--manifest is required without --config"
    [[ -n "$experiment_manifest" ]] || die "could not resolve canonical experiment manifest"
    experiment_manifest=$(absolute_existing_file "$experiment_manifest")
    if [[ -z "$output_root" ]]; then
        [[ -d "$output_dir" ]] || die "output directory does not exist: $output_dir"
        output_root=$(cd "$output_dir" && pwd -P)
    fi
    manifest="$output_root/mudata_generation_manifest.csv"
    python3 "$manifest_helper" \
        --manifest "$experiment_manifest" \
        --scrnaseq-outdir "$output_root/scrnaseq" \
        --scdownstream-outdir "$output_root/scdownstream" \
        --experiment-root "$output_root" \
        --hadge-outdir "$output_root/hadge" \
        --output "$manifest" \
        || die "could not generate config-driven MuData manifest"
fi

mkdir -p "$output_dir"
output_dir=$(cd "$output_dir" && pwd -P) || die "could not resolve output directory: $output_dir"
manifest=$(absolute_existing_file "$manifest")

declare -a source_paths
while IFS= read -r source_path; do
    [[ -n "$source_path" ]] || continue
    source_paths+=("$source_path")
done < <(python3 - "$manifest" <<'PY'
import csv
import sys
from pathlib import Path

manifest = Path(sys.argv[1])
required = {
    "finalized_rna",
    "adt_matrix",
}
with manifest.open(newline="", encoding="utf-8") as handle:
    reader = csv.DictReader(handle)
    fieldnames = set(reader.fieldnames or [])
    if "sample" not in fieldnames and "sample_id" in fieldnames:
        fieldnames.add("sample")
    if not reader.fieldnames or not required.issubset(fieldnames):
        missing = sorted(required - fieldnames)
        raise SystemExit(f"manifest is missing required columns: {', '.join(missing)}")
    rows = list(reader)
if not rows:
    raise SystemExit("manifest contains no sample rows")
for row in rows:
    if any("," in (row.get(column) or "") for column in required):
        raise SystemExit("manifest paths and sample IDs cannot contain commas")
    for column in ("finalized_rna", "soupx_h5ad", "adt_matrix", "hla_matrix", "hla_annotation", "hto_matrix", "hadge_assignments"):
        if row.get(column, ""):
            print(row[column])
PY
)

declare -a docker_args
docker_args=(
    run --rm
    --security-opt seccomp=unconfined
    --user "$(id -u):$(id -g)"
    --volume "$manifest:/input/manifest.csv:ro"
    --volume "$output_dir:$output_dir:rw"
)

mounted_paths=()
for source_path in "${source_paths[@]}"; do
    [[ -n "$source_path" ]] || continue
    source_path=$(absolute_existing_path "$source_path")
    already_mounted=false
    if (( ${#mounted_paths[@]} > 0 )); then
        for mounted_path in "${mounted_paths[@]}"; do
            if [[ "$mounted_path" == "$source_path" ]]; then
                already_mounted=true
                break
            fi
        done
    fi
    if [[ "$already_mounted" == false ]]; then
        docker_args+=(--volume "$source_path:$source_path:ro")
        mounted_paths+=("$source_path")
    fi
done

docker_args+=(
    "$container_image"
    --manifest /input/manifest.csv
    --output-dir "$output_dir"
    --soupx-layer "$soupx_layer"
)
if [[ "$overwrite" == true ]]; then
    docker_args+=(--overwrite)
fi

exec docker "${docker_args[@]}"
