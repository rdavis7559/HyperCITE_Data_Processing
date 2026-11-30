#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage:
  nf_scdownstream.sh \
    [--config <experiment_config.yaml>] \
    [--input <samplesheet.csv>] \
    [--outdir <directory>] \
    [--params-file <json>] \
    [--nextflow-config <file>] ... \
    [--profile <profile>] \
    [--doublet-detection <methods>] \
    [--revision <revision>] \
    [--resume]

With --config, input, output, params, revision, and profile are derived from
experiment.output_root and workflows.scdownstream. Explicit CLI values
override config-derived values.

The production default profile includes GPU support because the default
doublet_detection setting uses Solo. If a GPU is unavailable, override the
methods with:

  --doublet-detection scrublet,doubletdetection,scdblfinder

This may be less accurate than Solo for the intended workflow.
USAGE
}

die() {
    echo "ERROR: $*" >&2
    exit 2
}

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
repo_root=$(cd "$script_dir/.." && pwd -P)
resolver="$repo_root/bin/resolve_experiment_config.py"
INPUT=''
OUTDIR=''
CONFIG=''
PARAMS_FILE="$repo_root/configs/nfcore/params_scdownstream.json"
PROFILE='cluster,docker_unconfined,publicAWS,gpu'
DOUBLETS=''
REVISION='9b46a2b66047781886d7b2f33dba63f586054872'
RESUME=false
NEXTFLOW_CONFIGS=()
INPUT_SET=false
OUTDIR_SET=false
PARAMS_SET=false
PROFILE_SET=false
REVISION_SET=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --config) [[ $# -ge 2 ]] || die "$1 requires a value"; CONFIG=$2; shift 2 ;;
        --input) [[ $# -ge 2 ]] || die "$1 requires a value"; INPUT=$2; INPUT_SET=true; shift 2 ;;
        --outdir) [[ $# -ge 2 ]] || die "$1 requires a value"; OUTDIR=$2; OUTDIR_SET=true; shift 2 ;;
        --params-file) [[ $# -ge 2 ]] || die "$1 requires a value"; PARAMS_FILE=$2; PARAMS_SET=true; shift 2 ;;
        --nextflow-config) [[ $# -ge 2 ]] || die "$1 requires a value"; NEXTFLOW_CONFIGS+=("$2"); shift 2 ;;
        --profile) [[ $# -ge 2 ]] || die "$1 requires a value"; PROFILE=$2; PROFILE_SET=true; shift 2 ;;
        --doublet-detection) [[ $# -ge 2 ]] || die "$1 requires a value"; DOUBLETS=$2; shift 2 ;;
        --revision) [[ $# -ge 2 ]] || die "$1 requires a value"; REVISION=$2; REVISION_SET=true; shift 2 ;;
        --resume) RESUME=true; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown argument: $1" ;;
    esac
done

if [[ -n "$CONFIG" ]]; then
    [[ -f "$CONFIG" ]] || die "experiment config does not exist: $CONFIG"
    command -v python3 >/dev/null 2>&1 || die "python3 executable was not found"
    [[ -f "$resolver" ]] || die "missing config resolver: $resolver"
    if [[ "$INPUT_SET" == false ]]; then
        INPUT=$(python3 "$resolver" --config "$CONFIG" --field scdownstream_input) \
            || die "could not derive scdownstream samplesheet from config"
    fi
    if [[ "$OUTDIR_SET" == false ]]; then
        output_root=$(python3 "$resolver" --config "$CONFIG" --field output_root) \
            || die "could not resolve experiment.output_root from config"
        OUTDIR="$output_root/scdownstream"
    fi
    if [[ "$PARAMS_SET" == false ]]; then
        PARAMS_FILE=$(python3 "$resolver" --config "$CONFIG" --field scdownstream_params) \
            || die "could not derive scdownstream params file from config"
    fi
    if [[ "$REVISION_SET" == false ]]; then
        REVISION=$(python3 "$resolver" --config "$CONFIG" --field scdownstream_revision) \
            || die "could not resolve workflows.scdownstream.revision from config"
    fi
    if [[ "$PROFILE_SET" == false ]]; then
        PROFILE=$(python3 "$resolver" --config "$CONFIG" --field profile) \
            || die "could not resolve execution.profile from config"
    fi
fi

[[ -n "$INPUT" ]] || die "--input is required"
[[ -n "$OUTDIR" ]] || die "--outdir is required"
[[ -f "$INPUT" ]] || die "input samplesheet does not exist: $INPUT"
[[ -f "$PARAMS_FILE" ]] || die "params file does not exist: $PARAMS_FILE"
for config in "${NEXTFLOW_CONFIGS[@]}"; do
    [[ -f "$config" ]] || die "Nextflow config does not exist: $config"
done
command -v nextflow >/dev/null 2>&1 || die "nextflow executable was not found"

args=(
    run nf-core/scdownstream
    -r "$REVISION"
    -profile "$PROFILE"
    --input "$INPUT"
    --outdir "$OUTDIR"
    -params-file "$PARAMS_FILE"
    --multiqc_title "$(basename "$(cd "$(dirname "$OUTDIR")" && pwd -P)")"
)
for config in "${NEXTFLOW_CONFIGS[@]}"; do
    args+=(-c "$config")
done

if [[ -n "$DOUBLETS" ]]; then
    args+=(--doublet_detection "$DOUBLETS")
fi
if [[ "$RESUME" == true ]]; then
    args+=(-resume)
fi

exec env NXF_SYNTAX_PARSER=v1 nextflow "${args[@]}"
