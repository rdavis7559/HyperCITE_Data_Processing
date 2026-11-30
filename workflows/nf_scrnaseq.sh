#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage:
  nf_scrnaseq.sh \
    [--config <experiment_config.yaml>] \
    [--input <nf-core-scrnaseq-samplesheet.csv>] \
    [--outdir <directory>] \
    [--cellranger-multi-barcodes <csv>] \
    [--params-file <json>] \
    [--nextflow-config <file>] ... \
    [--profile <profile>] \
    [--revision <revision>] \
    [--resume]

With --config, input, output, params, revision, profile, and the Flex barcode
sheet are derived from experiment.output_root and the workflow settings. Any
explicit CLI value overrides the corresponding config-derived value.
USAGE
}

die() { echo "ERROR: $*" >&2; exit 2; }

INPUT=''
OUTDIR=''
BARCODES=''
CONFIG=''
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
repo_root=$(cd "$script_dir/.." && pwd -P)
resolver="$repo_root/bin/resolve_experiment_config.py"
PARAMS_FILE="$repo_root/configs/nfcore/params_scrnaseq.json"
PROFILE='cluster,docker_unconfined,publicAWS'
REVISION='4.2.0'
RESUME=false
NEXTFLOW_CONFIGS=()
INPUT_SET=false
OUTDIR_SET=false
BARCODES_SET=false
PARAMS_SET=false
PROFILE_SET=false
REVISION_SET=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --config) [[ $# -ge 2 ]] || die "$1 requires a value"; CONFIG=$2; shift 2 ;;
        --input) [[ $# -ge 2 ]] || die "$1 requires a value"; INPUT=$2; INPUT_SET=true; shift 2 ;;
        --outdir) [[ $# -ge 2 ]] || die "$1 requires a value"; OUTDIR=$2; OUTDIR_SET=true; shift 2 ;;
        --cellranger-multi-barcodes) [[ $# -ge 2 ]] || die "$1 requires a value"; BARCODES=$2; BARCODES_SET=true; shift 2 ;;
        --params-file) [[ $# -ge 2 ]] || die "$1 requires a value"; PARAMS_FILE=$2; PARAMS_SET=true; shift 2 ;;
        --nextflow-config) [[ $# -ge 2 ]] || die "$1 requires a value"; NEXTFLOW_CONFIGS+=("$2"); shift 2 ;;
        --profile) [[ $# -ge 2 ]] || die "$1 requires a value"; PROFILE=$2; PROFILE_SET=true; shift 2 ;;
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
    output_root=$(python3 "$resolver" --config "$CONFIG" --field output_root) \
        || die "could not resolve experiment.output_root from config"
    if [[ "$INPUT_SET" == false ]]; then
        INPUT=$(python3 "$resolver" --config "$CONFIG" --field scrnaseq_input) \
            || die "could not derive scrnaseq samplesheet from config"
    fi
    if [[ "$OUTDIR_SET" == false ]]; then
        OUTDIR="$output_root/scrnaseq"
    fi
    if [[ "$PARAMS_SET" == false ]]; then
        PARAMS_FILE=$(python3 "$resolver" --config "$CONFIG" --field scrnaseq_params) \
            || die "could not derive scrnaseq params file from config"
    fi
    if [[ "$REVISION_SET" == false ]]; then
        REVISION=$(python3 "$resolver" --config "$CONFIG" --field scrnaseq_revision) \
            || die "could not resolve workflows.scrnaseq.revision from config"
    fi
    if [[ "$PROFILE_SET" == false ]]; then
        PROFILE=$(python3 "$resolver" --config "$CONFIG" --field profile) \
            || die "could not resolve execution.profile from config"
    fi
    if [[ "$BARCODES_SET" == false ]]; then
        protocol=$(python3 "$resolver" --config "$CONFIG" --field protocol) \
            || die "could not resolve experiment.protocol from config"
        if [[ "$protocol" == flex ]]; then
            BARCODES=$(python3 "$resolver" --config "$CONFIG" --field scrnaseq_barcodes) \
                || die "could not derive Flex barcode sheet from config"
        fi
    fi
fi

[[ -n "$INPUT" ]] || die "--input is required"
[[ -n "$OUTDIR" ]] || die "--outdir is required"
[[ -f "$INPUT" ]] || die "input samplesheet does not exist: $INPUT"
[[ -f "$PARAMS_FILE" ]] || die "params file does not exist: $PARAMS_FILE"
[[ -z "$BARCODES" || -f "$BARCODES" ]] || die "barcode sheet does not exist: $BARCODES"
for config in "${NEXTFLOW_CONFIGS[@]}"; do
    [[ -f "$config" ]] || die "Nextflow config does not exist: $config"
done
command -v nextflow >/dev/null 2>&1 || die "nextflow executable was not found"

args=(
    run nf-core/scrnaseq
    -r "$REVISION"
    -profile "$PROFILE"
    --input "$INPUT"
    --outdir "$OUTDIR"
    -params-file "$PARAMS_FILE"
)
for config in "${NEXTFLOW_CONFIGS[@]}"; do
    args+=(-c "$config")
done
[[ -n "$BARCODES" ]] && args+=(--cellranger_multi_barcodes "$BARCODES")
[[ "$RESUME" == true ]] && args+=(-resume)

env NXF_SYNTAX_PARSER=v1 nextflow "${args[@]}"

canonicalizer="$repo_root/bin/canonicalize_scrnaseq_outputs.py"
[[ -f "$canonicalizer" ]] || die "missing output canonicalizer: $canonicalizer"
if [[ -n "$CONFIG" ]]; then
    manifest=$(python3 "$resolver" --config "$CONFIG" --field manifest) \
        || die "could not derive experiment manifest for output canonicalization"
    python3 "$canonicalizer" --manifest "$manifest" --scrnaseq-outdir "$OUTDIR" \
        || die "could not canonicalize Flex Cell Ranger outputs"
else
    echo "WARNING: output canonicalization skipped without --config; provide config for Flex Meta__Pool normalization" >&2
fi
