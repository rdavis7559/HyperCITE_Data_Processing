#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage:
  nf_hadge.sh \
    [--config <experiment_config.yaml>] \
    [--experiment-manifest <experiment_manifest.csv>] \
    [--input <hadge_samplesheet.csv>] \
    [--outdir <directory>] \
    [--params-file <json>] \
    [--nextflow-config <file>] ... \
    [--revision <revision>] \
    [--profile <profile>] \
    [--resume]

With --config, the HADGE samplesheet, output directory, params JSON, revision,
and profile are derived from the experiment configuration. Explicit CLI values
override the corresponding config-derived values. If every manifest row has
hto_enabled=FALSE, the launcher exits successfully and skips nf-core/hadge.
USAGE
}

die() { echo "ERROR: $*" >&2; exit 2; }

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
repo_root=$(cd "$script_dir/.." && pwd -P)
resolver="$repo_root/bin/resolve_experiment_config.py"
hto_checker="$repo_root/bin/check_hto_manifest.py"
[[ -f "$resolver" ]] || die "missing config resolver: $resolver"
[[ -f "$hto_checker" ]] || die "missing HTO manifest checker: $hto_checker"
params_generator="$repo_root/bin/prepare_hadge_params.py"
[[ -f "$params_generator" ]] || die "missing HADGE params generator: $params_generator"
INPUT=''
OUTDIR=''
EXPERIMENT_CONFIG=''
EXPERIMENT_MANIFEST=''
PARAMS_FILE="$repo_root/configs/nfcore/params_hadge.json"
REVISION='fa0c1e2788710d2df8204eec6dd38819540cc4c5'
PROFILE='cluster,docker_unconfined,publicAWS'
RESUME=false
NEXTFLOW_CONFIGS=()
INPUT_SET=false
OUTDIR_SET=false
PARAMS_SET=false
REVISION_SET=false
PROFILE_SET=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --config) [[ $# -ge 2 ]] || die "$1 requires a value"; EXPERIMENT_CONFIG=$2; shift 2 ;;
        --experiment-manifest) [[ $# -ge 2 ]] || die "$1 requires a value"; EXPERIMENT_MANIFEST=$2; shift 2 ;;
        --input) [[ $# -ge 2 ]] || die "$1 requires a value"; INPUT=$2; INPUT_SET=true; shift 2 ;;
        --outdir) [[ $# -ge 2 ]] || die "$1 requires a value"; OUTDIR=$2; OUTDIR_SET=true; shift 2 ;;
        --params-file) [[ $# -ge 2 ]] || die "$1 requires a value"; PARAMS_FILE=$2; PARAMS_SET=true; shift 2 ;;
        --nextflow-config) [[ $# -ge 2 ]] || die "$1 requires a value"; NEXTFLOW_CONFIGS+=("$2"); shift 2 ;;
        --revision) [[ $# -ge 2 ]] || die "$1 requires a value"; REVISION=$2; REVISION_SET=true; shift 2 ;;
        --profile) [[ $# -ge 2 ]] || die "$1 requires a value"; PROFILE=$2; PROFILE_SET=true; shift 2 ;;
        --resume) RESUME=true; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown argument: $1" ;;
    esac
done

if [[ -n "$EXPERIMENT_CONFIG" || -n "$EXPERIMENT_MANIFEST" ]]; then
    command -v python3 >/dev/null 2>&1 || die "python3 executable was not found"
fi
if [[ -n "$EXPERIMENT_CONFIG" ]]; then
    [[ -n "$EXPERIMENT_MANIFEST" ]] || EXPERIMENT_MANIFEST=$(python3 "$resolver" \
        --config "$EXPERIMENT_CONFIG" --field manifest) \
        || die "could not resolve experiment.manifest from config"
fi
if [[ -n "$EXPERIMENT_MANIFEST" ]]; then
    [[ -f "$EXPERIMENT_MANIFEST" ]] || die "experiment manifest does not exist: $EXPERIMENT_MANIFEST"
    hto_status=$(python3 "$hto_checker" "$EXPERIMENT_MANIFEST") \
        || die "could not inspect HTO status in manifest"
    if [[ "$hto_status" == "NO_HTO" ]]; then
        echo "No HTO-enabled samples are present in the manifest; skipping nf-core/hadge."
        exit 0
    fi
fi

if [[ -n "$EXPERIMENT_CONFIG" ]]; then
    output_root=$(python3 "$resolver" --config "$EXPERIMENT_CONFIG" --field output_root) \
        || die "could not resolve experiment.output_root from config"
    if [[ "$INPUT_SET" == false ]]; then
        INPUT=$(python3 "$resolver" --config "$EXPERIMENT_CONFIG" --field hadge_input) \
            || die "could not derive HADGE samplesheet from config"
    fi
    if [[ "$OUTDIR_SET" == false ]]; then
        OUTDIR="$output_root/hadge"
    fi
    if [[ "$PARAMS_SET" == false ]]; then
        PARAMS_FILE=$(python3 "$resolver" --config "$EXPERIMENT_CONFIG" --field hadge_params) \
            || die "could not derive HADGE params path from config"
        python3 "$params_generator" \
            --config "$EXPERIMENT_CONFIG" \
            --defaults "$repo_root/configs/nfcore/params_hadge.json" \
            --output "$PARAMS_FILE" >/dev/null \
            || die "could not generate HADGE params file"
    fi
    if [[ "$REVISION_SET" == false ]]; then
        REVISION=$(python3 "$resolver" --config "$EXPERIMENT_CONFIG" --field hadge_revision) \
            || die "could not resolve workflows.hadge.revision from config"
    fi
    if [[ "$PROFILE_SET" == false ]]; then
        PROFILE=$(python3 "$resolver" --config "$EXPERIMENT_CONFIG" --field profile) \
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
    run nf-core/hadge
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
[[ "$RESUME" == true ]] && args+=(-resume)
exec env NXF_SYNTAX_PARSER=v1 nextflow "${args[@]}"
