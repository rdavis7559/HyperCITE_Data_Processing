#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage:
  prep_scdownstream.sh \
    --config <experiment_config.yaml> [options]

Testing override:
  --experiment-manifest <csv>

Required:
  --config <experiment_config.yaml>
      Canonical experiment configuration. The experiment manifest is resolved
      from experiment.manifest.
      HTO-enabled rows are grouped by Meta_ID/Pool_ID; HTO-disabled rows remain
      sample-level.

Options:
  --scrnaseq-outdir <directory>
      nf-core/scrnaseq output directory. Default in config mode:
      <output_root>/scrnaseq
  --output <csv>
      Output samplesheet path. Default in config mode:
      <output_root>/scdownstream_samplesheet.csv
  --max-mito-percentage <number>
      Maximum mitochondrial percentage. Default: 15
  --log1p-total-counts-nmads <number>
      log1p total-counts NMAD threshold. Default: 0
  --symbol-col <column>
      H5AD gene-symbol column. Default: gene_symbols
  --container <image>
      Container used for conditional H5AD feature alignment. Default:
      hypercite/mudata-generation:1.1.3
  --skip-feature-alignment
      Skip the H5AD feature-axis check/alignment. This is intended for local
      smoke tests only; production runs should leave alignment enabled.
  -h, --help
      Show this help message

Example:
  ./prep_scdownstream.sh \
    --config /path/to/Demo_Experiment_001/experiment_config.yaml
USAGE
}

die() { echo "ERROR: $*" >&2; exit 1; }

require_value() {
    local option=$1
    local value=${2:-}
    [[ -n "$value" && "$value" != -* ]] || die "${option} requires a value"
}

is_nonnegative_number() { [[ "$1" =~ ^[0-9]+([.][0-9]+)?$ ]]; }

absolute_existing_dir() {
    [[ -d "$1" ]] || die "directory does not exist: $1"
    (cd "$1" && pwd -P)
}

absolute_existing_file() {
    [[ -f "$1" ]] || die "file does not exist: $1"
    local parent
    parent=$(cd "$(dirname "$1")" && pwd -P) || die "cannot resolve path: $1"
    printf '%s/%s\n' "$parent" "$(basename "$1")"
}

absolute_output_path() {
    local input=$1
    local parent
    parent=$(cd "$(dirname "$input")" 2>/dev/null && pwd -P) \
        || die "output parent directory does not exist: $(dirname "$input")"
    printf '%s/%s\n' "$parent" "$(basename "$input")"
}

SCRNASEQ_OUTDIR=""
EXPERIMENT_MANIFEST=""
EXPERIMENT_CONFIG=""
OUTPUT=""
MAX_MITO_PERCENTAGE=15
LOG1P_TOTAL_COUNTS_NMADS=0
SYMBOL_COL=gene_symbols
CONTAINER_IMAGE='hypercite/mudata-generation:1.1.3'
SKIP_FEATURE_ALIGNMENT=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --scrnaseq-outdir) require_value "$1" "${2:-}"; SCRNASEQ_OUTDIR=$2; shift 2 ;;
        --config) require_value "$1" "${2:-}"; EXPERIMENT_CONFIG=$2; shift 2 ;;
        --experiment-manifest) require_value "$1" "${2:-}"; EXPERIMENT_MANIFEST=$2; shift 2 ;;
        --output) require_value "$1" "${2:-}"; OUTPUT=$2; shift 2 ;;
        --max-mito-percentage) require_value "$1" "${2:-}"; MAX_MITO_PERCENTAGE=$2; shift 2 ;;
        --log1p-total-counts-nmads) require_value "$1" "${2:-}"; LOG1P_TOTAL_COUNTS_NMADS=$2; shift 2 ;;
        --symbol-col) require_value "$1" "${2:-}"; SYMBOL_COL=$2; shift 2 ;;
        --container) require_value "$1" "${2:-}"; CONTAINER_IMAGE=$2; shift 2 ;;
        --skip-feature-alignment) SKIP_FEATURE_ALIGNMENT=true; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown option: $1" ;;
    esac
done

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
resolver="$script_dir/../bin/resolve_experiment_config.py"
[[ -f "$resolver" ]] || die "missing config resolver: $resolver"
output_root=""
if [[ -n "$EXPERIMENT_CONFIG" ]]; then
    output_root=$(python3 "$resolver" --config "$EXPERIMENT_CONFIG" --field output_root) \
        || die "could not resolve experiment.output_root from config"
    if [[ -z "$SCRNASEQ_OUTDIR" ]]; then
        SCRNASEQ_OUTDIR="$output_root/scrnaseq"
    fi
    if [[ -z "$EXPERIMENT_MANIFEST" ]]; then
        EXPERIMENT_MANIFEST=$(python3 "$resolver" --config "$EXPERIMENT_CONFIG" --field manifest) \
            || die "could not resolve experiment.manifest from config"
    fi
fi
[[ -n "$SCRNASEQ_OUTDIR" ]] || { usage >&2; die "--scrnaseq-outdir is required without --config"; }
[[ -n "$EXPERIMENT_MANIFEST" ]] || { usage >&2; die "--config or --experiment-manifest is required"; }
is_nonnegative_number "$MAX_MITO_PERCENTAGE" || die "--max-mito-percentage must be a non-negative number: $MAX_MITO_PERCENTAGE"
is_nonnegative_number "$LOG1P_TOTAL_COUNTS_NMADS" || die "--log1p-total-counts-nmads must be a non-negative number: $LOG1P_TOTAL_COUNTS_NMADS"
[[ -n "$SYMBOL_COL" ]] || die "--symbol-col cannot be empty"
[[ "$SYMBOL_COL" != *[[:space:],]* ]] || die "--symbol-col cannot contain spaces or commas: $SYMBOL_COL"

SCRNASEQ_OUTDIR=$(absolute_existing_dir "$SCRNASEQ_OUTDIR")
EXPERIMENT_MANIFEST=$(absolute_existing_file "$EXPERIMENT_MANIFEST")
MTX_CONVERSIONS_DIR="$SCRNASEQ_OUTDIR/cellrangermulti/mtx_conversions"
[[ -d "$MTX_CONVERSIONS_DIR" ]] || die "expected Cell Ranger conversion directory does not exist: $MTX_CONVERSIONS_DIR"

if [[ -z "$OUTPUT" ]]; then
    if [[ -n "$output_root" ]]; then
        OUTPUT="$output_root/scdownstream_samplesheet.csv"
    else
        OUTPUT="$SCRNASEQ_OUTDIR/scdownstream_samplesheet.csv"
    fi
fi
OUTPUT=$(absolute_output_path "$OUTPUT")
case "$SCRNASEQ_OUTDIR$EXPERIMENT_MANIFEST$OUTPUT" in
    *[[:space:],]*) die "input/output paths cannot contain spaces or commas because the samplesheet is comma-delimited" ;;
esac

helper="$script_dir/../bin/prepare_scdownstream_rows.py"
[[ -f "$helper" ]] || die "missing helper script: $helper"
alignment_helper="$script_dir/../bin/align_scdownstream_h5ad.py"
[[ -f "$alignment_helper" ]] || die "missing H5AD alignment helper: $alignment_helper"

if [[ -n "$output_root" ]]; then
    report_dir="$output_root/prep_scdownstream/multiqc"
else
    report_dir="$SCRNASEQ_OUTDIR/scdownstream/prep_scdownstream/multiqc"
fi
mkdir -p "$report_dir"
alignment_dir="$(dirname "$OUTPUT")/scdownstream_inputs/raw_aligned"
alignment_dir=$(mkdir -p "$alignment_dir" && cd "$alignment_dir" && pwd -P)
alignment_report="$report_dir/scdownstream_feature_alignment.tsv"

resolved_rows=$(mktemp "${OUTPUT}.rows.XXXXXX")
output_tmp=$(mktemp "${OUTPUT}.tmp.XXXXXX")
aligned_output_tmp=$(mktemp "${OUTPUT}.aligned.XXXXXX")
cleanup() { rm -f "$resolved_rows" "$output_tmp" "$aligned_output_tmp"; }
trap cleanup EXIT

python3 "$helper" \
    --manifest "$EXPERIMENT_MANIFEST" \
    --mtx-conversions "$MTX_CONVERSIONS_DIR" \
    --output "$resolved_rows" \
    >/dev/null || die "could not resolve canonical scdownstream inputs"
[[ -s "$resolved_rows" ]] || die "no usable scdownstream H5AD pairs found"
OBJECT_COUNT=$(wc -l < "$resolved_rows" | tr -d ' ')

{
    printf 'sample,filtered,unfiltered,max_mito_percentage,log1p_total_counts_nmads,symbol_col\n'
    while IFS=$'\t' read -r object_name level meta_id pool_id n_manifest_samples filtered_abs raw_abs; do
        [[ -n "$object_name" ]] || continue
        printf '%s,%s,%s,%s,%s,%s\n' \
            "$object_name" "$filtered_abs" "$raw_abs" "$MAX_MITO_PERCENTAGE" \
            "$LOG1P_TOTAL_COUNTS_NMADS" "$SYMBOL_COL"
    done < "$resolved_rows"
} > "$output_tmp"
mv "$output_tmp" "$OUTPUT"
rm -f "$resolved_rows"

if [[ "$SKIP_FEATURE_ALIGNMENT" == true ]]; then
    echo "WARNING: H5AD feature alignment skipped; production SoupX runs should not use --skip-feature-alignment" >&2
    python3 - "$OUTPUT" "$alignment_report" <<'PY'
import csv
import sys

input_path, report_path = sys.argv[1:3]
with open(input_path, newline="", encoding="utf-8") as handle:
    rows = list(csv.DictReader(handle))
with open(report_path, "w", newline="", encoding="utf-8") as handle:
    fields = [
        "sample", "status", "filtered_genes", "raw_genes", "raw_cells",
        "aligned_raw", "missing_filtered_genes",
    ]
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
    writer.writeheader()
    for row in rows:
        writer.writerow({
            "sample": row["sample"],
            "status": "skipped",
            "filtered_genes": "",
            "raw_genes": "",
            "raw_cells": "",
            "aligned_raw": "",
            "missing_filtered_genes": "",
        })
PY
else
    command -v docker >/dev/null 2>&1 || die "docker executable was not found; use --skip-feature-alignment only for local smoke tests"
    declare -a docker_args
    docker_args=(
        run --rm
        --security-opt seccomp=unconfined
        --user "$(id -u):$(id -g)"
        --entrypoint python
        --volume "$alignment_helper:/opt/align_scdownstream_h5ad.py:ro"
        --volume "$(dirname "$OUTPUT"):$(dirname "$OUTPUT"):rw"
        --volume "$alignment_dir:$alignment_dir:rw"
        --volume "$report_dir:$report_dir:rw"
    )
    declare -A mounted_inputs=()
    while IFS= read -r input_path; do
        [[ -n "$input_path" ]] || continue
        input_path=$(realpath -e "$input_path") || die "H5AD input does not exist: $input_path"
        if [[ -z "${mounted_inputs[$input_path]+x}" ]]; then
            docker_args+=(--volume "$input_path:$input_path:ro")
            mounted_inputs[$input_path]=1
        fi
    done < <(python3 - "$OUTPUT" <<'PY'
import csv
import sys

with open(sys.argv[1], newline="", encoding="utf-8") as handle:
    for row in csv.DictReader(handle):
        print(row["filtered"])
        print(row["unfiltered"])
PY
    )
    docker_args+=(
        "$CONTAINER_IMAGE"
        /opt/align_scdownstream_h5ad.py
        --input-samplesheet "$OUTPUT"
        --output-samplesheet "$aligned_output_tmp"
        --output-dir "$alignment_dir"
        --report "$alignment_report"
    )
    docker "${docker_args[@]}" || die "conditional H5AD feature alignment failed"
    mv "$aligned_output_tmp" "$OUTPUT"
fi

alignment_count=$(awk -F '\t' 'NR > 1 && $2 == "aligned" { count++ } END { print count + 0 }' "$alignment_report")
unchanged_count=$(awk -F '\t' 'NR > 1 && $2 == "unchanged" { count++ } END { print count + 0 }' "$alignment_report")
skipped_count=$(awk -F '\t' 'NR > 1 && $2 == "skipped" { count++ } END { print count + 0 }' "$alignment_report")
printf 'status\tobjects\toutput\tmax_mito_percentage\tlog1p_total_counts_nmads\tsymbol_col\n' \
    > "$report_dir/prep_scdownstream_summary.tsv"
printf 'PASS\t%s\t%s\t%s\t%s\t%s\n' \
    "$OBJECT_COUNT" "$OUTPUT" "$MAX_MITO_PERCENTAGE" \
    "$LOG1P_TOTAL_COUNTS_NMADS" "$SYMBOL_COL" \
    >> "$report_dir/prep_scdownstream_summary.tsv"
printf 'status\taligned\tunchanged\tskipped\n' > "$report_dir/scdownstream_feature_alignment_summary.tsv"
printf 'PASS\t%s\t%s\t%s\n' "$alignment_count" "$unchanged_count" "$skipped_count" \
    >> "$report_dir/scdownstream_feature_alignment_summary.tsv"
cat > "$report_dir/multiqc_config.yml" <<'YAML'
custom_data:
  prep_scdownstream_summary:
    file_format: 'tsv'
    section_name: 'scdownstream input preparation'
    plot_type: 'table'
    headers:
      status:
        title: 'Status'
      objects:
        title: 'Pool/sample objects'
      output:
        title: 'Samplesheet'
      max_mito_percentage:
        title: 'Max mitochondrial percentage'
      log1p_total_counts_nmads:
        title: 'Total-count NMADs'
      symbol_col:
        title: 'Symbol column'
  scdownstream_feature_alignment_summary:
    file_format: 'tsv'
    section_name: 'scdownstream H5AD feature alignment'
    plot_type: 'table'
    headers:
      status:
        title: 'Status'
      aligned:
        title: 'Raw matrices aligned'
      unchanged:
        title: 'Raw matrices already compatible'
      skipped:
        title: 'Alignment skipped'
sp:
  prep_scdownstream_summary:
    fn: 'prep_scdownstream_summary.tsv'
  scdownstream_feature_alignment_summary:
    fn: 'scdownstream_feature_alignment_summary.tsv'
YAML
multiqc_runner="$script_dir/../bin/run_multiqc.sh"
if ! "$multiqc_runner" \
    --input-dir "$report_dir" \
    --config "$report_dir/multiqc_config.yml" \
    --outdir "$report_dir" \
    --filename prep_scdownstream_multiqc_report.html \
    --title "prep_scdownstream" >/dev/null; then
    echo "WARNING: MultiQC unavailable or failed; summary TSV retained" >&2
fi

if [[ -n "$output_root" ]]; then
    params_helper="$script_dir/../bin/prepare_scdownstream_params.py"
    [[ -f "$params_helper" ]] || die "missing params helper: $params_helper"
    python3 "$params_helper" \
        --config "$EXPERIMENT_CONFIG" \
        --output "$output_root/params_scdownstream.json" \
        >/dev/null || die "could not generate scdownstream params JSON"
    echo "Created $output_root/params_scdownstream.json"
fi

echo "Created $OUTPUT with $OBJECT_COUNT pool/sample object(s)"
trap - EXIT
rm -f "$aligned_output_tmp"
