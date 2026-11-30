#!/usr/bin/env bash
set -euo pipefail

DEFAULT_CONTAINER="hypercite/mudata-generation:1.1.3"

usage() {
    cat <<'USAGE'
Usage:
  prep_hadge.sh \
    --cellranger-mex <directory> \
    --hto-mex-raw <directory> \
    --finalized-rna <file> \
    --output-dir <directory> \
    [--sample-id <id>] \
    [--container <image>] \
    [--overwrite]

Batch mode:
  prep_hadge.sh \
    --manifest <prep_hadge_manifest.csv> \
    --output-dir <directory> \
    [--container <image>] \
    [--overwrite]

Canonical experiment-manifest mode:
  prep_hadge.sh \
    --config <experiment_config.yaml> \
    [--scrnaseq-outdir <directory>] \
    [--scdownstream-outdir <directory>] \
    [--experiment-root <directory>] \
    [--output-dir <directory>] \
    [--container <image>] \
    [--overwrite]

Testing overrides for canonical mode:
  --experiment-manifest <csv>   Override experiment.manifest
  --hashing-reference <csv>     Override references.hashing_reference

Required inputs:
  --cellranger-mex  Cell Ranger MEX containing Gene Expression and ADT features
  --hto-mex-raw     Raw HTO-only Cell Ranger MEX
  --finalized-rna   scdownstream finalized <Sample-or-Meta__Pool>_qc.h5ad
  --output-dir      Directory for rna.tar.gz, hto.tar.gz, and the samplesheet

Batch manifest columns:
  sample,cellranger_mex,hto_mex_raw,finalized_rna[,hto_features]

Canonical experiment-manifest mode creates one HADGE input per Meta/Pool. The
finalized scdownstream H5AD must therefore be named
<Meta_ID>__<Pool_ID>_qc.h5ad. Sample_ID mappings are applied after HADGE by
split_mudata; they are not used as HADGE input rows.

In config-first mode, omitted paths default to:
  --scrnaseq-outdir     <output_root>/scrnaseq
  --scdownstream-outdir <output_root>/scdownstream
  --experiment-root     <output_root>
  --output-dir          <output_root>/hadge/prep_hadge

The finalized H5AD cell set is authoritative. Both HADGE matrices are reduced
to exactly those cells. The RNA archive contains only Gene Expression features.
In canonical mode, the HTO archive contains only the HTO labels declared by
the HTO-enabled manifest rows for that Meta/Pool. The experiment-level hashing
reference may contain additional possible HTOs.

Options:
  --sample-id <id>  Override the ID derived from <Sample>_qc.h5ad
  --hto-features <list>
                    Pipe- or comma-separated HTO feature names to retain in
                    direct single-sample mode. Canonical mode derives this
                    from the manifest; empty retains all HTO features.
  --container <image>
                    Docker image used to read the H5AD and subset the matrices
                    (default: hypercite/mudata-generation:1.1.3)
  --overwrite       Replace existing output files

Example:
  ./prep_hadge.sh \
    --cellranger-mex /path/to/filtered_feature_bc_matrix \
    --hto-mex-raw /path/to/raw_feature_bc_matrix \
    --finalized-rna /path/to/Sample_qc.h5ad \
    --output-dir /path/to/hadge_inputs
USAGE
}

die() {
    echo "ERROR: $*" >&2
    exit 1
}

resolve_dir() {
    local path=$1
    [[ -d "$path" ]] || die "directory does not exist: $path"
    (cd "$path" && pwd -P)
}

resolve_file() {
    local path=$1
    [[ -f "$path" ]] || die "file does not exist: $path"
    local parent
    parent=$(cd "$(dirname "$path")" && pwd -P) || die "cannot resolve parent directory: $path"
    printf '%s/%s\n' "$parent" "$(basename "$path")"
}

check_mex_dir() {
    local matrix_dir=$1
    local label=$2

    for file in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
        [[ -f "${matrix_dir}/${file}" ]] || die "missing ${label} file: ${matrix_dir}/${file}"
    done
}

cellranger_mex=''
hto_mex_raw=''
finalized_rna=''
output_dir=''
sample_id=''
batch_manifest=''
canonical_manifest=''
scrnaseq_outdir=''
scdownstream_outdir=''
experiment_root=''
hashing_reference=''
experiment_config=''
output_root=''
container_image=$DEFAULT_CONTAINER
overwrite=false
skip_report=false
hto_features=''

while [[ $# -gt 0 ]]; do
    case "$1" in
        --cellranger-mex)
            [[ $# -ge 2 ]] || die "--cellranger-mex requires a value"
            cellranger_mex=$2
            shift 2
            ;;
        --hto-mex-raw)
            [[ $# -ge 2 ]] || die "--hto-mex-raw requires a value"
            hto_mex_raw=$2
            shift 2
            ;;
        --finalized-rna)
            [[ $# -ge 2 ]] || die "--finalized-rna requires a value"
            finalized_rna=$2
            shift 2
            ;;
        --output-dir)
            [[ $# -ge 2 ]] || die "--output-dir requires a value"
            output_dir=$2
            shift 2
            ;;
        --sample-id)
            [[ $# -ge 2 ]] || die "--sample-id requires a value"
            sample_id=$2
            shift 2
            ;;
        --hto-features)
            [[ $# -ge 2 ]] || die "--hto-features requires a value"
            hto_features=$2
            shift 2
            ;;
        --manifest)
            [[ $# -ge 2 ]] || die "--manifest requires a value"
            batch_manifest=$2
            shift 2
            ;;
        --experiment-manifest)
            [[ $# -ge 2 ]] || die "--experiment-manifest requires a value"
            canonical_manifest=$2
            shift 2
            ;;
        --config)
            [[ $# -ge 2 ]] || die "--config requires a value"
            experiment_config=$2
            shift 2
            ;;
        --scrnaseq-outdir)
            [[ $# -ge 2 ]] || die "--scrnaseq-outdir requires a value"
            scrnaseq_outdir=$2
            shift 2
            ;;
        --scdownstream-outdir)
            [[ $# -ge 2 ]] || die "--scdownstream-outdir requires a value"
            scdownstream_outdir=$2
            shift 2
            ;;
        --experiment-root)
            [[ $# -ge 2 ]] || die "--experiment-root requires a value"
            experiment_root=$2
            shift 2
            ;;
        --hashing-reference)
            [[ $# -ge 2 ]] || die "--hashing-reference requires a value"
            hashing_reference=$2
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
        --skip-report)
            skip_report=true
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

command -v python3 >/dev/null 2>&1 || die "python3 executable was not found"

script_path=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)/$(basename "${BASH_SOURCE[0]}")
config_resolver=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)/../bin/resolve_experiment_config.py
[[ -f "$config_resolver" ]] || die "missing config resolver: $config_resolver"
hto_checker=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)/../bin/check_hto_manifest.py
[[ -f "$hto_checker" ]] || die "missing HTO manifest checker: $hto_checker"
multiqc_runner=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)/../bin/run_multiqc.sh
[[ -x "$multiqc_runner" ]] || die "missing MultiQC runner: $multiqc_runner"

if [[ -n "$experiment_config" ]]; then
    [[ -z "$batch_manifest" ]] || die "--config cannot be combined with legacy --manifest batch mode"
    output_root=$(python3 "$config_resolver" --config "$experiment_config" --field output_root) \
        || die "could not resolve experiment.output_root from config"
    [[ -n "$canonical_manifest" ]] || canonical_manifest=$(python3 "$config_resolver" \
        --config "$experiment_config" --field manifest) \
        || die "could not resolve experiment.manifest from config"
    [[ -n "$scrnaseq_outdir" ]] || scrnaseq_outdir="$output_root/scrnaseq"
    [[ -n "$scdownstream_outdir" ]] || scdownstream_outdir="$output_root/scdownstream"
    [[ -n "$experiment_root" ]] || experiment_root="$output_root"
    [[ -n "$output_dir" ]] || output_dir="$output_root/hadge/prep_hadge"
fi

[[ -n "$output_dir" ]] || die "--output-dir is required without --config"

if [[ -n "$canonical_manifest" ]]; then
    canonical_manifest=$(resolve_file "$canonical_manifest")
    hto_status=$(python3 "$hto_checker" "$canonical_manifest") || die "could not inspect HTO status in manifest"
    if [[ "$hto_status" == "NO_HTO" ]]; then
        echo "No HTO-enabled samples are present in the manifest; skipping HADGE input preparation."
        exit 0
    fi
    [[ -n "$scrnaseq_outdir" ]] || die "--scrnaseq-outdir is required in canonical mode"
    [[ -n "$scdownstream_outdir" ]] || die "--scdownstream-outdir is required in canonical mode"
    [[ -n "$experiment_root" ]] || die "--experiment-root is required in canonical mode"
    if [[ -z "$hashing_reference" ]]; then
        [[ -n "$experiment_config" ]] || die "--config or --hashing-reference is required for HTO-enabled samples"
        hashing_reference=$(python3 "$config_resolver" \
            --config "$experiment_config" --field hashing_reference) \
            || die "could not resolve references.hashing_reference from config"
    fi
    [[ -n "$hashing_reference" ]] || die "--config or --hashing-reference is required in canonical mode"
    command -v docker >/dev/null 2>&1 || die "docker executable was not found"
    scrnaseq_outdir=$(resolve_dir "$scrnaseq_outdir")
    scdownstream_outdir=$(resolve_dir "$scdownstream_outdir")
    experiment_root=$(resolve_dir "$experiment_root")
    hashing_reference=$(resolve_file "$hashing_reference")
    mkdir -p "$output_dir" || die "could not create output directory: $output_dir"
    output_dir=$(resolve_dir "$output_dir")
    helper=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)/../bin/prepare_hadge_pool_manifest.py
    [[ -f "$helper" ]] || die "missing helper script: $helper"
    canonical_rows=$(mktemp "${output_dir}/.prep_hadge_pools.XXXXXX")
    canonical_report=$(mktemp "${output_dir}/.prep_hadge_report.XXXXXX")
    cleanup_canonical() { rm -f "$canonical_rows" "$canonical_report"; }
    trap cleanup_canonical EXIT
    python3 "$helper" \
        --manifest "$canonical_manifest" \
        --scrnaseq-outdir "$scrnaseq_outdir" \
        --scdownstream-outdir "$scdownstream_outdir" \
        --experiment-root "$experiment_root" \
        --hashing-reference "$hashing_reference" \
        --output "$canonical_rows" \
        >/dev/null || die "could not resolve canonical HADGE pool inputs"
    [[ -s "$canonical_rows" ]] || die "no HTO-enabled pools were found in the experiment manifest"
    printf 'pool_key\tmeta_id\tpool_id\thto_features\tstatus\toutput\tmessage\n' > "$canonical_report"
    while IFS=$'\t' read -r pool_key meta_id pool_id cellranger_mex hto_mex finalized_rna pool_hto_features; do
        [[ -n "$pool_key" ]] || continue
        pool_output="$output_dir/$meta_id/$pool_id"
        echo "Preparing HADGE inputs for ${pool_key}"
        command=("$script_path" \
            --cellranger-mex "$cellranger_mex" \
            --hto-mex-raw "$hto_mex" \
            --finalized-rna "$finalized_rna" \
            --output-dir "$pool_output" \
            --sample-id "$pool_key" \
            --hto-features "$pool_hto_features" \
            --container "$container_image" \
            --skip-report)
        [[ "$overwrite" == true ]] && command+=(--overwrite)
        if "${command[@]}" >/dev/null; then
            printf '%s\t%s\t%s\t%s\tPASS\t%s\t\n' "$pool_key" "$meta_id" "$pool_id" "$pool_hto_features" "$pool_output" >> "$canonical_report"
        else
            printf '%s\t%s\t%s\t%s\tFAIL\t%s\tper-pool preparation failed\n' "$pool_key" "$meta_id" "$pool_id" "$pool_hto_features" "$pool_output" >> "$canonical_report"
            die "HADGE pool preparation failed for: $pool_key"
        fi
    done < "$canonical_rows"

    combined_sheet="$output_dir/hadge_samplesheet.csv"
    combined_tmp="$combined_sheet.tmp.$$"
    printf 'sample,rna_matrix,hto_matrix\n' > "$combined_tmp"
    while IFS=$'\t' read -r pool_key meta_id pool_id _cellranger _hto _finalized _hto_features; do
        [[ -n "$pool_key" ]] || continue
        tail -n +2 "$output_dir/$meta_id/$pool_id/hadge_samplesheet.csv" >> "$combined_tmp"
    done < "$canonical_rows"
    mv -f "$combined_tmp" "$combined_sheet"

    report_dir="$output_dir/multiqc"
    mkdir -p "$report_dir"
    cp "$canonical_report" "$report_dir/prep_hadge_summary.tsv"
    cat > "$report_dir/multiqc_config.yml" <<'YAML'
custom_data:
  prep_hadge_summary:
    file_format: 'tsv'
    section_name: 'HADGE pool input preparation'
    plot_type: 'table'
sp:
  prep_hadge_summary:
    fn: 'prep_hadge_summary.tsv'
YAML
    if ! "$multiqc_runner" \
        --input-dir "$report_dir" \
        --config "$report_dir/multiqc_config.yml" \
        --outdir "$report_dir" \
        --filename prep_hadge_multiqc_report.html \
        --title "prep_hadge" >/dev/null; then
        echo "WARNING: MultiQC unavailable or failed; summary TSV retained" >&2
    fi
    echo "Created pool-level HADGE samplesheet: $combined_sheet"
    exit 0
fi

command -v docker >/dev/null 2>&1 || die "docker executable was not found"

if [[ -n "$batch_manifest" ]]; then
    batch_manifest=$(resolve_file "$batch_manifest")
    mkdir -p "$output_dir" || die "could not create output directory: $output_dir"
    output_dir=$(resolve_dir "$output_dir")
    batch_rows=$(mktemp "${output_dir}/.prep_hadge_batch.XXXXXX")
    batch_report=$(mktemp "${output_dir}/.prep_hadge_batch_report.XXXXXX")
    cleanup_batch() { rm -f "$batch_rows" "$batch_report"; }
    trap cleanup_batch EXIT
    python3 - "$batch_manifest" "$batch_rows" <<'PY'
import csv
import sys
from pathlib import Path

manifest = Path(sys.argv[1])
output = Path(sys.argv[2])
required = {"sample", "cellranger_mex", "hto_mex_raw", "finalized_rna"}
with manifest.open(newline="", encoding="utf-8") as handle:
    reader = csv.DictReader(handle)
    missing = sorted(required - set(reader.fieldnames or []))
    if missing:
        raise SystemExit("batch manifest is missing: " + ", ".join(missing))
    rows = list(reader)
if not rows:
    raise SystemExit("batch manifest contains no rows")
seen = set()
with output.open("w", encoding="utf-8") as handle:
    for line, row in enumerate(rows, start=2):
        values = {key: (row.get(key) or "").strip() for key in required}
        sample = values["sample"]
        if not sample or sample in seen or "__" in sample or "," in sample:
            raise SystemExit(f"invalid or duplicate sample on line {line}: {sample}")
        seen.add(sample)
        paths = []
        for key in ("cellranger_mex", "hto_mex_raw", "finalized_rna"):
            path = Path(values[key]).expanduser().resolve(strict=True)
            paths.append(str(path))
        hto_features = (row.get("hto_features") or "").strip()
        if "," in hto_features or "\t" in hto_features:
            raise SystemExit(f"hto_features cannot contain commas or tabs on line {line}")
        handle.write("\t".join((sample, *paths, hto_features)) + "\n")
PY
    printf 'sample\tstatus\toutput\tmessage\n' > "$batch_report"
    while IFS=$'\t' read -r batch_sample batch_cellranger batch_hto batch_finalized batch_hto_features; do
        [[ -n "$batch_sample" ]] || continue
        sample_output="$output_dir/$batch_sample"
        echo "Preparing HADGE inputs for ${batch_sample}"
        command=("$script_path" --cellranger-mex "$batch_cellranger" --hto-mex-raw "$batch_hto" --finalized-rna "$batch_finalized" --output-dir "$sample_output" --sample-id "$batch_sample" --container "$container_image" --skip-report)
        [[ -n "$batch_hto_features" ]] && command+=(--hto-features "$batch_hto_features")
        [[ "$overwrite" == true ]] && command+=(--overwrite)
        if "${command[@]}" >/dev/null; then
            printf '%s\tPASS\t%s\t\n' "$batch_sample" "$sample_output" >> "$batch_report"
        else
            printf '%s\tFAIL\t%s\tper-sample preparation failed\n' "$batch_sample" "$sample_output" >> "$batch_report"
            die "batch HADGE preparation failed for sample: $batch_sample"
        fi
    done < "$batch_rows"
    combined_sheet="$output_dir/hadge_samplesheet.csv"
    combined_tmp="$combined_sheet.tmp.$$"
    printf 'sample,rna_matrix,hto_matrix\n' > "$combined_tmp"
    while IFS=$'\t' read -r batch_sample _rest; do
        [[ -n "$batch_sample" ]] || continue
        tail -n +2 "$output_dir/$batch_sample/hadge_samplesheet.csv" >> "$combined_tmp"
    done < "$batch_rows"
    mv -f "$combined_tmp" "$combined_sheet"
    report_dir="$output_dir/multiqc"
    mkdir -p "$report_dir"
    cp "$batch_report" "$report_dir/prep_hadge_summary.tsv"
    cat > "$report_dir/multiqc_config.yml" <<'YAML'
custom_data:
  prep_hadge_summary:
    file_format: 'tsv'
    section_name: 'HADGE input preparation'
    plot_type: 'table'
sp:
  prep_hadge_summary:
    fn: 'prep_hadge_summary.tsv'
YAML
    if ! "$multiqc_runner" \
        --input-dir "$report_dir" \
        --config "$report_dir/multiqc_config.yml" \
        --outdir "$report_dir" \
        --filename prep_hadge_multiqc_report.html \
        --title "prep_hadge" >/dev/null; then
        echo "WARNING: MultiQC unavailable or failed; summary TSV retained" >&2
    fi
    echo "Created batch HADGE samplesheet: $combined_sheet"
    exit 0
fi

[[ -n "$cellranger_mex" ]] || die "--cellranger-mex is required"
[[ -n "$hto_mex_raw" ]] || die "--hto-mex-raw is required"
[[ -n "$finalized_rna" ]] || die "--finalized-rna is required"

cellranger_mex=$(resolve_dir "$cellranger_mex")
hto_mex_raw=$(resolve_dir "$hto_mex_raw")
finalized_rna=$(resolve_file "$finalized_rna")
check_mex_dir "$cellranger_mex" "Cell Ranger MEX"
check_mex_dir "$hto_mex_raw" "raw HTO MEX"

mkdir -p "$output_dir" || die "could not create output directory: $output_dir"
output_dir=$(resolve_dir "$output_dir")

finalized_basename=$(basename "$finalized_rna")
[[ "$finalized_basename" == *_qc.h5ad ]] || \
    die "--finalized-rna must be named <Sample>_qc.h5ad: $finalized_basename"

derived_sample_id=${finalized_basename%_qc.h5ad}
if [[ -z "$sample_id" ]]; then
    sample_id=$derived_sample_id
fi

[[ "$sample_id" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || \
    die "sample ID must contain only letters, numbers, '.', '_' or '-': $sample_id"

rna_tar=${output_dir}/rna.tar.gz
hto_tar=${output_dir}/hto.tar.gz
hadge_samplesheet=${output_dir}/hadge_samplesheet.csv

if [[ "$overwrite" != true ]]; then
    conflicts=()
    for file in "$rna_tar" "$hto_tar" "$hadge_samplesheet"; do
        [[ -e "$file" ]] && conflicts+=("$file")
    done
    if (( ${#conflicts[@]} > 0 )); then
        printf 'ERROR: output already exists (use --overwrite):\n' >&2
        printf '  %s\n' "${conflicts[@]}" >&2
        exit 1
    fi
fi

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
helper=${script_dir}/../bin/prep_hadge_matrices.py
[[ -f "$helper" ]] || die "missing helper script: $helper"

temp_dir=$(mktemp -d "${output_dir}/.prep_hadge.XXXXXX")
trap 'rm -rf "$temp_dir"' EXIT
mkdir -p "$temp_dir/rna" "$temp_dir/hto"

finalized_parent=$(dirname "$finalized_rna")
finalized_name=$(basename "$finalized_rna")

echo "Preparing HADGE inputs for ${sample_id}"
if ! docker run --rm \
    --security-opt seccomp=unconfined \
    --user "$(id -u):$(id -g)" \
    --volume "$cellranger_mex:/cellranger:ro" \
    --volume "$hto_mex_raw:/hto_raw:ro" \
    --volume "$finalized_parent:/finalized:ro" \
    --volume "$temp_dir:/work:rw" \
    --volume "$helper:/usr/local/bin/prep_hadge_matrices.py:ro" \
    --entrypoint python \
    "$container_image" \
    /usr/local/bin/prep_hadge_matrices.py \
    --cellranger-mex /cellranger \
    --hto-mex-raw /hto_raw \
    --finalized-rna "/finalized/${finalized_name}" \
    --output-rna /work/rna \
    --output-hto /work/hto \
    --sample-id "$sample_id" \
    --hto-features "$hto_features"; then
    die "Docker matrix preparation failed for sample: $sample_id"
fi

rna_tar_tmp=${rna_tar}.tmp.$$
hto_tar_tmp=${hto_tar}.tmp.$$
samplesheet_tmp=${hadge_samplesheet}.tmp.$$
cleanup_outputs() {
    rm -f "$rna_tar_tmp" "$hto_tar_tmp" "$samplesheet_tmp"
}
trap 'cleanup_outputs; rm -rf "$temp_dir"' EXIT

tar -czf "$rna_tar_tmp" -C "$temp_dir/rna" \
    barcodes.tsv.gz features.tsv.gz matrix.mtx.gz || die "failed to create $rna_tar"
tar -czf "$hto_tar_tmp" -C "$temp_dir/hto" \
    barcodes.tsv.gz features.tsv.gz matrix.mtx.gz || die "failed to create $hto_tar"

printf 'sample,rna_matrix,hto_matrix\n' > "$samplesheet_tmp"
printf '%s,%s,%s\n' "$sample_id" "$rna_tar" "$hto_tar" >> "$samplesheet_tmp"

mv -f "$rna_tar_tmp" "$rna_tar"
mv -f "$hto_tar_tmp" "$hto_tar"
mv -f "$samplesheet_tmp" "$hadge_samplesheet"

if [[ "$skip_report" != true ]]; then
report_dir="$output_dir/multiqc"
mkdir -p "$report_dir"
printf 'sample\tstatus\trna_archive\thto_archive\tsamplesheet\n' \
    > "$report_dir/prep_hadge_summary.tsv"
printf '%s\tPASS\t%s\t%s\t%s\n' \
    "$sample_id" "$rna_tar" "$hto_tar" "$hadge_samplesheet" \
    >> "$report_dir/prep_hadge_summary.tsv"
cat > "$report_dir/multiqc_config.yml" <<'YAML'
custom_data:
  prep_hadge_summary:
    file_format: 'tsv'
    section_name: 'HADGE input preparation'
    plot_type: 'table'
    headers:
      sample:
        title: 'Sample'
      status:
        title: 'Status'
      rna_archive:
        title: 'RNA archive'
      hto_archive:
        title: 'HTO archive'
      samplesheet:
        title: 'Samplesheet'
sp:
  prep_hadge_summary:
    fn: 'prep_hadge_summary.tsv'
YAML
if ! "$multiqc_runner" \
    --input-dir "$report_dir" \
    --config "$report_dir/multiqc_config.yml" \
    --outdir "$report_dir" \
    --filename prep_hadge_multiqc_report.html \
    --title "prep_hadge" >/dev/null; then
    echo "WARNING: MultiQC unavailable or failed; summary TSV retained" >&2
fi
fi

echo "Created: $rna_tar"
echo "Created: $hto_tar"
echo "Created: $hadge_samplesheet"
echo
echo "HADGE samplesheet:"
cat "$hadge_samplesheet"
echo
echo "RNA archive contents:"
tar -tzf "$rna_tar"
echo
echo "HTO archive contents:"
tar -tzf "$hto_tar"
