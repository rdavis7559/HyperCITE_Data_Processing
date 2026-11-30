#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

usage() {
    cat <<'EOF'
Usage:
  h5ad_to_rds.sh --scdownstream-outdir <directory> [options]

Required arguments:
  --scdownstream-outdir <directory>
      scdownstream output root containing
      02_quality_control/finalized/<Sample>_qc.h5ad

Optional arguments:
  --output-dir <directory>
      Output root. Results are written below
      <directory>/processed_objects/Samples.
      Defaults to the directory from which this script was launched.
  --container <image>
      Docker image containing the pinned R conversion environment.
      Defaults to nfcore/h5ad-to-rds:scrnaseq-4.2.0.
  --overwrite
      Replace existing H5AD and RDS outputs.
  -h, --help
      Show this help message.
EOF
}

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

launch_dir=$(pwd -P) || die 'Could not determine the launch directory.'

scdownstream_outdir=''
output_root="$launch_dir"
container_image='nfcore/h5ad-to-rds:scrnaseq-4.2.0'
overwrite=0

while (($# > 0)); do
    case "$1" in
        --scdownstream-outdir)
            (($# >= 2)) || die "Missing value for $1."
            scdownstream_outdir=$2
            shift 2
            ;;
        --output-dir)
            (($# >= 2)) || die "Missing value for $1."
            output_root=$2
            shift 2
            ;;
        --container)
            (($# >= 2)) || die "Missing value for $1."
            container_image=$2
            shift 2
            ;;
        --overwrite)
            overwrite=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            die "Unknown argument: $1. Use --help for usage."
            ;;
    esac
done

[[ -n "$scdownstream_outdir" ]] || die \
    '--scdownstream-outdir is required. Use --help for usage.'

if [[ "$scdownstream_outdir" != /* ]]; then
    scdownstream_outdir="$launch_dir/$scdownstream_outdir"
fi
[[ -d "$scdownstream_outdir" ]] || die \
    "scdownstream output directory does not exist: $scdownstream_outdir"
scdownstream_outdir=$(cd "$scdownstream_outdir" && pwd -P) \
    || die 'Could not resolve the scdownstream output directory.'

finalized_dir="$scdownstream_outdir/02_quality_control/finalized"
[[ -d "$finalized_dir" ]] || die \
    "Expected finalized directory does not exist: $finalized_dir"

if [[ "$output_root" != /* ]]; then
    output_root="$launch_dir/$output_root"
fi
mkdir -p "$output_root" || die "Could not create output directory: $output_root"
output_root=$(cd "$output_root" && pwd -P) \
    || die 'Could not resolve the output directory.'

samples_dir="$output_root/processed_objects/Samples"
mkdir -p "$samples_dir" || die "Could not create output directory: $samples_dir"

docker_bin=$(command -v docker || true)
[[ -n "$docker_bin" ]] || die 'Docker was not found on PATH.'

# The yak Docker installation requires the unconfined seccomp profile for R
# to load its standard packages (including utils and stats), matching the
# docker_unconfined profile used by the Nextflow launchers.
docker_run_options=(--security-opt seccomp=unconfined)

shopt -s nullglob
h5ad_files=("$finalized_dir"/*_qc.h5ad)
shopt -u nullglob
(( ${#h5ad_files[@]} > 0 )) || die \
    "No per-sample *_qc.h5ad files found in: $finalized_dir"

# Bash array sorting is used instead of a newline-delimited pipeline so paths
# containing spaces remain intact. LC_ALL=C above makes ordering deterministic.
for ((i = 1; i < ${#h5ad_files[@]}; i++)); do
    key=${h5ad_files[i]}
    j=$((i - 1))
    while ((j >= 0)) && [[ "${h5ad_files[j]}" > "$key" ]]; do
        h5ad_files[j + 1]=${h5ad_files[j]}
        j=$((j - 1))
    done
    h5ad_files[j + 1]=$key
done

samples=()
for source in "${h5ad_files[@]}"; do
    [[ -f "$source" ]] || die "Discovered input is not a regular file: $source"
    filename=${source##*/}
    sample=${filename%_qc.h5ad}
    [[ "$sample" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || die \
        "Unsafe sample ID '$sample' derived from: $source"
    samples+=("$sample")

    for target in \
        "$samples_dir/${sample}_qc.h5ad" \
        "$samples_dir/${sample}_qc.seurat.rds" \
        "$samples_dir/${sample}_qc.sce.rds"; do
        if ((overwrite == 0)) && { [[ -e "$target" ]] || [[ -L "$target" ]]; }; then
            die "Refusing to overwrite existing output: $target. Re-run with --overwrite."
        fi
    done
done

if ! "$docker_bin" run --rm "${docker_run_options[@]}" \
    --entrypoint Rscript \
    "$container_image" \
    --vanilla -e '
required <- c("anndataR", "SingleCellExperiment", "SeuratObject", "Seurat", "rhdf5")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0L) {
    message("Missing required R package(s): ", paste(missing, collapse = ", "))
    quit(status = 1L)
}
expected <- c(anndataR = "1.0.0", SingleCellExperiment = "1.32.0", SeuratObject = "5.2.0", Seurat = "5.2.0")
installed <- vapply(names(expected), function(package) as.character(packageVersion(package)), character(1))
if (!identical(installed, expected)) {
    message("Unexpected R package versions. Expected: ", paste(names(expected), expected, sep = "=", collapse = ", "))
    message("Installed: ", paste(names(installed), installed, sep = "=", collapse = ", "))
    quit(status = 1L)
}
'; then
    die "Docker image '$container_image' is unavailable or does not contain the pinned R stack: anndataR 1.0.0, SingleCellExperiment 1.32.0, SeuratObject 5.2.0, Seurat 5.2.0, and rhdf5. Build it with Dockerfile.h5ad_to_rds or provide a compatible --container image."
fi

staging_dir=$(mktemp -d "$samples_dir/.h5ad_to_rds.XXXXXX") \
    || die "Could not create temporary staging directory under: $samples_dir"
cleanup() {
    if [[ -n "${staging_dir:-}" && -d "$staging_dir" ]]; then
        rm -rf "$staging_dir"
    fi
}
trap cleanup EXIT

staging_basename=${staging_dir##*/}
container_input_root='/h5ad_to_rds/input'
container_output_root='/h5ad_to_rds/output'
container_input_finalized="$container_input_root/02_quality_control/finalized"
container_output_samples="$container_output_root/processed_objects/Samples"
container_staging="$container_output_samples/$staging_basename"

for index in "${!h5ad_files[@]}"; do
    source=${h5ad_files[index]}
    sample=${samples[index]}
    sample_stage="$staging_dir/$sample"
    mkdir -p "$sample_stage" || die "Could not create staging directory: $sample_stage"

    destination_h5ad="$samples_dir/${sample}_qc.h5ad"
    destination_seurat="$samples_dir/${sample}_qc.seurat.rds"
    destination_sce="$samples_dir/${sample}_qc.sce.rds"
    staged_h5ad="$sample_stage/${sample}_qc.h5ad"
    container_input="$container_output_samples/${sample}_qc.h5ad"
    container_source="$container_input_finalized/${source##*/}"
    container_stage="$container_staging/$sample"

    cp -p "$source" "$staged_h5ad" || die "Could not copy H5AD input: $source"
    cmp -s "$source" "$staged_h5ad" || die "Copied H5AD differs from source: $source"
    mv -f "$staged_h5ad" "$destination_h5ad" \
        || die "Could not place copied H5AD output: $destination_h5ad"

    printf 'Converting %s\n' "$sample"
    "$docker_bin" run --rm "${docker_run_options[@]}" \
        --user "$(id -u):$(id -g)" \
        --volume "$scdownstream_outdir:$container_input_root:ro" \
        --volume "$output_root:$container_output_root:rw" \
        --workdir "$container_output_root" \
        --entrypoint Rscript \
        "$container_image" \
        /usr/local/bin/convert_h5ad_to_rds.R \
        --input "$container_input" \
        --input-source "$container_source" \
        --sample "$sample" \
        --output-dir "$container_stage" \
        --scrnaseq-revision '4.2.0' \
        --scdownstream-revision 'not_recorded' \
        --scdownstream-commit 'not_recorded' \
        --nf-anndata-version '1.0.0' \
        --workflow-version 'h5ad_to_rds.sh' \
        --container "$container_image" \
        --overwrite \
        || die "Docker H5AD conversion failed for sample: $sample"

    staged_seurat="$sample_stage/${sample}_qc_filtered_matrix.seurat.rds"
    staged_sce="$sample_stage/${sample}_qc_filtered_matrix.sce.rds"
    [[ -f "$staged_seurat" ]] || die "Seurat RDS was not created for sample: $sample"
    [[ -f "$staged_sce" ]] || die "SCE RDS was not created for sample: $sample"

    mv -f "$staged_seurat" "$destination_seurat" \
        || die "Could not place Seurat RDS output: $destination_seurat"
    mv -f "$staged_sce" "$destination_sce" \
        || die "Could not place SCE RDS output: $destination_sce"

    printf 'Created:\n  %s\n  %s\n  %s\n' \
        "$destination_h5ad" "$destination_seurat" "$destination_sce"
done

printf 'Completed %d sample(s). Output directory: %s\n' \
    "${#samples[@]}" "$samples_dir"
