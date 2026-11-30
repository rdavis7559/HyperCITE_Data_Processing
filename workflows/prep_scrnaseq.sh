#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage:
  prep_scrnaseq.sh --config <experiment_config.yaml> [--output-dir <directory>]

Testing overrides:
  --manifest <experiment_manifest.csv>
  --genome-index <directory>
  --adt-feature-reference <csv>
  --gex-frna-probe-set <csv>

The generator creates scrnaseq_samplesheet.csv, params_scrnaseq.json, and,
for Flex experiments, cellranger_multi_barcodes.csv. It does not launch
nf-core/scrnaseq.
USAGE
}

die() { echo "ERROR: $*" >&2; exit 2; }
manifest=''
config=''
output_dir=''
genome_index=''
adt_feature_reference=''
gex_frna_probe_set=''
while [[ $# -gt 0 ]]; do
    case "$1" in
        --manifest) [[ $# -ge 2 ]] || die "--manifest requires a value"; manifest=$2; shift 2 ;;
        --config) [[ $# -ge 2 ]] || die "--config requires a value"; config=$2; shift 2 ;;
        --output-dir) [[ $# -ge 2 ]] || die "--output-dir requires a value"; output_dir=$2; shift 2 ;;
        --genome-index) [[ $# -ge 2 ]] || die "--genome-index requires a value"; genome_index=$2; shift 2 ;;
        --adt-feature-reference) [[ $# -ge 2 ]] || die "--adt-feature-reference requires a value"; adt_feature_reference=$2; shift 2 ;;
        --gex-frna-probe-set) [[ $# -ge 2 ]] || die "--gex-frna-probe-set requires a value"; gex_frna_probe_set=$2; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown argument: $1" ;;
    esac
done
command -v python3 >/dev/null 2>&1 || die "python3 executable was not found"
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
args=()
[[ -n "$config" ]] && args+=(--config "$config")
[[ -n "$manifest" ]] && args+=(--manifest "$manifest")
[[ -n "$output_dir" ]] && args+=(--output-dir "$output_dir")
[[ -n "${genome_index:-}" ]] && args+=(--genome-index "$genome_index")
[[ -n "${adt_feature_reference:-}" ]] && args+=(--adt-feature-reference "$adt_feature_reference")
[[ -n "${gex_frna_probe_set:-}" ]] && args+=(--gex-frna-probe-set "$gex_frna_probe_set")
exec python3 "$script_dir/../bin/prepare_scrnaseq_samplesheets.py" "${args[@]}"
