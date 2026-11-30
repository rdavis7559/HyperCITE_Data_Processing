#!/usr/bin/env bash
set -euo pipefail

DEFAULT_CELLRANGER_IMAGE="quay.io/nf-core/cellranger:10.0.0"

usage() {
    cat <<'USAGE'
Usage:
  hto_preprocessing.sh \
    --config <experiment_config.yaml> \
    [--output-dir <experiment-root>] \
    [--cellranger-image <image>] \
    [--localcores <integer>] \
    [--localmem <integer>] \
    [--overwrite]

Testing overrides:
  --manifest <experiment_manifest.csv>
  --hashing-reference <hashing_reference.csv>
  --genome-index <cellranger-genome-index>
  --gex-frna-probe-set <Flex-probe-set.csv>
  --cellranger-multi-barcodes <cellranger_multi_barcodes.csv>

With --config, the experiment manifest, hashing reference, and output root are
derived from the YAML. Universal HTO pools use antibody-only cellranger count.
Flex HTO pools use one native cellranger multi launch per Meta_ID; the native
multi config is generated from the same manifest/barcode source used by
nf-core/scrnaseq.
USAGE
}

die() {
    echo "ERROR: $*" >&2
    exit 2
}

resolve_file() {
    [[ -f "$1" ]] || die "file does not exist: $1"
    local parent
    parent=$(cd "$(dirname "$1")" && pwd -P) || die "cannot resolve parent: $1"
    printf '%s/%s\n' "$parent" "$(basename "$1")"
}

resolve_dir() {
    [[ -d "$1" ]] || die "directory does not exist: $1"
    (cd "$1" && pwd -P)
}

manifest=''
hashing_reference=''
experiment_config=''
output_dir=''
protocol=''
genome_index=''
gex_frna_probe_set=''
cellranger_multi_barcodes=''
cellranger_image=$DEFAULT_CELLRANGER_IMAGE
localcores='12'
localmem='72'
overwrite=false

while [[ $# -gt 0 ]]; do
    case "$1" in
        --manifest) [[ $# -ge 2 ]] || die "$1 requires a value"; manifest=$2; shift 2 ;;
        --hashing-reference) [[ $# -ge 2 ]] || die "$1 requires a value"; hashing_reference=$2; shift 2 ;;
        --config) [[ $# -ge 2 ]] || die "$1 requires a value"; experiment_config=$2; shift 2 ;;
        --output-dir) [[ $# -ge 2 ]] || die "$1 requires a value"; output_dir=$2; shift 2 ;;
        --genome-index) [[ $# -ge 2 ]] || die "$1 requires a value"; genome_index=$2; shift 2 ;;
        --gex-frna-probe-set) [[ $# -ge 2 ]] || die "$1 requires a value"; gex_frna_probe_set=$2; shift 2 ;;
        --cellranger-multi-barcodes) [[ $# -ge 2 ]] || die "$1 requires a value"; cellranger_multi_barcodes=$2; shift 2 ;;
        --cellranger-image) [[ $# -ge 2 ]] || die "$1 requires a value"; cellranger_image=$2; shift 2 ;;
        --localcores) [[ $# -ge 2 ]] || die "$1 requires a value"; localcores=$2; shift 2 ;;
        --localmem) [[ $# -ge 2 ]] || die "$1 requires a value"; localmem=$2; shift 2 ;;
        --overwrite) overwrite=true; shift ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown argument: $1" ;;
    esac
done

[[ "$localcores" =~ ^[1-9][0-9]*$ ]] || die "--localcores must be a positive integer"
[[ "$localmem" =~ ^[1-9][0-9]*$ ]] || die "--localmem must be a positive integer"
command -v python3 >/dev/null 2>&1 || die "python3 executable was not found"

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)
resolver="$script_dir/../bin/resolve_experiment_config.py"
hto_checker="$script_dir/../bin/check_hto_manifest.py"
flex_barcode_helper="$script_dir/../bin/prepare_flex_barcode_sheet.py"
[[ -f "$resolver" ]] || die "missing config resolver: $resolver"
[[ -f "$hto_checker" ]] || die "missing HTO manifest checker: $hto_checker"
if [[ -n "$experiment_config" ]]; then
    [[ -n "$output_dir" ]] || output_dir=$(python3 "$resolver" \
        --config "$experiment_config" --field output_root) \
        || die "could not resolve experiment.output_root from config"
    [[ -n "$manifest" ]] || manifest=$(python3 "$resolver" --config "$experiment_config" --field manifest) \
        || die "could not resolve experiment.manifest from config"
    [[ -n "$protocol" ]] || protocol=$(python3 "$resolver" --config "$experiment_config" --field protocol) \
        || die "could not resolve experiment.protocol from config"
    if [[ "$protocol" == "flex" ]]; then
        [[ -n "$genome_index" ]] || genome_index=$(python3 "$resolver" \
            --config "$experiment_config" --field genome_index) \
            || die "could not resolve references.genome_index from config"
        [[ -n "$gex_frna_probe_set" ]] || gex_frna_probe_set=$(python3 "$resolver" \
            --config "$experiment_config" --field gex_frna_probe_set) \
            || die "could not resolve references.gex_frna_probe_set from config"
        [[ -n "$cellranger_multi_barcodes" ]] || cellranger_multi_barcodes=$(python3 "$resolver" \
            --config "$experiment_config" --field scrnaseq_barcodes 2>/dev/null || true)
    fi
fi
[[ -n "$output_dir" ]] || die "--output-dir is required without --config"
[[ -n "$manifest" ]] || die "--config or --manifest is required"

manifest=$(resolve_file "$manifest")
hto_status=$(python3 "$hto_checker" "$manifest") || die "could not inspect HTO status in manifest"
if [[ "$hto_status" == "NO_HTO" ]]; then
    echo "No HTO-enabled samples are present in the manifest; skipping HTO preprocessing."
    exit 0
fi

command -v docker >/dev/null 2>&1 || die "docker executable was not found"
[[ -n "$hashing_reference" ]] || hashing_reference=$(python3 "$resolver" \
    --config "$experiment_config" --field hashing_reference 2>/dev/null) \
    || die "--config or --hashing-reference is required for HTO-enabled samples"
hashing_reference=$(resolve_file "$hashing_reference")
mkdir -p "$output_dir"
output_dir=$(resolve_dir "$output_dir")
hto_root="$output_dir/hto"
mkdir -p "$hto_root"

if [[ -z "$protocol" ]]; then
    protocol=$(python3 - "$manifest" <<'PY'
import csv
import sys
from pathlib import Path

with Path(sys.argv[1]).open(newline="", encoding="utf-8") as handle:
    protocols = {(row.get("protocol") or "").strip().lower() for row in csv.DictReader(handle)}
if len(protocols) != 1 or protocols - {"flex", "universal"}:
    raise SystemExit("manifest must contain exactly one protocol: flex or universal")
print(next(iter(protocols)))
PY
    ) || die "could not resolve protocol from manifest"
fi
[[ "$protocol" == "flex" || "$protocol" == "universal" ]] || die "unsupported protocol: $protocol"
if [[ "$protocol" == "flex" ]]; then
    [[ -n "$genome_index" ]] || die "Flex HTO preprocessing requires --genome-index or references.genome_index"
    [[ -n "$gex_frna_probe_set" ]] || die "Flex HTO preprocessing requires --gex-frna-probe-set or references.gex_frna_probe_set"
    genome_index=$(resolve_dir "$genome_index")
    gex_frna_probe_set=$(resolve_file "$gex_frna_probe_set")
    [[ -f "$flex_barcode_helper" ]] || die "missing Flex barcode-sheet generator: $flex_barcode_helper"
    [[ -n "$cellranger_multi_barcodes" ]] || cellranger_multi_barcodes="$output_dir/cellranger_multi_barcodes.csv"
    if [[ "$cellranger_multi_barcodes" == /* ]]; then
        barcode_parent=$(dirname "$cellranger_multi_barcodes")
        barcode_name=$(basename "$cellranger_multi_barcodes")
    else
        barcode_parent=$(cd "$(dirname "$cellranger_multi_barcodes")" && pwd -P) \
            || die "could not resolve barcode-sheet parent: $cellranger_multi_barcodes"
        barcode_name=$(basename "$cellranger_multi_barcodes")
        cellranger_multi_barcodes="$barcode_parent/$barcode_name"
    fi
    mkdir -p "$barcode_parent"
    barcode_candidate=$(mktemp "$hto_root/.cellranger_multi_barcodes.XXXXXX")
    python3 "$flex_barcode_helper" \
        --manifest "$manifest" \
        --output "$barcode_candidate" >/dev/null \
        || die "could not generate the canonical Flex barcode sheet"
    if [[ -e "$cellranger_multi_barcodes" ]]; then
        cmp -s "$barcode_candidate" "$cellranger_multi_barcodes" \
            || die "Flex barcode sheet disagrees with the canonical manifest: $cellranger_multi_barcodes"
        rm -f "$barcode_candidate"
    else
        mv "$barcode_candidate" "$cellranger_multi_barcodes"
    fi
fi

groups_file=$(mktemp "${hto_root}/.hto_groups.XXXXXX")
flex_groups_file=$(mktemp "${hto_root}/.hto_flex_groups.XXXXXX")
summary_file=$(mktemp "${hto_root}/.hto_summary.XXXXXX")
cleanup() { rm -f "$groups_file" "$flex_groups_file" "$summary_file"; }
trap cleanup EXIT

python3 - "$manifest" "$hashing_reference" "$protocol" "$groups_file" "$flex_groups_file" <<'PY'
import csv
import sys
from collections import OrderedDict
from pathlib import Path

manifest = Path(sys.argv[1])
reference = Path(sys.argv[2])
protocol = sys.argv[3]
groups_path = Path(sys.argv[4])
flex_groups_path = Path(sys.argv[5])

with reference.open(newline="", encoding="utf-8") as handle:
    reference_rows = list(csv.DictReader(handle))
if not reference_rows or "name" not in reference_rows[0]:
    raise SystemExit("hashing reference must contain a non-empty name column")
names = [row["name"].strip() for row in reference_rows]
if len(names) != len(set(names)) or any(not name for name in names):
    raise SystemExit("hashing reference name values must be unique and non-empty")

with manifest.open(newline="", encoding="utf-8") as handle:
    reader = csv.DictReader(handle)
    required = {
        "experiment_id", "meta_id", "pool_id", "sample_id", "protocol",
        "hto_enabled", "gex_fastqs", "ab_fastqs", "hashing_assignment",
    }
    if protocol == "flex":
        required.add("probe_barcode")
    missing = sorted(required - set(reader.fieldnames or []))
    if missing:
        raise SystemExit("experiment manifest is missing: " + ", ".join(missing))
    rows = list(reader)

groups = OrderedDict()
flex_groups = OrderedDict()
assignments = {}
for line, row in enumerate(rows, start=2):
    enabled = (row.get("hto_enabled") or "").strip().lower()
    if enabled != "true":
        continue
    meta = (row.get("meta_id") or "").strip()
    pool = (row.get("pool_id") or "").strip()
    gex_fastqs = (row.get("gex_fastqs") or "").strip()
    fastqs = (row.get("ab_fastqs") or "").strip()
    if not meta or meta.upper() == "NA" or not pool or pool.upper() == "NA":
        raise SystemExit(f"HTO row {line} requires meta_id and pool_id")
    if not fastqs:
        raise SystemExit(f"HTO row {line} requires ab_fastqs")
    assignment = (row.get("hashing_assignment") or "").strip()
    if not assignment:
        raise SystemExit(f"HTO row {line} requires hashing_assignment")
    if assignment not in names:
        raise SystemExit(f"HTO row {line} hashing_assignment {assignment!r} is absent from the hashing reference name column")
    try:
        ab_path = str(Path(fastqs).expanduser().resolve(strict=True))
    except FileNotFoundError as error:
        raise SystemExit(f"HTO row {line} FASTQ directory does not exist: {error.filename}") from error
    if protocol == "universal":
        key = (meta, pool)
        if key in groups and groups[key] != ab_path:
            raise SystemExit(f"all rows for {meta}/{pool} must use the same ab_fastqs directory")
        assignments.setdefault(key, set())
        if assignment in assignments[key]:
            raise SystemExit(f"hashing_assignment {assignment!r} is duplicated within {meta}/{pool}")
        assignments[key].add(assignment)
        groups[key] = ab_path
        continue
    if not gex_fastqs:
        raise SystemExit(f"HTO row {line} requires gex_fastqs for Flex native multi")
    try:
        gex_path = str(Path(gex_fastqs).expanduser().resolve(strict=True))
    except FileNotFoundError as error:
        raise SystemExit(f"HTO row {line} gex_fastqs directory does not exist: {error.filename}") from error
    probes = [value.strip() for value in (row.get("probe_barcode") or "").split("|") if value.strip()]
    if not probes:
        raise SystemExit(f"HTO row {line} requires probe_barcode for Flex native multi")
    meta_group = flex_groups.setdefault(meta, {"gex": gex_path, "ab": ab_path, "pools": OrderedDict()})
    if meta_group["gex"] != gex_path or meta_group["ab"] != ab_path:
        raise SystemExit(f"all HTO rows for Meta_ID {meta} must use the same gex_fastqs and ab_fastqs directories")
    pool_probes = meta_group["pools"].setdefault(pool, [])
    assignment_key = (meta, pool)
    assignments.setdefault(assignment_key, set())
    if assignment in assignments[assignment_key]:
        raise SystemExit(f"hashing_assignment {assignment!r} is duplicated within {meta}/{pool}")
    assignments[assignment_key].add(assignment)
    for probe in probes:
        if probe not in pool_probes:
            pool_probes.append(probe)

with groups_path.open("w", encoding="utf-8") as output:
    for (meta, pool), fastqs in sorted(groups.items()):
        print("\t".join((meta, pool, fastqs)), file=output)
with flex_groups_path.open("w", encoding="utf-8") as output:
    for meta, values in sorted(flex_groups.items()):
        for pool, probes in values["pools"].items():
            print("\t".join((meta, values["gex"], values["ab"], pool, "|".join(probes))), file=output)
PY

if [[ "$protocol" == "universal" && ! -s "$groups_file" ]]; then
    echo "No HTO-enabled Meta/Pool groups found; nothing to process."
    exit 0
fi

printf 'meta_id\tpool_id\tstatus\toutput\tmessage\n' > "$summary_file"
if [[ "$protocol" == "universal" ]]; then
while IFS=$'\t' read -r meta_id pool_id ab_fastqs; do
    [[ -n "$meta_id" ]] || continue
    [[ -d "$ab_fastqs" ]] || die "ab_fastqs directory does not exist for ${meta_id}/${pool_id}: $ab_fastqs"
    [[ "$meta_id$pool_id" != *__* ]] || die "Meta_ID and Pool_ID cannot contain '__'"
    pool_key="${meta_id}__${pool_id}"
    pool_out="$hto_root/$pool_key"
    # Keep the Cell Ranger libraries CSV outside the --id directory. Cell
    # Ranger owns that directory as its pipestance and rejects a pre-existing
    # directory that is not a valid pipestance.
    libraries_csv="$hto_root/.${pool_key}.libraries.csv"
    if [[ -e "$pool_out" ]]; then
        [[ "$overwrite" == true ]] || die "HTO output exists; use --overwrite: $pool_out"
        rm -rf "$pool_out"
    fi

    # Cell Ranger must create the --id directory itself. Keep discovery
    # scratch outside that directory for the same reason as libraries_csv.
    sample_names_file=$(mktemp "$hto_root/.${pool_key}.fastq_samples.XXXXXX")
    python3 - "$ab_fastqs" "$sample_names_file" <<'PY'
import re
import sys
from pathlib import Path

fastq_dir = Path(sys.argv[1])
output = Path(sys.argv[2])
sample_names = set()
pattern = re.compile(r"^(?P<prefix>.+)_R[12]_[^/]+\.(?:fastq|fq)\.gz$")
lane_suffix = re.compile(r"_S[0-9]+_L[0-9]+$")

for path in sorted(fastq_dir.rglob("*.gz")):
    if not path.is_file():
        continue
    match = pattern.match(path.name)
    if not match:
        continue
    sample = lane_suffix.sub("", match.group("prefix"))
    if sample:
        sample_names.add(sample)

if not sample_names:
    raise SystemExit(f"no Cell Ranger FASTQ sample names found in {fastq_dir}")

output.write_text("\n".join(sorted(sample_names)) + "\n", encoding="utf-8")
PY
    [[ -s "$sample_names_file" ]] || die "could not discover FASTQ sample names for $pool_key"
    {
        printf 'fastqs,sample,library_type\n'
        while IFS= read -r fastq_sample; do
            [[ -n "$fastq_sample" ]] || continue
            printf '%s,%s,Antibody Capture\n' "$ab_fastqs" "$fastq_sample"
        done < "$sample_names_file"
    } > "$libraries_csv"
    fastq_samples=$(paste -sd ';' "$sample_names_file")
    rm -f "$sample_names_file"

    echo "Processing HTO pool ${pool_key}"
    docker run --rm \
        --security-opt seccomp=unconfined \
        --user "$(id -u):$(id -g)" \
            --volume "$ab_fastqs:$ab_fastqs:ro" \
        --volume "$hashing_reference:/references/hashing_reference.csv:ro" \
        --volume "$hto_root:/output:rw" \
        --workdir /output \
        --entrypoint cellranger \
        "$cellranger_image" count \
        --id "$pool_key" \
        --libraries "/output/.${pool_key}.libraries.csv" \
        --feature-ref /references/hashing_reference.csv \
        --create-bam=false \
        --localcores "$localcores" \
        --localmem "$localmem"
    printf '%s\t%s\tPASS\t%s\tFASTQ sample(s): %s\n' "$meta_id" "$pool_id" "$pool_out" "$fastq_samples" >> "$summary_file"
done < "$groups_file"
else
    [[ -s "$flex_groups_file" ]] || die "no Flex HTO groups were generated"
    seen_meta_file=$(mktemp "$hto_root/.hto_meta_seen.XXXXXX")
    trap 'rm -f "$groups_file" "$flex_groups_file" "$summary_file" "$seen_meta_file"' EXIT
    while IFS=$'\t' read -r meta_id gex_fastqs ab_fastqs pool_id probes; do
        [[ -n "$meta_id" ]] || continue
        if ! grep -Fqx "$meta_id" "$seen_meta_file"; then
            printf '%s\n' "$meta_id" >> "$seen_meta_file"
            meta_out="$hto_root/$meta_id"
            multi_csv="$hto_root/.${meta_id}.multi.csv"
            if [[ -e "$meta_out" ]]; then
                [[ "$overwrite" == true ]] || die "Flex HTO output exists; use --overwrite: $meta_out"
                rm -rf "$meta_out"
            fi
            python3 - "$flex_groups_file" "$meta_id" "$multi_csv" "$cellranger_multi_barcodes" <<'PY'
import csv
import sys
from pathlib import Path

groups = Path(sys.argv[1])
meta = sys.argv[2]
output = Path(sys.argv[3])
barcode_source = Path(sys.argv[4]) if sys.argv[4] else None
with groups.open(newline="", encoding="utf-8") as handle:
    rows = [row for row in csv.reader(handle, delimiter="\t") if row and row[0] == meta]
if not rows:
    raise SystemExit(f"no Flex HTO rows found for {meta}")
gex, ab = rows[0][1], rows[0][2]
if any(row[1] != gex or row[2] != ab for row in rows):
    raise SystemExit(f"Flex HTO rows for {meta} do not share FASTQ directories")

def discover_fastq_ids(directory):
    import re

    pattern = re.compile(r"^(?P<prefix>.+)_R[12]_[^/]+\.(?:fastq|fq)\.gz$")
    lane_suffix = re.compile(r"_S[0-9]+_L[0-9]+$")
    sample_ids = set()
    for path in sorted(Path(directory).rglob("*.gz")):
        if not path.is_file():
            continue
        match = pattern.match(path.name)
        if match:
            sample = lane_suffix.sub("", match.group("prefix"))
            if sample:
                sample_ids.add(sample)
    if not sample_ids:
        raise SystemExit(f"no Cell Ranger FASTQ sample names found in {directory}")
    return sorted(sample_ids)

gex_fastq_ids = discover_fastq_ids(gex)
ab_fastq_ids = discover_fastq_ids(ab)
pools = {}
for row in rows:
    pool, probes = row[3], row[4]
    if pool in pools:
        merged = pools[pool].split("|") + probes.split("|")
        pools[pool] = "|".join(dict.fromkeys(value for value in merged if value))
    else:
        pools[pool] = probes
if barcode_source and barcode_source.is_file():
    barcode_pools = {}
    hto_pools = set(row[3] for row in rows)
    with barcode_source.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            sample = (row.get("sample") or "").strip()
            pool = (row.get("multiplexed_sample_id") or "").strip()
            probes = (row.get("probe_barcode_ids") or "").strip()
            if sample != meta or pool not in hto_pools or not probes:
                continue
            merged = barcode_pools.setdefault(pool, [])
            for probe in probes.split("|"):
                if probe and probe not in merged:
                    merged.append(probe)
    if barcode_pools:
        pools = {pool: "|".join(probes) for pool, probes in barcode_pools.items()}
with output.open("w", encoding="utf-8", newline="") as handle:
    handle.write("[gene-expression]\n")
    handle.write("reference,/references/genome\n")
    handle.write("probe-set,/references/probe_set.csv\n")
    handle.write("create-bam,false\n\n")
    handle.write("[libraries]\n")
    handle.write("fastq_id,fastqs,feature_types\n")
    for fastq_id in gex_fastq_ids:
        handle.write(f"{fastq_id},{gex},Gene Expression\n")
    for fastq_id in ab_fastq_ids:
        handle.write(f"{fastq_id},{ab},Antibody Capture\n")
    handle.write("\n")
    handle.write("[feature]\n")
    handle.write("reference,/references/hashing_reference.csv\n\n")
    handle.write("[samples]\n")
    handle.write("sample_id,probe_barcode_ids\n")
    for pool, probes in pools.items():
        handle.write(f"{pool},{probes}\n")
PY
            echo "Processing Flex HTO Meta_ID ${meta_id}"
            docker run --rm \
                --security-opt seccomp=unconfined \
                --user "$(id -u):$(id -g)" \
                            --volume "$gex_fastqs:$gex_fastqs:ro" \
                --volume "$ab_fastqs:$ab_fastqs:ro" \
                --volume "$genome_index:/references/genome:ro" \
                --volume "$gex_frna_probe_set:/references/probe_set.csv:ro" \
                --volume "$hashing_reference:/references/hashing_reference.csv:ro" \
                --volume "$hto_root:/output:rw" \
                --workdir /output \
                --entrypoint cellranger \
                "$cellranger_image" multi \
                --id "$meta_id" \
                --csv "/output/.${meta_id}.multi.csv" \
                --localcores "$localcores" \
                --localmem "$localmem"
        fi
        pool_out="$hto_root/$meta_id/outs/per_sample_outs/$pool_id"
        printf '%s\t%s\tPASS\t%s\tFlex native multi output\n' "$meta_id" "$pool_id" "$pool_out" >> "$summary_file"
    done < "$flex_groups_file"
fi

multiqc_dir="$hto_root/multiqc"
mkdir -p "$multiqc_dir"
cp "$summary_file" "$multiqc_dir/hto_preprocessing_summary.tsv"
cat > "$multiqc_dir/multiqc_config.yml" <<'YAML'
custom_data:
  hto_preprocessing:
    file_format: 'tsv'
    section_name: 'HTO preprocessing'
    plot_type: 'table'
    headers:
      status:
        title: 'Status'
      output:
        title: 'Output'
      message:
        title: 'Message'
sp:
  hto_preprocessing:
    fn: 'hto_preprocessing_summary.tsv'
YAML
multiqc_runner="$script_dir/../bin/run_multiqc.sh"
if ! "$multiqc_runner" \
    --input-dir "$multiqc_dir" \
    --config "$multiqc_dir/multiqc_config.yml" \
    --outdir "$multiqc_dir" \
    --filename hto_preprocessing_multiqc_report.html \
    --title "HTO preprocessing" >/dev/null; then
    echo "WARNING: MultiQC unavailable or failed; summary TSV retained" >&2
fi

echo "Completed HTO preprocessing. Output directory: $hto_root"
