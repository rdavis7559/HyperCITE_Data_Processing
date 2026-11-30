#!/usr/bin/env bash
set -euo pipefail

repo_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)
cd "$repo_root"

for script in workflows/*.sh extras/h5ad_to_rds/h5ad_to_rds.sh; do
    bash -n "$script"
done
python3 -m py_compile bin/*.py

for example_config in \
    configs/examples/experiment_config.example.yaml \
    configs/examples/experiment_config.example.no_hto.yaml \
    configs/examples/experiment_config.example.universal.hto.yaml \
    configs/examples/experiment_config.example.flex.no_hto.yaml; do
    ./workflows/validate_experiment_config.sh \
        --config "$example_config" >/dev/null
    example_params=$(mktemp)
    python3 bin/prepare_scdownstream_params.py \
        --config "$example_config" \
        --output "$example_params" >/dev/null
    python3 - "$example_params" <<'PY'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as handle:
    params = json.load(handle)

assert params["cell_cycle_scoring"] is False
assert params["doublet_detection_threshold"] == 2
PY
    rm -f "$example_params"
done

fixture=$(mktemp -d)
trap 'rm -rf "$fixture"' EXIT
mkdir -p \
    "$fixture/references/genome" \
    "$fixture/cellrangermulti/mtx_conversions/Meta1__Pool1" \
    "$fixture/cellrangermulti/mtx_conversions/Sample3"
touch \
    "$fixture/references/adt.csv" \
    "$fixture/references/probe.csv" \
    "$fixture/cellrangermulti/mtx_conversions/Meta1__Pool1/Meta1__Pool1_filtered_matrix.h5ad" \
    "$fixture/cellrangermulti/mtx_conversions/Meta1__Pool1/Meta1__Pool1_raw_matrix.h5ad" \
    "$fixture/cellrangermulti/mtx_conversions/Sample3/Sample3_filtered_matrix.h5ad" \
    "$fixture/cellrangermulti/mtx_conversions/Sample3/Sample3_raw_matrix.h5ad"

cat > "$fixture/experiment_manifest.csv" <<EOF
experiment_id,meta_id,pool_id,sample_id,protocol,hto_enabled,gex_fastqs,ab_fastqs,probe_barcode,hashing_assignment
Demo_Test,Meta1,Pool1,Sample1,flex,true,/unused,/unused,A-A01|A-B01|,HTO-1
Demo_Test,Meta1,Pool1,Sample2,flex,true,/unused,/unused,A-A01|A-B01|,HTO-2
Demo_Test,Meta2,NA,Sample3,flex,false,/unused,/unused,A-A02|,
EOF

cat > "$fixture/experiment_config.yaml" <<EOF
experiment:
  experiment_id: Demo_Test
  protocol: flex
  manifest: experiment_manifest.csv
  output_root: $fixture
references:
  genome_index: references/genome
  adt_feature_reference: references/adt.csv
  gex_frna_probe_set: references/probe.csv
  hashing_reference: hashing_reference.csv
workflows:
  scrnaseq:
    revision: 4.2.0
    aligner: cellrangermulti
  scdownstream:
    revision: 9b46a2b66047781886d7b2f33dba63f586054872
    cell_cycle_scoring: false
    doublet_detection: scrublet,doubletdetection,scdblfinder
  hadge:
    revision: fa0c1e2788710d2df8204eec6dd38819540cc4c5
    mode: hashing
    hash_tools: htodemux,hasheddrops,multiseq,gmm-demux,bff,hashsolo
execution:
  profile: cluster,docker_unconfined
EOF

output="$fixture/scdownstream_samplesheet.csv"
./workflows/prep_scdownstream.sh \
    --scrnaseq-outdir "$fixture" \
    --config "$fixture/experiment_config.yaml" \
    --output "$output" \
    --skip-feature-alignment >/dev/null

expected_header='sample,filtered,unfiltered,max_mito_percentage,log1p_total_counts_nmads,symbol_col'
[[ "$(head -1 "$output")" == "$expected_header" ]]
[[ "$(sed -n '2p' "$output")" == Meta1__Pool1,* ]]
[[ "$(sed -n '3p' "$output")" == Sample3,* ]]
[[ "$(wc -l < "$output")" -eq 3 ]]
[[ -f "$fixture/prep_scdownstream/multiqc/prep_scdownstream_summary.tsv" ]]
[[ "$(awk -F '\t' 'NR == 2 {print $4}' "$fixture/prep_scdownstream/multiqc/scdownstream_feature_alignment_summary.tsv")" == 2 ]]
[[ -f "$fixture/params_scdownstream.json" ]]
[[ "$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["doublet_detection"])' "$fixture/params_scdownstream.json")" == 'scrublet,doubletdetection,scdblfinder' ]]
[[ "$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["qc_only"])' "$fixture/params_scdownstream.json")" == 'True' ]]
[[ "$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["cell_cycle_scoring"])' "$fixture/params_scdownstream.json")" == 'False' ]]

mkdir -p "$fixture/Meta1_gex" "$fixture/Meta1_ab"
touch "$fixture/Meta1_gex/Meta1_R1_001.fastq.gz" "$fixture/Meta1_gex/Meta1_R2_001.fastq.gz"
touch "$fixture/Meta1_ab/Meta1_R1_001.fastq.gz" "$fixture/Meta1_ab/Meta1_R2_001.fastq.gz"
cat > "$fixture/experiment_manifest.csv" <<EOF
experiment_id,meta_id,pool_id,sample_id,protocol,hto_enabled,gex_fastqs,ab_fastqs,probe_barcode,hashing_assignment
Demo_Test,Meta1,Pool1,Sample1,flex,true,$fixture/Meta1_gex,$fixture/Meta1_ab,A-A01|A-B01|,HTO-1
Demo_Test,Meta1,Pool1,Sample2,flex,true,$fixture/Meta1_gex,$fixture/Meta1_ab,A-A01|A-B01|,HTO-2
EOF
./workflows/prep_scrnaseq.sh \
    --config "$fixture/experiment_config.yaml" \
    --output-dir "$fixture/scrnaseq_inputs" >/dev/null
[[ "$(wc -l < "$fixture/scrnaseq_inputs/scrnaseq_samplesheet.csv")" -eq 3 ]]
scrnaseq_sample=$(sed -n '2p' "$fixture/scrnaseq_inputs/scrnaseq_samplesheet.csv")
[[ "$scrnaseq_sample" == Meta1,* ]]
[[ "$(sed -n '2p' "$fixture/scrnaseq_inputs/cellranger_multi_barcodes.csv")" == 'Meta1,Pool1,A-A01|A-B01|,,Demo_Test Pool1' ]]
[[ "$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["gex_frna_probe_set"])' "$fixture/scrnaseq_inputs/params_scrnaseq.json")" == "$fixture/references/probe.csv" ]]
[[ -f "$fixture/scrnaseq_inputs/prep_scrnaseq/multiqc/prep_scrnaseq_summary.tsv" ]]

mkdir -p "$fixture/Universal_gex"
touch "$fixture/Universal_gex/Universal_R1_001.fastq.gz" "$fixture/Universal_gex/Universal_R2_001.fastq.gz"
cat > "$fixture/universal_manifest.csv" <<EOF
experiment_id,meta_id,pool_id,sample_id,protocol,hto_enabled,gex_fastqs,ab_fastqs,probe_barcode,hashing_assignment
Demo_Universal,NA,NA,Sample1,universal,false,$fixture/Universal_gex,,,
EOF
cat > "$fixture/universal_config.yaml" <<EOF
experiment:
  experiment_id: Demo_Universal
  protocol: universal
  manifest: universal_manifest.csv
  output_root: universal_output
references:
  genome_index: references/genome
  adt_feature_reference: null
  gex_frna_probe_set: null
  hashing_reference: null
workflows:
  scrnaseq:
    revision: 4.2.0
    aligner: cellrangermulti
execution:
  profile: cluster,docker_unconfined
EOF
./workflows/prep_scrnaseq.sh --config "$fixture/universal_config.yaml" >/dev/null
[[ -f "$fixture/universal_output/scrnaseq_samplesheet.csv" ]]
[[ -f "$fixture/universal_output/params_scrnaseq.json" ]]
[[ "$(python3 -c 'import json, sys; print("gex_frna_probe_set" in json.load(open(sys.argv[1])))' "$fixture/universal_output/params_scrnaseq.json")" == false ]]
[[ "$(python3 -c 'import json, sys; print("fb_reference" in json.load(open(sys.argv[1])))' "$fixture/universal_output/params_scrnaseq.json")" == false ]]
[[ ! -e "$fixture/universal_output/cellranger_multi_barcodes.csv" ]]

./workflows/hto_preprocessing.sh \
    --config "$fixture/universal_config.yaml" \
    > "$fixture/hto_skip.log"
grep -Fq 'No HTO-enabled samples are present' "$fixture/hto_skip.log"
./workflows/prep_hadge.sh \
    --config "$fixture/universal_config.yaml" \
    > "$fixture/prep_hadge_skip.log"
grep -Fq 'No HTO-enabled samples are present' "$fixture/prep_hadge_skip.log"
./workflows/nf_hadge.sh \
    --config "$fixture/universal_config.yaml" \
    > "$fixture/nf_hadge_skip.log"
grep -Fq 'No HTO-enabled samples are present' "$fixture/nf_hadge_skip.log"
./workflows/split_mudata.sh \
    --config "$fixture/universal_config.yaml" \
    > "$fixture/split_mudata_skip.log"
grep -Fq 'No HTO-enabled samples are present' "$fixture/split_mudata_skip.log"

mkdir -p \
    "$fixture/scrnaseq/cellrangermulti/count/Meta1/outs/per_sample_outs/Pool1/sample_filtered_feature_bc_matrix" \
    "$fixture/scdownstream/02_quality_control/finalized" \
    "$fixture/scdownstream/02_quality_control/ambient_rna_removal" \
    "$fixture/hadge/hashing/summary/Meta1__Pool1"
for mex in \
    "$fixture/scrnaseq/cellrangermulti/count/Meta1/outs/per_sample_outs/Pool1/sample_filtered_feature_bc_matrix"; do
    touch "$mex/barcodes.tsv.gz" "$mex/features.tsv.gz" "$mex/matrix.mtx.gz"
done
touch "$fixture/scdownstream/02_quality_control/finalized/Meta1__Pool1_qc.h5ad"
touch "$fixture/scdownstream/02_quality_control/ambient_rna_removal/Meta1__Pool1_soupX.h5ad"
touch "$fixture/hadge/hashing/summary/Meta1__Pool1/hashing_summary_assignment.csv"
cat > "$fixture/hashing_reference.csv" <<EOF
id,name,read,pattern,sequence,feature_type
HTO-1,HTO-1,R2,^NN,AAAA,Antibody Capture
HTO-2,HTO-2,R2,^NN,CCCC,Antibody Capture
EOF
[[ "$(python3 bin/resolve_experiment_config.py --config "$fixture/experiment_config.yaml" --field manifest)" == "$fixture/experiment_manifest.csv" ]]
[[ "$(python3 bin/resolve_experiment_config.py --config "$fixture/experiment_config.yaml" --field hashing_reference)" == "$fixture/hashing_reference.csv" ]]
[[ "$(python3 bin/resolve_experiment_config.py --config "$fixture/experiment_config.yaml" --field scdownstream_revision)" == '9b46a2b66047781886d7b2f33dba63f586054872' ]]
[[ "$(python3 bin/resolve_experiment_config.py --config "$fixture/experiment_config.yaml" --field scdownstream_input)" == "$fixture/scdownstream_samplesheet.csv" ]]
[[ "$(python3 bin/resolve_experiment_config.py --config "$fixture/experiment_config.yaml" --field scdownstream_params)" == "$fixture/params_scdownstream.json" ]]
[[ "$(python3 bin/resolve_experiment_config.py --config "$fixture/experiment_config.yaml" --field hadge_revision)" == 'fa0c1e2788710d2df8204eec6dd38819540cc4c5' ]]
[[ "$(python3 bin/resolve_experiment_config.py --config "$fixture/experiment_config.yaml" --field hadge_input)" == "$fixture/hadge/prep_hadge/hadge_samplesheet.csv" ]]
[[ "$(python3 bin/resolve_experiment_config.py --config "$fixture/experiment_config.yaml" --field hadge_params)" == "$fixture/params_hadge.json" ]]

mkdir -p "$fixture/hto_ab"
touch \
    "$fixture/hto_ab/PBMC-ALL_60k_universal_HashAB1-4_BL_4tags_Rep1_ab_S1_L001_R1_001.fastq.gz" \
    "$fixture/hto_ab/PBMC-ALL_60k_universal_HashAB1-4_BL_4tags_Rep1_ab_S1_L001_R2_001.fastq.gz"
cat > "$fixture/hto_manifest.csv" <<EOF
experiment_id,meta_id,pool_id,sample_id,protocol,hto_enabled,gex_fastqs,ab_fastqs,probe_barcode,hashing_assignment
Demo_HTO,Meta1,Pool1,Sample1,universal,true,/unused,$fixture/hto_ab,,HTO-1
EOF
cat > "$fixture/hto_config.yaml" <<EOF
experiment:
  experiment_id: Demo_HTO
  protocol: universal
  manifest: hto_manifest.csv
  output_root: hto_output
references:
  hashing_reference: hashing_reference.csv
EOF
fake_docker_bin="$fixture/fake_docker_bin"
mkdir -p "$fake_docker_bin"
cat > "$fake_docker_bin/docker" <<'EOF'
#!/usr/bin/env bash
if printf '%s\n' "$@" | grep -qx 'multi'; then
    output_mount=''
    run_id=''
    previous=''
    for argument in "$@"; do
        if [[ "$previous" == '--id' ]]; then
            run_id=$argument
        fi
        case "$argument" in
            *:/output:rw) output_mount=${argument%:/output:rw} ;;
        esac
        previous=$argument
    done
    mkdir -p "$output_mount/$run_id/outs/per_sample_outs/Pool1/sample_raw_feature_bc_matrix"
    mex="$output_mount/$run_id/outs/per_sample_outs/Pool1/sample_raw_feature_bc_matrix"
    printf 'cell-1\ncell-2\n' | gzip -c > "$mex/barcodes.tsv.gz"
    printf 'ENSG1\tGENE1\tGene Expression\nHTO-1\tHTO-1\tAntibody Capture\n' | gzip -c > "$mex/features.tsv.gz"
    printf '%%MatrixMarket matrix coordinate integer general\n%%\n2 2 2\n1 1 10\n2 2 5\n' | gzip -c > "$mex/matrix.mtx.gz"
    exit 0
fi
for argument in "$@"; do
    case "$argument" in
        *:/work:rw)
            work_dir=${argument%:/work:rw}
            mkdir -p "$work_dir/rna" "$work_dir/hto"
            touch "$work_dir/rna/barcodes.tsv.gz" "$work_dir/rna/features.tsv.gz" "$work_dir/rna/matrix.mtx.gz"
            touch "$work_dir/hto/barcodes.tsv.gz" "$work_dir/hto/features.tsv.gz" "$work_dir/hto/matrix.mtx.gz"
            ;;
    esac
done
exit 0
EOF
chmod 0755 "$fake_docker_bin/docker"
PATH="$fake_docker_bin:$PATH" ./workflows/hto_preprocessing.sh \
    --config "$fixture/hto_config.yaml" >/dev/null
libraries="$fixture/hto_output/hto/.Meta1__Pool1.libraries.csv"
grep -Fxq "fastqs,sample,library_type" "$libraries"
grep -Fxq "$(realpath "$fixture/hto_ab"),PBMC-ALL_60k_universal_HashAB1-4_BL_4tags_Rep1_ab,Antibody Capture" "$libraries"
! grep -Fq 'Meta1__Pool1' "$libraries"

PATH="$fake_docker_bin:$PATH" ./workflows/hto_preprocessing.sh \
    --config "$fixture/experiment_config.yaml" >/dev/null
[[ -f "$fixture/hto/.Meta1.multi.csv" ]]
[[ "$(sed -n '2p' "$fixture/cellranger_multi_barcodes.csv")" == 'Meta1,Pool1,A-A01|A-B01|,,Demo_Test Pool1' ]]
grep -Fxq 'reference,/references/genome' "$fixture/hto/.Meta1.multi.csv"
grep -Fxq 'probe-set,/references/probe_set.csv' "$fixture/hto/.Meta1.multi.csv"
grep -Fxq 'reference,/references/hashing_reference.csv' "$fixture/hto/.Meta1.multi.csv"
grep -Fxq 'Pool1,A-A01|A-B01' "$fixture/hto/.Meta1.multi.csv"
[[ -f "$fixture/hto/Meta1/outs/per_sample_outs/Pool1/sample_raw_feature_bc_matrix/barcodes.tsv.gz" ]]

PATH="$fake_docker_bin:$PATH" ./workflows/hto_preprocessing.sh \
    --config "$fixture/experiment_config.yaml" \
    --overwrite >/dev/null

cat > "$fixture/mixed_manifest.csv" <<EOF
experiment_id,meta_id,pool_id,sample_id,protocol,hto_enabled,gex_fastqs,ab_fastqs,probe_barcode,hashing_assignment
Demo_Mixed,Meta1,Pool1,Sample1,flex,true,$fixture/Meta1_gex,$fixture/Meta1_ab,A-A01,HTO-1
Demo_Mixed,Meta1,NA,Sample3,flex,false,$fixture/Meta1_gex,$fixture/Meta1_ab,A-C01,
EOF
cat > "$fixture/mixed_config.yaml" <<EOF
experiment:
  experiment_id: Demo_Mixed
  protocol: flex
  manifest: mixed_manifest.csv
  output_root: mixed_output
references:
  genome_index: references/genome
  adt_feature_reference: references/adt.csv
  gex_frna_probe_set: references/probe.csv
  hashing_reference: hashing_reference.csv
workflows:
  scrnaseq:
    revision: 4.2.0
    aligner: cellrangermulti
execution:
  profile: cluster,docker_unconfined
EOF
./workflows/prep_scrnaseq.sh --config "$fixture/mixed_config.yaml" >/dev/null
mixed_scrnaseq_sample=$(sed -n '2p' "$fixture/mixed_output/scrnaseq_samplesheet.csv")
[[ "$mixed_scrnaseq_sample" == Meta1,* ]]
[[ "$(awk -F, 'NR == 3 {print $1 "," $2}' "$fixture/mixed_output/cellranger_multi_barcodes.csv")" == 'Meta1,Sample3' ]]
mkdir -p "$fixture/mixed_output/scrnaseq/cellrangermulti/mtx_conversions/Pool1"
printf 'filtered-source\n' > "$fixture/mixed_output/scrnaseq/cellrangermulti/mtx_conversions/Pool1/Pool1_filtered_matrix.h5ad"
printf 'raw-source\n' > "$fixture/mixed_output/scrnaseq/cellrangermulti/mtx_conversions/Pool1/Pool1_raw_matrix.h5ad"
python3 bin/canonicalize_scrnaseq_outputs.py \
    --manifest "$fixture/mixed_manifest.csv" \
    --scrnaseq-outdir "$fixture/mixed_output/scrnaseq" >/dev/null
[[ -L "$fixture/mixed_output/scrnaseq/cellrangermulti/mtx_conversions/Meta1__Pool1/Meta1__Pool1_filtered_matrix.h5ad" ]]
[[ "$(readlink "$fixture/mixed_output/scrnaseq/cellrangermulti/mtx_conversions/Meta1__Pool1/Meta1__Pool1_filtered_matrix.h5ad")" == ../Pool1/Pool1_filtered_matrix.h5ad ]]
printf 'canonical-preserved\n' > "$fixture/mixed_output/scrnaseq/cellrangermulti/mtx_conversions/Meta1__Pool1/Meta1__Pool1_filtered_matrix.h5ad"
python3 bin/canonicalize_scrnaseq_outputs.py \
    --manifest "$fixture/mixed_manifest.csv" \
    --scrnaseq-outdir "$fixture/mixed_output/scrnaseq" >/dev/null
grep -Fxq 'canonical-preserved' "$fixture/mixed_output/scrnaseq/cellrangermulti/mtx_conversions/Meta1__Pool1/Meta1__Pool1_filtered_matrix.h5ad"
PATH="$fake_docker_bin:$PATH" ./workflows/hto_preprocessing.sh \
    --config "$fixture/mixed_config.yaml" >/dev/null
grep -Fxq 'Pool1,A-A01' "$fixture/mixed_output/hto/.Meta1.multi.csv"
! grep -Fq 'Sample3' "$fixture/mixed_output/hto/.Meta1.multi.csv"

PATH="$fake_docker_bin:$PATH" ./workflows/prep_hadge.sh \
    --config "$fixture/experiment_config.yaml" \
    --overwrite >/dev/null
[[ -f "$fixture/hadge/prep_hadge/hadge_samplesheet.csv" ]]
[[ -f "$fixture/hadge/prep_hadge/multiqc/prep_hadge_summary.tsv" ]]

PATH="$fake_docker_bin:$PATH" ./workflows/mudata_generation.sh \
    --config "$fixture/experiment_config.yaml" \
    --overwrite >/dev/null
[[ -f "$fixture/mudata_generation_manifest.csv" ]]
[[ "$(awk -F, 'NR == 2 {print $1}' "$fixture/mudata_generation_manifest.csv")" == 'Meta1__Pool1' ]]
[[ "$(awk -F, 'NR == 2 {print $5}' "$fixture/mudata_generation_manifest.csv")" == "$fixture/hto_only_matrices/Meta1__Pool1" ]]
grep -Fqx 'HTO-1' <(gzip -cd "$fixture/hto_only_matrices/Meta1__Pool1/features.tsv.gz" | cut -f1)
! gzip -cd "$fixture/hto_only_matrices/Meta1__Pool1/features.tsv.gz" | grep -q 'Gene Expression'
[[ "$(awk -F, 'NR == 2 {print $6}' "$fixture/mudata_generation_manifest.csv")" == "$fixture/hadge/hashing/summary/Meta1__Pool1/hashing_summary_assignment.csv" ]]
[[ "$(awk -F, 'NR == 2 {print $7}' "$fixture/mudata_generation_manifest.csv")" == 'HTO-1|HTO-2' ]]

mkdir -p \
    "$fixture/universal_output/scrnaseq/cellrangermulti/count/Sample1/outs/filtered_feature_bc_matrix" \
    "$fixture/universal_output/scdownstream/02_quality_control/finalized" \
    "$fixture/universal_output/scdownstream/02_quality_control/ambient_rna_removal"
for mex in "$fixture/universal_output/scrnaseq/cellrangermulti/count/Sample1/outs/filtered_feature_bc_matrix"; do
    touch "$mex/barcodes.tsv.gz" "$mex/features.tsv.gz" "$mex/matrix.mtx.gz"
done
touch \
    "$fixture/universal_output/scdownstream/02_quality_control/finalized/Sample1_qc.h5ad" \
    "$fixture/universal_output/scdownstream/02_quality_control/ambient_rna_removal/Sample1_soupX.h5ad"
PATH="$fake_docker_bin:$PATH" ./workflows/mudata_generation.sh \
    --config "$fixture/universal_config.yaml" \
    --overwrite >/dev/null
[[ -f "$fixture/universal_output/mudata_generation_manifest.csv" ]]
[[ "$(awk -F, 'NR == 2 {print $1}' "$fixture/universal_output/mudata_generation_manifest.csv")" == 'Sample1' ]]
[[ -z "$(awk -F, 'NR == 2 {print $6}' "$fixture/universal_output/mudata_generation_manifest.csv")" ]]

fake_bin="$fixture/fake_bin"
mkdir -p "$fake_bin"
cat > "$fake_bin/nextflow" <<'EOF'
#!/usr/bin/env bash
printf '%s\n' "$@"
EOF
chmod 0755 "$fake_bin/nextflow"
touch "$fixture/nextflow.config"
PATH="$fake_bin:$PATH" ./workflows/nf_scdownstream.sh \
    --config "$fixture/experiment_config.yaml" \
    --nextflow-config "$fixture/nextflow.config" \
    --doublet-detection scrublet,doubletdetection,scdblfinder \
    > "$fixture/nf_scdownstream.args"
grep -Fxq 'nf-core/scdownstream' "$fixture/nf_scdownstream.args"
grep -Fxq -- '--input' "$fixture/nf_scdownstream.args"
grep -Fxq "$fixture/scdownstream_samplesheet.csv" "$fixture/nf_scdownstream.args"
grep -Fxq "$fixture/params_scdownstream.json" "$fixture/nf_scdownstream.args"
grep -Fxq "$fixture/scdownstream" "$fixture/nf_scdownstream.args"
grep -Fxq -- '--doublet_detection' "$fixture/nf_scdownstream.args"

PATH="$fake_bin:$PATH" ./workflows/nf_hadge.sh \
    --config "$fixture/experiment_config.yaml" \
    --nextflow-config "$fixture/nextflow.config" \
    > "$fixture/nf_hadge.args"
grep -Fxq 'nf-core/hadge' "$fixture/nf_hadge.args"
grep -Fxq "$fixture/hadge/prep_hadge/hadge_samplesheet.csv" "$fixture/nf_hadge.args"
grep -Fxq "$fixture/hadge" "$fixture/nf_hadge.args"
grep -Fxq "$fixture/params_hadge.json" "$fixture/nf_hadge.args"
grep -Fxq 'fa0c1e2788710d2df8204eec6dd38819540cc4c5' "$fixture/nf_hadge.args"
[[ "$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["mode"])' "$fixture/params_hadge.json")" == 'hashing' ]]
[[ "$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["hash_tools"])' "$fixture/params_hadge.json")" == 'htodemux,hasheddrops,multiseq,gmm-demux,bff,hashsolo' ]]

mkdir -p "$fixture/processed_objects"
touch "$fixture/processed_objects/Meta1__Pool1.h5mu"
PATH="$fake_docker_bin:$PATH" ./workflows/split_mudata.sh \
    --config "$fixture/experiment_config.yaml" \
    --container test/split-mudata:fixture \
    --overwrite >/dev/null

mkdir -p "$fixture/processed_objects/Samples"
touch \
    "$fixture/processed_objects/Comb_Data.h5mu" \
    "$fixture/processed_objects/Samples/Sample1.h5mu"
h5mu_args="$fixture/h5mu_to_seurat.args"
cat > "$fake_bin/docker" <<'EOF'
#!/usr/bin/env bash
printf '%s\n' "$@" > "$H5MU_ARGS_FILE"
EOF
chmod 0755 "$fake_bin/docker"
H5MU_ARGS_FILE="$h5mu_args" PATH="$fake_bin:$PATH" ./workflows/h5mu_to_seurat.sh \
    --config "$fixture/experiment_config.yaml" \
    --container test/h5mu-to-seurat:fixture >/dev/null
grep -Fxq "$(realpath "$fixture/processed_objects"):/input:rw" "$h5mu_args"
grep -Fxq "$(realpath "$fixture/h5mu_to_seurat/multiqc"):/report:rw" "$h5mu_args"
grep -Fxq "$(realpath bin/h5mu_to_seurat.py):/usr/local/bin/h5mu_to_seurat.py:ro" "$h5mu_args"
grep -Fxq "$(realpath bin/h5mu_to_seurat.R):/usr/local/bin/h5mu_to_seurat.R:ro" "$h5mu_args"
grep -Fxq '/input' "$h5mu_args"
grep -Fxq -- '--report-dir' "$h5mu_args"

pool_rows="$fixture/hadge_pool_rows.tsv"
python3 bin/prepare_hadge_pool_manifest.py \
    --manifest "$fixture/experiment_manifest.csv" \
    --scrnaseq-outdir "$fixture/scrnaseq" \
    --scdownstream-outdir "$fixture/scdownstream" \
    --experiment-root "$fixture" \
    --hashing-reference "$fixture/hashing_reference.csv" \
    --output "$pool_rows" >/dev/null
[[ "$(cut -f1 "$pool_rows")" == 'Meta1__Pool1' ]]
[[ "$(wc -l < "$pool_rows")" -eq 1 ]]
[[ "$(cut -f7 "$pool_rows")" == 'HTO-1|HTO-2' ]]

echo "PASS: repository shell/config smoke tests"
