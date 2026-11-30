# HyperCITE data processing workflows

![Single-cell processing workflow metro map](assets/metro_map.svg)

This repository contains the reusable workflow wrappers and post-processing
modules for single-cell experiments. It supports Universal and Flex
experiments with or without HTO hashing, and combines RNA, ADT, HTO, QC, and
HADGE information into globally identifiable MuData and Seurat objects.

The identifiers are conceptual metadata, not required directory levels:

```text
Experiment → Meta → Pool → Sample
```

`Meta_ID` identifies a unique FASTQ input set. `Pool_ID` is reserved for an
HTO-hashed pool. `Sample_ID` is defined in the experiment manifest and is globally 
unique.

## Repository layout

```text
HyperCITE_Data_Processing/
├── README.md
├── workflows/                 # nf-core wrappers and standalone modules
├── bin/                       # container entry points and helpers
├── containers/                # Dockerfiles
├── configs/
│   ├── nfcore/                # portable stable workflow defaults
│   ├── examples/              # sanitized experiment/config examples
│   └── host/                  # cluster/Docker/MultiQC overrides
├── examples/
│   ├── manifests/
│   ├── references/
│   └── samplesheets/
├── extras/h5ad_to_rds/        # retained standalone compatibility utility
├── tests/
└── .gitignore
```

## Experiment configuration

Production runs are config-first. Validate the experiment configuration first,
then launch each standalone stage with the paths recorded by that config:

```bash
./workflows/validate_experiment_config.sh \
  --config /path/to/Demo_Experiment_001/experiment_config.yaml
```

The config records experiment-level references and workflow settings. The
sample relationships remain in `manifests/experiment_manifest.csv`.

```yaml
experiment:
  experiment_id: Demo_Experiment_001
  protocol: flex
  manifest: manifests/experiment_manifest.csv
  output_root: /path/to/Demo_Experiment_001

references:
  genome_index: /references/refdata-gex-GRCh38-2024-A
  adt_feature_reference: /references/TotalSeq-C_feature_ref.csv
  gex_frna_probe_set: /references/Chromium_Human_Transcriptome_Probe_Set_v2.0.0_GRCh38-2024-A.csv  # Flex only; null for Universal
  hashing_reference: /references/hashing_reference.csv

workflows:
  scrnaseq:
    revision: 4.2.0
    aligner: cellrangermulti
    skip_cellrangermulti_vdjref: true
    skip_cellbender: true
  scdownstream:
    revision: 9b46a2b66047781886d7b2f33dba63f586054872
    qc_only: true
    unify_gene_symbols: false
    aggregate_isoforms: false
    doublet_detection: scrublet,doubletdetection,scdblfinder
    doublet_detection_threshold: 2
    ambient_correction: soupx
    cell_cycle_scoring: false
    ambient_corrected_integration: false
    tords: true
    save_intermediates: true
  hadge:
    revision: fa0c1e2788710d2df8204eec6dd38819540cc4c5
    mode: hashing
    hash_tools: htodemux,hasheddrops,multiseq,gmm-demux,bff,hashsolo

execution:
  profile: docker
```

The nf-core workflow revisions are pinned to full Git commit SHAs in the
examples above. This keeps config-first and legacy/manual launches on the
validated workflow code instead of following a moving `dev` branch. Change a
revision deliberately when testing a newer workflow revision.

CLI overrides are intended for testing and must be limited to documented
fields. Unsupported options fail instead of being silently passed through.
nf-core launches record their effective parameters in the native provenance
outputs, while custom modules record their input paths and software versions
in their own reports.

Solo requires the GPU profile; when no GPU is available, use
`scrublet,doubletdetection,scdblfinder`, recognizing that doublet detection may
be less accurate.

The checked-in config defaults are deliberately small and stable:

| File | Defaults retained |
| --- | --- |
| `configs/nfcore/params_scrnaseq.json` | `aligner=cellrangermulti`; `skip_cellrangermulti_vdjref=true`; `skip_cellbender=true` |
| `configs/nfcore/params_scdownstream.json` | `qc_only=true`; `unify_gene_symbols=false`; `aggregate_isoforms=false`; `doublet_detection=solo,doubletdetection,scdblfinder`; `ambient_correction=soupx`; `cell_cycle_scoring=false`; `doublet_detection_threshold=2`; `ambient_corrected_integration=false`; `tords=true`; `save_intermediates=true` |
| `configs/nfcore/params_hadge.json` | `mode=hashing`; `hash_tools=htodemux,hasheddrops,multiseq,gmm-demux,bff,hashsolo` |
| `configs/examples/experiment_config.example.yaml` | Flex + HTO |
| `configs/examples/experiment_config.example.flex.no_hto.yaml` | Flex without HTO |
| `configs/examples/experiment_config.example.universal.hto.yaml` | Universal + HTO |
| `configs/examples/experiment_config.example.no_hto.yaml` | Universal without HTO |
| `configs/host/` | Host-only Docker seccomp and optional MultiQC overrides; no production data paths |

The canonical manifest remains the source of sample, Meta, Pool, protocol, and
HTO-to-sample relationships; the nf-core JSON files do not duplicate those
relationships. Experiment examples are YAML; JSON files under `configs/nfcore/`
are legacy/manual nf-core parameter defaults.

`gex_frna_probe_set` is required for Flex experiments and should be `null` for
Universal experiments. `adt_feature_reference` is required only when the
manifest contains antibody FASTQs. The `hashing_reference` is used by HTO
preprocessing, HADGE, and `split_mudata`; it is not passed to
`nf-core/scrnaseq`.

## Canonical experiment manifest

The manifest is one row per expected biological sample. Technical values are
repeated when several samples share a Meta/Pool.

```csv
experiment_id,meta_id,pool_id,sample_id,protocol,hto_enabled,gex_fastqs,ab_fastqs,probe_barcode,hashing_assignment
Demo_Experiment_001,Meta1,Pool1,Sample1,flex,true,/fastq/Meta1_gex_fastqs,/fastq/Meta1_ab_fastqs,A-A01|A-B01|,HTO-1
Demo_Experiment_001,Meta1,Pool1,Sample2,flex,true,/fastq/Meta1_gex_fastqs,/fastq/Meta1_ab_fastqs,A-A01|A-B01|,HTO-2
Demo_Experiment_001,Meta2,NA,Sample3,flex,false,/fastq/Meta2_gex_fastqs,/fastq/Meta2_ab_fastqs,A-A02|A-B02|,
```

Validation rules include:

- `sample_id` is required and globally unique;
- one `protocol` is used per experiment;
- `hto_enabled=true` requires `meta_id`, `pool_id`, and `hashing_assignment`;
- `hto_enabled=false` requires `pool_id=NA` and a populated `sample_id`;
- `flex` rows require `probe_barcode` values;
- `universal` rows leave `probe_barcode` blank;
- each HTO assignment maps to one sample within a `(meta_id,pool_id)`;
- every HTO assignment must match a `name` in the experiment hashing reference;
- identifiers cannot contain the reserved composite separator `__`;
- identifiers may be numeric, such as `5607`.

Use `--check-paths` to validate referenced files and hashing-reference labels.

## Supported library modes

### Universal + HTO

One Meta FASTQ set produces one HTO pool. HADGE assigns final samples.

```text
Meta1 FASTQs → Universal RNA/ADT → QC → HTO preprocessing → HADGE
           → pool MuData → consensus/split → sample MuData
```

### Universal without HTO

Each sample has its own FASTQ set. `meta_id` and `pool_id` are
represented as `NA`; HADGE and `split_mudata` are skipped.

```text
Sample FASTQs → RNA/ADT → QC → sample MuData
```

### Flex + HTO

`probe_barcode` combines the Flex wells into one Pool-level Cell Ranger output.
The Pool contains the HTO data for all expected samples. HADGE is authoritative
for final sample assignment.

```text
Meta FASTQs + Flex probe barcodes
    → one Meta-level cellranger multi run
    → per-Pool raw outputs
    → QC
    → HADGE
    → sample-level MuData
```

### Flex without HTO

Cell Ranger probe-barcode processing produces per-sample outputs directly.
There is no `Pool_ID`, HADGE run, or `split_mudata` step.

## Workflow sequence

### 1. `nf-core/scrnaseq`

The input FASTQ directories are grouped by `Meta_ID`; `gex_fastqs` and
`ab_fastqs` point to directories, not individual FASTQ files. The antibody
FASTQs are named conceptually `<Meta_ID>_ab_fastqs` and contain both ADT and HTO reads when both
libraries were sequenced.

Run `workflows/prep_scrnaseq.sh` first to discover the R1/R2 pairs under the
Meta-level GEX and antibody directories. With an experiment config, it writes
all experiment-specific nf-core inputs:

```text
<output_root>/scrnaseq_samplesheet.csv
<output_root>/cellranger_multi_barcodes.csv   # Flex only
<output_root>/params_scrnaseq.json
<output_root>/prep_scrnaseq/multiqc/
```

For example:

```bash
./workflows/prep_scrnaseq.sh \
  --config /path/to/Demo_Experiment_001/experiment_config.yaml
```

The script is generator-only and does not launch the nf-core workflow.
`workflows/nf_scrnaseq.sh` can consume the generated files directly from the
same config:

```bash
./workflows/nf_scrnaseq.sh \
  --config /path/to/Demo_Experiment_001/experiment_config.yaml \
  --nextflow-config /path/to/docker_host.example.config
```

With `--config`, the launcher derives the samplesheet, Flex barcode sheet,
params JSON, `<output_root>/scrnaseq` output directory, nf-core revision, and
execution profile. Explicit launcher options remain available as testing
overrides. `--nextflow-config` remains a separate host-specific Nextflow
configuration and is not part of the experiment YAML.

`nf-core/scrnaseq` processes GEX and optional ADT. It does not receive the HTO
hashing reference. The ADT feature reference is supplied through the normal
Cell Ranger feature-reference parameter.

The `nf-core/scrnaseq` 4.2.0 conversion issue can drop non-GEX features from
the final H5AD. The downstream MuData module therefore reconstructs ADT from
the Cell Ranger Matrix Market output and validates the final modalities.

### 2. HTO preprocessing

`workflows/hto_preprocessing.sh` is protocol-aware. It uses the experiment
manifest and YAML configuration to select the appropriate Cell Ranger launch:

- Universal HTO runs use antibody-only `cellranger count`.
- Flex HTO runs use one native `cellranger multi` launch per `Meta_ID`.

The normal Flex GEX + ADT `nf-core/scrnaseq` run remains unchanged and
continues to use the ADT feature reference. The HTO-only feature reference is
used only by the standalone HTO preprocessing launch.

Universal has one physical HTO pool per Meta FASTQ set and writes:

```text
<output_root>/hto/
├── <Meta_ID>__<Pool_ID>/                         # Universal
│   └── outs/raw_feature_bc_matrix/
└── multiqc/
```

Flex runs one Meta-level Multi analysis and Cell Ranger separates the result
into per-pool outputs according to the Flex probe/sample barcodes:

```text
<output_root>/hto/
├── <Meta_ID>/                                    # Flex
│   └── outs/per_sample_outs/
│       └── <Pool_ID>/
│           └── sample_raw_feature_bc_matrix/
├── .<Meta_ID>.multi.csv                          # Flex native config
└── multiqc/
```

The Flex native configuration is generated from the same manifest and barcode
information used by `prep_scrnaseq`. It contains the configured genome index,
Flex probe set, HTO-only feature reference, GEX and antibody FASTQ directories,
the actual FASTQ sample IDs discovered from the filenames, and one `[samples]`
entry per `Pool_ID` with its Flex `probe_barcode_ids`. Synthetic labels such as
`flex_gex` and `flex_ab` are not used as FASTQ sample IDs.

```bash
./workflows/hto_preprocessing.sh \
  --config /path/to/Demo_Experiment_001/experiment_config.yaml
```

In config-first mode, the manifest, protocol, experiment-level hashing
reference, Flex genome index, Flex probe set, and output root are resolved from
the YAML. HTO output is written under the protocol-specific paths above.

The HTO matrix supplied to HADGE preparation and MuData generation is always
the raw Cell Ranger matrix, not the filtered matrix. Flex per-pool raw matrices
may contain both Gene Expression and Antibody Capture rows; downstream
preparation selects the Antibody Capture HTO rows and writes the HTO-only HADGE
archive. The filtered feature matrix is not used as the HTO source.

Cell Ranger sample selectors are derived from the actual FASTQ filenames;
workflow identifiers such as `<Meta_ID>__<Pool_ID>` are used only for output
organization and are not assumed to be FASTQ sample names. Use
`--output-dir`, `--manifest`, `--hashing-reference`, `--genome-index`,
`--gex-frna-probe-set`, or `--cellranger-multi-barcodes` only as explicit
manual/testing overrides. Production runs should provide these values through
the experiment YAML, for example:

```yaml
experiment:
  manifest: manifests/experiment_manifest.csv
  output_root: /path/to/Demo_Experiment_001
  protocol: flex

references:
  genome_index: /references/refdata-gex-GRCh38-2024-A
  gex_frna_probe_set: /references/Chromium_Human_Transcriptome_Probe_Set.csv
  hashing_reference: /references/hashing_reference.csv
```

### 3. `nf-core/scdownstream`

`workflows/prep_scdownstream.sh` discovers per-sample filtered/raw H5AD pairs
and writes the exact six-column scdownstream samplesheet plus an
experiment-specific params JSON.

```bash
./workflows/prep_scdownstream.sh \
  --config /path/to/Demo_Experiment_001/experiment_config.yaml
```

Config-first preparation writes:

```text
<output_root>/scdownstream_samplesheet.csv
<output_root>/params_scdownstream.json
<output_root>/prep_scdownstream/multiqc/
```

The scrnaseq output directory defaults to `<output_root>/scrnaseq`; use
`--scrnaseq-outdir` when testing with a different scrnaseq output location.

It writes one `<Meta_ID>__<Pool_ID>` row for each HTO-enabled pool and one
`<Sample_ID>` row for each non-HTO sample.

The default uses:

```text
doublet_detection=solo,doubletdetection,scdblfinder
```

The nf-core report is under:

```text
<output_root>/scdownstream/11_multiqc/
```

Launch scdownstream from the same configuration:

```bash
./workflows/nf_scdownstream.sh \
  --config /path/to/Demo_Experiment_001/experiment_config.yaml \
  --nextflow-config /path/to/docker_host.example.config
```

This derives the samplesheet, params JSON, `<output_root>/scdownstream`
output directory, workflow revision, and execution profile. Explicit
`--input`, `--outdir`, `--params-file`, `--doublet-detection`, `--revision`,
and `--profile` options remain available as testing overrides.

### 4. HADGE

`workflows/prep_hadge.sh` uses the finalized QC cell set to subset RNA and HTO
inputs before creating `rna.tar.gz`, `hto.tar.gz`, and the HADGE samplesheet.
RNA contains only Gene Expression features. HTO contains only HTO features.

Use the experiment configuration with the workflow output roots:

```bash
./workflows/prep_hadge.sh \
  --config /path/to/Demo_Experiment_001/experiment_config.yaml
```

The configuration supplies `experiment.manifest`,
`references.hashing_reference`, and `experiment.output_root`. In config-first
mode, the omitted paths default to `<output_root>/scrnaseq`,
`<output_root>/scdownstream`, `<output_root>`, and
`<output_root>/hadge/prep_hadge`, respectively. Explicit
`--scrnaseq-outdir`, `--scdownstream-outdir`, `--experiment-root`,
`--output-dir`, `--experiment-manifest`, and `--hashing-reference` values
remain available as testing overrides.

The output is organized by Meta and Pool:

```text
<output_root>/hadge/prep_hadge/
├── <Meta_ID>/<Pool_ID>/
│   ├── rna.tar.gz
│   ├── hto.tar.gz
│   └── hadge_samplesheet.csv
├── hadge_samplesheet.csv
└── multiqc/
```

Native HADGE output is kept under:

```text
<output_root>/hadge/
```

Launch nf-core/HADGE from the same configuration after preparation:

```bash
./workflows/nf_hadge.sh \
  --config /path/to/Demo_Experiment_001/experiment_config.yaml \
  --nextflow-config /path/to/docker_host.example.config
```

Config-first mode derives the prepared HADGE samplesheet at
`<output_root>/hadge/prep_hadge/hadge_samplesheet.csv`, the nf-core output
directory at `<output_root>/hadge`, an experiment-specific
`<output_root>/params_hadge.json`, `workflows.hadge.revision`, and
`execution.profile`. Explicit `--input`, `--outdir`, `--params-file`,
`--revision`, and `--profile` values override the corresponding derived
values. If all manifest rows have `hto_enabled=FALSE`, the launcher reports
that no HTO samples are present and exits successfully without launching
nf-core/HADGE.

### 5. `mudata_generation`

`workflows/mudata_generation.sh` combines finalized RNA, the uncorrected RNA
matrix, the SoupX corrected RNA layer, ADT, optional HTO, and optional HADGE
observations. It requires complete coverage of the finalized RNA cells and
subsets extra ADT/HTO barcodes while reporting the extra counts.

For HTO-enabled workflows, its input manifest has one row per
`<Meta_ID>__<Pool_ID>` pool and produces the pool H5MU before splitting. For
non-HTO workflows, its input rows remain biological Sample_IDs.

For HTO-enabled groups it creates pool objects:

```text
<output_root>/processed_objects/<Meta_ID>__<Pool_ID>.h5mu
```

For no-HTO groups it creates sample objects directly:

```text
<output_root>/processed_objects/<Sample_ID>.h5mu
```

Use config-first mode after scrnaseq, scdownstream, HTO preprocessing, and
HADGE have completed:

```bash
./workflows/mudata_generation.sh \
  --config /path/to/Demo_Experiment_001/experiment_config.yaml \
  --container hypercite/mudata-generation:1.1.3
```

The wrapper derives the completed output locations from `experiment.output_root`
and generates:

```text
<output_root>/mudata_generation_manifest.csv
<output_root>/processed_objects/
└── mudata_generation/multiqc/
```

The generated manifest links each pool- or sample-level finalized H5AD to its
SoupX H5AD, ADT Matrix Market directory, optional raw HTO Matrix Market
directory, and optional HADGE assignment CSV. A complete custom MuData
manifest can be supplied with `--manifest`; `--output-dir` and
`--experiment-manifest` remain explicit testing overrides.

### 6. `split_mudata`

`workflows/split_mudata.sh` reads the experiment configuration and derives the
experiment manifest and hashing reference. It discovers pool H5MU files, 
calculates HADGE consensus, updates each pool object with consensus metadata, 
and writes:

```text
<output_root>/processed_objects/Samples/<Sample_ID>.h5mu
<output_root>/processed_objects/Samples/<Meta_ID>__<Pool_ID>_unassigned.h5mu
```

The split report is written to
`<output_root>/processed_objects/split_mudata/multiqc/`.

Consensus uses the maximum-agreement label among the available HADGE methods.
Ties are `unresolved`; one available method is accepted. The current valid
methods are discovered dynamically, with `hadge_bff_raw` and
`hadge_bff_cluster` excluded as intermediate outputs and only
`hadge_bff_consensuscall` retained from BFF.

`negative`, `doublet`, and `unresolved` cells are combined in the pool-specific
`<Meta_ID>__<Pool_ID>_unassigned.h5mu`. Unexpected positive HTO labels are
assigned to the `unexpectedHTO` category, included in the pool-specific
unassigned object, and flagged as a
warning in MultiQC. Expected samples with zero assigned cells are not written;
they are marked `FAIL` and cause a nonzero exit status after the batch finishes.

### 7. Global cell identifiers

All final cell identifiers use `__` as a reserved separator:

```text
<experiment_id>__<meta_id>__<pool_id>__<sample_or_category>__<original_barcode>
```

Examples:

```text
Demo_Experiment_001__Meta1__Pool1__Sample1__AAGAGAGAATGA-1
Demo_Experiment_001__Meta1__Pool1__negative__AAGAGAGAATGA-2
Demo_Experiment_001__NA__NA__Sample4__AAGAGAGAATGA-3
```

The global cell ID is applied consistently to the top-level MuData object and
all modalities. Pool-level H5MU objects use `pool` as the sample component;
`split_mudata` replaces it with the assigned sample or unassigned category.
`original_cell_id`, `original_barcode`, `experiment_id`, `meta_id`, `pool_id`,
and `sample_id` remain explicit observation metadata.

### 8. `h5mu_to_seurat`

`workflows/h5mu_to_seurat.sh` is config-first. It derives
`<output_root>/processed_objects` from `experiment_config.yaml`, converts H5MU
files directly in that directory, and also converts H5MU files below
`processed_objects/Samples/` in the same run. Every modality and layer is
converted to Seurat assays/layers. It continues after per-sample errors, flags
failed samples in its MultiQC report, and returns a failure status if any
sample failed.

Run it with:

```bash
./workflows/h5mu_to_seurat.sh \
    --config /path/to/experiment_config.yaml \
    --overwrite
```

The report is written to `<output_root>/h5mu_to_seurat/multiqc/`. Explicit
`--input-dir` and `--report-dir` options remain available for testing or legacy
runs; `--input-dir` overrides the directory derived from the configuration.

Each input H5MU produces a Seurat file alongside it:

`<input_stem>.seurat.rds`

Shell preparation modules use `bin/run_multiqc.sh`. The Python conversion
modules run MultiQC from their containers. The runner uses a host
`multiqc` executable when available and otherwise runs the official
`multiqc/multiqc:v1.35` container, so no custom MultiQC Dockerfile is required.

Use the official MultiQC image when a container is needed:

```bash
export MULTIQC_IMAGE=multiqc/multiqc:v1.35
export MULTIQC_FORCE_CONTAINER=1
```

## Containers

Build the custom images locally from this repository, in the following order:

```bash
docker build -f containers/Dockerfile.h5ad_to_rds \
  -t hypercite/h5ad-to-rds:scrnaseq-4.2.0 .

docker build -f containers/Dockerfile.mudata_generation \
  -t hypercite/mudata-generation:1.1.3 .

docker build -f containers/Dockerfile.h5mu_to_seurat \
  -t hypercite/h5mu-to-seurat:1.0.2 .

docker build -f containers/Dockerfile.split_mudata \
  -t hypercite/split-mudata:1.1.0 .

# Optional Scanpy utility image (not required by the workflow wrappers).
docker build -f containers/Dockerfile.scanpy \
  -t hypercite/scanpy:1.10.2 .
```

The `--container` options can point to equivalent images on another registry.
The example HTO reference contains synthetic barcode sequences for format
demonstration only; use a validated reference for real libraries.

## Validation

Before sharing changes, run:

```bash
for script in workflows/*.sh extras/h5ad_to_rds/h5ad_to_rds.sh; do
  bash -n "$script"
done

python3 -m py_compile bin/*.py
git diff --check
```
