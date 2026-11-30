#!/usr/bin/env bash
set -euo pipefail

die() { echo "ERROR: $*" >&2; exit 2; }
CONFIG=''; IMAGE='quay.io/nf-core/cellranger:10.0.0'; CORES=12; MEM=72; OVERWRITE=false; RECOVER_ROOT=''
while [[ $# -gt 0 ]]; do
  case "$1" in
    --config) CONFIG=$2; shift 2;;
    --cellranger-image) IMAGE=$2; shift 2;;
    --localcores) CORES=$2; shift 2;;
    --localmem) MEM=$2; shift 2;;
    --overwrite) OVERWRITE=true; shift;;
    --recover-existing-root) RECOVER_ROOT=$2; shift 2;;
    -h|--help) echo 'hla_preprocessing.sh --config CONFIG [--cellranger-image IMAGE] [--overwrite] [--recover-existing-root DIR]'; exit 0;;
    *) die "unknown argument: $1";;
  esac
done
[[ -f "$CONFIG" ]] || die "--config must name an existing file"
command -v python3 >/dev/null || die 'python3 executable was not found'
command -v docker >/dev/null || die 'docker executable was not found'
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)
RESOLVER="$ROOT/bin/resolve_experiment_config.py"
MANIFEST=$(python3 "$RESOLVER" --config "$CONFIG" --field manifest)
PROTOCOL=$(python3 "$RESOLVER" --config "$CONFIG" --field protocol)
[[ "$PROTOCOL" == flex ]] || { echo "Skipping HLA: protocol=$PROTOCOL"; exit 0; }
OUT=$(python3 "$RESOLVER" --config "$CONFIG" --field output_root)
GENOME=$(python3 "$RESOLVER" --config "$CONFIG" --field hla_genome_index) || die 'references.hla_genome_index is required'
PROBES=$(python3 "$RESOLVER" --config "$CONFIG" --field hla_probe_set) || die 'references.hla_probe_set is required'
ANNOTATION=$(python3 "$RESOLVER" --config "$CONFIG" --field hla_probe_annotation) || die 'references.hla_probe_annotation is required'
BARCODES="$OUT/cellranger_multi_barcodes.csv"; HLAROOT="$OUT/hla"; mkdir -p "$HLAROOT"
ln -sfn "$ANNOTATION" "$HLAROOT/hla_probe_annotation.tsv"
GEX_FASTQ_DIR=$(python3 - "$MANIFEST" <<'PY'
import csv, sys
from pathlib import Path
with Path(sys.argv[1]).open(newline='', encoding='utf-8') as handle:
    for row in csv.DictReader(handle):
        if (row.get('hla') or '').strip().lower() == 'true':
            path = Path(row['gex_fastqs']).expanduser().resolve(strict=True)
            print(path)
            break
    else:
        raise SystemExit('no hla=true rows found')
PY
)
if [[ -n "$RECOVER_ROOT" ]]; then
python3 - "$MANIFEST" "$BARCODES" "$HLAROOT" "$RECOVER_ROOT" <<'PY'
import csv, sys
from pathlib import Path
manifest, barcodes, hla_root, legacy_root = map(Path, sys.argv[1:])
rows = list(csv.DictReader(manifest.open(newline='', encoding='utf-8')))
metas = sorted({r['meta_id'].strip() for r in rows if (r.get('hla') or '').strip().lower() == 'true'})
if not metas:
    raise SystemExit('no hla=true rows found')
for meta in metas:
    source = legacy_root / meta
    target = hla_root / meta
    if not source.is_dir():
        raise SystemExit(f'legacy Cell Ranger output does not exist: {source}')
    if target.exists() or target.is_symlink():
        if target.is_symlink() and target.resolve() == source.resolve():
            pass
        else:
            raise SystemExit(f'recovery target already exists and is not the expected symlink: {target}')
    else:
        target.symlink_to(Path('..') / source.name, target_is_directory=True)
    for row in rows:
        if row['meta_id'].strip() != meta or (row.get('hla') or '').strip().lower() != 'true':
            continue
        technical = row['pool_id'].strip() if row['pool_id'].strip().upper() != 'NA' else row['sample_id'].strip()
        candidates = [
            target / 'outs' / 'per_sample_outs' / technical / 'sample_raw_probe_bc_matrix.h5',
            target / 'outs' / 'per_sample_outs' / technical / 'raw_probe_bc_matrix.h5',
        ]
        if not any(p.is_file() for p in candidates):
            raise SystemExit('missing HLA probe matrix: ' + ' or '.join(map(str, candidates)))
with (hla_root / 'hla_manifest.csv').open('w', newline='', encoding='utf-8') as handle:
    writer = csv.writer(handle)
    writer.writerow(['sample', 'hla_matrix'])
    for row in rows:
        if (row.get('hla') or '').strip().lower() != 'true':
            continue
        technical = row['pool_id'].strip() if row['pool_id'].strip().upper() != 'NA' else row['sample_id'].strip()
        target = hla_root / row['meta_id'].strip() / 'outs' / 'per_sample_outs' / technical
        candidates = [target / 'sample_raw_probe_bc_matrix.h5', target / 'raw_probe_bc_matrix.h5']
        matrix = next(p for p in candidates if p.is_file())
        writer.writerow([row['sample_id'], matrix.resolve()])
PY
exit 0
fi

python3 - "$MANIFEST" "$BARCODES" "$HLAROOT" <<'PY'
import csv,sys
from pathlib import Path
m,b,o=map(Path,sys.argv[1:]); rows=list(csv.DictReader(m.open(newline='',encoding='utf-8')))
groups={}
for r in rows:
    if (r.get('hla') or '').lower()!='true': continue
    groups.setdefault(r['meta_id'],r)
for meta,r in groups.items():
    p=o/f'.{meta}.hla.csv'
    def ids(d):
        import re
        values = set()
        for x in Path(d).glob('*.gz'):
            if '_R1_' not in x.name and '_R2_' not in x.name:
                continue
            value = x.name.split('_R1_')[0].split('_R2_')[0]
            value = re.sub(r'_S[0-9]+_L[0-9]+$', '', value)
            value = re.sub(r'_S[0-9]+$', '', value)
            if value:
                values.add(value)
        return sorted(values)
    with p.open('w') as h:
        h.write('[gene-expression]\nreference,/references/hla_genome\nprobe-set,/references/hla_probe_set.csv\ncreate-bam,false\n\n[libraries]\nfastq_id,fastqs,feature_types\n')
        for x in ids(r['gex_fastqs']): h.write(f'{x},{r["gex_fastqs"]},Gene Expression\n')
        h.write('\n[samples]\nsample_id,probe_barcode_ids\n')
        if b.is_file():
            for x in csv.DictReader(b.open(newline='')):
                if x.get('sample')==meta: h.write(f"{x['multiplexed_sample_id']},{x['probe_barcode_ids']}\n")
PY
for CFG in "$HLAROOT"/.*.hla.csv; do
  [[ -f "$CFG" ]] || continue; ID=$(basename "$CFG" .hla.csv | sed 's/^\.//'); DEST="$HLAROOT/$ID"
  [[ ! -e "$DEST" || "$OVERWRITE" == true ]] || die "output exists: $DEST"
  [[ "$OVERWRITE" != true ]] || rm -rf "$DEST"
  docker run --rm --security-opt seccomp=unconfined --user "$(id -u):$(id -g)" \
    --volume "$GENOME:/references/hla_genome:ro" --volume "$PROBES:/references/hla_probe_set.csv:ro" \
    --volume "$GEX_FASTQ_DIR:$GEX_FASTQ_DIR:ro" \
    --volume "$OUT:/output:rw" --workdir /output/hla --entrypoint cellranger "$IMAGE" multi \
    --id "$ID" --csv "/output/hla/$(basename "$CFG")" --localcores "$CORES" --localmem "$MEM"
done
python3 - "$MANIFEST" "$HLAROOT" <<'PY'
import csv,sys
from pathlib import Path
m,o=map(Path,sys.argv[1:]); rows=list(csv.DictReader(m.open(newline='',encoding='utf-8')))
with (o/'hla_manifest.csv').open('w',newline='') as h:
    w=csv.writer(h); w.writerow(['sample','hla_matrix'])
    for r in rows:
        if (r.get('hla') or '').lower()!='true': continue
        technical=r['pool_id'] if r['pool_id'].upper()!='NA' else r['sample_id']
        candidates = [
            o/r['meta_id']/'outs'/'per_sample_outs'/technical/'sample_raw_probe_bc_matrix.h5',
            o/r['meta_id']/'outs'/'per_sample_outs'/technical/'raw_probe_bc_matrix.h5',
        ]
        p = next((candidate for candidate in candidates if candidate.is_file()), None)
        if p is None: raise SystemExit('missing HLA matrix: ' + ' or '.join(map(str, candidates)))
        w.writerow([r['sample_id'],str(p.resolve())])
PY
