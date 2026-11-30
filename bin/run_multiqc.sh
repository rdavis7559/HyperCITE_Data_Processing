#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'USAGE'
Usage:
  run_multiqc.sh \
    --input-dir <directory> \
    --config <multiqc_config.yml> \
    --outdir <directory> \
    --filename <filename> \
    --title <title>

The runner uses a host multiqc executable when available. Otherwise it runs
the official MultiQC container. Set MULTIQC_FORCE_CONTAINER=1 to always use
the container, MULTIQC_IMAGE to use a private mirror, and MULTIQC_USE_SUDO=1
when Docker requires sudo.
USAGE
}

die() { echo "ERROR: $*" >&2; exit 2; }

input_dir=''
config=''
outdir=''
filename=''
title=''

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input-dir) [[ $# -ge 2 ]] || die "$1 requires a value"; input_dir=$2; shift 2 ;;
        --config) [[ $# -ge 2 ]] || die "$1 requires a value"; config=$2; shift 2 ;;
        --outdir) [[ $# -ge 2 ]] || die "$1 requires a value"; outdir=$2; shift 2 ;;
        --filename) [[ $# -ge 2 ]] || die "$1 requires a value"; filename=$2; shift 2 ;;
        --title) [[ $# -ge 2 ]] || die "$1 requires a value"; title=$2; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) die "unknown argument: $1" ;;
    esac
done

[[ -d "$input_dir" ]] || die "input directory does not exist: $input_dir"
[[ -f "$config" ]] || die "MultiQC config does not exist: $config"
[[ -d "$outdir" ]] || die "MultiQC output directory does not exist: $outdir"
[[ -n "$filename" ]] || die "--filename is required"
[[ -n "$title" ]] || die "--title is required"

args=("$input_dir" --config "$config" --outdir "$outdir" --filename "$filename" --title "$title" --no-ansi --force)
if [[ "${MULTIQC_FORCE_CONTAINER:-0}" != "1" ]] && command -v multiqc >/dev/null 2>&1; then
    exec multiqc "${args[@]}"
fi

multiqc_image=${MULTIQC_IMAGE:-multiqc/multiqc:v1.35}
if [[ "${MULTIQC_USE_SUDO:-0}" == "1" ]]; then
    docker_cmd=(sudo docker)
else
    docker_cmd=(docker)
fi
command -v "${docker_cmd[0]}" >/dev/null 2>&1 || die "neither host multiqc nor ${docker_cmd[*]} is available"

input_dir=$(cd "$input_dir" && pwd -P)
config=$(cd "$(dirname "$config")" && pwd -P)/$(basename "$config")
outdir=$(cd "$outdir" && pwd -P)

exec "${docker_cmd[@]}" run --rm \
    --security-opt seccomp=unconfined \
    --user "$(id -u):$(id -g)" \
    --volume "$input_dir:/data/input:ro" \
    --volume "$outdir:/data/output:rw" \
    --volume "$config:/data/config/multiqc_config.yml:ro" \
    --workdir /data/output \
    "$multiqc_image" \
    multiqc /data/input \
    --config /data/config/multiqc_config.yml \
    --outdir /data/output \
    --filename "$filename" \
    --title "$title" \
    --no-ansi \
    --force
