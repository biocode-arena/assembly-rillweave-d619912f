#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
if [[ $# != 3 ]]; then
    echo "usage: $0 manifest.tsv out.fa threads" >&2
    exit 2
fi
if [[ ! -x "$here/weave" ]]; then "$here/build.sh"; fi
export OMP_NUM_THREADS="$3"
export OPENBLAS_NUM_THREADS=1
exec "$here/weave" "$1" "$2" "$3" "$here/unpack.py"
