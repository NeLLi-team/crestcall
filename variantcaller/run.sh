#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -lt 3 ]; then
    echo "Usage: $0 <reads.bam> <ref.fa> <out.vcf> [threads]" >&2
    exit 2
fi

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ ! -x "$DIR/bin/crestcall" ]; then
    bash "$DIR/build.sh"
fi
THREADS="${4:-1}"
exec "$DIR/bin/crestcall" "$1" "$2" "$3" "$THREADS"
