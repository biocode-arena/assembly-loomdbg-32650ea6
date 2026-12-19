#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <manifest.tsv> <out.fa> <threads>" >&2
    exit 1
fi

MANIFEST="$1"
OUT_FA="$2"
THREADS="$3"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN="$SCRIPT_DIR/bin/loomdbg"

if [ ! -x "$BIN" ]; then
    "$SCRIPT_DIR/build.sh"
fi

OUT_DIR="$(dirname "$OUT_FA")"
if [ -n "$OUT_DIR" ] && [ "$OUT_DIR" != "." ]; then
    mkdir -p "$OUT_DIR"
fi

exec "$BIN" "$MANIFEST" "$OUT_FA" "$THREADS"
