#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CXX_BIN="${CXX:-g++}"
mkdir -p "$SCRIPT_DIR/bin"

"$CXX_BIN" -std=c++17 -O3 -pthread -DNDEBUG \
    -Wall -Wextra -Wno-unused-result \
    "$SCRIPT_DIR/src/main.cpp" \
    -o "$SCRIPT_DIR/bin/loomdbg"
