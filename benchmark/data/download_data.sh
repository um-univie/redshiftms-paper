#!/usr/bin/env bash
# Downloads the PXD021518 raw-acquisition files listed in file_list.txt from
# the PRIDE FTP archive (https mirror). Files already present are skipped so
# this script is safe to re-run after a partial/interrupted download.
#
# Usage:
#   ./download_data.sh [N]
#
# N (optional): only download the first N files, for a quick smoke test
# instead of the full 32-file/~30GB set.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE_URL="https://ftp.pride.ebi.ac.uk/pride/data/archive/2021/02/PXD021518"
RAW_DIR="$SCRIPT_DIR/raw"
LIST="$SCRIPT_DIR/file_list.txt"

N="${1:-}"

mkdir -p "$RAW_DIR"

mapfile -t FILES < <(grep -v '^#' "$LIST" | grep -v '^\s*$')
if [[ -n "$N" ]]; then
    FILES=("${FILES[@]:0:$N}")
fi

echo "== downloading ${#FILES[@]} raw file(s) from PXD021518 into $RAW_DIR =="
for base in "${FILES[@]}"; do
    dest="$RAW_DIR/${base}.raw"
    if [[ -f "$dest" ]]; then
        echo "skip (already present): ${base}.raw"
        continue
    fi
    echo "fetching: ${base}.raw"
    curl -fL --retry 5 --retry-delay 5 -o "$dest.part" "$BASE_URL/${base}.raw"
    mv "$dest.part" "$dest"
done

echo "== done. raw files in $RAW_DIR =="
du -sh "$RAW_DIR"
