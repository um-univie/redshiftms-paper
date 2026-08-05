#!/usr/bin/env bash
# Converts data/raw/*.raw to data/mgf/*.mgf using ThermoRawFileParser, matching
# the tool version (1.4.5) and default parameters cited in the publication's
# Experimental Section. Files already converted are skipped so this script is
# safe to re-run.
#
# Usage: ./convert_raw_to_mgf.sh [env_name]
# env_name defaults to "ms_cluster_eval" (the env created by setup.sh).
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
RAW_DIR="$SCRIPT_DIR/raw"
MGF_DIR="$SCRIPT_DIR/mgf"
ENV_NAME="${1:-ms_cluster_eval}"

export MAMBA_ROOT_PREFIX="$REPO_DIR/.micromamba"
MAMBA_EXE="$REPO_DIR/.bin/micromamba"
if ! [[ -x "$MAMBA_EXE" ]]; then
    if command -v micromamba >/dev/null 2>&1; then
        MAMBA_EXE="$(command -v micromamba)"
    else
        echo "ERROR: micromamba not found. Run setup.sh first." >&2
        exit 1
    fi
fi

mkdir -p "$MGF_DIR"

shopt -s nullglob
raw_files=("$RAW_DIR"/*.raw)
if [[ ${#raw_files[@]} -eq 0 ]]; then
    echo "ERROR: no .raw files in $RAW_DIR. Run download_data.sh first." >&2
    exit 1
fi

echo "== converting ${#raw_files[@]} raw file(s) to MGF via ThermoRawFileParser =="
for f in "${raw_files[@]}"; do
    base="$(basename "$f" .raw)"
    dest="$MGF_DIR/${base}.mgf"
    if [[ -f "$dest" ]]; then
        echo "skip (already converted): ${base}.mgf"
        continue
    fi
    echo "converting: ${base}.raw"
    "$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" \
        thermorawfileparser -i="$f" -o="$MGF_DIR" -f=0
done

echo "== done. mgf files in $MGF_DIR =="
du -sh "$MGF_DIR"
