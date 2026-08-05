#!/usr/bin/env bash
# Creates a virtual environment and installs the figure scripts' dependencies.
# Idempotent: rerunning reuses an existing .venv.
set -euo pipefail

cd "$(dirname "$0")"

PYTHON=${PYTHON:-python3}

if ! "$PYTHON" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 10) else 1)'; then
    echo "Python 3.10 or newer is required; $($PYTHON --version) found." >&2
    echo "Set PYTHON=/path/to/python3.10 (or newer) and rerun." >&2
    exit 1
fi

if [ ! -d .venv ]; then
    echo "Creating .venv with $($PYTHON --version)"
    "$PYTHON" -m venv .venv
fi

./.venv/bin/pip install --quiet --upgrade pip
./.venv/bin/pip install --quiet -r requirements.txt

echo
echo "Done. Activate with:  source .venv/bin/activate"
echo "Then verify with:     make figures-selftest"
