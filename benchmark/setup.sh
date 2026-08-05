#!/usr/bin/env bash
# Bootstraps everything needed to run the falcon / redshift-ms /
# Incremental_Clustering comparison on a fresh machine: no assumptions about
# pre-existing conda, rust, or sibling checkouts -- everything is installed
# under this repo (vendor/, .micromamba/, .bin/, .cargo/, .rustup/) so the
# whole tree stays portable and self-contained.
#
# Usage:
#   ./setup.sh [env_name] [--recreate] [--skip-rust] [--skip-redshift]
#
# env_name defaults to "ms_cluster_eval".
set -euo pipefail

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VENDOR_DIR="$REPO_DIR/vendor"
# RedshiftMS's Cargo.toml depends on its sibling via the literal relative
# path "../oxidems_lib" -- the OxideMS checkout must be cloned under exactly
# this directory name for the build to resolve.
OXIDEMS_DIR="$VENDOR_DIR/oxidems_lib"
REDSHIFT_DIR="$VENDOR_DIR/redshiftms"
IC_DIR="$VENDOR_DIR/Incremental_Clustering"
IC_TAG="v1.0.0"

ENV_NAME="ms_cluster_eval"
RECREATE=0
SKIP_RUST=0
SKIP_REDSHIFT=0
for arg in "$@"; do
    case "$arg" in
        --recreate) RECREATE=1 ;;
        --skip-rust) SKIP_RUST=1 ;;
        --skip-redshift) SKIP_REDSHIFT=1 ;;
        --*) echo "Unknown flag: $arg" >&2; exit 1 ;;
        *) ENV_NAME="$arg" ;;
    esac
done

echo "== paths =="
echo "REPO_DIR:      $REPO_DIR"
echo "OXIDEMS_DIR:   $OXIDEMS_DIR"
echo "REDSHIFT_DIR:  $REDSHIFT_DIR"
echo "IC_DIR:        $IC_DIR"
echo "ENV_NAME:      $ENV_NAME"
echo

mkdir -p "$VENDOR_DIR"

# ---------------------------------------------------------------------------
# 1. micromamba, installed locally under REPO_DIR (not $HOME)
# ---------------------------------------------------------------------------
export MAMBA_ROOT_PREFIX="$REPO_DIR/.micromamba"
MICROMAMBA_LOCAL_BIN="$REPO_DIR/.bin"
MAMBA_EXE="$MICROMAMBA_LOCAL_BIN/micromamba"

if command -v micromamba >/dev/null 2>&1; then
    MAMBA_EXE="$(command -v micromamba)"
    echo "== using micromamba already on PATH: $MAMBA_EXE =="
elif [[ -x "$MAMBA_EXE" ]]; then
    echo "== using previously bootstrapped micromamba: $MAMBA_EXE =="
else
    echo "== bootstrapping micromamba into $MICROMAMBA_LOCAL_BIN =="
    mkdir -p "$MICROMAMBA_LOCAL_BIN"
    platform="linux-64"
    case "$(uname -s)-$(uname -m)" in
        Darwin-arm64) platform="osx-arm64" ;;
        Darwin-x86_64) platform="osx-64" ;;
        Linux-aarch64|Linux-arm64) platform="linux-aarch64" ;;
    esac
    curl -Ls "https://micro.mamba.pm/api/micromamba/${platform}/latest" \
        | tar -xj -C "$MICROMAMBA_LOCAL_BIN" --strip-components=1 bin/micromamba
    chmod +x "$MAMBA_EXE"
fi
mkdir -p "$MAMBA_ROOT_PREFIX"
echo "MAMBA_ROOT_PREFIX: $MAMBA_ROOT_PREFIX"
echo

# ---------------------------------------------------------------------------
# 2. rust toolchain, installed locally under REPO_DIR (not $HOME)
# ---------------------------------------------------------------------------
if [[ "$SKIP_REDSHIFT" -eq 1 ]]; then
    SKIP_RUST=1
fi

if [[ "$SKIP_RUST" -eq 0 ]]; then
    if command -v cargo >/dev/null 2>&1; then
        CARGO_BIN="$(command -v cargo)"
        echo "== using cargo already on PATH: $CARGO_BIN =="
    else
        export RUSTUP_HOME="$REPO_DIR/.rustup"
        export CARGO_HOME="$REPO_DIR/.cargo"
        if [[ ! -x "$CARGO_HOME/bin/cargo" ]]; then
            echo "== bootstrapping rust (stable) into $CARGO_HOME =="
            curl -Ls https://sh.rustup.rs | sh -s -- -y --default-toolchain stable --no-modify-path
        else
            echo "== using previously bootstrapped cargo: $CARGO_HOME/bin/cargo =="
        fi
        export PATH="$CARGO_HOME/bin:$PATH"
        CARGO_BIN="$CARGO_HOME/bin/cargo"
    fi
    echo "rustc: $("$(dirname "$CARGO_BIN")/rustc" --version)"
    echo
fi

# ---------------------------------------------------------------------------
# 3. clone the three tools under test into vendor/
# ---------------------------------------------------------------------------
if [[ "$SKIP_REDSHIFT" -eq 0 ]]; then
    if [[ ! -d "$OXIDEMS_DIR" ]]; then
        echo "== cloning OxideMS into $OXIDEMS_DIR =="
        git clone https://github.com/um-univie/OxideMS.git "$OXIDEMS_DIR"
    else
        echo "== $OXIDEMS_DIR already present, skipping clone =="
    fi
    if [[ ! -d "$REDSHIFT_DIR" ]]; then
        echo "== cloning RedshiftMS into $REDSHIFT_DIR =="
        git clone https://github.com/um-univie/RedshiftMS.git "$REDSHIFT_DIR"
    else
        echo "== $REDSHIFT_DIR already present, skipping clone =="
    fi
fi

if [[ ! -d "$IC_DIR" ]]; then
    echo "== cloning Incremental_Clustering @ $IC_TAG into $IC_DIR =="
    git clone --branch "$IC_TAG" --depth 1 \
        https://github.com/Wang-Bioinformatics-Lab/Incremental_Clustering.git "$IC_DIR"
else
    echo "== $IC_DIR already present, skipping clone =="
fi
echo

# ---------------------------------------------------------------------------
# 4. python/falcon/ThermoRawFileParser environment, from env/conda_env.yml
# ---------------------------------------------------------------------------
ENV_EXISTS=0
if "$MAMBA_EXE" env list 2>/dev/null | grep -qE "^\s*${ENV_NAME}\s"; then
    ENV_EXISTS=1
fi

if [[ "$ENV_EXISTS" -eq 1 && "$RECREATE" -eq 1 ]]; then
    echo "== removing existing env $ENV_NAME (--recreate) =="
    "$MAMBA_EXE" env remove -n "$ENV_NAME" -y
    ENV_EXISTS=0
fi

if [[ "$ENV_EXISTS" -eq 0 ]]; then
    echo "== creating env $ENV_NAME from env/conda_env.yml =="
    # --channel-priority flexible: strict priority (the repo default) can't solve
    # pyteomics=4.7.1 against this channel set on a fresh index -- flexible does.
    "$MAMBA_EXE" create -y -n "$ENV_NAME" -f "$REPO_DIR/env/conda_env.yml" --channel-priority flexible
else
    echo "== env $ENV_NAME already exists, skipping (use --recreate to rebuild) =="
fi
echo

# ---------------------------------------------------------------------------
# 5. build redshiftms
# ---------------------------------------------------------------------------
if [[ "$SKIP_REDSHIFT" -eq 0 ]]; then
    echo "== building redshiftms (release) =="
    ( cd "$REDSHIFT_DIR" && "$CARGO_BIN" build --release )
    echo
fi

# ---------------------------------------------------------------------------
# 6. sanity checks
# ---------------------------------------------------------------------------
CONDA_PREFIX="$MAMBA_ROOT_PREFIX/envs/$ENV_NAME"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:$CONDA_PREFIX/lib"

echo "== sanity checks =="
"$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" python3 -c "
import pyopenms, pyteomics, pandas, numpy, pymzml, psutil
print('python deps OK, numpy', numpy.__version__)
"
"$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" falcon --help >/dev/null && echo "falcon CLI OK"
"$MAMBA_EXE" run -r "$MAMBA_ROOT_PREFIX" -n "$ENV_NAME" thermorawfileparser --version >/dev/null && echo "thermorawfileparser OK"
if [[ "$SKIP_REDSHIFT" -eq 0 ]]; then
    "$REDSHIFT_DIR/target/release/redshift-ms" --version && echo "redshift-ms OK"
fi

cat <<EOF

== done ==
Env:            $ENV_NAME  (root: $MAMBA_ROOT_PREFIX)
redshift-ms:    $REDSHIFT_DIR/target/release/redshift-ms
falcon (CLI):   $MAMBA_EXE run -r $MAMBA_ROOT_PREFIX -n $ENV_NAME falcon ...
Incremental_Clustering: $IC_DIR
thermorawfileparser (raw -> mgf): $MAMBA_EXE run -r $MAMBA_ROOT_PREFIX -n $ENV_NAME thermorawfileparser ...

Next steps:
  data/download_data.sh [N]        # fetch PXD021518 raw files (N = smoke-test subset)
  data/convert_raw_to_mgf.sh       # raw -> mgf via ThermoRawFileParser
  bench/run_bench_smoke.sh         # quick 2-file sanity run
  bench/run_bench_full.sh          # full 32-file comparison
EOF
