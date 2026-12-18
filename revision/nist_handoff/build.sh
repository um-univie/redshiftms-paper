#!/usr/bin/env bash
# Rebuild bin/redshift-ms from the bundled sources (RedshiftMS + OxideMS).
# Needs Rust >= 1.85 (edition 2024; tested with 1.99.1 stable) and a C compiler.
set -euo pipefail
package_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
: "${NIST_BUILD_ROOT:?Set NIST_BUILD_ROOT to an absolute build/cache directory}"
mkdir -p "$NIST_BUILD_ROOT/cache/cargo" "$NIST_BUILD_ROOT/tmp" "$NIST_BUILD_ROOT/bin"
export CARGO_HOME="$NIST_BUILD_ROOT/cache/cargo"
export CARGO_TARGET_DIR="$NIST_BUILD_ROOT/target"
export TMPDIR="$NIST_BUILD_ROOT/tmp"
cargo build --locked --release --manifest-path "$package_dir/source/redshiftms/Cargo.toml"
cp "$CARGO_TARGET_DIR/release/redshift-ms" "$NIST_BUILD_ROOT/bin/redshift-ms"
rustc --version > "$NIST_BUILD_ROOT/rust-version.txt"
sha256sum "$NIST_BUILD_ROOT/bin/redshift-ms" > "$NIST_BUILD_ROOT/binary.sha256"
# The runners refuse a binary that lacks any flag their design uses.
"$NIST_BUILD_ROOT/bin/redshift-ms" --help | grep -q -- '--min-neighbor-overlap'
echo "Built $NIST_BUILD_ROOT/bin/redshift-ms"
