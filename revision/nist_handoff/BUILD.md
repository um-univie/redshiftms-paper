# Compiling RedshiftMS from the bundled sources

`bin/redshift-ms` is a prebuilt Linux x86_64 binary. It needs glibc 2.38 or
newer: check with `ldd --version`, or simply run `bin/redshift-ms --version`.
If it fails to start (for example `GLIBC_2.38 not found`), or you are not on
Linux x86_64, compile it yourself. The result is functionally the same program:
the runners accept any binary that supports the flags a design uses, and record
its sha256 in every run.

## What is bundled

| Path | Contents |
|---|---|
| `source/redshiftms/` | RedshiftMS CLI, main branch commit `bcb1d12` |
| `source/oxidems/` | OxideMS clustering core, commit `e353b2b` |
| `source/redshiftms/Cargo.lock` | Exact versions of every third-party crate |

The only change from the upstream repositories: `source/redshiftms/Cargo.toml`
points `oxidems_lib` at `../oxidems` instead of the pinned GitHub revision, so
no access to GitHub is needed. Third-party crates are downloaded from
crates.io during the first build. Nothing is uploaded.

## Prerequisites

- **Rust 1.85 or newer, stable** (tested with 1.99.1). Install with
  [rustup](https://rustup.rs) if `cargo --version` is missing or older:
  ```bash
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal
  source "$HOME/.cargo/env"
  ```
  No root access is needed. Nightly Rust and `RUSTC_BOOTSTRAP` are not needed.
- **A C compiler** (`gcc` or `clang`) and `make`, for two bundled C libraries
  (mimalloc, libdeflate). On clusters these are usually available, or loaded
  with something like `module load gcc`. Debian/Ubuntu: `build-essential`;
  RHEL/Rocky/Fedora: `gcc make`; macOS: `xcode-select --install`.
- Internet access to crates.io for the first build (or a configured mirror).
- About 2 GB of disk for the build directory.

## Build (Linux or macOS)

```bash
export NIST_PACKAGE=/path/to/redshiftms-nist-handoff
export NIST_BUILD_ROOT=/path/to/redshiftms-build    # any writable directory, real disk
bash "$NIST_PACKAGE/build.sh"
export NIST_BINARY="$NIST_BUILD_ROOT/bin/redshift-ms"
```

`build.sh` keeps everything inside `NIST_BUILD_ROOT` (Cargo cache, build
directory, temporary files), runs `cargo build --locked --release`, and writes:

- `bin/redshift-ms`: the executable to pass as `--binary` to the runners
- `binary.sha256`: its hash
- `rust-version.txt`: the compiler used

It takes a few minutes (link-time optimization is on). `--locked` means the
build fails instead of silently using different dependency versions; do not
remove it, and do not run `cargo update`.

Without `build.sh`, the equivalent is:

```bash
cargo build --locked --release --manifest-path "$NIST_PACKAGE/source/redshiftms/Cargo.toml"
# binary: source/redshiftms/target/release/redshift-ms
```

On a cluster, build on the same kind of node you will run on, or on a login node
of the same architecture. The build does not use `-C target-cpu=native`, so the
binary also runs on other x86_64 nodes of that system.

## Check the build

```bash
"$NIST_BINARY" --version     # redshift-ms 0.1.2
"$NIST_BINARY" --help | grep -e --min-neighbor-overlap -e --linkage
cd "$NIST_PACKAGE"
NIST_TEST_ROOT=$(mktemp -d) NIST_BINARY="$NIST_BINARY" \
  uv run --no-project python -m unittest test_doe test_runner
```

All 17 tests should pass. Your binary's sha256 will differ from the bundled one
(it embeds build paths); that is expected. When we compared a clean rebuild with
the bundled binary, the clustering output was identical.
Use **one** binary for every cell of a work directory; the runners refuse to
resume or collect with a different one.

## Troubleshooting

| Message | Fix |
|---|---|
| `failed to find tool "cc"` / `"gcc"` | Install or load a C compiler (see prerequisites) |
| `feature edition2024 is required` or similar | Rust is too old: `rustup update stable` |
| `the lock file ... needs to be updated but --locked was passed` | A file in `source/` was changed; re-extract the package |
| Network errors fetching crates | Set up proxy/mirror for Cargo, or build on a node with internet access and copy the binary |
| `Illegal instruction` at run time | Binary was built elsewhere with CPU-specific flags; rebuild on the target system without extra `RUSTFLAGS` |
