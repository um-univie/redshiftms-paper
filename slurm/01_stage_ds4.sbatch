#!/usr/bin/env bash
#SBATCH --job-name=oxi_stage
#SBATCH --partition=main
#SBATCH --nodelist=ds4-01
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/stage_%j.out
#SBATCH --error=/scr/kaldra/muhlir/projects/oxidems/oxidems_lib/publication/reproduce/logs/stage_%j.err
#
# Stage the DOE inputs onto ds4-01's node-local disk.
#
# PXD000561_mgf (93G) is already present as a directory tree and is NOT
# re-copied; its 1,142-file sample is resolved against the existing tree.
# PXD000865 (1,079 files) and PXD004452 (612 files) are copied from their
# sample manifests only, so nothing unused lands on the node.
#
# Deliberately gentle: one bandwidth-capped rsync stream per dataset, ionice
# idle class. This node also carries the timing benchmark, and unthrottled
# staging IO would contaminate it.
set -uo pipefail

SHARED=/scr/kaldra/muhlir/projects/oxidems
MANIFESTS="$SHARED/dataset_manifests"
LOCAL=/scratch/tbi/muhlir/oxidems_bench_data
BWLIMIT=150m

echo "== staging on $(hostname) at $(date) =="
df -h /scratch | tail -1
mkdir -p "$LOCAL/input_lists" "$LOCAL/annotations"

fail() { echo "FATAL: $*"; exit 1; }

# --- PXD000865 / PXD004452 --------------------------------------------------
# --no-relative with absolute paths in --files-from flattens every source,
# which is what the original DOE did (it copied by basename), and handles
# PXD004452's several mgf_chunk_* subdirectories in one stream.
stage_flat() {
    local ds="$1"
    local dst="$LOCAL/${ds}_mgf_sample"
    local manifest="$MANIFESTS/${ds}_doe_sample_remote.txt"
    [ -f "$manifest" ] || fail "manifest missing: $manifest"
    mkdir -p "$dst"

    local n_src; n_src=$(wc -l < "$manifest")
    echo "-- [$ds] staging $n_src files -> $dst"
    ionice -c 3 nice -n 19 rsync -a --bwlimit="$BWLIMIT" --no-relative \
        --files-from="$manifest" / "$dst/" \
        || fail "[$ds] rsync failed"

    local n_dst; n_dst=$(find "$dst" -name '*.mgf' | wc -l)
    echo "-- [$ds] manifest=$n_src staged=$n_dst"
    [ "$n_dst" -eq "$n_src" ] || fail "[$ds] staged count != manifest (basename collision?)"

    local bad=0
    while read -r p; do
        [ -n "$p" ] || continue
        local b s t
        b=$(basename "$p")
        s=$(stat -c%s "$p")
        t=$(stat -c%s "$dst/$b" 2>/dev/null || echo -1)
        [ "$s" -eq "$t" ] || { echo "   size mismatch: $b ($s vs $t)"; bad=$((bad+1)); }
    done < "$manifest"
    [ "$bad" -eq 0 ] || fail "[$ds] $bad staged files differ in size from source"

    find "$dst" -name '*.mgf' | sort > "$LOCAL/input_lists/${ds}.txt"
    echo "-- [$ds] VERIFIED, list: $(wc -l < "$LOCAL/input_lists/${ds}.txt") files"
}

stage_flat PXD000865
stage_flat PXD004452

# --- PXD000561: resolve the sample against the already-staged tree -----------
echo "-- [PXD000561] resolving sample against existing local tree"
[ -d "$LOCAL/PXD000561_mgf" ] || fail "PXD000561_mgf not staged on this node"
find "$LOCAL/PXD000561_mgf" -name '*.mgf' | sort > "$LOCAL/input_lists/PXD000561_all.txt"
# Match on the remote manifest's basenames, not *_basenames.txt: that file
# stores stems without the .mgf extension, so comparing it against
# os.path.basename() resolves nothing.
python3 - "$MANIFESTS/PXD000561_doe_sample_remote.txt" \
          "$LOCAL/input_lists/PXD000561_all.txt" \
          "$LOCAL/input_lists/PXD000561.txt" <<'PY' || fail "PXD000561 sample incomplete on node"
import os, sys
wanted = [os.path.basename(l.strip()) for l in open(sys.argv[1]) if l.strip()]
have = {}
for line in open(sys.argv[2]):
    p = line.strip()
    have.setdefault(os.path.basename(p), p)
sel = sorted(have[b] for b in wanted if b in have)
missing = [b for b in wanted if b not in have]
with open(sys.argv[3], "w") as f:
    f.write("\n".join(sel) + "\n")
print(f"   wanted={len(wanted)} resolved={len(sel)} missing={len(missing)}")
if missing:
    print("   first missing:", missing[:5])
    sys.exit(1)
PY

# --- ground-truth annotations ------------------------------------------------
echo "-- ground truth annotations --"
for d in PXD000561 PXD000865 PXD004452; do
    src="$MANIFESTS/${d}_doe_annotations.csv"
    dst="$LOCAL/annotations/${d}_doe_annotations.csv"
    ionice -c 3 nice -n 19 rsync -a --bwlimit="$BWLIMIT" "$src" "$dst" \
        || fail "$d annotations rsync failed"
    s=$(stat -c%s "$src"); t=$(stat -c%s "$dst")
    echo "   $d: src=$s dst=$t"
    [ "$s" -eq "$t" ] || fail "$d annotations size mismatch"
done

echo "-- final input lists --"
for d in PXD000561 PXD000865 PXD004452; do
    n=$(wc -l < "$LOCAL/input_lists/${d}.txt")
    echo "   $d: $n files"
done

echo "== staging complete $(date) =="
df -h /scratch | tail -1
echo "OXI_STAGE_DONE"
