#!/usr/bin/env bash
# Runs a command and reports wall time + peak memory, broken into
# VmRSS (total), RssAnon (anonymous -- heap/stack/anon mmaps), and RssFile
# (file-backed pages, e.g. from memmap2::Mmap on raw input files).
#
# Splitting these out (instead of just total RSS from /usr/bin/time -v) is
# for diagnosis, not to declare one "correct": a high thread count each
# mmap'ing its own input file concurrently legitimately drives RssFile up
# (nothing wrong with that, expected under real parallel I/O), but if
# *RssAnon* -- the algorithm's own allocations, independent of how many
# files happen to be mmap'd at the sampling instant -- varies wildly
# between identical repeated runs, that's a real inconsistency worth
# chasing, not just OS page-cache/scheduling noise.
#
# Usage: measure_anon_rss.sh <out_prefix> -- <cmd...>
# Writes <out_prefix>.wall, <out_prefix>.vmrss_kb, <out_prefix>.rssanon_kb,
# <out_prefix>.rssfile_kb, <out_prefix>.nproc (visible core count at start).
set -uo pipefail

OUT_PREFIX="$1"
shift
if [[ "$1" == "--" ]]; then shift; fi

nproc > "${OUT_PREFIX}.nproc"

START=$(date +%s.%N)
"$@" &
PID=$!

PEAK_VMRSS=0
PEAK_ANON=0
PEAK_FILE=0
while kill -0 "$PID" 2>/dev/null; do
    STATUS="/proc/$PID/status"
    if [[ -r "$STATUS" ]]; then
        read -r VMRSS ANON FILE < <(awk '
            /^VmRSS:/{vmrss=$2}
            /^RssAnon:/{anon=$2}
            /^RssFile:/{file=$2}
            END{print vmrss+0, anon+0, file+0}
        ' "$STATUS" 2>/dev/null)
        [[ -n "${VMRSS:-}" && "$VMRSS" -gt "$PEAK_VMRSS" ]] && PEAK_VMRSS=$VMRSS
        [[ -n "${ANON:-}" && "$ANON" -gt "$PEAK_ANON" ]] && PEAK_ANON=$ANON
        [[ -n "${FILE:-}" && "$FILE" -gt "$PEAK_FILE" ]] && PEAK_FILE=$FILE
    fi
    sleep 0.2
done
wait "$PID"
EXIT_CODE=$?

END=$(date +%s.%N)
WALL=$(python3 -c "print(f'{$END-$START:.3f}')")

echo "$WALL" > "${OUT_PREFIX}.wall"
echo "$PEAK_VMRSS" > "${OUT_PREFIX}.vmrss_kb"
echo "$PEAK_ANON" > "${OUT_PREFIX}.rssanon_kb"
echo "$PEAK_FILE" > "${OUT_PREFIX}.rssfile_kb"
exit $EXIT_CODE
