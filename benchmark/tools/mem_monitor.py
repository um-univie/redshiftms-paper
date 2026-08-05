#!/usr/bin/env python3
"""Run a command, sampling the peak RSS of its whole process tree.

Unlike `/usr/bin/time -v`, this accounts for child processes (falcon,
summarize_results.py, redshift-ms's own threads are covered either way since
they're threads not processes) spawned via subprocess/shell=True, which the
Incremental_Clustering pipeline relies on.

Usage: mem_monitor.py <command> [args...]
Prints "[mem_monitor] wall_time_s=... peak_rss_mb=... exit_code=..." to stdout
after the command finishes.
"""
import sys
import time
import subprocess
import psutil


def tree_rss_bytes(pid: int) -> int:
    try:
        p = psutil.Process(pid)
    except psutil.NoSuchProcess:
        return 0
    total = 0
    for proc in [p] + p.children(recursive=True):
        try:
            total += proc.memory_info().rss
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            pass
    return total


def main():
    cmd = sys.argv[1:]
    if not cmd:
        print("usage: mem_monitor.py <command> [args...]", file=sys.stderr)
        sys.exit(2)

    start = time.time()
    proc = subprocess.Popen(cmd)
    peak = 0
    while proc.poll() is None:
        peak = max(peak, tree_rss_bytes(proc.pid))
        time.sleep(0.2)
    peak = max(peak, tree_rss_bytes(proc.pid))
    elapsed = time.time() - start

    print(f"\n[mem_monitor] wall_time_s={elapsed:.2f} peak_rss_mb={peak / 1024 / 1024:.1f} exit_code={proc.returncode}")
    sys.exit(proc.returncode)


if __name__ == "__main__":
    main()
