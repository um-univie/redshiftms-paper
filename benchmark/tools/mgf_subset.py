#!/usr/bin/env python3
"""Extract the first N spectra (BEGIN IONS ... END IONS blocks) from an MGF file."""
import argparse


def subset(src: str, dst: str, n: int) -> int:
    count = 0
    with open(src) as fin, open(dst, "w") as fout:
        buf = []
        in_block = False
        for line in fin:
            if line.startswith("BEGIN IONS"):
                in_block = True
                buf = [line]
            elif line.startswith("END IONS"):
                buf.append(line)
                if count < n:
                    fout.writelines(buf)
                    count += 1
                in_block = False
                if count >= n:
                    break
            elif in_block:
                buf.append(line)
    return count


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("src")
    ap.add_argument("dst")
    ap.add_argument("n", type=int)
    args = ap.parse_args()
    count = subset(args.src, args.dst, args.n)
    print(f"{args.dst}: {count} spectra")
