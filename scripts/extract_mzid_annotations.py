import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd
from pyteomics import mzid


def extract_scan_and_build_usi(scan_number, filename):
    return f"mzspec:USI000000:{filename}:scan:{scan_number}"


def process_mzid_file(mzid_path, score_column, fdr_cutoff=0.01):
    try:
        df = mzid.DataFrame(mzid_path)
        df_valid_scores = df.dropna(subset=[score_column])
        filtered_df = df_valid_scores[df_valid_scores[score_column] <= fdr_cutoff].copy()
        if filtered_df.empty:
            return pd.DataFrame()

        filename_base = os.path.basename(mzid_path).split(".")[0]
        filtered_df['USI'] = filtered_df['scan number(s)'].apply(
            lambda x: extract_scan_and_build_usi(int(x), filename_base)
        )
        desired_columns = ['USI', 'PeptideSequence', score_column]
        existing_columns = [col for col in desired_columns if col in filtered_df.columns]
        return filtered_df[existing_columns]
    except Exception as e:
        print(f"Error processing {mzid_path}: {e}", file=sys.stderr)
        return pd.DataFrame()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--basenames", required=True, help="file with one basename per line to include (no extension)")
    ap.add_argument("--mzid-search-root", required=True, help="root dir to recursively search for <basename>.mzid")
    ap.add_argument("--output", required=True)
    ap.add_argument("--fdr", type=float, default=0.01)
    ap.add_argument("--threads", type=int, default=16)
    args = ap.parse_args()

    with open(args.basenames) as f:
        wanted = set(l.strip() for l in f if l.strip())

    print(f"Indexing .mzid files under {args.mzid_search_root} ...")
    found = {}
    for root, _, files in os.walk(args.mzid_search_root):
        for fn in files:
            if fn.endswith(".mzid") and "_dirty" not in fn:
                base = fn[:-len(".mzid")]
                if base in wanted and base not in found:
                    found[base] = os.path.join(root, fn)

    print(f"Wanted {len(wanted)} basenames, found {len(found)} matching .mzid files.")
    missing = wanted - found.keys()
    if missing:
        print(f"WARNING: {len(missing)} basenames had no .mzid found (first 5): {list(missing)[:5]}")

    score_column = "MS-GF:QValue"
    master = []
    with ProcessPoolExecutor(max_workers=args.threads) as ex:
        futs = {ex.submit(process_mzid_file, path, score_column, args.fdr): base for base, path in found.items()}
        n_done = 0
        for fut in as_completed(futs):
            base = futs[fut]
            n_done += 1
            try:
                df_result = fut.result()
                if not df_result.empty:
                    master.append(df_result)
            except Exception as exc:
                print(f"[Failed] {base}: {exc}", file=sys.stderr)
            if n_done % 200 == 0:
                print(f"  ...{n_done}/{len(found)} processed", flush=True)

    if master:
        final = pd.concat(master, ignore_index=True)
        final.to_csv(args.output, index=False)
        print(f"Wrote {len(final)} annotations to {args.output}")
    else:
        print("No annotations extracted.")


if __name__ == "__main__":
    main()
