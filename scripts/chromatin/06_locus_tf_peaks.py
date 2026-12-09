#!/usr/bin/env python3
"""06_locus_tf_peaks.py

Every K562 ENCODE IDR TF ChIP-seq peak inside one genomic window, with its summit.

04_tf_occupancy.py reduced each factor to a yes/no call in a +/-250 bp window per guide, which
cannot place a factor relative to a guide that sits 70 bp from its sibling. For a locus map we need
the peak coordinates themselves. Each peak file is streamed from ENCODE, filtered to the window and
discarded; only the peaks in the window are written.

Usage: python 06_locus_tf_peaks.py <targets.json> <chrom> <start> <end> <out.csv> [n_threads]
"""
import sys, os, json, gzip, io, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

TARGETS, CHROM, START, END, OUT = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
NTHREAD = int(sys.argv[6]) if len(sys.argv) > 6 else 8
tf = json.load(open(TARGETS))
# resumable: factors already retrieved (listed in <out>.done) are kept and not fetched again
DONE = OUT + ".done"
prev = pd.read_csv(OUT) if os.path.exists(DONE) and os.path.exists(OUT) else None
done = set(open(DONE).read().split()) if prev is not None else set()
todo = {k: v for k, v in tf.items() if k not in done}
print(f"{CHROM}:{START:,}-{END:,} x {len(tf)} factors ({len(done)} already retrieved)", flush=True)


def one(item):
    name, acc = item
    url = f"https://www.encodeproject.org/files/{acc}/@@download/{acc}.bed.gz"
    for attempt in range(6):                       # ENCODE resets connections under load
        if attempt:
            time.sleep(5 * 2 ** attempt)
        try:
            with urllib.request.urlopen(url, timeout=300) as fh:
                raw = fh.read()
            rows = []
            with gzip.open(io.BytesIO(raw), "rt") as g:
                for line in g:
                    f = line.rstrip("\n").split("\t")
                    if f[0] != CHROM:
                        continue
                    s, e = int(f[1]), int(f[2])
                    if e > START and s < END:
                        summit = s + int(f[9]) if len(f) > 9 and f[9] not in ("", "-1") else (s + e) // 2
                        rows.append((name, acc, f[0], s, e, summit, float(f[6]), float(f[8])))
            return name, rows
        except Exception as exc:
            err = exc
    print(f"  !! {name} ({acc}): {err}", flush=True)
    return name, None


rows, failed = [], []
with ThreadPoolExecutor(max_workers=NTHREAD) as ex:
    for n, (name, r) in enumerate(ex.map(one, sorted(todo.items())), 1):
        if r is None:
            failed.append(name)
        else:
            rows += r
            done.add(name)
        if n % 50 == 0:
            print(f"  {n}/{len(todo)} factors done", flush=True)

out = pd.DataFrame(rows, columns=["factor", "accession", "chrom", "start", "end", "summit",
                                  "signal_value", "q_log10"])
if prev is not None:
    out = pd.concat([prev, out], ignore_index=True)
out.sort_values(["start", "factor"]).to_csv(OUT, index=False)
open(DONE, "w").write("\n".join(sorted(done)) + "\n")
print(f"{len(done)} of {len(tf)} factors retrieved, {len(failed)} failed: {', '.join(failed) or '-'}")
print(f"{len(out):,} peaks from {out.factor.nunique()} factors written to {OUT}")
print("LOCUS_TF_PEAKS_OK")
