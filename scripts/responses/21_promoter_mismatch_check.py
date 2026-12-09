"""Independent check of the off-target annotations in the nb01.6 DE-map figure.

The figure (nb01_6_maps_with_volcanos.pdf, from the user's notebook 01.6) rings a DE gene red when
"the gene's promoter holds a site of this guide with <= 2 mismatches", pink for 3 mismatches. Its
source code is not on this cluster, so this script re-derives the minimum mismatch count for each
annotated (guide, gene) pair from Ensembl 113 GRCh38.

Promoter = TSS +/- 1 kb of every Ensembl 113 transcript of the gene (01.6's window is not known;
a wider window can only find more sites). A site is a 20-nt protospacer followed by NGG, either
strand. Output: results/responses/promoter_mismatch_check.csv
"""
from pathlib import Path
import re

import numpy as np
import pandas as pd
from pyfaidx import Fasta

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "data/reference"
OUT = ROOT / "results/responses/promoter_mismatch_check.csv"
HALF = 1000

# (target, g_label, flagged gene, mismatches the figure reports). Read off the PDF; labels that
# are overplotted and illegible in the figure are omitted. A value of -2 means "<= 2": the STK24 g2
# genes are only coloured red in the heatmap, without a count. C4orf48 is NICOL1 in Ensembl 113.
FLAGGED = [
    ("COTL1", "g2", "TTLL12", 2), ("COTL1", "g2", "NR6A1", 3), ("COTL1", "g2", "NCL", 3),
    ("COTL1", "g2", "KRIT1", 3), ("COTL1", "g3", "WDFY3", 2),
    ("IFT25", "g1", "LRRC42", 0), ("IFT25", "g3", "LRRC42", 0), ("IFT25", "g4", "LRRC42", 0),
    ("MGAT4B", "g4", "SQSTM1", 0),
    ("STK24", "g2", "C4orf48", -2), ("STK24", "g2", "PPP3CA", -2), ("STK24", "g2", "ZFC3H1", -2),
    ("STK24", "g2", "PLAUR", -2), ("STK24", "g2", "ITGA5", -2), ("STK24", "g2", "IMPDH1", -2),
]
GTF_ALIAS = {"C4orf48": "NICOL1"}
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def guide_spacers():
    """g_label -> spacer, from the frozen LFC table (labels = alphabetical spacer order)."""
    lfc = pd.read_csv(ROOT / "results/responses/per_guide_gene_lfc.csv.gz",
                      usecols=["target_gene", "g_label", "spacer"]).drop_duplicates()
    return lfc.set_index(["target_gene", "g_label"]).spacer


def transcript_tss(names):
    rows = []
    with open(REF / "Homo_sapiens.GRCh38.113.gtf") as fh:
        for line in fh:
            if "\ttranscript\t" not in line:
                continue
            m = re.search(r'gene_name "([^"]+)"', line)
            if not m or m.group(1) not in names:
                continue
            f = line.split("\t")
            rows.append((m.group(1), f[0], int(f[3]) if f[6] == "+" else int(f[4])))
    return pd.DataFrame(rows, columns=["gene", "chrom", "tss"]).drop_duplicates()


def min_mismatch(spacer, seq):
    """Fewest mismatches between `spacer` and any NGG-adjacent protospacer in `seq`, both strands."""
    best = 99
    sp = np.frombuffer(spacer.encode(), np.uint8)
    for s in (seq, revcomp(seq)):
        a = np.frombuffer(s.encode(), np.uint8)
        if len(a) < 23:
            continue
        win = np.lib.stride_tricks.sliding_window_view(a, 23)
        pam_ok = (win[:, 21] == ord("G")) & (win[:, 22] == ord("G"))
        if pam_ok.any():
            best = min(best, int((win[pam_ok, :20] != sp).sum(axis=1).min()))
    return best


def main():
    spacers = guide_spacers()
    fa = Fasta(str(REF / "Homo_sapiens.GRCh38.dna.primary_assembly.fa"), as_raw=True)
    tss = transcript_tss({GTF_ALIAS.get(g, g) for _, _, g, _ in FLAGGED})
    out = []
    for target, g, gene, reported in FLAGGED:
        spacer = spacers[(target, g)]
        t = tss[tss.gene == GTF_ALIAS.get(gene, gene)]
        found = min((min_mismatch(spacer, fa[c][max(0, p - HALF - 1): p + HALF].upper())
                     for c, p in zip(t.chrom, t.tss)), default=np.nan)
        out.append({"target_gene": target, "g_label": g, "spacer": spacer, "flagged_gene": gene,
                    "n_transcript_tss": len(t),
                    "mismatches_reported_nb01_6": f"<={-reported}" if reported < 0 else str(reported),
                    "min_mismatches_found": found,
                    "agrees": found <= -reported if reported < 0 else found == reported})
    df = pd.DataFrame(out)
    df.to_csv(OUT, index=False)
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
