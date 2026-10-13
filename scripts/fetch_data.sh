#!/usr/bin/env bash
# Download every dataset the committed code reads, into the layout it expects.
# Sizes are checked against the bytes the published analysis ran against.
#
#   bash scripts/fetch_data.sh              # everything (~13 GB)
#   bash scripts/fetch_data.sh encode gtf   # named groups only
#   bash scripts/fetch_data.sh --help
#
# Groups: perturbseq sceptre encode genome gtf cpg msigdb scperturb
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
D="$ROOT/data"
FAIL=0

usage() { awk 'NR>1 && /^#/ {sub(/^# ?/,""); print; next} NR>1 {exit}' "${BASH_SOURCE[0]}"; exit 0; }
[ "${1:-}" = "--help" ] && usage

# get <url> <destination> <expected-bytes|->
get() {
  local url="$1" out="$2" want="${3:--}" have
  mkdir -p "$(dirname "$out")"
  if [ -s "$out" ]; then
    have=$(stat -c%s "$out")
    if [ "$want" = "-" ] || [ "$have" = "$want" ]; then echo "  skip  $(basename "$out")"; return 0; fi
    echo "  WRONG SIZE $(basename "$out"): have $have want $want - refetching"
  fi
  echo "  get   $(basename "$out")"
  curl -fsSL -C - --retry 5 --retry-delay 10 --max-time 7200 -o "$out.part" "$url" || {
    echo "  FAIL  $url"; FAIL=1; rm -f "$out.part"; return 1; }
  have=$(stat -c%s "$out.part")
  if [ "$want" != "-" ] && [ "$have" != "$want" ]; then
    echo "  FAIL  $(basename "$out"): got $have bytes, expected $want"; FAIL=1; rm -f "$out.part"; return 1
  fi
  mv "$out.part" "$out"
}

zen() { get "https://zenodo.org/records/$1/files/$2?download=1" "$3/$2" "$4"; }

WANT=("$@")
DID=0

sel() {
  local g="$1" a
  if [ "${#WANT[@]}" -eq 0 ]; then DID=$((DID+1)); return 0; fi
  for a in "${WANT[@]}"; do
    if [ "$a" = "$g" ]; then DID=$((DID+1)); return 0; fi
  done
  return 1
}

# ---------------------------------------------------------------- perturbseq
if sel perturbseq; then
  echo "[perturbseq] Zenodo 21282294"
  zen 21282294 K562_Day14_CRISPRi.Rds  "$D/raw" 515042231
  zen 21282294 K562_Day14_CRISPRko.Rds "$D/raw" 541837996
fi

# ------------------------------------------------------------------- sceptre
if sel sceptre; then
  echo "[sceptre] Zenodo 21136747 (day 14 only)"
  zen 21136747 d14_K562_CRISPRi_SCEPTRE_results.csv  "$D/external/sceptre" 297313677
  zen 21136747 d14_K562_CRISPRko_SCEPTRE_results.csv "$D/external/sceptre" 308538769
fi

# -------------------------------------------------------------------- encode
if sel encode; then
  echo "[encode] 19 K562 files"
  E="$D/reference/encode"; mkdir -p "$E"
  cat > "$E/filespec.tsv" <<'SPEC'
ENCFF357GNC	bigWig	ATAC-seq	signal_p-value
ENCFF821KDJ	bed.gz	DNase-seq	peaks
ENCFF413AHU	bigWig	DNase-seq	read-depth_normalized_signal
ENCFF970QAX	bed.gz	ENCODE-rE2G	element_gene_links
ENCFF976OKL	bed.gz	ENCODE-rE2G	thresholded_element_gene_links
ENCFF269DKY	bed.gz	ENCODE-rE2G_extended	thresholded_element_gene_links
ENCFF126GED	bedpe.gz	intact_Hi-C	contact_domains
ENCFF256ZMD	bedpe.gz	intact_Hi-C	loops
ENCFF396BZQ	bed.gz	ChIP-seq_CTCF	optimal_IDR_thresholded_peaks
ENCFF336UPT	bigWig	ChIP-seq_CTCF	signal_p-value
ENCFF038DDS	bed.gz	ChIP-seq_H3K27ac	replicated_peaks
ENCFF465GBD	bigWig	ChIP-seq_H3K27ac	signal_p-value
ENCFF049HUP	bed.gz	ChIP-seq_H3K27me3	replicated_peaks
ENCFF582IMB	bigWig	ChIP-seq_H3K27me3	signal_p-value
ENCFF616DLO	bed.gz	ChIP-seq_H3K4me3	replicated_peaks
ENCFF405ZDL	bigWig	ChIP-seq_H3K4me3	signal_p-value
ENCFF963GZJ	bed.gz	ChIP-seq_H3K9me3	replicated_peaks
ENCFF632NQA	bigWig	ChIP-seq_H3K9me3	signal_p-value
ENCFF464BRU	bed.gz	cCRE_registry	candidate_Cis-Regulatory_Elements
SPEC
  while IFS=$'\t' read -r acc ext _assay _ot; do
    [ -z "${acc:-}" ] && continue
    get "https://www.encodeproject.org/files/$acc/@@download/$acc.$ext" "$E/$acc.$ext" -
  done < "$E/filespec.tsv"
fi

# -------------------------------------------------------------------- genome
if sel genome; then
  echo "[genome] Ensembl release 113 primary assembly"
  get "https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz" \
      "$D/reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz" 881964081
  [ -s "$D/reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa" ] || \
    gunzip -k "$D/reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
fi

if sel gtf; then
  echo "[gtf] Ensembl release 113 annotation"
  get "https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz" \
      "$D/reference/Homo_sapiens.GRCh38.113.gtf.gz" 64141785
  [ -s "$D/reference/Homo_sapiens.GRCh38.113.gtf" ] || \
    gunzip -k "$D/reference/Homo_sapiens.GRCh38.113.gtf.gz"
fi

# ----------------------------------------------------------------------- cpg
if sel cpg; then
  echo "[cpg] UCSC hg38 cpgIslandExt"
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz" \
      "$D/reference/cpgIslandExt.txt.gz" 717984
fi

# -------------------------------------------------------------------- msigdb
if sel msigdb; then
  echo "[msigdb] release 2025.1.Hs"
  M="$D/reference/msigdb"
  B="https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs"
  get "$B/h.all.v2025.1.Hs.symbols.gmt"            "$M/h.all.v2025.1.Hs.symbols.gmt"            48689
  get "$B/c2.cp.reactome.v2025.1.Hs.symbols.gmt"   "$M/c2.cp.reactome.v2025.1.Hs.symbols.gmt"   861211
  get "$B/c3.tft.gtrd.v2025.1.Hs.symbols.gmt"      "$M/c3.tft.gtrd.v2025.1.Hs.symbols.gmt"      1822541
  get "$B/c5.go.bp.v2025.1.Hs.symbols.gmt"         "$M/c5.go.bp.v2025.1.Hs.symbols.gmt"         4848374
  mkdir -p "$D/raw"
  [ -e "$D/raw/msigdb" ] || ln -s "$M" "$D/raw/msigdb"
fi

# ------------------------------------------------------------------ scperturb
if sel scperturb; then
  echo "[scperturb] Zenodo 13350497 (Papalexi only - the one notebook 12 replicates on)"
  zen 13350497 PapalexiSatija2021_eccite_RNA.h5ad "$D/external/scperturb" 147215278
fi

echo
if [ "$DID" -eq 0 ]; then
  echo "No group matched: ${WANT[*]}"
  echo "Valid groups: perturbseq sceptre encode genome gtf cpg msigdb scperturb"
  exit 2
fi
if [ "$FAIL" -eq 0 ]; then
  echo "All requested downloads complete."
  echo "Next: Rscript scripts/01_convert_rds.R   # builds data/interim/ from the raw .Rds"
else
  echo "Some downloads failed - rerun to resume (partial files are discarded, completed ones skipped)."
  exit 1
fi
