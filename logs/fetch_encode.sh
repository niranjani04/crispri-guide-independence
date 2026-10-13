
set -u
P=/l/users/n.adikessavane/projects/crispri_perturbseq
D=$P/data/reference/encode
mkdir -p $D $P/logs
cd $D
cat > filespec.tsv <<'SPEC'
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
while IFS=$'\t' read -r acc ex assay ot; do
  [ -z "$acc" ] && continue
  out="${acc}.${ex}"
  if [ -s "$out" ]; then echo "SKIP $out"; continue; fi
  echo "GET $acc ($assay / $ot)"
  curl -sSL --retry 3 --retry-delay 5 --max-time 3600 \
    -o "$out.part" "https://www.encodeproject.org/files/$acc/@@download/$out" \
    && mv "$out.part" "$out" && echo "OK $out $(stat -c%s $out)" || echo "FAIL $acc"
done < filespec.tsv
echo "DOWNLOAD_COMPLETE"
ls -l $D | tail -25
du -sh $D

