D=/l/users/n.adikessavane/projects/crispri_perturbseq/data/reference/encode
cd "$D" || exit 1
for i in 1 2 3; do
  curl -sSL --retry 5 --retry-delay 15 --max-time 3600 -o tmp_ctcf.bigWig "https://www.encodeproject.org/files/ENCFF336UPT/@@download/ENCFF336UPT.bigWig"
  sz=$(stat -c%s tmp_ctcf.bigWig 2>/dev/null || echo 0)
  echo "attempt $i size=$sz expected=648407995"
  if [ "$sz" = 648407995 ]; then mv tmp_ctcf.bigWig ENCFF336UPT.bigWig; echo CTCF_OK; exit 0; fi
done
echo CTCF_FAILED
