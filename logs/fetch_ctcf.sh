set -u
D=/l/users/n.adikessavane/projects/crispri_perturbseq/data/reference/encode
cd $D
for i in 1 2 3 4 5; do
  curl -sSL -C - --retry 5 --retry-delay 10 --max-time 3600 \
    -o ENCFF336UPT.bigWig.part \
    'https://www.encodeproject.org/files/ENCFF336UPT/@@download/ENCFF336UPT.bigWig'
  sz=$(stat -c%s ENCFF336UPT.bigWig.part)
  echo "attempt $i size=$sz"
  if [ "$sz" -eq 648407995 ]; then mv ENCFF336UPT.bigWig.part ENCFF336UPT.bigWig; echo CTCF_OK; break; fi
  sleep 5
done
ls -l $D/ENCFF336UPT* 2>/dev/null
