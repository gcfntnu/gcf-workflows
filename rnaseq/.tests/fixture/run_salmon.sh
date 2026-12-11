#!/bin/bash
# Quantifies make_fixture.py's reads with Salmon 1.7.0 (the docker.config pin) and salmon_map's arguments for single-end
# reads (-l SR, 100 Gibbs draws), then copies the files the fixture keeps into salmon/ beside this script.
# Usage: python3 make_fixture.py WORK/fixture && ./run_salmon.sh WORK
# Gibbs sampling is random, so a rerun gives other draws and slightly other estimates than the committed files.
set -euo pipefail
D=$(realpath "$1"); here=$(dirname "$(realpath "$0")")
run() { docker run --rm --user "$(id -u):$(id -g)" --read-only --tmpfs /tmp -v "$D":/w -w /w gcfntnu/salmon:1.7.0 "$@"; }
run salmon index -t fixture/transcripts.fa -i index/salmon -p 4
for lib in L1 L2 L3 L4; do
  run salmon quant -i index/salmon -l SR -g fixture/genes.gtf -p 4 --numGibbsSamples 100 -d --validateMappings \
    --rangeFactorizationBins 4 --seqBias -o quant/salmon/$lib -r fixture/${lib}_R1.fastq.gz --fldMean 200 --fldSD 20
  out=$here/salmon/$lib; mkdir -p "$out/aux_info/bootstrap"
  cp "$D/quant/salmon/$lib/quant.sf" "$D/quant/salmon/$lib/cmd_info.json" "$out/"
  cp "$D/quant/salmon/$lib/aux_info/meta_info.json" "$out/aux_info/"
  cp "$D/quant/salmon/$lib/aux_info/bootstrap/"{bootstraps.gz,names.tsv.gz} "$out/aux_info/bootstrap/"
done
cp "$D/fixture/transcripts.tsv" "$D/fixture/genes.tsv" "$here/"
