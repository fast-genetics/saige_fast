#!/bin/bash
# The SAV files of the small formats, from their VCF files, with the sav program of SAIGE's
# image (savvy 2.2.0):  make_small_sav.sh <directory of make_small_formats.sh>
set -eu
D=$1
S=${SAV:-/app/.pixi/envs/default/bin/sav}
$S --version
for k in g d; do
  $S import --phasing none -X $D/$k.sav.s1r -o $D/$k.sav $D/$k.vcf.gz
done
ls -la $D | awk '{print $5, $9}' | grep sav
