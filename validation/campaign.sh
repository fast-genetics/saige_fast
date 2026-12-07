#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# SAIGE and saige_fast back to back on the same machine, on a list of PLINK filesets: time,
# memory, and whether the two matrices are the same bytes. Run inside the image of
# container/original/saige_original.def with a saige_fast executable.
#
#   bash validation/campaign.sh <saige_fast> <output directory> <threads> <prefix> [<prefix> ...]
#
# One line per fileset and program is added to <output directory>/results.tsv; a fileset that
# already has its lines is skipped, so a run that was cut short can be started again.
# Options of createSparseGRM for both programs: $GRM_OPTS, with $SUFFIX added to the name of the
# data in the table (a second run of the same fileset with other options). Only one of the two: $ONLY=saige|fast.
# SAIGE starts as many threads as the machine has processors whatever --nThreads says, and
# they cost it much; $SAIGE_ENV (for example RCPP_PARALLEL_NUM_THREADS=1) is set for SAIGE
# alone, and $SAIGE_LABEL names such a run in the table (default: SAIGE).
set -u
BIN=$1; OUT=$2; T=$3; shift 3
mkdir -p "$OUT"
RES="$OUT/results.tsv"
[ -s "$RES" ] || printf 'data\tprogram\tthreads\tsamples\tmarkers\twall_s\tuser_s\tsys_s\tcpu_s\tpeak_rss_mb\tentries\tsame_as_saige\tcpu\n' > "$RES"
CPU=$(grep -m1 "model name" /proc/cpuinfo | sed 's/.*: //'); [ -n "$CPU" ] && [ "$CPU" != unknown ] || CPU="family $(grep -m1 'cpu family' /proc/cpuinfo | sed 's/.*: //') model $(grep -m1 -E '^model\s' /proc/cpuinfo | sed 's/.*: //')"
grep -m1 flags /proc/cpuinfo | grep -q avx512f && CPU="$CPU, AVX-512"
W=$(mktemp -d)
SL=${SAIGE_LABEL:-SAIGE}
for P in "$@"; do
  name=$(basename "$P")${SUFFIX:-}
  n=$(wc -l < "$P.fam"); m=$(wc -l < "$P.bim")
  line() { # program, time file, matrix, same
    read -r wall user sys rss < "$2"
    entries=$(sed -n 2p "$3" 2>/dev/null | cut -d' ' -f3)
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$1" "$T" "$n" "$m" "$wall" "$user" "$sys" "$(awk -v a="$user" -v b="$sys" "BEGIN { print a + b }")" "$((rss / 1024))" "${entries:-NA}" "$4" "$CPU" >> "$RES"
  }
  if [ "${ONLY:-}" != fast ] && ! grep -q "^$name	$SL	" "$RES"; then
    # shellcheck disable=SC2086
    (cd /app && /usr/bin/time -f "%e %U %S %M" -o "$W/t_saige" env ${SAIGE_ENV:-} pixi run createSparseGRM.R --plinkFile="$P" --outputPrefix="$W/s_$name" --nThreads="$T" ${GRM_OPTS:-}) > "$OUT/${name}_saige.log" 2>&1
    S=$(ls "$W"/s_"$name"_*.sparseGRM.mtx 2>/dev/null | head -1)
    if [ -n "$S" ]; then cp "$S" "$OUT/${name}_saige.mtx"; cp "$S.sampleIDs.txt" "$OUT/${name}_saige.ids"; line "$SL" "$W/t_saige" "$S" "-"; else echo "SAIGE failed on $name" >&2; tail -5 "$OUT/${name}_saige.log" >&2; fi
  fi
  if [ "${ONLY:-}" != saige ] && ! grep -q "^$name	saige_fast	" "$RES"; then
    # shellcheck disable=SC2086
    /usr/bin/time -f "%e %U %S %M" -o "$W/t_fast" "$BIN" createSparseGRM --plinkFile="$P" --outputPrefix="$W/f_$name" --nThreads="$T" --exact ${GRM_OPTS:-} > "$OUT/${name}_fast.log" 2>&1
    F=$(ls "$W"/f_"$name"_*.sparseGRM.mtx 2>/dev/null | head -1)
    same=NA
    if [ -s "$OUT/${name}_saige.mtx" ] && [ -n "$F" ]; then
      if cmp -s "$F" "$OUT/${name}_saige.mtx" && cmp -s "$F.sampleIDs.txt" "$OUT/${name}_saige.ids"; then same=yes; else same=NO; cp "$F" "$OUT/${name}_fast.mtx"; fi
    fi
    if [ -n "$F" ]; then line saige_fast "$W/t_fast" "$F" "$same"; else echo "saige_fast failed on $name" >&2; tail -5 "$OUT/${name}_fast.log" >&2; fi
  fi
  tail -2 "$RES" | cut -f1-12
done
