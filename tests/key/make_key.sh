#!/bin/bash
# SPDX-License-Identifier: GPL-3.0-or-later
# The answer key: SAIGE itself (the image of container/original) on every line of cases.tsv,
# each case in its own R process. For a case this keeps what SAIGE wrote (expected.mtx and
# expected.ids), or, when SAIGE stopped, its exit status and the lines of its error.
#
#   bash tests/key/make_key.sh [directory of the key, default tests/key]
set -u
K=$(cd "${1:-tests/key}" && pwd)
W=$(mktemp -d)
mkdir -p "$K/sets" "$K/cases"
{ [ -x /usr/bin/python3 ] && /usr/bin/python3 "$K/make_sets.py" "$K/sets"; } || python3 "$K/make_sets.py" "$K/sets" || exit 1
for e in bed bim fam; do cp "$K/saige_example/example.$e" "$W/"; done
cp "$K"/sets/* "$W/"
n=0; bad=0
while IFS=$'\t' read -r name set threads opts; do
  case "$name" in \#*|"") continue;; esac
  d="$K/cases/$name"; mkdir -p "$d"; o="$W/out_$name"; mkdir -p "$o"
  # shellcheck disable=SC2086
  (cd /app 2>/dev/null; ${SAIGE_RUN:-pixi run} createSparseGRM.R --plinkFile="$W/$set" --outputPrefix="$o/x" --nThreads="$threads" $opts) > "$o/log.txt" 2>&1
  status=$?
  printf '%s\n' "$status" > "$d/status"
  mtx=$(ls "$o"/x_*.sparseGRM.mtx 2>/dev/null | head -1)
  if [ "$status" -eq 0 ] && [ -n "$mtx" ]; then
    cp "$mtx" "$d/expected.mtx"; cp "$mtx.sampleIDs.txt" "$d/expected.ids"
    basename "$mtx" | sed 's/^x//' > "$d/name"
  else
    grep -A3 -E "^Error" "$o/log.txt" | grep -v "^Execution halted" > "$d/error.txt"
    bad=$((bad + 1))
  fi
  n=$((n + 1))
done < "$K/cases.tsv"
echo "$n cases, $bad of them stopped by SAIGE"
R_LIBS_USER=/nonexistent bash -c 'cd /app 2>/dev/null; pixi run Rscript -e "cat(R.version.string, \"SAIGE\", as.character(packageVersion(\"SAIGE\")), \"Matrix\", as.character(packageVersion(\"Matrix\")), \"\n\")"' 2>/dev/null | tail -1 > "$K/versions.txt"
cat "$K/versions.txt"
