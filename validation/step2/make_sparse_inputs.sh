#!/bin/bash
# Files derived from a sparse relationship matrix of SAIGE for the step 2 cases with $SP
# (cases_sparse.txt):
#   make_sparse_inputs.sh <matrix .mtx (its sample IDs beside it)> <output directory>
set -eu
G=$1; D=$2; mkdir -p "$D"
T=$(mktemp)
I=$G.sampleIDs.txt
n=$(grep -c "" "$I")
# the samples in the opposite order (the matrix stays a lower triangle)
awk -v n="$n" 'NR == 1 { print; next } /^%/ { print; next } !s { s = 1; print; next }
  { i = n + 1 - $1; j = n + 1 - $2; if (i < j) { t = i; i = j; j = t } print i, j, $3 }' "$G" > "$D/perm.mtx"
awk '{ a[NR] = $0 } END { for (k = NR; k >= 1; k--) print a[k] }' "$I" > "$D/perm.mtx.sampleIDs.txt"
# the first 900 samples only: fewer than a model of all samples has
awk 'NR == 1 { next } /^%/ { next } !s { s = 1; next } $1 <= 900 && $2 <= 900 { print $1, $2, $3 }' "$G" > "$T"
( sed -n 1p "$G"; echo "900 900 $(grep -c "" "$T")"; cat "$T" ) > "$D/first900.mtx"
sed -n 1,900p "$I" > "$D/first900.mtx.sampleIDs.txt"
# five more samples than the fileset has, unrelated to everyone
awk -v n="$n" 'NR == 1 { print; next } /^%/ { print; next } !s { s = 1; print $1 + 5, $2 + 5, $3 + 5; next } { print }
  END { for (k = 1; k <= 5; k++) print n + k, n + k, 1 }' "$G" > "$D/more.mtx"
( cat "$I"; for k in 1 2 3 4 5; do echo "extra$k"; done ) > "$D/more.mtx.sampleIDs.txt"
# both triangles written out (a "general" matrix)
awk 'NR == 1 { next } /^%/ { next } !s { s = 1; next } { print $1, $2, $3; if ($1 != $2) print $2, $1, $3 }' "$G" > "$T"
( sed -n 1p "$G" | sed 's/symmetric/general/'; echo "$n $n $(grep -c "" "$T")"; cat "$T" ) > "$D/general.mtx"
cat "$I" > "$D/general.mtx.sampleIDs.txt"
# a matrix without three of its diagonal entries
awk -v n="$n" 'NR == 1 { next } /^%/ { next } !s { s = 1; next } !($1 == $2 && ($1 == 3 || $1 == int(n / 2) || $1 == n - 2)) { print $1, $2, $3 }' "$G" > "$T"
( sed -n 1p "$G"; echo "$n $n $(grep -c "" "$T")"; cat "$T" ) > "$D/nodiag.mtx"
cat "$I" > "$D/nodiag.mtx.sampleIDs.txt"
# variance ratio files of one column, as SAIGE wrote them before 1.0.6
echo "0.95" > "$D/onecol.txt"
printf "0.9\n0.95\n" > "$D/onecol2.txt"
# a ratio file with the rows "sparse" and "null" but no "null_noXadj"
printf "0.97 sparse 1\n0.95 null 1\n" > "$D/noxadj.txt"
ls -l "$D"
