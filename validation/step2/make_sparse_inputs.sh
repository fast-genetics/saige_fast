#!/bin/bash
# Files derived from a sparse relationship matrix of SAIGE for the cases with $SP
# (validation/step2/cases_sparse.txt; on the matrix of the bundled answer key, cases_small_sparse.txt
# and validation/step1/cases_small_odd.txt):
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
# damaged files of the matrix (with the IDs of $G.sampleIDs.txt, or with the matrix $G):
# the file cut at the first entry off the diagonal from the middle of the entries on,
# - trunc_x: after its column (R reads the value as NA), trunc_i: after its row (R stops),
#   trunc_line: before it, at the end of a line (fewer entries than the header says);
# - truncdiag: the same with the first entry on the diagonal from the middle on;
# - moreentries: two entries after the last one the header counts
nz=$(awk 'NR == 1 { next } /^%/ { next } { print $3; exit }' "$G")
at() { awk -v h=$((nz / 2)) -v d="$1" 'NR == 1 { next } /^%/ && !s { next } !s { s = 1; next } { e++ } e >= h && (($1 == $2) == d) { print e; exit }' "$G"; }
cut_mm() {
  awk -v t="$1" -v how="$2" 'NR == 1 { print; next } /^%/ && !s { print; next } !s { s = 1; print; next }
    { e++ } e < t { print; next } { if (how == "ij") printf "%s %s ", $1, $2; else if (how == "i") printf "%s ", $1; exit }' "$G"
}
off=$(at 0); dg=$(at 1)
cut_mm "$off" ij > "$D/trunc_x.mtx"
cut_mm "$off" i > "$D/trunc_i.mtx"
cut_mm "$off" "" > "$D/trunc_line.mtx"
cut_mm "$dg" ij > "$D/truncdiag.mtx"
( cat "$G"; printf "2 1 0.9\n5 5 7\n" ) > "$D/moreentries.mtx"
# damaged files of the sample IDs (with the matrix $G): the second ID replaced by the first;
# a blank line after the tenth ID; a blank line at the end
awk 'NR == 1 { a = $0 } NR == 2 { print a; next } { print }' "$I" > "$D/dup.ids.txt"
awk '{ print } NR == 10 { print "" }' "$I" > "$D/blank.ids.txt"
( cat "$I"; echo ) > "$D/blankend.ids.txt"
# one sample more in the matrix (without entries) whose ID is that of the fifth sample
awk -v n="$n" 'NR == 1 { print; next } /^%/ && !s { print; next } !s { s = 1; print n + 1, n + 1, $3; next } { print }' "$G" > "$D/dupx.mtx"
( cat "$I"; sed -n 5p "$I" ) > "$D/dupx.ids.txt"
# entries that are there more than once (R adds them up in the order of the file, before the
# cut-off): the first diagonal entry once more (0.5); three new pairs of unrelated samples, the
# first with 0.1, 0.2, 0.3 (the sum depends on the order), the second with -0.05 and 0.1 (the
# sum is above 0 and below 0.06, the parts are not), the third with 0.25 and -0.25 (the sum is 0)
awk -v n="$n" 'NR == 1 { print; next } /^%/ && !s { print; next } !s { s = 1; nz = $3; next } { e[$1 " " $2] = 1; l[++m] = $0 }
  END { for (a = n; a > 100 && k < 3; a--) if (!((a " " (a - 100)) in e)) p[++k] = a " " (a - 100)
        if (k < 3) exit 1
        print n, n, nz + 8; for (t = 1; t <= m; t++) print l[t]
        print "1 1 0.5"; print p[1], "0.1"; print p[2], "-0.05"; print p[1], "0.2"; print p[3], "0.25"; print p[2], "0.1"; print p[1], "0.3"; print p[3], "-0.25" }' "$G" > "$D/dupsum.mtx"
# no ID of the matrix among the samples of a model
sed 's/^/x/' "$I" > "$D/xids.ids.txt"
ls -l "$D"
