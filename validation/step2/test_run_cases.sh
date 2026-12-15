#!/bin/bash
# Exercise the comparison and its exit status on the bundled key. Needs saige_fast on PATH.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
key=$here/../../tests/key/step12
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
export TMPDIR=$work CASES=$here/cases_small_sets_cond.txt CORR=$here/corrected_rows_small_sets_cond.tsv
export FILESET=$key/small SETS=$key/s2g/groups
cp -r "$key/s2gc" "$work/ref"

run() {
    bash "$here/run_cases.sh" fast "$key" "$key/s1" "$work/ref" 2 "$1"
}
expect_failure() {
    if run "$1" > "$work/log" 2>&1; then
        cat "$work/log" >&2
        echo "Unexpected success for $1" >&2
        exit 1
    fi
    grep -F "$2" "$work/log" || { cat "$work/log" >&2; exit 1; }
}

# The real run must recognise 34 Phi_cond notices, 12 Cauchy lines and one marker.
run '^gc_b_skato[[:space:]]' | grep -F '47 notices'
# Drop just one Phi_cond entry. It must fail even though every other notice matches.
awk -F '\t' '$1 == "gc_b_skato" && $3 ~ /^skatophi / && !dropped++ {next} {print}' "$CORR" > "$work/short.tsv"
CORR=$work/short.tsv expect_failure '^gc_b_skato[[:space:]]' '47 notices, expected 46'

# --exact must stop at the predicted marker and leave only prefixes of the key files.
sed -n '/^gc_b_burden[[:space:]]/s/$/ --exact=TRUE/p' "$CASES" > "$work/exact.txt"
CASES=$work/exact.txt run '^gc_b_burden[[:space:]]' | grep -F 'exact mode stopped at rs1_72'

# One bad case must fail a parallel batch, including differences in companion files.
printf 'extra\n' >> "$work/ref/gc_b_burden.txt.index"
expect_failure '^gc_[bq]_burden[[:space:]]' 'gc_b_burden.txt.index'
printf 'extra\n' >> "$work/ref/gc_q_burden.txt"
expect_failure '^gc_q_burden[[:space:]]' 'gc_q_burden.txt, line'
printf '1\n' > "$work/ref/gc_q_burden.exit"
expect_failure '^gc_q_burden[[:space:]]' 'exit 0 (SAIGE 1)'
expect_failure '^no_such_case$' 'No cases selected'

# The older single-marker key records only nonzero exits.
CASES=$here/cases_small.txt CORR= bash "$here/run_cases.sh" fast "$key" "$key/s1" "$key/s2" 1 '^sb_default[[:space:]]'
