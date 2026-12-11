#!/bin/bash
# Job B2 (SAIGE 1.5.3's pinned image): derived inputs, then the expected output of every step 2 call (SAIGE, one thread),
# a part of them twice. Reads $REVIEW_ROOT/set/{in,exp1}; writes set/{model,in,exp2,exp2_repeat}.
set -u
W=/work
V=$REVIEW_ROOT/set
SET=/tmp/set; mkdir -p $SET/model; cp -r $V/in $SET/in; cd $SET
cp $V/exp1/model/*.rda $V/exp1/model/*.varianceRatio.txt model/ 2>/dev/null
cp $W/gen/calls.py .; python3 calls.py
python3 $W/gen/derive_inputs.py $SET
ls model | wc -l
JOBS=7 bash $W/gen/run_calls.sh saige $SET exp2
REPEAT='^(bed_qF|bed_bF_fast|bed_qSc|bed_bS_fast_vr|vcf_bF_fast|pgen_qFc_fast|bgen_bS|sav_qF_fast|rnd0[0-5].*|mat_c_permuted_ids_qF|mat_sub_qF|bed_qP_nomat_fast_noadj|opt_er8_qF|opt_rc2_bF|bed_qFn_fast|bed_bFc|bed_qFc3_fast|savgt_bFc|vcfgt_qS|bed_bSs_fast_noadj)$'
JOBS=7 bash $W/gen/run_calls.sh saige $SET exp2_repeat "$REPEAT"
# summary: exit statuses and the last line of the log of every call that stopped
awk -F'\t' '{c[$2]++} END{for(k in c) print "exit " k ": " c[k]}' exp2/results.tsv
awk -F'\t' '$3=="ABSENT"{n++} END{print n " calls without a result file"}' exp2/results.tsv
for f in $(awk -F'\t' '$2!=0{print $1}' exp2/results.tsv); do echo "== $f: $(grep -v '^$' exp2/$f.log | tail -1 | cut -c1-200)"; done > $OUT/stops.txt
# every call once more: the first run of the whole set (an older run, with a runner that started too many calls at once)
OLD=$(ls -d $V/old_exp2_[0-9]* 2>/dev/null | sort | tail -1)
if [ -n "$OLD" ] && [ -f $OLD/results.tsv ]; then
  nd=0; for id in $(cut -f1 exp2/results.tsv); do
    a=$(awk -F'\t' -v i=$id '$1==i{print $2"\t"$3}' exp2/results.tsv); b=$(awk -F'\t' -v i=$id '$1==i{print $2"\t"$3}' $OLD/results.tsv)
    [ -z "$b" ] && continue
    [ "$a" = "$b" ] || { nd=$((nd+1)); echo "OLD RUN DIFFERS: $id"; }
  done; echo "calls also in the older full run, compared with it: $nd differ"
fi
# repeats
n=0; d=0
while IFS=$'\t' read -r id ec h nl s; do
  n=$((n+1)); g=$(awk -F'\t' -v i=$id '$1==i{print $2"\t"$3}' exp2/results.tsv)
  [ "$g" = "$ec	$h" ] || { d=$((d+1)); echo "REPEAT DIFFERS: $id"; }
done < exp2_repeat/results.tsv
echo "repeats: $n calls twice, $d differ"
mkdir -p $V/model $V/exp2 $V/exp2_repeat
cp model/* $V/model/; cp in/sp_dup.ids.txt in/sp_unk.ids.txt in/sp_blank.ids.txt in/sp_trunc.mtx in/sp_empty.mtx in/sp_shift.mtx $V/in/
cp -r exp2/. $V/exp2/; cp -r exp2_repeat/. $V/exp2_repeat/
cp calls.tsv $OUT/; cp exp2/results.tsv $OUT/results_saige.tsv; cp exp2_repeat/results.tsv $OUT/results_saige_repeat.tsv
echo DONE
