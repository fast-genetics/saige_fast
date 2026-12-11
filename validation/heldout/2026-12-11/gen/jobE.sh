#!/bin/bash
# Job E (SAIGE's image): extra checks near the inputs that differed in the first verdict (not part of the manifest).
# Neighbouring inputs: a duplicated ID elsewhere, at the end; matrices cut at other places; blank lines at other places;
# CRLF; no final newline. Each is run with SAIGE (one thread) and with the binary $SAIGE_FAST_BIN, and compared.
set -u
W=/work
V=$REVIEW_ROOT/set
SET=/tmp/set; mkdir -p $SET; cd $SET
cp -r $V/in $V/model . ; cp $W/calls.tsv $W/calls1.tsv .
export RCPP_PARALLEL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OPENBLAS_CORETYPE=Haswell OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 - <<'EOF'
import os
I = "in"
ids = open(f"{I}/sp_a.ids.txt").read().split("\n")[:-1]
mtx = open(f"{I}/sp_a.mtx", "rb").read()
L = mtx.split(b"\n")
def w(name, text, mode="w"):
    open(f"{I}/x_{name}", mode).write(text)
def ids_with(f): return "\n".join(f(list(ids))) + "\n"
d = list(ids); d[500] = d[3]; w("dup_mid.ids", "\n".join(d) + "\n")
d = list(ids); d[-1] = d[0]; w("dup_last.ids", "\n".join(d) + "\n")
d = list(ids); d[1] = d[0]; d[2] = d[0]; w("dup_triple.ids", "\n".join(d) + "\n")
w("blank_end.ids", "\n".join(ids) + "\n\n")
w("blank_two_end.ids", "\n".join(ids) + "\n\n\n")
w("blank_start.ids", "\n" + "\n".join(ids) + "\n")
w("blank_mid.ids", "\n".join(ids[:500] + [""] + ids[500:]) + "\n")
w("blank_spaces.ids", "\n".join(ids[:10] + ["   "] + ids[10:]) + "\n")
w("crlf.ids", "\r\n".join(ids) + "\r\n")
w("nonl.ids", "\n".join(ids))
w("one_extra.ids", "\n".join(ids + ["nobody_extra"]) + "\n")
w("trailing_space.ids", "\n".join(i + " " for i in ids) + "\n")
body = [i for i, l in enumerate(L) if not l.startswith(b"%")][0]
def cut_lines(k): return b"\n".join(L[:body + 1 + k]) + b"\n"
open(f"{I}/x_cut_lines_half.mtx", "wb").write(cut_lines(900))            # cut at a line boundary
open(f"{I}/x_cut_lines_all_but1.mtx", "wb").write(cut_lines(1785))
open(f"{I}/x_cut_header_only.mtx", "wb").write(cut_lines(0))
open(f"{I}/x_cut_mid_early.mtx", "wb").write(mtx[: len(mtx) // 5 + 3])      # inside a line, early
open(f"{I}/x_cut_mid_late.mtx", "wb").write(mtx[:-4])                        # inside the last line
open(f"{I}/x_cut_no_final_nl.mtx", "wb").write(mtx.rstrip(b"\n"))            # complete, no final newline
open(f"{I}/x_blank_end.mtx", "wb").write(mtx + b"\n\n")                      # blank lines at the end
open(f"{I}/x_blank_mid.mtx", "wb").write(b"\n".join(L[:body + 5] + [b""] + L[body + 5:]))
open(f"{I}/x_extra_line.mtx", "wb").write(mtx + b"5 3 0.1\n")                # one more entry than the size line says
open(f"{I}/x_comment_mid.mtx", "wb").write(b"\n".join(L[:body + 5] + [b"% a comment"] + L[body + 5:]))
open(f"{I}/x_crlf.mtx", "wb").write(mtx.replace(b"\n", b"\r\n"))
EOF
IDS="dup_mid dup_last dup_triple blank_end blank_two_end blank_start blank_mid blank_spaces crlf nonl one_extra trailing_space"
MTX="cut_lines_half cut_lines_all_but1 cut_header_only cut_mid_early cut_mid_late cut_no_final_nl blank_end blank_mid extra_line comment_mid crlf"
: > calls_x.tsv
for i in $IDS; do printf 'x_ids_%s\tqF\tdefault\t--bedFile=in/hard.bed --bimFile=in/hard.bim --famFile=in/hard.fam --chrom=1 --LOCO=TRUE --sparseGRMFile=in/sp_a.mtx --sparseGRMSampleIDFile=in/x_%s.ids\tfixed\n' $i $i >> calls_x.tsv; done
for m in $MTX; do printf 'x_mtx_%s\tqF\tdefault\t--bedFile=in/hard.bed --bimFile=in/hard.bim --famFile=in/hard.fam --chrom=1 --LOCO=TRUE --sparseGRMFile=in/x_%s.mtx --sparseGRMSampleIDFile=in/sp_a.ids.txt\tfixed\n' $m $m >> calls_x.tsv; done
# the same with the fast test and a binary model, for two of them
printf 'x_ids_dup_mid_bF_fast\tbF\tdefault\t--vcfFile=in/v1.vcf.gz --vcfFileIndex=in/v1.vcf.gz.csi --vcfField=DS --chrom=2 --LOCO=TRUE --sparseGRMFile=in/sp_a.mtx --sparseGRMSampleIDFile=in/x_dup_mid.ids --is_fastTest=TRUE\tfixed\n' >> calls_x.tsv
printf 'x_mtx_cut_lines_half_bF_fast\tbF\tdefault\t--vcfFile=in/v1.vcf.gz --vcfFileIndex=in/v1.vcf.gz.csi --vcfField=DS --chrom=2 --LOCO=TRUE --sparseGRMFile=in/x_cut_lines_half.mtx --sparseGRMSampleIDFile=in/sp_a.ids.txt --is_fastTest=TRUE\tfixed\n' >> calls_x.tsv
cp calls.tsv calls_main.tsv; cp calls_x.tsv calls.tsv
JOBS=6 bash $W/gen/run_calls.sh saige $SET ex_saige
JOBS=6 SAIGE_FAST_BIN=$SAIGE_FAST_BIN bash $W/gen/run_calls.sh port $SET ex_port 1
python3 $W/gen/compare.py ex_saige ex_port calls_x.tsv
echo "--- SAIGE: exit status and lines, then the port's"
paste <(cut -f1,2,4 ex_saige/results.tsv) <(cut -f2,4 ex_port/results.tsv)
mkdir -p $OUT/ex_saige $OUT/ex_port; cp ex_saige/results.tsv ex_saige/*.log $OUT/ex_saige/; cp ex_port/results.tsv ex_port/*.log $OUT/ex_port/
