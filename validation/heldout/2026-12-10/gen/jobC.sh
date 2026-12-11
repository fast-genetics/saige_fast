#!/bin/bash
# Job C (the verdict): saige_fast on every call with 1 and 8 threads, compared with SAIGE's expected output.
# Also shows that the comparison can fail (one byte of one expected file changed).
set -u
W=${W:-$(cd "$(dirname "$0")/.." && pwd)}   # the directory with calls.tsv and gen/
OUT=${OUT:-$PWD}                              # where the job leaves its small results
V=${SET_DIR:?set SET_DIR to the directory of the set (an absolute path)}
SET=/tmp/set; mkdir -p $SET; cp -r $V/in $V/model $V/expected $SET/; cp $W/calls.tsv $SET/
BIN=$(command -v "${SAIGE_FAST_BIN:-saige_fast}")   # the binary under review
sha256sum $BIN
( cd $SET && sha256sum -c <(grep -E ' (in|model|expected)/' $W/manifest_files.sha256) --quiet ) && echo "inputs and expected outputs match the manifest"
bash $W/gen/run_calls.sh port $SET port_t1 1 > /dev/null
bash $W/gen/run_calls.sh port $SET port_t8 8 > /dev/null
echo "== first run, 1 thread"; python3 $W/gen/compare.py $SET/expected $SET/port_t1 $SET/calls.tsv
echo "== first run, 8 threads"; python3 $W/gen/compare.py $SET/expected $SET/port_t8 $SET/calls.tsv
echo "== 1 thread vs 8 threads"; python3 $W/gen/compare.py $SET/port_t1 $SET/port_t8 $SET/calls.tsv
echo "== negative control: one byte of expected/bgen_q_c1.txt changed"
cp -r $SET/expected $SET/expected_tampered
python3 - <<EOF
p = "$SET/expected_tampered/bgen_q_c1.txt"
b = bytearray(open(p, "rb").read()); k = len(b) // 2
while chr(b[k]) not in "0123456789": k += 1
b[k] = ord("7") if b[k] != ord("7") else ord("3"); open(p, "wb").write(b)
EOF
python3 $W/gen/compare.py $SET/expected_tampered $SET/port_t1 $SET/calls.tsv | grep -E 'calls identical|bgen_q_c1'
mkdir -p $V/../verdict; cp -r $SET/port_t1 $SET/port_t8 $V/../verdict/ 2>/dev/null
cp $SET/port_t1/results.tsv $OUT/results_port_t1.tsv; cp $SET/port_t8/results.tsv $OUT/results_port_t8.tsv
tar czf $OUT/port_logs.tgz -C $SET port_t1 port_t8
echo DONE
