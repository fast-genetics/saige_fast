#!/bin/bash
# Job (any image): the tool under review on every call, on 1 thread and on 8 threads
V=$VOLDIR
cp $V/saige_fast /tmp/saige_fast; chmod +x /tmp/saige_fast
sha256sum /tmp/saige_fast
bash scripts/cpuinfo.sh | tee /tmp/cpu.txt
for T in 1 8; do
  s=$(date +%s)
  python3 scripts/run_port.py /tmp/saige_fast /tmp/port_t$T $T $V/data . ${PAR:-3} > /tmp/port_t$T.log 2>&1
  echo "threads $T: $(( $(date +%s) - s )) s"
  rm -rf $V/port/t$T; mkdir -p $V/port/t$T; cp -r /tmp/port_t$T/. $V/port/t$T/
  cp /tmp/cpu.txt $V/port/t$T/cpu.txt
done
