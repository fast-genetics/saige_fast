#!/bin/bash
# Job (SAIGE image): job_expected.sh RUNNAME [regex] [parallel]   (exit 99 on a processor that is not allowed)
bash scripts/gate.sh || exit 99
source scripts/env.sh
RUN=$1
mkdir -p $VOLDIR/expected/$RUN
bash scripts/cpuinfo.sh | tee $VOLDIR/expected/$RUN/cpu.txt
sha256sum /app/extdata/step2_SPAtests.R 2>/dev/null | tee $VOLDIR/expected/executable.txt
python3 scripts/run_expected.py "$@" 2>&1 | tail -${TAILN:-300}
