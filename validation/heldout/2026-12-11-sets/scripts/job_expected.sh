#!/bin/bash
# Job (SAIGE image): job_expected.sh RUNNAME [regex] [parallel]
source scripts/env.sh
RUN=$1
mkdir -p $VOLDIR/expected/$RUN
bash scripts/cpuinfo.sh | tee $VOLDIR/expected/$RUN/cpu.txt
sha256sum /app/extdata/step2_SPAtests.R 2>/dev/null | tee $VOLDIR/expected/$RUN/executable.txt
python3 scripts/run_expected.py "$@" 2>&1 | tail -${TAILN:-400}
