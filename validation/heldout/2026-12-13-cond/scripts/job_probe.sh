#!/bin/bash
# probe job: SAIGE (gated) and the port on calls_extra.tsv
V=$VOLDIR
if [ "$1" = saige ]; then bash scripts/gate.sh || exit 99; source scripts/env.sh; CALLS=calls_extra.tsv python3 scripts/run_expected.py probe . 2 | tail -5; cat $V/expected/probe/results.tsv | cut -c1-200
else cp $BINARY /tmp/sf; chmod +x /tmp/sf; CALLS=calls_extra.tsv python3 scripts/run_port.py /tmp/sf /tmp/pp 1 $V/data . 2 | tail -3; mkdir -p $V/port/probe; cp -r /tmp/pp/. $V/port/probe/; fi
