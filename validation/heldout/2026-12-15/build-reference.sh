#!/bin/bash
# Run from a fresh copy of review with prepared inputs and both container roots available
# to the single/original launchers, or expose one version at a time.
set -eu
ulimit -c 0
case "$1" in
151)
  mkdir -p ../root151/review
  python scripts/oracle.py
  mkdir -p ref probe
  cp -r expect/G* ref/
  cp -r expect/Gbase probe/
  PYTHONPATH=scripts python -c "from models import aux; aux()"
  ;;
153)
  mkdir -p ../root153/review
  sha256sum ../root153/usr/local/bin/step[12]* ../root153/app/.pixi/envs/default/lib/R/library/SAIGE/libs/SAIGE.so ../root153/app/.pixi/envs/default/bin/Rscript > sha153
  gcc -shared -fPIC -O2 scripts/fork.c -o scripts/fork.so
  python scripts/serial.py
  python scripts/extreme.py
  python scripts/dosage.py
  python scripts/api.py
  python scripts/campaign.py
  python scripts/freeze.py
  sha256sum candidate.json
  ;;
*) echo 'Choose image 151 or 153'; exit 1;;
esac
