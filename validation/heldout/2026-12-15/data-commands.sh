#!/bin/bash
set -eu
mkdir -p in
python scripts/simulate.py --n 321 --m 2650 --k 3 --fst 0.024 --related 0.25 --duplicates 0.01 --missing 0.015 --traits 2 --causal 18 --seed 615797 --out in/fit
python scripts/simulate.py --n 321 --m 1150 --k 3 --fst 0.024 --related 0.25 --duplicates 0.01 --missing 0.001 --spectrum sequencing --seed 971253 --out in/rare
python scripts/data.py
python scripts/panel.py
cp scripts/public.{bed,bim,fam} in/
python scripts/convert.py in/scan
python scripts/dose.py in
