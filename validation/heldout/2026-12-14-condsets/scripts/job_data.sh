#!/bin/bash
# Job (any image with python3): data of the set = a copy of the data of the conditioning set, plus the group files with weights
set -e
S=$CONDDIR/data; V=$VOLDIR
mkdir -p $V
[ -d $V/data ] && mv $V/data $V/data_prev_$(date +%s) || true
cp -r $S $V/data
python3 scripts/make_groups.py $V/data
ls $V/data/groups | head -100
