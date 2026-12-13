#!/bin/bash
# Job (any image with python3): the data of the conditioning set = a copy of the cohort and models of the Firth set, plus input lists
set -e
S=$FIRTHDIR/data; V=$VOLDIR
mkdir -p $V
[ -d $V/data ] && mv $V/data $V/data_prev_$(date +%s) || true
cp -r $S $V/data
cp $FIRTHDIR/data/ex.markers.tsv $V/data/ex.markers.tsv
python3 scripts/make_extra.py $V/data
ls $V/data | head -80
