#!/usr/bin/env python3
"""Probe after the verdict (not in the manifest): --exact must keep the chunks finished before the first unset row.
In the manifest calls the first such row is among the first 24 markers, so no chunk was finished.  Here an include list
holds the first 1100 markers of the file without the predicted unset rows, then every later marker, so the first unset row
comes after 1000 markers (--markers_per_chunk=1000).
   make_probe_exact.py DATA_DIR EXPECTED_RUN1 OUT_IDS OUT_CALLS"""
import sys, csv, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from predict import predict
D, E, OUTIDS, OUTCALLS = sys.argv[1:5]
rows = list(csv.DictReader(open(f"{D}/ex.markers.tsv"), delimiter="\t"))
pred = set(predict(f"{E}/A_n3_b3_off0/res.txt"))
ids = [r["bim_id"] for r in rows if int(r["idx"]) < 1100 and r["bim_id"] not in pred] + [r["bim_id"] for r in rows if int(r["idx"]) >= 1100]
open(OUTIDS, "w").write("".join(i + "\n" for i in ids))
base = ("--bedFile=@D@/ex.bed --bimFile=@D@/ex.bim --famFile=@D@/ex.fam --GMMATmodelFile=@M@/b3_off0/b3_off0.rda "
        "--varianceRatioFile=@M@/b3_off0/b3_off0.varianceRatio.txt --LOCO=FALSE --condition=1:16244:A:C,1:2443:A:C,1:2813:A:C "
        "--idstoIncludeFile=@D@/cond_ids_probe_late.txt --markers_per_chunk=1000 --SAIGEOutputFile=@O@/res.txt")
with open(OUTCALLS, "w") as f:
    f.write(f"X_late_default\tprobe\tcompare\t{base}\n")
    f.write(f"X_late_exact\tprobe\texact\t{base} --exact\n")
print(len(ids), "ids;", len(pred), "predicted rows in the call A_n3_b3_off0; first predicted not in the list:", len([p for p in pred if p not in set(ids)]))
