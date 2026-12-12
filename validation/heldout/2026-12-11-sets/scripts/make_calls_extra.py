#!/usr/bin/env python3
"""Extra probe after the verdict (not in the manifest): binary SKAT-O with many carriers (genes with common variants)."""
G = "--groupFile=@G@/bim.c1.txt"
B = "--bedFile=@D@/ex.bed --bimFile=@D@/ex.bim --famFile=@D@/ex.fam"
SPF = "sp_relatednessCutoff_0.05_2000_randomMarkersUsed.sparseGRM.mtx"
SP = f"--sparseGRMFile=@M@/{SPF} --sparseGRMSampleIDFile=@M@/{SPF}.sampleIDs.txt"
def m(n, r=True):
    return f"--GMMATmodelFile=@M@/{n}/{n}.rda" + (f" --varianceRatioFile=@M@/{n}/{n}.varianceRatio.txt" if r else "")
rows = []
for mdl in ("b_cat", "b2_cat", "q_cat"):
    for maf in ("0.5", "0.1,0.5", "0.05"):
        rows.append((f"X_{mdl}_maf{maf.replace(',', '_')}", "extra", "compare",
                     f"{B} {G} {m(mdl)} --LOCO=FALSE --r.corr=0 --maxMAF_in_groupTest={maf} --MACCutoff_to_CollapseUltraRare=0 --is_output_markerList_in_groupTest=TRUE --SAIGEOutputFile=@O@/res.txt"))
rows.append(("X_b_sparse_maf05", "extra", "compare", f"{B} {G} {m('b_cat_sp')} {SP} --LOCO=FALSE --maxMAF_in_groupTest=0.5 --SAIGEOutputFile=@O@/res.txt"))
rows.append(("X_b_fast_maf05", "extra", "compare", f"{B} {G} {m('b_cat_sp')} {SP} --LOCO=FALSE --is_fastTest=TRUE --maxMAF_in_groupTest=0.5 --SAIGEOutputFile=@O@/res.txt"))
rows.append(("X_b2_maf05_er12", "extra", "compare", f"{B} {G} {m('b2_cat')} --LOCO=FALSE --maxMAF_in_groupTest=0.5 --max_MAC_for_ER=12 --SAIGEOutputFile=@O@/res.txt"))
open("calls_extra.tsv", "w").write("".join("\t".join(r) + "\n" for r in rows))
print(len(rows))
