#!/usr/bin/env python3
"""Predict, from SAIGE's own result file, which rows of a conditioned single-variant test of a BINARY trait have a
conditional p-value from values that SAIGE never set (SAIGE_test.cpp, getMarkerPval): the conditional saddlepoint approximation
runs when stat_c = Tstat_c^2 / var_c > SPAcutoff^2, and reads m1, NAmu, NAsigma, gNA, gNB, muNA, muNB, tol1 and
p_iIndexComVecSize, which are set only inside the marker's OWN saddlepoint branch.  That branch is entered when
StdStat = |Tstat| / sqrt(var) > SPAcutoff, is not NaN, and the marker is not given to the exact test (MAC <= max_MAC_for_ER).
So the row is affected iff  stat_c > SPAcutoff^2  and  (StdStat is NaN or <= SPAcutoff or MAC <= max_MAC_for_ER).
MAC = min(AC_Allele2, 2 N - AC_Allele2), N = N_case + N_ctrl.
   predict.py RES.txt [SPAcutoff=2] [max_MAC_for_ER=4]  -> prints the MarkerIDs"""
import sys, math

def predict(path, spa=2.0, er=4.0):
    L = open(path).read().splitlines()
    if not L: return []
    h = L[0].split("\t")
    if "Tstat_c" not in h or "N_case" not in h: return []          # not conditioned
    ix = {n: i for i, n in enumerate(h)}
    out = []
    for l in L[1:]:
        f = l.split("\t")
        try:
            T, V = float(f[ix["Tstat"]]), float(f[ix["var"]])
            Tc, Vc = float(f[ix["Tstat_c"]]), float(f[ix["var_c"]])
            ac = float(f[ix["AC_Allele2"]]); n = int(f[ix["N_case"]]) + int(f[ix["N_ctrl"]])
        except ValueError:
            continue
        mac = min(ac, 2 * n - ac)
        std = abs(T) / math.sqrt(V) if V > 0 else float("nan")
        statc = Tc * Tc / Vc if Vc > 2.2250738585072014e-308 else 0.0
        if not (statc > spa * spa): continue
        if math.isnan(std) or std <= spa or mac <= er:
            out.append(f[ix["MarkerID"]])
    return out

def args_of(args):
    spa, er = 2.0, 4.0
    for a in args.split():
        if a.startswith("--SPAcutoff="): spa = float(a.split("=")[1])
        if a.startswith("--max_MAC_for_ER="): er = float(a.split("=")[1])
    return spa, er

if __name__ == "__main__":
    spa = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0
    er = float(sys.argv[3]) if len(sys.argv) > 3 else 4.0
    print("\n".join(predict(sys.argv[1], spa, er)))
