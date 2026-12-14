#!/usr/bin/env python3
"""Predict, from SAIGE's own files, the tests of a conditioned set-test call that the three documented errors of SAIGE 1.5.3 touch.
Keys: res.txt rows  Region|Group|max_MAF ;  singleAssoc rows  CHR|POS|MarkerID.

1. (unset values of the conditional saddlepoint approximation, binary trait; the rule of the single-variant review)
   a row of .singleAssoc.txt is affected iff Tstat_c^2/var_c > SPAcutoff^2 and (|Tstat|/sqrt(var) is NaN or <= SPAcutoff, or
   MAC <= max_MAC_for_ER);  a BURDEN cell of the region file of --r.corr=1 (the BURDEN test is made as a marker of the summed genotypes)
   by the same rule, but the region file has no Tstat: I use z = |BETA/SE| for the own test (exact when the own test ran no saddlepoint
   approximation, which is the case that matters) and |BETA_c/SE_c| > SPAcutoff for the conditional one (approximate), MAC of the cell.
2. (SKAT-O, group file WITH a weight line, a cell holding the pseudo-marker of the ultra-rare markers: Number_ultra_rare > 0):
   SAIGE multiplies that pseudo-marker's conditioning row by w0, declared in the ultra-rare block and set only without weights.
   Affected: every such cell of the region file, and the Cauchy line of its gene.
3. (quantitative trait, SKAT-O, a cell whose matrix has ONE column: Number_rare + (Number_ultra_rare > 0) == 1):
   Phi_cond = wadjVarSMat_cond[tempPos, tempPos] is a number, sum(diag(number)) = floor(number).  BETA_Burden_cond and SE_Burden_cond."""
import math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from predict import predict

def opts(args):
    spa, er, r, groupfile = 2.0, 4.0, None, ""
    for a in args.split():
        if a.startswith("--SPAcutoff="): spa = float(a.split("=")[1])
        if a.startswith("--max_MAC_for_ER="): er = float(a.split("=")[1])
        if a.startswith("--r.corr="): r = a.split("=")[1]
        if a.startswith("--groupFile="): groupfile = a.split("=", 1)[1]
    return spa, er, r, groupfile

def table(path):
    L = open(path).read().splitlines()
    h = L[0].split("\t")
    return h, [l.split("\t") for l in L[1:] if l]

def kind1_single(single_path, spa, er):
    """keys CHR|POS|MarkerID of the rows of .singleAssoc.txt"""
    ids = predict(single_path, spa, er)
    h, rows = table(single_path); ix = {n: i for i, n in enumerate(h)}
    s = set(ids)
    return {f"{r[ix['CHR']]}|{r[ix['POS']]}|{r[ix['MarkerID']]}" for r in rows if r[ix["MarkerID"]] in s}

def kind1_burden(res_path, spa, er):
    h, rows = table(res_path); ix = {n: i for i, n in enumerate(h)}
    if "Beta_Burden_c" not in h: return set()
    out = set()
    for r in rows:
        try:
            b, se, bc, sec, mac = float(r[ix["BETA_Burden"]]), float(r[ix["SE_Burden"]]), float(r[ix["Beta_Burden_c"]]), float(r[ix["seBeta_Burden_c"]]), float(r[ix["MAC"]])
        except ValueError:
            continue
        z = abs(b) / se if se > 0 else float("nan")
        zc = abs(bc) / sec if sec > 0 else 0.0
        if zc > spa and (math.isnan(z) or z <= spa or mac <= er): out.add("|".join(r[:3]))
    return out

def kind2(res_path, args):
    spa, er, r, gf = opts(args)
    if r != "0" or not gf.endswith(".w.txt"): return set()
    h, rows = table(res_path); ix = {n: i for i, n in enumerate(h)}
    if "Pvalue_cond" not in h: return set()
    out = set(); genes = set()
    for row in rows:
        if row[ix["Group"]] == "Cauchy": continue
        try: nu = float(row[ix["Number_ultra_rare"]])
        except ValueError: continue
        if nu > 0: out.add("|".join(row[:3])); genes.add(row[0])
    for row in rows:
        if row[ix["Group"]] == "Cauchy" and row[0] in genes: out.add("|".join(row[:3]))
    return out

def kind3(res_path, args, quantitative):
    spa, er, r, gf = opts(args)
    if r != "0" or not quantitative: return set()
    h, rows = table(res_path); ix = {n: i for i, n in enumerate(h)}
    if "Pvalue_cond" not in h: return set()
    out = set()
    for row in rows:
        if row[ix["Group"]] == "Cauchy": continue
        try: nr, nu = float(row[ix["Number_rare"]]), float(row[ix["Number_ultra_rare"]])
        except ValueError: continue
        if nr + (1 if nu > 0 else 0) == 1: out.add("|".join(row[:3]))
    return out
