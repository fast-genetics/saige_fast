#!/usr/bin/env python3
"""The rows of SAIGE's conditioned result files whose conditional saddlepoint approximation
SAIGE 1.5.3 computes from values it never set for the marker, found from SAIGE's own files:

    corrected_rows.py <case list> <directory of SAIGE's result files>  >  corrected_rows.tsv

A row of a binary trait is listed where the conditional statistic Tstat_c^2 / var_c is above
SPAcutoff^2 while the unconditional test ran no saddlepoint approximation: its standardised
statistic |Tstat| / sqrt(var) is at most SPAcutoff or NaN, or the exact test took it (a minor
allele count of at most --max_MAC_for_ER with the statistic above the cut-off). saige_fast
corrects exactly these rows (docs/SAIGE_NOTES.md, section 14); its tests require the list.
Output: case, line of the result file (the header is line 1), MarkerID. Computed from the
printed numbers, so a row whose statistic lies within the printing precision of the cut-off
could be misplaced; the tests would then show it.
"""
import os
import re
import sys


def opts_of(case_list):
    cases = {}
    for ln in open(case_list):
        if ln.startswith('#') or not ln.strip():
            continue
        w = ln.rstrip('\n').split('\t')
        cases[w[0]] = w[2] if len(w) > 2 else ''
    return cases


def main():
    cases = opts_of(sys.argv[1])
    d = sys.argv[2]
    print('case\tline\tMarkerID')
    for name in sorted(cases):
        f = os.path.join(d, name + '.txt')
        if not os.path.exists(f):
            continue
        opts = cases[name]
        m = re.search(r'--SPAcutoff=([0-9.eE+-]+)', opts)
        cut = float(m.group(1)) if m else 2.0
        m = re.search(r'--max_MAC_for_ER=([0-9.eE+-]+)', opts)
        max_er = float(m.group(1)) if m else 4.0
        lines = open(f).read().splitlines()
        if not lines:
            continue
        h = lines[0].split('\t')
        if 'p.value.NA_c' not in h:
            continue
        ix = {k: i for i, k in enumerate(h)}
        for k, ln in enumerate(lines[1:], start=2):
            v = ln.split('\t')
            t, var = float(v[ix['Tstat']]), float(v[ix['var']])
            tc, varc = float(v[ix['Tstat_c']]), float(v[ix['var_c']])
            ac = float(v[ix['AC_Allele2']])
            n = float(v[ix['N_case']]) + float(v[ix['N_ctrl']])
            mac = min(ac, 2 * n - ac)
            std = abs(t) / var ** 0.5 if var > 0 else float('nan')
            stat_c = tc * tc / varc if varc > 0 else 0.0
            nan = std != std
            exact_test = mac <= max_er and (std > cut or nan)
            if stat_c > cut * cut and (nan or std <= cut or exact_test):
                print(f'{name}\t{k}\t{v[ix["MarkerID"]]}')


if __name__ == '__main__':
    main()
