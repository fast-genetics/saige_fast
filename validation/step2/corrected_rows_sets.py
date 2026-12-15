#!/usr/bin/env python3
"""The corrected tests of the set-test cases conditioned on markers (cases_sets_cond.txt):

    corrected_rows_sets.py <case list> <SAIGE's files> <saige_fast's files> <SETS> <IN>  >  corrected_rows_sets_cond.tsv

Output: case, line, id, file (txt: the region file; singleAssoc: .singleAssoc.txt), in the order
saige_fast announces the tests (its lines Note:, which follow SAIGE's order of work), for
run_cases.sh (CORR) and the tests. The id is the MarkerID of a single-variant row, "burden
<region> <group> <cut-off>" for a BURDEN test, "skato ..." for a SKAT-O test whose conditioning
holds the ultra-rare markers' pseudo-marker with the weights of the group file, "skatobeta ..."
for a conditional SKAT-O test of one marker of a quantitative trait (its BURDEN effect),
"skatophi ..." for a conditional SKAT-O test of more than one marker of a binary trait (Phi_cond
as SAIGE 1.5.4 computes it; a line can be named both "skato" and "skatophi"), and
"burdencauchy <region>" and "skatocauchy <region>" for the Cauchy line of a region that combines
a corrected BURDEN or SKAT-O test. Every line saige_fast changes is named by a line Note: of its
own: a cell that repeats a corrected test (R and SAIGE's C++ code fill a cut-off above the largest
frequency of an annotation with the result of the cell before) as well. The cut-off of a cell is
the text of the region file. A case named <base>_exact takes the tests of <base> (the same options
with --exact), less the SKAT-O tests, where --exact gives SAIGE's values.

Checked against SAIGE's own files, independently of saige_fast:
* the rows of .singleAssoc.txt, by the rule of corrected_rows.py (a binary trait, the conditional
  statistic above SPAcutoff^2, the unconditional one at most SPAcutoff or NaN or taken by the exact
  test: a minor allele count of at most --max_MAC_for_ER, for a pseudo-marker of ultra-rare markers
  only without the weights of the group file or with weights that are all 1);
* a SKAT-O test must hold ultra-rare markers (Number_ultra_rare > 0) and the case a group file with
  weights (or --is_no_weight_in_groupTest=TRUE);
* a "skatobeta" test must be of one marker (Number_rare plus 1 for ultra-rare markers is 1);
* a "skatophi" test must be of a binary trait and of more than one marker;
* and the other way round, from SAIGE's region file alone: with weights from the group file every
  SKAT-O cell with ultra-rare markers must be named "skato" (weights that are not all 0: with
  weights all 0 SAIGE takes the beta weights, and sets the weight it otherwise leaves unset), and the Cauchy line of its region
  "skatocauchy"; for a quantitative trait every SKAT-O cell of one marker must be named
  "skatobeta"; for a binary trait every SKAT-O cell of more than one marker must be named
  "skatophi", and the Cauchy line of its region "skatocauchy"; the Cauchy line of a region with a named BURDEN test must be named "burdencauchy",
  and so must every cell of the region that repeats that test (the same conditional columns, the
  same group, after it).
The BURDEN tests cannot be: SAIGE's region file holds no statistic of the unconditional test; they
are saige_fast's, by the same rule in the same code as the rows. A disagreement is printed on
standard error, and the exit status is then 1.
"""
import os
import re
import sys


def cases_of(path):
    out = []
    for ln in open(path):
        if ln.startswith('#') or not ln.strip():
            continue
        w = ln.rstrip('\n').split('\t')
        out.append((w[0], w[2] if len(w) > 2 else ''))
    return out


def opt(opts, key, default):
    m = re.search(r'--' + re.escape(key) + r'=(\S+)', opts)
    return m.group(1) if m else default


def group_weights(path):
    """{region: [weights]} of a group file with weights; {} without."""
    lines = [ln.split() for ln in open(path) if ln.strip()]
    out = {}
    if len(lines) >= 3 and len(lines[0]) > 1 and lines[0][1] == 'var' and len(lines) > 2 and lines[2][1] == 'weight':
        for k in range(0, len(lines) - 2, 3):
            out[lines[k][0]] = [float(x) for x in lines[k + 2][2:]]
    return out


def notes_of(log):
    out = []
    for ln in open(log, errors='replace'):
        m = re.match(r'Note: marker (.*): the conditional saddlepoint approximation is made', ln)
        if m:
            out.append(m.group(1))
            continue
        m = re.match(r'Note: the BURDEN test of (.*): the conditional saddlepoint approximation is made', ln)
        if m:
            out.append('burden ' + m.group(1))
            continue
        m = re.match(r'Note: the BURDEN test of (\S+) Cauchy NA: the Cauchy combination', ln)
        if m:
            out.append('burdencauchy ' + m.group(1))
            continue
        m = re.match(r'Note: the SKAT-O test of (\S+) Cauchy NA: the Cauchy combination', ln)
        if m:
            out.append('skatocauchy ' + m.group(1))
            continue
        m = re.match(r'Note: the SKAT-O test of (.*): the pseudo-marker of the ultra-rare markers', ln)
        if m:
            out.append('skato ' + m.group(1))
            continue
        m = re.match(r'Note: the SKAT-O test of (.*): BETA_Burden_cond and SE_Burden_cond are Score/Phi', ln)
        if m:
            out.append('skatobeta ' + m.group(1))
            continue
        m = re.match(r'Note: the SKAT-O test of (.*): Phi_cond is Phi minus the whole matrix', ln)
        if m:
            out.append('skatophi ' + m.group(1))
    return out


def table(path):
    lines = open(path).read().splitlines()
    h = lines[0].split('\t')
    return h, [ln.split('\t') for ln in lines[1:]]


def rule_rows(path, cut, max_er, weights, no_weight):
    """The lines of SAIGE's .singleAssoc.txt that the rule lists (line numbers, header = 1)."""
    h, rows = table(path)
    if 'p.value.NA_c' not in h:
        return set(), rows
    ix = {k: i for i, k in enumerate(h)}
    got = set()
    for k, v in enumerate(rows, start=2):
        t, var = float(v[ix['Tstat']]), float(v[ix['var']])
        tc, varc = float(v[ix['Tstat_c']]), float(v[ix['var_c']])
        ac = float(v[ix['AC_Allele2']])
        n = float(v[ix['N_case']]) + float(v[ix['N_ctrl']])
        mac = min(ac, 2 * n - ac)
        std = abs(t) / var ** 0.5 if var > 0 else float('nan')
        stat_c = tc * tc / varc if varc > 0 else 0.0
        nan = std != std
        er = mac <= max_er
        if v[ix['CHR']] == 'UR':
            region = v[ix['MarkerID']].split(':')[0]
            w = weights.get(region)
            custom = no_weight or w is not None
            equal = no_weight or (w is not None and all(x == 1.0 for x in w))
            er = er and (not custom or equal)
        exact_test = er and (std > cut or nan)
        if stat_c > cut * cut and (nan or std <= cut or exact_test):
            got.add(k)
    return got, rows


def main():
    cases = cases_of(sys.argv[1])
    key, fast, sets, ind = sys.argv[2:6]
    bad = 0
    print('case\tline\tid\tfile')
    for name, opts in cases:
        base = name[:-len('_exact')] if name.endswith('_exact') else name
        log = os.path.join(fast, base + '.log')
        if not os.path.exists(log) or not os.path.exists(os.path.join(key, name + '.txt')):
            continue
        notes = notes_of(log)
        if name != base:
            notes = [nt for nt in notes if not nt.startswith('skato')]
        cut = float(opt(opts, 'SPAcutoff', '2'))
        max_er = float(opt(opts, 'max_MAC_for_ER', '4'))
        gpath = opt(opts, 'groupFile', '').replace('$SETS', sets).replace('$IN', ind)
        weights = group_weights(gpath) if gpath else {}
        no_weight = opt(opts, 'is_no_weight_in_groupTest', 'FALSE') == 'TRUE'
        spath = os.path.join(key, name + '.txt.singleAssoc.txt')
        rule, srows = rule_rows(spath, cut, max_er, weights, no_weight) if os.path.exists(spath) else (set(), [])
        rpath = os.path.join(fast, base + '.txt')
        if not os.path.exists(rpath) or os.path.getsize(rpath) == 0:
            # a run that stopped before its first chunk of regions: nothing written, nothing corrected
            if notes:
                print(f'{name}: {len(notes)} lines Note: without a region file', file=sys.stderr)
                bad += 1
            continue
        rh, rrows = table(rpath)
        ix = {k: i for i, k in enumerate(rh)}
        _, krows = table(os.path.join(key, name + '.txt'))
        out, at = [], 0
        for nt in notes:
            kind = nt.split(' ', 1)[0]
            if kind in ('burdencauchy', 'skatocauchy'):
                reg = nt.split(' ', 1)[1]
                hit = [k for k, v in enumerate(rrows) if v[0] == reg and v[1] == 'Cauchy']
                if len(hit) != 1:
                    print(f'{name}: {nt}: {len(hit)} Cauchy lines in the region file', file=sys.stderr)
                    bad += 1
                    continue
                out.append((hit[0] + 2, nt, 'txt'))
            elif kind in ('burden', 'skato', 'skatobeta', 'skatophi'):
                what = nt.split(' ', 1)[1]
                reg, grp, cutoff = what.split(' ')
                # the cut-off exactly as the region file prints it
                hit = [k for k, v in enumerate(rrows) if v[0] == reg and v[1] == grp and v[2] == cutoff]
                if len(hit) != 1:
                    print(f'{name}: {nt}: {len(hit)} lines of the region file', file=sys.stderr)
                    bad += 1
                    continue
                k = hit[0]
                if kind == 'skato' and (float(krows[k][ix['Number_ultra_rare']]) <= 0 or not (weights or no_weight)):
                    print(f'{name}: {nt}: no ultra-rare markers in SAIGE\'s line, or no weights', file=sys.stderr)
                    bad += 1
                if kind == 'skatobeta' and float(krows[k][ix['Number_rare']]) + (float(krows[k][ix['Number_ultra_rare']]) > 0) != 1:
                    print(f'{name}: {nt}: not a test of one marker in SAIGE\'s line', file=sys.stderr)
                    bad += 1
                if kind == 'skatophi' and ('MAC_case' not in rh or float(krows[k][ix['Number_rare']]) + (float(krows[k][ix['Number_ultra_rare']]) > 0) < 2):
                    print(f'{name}: {nt}: not a binary test of more than one marker in SAIGE\'s line', file=sys.stderr)
                    bad += 1
                out.append((k + 2, nt, 'txt'))
            else:
                while at < len(srows) and srows[at][2] != nt:
                    at += 1
                if at == len(srows):
                    print(f'{name}: marker {nt}: no row of SAIGE\'s .singleAssoc.txt left', file=sys.stderr)
                    bad += 1
                    continue
                line = at + 2
                at += 1
                if line not in rule:
                    print(f'{name}: marker {nt} (line {line}): not by the rule from SAIGE\'s file', file=sys.stderr)
                    bad += 1
                out.append((line, nt, 'singleAssoc'))
        named = {(ln, i.split(' ', 1)[0]) for ln, i, f in out if f == 'txt'}
        if 'Pvalue_cond' in rh and name == base:
            quant = 'MAC_case' not in rh
            for k, v in enumerate(krows):
                if v[1] == 'Cauchy':
                    continue
                ur, nr = float(v[ix['Number_ultra_rare']]), float(v[ix['Number_rare']])
                # SAIGE's isWeightCustomized: weights of the group file that are not all 0
                w = weights.get(v[0])
                custom = no_weight or (w is not None and any(x != 0.0 for x in w))
                if custom and ur > 0 and (k + 2, 'skato') not in named:
                    print(f'{name}: line {k + 2} of the region file: a SKAT-O test with ultra-rare markers and weights, not named', file=sys.stderr)
                    bad += 1
                if not quant and nr + (ur > 0) > 1 and (k + 2, 'skatophi') not in named:
                    print(f'{name}: line {k + 2} of the region file: a binary SKAT-O test of more than one marker, not named', file=sys.stderr)
                    bad += 1
                if quant and nr + (ur > 0) == 1 and (k + 2, 'skatobeta') not in named:
                    print(f'{name}: line {k + 2} of the region file: a quantitative SKAT-O test of one marker, not named', file=sys.stderr)
                    bad += 1
            for kind, cell in (('skatocauchy', 'skato'), ('skatocauchy', 'skatophi'), ('burdencauchy', 'burden')):
                for reg in {krows[ln - 2][0] for ln, kk in named if kk == cell}:
                    for k, v in enumerate(krows):
                        if v[0] == reg and v[1] == 'Cauchy' and (k + 2, kind) not in named:
                            print(f'{name}: the Cauchy line of {reg} combines a corrected test and is not named', file=sys.stderr)
                            bad += 1
        if 'Beta_Burden_c' in rh:
            # a cell that repeats a corrected BURDEN test (the same group, after it, the same conditional columns)
            c0 = ix['Pvalue_Burden_c']
            for ln, kk in sorted(named):
                if kk != 'burden':
                    continue
                v = rrows[ln - 2]
                for j in range(ln - 1, len(rrows)):
                    u = rrows[j]
                    if u[0] != v[0] or u[1] != v[1]:
                        break
                    if u[c0:c0 + 3] == v[c0:c0 + 3] and (j + 2, 'burden') not in named:
                        print(f'{name}: line {j + 2} of the region file repeats a corrected BURDEN test and is not named', file=sys.stderr)
                        bad += 1
        listed = {ln for ln, i, f in out if f == 'singleAssoc'}
        for ln in sorted(rule - listed):
            print(f'{name}: line {ln} of .singleAssoc.txt: by the rule from SAIGE\'s file, but not corrected', file=sys.stderr)
            bad += 1
        for ln, i, f in out:
            print(f'{name}\t{ln}\t{i}\t{f}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
