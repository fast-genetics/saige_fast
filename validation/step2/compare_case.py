#!/usr/bin/env python3
"""Compare one run_cases.sh result with SAIGE, including the conditional corrections."""
from collections import defaultdict
from itertools import zip_longest
from pathlib import Path
import re
import sys

from corrected_rows_sets import notes_of


def corrections(table, name, exact):
    """One entry per notice, in order. A row may have more than one correction."""
    if not table:
        return
    with open(table) as stream:
        for row in stream:
            fields = row.rstrip('\n').split('\t')
            if fields[0] != name:
                continue
            if len(fields) not in (3, 4):
                raise ValueError(f'invalid correction: {row.strip()}')
            line, test = fields[1:3]
            if exact and test.startswith(('skato ', 'skatophi ', 'skatobeta ', 'skatocauchy ')):
                continue  # --exact reproduces these tests
            file = (fields[3] or 'txt') if len(fields) == 4 else 'txt'
            if file not in ('txt', 'singleAssoc') or int(line) < 2 or test in ('', '-'):
                raise ValueError(f'invalid correction: {row.strip()}')
            yield name + ('.txt' if file == 'txt' else '.txt.singleAssoc.txt'), int(line), test


def compare(name, ref, fast, status, table, exact):
    log = fast / (name + '.log')
    results = name + '.txt'
    want = {p.name for p in ref.glob(results + '*')}
    got = {p.name for p in fast.glob(results + '*')}
    # run_cases.sh original records the sidecars. The bundled key has only the files.
    manifest = ref / (name + '.files')
    if manifest.exists() and set(manifest.read_text().splitlines()) != want - {results}:
        raise ValueError('reference files disagree with the .files list')
    ref_log = ref / (name + '.log')
    exit_file = ref / (name + '.exit')
    # Earlier bundled keys record only nonzero exits. A complete run_cases.sh
    # reference always has a log, a manifest and an explicit exit status.
    if (not exit_file.exists() and not manifest.exists() and not ref_log.exists()
            and {results, results + '.index'} <= want):
        expected = 0
    else:
        expected = int(exit_file.read_text())
    rows = list(corrections(table, name, exact))
    ids = [] if exact else [test for _, _, test in rows]
    notes = notes_of(log)
    for i, (note, test) in enumerate(zip_longest(notes, ids), 1):
        if note != test:
            raise ValueError(f'notice {i}: got {note!r}, expected {test!r} '
                             f'({len(notes)} notices, expected {len(ids)})')

    if exact and rows:
        # SAIGE runs without --exact. The port stops at the first unset saddlepoint test.
        file, line, test = rows[0]
        what = 'the BURDEN test of ' + test[7:] if test.startswith('burden ') else 'marker ' + test
        if (status != 1 or expected != 0 or
                f'Error: {what}: the conditional test statistic' not in log.read_text(errors='replace')):
            raise ValueError(f'expected an exact stop at {test}, exit {status} (SAIGE {expected})')
        if not {results, file} <= got <= want:
            raise ValueError('unexpected files at exact stop')
        for f in got:
            if not (ref / f).read_bytes().startswith((fast / f).read_bytes()):
                raise ValueError(f'{f} is not a prefix of the reference')
        written = (fast / file).read_bytes()
        if written.count(b'\n') >= line or (line > 2 and not written):
            raise ValueError(f'{file}: expected a stop before line {line}')
        return f'exit {status} (SAIGE {expected}), exact mode stopped at {test}, file prefixes match'

    if status != expected:
        raise ValueError(f'exit {status} (SAIGE {expected})')
    if got != want:
        raise ValueError(f'missing {sorted(want - got)}, unexpected {sorted(got - want)}')
    allowed = defaultdict(set)
    for file, line, _ in rows:
        if file not in want:
            raise ValueError(f'no {file} for corrected line {line}')
        allowed[file].add(line)
    changed = 0
    for f in sorted(want):
        count = 0
        with (ref / f).open('rb') as a, (fast / f).open('rb') as b:
            for count, (x, y) in enumerate(zip_longest(a, b), 1):
                if x != y:
                    if x is None or y is None or count not in allowed[f] or x.endswith(b'\n') != y.endswith(b'\n'):
                        raise ValueError(f'{f}, line {count}')
                    changed += 1
        if any(line > count for line in allowed[f]):
            raise ValueError(f'{f}: corrected line past end of file')
    if manifest.exists() or ref_log.exists():
        def firth(path):
            return re.findall(b'Firth approx was applied[^\n]*', path.read_bytes())
        if firth(ref_log) != firth(log):
            raise ValueError('Firth counts')
    result = f'exit {status} (SAIGE {expected}), {len(got)} files compared'
    if rows:
        total = sum(map(len, allowed.values()))
        result += f', {len(notes)} notices, {total} rows listed, {changed} changed, all other bytes match'
    else:
        result += ', all bytes match'
    return result


if __name__ == '__main__':
    name, ref, fast, status, table, exact = sys.argv[1:]
    try:
        print(f'{name}: {compare(name, Path(ref), Path(fast), int(status), table, exact == "1")}')
    except (OSError, ValueError) as error:
        sys.exit(f'{name}: DIFFERENT ({error})')
