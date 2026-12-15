#!/usr/bin/env python3
"""Report every change in permanent files, exit code and selected messages between two passes."""
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

packet = Path(__file__).resolve().parent


def diagnostic(folder, case):
    selected = messages(folder, (case["id"], case["kind"], case["argv"]))
    selected["notes"] = [s for s in (folder / "stderr").read_text(errors="replace").splitlines()
                         if s.startswith("Note:")]
    return selected


def compare(before, after, case):
    if (before / "call.json").read_bytes() != (after / "call.json").read_bytes():
        raise ValueError(f"Different arguments for {case['id']}")
    a = int((before / "rc").read_text())
    b = int((after / "rc").read_text())
    if a != b:
        yield f"exit {a} -> {b}"
    paths = {p.name for p in files(before)} | {p.name for p in files(after)}
    for name in sorted(paths):
        p, q = before / name, after / name
        if not q.exists():
            yield f"removed {name}"
        elif not p.exists():
            yield f"added {name}"
        else:
            diff = firstdiff(name, p.read_bytes(), q.read_bytes())
            if diff:
                yield diff
    x, y = diagnostic(before, case), diagnostic(after, case)
    for key in sorted(x.keys() | y.keys()):
        if x.get(key) != y.get(key):
            yield f"changed {key}"


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Usage: compare_passes.py FIRST_REVIEW_DIR CANDIDATE_REVIEW_DIR")
    first, candidate = [Path(p).resolve() for p in sys.argv[1:]]
    # The frozen scripts read their inputs relative to the working directory on import.
    os.chdir(first)
    sys.path.insert(0, str(packet / "scripts"))
    from freeze import files, messages
    from verdict import firstdiff
    expected = (packet / "manifest.sha256").read_text().split()[0]
    for path in [first, candidate]:
        if hashlib.sha256((path / "manifest.json").read_bytes()).hexdigest() != expected:
            sys.exit("Review manifest mismatch")
    rows = json.loads((first / "manifest.json").read_bytes())["calls"]
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(["mode", "case", "changes"])
    for mode in ["exact", "default"]:
        for row in rows:
            case = Path(mode) / row["id"]
            changes = list(compare(first / case, candidate / case, row))
            if changes:
                writer.writerow([mode, row["id"], " | ".join(changes)])
