#!/usr/bin/env python3
"""Replay the spent December 15 set in a new directory, using the frozen comparator."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

PACKET = Path(__file__).resolve().parent
MANIFEST = (PACKET / "manifest.sha256").read_text().split()[0]
BINARY = Path("../saige_fast-0.11.0")  # The fixed mount name used by cli and rapi.
WRAPPER = Path("../../saige_fast/r/saige_fast.R")


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(path, expected):
    if digest(path) != expected:
        raise ValueError(f"SHA-256 mismatch for {path}")


def prepare(args):
    src = args.evidence.resolve()
    dest = args.output.resolve()
    if dest.is_relative_to(src):
        raise ValueError("Choose a fresh output directory outside the reference tree")
    check(PACKET / "manifest.json", MANIFEST)
    manifest = json.loads((PACKET / "manifest.json").read_bytes())
    work = dest / "run" / "review"
    dest.mkdir()
    (work / "scripts").mkdir(parents=True)
    (work / WRAPPER).parent.mkdir(parents=True)
    (work.parent / "root153").symlink_to((args.root153 or src.parent / "root153").resolve())
    for entry in manifest["scripts"]:
        name = entry["file"]
        shutil.copy(PACKET / name, work / name)
        check(work / name, entry["digest"]["sha256"])
    for name in ("manifest.json", "manifest.sha256", "policy.txt"):
        shutil.copy(PACKET / name, work / name)
    for name in ("in", "ref"):
        shutil.copytree(src / name, work / name)
    for name in ("saige_fast", "rwrap.R"):
        (work / name).touch()  # Mount points for the R launcher.
    shutil.copy(args.binary, work / BINARY)
    shutil.copy(args.wrapper, work / WRAPPER)
    record = {
        "manifest_sha256": MANIFEST,
        "reviewed_linux_sha256": manifest["linux_sha256"],
        "candidate_linux_sha256": digest(args.binary),
        "wrapper_sha256": digest(args.wrapper),
        "replay_sha256": digest(Path(__file__).resolve()),
    }
    (dest / "candidate.json").write_text(json.dumps(record, indent=2) + "\n")
    print("Candidate", record["candidate_linux_sha256"], flush=True)
    os.chdir(work)
    sys.path.insert(0, str(work / "scripts"))
    return manifest, record


def verify(manifest, record):
    import verdict

    check(Path("manifest.json"), MANIFEST)
    check(WRAPPER, record["wrapper_sha256"])
    for line in manifest["source153"].splitlines():
        expected, name = line.split()
        check(Path(name), expected)
    if Path("policy.txt").read_text() != manifest["policy"]:
        raise ValueError("Comparison policy differs from the frozen manifest")
    if set(Path("in").iterdir()) != set(map(Path, manifest["inputs"])):
        raise ValueError("Input file list differs from the frozen manifest")
    # Only the executable digest differs in this in-memory check. The manifest on
    # disk and the calls supplied to run() and report() are the reviewer's originals.
    verdict.checkdata(dict(manifest, linux_sha256=record["candidate_linux_sha256"]))
    for q in manifest["calls"]:
        path = Path("ref", q["id"], "call.json")
        if json.loads(path.read_bytes()) != [q["id"], q["kind"], q["argv"]]:
            raise ValueError(f"Reference command differs at {path}")
    print("Verified", len(manifest["inputs"]), "inputs and", len(manifest["calls"]),
          "reference calls", flush=True)


def ledger(manifest):
    # Preserve the numerical comparisons without reusing the reviewer's historical
    # interpretation of particular failures (summary.py).
    comparisons = ["exact-vs-ref", "default-vs-ref", "default-vs-exact"]
    tables = [json.loads(Path(name + ".json").read_bytes()) for name in comparisons]
    objects = {}
    for line in Path("objects.tsv").read_text().splitlines():
        mode, case, value = line.split("\t", 2)
        objects[mode, case] = value
    with Path("all-calls.tsv").open("w", newline="") as f:
        write = csv.writer(f, delimiter="\t", lineterminator="\n").writerow
        write(["case", "reference_exit", "exact_exit", "default_exit",
               "first_exact_vs_original", "first_default_vs_original", "first_default_vs_exact",
               "default_note_lines", "R_object_exact_vs_original", "R_object_default_vs_original"])
        for q, *rows in zip(manifest["calls"], *tables, strict=True):
            case = q["id"]
            if any(row["id"] != case for row in rows):
                raise ValueError(f"Comparison out of order at {case}")
            codes = [int(Path(mode, case, "rc").read_text()) for mode in ("exact", "default")]
            values = [objects.get((mode, case), "") for mode in ("exact", "default")]
            write([case, q["exit"], *codes, *(row["first"] for row in rows), rows[2]["notes"], *values])
    with gzip.GzipFile("../../all-calls.tsv.gz", "wb", mtime=0) as out:
        out.write(Path("all-calls.tsv").read_bytes())
    result = {"ledger_sha256": digest(Path("all-calls.tsv")), "calls": len(manifest["calls"])}
    for name, rows in zip(comparisons, tables):
        result[name] = {"matches": sum(not row["all"] for row in rows),
                        "files_or_status_differ": sum(bool(row["core"]) for row in rows),
                        "messages_only_differ": sum(bool(row["all"]) and not row["core"] for row in rows)}
    Path("../../results.json").write_text(json.dumps(result, indent=2) + "\n")


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O. Frozen checks require assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path, help="Directory containing in/ and ref/")
    parser.add_argument("output", type=Path, help="New directory for this run")
    parser.add_argument("binary", type=Path, help="Linux x86-64 saige_fast executable")
    parser.add_argument("--root153", type=Path, help="SAIGE 1.5.3 image root, default beside evidence")
    parser.add_argument("--wrapper", type=Path, default=PACKET.parents[2] / "r/saige_fast.R")
    parser.add_argument("--check-only", action="store_true", help="Verify without executing the port")
    args = parser.parse_args()
    manifest, record = prepare(args)
    verify(manifest, record)
    if args.check_only:
        return

    import verdict

    subprocess.run(["./single", "153", "Rscript", "scripts/objects.R", "control"], check=True)
    for mode in ("exact", "default"):
        verdict.run(manifest, mode)
    verify(manifest, record)
    verdict.report(manifest)
    with Path("objects.tsv").open("wb") as f:
        subprocess.run(["./single", "153", "Rscript", "scripts/objects.R"], stdout=f, check=True)
    ledger(manifest)


if __name__ == "__main__":
    main()
