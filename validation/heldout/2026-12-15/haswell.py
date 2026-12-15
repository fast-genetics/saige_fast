#!/usr/bin/env python3
"""Run the original SAIGE 1.5.3 on the 0.11.0 review's numerical differences.

Usage: CPU=0 python3 haswell.py review work > haswell.tsv
Use the extracted review, a new work directory beside root153 and the pinned
image in README.md. Requires Linux x86-64, Bubblewrap, taskset, GCC, Python 3.11.
The saved exact pass is read only. No port executable or network is needed.
The TSV compares exit codes and permanent outputs, excluding diagnostics.
A dash means no difference or no input model. For raw_haswell_diff only,
compare the compressed .rda file. All other fields use its R stream.
"""
import gzip
import json
import subprocess
import sys
from hashlib import sha256
from pathlib import Path


def checked(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"wrong SHA-256 for {path}")
    return data


def prepare(review, work):
    m = json.loads(checked(review / "manifest.json",
        "6f2843f8a3a28f970fac30787eef25be9bf3b1df6ea99923266f70a3faf5fbe9"))
    diffs = json.loads(checked(review / "exact-vs-ref.json",
        "bd0e027aa37d3f2321239051bf7230ba8756098af26e8a6913b0360bd6258a53"))
    # The first difference is a result byte, after exit and filename checks.
    ids = {d["id"] for d in diffs if d["first"].startswith("out")}
    cases = [q for q in m["calls"] if q["id"] in ids]
    # Pin statuses and raw outputs of this subset to the saved Linux release.
    exact = review / "exact"
    paths = [exact / q["id"] / f for q in cases for f in ("rc", *q["files"])]
    key = digest({str(p.relative_to(exact)): p.read_bytes() for p in paths})
    if key != "a9c3881cae2488e06ed07806638c317d3beb2ace8f32a9c0656683e59aa9f036":
        raise ValueError("expected the archived 0.11.0 exact results")
    checked(work.parent / "root153/app/.pixi/envs/default/lib/libopenblasp-r0.3.34.so",
            "f1424288e9ac125331102c0150b66fbd244560987779552e0e97d5cfd9de572b")
    for line in m["source153"].splitlines():
        expected, path = line.split()
        checked(work.parent / Path(path).relative_to(".."), expected)
    work.mkdir()
    (work / "scripts").mkdir()
    (work / "in").mkdir()
    for name, expected in m["inputs"].items():
        (work / name).write_bytes(checked(review / name, expected))
    scripts = {s["file"]: s["digest"]["sha256"] for s in m["scripts"]}
    for name in ("single", "scripts/fork.c", "scripts/fork.R", "scripts/api.R"):
        (work / name).write_bytes(checked(review / name, scripts[name]))
    launch = (work / "single").read_text().replace(
        "--setenv TZ UTC", "--setenv TZ UTC --setenv OPENBLAS_CORETYPE Haswell")
    (work / "haswell-launch").write_text(launch)
    (work / "haswell-launch").chmod(0o700)
    subprocess.run(["gcc", "-shared", "-fPIC", "-O2", "scripts/fork.c", "-o", "scripts/fork.so"],
                   cwd=work, check=True)
    # The adapted fork harness changes only the script sourced by a step 1 child.
    fork = (work / "scripts/fork.R").read_text()
    (work / "fit.R").write_text(fork.replace(m["original_scripts"]["t"], m["original_scripts"]["m"]))
    # Freeze the original GRM and all fits required by isolated step 2 calls.
    for q in m["calls"]:
        n = q["id"]
        if n == "Gbase" or (q["kind"] == "m" and n in ids):
            dest = work / "ref" / n
            dest.mkdir(parents=True)
            for name, expected in q["files"].items():
                (dest / name).write_bytes(checked(review / "ref" / n / name, expected))
                if n == "Gbase":
                    checked(exact / n / name, expected)
    return cases


def check_runtime(work):
    probe = """stopifnot(as.character(packageVersion("SAIGE")) == "1.5.3",
                         RhpcBLASctl::blas_get_num_procs() == 1L,
                         RcppParallel::defaultNumThreads() == 1L)"""
    run = subprocess.run(["./haswell-launch", "153", "env", "OPENBLAS_VERBOSE=2",
                          "Rscript", "-e", probe], cwd=work, check=True, capture_output=True)
    if b"Core: Haswell" not in run.stderr.splitlines():
        raise RuntimeError("OpenBLAS did not confirm the Haswell kernel")


def replay(work, cases):
    check_runtime(work)
    launch = ["./haswell-launch", "153", "Rscript"]
    for kind, harness in (("m", "fit.R"), ("t", "scripts/fork.R")):
        jobs = []
        for q in cases:
            if q["kind"] != kind:
                continue
            dest = "new/" + q["id"]
            (work / dest).mkdir(parents=True)
            # In port_args MODE selects same-pass outputs and chain inputs.
            # Other model paths already point at the frozen ref directory.
            args = [a.replace("MODE/Gbase/", "ref/Gbase/").replace("MODE/", "new/")
                    for a in q["port_args"]]
            jobs.append("\t".join([dest, *args]))
        path = kind + ".tsv"
        (work / path).write_text("\n".join(jobs) + "\n")
        subprocess.run([*launch, harness, path], cwd=work, check=True, stdout=subprocess.DEVNULL)
    for q in cases:
        if q["kind"] == "r":
            # The R adapter selects SAIGE only with root == "ref". Here that
            # directory is local to the replay. Rcondition reads frozen ref/Mq.
            dest = work / "ref" / q["id"]
            dest.mkdir()
            with (dest / "stdout").open("wb") as out, (dest / "stderr").open("wb") as err:
                rc = subprocess.run([*launch, "scripts/api.R", "ref", q["id"]],
                                    cwd=work, stdout=out, stderr=err, timeout=150).returncode
            (dest / "rc").write_text(str(rc) + "\n")


def outputs(folder):
    return {p.name: p.read_bytes() for p in sorted(folder.glob("out*"))
            if "_P1Mat_Chunk_" not in p.name and "_P2Mat_Chunk_" not in p.name
            and not p.name.endswith(".singleAssoc.txt_temp")}


def normalized(files):
    return {name: gzip.decompress(data) if name.endswith(".rda") else data
            for name, data in files.items()}


def digest(files):
    # Index the supplied file set by SHA-256 of "name TAB sha256 LF" lines.
    index = "".join(f"{name}\t{sha256(files[name]).hexdigest()}\n" for name in sorted(files))
    return sha256(index.encode()).hexdigest()


def different(a, b):
    return ",".join(k for k in sorted(a.keys() | b.keys()) if a.get(k) != b.get(k)) or "-"


def context(q):
    if "out.rda" in q["files"]:
        return "fit", "-"
    if q["kind"] == "r":
        return "conditional", "ref/Mq"
    model = next(a.split("=")[1] for a in q["port_args"] if a.startswith("--GMMATmodelFile="))
    if model.startswith("MODE/"):
        return "chain", model.replace("MODE/", "new/").split("/out")[0]
    group = any(a.startswith("--groupFile=") for a in q["argv"])
    return "group" if group else "conditional", model.split("/out")[0]


def report(review, work, cases):
    print("case", "context", "model", "exact_exit", "haswell_exit", "outputs",
          "initial_diff", "haswell_diff", "raw_haswell_diff",
          "original_sha256", "exact_sha256", "haswell_sha256", sep="\t")
    failed = False
    for q in cases:
        n = q["id"]
        exact = review / "exact" / n
        rerun = work / ("ref" if q["kind"] == "r" else "new") / n
        a = {f: checked(review / "ref" / n / f, h) for f, h in q["files"].items()}
        b, c = outputs(exact), outputs(rerun)
        status = [int((p / "rc").read_text()) for p in (exact, rerun)]
        raw = different(b, c)
        a, b, c = map(normalized, (a, b, c))
        if a == b or a.keys() != b.keys() or q["exit"] != status[0]:
            raise ValueError(f"unexpected first-run record for {n}")
        print(n, *context(q), *status, ",".join(sorted(b)), different(a, b), different(b, c),
              raw, digest(a), digest(b), digest(c), sep="\t")
        failed |= status[0] != status[1] or b != c
    return int(failed)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    review, work = map(Path, sys.argv[1:])
    cases = prepare(review, work)
    replay(work, cases)
    sys.exit(report(review, work, cases))
