# December 15, 2026 review of saige_fast 0.11.0

This is the spent set from [review 65](https://github.com/fast-genetics/skills/issues/65).
It is now public regression material. A new independent review needs fresh cases.

The reviewer fixed the SHA-256 of [manifest.json](manifest.json) before running
the [release](https://github.com/fast-genetics/saige_fast/releases/tag/v0.11.0)
or inspecting the implementation and tests.

```text
6f2843f8a3a28f970fac30787eef25be9bf3b1df6ea99923266f70a3faf5fbe9
```

The 1,292 calls cover 17 sparse matrices, 69 null fits, 1,194 associations,
ten R calls and two matrix exports. They include 122 expected failures. The
exports use the original matrix as the answer for every pair, value and ID.
Some associations use the fit made in the same pass. The others use SAIGE's
saved fit to test step 2 in isolation. [policy.txt](policy.txt) defines the
comparisons, including which messages to check and which temporary files to ignore.

| First run | Matches | Files or status differ | Only messages differ |
|---|---:|---:|---:|
| Exact against SAIGE | 1,060 | 220 | 12 |
| Default against SAIGE | 1,059 | 225 | 8 |
| Default against exact | 1,247 | 45 | 0 |

These are raw comparisons. They count documented refusals, corrections and
differences in the compressed R files. The original used the image's default
OpenBLAS kernel on a Xeon Platinum 8573C. The tool targets the Haswell kernel.
The [validation history](../../../docs/VALIDATION.md) discusses the findings
and the rerun.

The [0.11.1 candidate](results/after-candidate.json) was built with static
linking for the pinned image. The [replay counts](results/after-results.json)
and [full ledger](results/after-all-calls.tsv.gz) use the original rules.
The [direct comparison](results/changes.tsv) found the same four changes
in both modes, two exits and two messages. No other calls changed.

## Inspect the evidence

From this directory run the following commands.

```sh
sha256sum -c checksums.sha256
sha256sum -c manifest.sha256
gzip -dc results/first-all-calls.tsv.gz | less -S
gzip -dc results/first-objects.tsv.gz | less -S
```

The first ledger records every call in manifest order. An empty first-difference
field means a match. Positions start at one. Replace `MODE` and the R adapter's
`@` with `exact` or `default`. The exact pass adds `--exact` to `createSparseGRM`
and `SPAtests`. The second table compares R objects for both passes, including
attributes and double representations. The manifest records the 87 input hashes,
all 28 frozen source hashes, the upstream image and program hashes, every
command, exit status, permanent output hash and normalized message.

## Run another build

Use Linux x86-64 with Bash, Python 3.12, NumPy 2.3.5, Bubblewrap with user
namespaces enabled, and `taskset` with CPU IDs 0, 1 and 2 available. The
commands below start at the root of the checkout. Set `work` to a directory
outside the checkout containing `review/in`, `review/ref` and the extracted
image `root153`. The next section explains how to make them from public sources.
The candidate runs inside that image for the R calls. The 0.11.1 replay used
a static build because the build host's glibc was newer than the image's.
The published Linux binary also targets an older glibc and can be supplied
directly instead.

```sh
cargo rustc --release --locked --bin saige_fast -- -C target-feature=+crt-static
packet="$PWD/validation/heldout/2026-12-15"
python3 -B "$packet/replay.py" "$work/review" "$work/after" "$PWD/target/release/saige_fast"
```

Choose a new output directory for each invocation. The driver copies the inputs,
answers, executable and R wrapper there. Allow about 500 MiB per run. Use
`--wrapper FILE` to select another checkout's R wrapper and `--root153 DIR`
for an image in another location. Add `--check-only` to check prepared
material without executing the port.

The frozen launchers use the mount name `saige_fast-0.11.0` even for another
build. The driver records the candidate's actual hash and the R wrapper hash
in `candidate.json` alongside the original release and manifest hashes. It
checks the candidate against this separate record. It never rewrites the
manifest. The same frozen verifier checks the inputs, scripts and original
answers before and after both passes. The comparator includes a one-byte
negative control and the R comparison checks detection of a changed double.

The command reports differences even when they are expected. Its successful
completion means the comparison ran. Read `results.json` for the counts and
`all-calls.tsv.gz` for each status, first difference, note count and R object
comparison. The SHA-256 in `results.json` covers the **uncompressed** ledger.
The raw files and all differences are under `run/review/`. The new ledger
uses the manifest for the commands and leaves the original reviewer's
case-specific interpretations in the first ledger.

## Rebuild the reference

The generated data, original answers, logs, programs and images are omitted
from this packet. The inputs use the public
[SHAPEIT4 chromosome 20 panel](https://github.com/odelaneau/shapeit4/blob/7a0cab7ea8ce4a90fbadcd93a9f7d168af816f03/test/reference.vcf.gz)
and the [seeded simulator](https://github.com/fast-genetics/skills/blob/19e298558384b8091b25f31588c476a6a36e5ff6/plugins/fast-genetics/skills/port-tool/references/simulate.py)
with seeds 615797, 971253 and 573319. The additional dependencies are GCC,
PLINK 2 b.1.4, sav 2.2.1, pysam 0.24.1 and pgenlib 0.95.2. Make `python`
resolve to the same Python as `python3`. The image downloads require network
access to Docker Hub and several GiB of free space. Keep Python assertions on.

From the checkout root, with `work` set to an **empty** directory outside it,
run this in Bash. The original release executable is needed for the digest in
the reconstructed manifest. These steps only execute the upstream tools.

```sh
set -eu
packet="$PWD/validation/heldout/2026-12-15"
work=$(realpath "$work")
(cd "$packet" && sha256sum -c checksums.sha256 && sha256sum -c manifest.sha256)
cp -R "$packet" "$work/review"
git show f24cc10800db4e2d527f795701cedb8c85211c63:r/saige_fast.R > "$work/release.R"
(
    cd "$work"
    curl -fL -o saige_fast-0.11.0 https://github.com/fast-genetics/saige_fast/releases/download/v0.11.0/saige_fast-x86_64-linux
    echo '0c4b67563daa3d20dc993fbb62d03df058dc670453d0f9c96d92ac372ae8d722  saige_fast-0.11.0' | sha256sum -c -
    chmod +x saige_fast-0.11.0
    python3 -B review/scripts/unpack.py 151
    python3 -B review/scripts/unpack.py 153
    cd review
    bash data-commands.sh
    bash build-reference.sh 151
    bash build-reference.sh 153
    cmp manifest.json candidate.json
)
```

Image 1.5.1 makes the sparse matrices and image 1.5.3 makes the remaining
answers. Only the latter is needed for a port replay. If the reconstructed
manifest differs, inspect the input hashes, libraries, hardware and compression
before interpreting the results. A different numerical kernel can change the
reference answers. Keep the published manifest fixed.

To reproduce the historical pass with the reviewed executable and wrapper,
then check the reviewer's original summary, run these commands in Bash.

```sh
python3 -B "$packet/replay.py" "$work/review" "$work/first" "$work/saige_fast-0.11.0" --wrapper "$work/release.R"
(
    mkdir "$work/first/summary"
    cd "$work/first/summary"
    ln -s ../run/review/{manifest.json,exact,default,objects.tsv,*-vs-*.json} .
    python3 -B "$packet/summary.py"
    gzip -dc "$packet/results/first-all-calls.tsv.gz" | cmp - all-calls.tsv
    gzip -dc "$packet/results/first-objects.tsv.gz" | cmp - objects.tsv
)
```

For the reviewer's separate kernel checks, copy `check-cores.py` and
`haswell-launch` into that completed run's `run/review` directory and run
`python3 -B check-cores.py` there. This compares selected original calls
under Haswell to the saved exact pass, decompressing R files first. These
follow-ups do not change the first-run totals.

## Account for the numerical differences

The [Haswell comparison](results/haswell.tsv) covers the 196 calls in the
first exact pass with numerical differences. To reproduce it, use the original
release pass from above and a fresh output directory next to `root153`.
The new run invokes only the original. It checks the runtime, input hashes,
saved release results and original GRM before calling SAIGE 1.5.3. The chained
calls use the new Haswell fits. The isolated step 2 calls retain the original
model inputs. Hashes of sets of files include the name of each file and its
digest. R streams are compared after decompression. The raw column also
records differences in gzip bytes.

```sh
CPU=0 python3 -B "$packet/haswell.py" "$work/first/run/review" "$work/haswell" > "$work/haswell.tsv"
cmp "$packet/results/haswell.tsv" "$work/haswell.tsv"
```

Compare the two port runs directly with this command. It prints the changes
in exit status, permanent files, selected messages and correction notices.
Use the run directories from the earlier commands.

```sh
python3 -B "$packet/compare_passes.py" "$work/first/run/review" "$work/after/run/review"
```
