#!/bin/bash
# Job G (generic image): the repository's secret scan (gitleaks 8.21.2, as in its ci.yml) over the review directory
# (manifest, calls, scripts, README; no data files).
set -u
cd /tmp
curl -sSL https://github.com/gitleaks/gitleaks/releases/download/v8.21.2/gitleaks_8.21.2_linux_x64.tar.gz | tar xz gitleaks
mkdir -p /tmp/scan
cp /work/manifest.tsv /work/manifest_files.sha256 /work/calls.tsv /work/calls1.tsv /work/MANIFEST_SHA256.txt /work/README.md /tmp/scan/ 2>/dev/null
cp -r /work/gen /tmp/scan/gen
./gitleaks dir --redact --no-banner -v /tmp/scan; echo "gitleaks exit $?"
