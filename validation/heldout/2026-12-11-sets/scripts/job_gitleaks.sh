#!/bin/bash
# the secret scan of the repository (gitleaks 8.21.2, default rules) over the set's files
python3 - <<'PYEOF'
import urllib.request, io, tarfile
d = urllib.request.urlopen("https://github.com/gitleaks/gitleaks/releases/download/v8.21.2/gitleaks_8.21.2_linux_x64.tar.gz").read()
tarfile.open(fileobj=io.BytesIO(d)).extract("gitleaks", "/tmp")
PYEOF
mkdir -p /tmp/scan && cp manifest.tsv calls.tsv README.md /tmp/scan/ && cp -r scripts /tmp/scan/
/tmp/gitleaks detect --no-git --source /tmp/scan --redact --no-banner -v; echo "gitleaks exit $?"
