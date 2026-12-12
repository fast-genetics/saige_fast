#!/bin/bash
# fetch micromamba (static binary from conda-forge) into /tmp/mm
set -e
mkdir -p /tmp/mm && cd /tmp/mm
python3 - <<'PYEOF'
import urllib.request, io, tarfile, bz2
data = urllib.request.urlopen("https://micro.mamba.pm/api/micromamba/linux-64/latest").read()
tarfile.open(fileobj=io.BytesIO(bz2.decompress(data))).extractall("/tmp/mm")
PYEOF
export MAMBA_ROOT_PREFIX=/tmp/mmroot
/tmp/mm/bin/micromamba --version
