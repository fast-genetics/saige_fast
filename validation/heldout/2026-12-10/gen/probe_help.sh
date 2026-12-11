#!/bin/bash
# Probe: the help of the binary under review, and its checksum. Writes nothing of the port.
B=$(command -v "${SAIGE_FAST_BIN:-saige_fast}")   # the binary under review
sha256sum $B
$B --version 2>&1 | head -3
$B SPAtests --help 2>&1
ls /opt/tools/bin
