#!/bin/bash
# exit 99 unless the processor is AMD family 25 model 1 or family 23 model 49 (no AVX-512)
read f m v < <(awk -F': *' '/^vendor_id/{v=$2} /^cpu family/{f=$2} /^model\t/{m=$2} END{print f, m, v}' /proc/cpuinfo)
if [ "$v" = "AuthenticAMD" ] && { [ "$f" = 25 -a "$m" = 1 ] || [ "$f" = 23 -a "$m" = 49 ]; }; then echo "processor ok: family $f model $m"; exit 0; fi
echo "processor NOT allowed: $v family $f model $m"; exit 99
