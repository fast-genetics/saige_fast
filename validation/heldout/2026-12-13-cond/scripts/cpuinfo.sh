#!/bin/bash
# one line: vendor, family, model, stepping of the processor, and whether AVX-512 is on
awk -F': *' '/^vendor_id/{v=$2} /^cpu family/{f=$2} /^model\t/{m=$2} /^stepping/{s=$2} /^model name/{n=$2} /^flags/{fl=$2} END{printf "vendor=%s family=%s model=%s stepping=%s name=%s avx512=%s\n", v,f,m,s,n,(fl ~ /avx512f/)?"yes":"no"}' /proc/cpuinfo
