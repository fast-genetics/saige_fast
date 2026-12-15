#!/usr/bin/env python3
"""Rebuild the independent public PLINK panel using only the Python stdlib.
Source: the public SHAPEIT4 KGP_chr20 reference, chr20:1000000-4000000.
See the two bcftools_viewCommand headers of the original VCF for provenance.
"""
from pathlib import Path
import gzip, hashlib, urllib.request

root = Path(__file__).resolve().parent
commit = '7a0cab7ea8ce4a90fbadcd93a9f7d168af816f03'
url = f'https://raw.githubusercontent.com/odelaneau/shapeit4/{commit}/test/reference.vcf.gz'
vcf = root / 'reference.vcf.gz'
def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
if not vcf.exists():
    with urllib.request.urlopen(url, timeout=60) as src:
        data = src.read()
    vcf.write_bytes(data)
if sha(vcf) != '20afe8b05faafd482c2f134a1a43aaa8aa839f2f37646b68fe080d015d1f8515':
    raise RuntimeError('unexpected SHAPEIT4 reference digest')
print(url,sha(vcf))
ids = set()
calls = {'0|0':3, '0|1':2, '1|0':2, '1|1':0}
bed = bytearray([0x6c,0x1b,0x01])
bim = []
last = 0
with gzip.open(vcf,'rt',encoding='ascii') as handle:
    for row in handle:
        if row.startswith('##'): continue
        if row.startswith('#CHROM'):
            samples = row.split()[9:]
            assert len(samples) == len(set(samples)) == 300
            continue
        chrom,bp,vid,ref,alt,_,_,info,fmt,*gt = row.split()
        if len(ref)!=1 or len(alt)!=1 or ref not in 'ACGT' or alt not in 'ACGT' or ref==alt:
            continue
        assert len(gt)==300 and fmt=='GT' and chrom=='20'
        # INFO/AF is for the original larger population. Count our panel directly.
        ac = ''.join(gt).count('1')
        if min(ac,600-ac)<30 or vid=='.' or vid in ids: continue
        assert int(bp)>last
        last = int(bp)
        ids.add(vid)
        bim.append(f'{chrom}\t{vid}\t0\t{bp}\t{alt}\t{ref}\n')
        g = [calls[x] for x in gt]
        record = bytes(g[i] | (g[i+1]<<2) | (g[i+2]<<4) | (g[i+3]<<6) for i in range(0,300,4))
        for j,x in enumerate(gt):
            assert (2,None,1,0)[(record[j//4] >> (2*(j%4))) & 3] == x.count('1')
        bed.extend(record)
assert len(bim)==6722
(root/'public.bed').write_bytes(bed)
(root/'public.bim').write_text(''.join(bim),encoding='ascii')
(root/'public.fam').write_text(''.join(f'{s}\t{s}\t0\t0\t0\t-9\n' for s in samples),encoding='ascii')
print(len(samples),len(bim))
for ext in ['bed','bim','fam']:
    f = root / ('public.'+ext)
    print(sha(f),f.name)
