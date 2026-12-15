#!/usr/bin/env python3
"""Produce a 52-variant VCF with fractional DS and GT, SAV with S1R, and CSI from scan.fam."""
from pathlib import Path
import uuid,hashlib,subprocess,random,sys
import pysam
rng=random.Random(7545971)
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../review/in')
iid=[r.split()[1] for r in (base/'scan.fam').read_text().splitlines()]
head=['##fileformat=VCFv4.3','##contig=<ID=7>','##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">','##FORMAT=<ID=DS,Number=A,Type=Float,Description="Alternate allele dosage">','\t'.join(['#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT']+iid)]
rows=[]
n=len(iid)
for num in range(1,53):
    pos=49800000+num*10
    ref,alt='A','G'
    if num<=48:
        freq=[.87,.04,.33,.58,.15,.94,.02,.44][num%8]
        calls=[]
        for i in range(n):
            g=(rng.random()<freq)+(rng.random()<freq)
            if i==0 or (i>8 and rng.random()<.006):
                calls.append('./.:.')
                continue
            if 1<=i<=6:
                ds=[.19999,.2,.20001,1.79999,1.8,1.80001][i-1]
                g=round(ds)
            else:
                ds=min(2.,max(0.,g+rng.uniform(-.31,.31)))
            calls.append(['0/0','0/1','1/1'][g]+f':{ds:.5f}')
    elif num<=50:
        chosen=[i for i,a in enumerate(iid) if a not in {'id73','id109'}]
        calls=['0/0:0']*n
        for j,i in enumerate(chosen[:num-37]):
            calls[i]=f'0/0:{0.22+((j+4)%8)/100:.2f}'
        print(pos,sum(f!='0/0:0' for f in calls),sum(float(f.split(':')[1]) for f in calls))
    else:
        alt='G,T'
        calls=rng.choices(['0/0:0,0','0/1:0.93,0.02','0/2:0.03,0.95','1/1:1.88,0.04','1/2:0.98,0.99','2/2:0.01,1.91','./.:.,.'],weights=[50,10,6,2,2,1,1],k=n)
    rows.append('\t'.join(['7',str(pos),f'7:{pos}:{ref}:{alt}',ref,alt,'.','PASS','.','GT:DS']+calls))
Path('dose.vcf').write_text('\n'.join(head+rows)+'\n')
pysam.tabix_index('dose.vcf',preset='vcf',csi=True,force=True,keep_original=True)
with pysam.TabixFile('dose.vcf.gz',index='dose.vcf.gz.csi') as indexed:
    assert list(indexed.fetch('7'))==rows
subprocess.run(['sav','import','--phasing','none','-b','16','-X','dose.sav.s1r','-o','dose.sav','dose.vcf'],check=True)
s1r=Path('dose.sav.s1r')
raw=s1r.read_bytes()
assert raw[-7:]==b's1r\x00\x01\x00\x00'
s1r.write_bytes(raw[:-23]+uuid.UUID(bytes=hashlib.sha256(Path('dose.sav').read_bytes()).digest()[:16],version=4).bytes+raw[-7:])
out=subprocess.check_output(['sav','export','-r','7','dose.sav'],text=True)
saved=[r for r in out.splitlines() if not r.startswith('##')]
assert saved[0]==head[-1]
def canonical(row):
    cols=row.split()
    return cols[:9],[(gt, [float(val) if val!='.' else None for val in ds.split(',')]) for gt,ds in (x.split(':') for x in cols[9:])]
for i,(original,copy) in enumerate(zip(rows,saved[1:],strict=True)):
    a,b=canonical(original),canonical(copy)
    if a!=b: print(i,a[0],b[0],[(x,y) for x,y in zip(a[1],b[1]) if x!=y][:5])
    assert a==b
for name in ['dose.vcf.gz','dose.vcf.gz.csi','dose.sav','dose.sav.s1r']:
    (base/name).write_bytes(Path(name).read_bytes())
print(f'All {len(rows)*n} GT and DS fields verified.')
