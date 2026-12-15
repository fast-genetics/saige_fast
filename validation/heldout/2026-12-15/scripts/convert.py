#!/usr/bin/env python3
"""Run in the format work directory after sourcing setup.sh. Requires PLINK2 b.1.4, sav 2.2.1, pysam 0.24.1, pgenlib 0.95.2."""
import gzip, io, os, sqlite3, subprocess, sys, uuid, zlib
from pathlib import Path
import numpy as np, pysam, pgenlib

inp = Path(sys.argv[1] if len(sys.argv)>1 else '../review/in/scan')
p = inp.name
def src(ext):
    return inp.with_suffix('.'+ext)
fam = [r.split()[1] for r in src('fam').read_text().splitlines()]
variants = [(chrom,int(pos),rs,ref,alt) for chrom,rs,cm,pos,alt,ref in map(str.split,src('bim').read_text().splitlines())]
n, m = len(fam),len(variants)
assert len(set(fam)) == n and len(set(v[0] for v in variants)) == 1
chrom = variants[0][0]
bed=src('bed').read_bytes()
assert bed[:3]==b'\x6c\x1b\x01'
g=np.frombuffer(bed[3:],np.uint8).reshape(m,(n+3)//4)
dosage=np.array([2,-9,1,0],np.int8)[((g[:,:,None]>>np.arange(0,8,2))&3).reshape(m,-1)[:,:n]]

subprocess.run(['plink2','--bfile',str(inp),'--threads','1','--make-pgen','psam-cols=sex','--export','bgen-1.2','bits=8','ref-first','id-paste=iid','vcf','vcf-dosage=DS-force','--out',p],check=True, stdout=subprocess.DEVNULL)
assert [r.split()[0] for r in Path(p+'.psam').read_text().splitlines()[1:]]==fam
assert [(c,int(pos),rs,ref,alt) for c,pos,rs,ref,alt,*rest in map(str.split,Path(p+'.pvar').read_text().splitlines()) if c[0]!='#']==variants
with pgenlib.PgenReader((p+'.pgen').encode()) as pag:
    pg=np.empty((m,n),np.int8)
    pag.read_range(0,m,pg)
    assert np.array_equal(dosage,pg)
Path(p+'.sample').write_text(''.join(x+'\n' for x in fam))

# Normalize volatile date before indexing. S1R UUID is arbitrary, make it a stable function of SAV bytes.
vcf=Path(p+'.vcf')
vcf.write_text(''.join(line for line in vcf.read_text().splitlines(True) if not line.startswith('##fileDate=')))
pysam.tabix_index(str(vcf),preset='vcf',csi=True,force=True,keep_original=True)
subprocess.run(['sav','import','--phasing','none','-b','64','-X',p+'.sav.s1r','-o',p+'.sav',str(vcf)],check=True)
s1r=Path(p+'.sav.s1r')
raw=s1r.read_bytes()
assert raw[-7:]==b's1r\x00\x01\x00\x00'
import hashlib
s1r.write_bytes(raw[:-23]+uuid.UUID(bytes=hashlib.sha256(Path(p+'.sav').read_bytes()).digest()[:16],version=4).bytes+raw[-7:])
with pysam.TabixFile(p+'.vcf.gz',index=p+'.vcf.gz.csi') as indexed:
    assert list(indexed.fetch(chrom))==[x for x in vcf.read_text().splitlines() if x[0]!='#']
def check_text(txt):
    rows=[ln.split() for ln in txt.splitlines() if not ln.startswith('##')]
    assert rows[0][9:]==fam and len(rows)==m+1
    for idx,x in enumerate(rows[1:]):
        assert (x[0],int(x[1]),x[2],x[3],x[4])==variants[idx] and x[8]=='GT:DS'
        vals=[{'0/0:0':0,'0/1:1':1,'1/1:2':2,'./.:.':-9}[a] for a in x[9:]]
        assert np.array_equal(vals,dosage[idx])
check_text(gzip.open(p+'.vcf.gz','rt').read())
check_text(subprocess.check_output(['sav','export','-r',chrom,p+'.sav'],text=True))
# BGEN layout 2, 8-bit, zlib, embedded IDs; bgenix index schema from gavinband/bgen apps/bgenix.cpp.
bgen=Path(p+'.bgen').read_bytes()
f=io.BytesIO(bgen)
def integer(length=4):
    b=f.read(length)
    assert len(b)==length
    return int.from_bytes(b,'little')
def string(length=2):
    return f.read(integer(length)).decode()
first=integer()+4
assert (integer(),integer(),integer(),f.read(4),integer())==(20,m,n,b'bgen',0x80000009)
assert integer()+24==first and integer()==n and [string() for _ in range(n)]==fam
assert f.tell()==first
db=sqlite3.connect(':memory:')
db.executescript("""
CREATE TABLE Metadata(filename TEXT NOT NULL,file_size INT NOT NULL,last_write_time INT NOT NULL,first_1000_bytes BLOB NOT NULL,index_creation_time INT NOT NULL);
CREATE TABLE Variant(chromosome TEXT NOT NULL,position INT NOT NULL,rsid TEXT NOT NULL,number_of_alleles INT NOT NULL,allele1 TEXT NOT NULL,allele2 TEXT NULL,file_start_position INT NOT NULL,size_in_bytes INT NOT NULL,PRIMARY KEY(chromosome,position,rsid,allele1,allele2,file_start_position)) WITHOUT ROWID;
""")
db.execute("INSERT INTO Metadata VALUES(?,?,0,?,0)",(p+'.bgen',len(bgen),bgen[:1000]))
for i in range(m):
    offset=f.tell()
    sid,rs,c,pos,k=string(),string(),string(),integer(),integer(2)
    assert k==2
    ref,alt=string(4),string(4)
    assert (c,pos,rs,ref,alt)==variants[i]
    compressed,full=integer(),integer()
    data=zlib.decompress(f.read(compressed-4))
    assert len(data)==full and data[:8]==n.to_bytes(4,'little')+b'\x02\x00\x02\x02' and data[8+n:10+n]==b'\x00\x08'
    ploidy=np.frombuffer(data,np.uint8,offset=8,count=n)
    assert np.array_equal(ploidy,2+128*(dosage[i]==-9))
    pr=np.frombuffer(data,np.uint8,offset=10+n).reshape(n,2)
    assert np.array_equal(pr[:,0],255*(dosage[i]==0)) and np.array_equal(pr[:,1],255*(dosage[i]==1))
    db.execute('INSERT INTO Variant VALUES(?,?,?,?,?,?,?,?)',(c,pos,rs,k,ref,alt,offset,f.tell()-offset))
assert f.tell()==len(bgen)
db.commit()
Path(p+'.bgen.bgi').write_bytes(db.serialize())
db.close()
for ext in ['pgen','pvar','psam','bgen','bgen.bgi','sample','vcf.gz','vcf.gz.csi','sav','sav.s1r']:
    src(ext).write_bytes(Path(p+'.'+ext).read_bytes())
print(f'Verified {n} IIDs, {m} variants, and {m*n} genotypes ({np.sum(dosage==-9)} missing) in PGEN, BGEN, VCF and SAV.')
