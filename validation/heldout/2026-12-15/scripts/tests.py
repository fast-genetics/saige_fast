from models import *
ids=[i.split()[1] for i in P('in/scan.bim').read_text().splitlines()]
c1=ids[4]; c2=ids[4]+','+ids[12]
def geno(fmt,p='scan'):
    a='in/'+p
    return {'bed':dict(bedFile=a+'.bed',bimFile=a+'.bim',famFile=a+'.fam'),
    'pgen':dict(pgenPrefix=a,AlleleOrder='ref-first'),
    'bgen':dict(bgenFile=a+'.bgen',bgenFileIndex=a+'.bgen.bgi',AlleleOrder='ref-first'),
    'vcf':dict(vcfFile=a+'.vcf.gz',vcfFileIndex=a+'.vcf.gz.csi'),
    'sav':dict(savFile=a+'.sav',savFileIndex=a+'.sav.s1r')}[fmt]
fmts=['bed','pgen','bgen','vcf','sav']
group=dict(groupFile='in/gr',annotation_in_groupTest='miss,miss;stop',maxMAF_in_groupTest='0.02,0.1',is_output_markerList_in_groupTest=T)
def test(n,m='q',fmt='bed',p='scan',**kw):
    pre='@/M'+m+'/out'
    d=dict(geno(fmt,p),GMMATmodelFile=pre+'.rda',varianceRatioFile=pre+'.varianceRatio.txt',LOCO=T if m in ('ql','bl') else F,chrom='20' if p=='public' else '7')
    if m in ['qs','bs','qv','bv']:
        d.update(spg)
        if m[1]=='s':d.pop('varianceRatioFile')
    d.update(kw)
    return call(n,'t',**d)
def calibration():
    return [test('Tbasic'),test('Tfirth','b','vcf',is_Firth_beta=T,pCutoffforFirth=0.04,markers_per_chunk=1000),
        test('Tcond','q','pgen',condition=c2),test('Tset','q',**group),test('Tsetb','b',**group,**{'r.corr':1},is_single_in_groupTest=T),
        test('Tsetc','q',**group,condition=c1),test('Tbg','b','bgen'),test('Tsav','b','sav',vcfField='GT'),test('Tbad','q',minMAC=0.1)]
def batch(cases,root='expect',workers=2,tag='batch'):
    def start(i):
        lines=[]
        for c in cases[i::workers]:
            n,k,args=c
            assert k=='t'
            f=P(root)/n;f.mkdir(exist_ok=False,parents=True)
            (f/'call.json').write_text(json.dumps(c)+'\n')
            args=[q.replace('@/',(root if q.startswith('--SAIGEOutputFile=') else 'expect')+'/') for q in args]
            lines.append('\t'.join([str(f)]+args))
        if lines:
            p=P(tag+str(i)+'.tsv')
            p.write_text('\n'.join(lines)+'\n')
            sp.run(['./original','153','Rscript','scripts/fork.R',str(p)],check=True)
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:list(pool.map(start,range(workers)))
if __name__=='__main__':
    cs=calibration()
    run(cs,'repeat',1)
    batch(cs,'expect',1,tag='check')
    for n,_,_ in cs:
        f=P('expect')/n
        print(n,(f/'rc').read_text().strip(),[(p.name,p.stat().st_size,(P('repeat')/n/p.name).exists() and p.read_bytes()==(P('repeat')/n/p.name).read_bytes()) for p in f.glob('out*')],flush=True)
