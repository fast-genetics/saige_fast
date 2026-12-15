from oracle import *
T='TRUE';F='FALSE'
gfile='@/Gbase/out_relatednessCutoff_0.125_2000_randomMarkersUsed.sparseGRM.mtx'
spg=dict(sparseGRMFile=gfile,sparseGRMSampleIDFile=gfile+'.sampleIDs.txt')
def aux():
    import numpy as np
    r=np.random.default_rng(518579)
    fam=P('in/public.fam').read_text().splitlines()
    with open('in/public.pheno','w') as f:
        print('IID','b','q','age','sex',sep='\t',file=f)
        for k in r.permutation(len(fam)):
            print(fam[k].split()[1],int(r.random()<0.24),round(r.normal(),6),r.integers(20,70),k%2,sep='\t',file=f)
    P('in/include').write_text(''.join('id%d\n'%i for i in r.permutation(320)[:241]))
    P('in/small').write_text(''.join('id%d\n'%i for i in range(1,121)))
    P('in/empty').write_text('NA99999\n')
    m=P(gfile.replace('@/','expect/'))
    P('in/cut.mtx').write_bytes(m.read_bytes()[:-82])
    P('in/dupid').write_bytes(b'id2\n'+P(str(m)+'.sampleIDs.txt').read_bytes().split(b'\n',1)[1])
    P('in/stray').write_text('IID\tq\tb\tage\tsex\n'+'\n'.join('z%d\t%d\t%d\t50\t1'%(j,j,j%2) for j in range(300))+'\n')
    P('in/cut.vcf.gz').write_bytes(P('in/scan.vcf.gz').read_bytes()[:-12970])
    P('in/cut.vcf.gz.csi').write_bytes(P('in/scan.vcf.gz.csi').read_bytes())
    P('in/cut.sav').write_bytes(P('in/scan.sav').read_bytes()[:-2691])
    P('in/cut.sav.s1r').write_bytes(P('in/scan.sav.s1r').read_bytes())
    P('in/multiVR').write_text('1.01\tnull\t1\n0.97\tnull\t2\n')
    P('in/flat').write_text('IID\tb\tq\n'+''.join('id%d\t1\t0\n'%i for i in range(1,322)))
    for suffix in ['bed','bim','fam']: P('in/weird.'+suffix).write_bytes(P('in/mini.'+suffix).read_bytes())
    v=P('in/weird.bim').read_text().splitlines()
    v=[q.replace(q.split()[1],('00'+str(j)) if j!=4 else 'rs2222') for j,q in enumerate(v)]
    P('in/weird.bim').write_text('\n'.join(v)+'\n')
def models():
    cs=[]
    def fit(n,ph='q',prefix='base',**kw):
        d=dict(plinkFile='in/'+prefix,phenoFile='in/trait',phenoCol=ph,traitType='binary' if ph=='b' else 'quantitative',covarColList='age,sex',LOCO=F)
        d.update(kw)
        cs.append(call('M'+n,'m',**d))
    for q in ('q','b'):
        fit(q,q)
        fit(q+'l',q,LOCO=T,isCovariateOffset=F)
        fit(q+'s',q,**spg,useSparseGRMtoFitNULL=T)
        fit(q+'v',q,**spg,useSparseGRMforVarRatio=T)
        fit(q+'p',q,'public',phenoFile='in/public.pheno')
    fit('defaults','b',traitType=None,covarColList=None,LOCO=None)
    fit('none',covarColList=None)
    fit('inv',invNormalize=T)
    fit('factor','b',covarColList='group,age',qCovarColList='group')
    fit('skip',skipVarianceRatioEstimation=T)
    fit('dup',phenoFile='in/dupTrait')
    fit('notfound',phenoFile='in/stray')
    fit('constant','b',phenoFile='in/flat',covarColList=None)
    fit('empty',SampleIDIncludeFile='in/empty')
    fit('include',SampleIDIncludeFile='in/include')
    fit('cut',useSparseGRMtoFitNULL=T,sparseGRMFile='in/cut.mtx',sparseGRMSampleIDFile=spg['sparseGRMSampleIDFile'])
    fit('dupid',useSparseGRMforVarRatio=T,sparseGRMFile=gfile,sparseGRMSampleIDFile='in/dupid')
    fit('sep',plinkFile=None,bedFile='in/base.bed',famFile='in/base.fam',bimFile='in/base.bim')
    fit('signal','signal',isCovariateOffset=F)
    fit('category',isCateVarianceRatio=T,cateVarRatioMinMACVecExclude='10,125.5',cateVarRatioMaxMACVecInclude='125.5')
    opt=dict(tol=0.011,maxiter=4,tolPCG='1e-6',maxiterPCG=23,SPAcutoff=3,numRandomMarkerforVarianceRatio=14,memoryChunk=0.25,tauInit='1,0.11',traceCVcutoff=0.02,nrun=18,ratioCVcutoff=0.012,IsOverwriteVarianceRatioFile=T,isCovariateTransform=F,isDiagofKinSetAsOne=T,minMAFforGRM=0.18,maxMissingRateforGRM=0.02,minCovariateCount=8,includeNonautoMarkersforVarRatio=T,isCovariateOffset=F)
    for key,v in opt.items():fit('x'+key,**{key:v})
    r=random.Random(801138)
    for i in range(24):
        kw=dict(r.sample(list(opt.items()),r.randint(2,7)))
        kw.update(dict(LOCO=r.choice([T,F]),covarColList=r.choice(['age','sex','age,sex'])))
        if i%5==0:kw.update(spg,useSparseGRMforVarRatio=T)
        if i%5==1:kw.update(spg,useSparseGRMtoFitNULL=T,LOCO=F)
        fit('r%02d'%i,r.choice(['q','b']),**kw)
    return cs
if __name__=='__main__':
    aux()
    cs=models()
    run([cs[i] for i in (0,5,2)],'repeat')
    run(cs)
