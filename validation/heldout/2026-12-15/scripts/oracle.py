import sys,subprocess as sp, os, time, json, random, concurrent.futures, hashlib, re
from pathlib import Path as P
cmds={'g':'createSparseGRM.R','m':'step1_fitNULLGLMM.R','t':'step2_SPAtests.R'}
def sha(b):return hashlib.sha256(b).hexdigest()
def opts(**kw):return ['--'+k+'='+str(v) for k,v in kw.items() if v!=None]
def call(n,step,**kw):
    args=opts(**kw)+[('--SAIGEOutputFile=' if step=='t' else '--outputPrefix=')+'@/'+n+'/out']
    if step!='t':args.append('--nThreads=1')
    return (n,step,args)
def command(c,root):
    n,k,args=c
    return [q.replace('@/',root+'/') for q in args]
def one(c,root='expect'):
    n,k,args=c
    f=P(root)/n; f.mkdir(exist_ok=True,parents=True)
    (f/'call.json').write_text(json.dumps(c)+'\n')
    cmd=['./original','151' if k=='g' else '153','Rscript','/usr/local/bin/'+cmds[k]]+command(c,root)
    t=time.time()
    with (f/'stdout').open('wb') as o,(f/'stderr').open('wb') as e:
        try: rc=sp.run(cmd,stdout=o,stderr=e,timeout=150).returncode
        except sp.TimeoutExpired: rc=124
    (f/'rc').write_text(str(rc)+'\n')
    print(n,rc,round(time.time()-t,2),[p.stat().st_size for p in sorted(f.glob('out*'))],flush=True)
def run(cases,root='expect',workers=2):
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:list(pool.map(lambda c:one(c,root),cases))
def grms():
    cs=[]
    def gr(n,p='base',**kw):cs.append(call(n,'g',plinkFile='in/'+p,**kw))
    gr('Gbase')
    gr('Gmiddle','middle',numRandomMarkerforSparseKin=450)
    gr('Gpublic','public',relatednessCutoff=0.05)
    gr('Gfail','mini')
    gr('Gdiag',isDiagofKinSetAsOne='TRUE')
    gr('Gmaf',minMAFforGRM=0.1)
    gr('Gmissing',maxMissingRateforGRM=0.02)
    cs.append(call('Gfiles','g',bedFile='in/base.bed',bimFile='in/base.bim',famFile='in/base.fam',memoryChunk=0.1))
    r=random.Random(24177)
    for j in range(9):
        gr('Gr%02d'%j,r.choice(['base','middle','public']),numRandomMarkerforSparseKin=r.choice([60,201,521,991]),relatednessCutoff=r.choice([0.075,0.18,0.25]),minMAFforGRM=r.choice([0.01,0.09,0.13]),maxMissingRateforGRM=r.choice([0.025,0.1]),isDiagofKinSetAsOne=r.choice(['TRUE','FALSE']))
    return cs
if __name__=='__main__':
    cs=grms()
    run(cs[:3],'repeat')
    run(cs)
    for n,_,_ in cs[:3]:
        print(n,[(p.name,p.read_bytes()==(P('repeat')/n/p.name).read_bytes()) for p in (P('expect')/n).glob('out*')])
    sp.run(['sha256sum','../root151/usr/local/bin/createSparseGRM.R','../root151/app/.pixi/envs/default/lib/R/library/SAIGE/libs/SAIGE.so','../root151/app/.pixi/envs/default/bin/Rscript'],stdout=open('sha151','w'),check=True)
