import hashlib, json, re, sys, collections
from pathlib import Path as P
from oracle import grms,cmds,sha
from models import models,gfile
from api import apicases
from dosage import dose
from extreme import extcases
from campaign import suite
def exports():
    return [('E'+fmt,'e',['--sparseGRMFile='+gfile.replace('@/','ref/'),'--format='+fmt,'--famFile=in/base.fam','--outputPrefix=@/E'+fmt+'/out']) for fmt in ('gcta','grab')]
def export_gold():
    base=P(gfile.replace('@/','ref/'))
    ids=P(str(base)+'.sampleIDs.txt').read_text().splitlines()
    fam=[q.split()[:2] for q in P('in/base.fam').read_text().splitlines()]
    assert [q[1] for q in fam]==ids
    pairs={}
    for row in base.read_text().splitlines()[2:]:
        u,v,x=row.split();a,b=sorted((int(u)-1,int(v)-1))
        pairs[(a,b)]=float(x).hex()
    for c in exports():
        n,k,args=c
        f=P('ref')/n; f.mkdir(exist_ok=True)
        (f/'call.json').write_text(json.dumps(c)+'\n')
        (f/'rc').write_text('0\n')
        (f/'stdout').write_text('')
        (f/'stderr').write_text('')
        (f/'out.triples').write_text(''.join(f'{a}\t{b}\t{x}\n' for (a,b),x in sorted(pairs.items())))
        if n=='Egcta':(f/'out.families').write_text(''.join(f'{a}\t{b}\n' for a,b in fam))
def allcalls():return grms()+models()+extcases()+list(suite())+dose()+apicases()+exports()
def files(f):return sorted([p for p in f.glob('out*') if not ('_P1Mat_Chunk_' in p.name or '_P2Mat_Chunk_' in p.name or p.name.endswith('.singleAssoc.txt_temp'))])
def hashes(paths):return {str(p):sha(p.read_bytes()) for p in paths}
def readfile(p):return p.read_text(errors='replace')
def normalize(s):return ' '.join(re.sub(r'\b(ref|exact|default)/','@/',s).split())
def err(s):
    m=re.search(r'^(?:Error in .*? :[ \t]*|Error:[ \t]*|Error :[ \t]*)(.*?)(?=^Calls:|^In addition:|^Execution halted|^Warning message|\Z)',s,re.M|re.S)
    return normalize(m.group(1)) if m else ''
def messages(f,c):
    stdout=readfile(f/'stdout');stderr=readfile(f/'stderr')
    log={}
    if int(readfile(f/'rc')) or err(stderr):log['error']=err(stderr)
    if c[1]=='g':
        log['counts']=re.findall(r'^M: \d+, N: \d+|^\d+ markers with MAF [^\n]+|^ni: \d+|^length\(sparseMList\$iIndex\):\s*\d+',stdout,re.M)
    if c[1] in ('t','r'):
        log['firth']=re.findall(r'Firth approx was applied to [^\n]+',stdout)
        log['condition']=re.findall(r'is_fastTest is not working for conditional analysis\.',stdout+stderr)
    return log
def portargs(c,root):
    n,k,args=c
    # GRM -> fit -> association runs on the port's own models for the named chain cases.
    # Other associations isolate step 2 by using the frozen original model and ratios.
    chain=(k=='m' or n.startswith(('Aq','Ab','Lq','Lb','Sq','Sb','Vq','Vb','Pq','Pb','Textreme')))
    return [a.replace('@/',(root if chain or a.startswith(('--outputPrefix=','--SAIGEOutputFile=')) else 'ref')+'/') if a!='@' else root for a in args]
def case(c):
    n,k,args=c;f=P('ref')/n
    assert list(c)==json.loads(readfile(f/'call.json')),c
    outputs={p.name:sha(p.read_bytes()) for p in files(f)}
    log=messages(f,c)
    return dict(id=n,kind=k,argv=args,port_args=portargs(c,'MODE'),exit=int(readfile(f/'rc')),files=outputs,log=log,log_sha256=sha(json.dumps(log,sort_keys=True).encode()))
def main():
    export_gold()
    cs=allcalls()
    assert len(cs)==len(set(c[0] for c in cs))
    rows=[case(c) for c in cs]
    print(len(rows),collections.Counter(q['kind'] for q in rows),collections.Counter(q['exit'] for q in rows))
    for x in rows:
        if x['exit'] not in (0,1) or (x['exit']==1 and not x['log'].get('error')):print(x['id'],x['exit'],'manual error review')
    cfg=dict(release='fast-genetics/saige_fast v0.11.0 f24cc10800db4e2d527f795701cedb8c85211c63',linux_sha256=sha(P('../saige_fast-0.11.0').read_bytes()),source151=readfile(P('sha151')),source153=readfile(P('sha153')),images=['3ddcae781a74ceac3406ff2058fdd1fa4ba3df91ae00545359ffbb401d7a7a01','0354ffa5953e3869663a7c07ecff77184ed49edc8d992192946c9ac4fe255528'],original_scripts=cmds,policy=readfile(P('policy.txt')),inputs=hashes(sorted(p for p in P('in').glob('*') if p.is_file())),scripts=hashes(sorted(p for p in P('scripts').glob('*') if p.suffix in ['.py','.R','.c'])+[P('single'),P('original'),P('cli'),P('rapi'),P('build-reference.sh'),P('data-commands.sh')]),calls=rows)
    cfg['scripts']=[dict(file=k,digest=dict(sha256=v)) for k,v in cfg['scripts'].items()]
    P('candidate.json').write_text(json.dumps(cfg,sort_keys=True,indent=1)+'\n')
if __name__=='__main__':main()
