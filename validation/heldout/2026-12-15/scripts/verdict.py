import os,json,sys,time,subprocess as sp,shutil,collections
from freeze import *
from api import runapi
def checkdata(m):
    assert m['linux_sha256']==sha(P('../saige_fast-0.11.0').read_bytes())
    for p,h in (m['inputs']|{item['file']:item['digest']['sha256'] for item in m['scripts']}).items():assert sha(P(p).read_bytes())==h,p
    for q in m['calls']:
        n=q['id']; f=P('ref')/n
        assert {p.name:sha(p.read_bytes()) for p in files(f)}==q['files'],n
        assert int((f/'rc').read_text())==q['exit'],n
        assert messages(f,(n,q['kind'],q['argv']))==q['log'],n
def run(m,root):
    P(root).mkdir(exist_ok=False)
    for i,q in enumerate(m['calls']):
        n=q['id'];k=q['kind']
        if k=='r':
            runapi((n,k,q['argv']),root)
            continue
        d=P(root)/n;d.mkdir()
        cmd=['./cli',root,{'g':'createSparseGRM','m':'fitNULLGLMM','t':'SPAtests','e':'exportSparseGRM'}[k]]+[s.replace('MODE/',root+'/') for s in q['port_args']]
        if k in ('g','t') and root=='exact':cmd.append('--exact')
        (d/'call.json').write_text(json.dumps(cmd)+'\n')
        with (d/'stdout').open('wb') as o,(d/'stderr').open('wb') as e:
            try:rc=sp.run(cmd,stdout=o,stderr=e,timeout=180).returncode
            except sp.TimeoutExpired:rc=124
        (d/'rc').write_text(str(rc)+'\n')
        if i<3 or i%100==0:print(root,i,n,rc,flush=True)
def convert(f,n):
    ids=[x.split()[1] for x in P('in/base.fam').read_text().splitlines()]
    ix={v:i for i,v in enumerate(ids)}
    if n=='Egcta':
        fam=[q.split() for q in readfile(f/'out.grm.id').splitlines()]
        (f/'out.families').write_text(''.join('\t'.join(q)+'\n' for q in fam))
        lines=readfile(f/'out.grm.sp').splitlines()
        ix={str(i):i for i in range(len(ids))}
    else:
        lines=readfile(f/'out.SparseGRM.txt').splitlines()
        if lines and lines[0].split()==['ID1','ID2','Value']:lines=lines[1:]
    tri=[]
    for l in lines:
        a,b,x=l.split()
        u,v=sorted((ix[a],ix[b]))
        tri.append((u,v,float(x).hex()))
    (f/'out.triples').write_text(''.join(f'{a}\t{b}\t{x}\n' for a,b,x in sorted(tri)))
def firstdiff(name,a,b):
    if a==b:return ''
    i=next((j for j,(u,v) in enumerate(zip(a,b)) if u!=v),min(len(a),len(b)))
    if name.endswith('.rda') or b'\x00' in a[:200] or b'\x00' in b[:200]:
        return '%s byte %d: %s -> %s'%(name,i+1,a[i:i+8].hex() or 'EOF',b[i:i+8].hex() or 'EOF')
    start=a.rfind(b'\n',0,i)+1
    line=a.count(b'\n',0,i)+1;col=a.count(b'\t',start,i)+1
    def cell(x):
        if i>=len(x):return 'EOF'
        left=max(x.rfind(b'\t',start,i)+1,start)
        return repr(x[left:].split(b'\n',1)[0].split(b'\t',1)[0].decode(errors='replace')[:120])
    return '%s line %s field %s byte %s: %s -> %s'%(name,line,col,i+1,cell(a),cell(b))
def compare(q,left,right):
    n=q['id'];k=q['kind']
    a=P(left)/n;b=P(right)/n
    changes=[]
    ar=int(readfile(a/'rc'));br=int(readfile(b/'rc'))
    if ar!=br:changes.append(f'exit {ar} -> {br}')
    def loadfiles(d):
        if k=='e' and d.parent.name!='ref':
            try:convert(d,n)
            except Exception as exc:changes.append('export: '+str(exc))
            return {p.name:p for p in files(d) if p.suffix in ['.families','.triples']}
        return {p.name:p for p in files(d)}
    aa=loadfiles(a);bb=loadfiles(b)
    if aa.keys()!=bb.keys():
        if aa.keys()-bb.keys():changes.append('absent '+','.join(sorted(aa.keys()-bb.keys())))
        if bb.keys()-aa.keys():changes.append('extra '+','.join(sorted(bb.keys()-aa.keys())))
    for name in sorted(aa.keys()&bb.keys()):
        diff=firstdiff(name,aa[name].read_bytes(),bb[name].read_bytes())
        if diff:changes.append(diff)
    core=list(changes)
    al=messages(a,(n,k,[]));bl=messages(b,(n,k,[]))
    if left=='ref' and k=='g':
        seq=re.findall(r'(?<![\w.])\d+(?![\w.])',readfile(b/'stderr').replace(',',''))
        counts=al['counts']
        for j,s in enumerate(counts):
            target=[int(x) for x in re.findall(r'\d+',s)]
            if j==1:target=target[:1]
            for num in target:
                if str(num) not in seq and not(j==3 and str(num-int(counts[0].split('N: ')[1])) in seq):changes.append('progress count '+str(num)+' not identified')
    for key in ('error','firth','condition'):
        if al.get(key,[])!=bl.get(key,[]):
            changes.append(f"{key}: {str(al.get(key))[:220]} -> {str(bl.get(key))[:220]}")
    notes=[l for l in readfile(b/'stderr').splitlines() if 'Note:' in l]
    return dict(id=n,kind=k,comparison=right+' vs '+left,first=changes[0] if changes else '',core=core,all=changes,notes=len(notes))
def report(m):
    # A negative control goes through the same byte comparator, in memory.
    a=P('ref/Tbasic/out').read_bytes()
    i=a.index(b'4.',a.index(b'\n'))
    b=a[:i]+bytes([a[i]^1])+a[i+1:]
    diff=firstdiff('out',a,b)
    assert diff and 'byte '+str(i+1)+':' in diff and not firstdiff('out',a,a)
    print('negative control',diff)
    for left,right in [('ref','exact'),('ref','default'),('exact','default')]:
        out=[compare(q,left,right) for q in m['calls']]
        tag=right+'-vs-'+left
        P(tag+'.json').write_text(json.dumps(out,indent=1)+'\n')
        P(tag+'.tsv').write_text('case\tfirst difference\tnotes\n'+''.join(x['id']+'\t'+x['first'].replace('\t',' ')+'\t'+str(x['notes'])+'\n' for x in out if x['first']))
        print(tag,len(out),'differ',sum(bool(x['all']) for x in out),'files or status',sum(bool(x['core']) for x in out),'notes',sum(x['notes']>0 for x in out),collections.Counter(x['kind'] for x in out if x['all']),flush=True)
if __name__=='__main__':
    assert sha(P('manifest.json').read_bytes())==readfile(P('manifest.sha256')).split()[0]
    m=json.loads(readfile(P('manifest.json')))
    checkdata(m)
    if sys.argv[1]=='once':
        assert not P('exact').exists() and not P('default').exists()
        for root in ('exact','default'):run(m,root)
        checkdata(m)
    if sys.argv[1] in ('once','compare'):report(m)
