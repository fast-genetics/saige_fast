import csv,json,collections,shlex,hashlib
from pathlib import Path as P
m=json.loads(P('manifest.json').read_bytes())
ds=[json.loads(P(k+'.json').read_bytes()) for k in ['exact-vs-ref','default-vs-ref','default-vs-exact']]
models={(a,b):c for a,b,c in (l.split('\t',2) for l in P('objects.tsv').read_text().splitlines())}
rows=[]
def what(c,a):
    n=c['id']
    if not a['first']:return 'match'
    if not a['core']:return 'diagnostic or progress only'
    if n=='Mconstant':return 'one-class binary trait accepted'
    if n=='Mdup':return 'duplicate phenotype ID rejected'
    if n=='Mnotfound':return 'empty intersection panic'
    if n=='Hshort':return 'truncated BED rejected'
    if c['kind']=='g':return 'middle pair'
    if c['kind']=='m' or n.startswith('Rfit'):return 'model or ratio'
    if a['first'].startswith('exit'):return 'conditional stop'
    if any('MODE/M' in s for s in c['port_args']):return 'association using own fit'
    if any('--groupFile=' in s for s in c['argv']):return 'group test'
    return 'conditional association'
for c,ex,de,dd in zip(m['calls'],*ds,strict=True):
    n=c['id'];assert n==ex['id']==de['id']==dd['id']
    name={'m':'fitNULLGLMM','g':'createSparseGRM','t':'SPAtests','e':'exportSparseGRM','r':'R function'}[c['kind']]
    command=shlex.join(([name] if c['kind']!='r' else [])+c['port_args'])
    rows.append([n,name,c['exit'],int(P('exact',n,'rc').read_text()),int(P('default',n,'rc').read_text()),ex['first'],de['first'],dd['first'],dd['notes'],models.get(('exact',n),''),what(c,ex),command])
head=['case','command','reference_exit','exact_exit','default_exit','first_exact_vs_original','first_default_vs_original','first_default_vs_exact','default_note_lines','R_object_exact_vs_original','exact_difference_context','port_arguments_replace_MODE_with_mode']
for filename,values in [('all-calls.tsv',rows),('first-differences.tsv',[row for row in rows if any(row[5:8])])]:
    with open(filename,'w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(head);w.writerows(values)
    print(filename,len(values))
print(collections.Counter(q[-2] for q in rows))
for i in range(5,8):print(head[i],sum(bool(q[i]) for q in rows))
for n in ('Gmiddle','Gr00','Gr02','Gr03'):
    e=next(P('exact',n).glob('*.mtx'));d=next(P('default',n).glob('*.mtx'))
    a=e.read_text().splitlines()[2:];b=d.read_text().splitlines()[2:];extra=set(b)-set(a)
    assert len(extra)==1 and not set(a)-set(b)
    print(n,extra)
