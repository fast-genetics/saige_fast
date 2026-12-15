import json,subprocess as s,gzip,os
from pathlib import Path as P
def binary(p):
    b=p.read_bytes()
    return gzip.decompress(b) if p.suffix=='.rda' and b.startswith(b'\x1f\x8b') else b
m=json.loads(P('manifest.json').read_text())
def one(n):
    q=next(c for c in m['calls'] if c['id']==n)
    f=P('haswell')/n;f.mkdir(exist_ok=True,parents=True)
    args=[a.replace('@/','haswell/' if a.startswith(('--outputPrefix=','--SAIGEOutputFile=')) else 'ref/') for a in q['argv']]
    cmd=['./haswell-launch','153','Rscript','/usr/local/bin/'+m['original_scripts'][q['kind']]]+args
    (f/'cmd').write_text(json.dumps(cmd)+'\n')
    with open(f/'stdout','wb') as o,open(f/'stderr','wb') as e:
        rc=s.run(cmd,stdout=o,stderr=e,timeout=70).returncode
    (f/'rc').write_text(str(rc)+'\n')
    print(n,'status',rc,'port',P('exact',n,'rc').read_text().strip(),'equal to port',[(a,(f/a).exists() and P('exact',n,a).exists() and binary(f/a)==binary(P('exact',n,a))) for a in q['files']],flush=True)
for n in ('Mq','Mb','Mqs','Mqp','Mconstant','Mdup','Mnotfound','Tcond','R0080','Tset','WbO','Hcutvcf','Hshort'):one(n)
