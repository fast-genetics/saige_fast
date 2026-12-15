from models import *
def serial_one(c,root,cpu):
    n,k,args=c
    f=P(root)/n;f.mkdir(exist_ok=True,parents=True)
    (f/'call.json').write_text(json.dumps(c)+'\n')
    cmd=['./single','153','Rscript','/usr/local/bin/'+cmds[k]]+command(c,root)
    t=time.time()
    with (f/'stdout').open('wb') as o,(f/'stderr').open('wb') as e:
        try: rc=sp.run(cmd,stdout=o,stderr=e,timeout=180,env=dict(os.environ,CPU=str(cpu))).returncode
        except sp.TimeoutExpired: rc=124
    (f/'rc').write_text(str(rc)+'\n')
    print(root,n,rc,round(time.time()-t,2),[p.stat().st_size for p in sorted(f.glob('out*'))],flush=True)
def paired(cs,root):
    def lane(j):
        for c in cs[j::2]:serial_one(c,root,j)
    with concurrent.futures.ThreadPoolExecutor(2) as pool:list(pool.map(lane,range(2)))
if __name__=='__main__':
    cs=models()
    subset=[cs[i] for i in (0,5,2)]
    for rt in ('probe','ref'):paired(subset,rt)
    for n,_,_ in subset:
        for p in (P('ref')/n).glob('out*'):
            print('repeat',p,p.read_bytes()==(P('probe')/n/p.name).read_bytes(),flush=True)
            assert p.read_bytes()==(P('probe')/n/p.name).read_bytes()
    paired([c for c in cs if c not in subset],'ref')
