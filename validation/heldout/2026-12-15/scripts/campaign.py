from plan import *
from serial import serial_one
def suite():
    seen=set()
    for c in initial()+sets()+randomized():
        s=tuple(c[2][:-1])
        if s in seen:continue
        seen.add(s)
        yield c
def launch(cases,root='ref',tag='refs',workers=2):
    def start(i):
        lines=[]
        for c in cases[i::workers]:
            n,k,args=c
            assert k=='t'
            f=P(root)/n;f.mkdir(exist_ok=False,parents=True)
            (f/'call.json').write_text(json.dumps(c)+'\n')
            args=[q.replace('@/',(root if q.startswith('--SAIGEOutputFile=') else 'ref')+'/') for q in args]
            lines.append('\t'.join([str(f)]+args))
        if lines:
            p=P(tag+str(i)+'.tsv')
            p.write_text('\n'.join(lines)+'\n')
            sp.run(['./single','153','Rscript','scripts/fork.R',str(p)],env=dict(os.environ,CPU=str(i)),check=True)
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:list(pool.map(start,range(workers)))
def repro():
    cs=calibration()
    launch(cs,'fresh','fresh',1)
    for n,k,aa in cs:
        cmd=(n,k,[arg if arg.startswith('--SAIGEOutputFile=') else arg.replace('@/','ref/') for arg in aa])
        serial_one(cmd,'clean',1)
        def snapshot(rt):return {p.name:sha(p.read_bytes()) for p in (P(rt)/n).iterdir() if p.name in ('rc','out','out.index','out.markerList.txt','out.singleAssoc.txt')}
        print(n,snapshot('clean')==snapshot('fresh'),flush=True)
        assert snapshot('clean')==snapshot('fresh')
if __name__=='__main__':
    repro()
    cs=list(suite())
    print('Planned',len(cs),flush=True)
    launch(cs)
