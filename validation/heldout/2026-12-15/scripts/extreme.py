from serial import *
from tests import *
import numpy as np
def generate():
    sp.run(['python','scripts/simulate.py','--n','2107','--m','735','--k','2','--fst','0.01','--related','0.12','--ld','0.82','--founders','184','--missing','0.002','--seed','573319','--out','in/ld'],check=True)
    n=2107
    x=np.fromfile('in/ld.bed',dtype='u1',offset=3).reshape(735,-1)
    gg=np.take([2,0,1,0],((x[:,:,None] >> (np.arange(4)*2))&3).reshape(735,-1)[:,:n])
    j=int(np.argmin(abs(gg[:70].mean(axis=1)-0.78)))
    r=np.random.default_rng(758335)
    y=gg[j]+r.normal(size=n)*0.105
    rows=['IID\tq\tb']
    for i in r.permutation(n):rows.append('id%d\t%.10f\t%d'%(i+1,y[i],int(y[i]>0.5)))
    P('in/extreme').write_text('\n'.join(rows)+'\n')
    P('in/ld.bim').write_text(P('in/ld.bim').read_text().replace('\n1\t','\n7\t').replace('1\ts1\t','7\ts1\t'))
    print('strong genetic predictor',j+1,flush=True)
def extcases():
    return [call('Mextreme','m',plinkFile='in/ld',phenoFile='in/extreme',phenoCol='q',traitType='quantitative',LOCO=F,skipVarianceRatioEstimation=T,maxiter=3),
        test('Textreme','extreme','bed','ld',varianceRatioFile=None),
        test('Textreme2','extreme','bed','ld',varianceRatioFile=None,AlleleOrder='ref-first',minMAC=10,impute_method='mean')]
if __name__=='__main__':
    generate()
    for c in extcases():
        serial_one(c,'ref',1)
