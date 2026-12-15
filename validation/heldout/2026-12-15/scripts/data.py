from pathlib import Path as P
import numpy as np,shutil
r=np.random.default_rng(881991)
d=P('in')
def read(prefix):
    fam=(d/(prefix+'.fam')).read_text().splitlines()
    g=np.fromfile(d/(prefix+'.bed'),dtype='u1',offset=3).reshape(-1,(len(fam)+3)//4)
    geno=((g[:,:,None] >> (np.arange(4)*2))&3).reshape(len(g),-1)[:,:len(fam)]
    return fam,geno
def write(prefix,fam,geno,bim):
    (d/(prefix+'.fam')).write_text('\n'.join(fam)+'\n')
    (d/(prefix+'.bim')).write_text('\n'.join(bim)+'\n')
    buf=np.pad(geno,((0,0),(0,-geno.shape[1]%4))).reshape(len(geno),-1,4)
    (d/(prefix+'.bed')).write_bytes(b'\x6c\x1b\x01'+np.sum(buf << (np.arange(4)*2),axis=-1).astype('u1').tobytes())
fam,g=read('fit')
n=len(fam)
bim=[f'{7+i//700}\tfit{i+1}\t0\t{101+i%700*23}\tA\tC' for i in range(len(g))]
write('base',fam,g,bim)
sel=np.r_[0:160,159,160:319]
dupfam=[fam[i] for i in sel]
dupfam[160]='pop4\tdup_middle\t0\t0\t0\t-9'
write('middle',dupfam,g[:,sel],bim)
x=read('rare')[1]; x[:35]=g[:35]
x[::13]=np.where(x[::13]==0,3,np.where(x[::13]==3,0,x[::13]))
x[36]=3; x[37]=1; x[38,:150]=1
x[39]=3; x[39,0]=2
x[40]=3; x[40,0:3]=2
x[41]=3; x[41,:8]=2
x[42]=3; x[42,:10]=2
x[43]=3; x[43,:11]=2
x[44]=3; x[44,:12]=2
x[45]=3; x[45,:13]=2
x[46]=3; x[46,:15]=2
x[47]=3; x[47,:24]=2
x[48]=3; x[48,:80]=2
x[49]=3; x[49,:100]=0
x[50]=x[1]
x[51]=np.where(x[1]==0,3,np.where(x[1]==3,0,x[1]))
idx=r.permutation(n)
ids=[]; markers=[]
for i in range(len(x)):
    ref,alt=[('G','A'),('C','T'),('T','G'),('G','GA'),('CC','C')][i%5]
    pos=49755217+43*i
    ids.append(f'7:{pos}:{ref}:{alt}')
    markers.append(f'7\t{ids[-1]}\t0\t{pos}\t{alt}\t{ref}')
order=[fam[i] for i in idx]
write('scan',order,x[:,idx],markers)
write('repeat',order,x[:80,idx],markers[:9]+[markers[9].replace(ids[9],ids[5])]+markers[10:80])
write('dupsample',order[:-1]+[order[0]],x[:80,idx],markers[:80])
write('short',order,x[:87,idx],markers[:120])
write('mini',order,x[:81,idx],markers[:81])
y=np.array([float(q.split()[2]) for q in (d/'fit.pheno.tsv').read_text().splitlines()[1:]])
binary=(y+0.95*(x[2]==0)+0.6*(x[42]==2)>0.92).astype(int)
rows=['IID\tq\tb\tage\tsex\tgroup\tsignal']
for i in r.permutation(n):
    rows.append(f'{fam[i].split()[1]}\t{y[i] if i not in (72,108) else "NA"}\t{binary[i]}\t{r.integers(18,91)}\t{i%2}\tg{i%3}\t{int(x[2,i]==0)+0.00001*y[i]}')
(d/'trait').write_text('\n'.join(rows)+'\n')
(d/'dupTrait').write_text('\n'.join(rows+[rows[2]])+'\n')
(d/'subset').write_text('\n'.join(ids[i] for i in [0,3,8,11,37,39,45,47,54,563,780,1143])+'\n')
(d/'backwards').write_text('\n'.join(ids[i] for i in [30,12,4,46,54,20])+'\n')
(d/'zero').write_text('7:450:A:C\n')
(d/'ranges').write_text('7\t49755217\t49756120\n7\t49757400\t49757880\n')
(d/'onecol').write_text('1.0001\n')
for w in (False,True):
    lines=[]
    for j,ii in enumerate([[40,41,42,43,44,45,46,47,48],[39,41,43,47],[47],[28,29,32,34,44,51,55,72],list(range(90,155))]):
        lines.append('LOCI%d var '%j+' '.join(ids[i] for i in ii))
        lines.append('LOCI%d anno '%j+' '.join('miss' if i%3 else 'stop' for i in ii))
        if w: lines.append('LOCI%d weight '%j+' '.join(str(round(1.1+0.21*(i%5),2)) for i in ii))
    (d/('wg' if w else 'gr')).write_text('\n'.join(lines)+'\n')
print('cases',sum(binary),'condition',ids[4],ids[12],ids[29])
