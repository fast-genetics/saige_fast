from oracle import *
def apicases():
    return [(n,'r',['Rscript','scripts/api.R','@',n]) for n in ('Rfit','RfitQ','RfitSkip','Rread','Rgrm','Rfast','Rcondition','Rgroup','Rbad','Rregular')]
def runapi(c,root):
    n,k,args=c
    folder=P(root)/n
    folder.mkdir(parents=True,exist_ok=False)
    (folder/'call.json').write_text(json.dumps(c)+'\n')
    cmd=['./single' if root=='ref' else './rapi','153']+[root if a=='@' else a for a in args]
    with (folder/'stdout').open('wb') as o,(folder/'stderr').open('wb') as e:
        rc=sp.run(cmd,stdout=o,stderr=e,env=dict(os.environ,CPU='2'),timeout=150).returncode
    (folder/'rc').write_text(str(rc)+'\n')
    print(root,n,rc,flush=True)
if __name__=='__main__':
    for c in apicases():runapi(c,'ref')
