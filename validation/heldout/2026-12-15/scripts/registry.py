import urllib.request as url, json, hashlib, os, sys
repo = "wzhou88/saige"
def auth():
    return json.load(url.urlopen(f"https://auth.docker.io/token?service=registry.docker.io&scope=repository:{repo}:pull"))["token"]
def get(what,dig):
    return url.urlopen(url.Request("https://registry-1.docker.io/v2/"+repo+"/"+what+"/sha256:"+dig,headers={"Authorization":"Bearer "+auth(),"Accept":"application/vnd.docker.distribution.manifest.v2+json, application/vnd.oci.image.manifest.v1+json, application/vnd.oci.image.index.v1+json"}),timeout=150)
def read(what,dig):
    d=get(what,dig).read()
    assert hashlib.sha256(d).hexdigest()==dig
    return json.loads(d)
def manifest(v):
    h={"153":"0354ffa5953e3869663a7c07ecff77184ed49edc8d992192946c9ac4fe255528","151":"3ddcae781a74ceac3406ff2058fdd1fa4ba3df91ae00545359ffbb401d7a7a01"}[v]
    m=read("manifests",h)
    if 'manifests' in m:
        m=read("manifests",next(x['digest'][7:] for x in m['manifests'] if x['platform']['architecture']=='amd64'))
    cfg=read("blobs",m["config"]["digest"][7:])
    print(v,[(x['digest'][:18],x['size']) for x in m["layers"]],cfg['config']['Env'],cfg['config'].get('Entrypoint'),cfg['config'].get('Cmd'),flush=True)
    return m,cfg
if __name__=='__main__':
    for v in ('153','151'): manifest(v)
