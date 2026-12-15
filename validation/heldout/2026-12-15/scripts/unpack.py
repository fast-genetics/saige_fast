from registry import *
import tempfile,shutil,subprocess,tarfile,pathlib
v=sys.argv[1]
m,cfg=manifest(v)
dest=pathlib.Path('root'+v)
dest.mkdir(exist_ok=True)
for j,l in enumerate(m['layers']):
    dig=l['digest'][7:]
    print(j,dig,flush=True)
    for i in range(3):
        with tempfile.NamedTemporaryFile(dir='.') as f:
            try:
                with get('blobs',dig) as response: shutil.copyfileobj(response,f,1024*1024)
                f.flush(); f.seek(0)
                assert hashlib.file_digest(f,'sha256').hexdigest()==dig
            except Exception as exc:
                print(exc,flush=True)
                if i==2: raise
                continue
            f.seek(0)
            with tarfile.open(fileobj=f,mode="r|gz") as t:
                for e in t:
                    if '/.wh.' in e.name: 
                        print('whiteout',e.name)
                        p=dest/e.name.replace('/.wh.','/')
                        assert p.resolve().is_relative_to(dest.resolve())
                        if p.is_dir(): shutil.rmtree(p)
                        elif p.is_file() or p.is_symlink(): p.unlink()
                    elif not e.isdev(): t.extract(e,dest,filter='tar')
            break
print("Ready",v,flush=True)
