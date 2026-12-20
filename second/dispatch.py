"""One process per audit. Capture every opened source, input, and generated data file."""
from pathlib import Path
import sys,os,json,hashlib,runpy,time
here=Path(__file__).resolve().parent
archive=(here.parent/'partIII').resolve()
if not __debug__ or not sys.flags.no_site or not sys.dont_write_bytecode:raise SystemExit('need -B -S without -O')
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    rel,entry,*args=sys.argv[1:]
    target=(here/(entry+'.py')).resolve()
    assert target.is_relative_to(here)
    reads=set();writes=set()
    def hook(name,fields):
        if name=='open':
            p,m,f=fields
            if not isinstance(p,(bytes,str)):return
            k=Path(os.fsdecode(p)).absolute()
            if k.is_relative_to(archive):
                if k.suffix not in ('.json','.tsv'):raise PermissionError(str(k))
                if f & (os.O_CREAT|os.O_TRUNC|os.O_WRONLY|os.O_RDWR):raise PermissionError(str(k))
            if k.is_relative_to(here.parent):
                (writes if f & (os.O_CREAT|os.O_TRUNC|os.O_WRONLY|os.O_RDWR) else reads).add(k)
            if k.suffix=='.py' and k.is_relative_to(here.parent) and not k.is_relative_to(here):raise PermissionError(str(k))
        if name.startswith('socket.')or name in ('os.system','subprocess.Popen'):raise PermissionError(name)
    sys.addaudithook(hook)
    sys.argv=[str(target),*args]
    sys.path[0]=str(target.parent)
    t=time.monotonic()
    runpy.run_path(str(target),run_name='__main__')
    def fingerprints(paths):
        return {p.relative_to(here.parent).as_posix():digest(p)for p in sorted(paths)if p.is_file()}
    meta=dict(entry=entry,args=['partIII' if a==str(archive) else a for a in args],seconds=round(time.monotonic()-t,3),inputs=fingerprints(reads.copy()),outputs=fingerprints(writes.copy()))
    (here/'logs'/(rel+'.json')).write_text(json.dumps(meta,indent=2))
if __name__=='__main__':main()
