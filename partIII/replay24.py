"""Replay from the package in a fresh directory.  Python 3.12 stdlib, no network."""
from pathlib import Path
from hashlib import sha256
from subprocess import run
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from time import monotonic
import re,sys
if not __debug__:raise RuntimeError('Keep assertions enabled.')
base=Path(__file__).resolve().parent
def main():
    jobs=re.findall(r'python -B -S (\w+)\.py',(base/'STATUS.md').read_text(encoding='utf-8-sig'))
    assert len(jobs)==len(set(jobs))==197 and jobs[0]=='proof30'
    manifest=(base/'SHA256SUMS').read_text(encoding='utf8').splitlines()
    with TemporaryDirectory()as temp:
        d=Path(temp)
        for line in manifest:
            h,k=line.split('  ',1)
            assert not Path(k).is_absolute() and '..' not in Path(k).parts
            data=(base/k).read_bytes()
            assert sha256(data).hexdigest()==h,k
            dst=d/k
            dst.parent.mkdir(exist_ok=True,parents=True)
            dst.write_bytes(data)
        print(len(manifest),'hashes checked',flush=True)
        if sys.argv[1:]==['--hash-only']:return
        def check(k):
            t0=monotonic()
            r=run([sys.executable,'-B','-S',k+'.py'],cwd=d,capture_output=True)
            if r.returncode:raise RuntimeError(k,r.stderr.decode(errors='replace'))
            L=r.stdout.decode().splitlines()
            if k=='proof30':
                assert L[-1]=='All high-dimensional arithmetic and forest tests reproduced'
            else:
                assert L==(d/(k+'.log')).read_text(encoding='utf-8-sig').splitlines(),k
            print(k,'ok',round(monotonic()-t0,1),'s',flush=True)
        if sys.argv[1:]:
            wanted=sys.argv[1:]
            assert all(k in jobs for k in wanted)
            jobs=wanted
        with ThreadPoolExecutor(max_workers=3)as pool:
            list(pool.map(check,jobs))
        print('passed',len(jobs),'requested entry points')
if __name__=='__main__':main()
