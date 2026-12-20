"""Run in a local copy under CPython 3.12, python -B -S second/run.py."""
import sys,time,json,subprocess,concurrent.futures
from pathlib import Path
base=Path(__file__).resolve().parent
if not __debug__ or not sys.flags.no_site or not sys.dont_write_bytecode:
    raise SystemExit('Use python -B -S second/run.py with assertions enabled')
logs=base/'logs'
logs.mkdir(exist_ok=True)
groups={
 'connected':['chain_ref','connected/audit','vale','cone_ref ART'],
 'right':['connected/right','connected/crosscheck'],
 'summary':['forest/summary','ledger','paths'],
 'ade':['oldideal/audit','ade/audit'],
 'recursion':['recursion/audit'],
 'bigbd':['highconnected chains '+' '.join(map(str,range(26,40)))],
 'ideal':['ideal/auxiliary','ideal/audit','covered'],
 'forkold':['fork','oldD'],
 'initial':['initials','roots','forest/audit'],
 'aux':['forest/high 26 27 31 32 33 34 36','forest/arcs','forest/rank28','forest/reduction','forest/rays','forest/columns'],
 'middle':['reduce','joint','special','pair','early','collar','arc','rich','cuff','knot','hinge'],
 'checks':['adversarial'],
 'pivot':['forest/pivot_check','forest/controls'],
 'tail':['tail/'+x for x in 'twowall sixteen smallrank rays mix rim isolated tangent spin'.split()],
 'late':['late/'+x for x in 'arithmetic dual finite singleton moves little forest_end last rank21 oak'.split()]}
def name(x):return x.split()[0].replace('/','_')
def task(group):
    for text in groups[group]:
        label=name(text)
        path=logs/(label+'.log')
        (logs/(label+'.json')).unlink(missing_ok=True)
        argv=[s if s!='ART' else str(base.parent/'partIII')for s in text.split()]
        now=time.monotonic()
        with path.open('wb')as f:
            rc=subprocess.run([sys.executable,'-B','-S','-X','utf8','-u',str(base/'dispatch.py'),label,*argv],stdout=f,stderr=subprocess.STDOUT,cwd=base).returncode
        print(label,rc,round(time.monotonic()-now,1),flush=True)
        if rc:raise RuntimeError(path.read_text(encoding='utf8')[-1400:])
if __name__=='__main__':
    jobs=sys.argv[1:] or ['initial','bigbd','forkold','connected','ade','aux','late','tail','middle','ideal','pivot','right','recursion']
    if not sys.argv[1:]:assert set(jobs)==groups.keys()-{'summary','checks'}
    with concurrent.futures.ThreadPoolExecutor(4)as pool:list(pool.map(task,jobs))
    if not sys.argv[1:]:
        task('checks')
        task('summary')
        subprocess.run([sys.executable,'-B','-S','-X','utf8',str(base/'summary.py')],check=True,cwd=base)
