"""Rebuild every table in a clean scratch directory. Python 3.12, no dependencies."""
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import check_output
from shutil import copyfile
from concurrent.futures import ThreadPoolExecutor
import sys,ast
if not __debug__:raise RuntimeError('Enable assertions.')
ROOT=Path(__file__).resolve().parent
def same_log(name,a,b):
    # set iteration affects only the order of printed Counter entries with equal counts.
    if name not in ('separate','spectrum'):return a==b
    def parse(line):
        left,sep,right=line.partition('Counter(')
        if not sep:return line
        assert right.endswith(')')
        obj=ast.literal_eval(right[:-1])
        assert type(obj)==dict and all(type(k)==str and type(v)==int for k,v in obj.items())
        return left,obj
    return list(map(parse,a))==list(map(parse,b))
def check(d,sub,name):
    p=d/sub/(name+'.py')
    out=check_output([sys.executable,'-B','-S',p.name],cwd=p.parent)
    a=out.decode('utf-8-sig').splitlines()
    b=lines(ROOT/sub/(name+'.log'))
    if not same_log(name,a,b):
        j=next((i for i,(x,y)in enumerate(zip(a,b))if x!=y),min(len(a),len(b)))
        print('Output changed',sub,name,j+1,a[j:j+1],b[j:j+1],flush=True)
        return False
    print('OK',sub,name,flush=True)
    return True
def lines(p):
    return p.read_text(encoding='utf-8-sig').splitlines()
def tables(d):
    seq='blocks targets separate spectrum coverage light whole joined anchor cross scale pinch tail'.split()
    return [check(d,'ade',name)for name in seq]
def more(d):
    seq='ideal extension projection algebra path metrics fork near chain frame double determinants forest forest_check fourth third bare empty halfradius'.split()
    return [check(d,'recursion',s)for s in ('face_check','algebra','forest_check')]+[check(d,'idealhalf',name)for name in seq]
def main():
    with TemporaryDirectory()as tmp:
        d=Path(tmp)
        for sub in ('recursion','idealhalf','ade'):
            (d/sub).mkdir()
            for f in (ROOT/sub).iterdir():
                if f.is_file()and f.suffix in ('.py','.json','.log'):
                    copyfile(f,d/sub/f.name)
        assert not list(d.rglob('*.tsv'))
        with ThreadPoolExecutor(max_workers=2)as pool:
            a=pool.submit(tables,d)
            b=pool.submit(more,d)
            results=a.result()+b.result()
        expected={p.name for p in (ROOT/'ade').glob('*.tsv')}
        actual={p.name for p in (d/'ade').glob('*.tsv')}
        assert len(expected)==45 and actual==expected,(expected-actual,actual-expected)
        diff=[name for name in sorted(expected) if lines(d/'ade'/name)!=lines(ROOT/'ade'/name)]
        assert not diff,diff
        assert lines(d/'ade/remaining.tsv')==['dimension\tgraph\tlabel']
        print('Rebuilt and matched',len(actual),'TSV files. No remaining labels.')
        assert len(results)==35 and all(results)
        print('Matched all 35 direct entry logs, including tail with its nested tests.')
if __name__=='__main__':main()
