"""Independently replay the new closing certificates, then join by label.
This checks local arithmetic and bookkeeping, not the geometric implications."""
from pathlib import Path
from subprocess import check_output
import sys
if not __debug__:raise RuntimeError('Enable assertions')
here=Path(__file__).resolve().parent
def replay(name):
    p=here/name
    raw=check_output([sys.executable,'-B','-S',p.name],cwd=p.parent)
    assert raw.decode('utf-8-sig').splitlines()==p.with_suffix('.log').read_text(encoding='utf-8-sig').splitlines(),name
    print('OK',name,flush=True)
def main():
    for f in ['inventory.py','../idealhalf/top.py','pinch24.py','../idealhalf/top24.py','cuts24.py','short.py','product22.py','e6point.py','ordinary.py','../idealhalf/midpoint.py','seal.py']:
        replay(f)
    from short import keys,more
    done=keys+more+[
        ('D24+A1','idealA1'),('D23+A1','isolated'),('D23+A1','idealA1'),
        ('D21+A1+A1+A1','idealA1'),('D22+A1+A1','ordinary'),('D16+E8','ordinary'),
        ('D16+D4+A1+A1','idealA1'),('D16+D5+A1','idealA1'),('D16+E6','ordinary'),('D21+A1','ordinary'),('D22+A1','ordinary'),('D21+A1','idealA1'),('D22+A1','idealA1'),
        ('D21+A1','isolated'),('D22+A1','isolated')]
    assert len(set(done))==len(done)
    initial=set()
    for n in range(22,26):
        for line in (here/('unresolved%d.tsv'%n)).read_text(encoding='utf-8-sig').splitlines():
            title,*terms=line.split()
            for term in terms:
                label=term.split('=')[0]
                assert (title,label)not in initial
                initial.add((title,label))
    assert set(done)<=initial
    remaining=initial-set(done)
    assert not remaining and len(initial)==33
    print('labels before',len(initial),'closed',len(done),'remaining',len(remaining))
    data=['dimension\tgraph\tlabel']
    for n in range(22,26):
        rows=sorted((t,s)for t,s in remaining if sum(int(b[1:])for b in t.split('+'))==n)
        print(n,'disconnected types',len(set(t for t,s in rows)),'labels',len(rows))
        data.extend('%d\t%s\t%s'%(n,t,s)for t,s in rows)
    (here/'remaining.tsv').write_text('\n'.join(data)+'\n',encoding='utf-8')
if __name__=='__main__':main()
