"""General angles, dimensions 24 to 30. Only necessary conditions."""
import sys
from contextlib import redirect_stdout
from io import StringIO
from tower import *
import central
import summit
from product import designs,model,direct,dp,passes
from fan import verify
def ideal(write=False):
    with redirect_stdout(StringIO()) as buf:central.check()
    assert buf.getvalue().splitlines()==(base/'central.log').read_text(encoding='utf-8-sig').splitlines()
    summit.pair()
    ds=[(t,r,V,model(t,r,V))for t,r,V in designs(32)]
    for n in range(24,31):
        total,first,last=dp(ds,n-1)
        T=list(direct(ds,n-1))
        L=[(l,x)for l,x,y in T if passes(x,y)]
        assert len(T)==first and len(L)==last and len(set(l for l,x in L))==last
        W=[]
        for l,x in L:
            if l.count('E8')>=2 and x>=2:continue
            if 'E7' in l:
                u=x-Q(3,4)
                if u>=Q(7,4)and ('A1'not in l or l.count('E7')>=2 or u>=Q('1.871')):continue
            if 'E8'in l and x>=Q('2.815'):continue
            W.append(('+'.join(l),x))
        if n>=28:assert not W
        dest=base/('open%d.tsv'%n)
        out=('ideal\tV\n'+''.join('%s\t%s\n'%r for r in W)).encode('ascii')
        if write:dest.write_bytes(out)
        assert dest.read_bytes()==out
        print(n,total,first,last,len(W),'ideal residues')
def connected():
    for n in range(24,31):
        b=Block('A',n)
        assert b.check(False,M,json.loads((base/('single%d.json'%n)).read_text()),ext=False)
        print(n,'connected A',b.cells)
        for t in 'BD':
            verify(t,n)
            if n==30:assert (base/('fan'+t+'30.tsv')).read_text().splitlines()==['group\twalls']
if __name__=='__main__':
    ideal('--tables' in sys.argv)
    connected()
