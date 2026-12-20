"""Replay terminal rows with signed fork coordinates and both dual scalings.
Uses the original row lists, without the original norm verifier.  The signed
average is applied to the coefficient, never to the squared leaf distance.
"""
from pathlib import Path
from fractions import Fraction as Q
from shortend24 import Short24,build24
from shortend25 import branch25
from last26 import Scale,finalrows
import json
if not __debug__:raise RuntimeError("Enable assertions")
def check(n,tagged):
    fn='shortend'+str(n) if n<26 else 'last26'
    data=json.loads(Path(__file__).with_name(fn+'.json').read_bytes())
    energies=[[],[]]
    affected=0
    for r,key,rows in tagged:
        a=[Q(0)]*26
        b=0
        for i,m in data.pop(key):
            assert type(i)==type(m)==int and 0<=i<len(rows) and m>=0
            J,k=rows[i]
            mu=Q(m,10**8)
            b+=mu*Q(k,10**9)
            for j,w in J:
                assert 1<=j<=r or j==26 or (n==26 and r==24 and j==25)
                a[j-1]+=mu*Q(w,10**9)
        plus=[sum(a[j:r])for j in range(r)]+a[r:]
        minus=plus.copy()
        minus[r-1]*=-1
        avg=[(x+y)/2 for x,y in zip(plus,minus,strict=True)]
        assert avg[r-1]==0
        affected+=int(plus!=minus)
        for t,vector in enumerate((plus,avg)):
            # The first r coordinates multiply sqrt(2) x_j. Other
            # coefficients act on unscaled independent singleton axes.
            norm2=sum((2 if j<r else 1)*u*u for j,u in enumerate(vector))
            bound=b-norm2/4
            assert bound>1,(n,r,key,t)
            # Check the alternate convention by direct Gram expansion.
            v=[q/2 for q in a]
            g=sum(2*min(i+1,j+1,r-t)*v[i]*v[j]for i in range(r)for j in range(r))
            g+=sum(q*q for q in v[r:])
            assert 2*(b/2)-g==bound
            energies[t].append(bound)
        assert energies[1][-1]-energies[0][-1]==a[r-1]**2/2
    assert not data and len(energies[0])=={24:23,25:19,26:22}[n]
    print(n,'systems',len(energies[0]),'nonzero leaf totals',affected,
          'lower bounds x 1e12, B and averaged D',*(min(z)*10**12//1 for z in energies))
if __name__=='__main__':
    check(24,((23,k,x)for k,x in build24(Short24())))
    check(25,((24,k,x)for k,x in branch25()))
    check(26,((r,str(r)+'_'+k,x)for r in (24,25)for k,x in finalrows(Scale(r))))

