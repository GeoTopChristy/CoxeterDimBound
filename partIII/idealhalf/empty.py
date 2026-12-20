"""D22 with no active weakening support. See bare.md, last section."""
from fractions import Fraction as Q
from pathlib import Path
import json
from fork import run
from path import M,down
from fourth import Lin,verify
import fourth
if not __debug__:raise RuntimeError('Enable assertions')
def tests(n,W,ok,cost,row):
    assert n==22
    e=[Lin(int(i==j)for i in range(n+1))for j in range(n+1)]
    one=fourth.one=e[0]
    X=[0*one]+[sum(e[1:j+1])for j in range(1,n-1)]+[(sum(e[1:n])+k*e[n])/2 for k in (-1,1)]
    T=[(q*one-sum(v*X[i]for i,v in coeff))/M for coeff,q in cost((),raw=True)]
    T.extend(e[j+1]-e[j]for j in range(1,n))
    T.append(-e[n-1]-e[n])
    caps=[None,Q(55,100),Q(68,100),Q(74,100)]
    B=[None,Q(1321,1000),Q(1361,1000),Q(1397,1000)]
    for i in (1,2,3):
        y=caps[i]
        yield 'cap'+str(i),T+[Q(down(2*i),M)*y-X[i]]
        assert ((1+y*y)/(1-y*y))**2<2*i*B[i]**2
        assert 8*i*(1-y)**2>1
        assert (i+2,)in W
        if i>1:assert (1,i-1)in W
        # Test all retained supports and beta_i=0,1/2,1.
        for j in range(i):
            for l in [0,1]:
                q=Q(j*(i-j),2*i)+Q(l,2)
                assert 0<=q<1
                for k in [0,1,2]:
                    b2=Q((k*i+j+l*i)**2,2*i)
                    if b2+q<=1:continue
                    S=((j,)if j else ())+k*(i,)+((i+1,)if l else ())
                    if k==2:
                        if q==0:continue
                    elif S in W:continue
                    assert b2*(1-y*y)**2>(1-q)*(1+y*y)**2,(i,S)
    assert (1,1)in W
    assert (Q(2829,1000)-2)*B[1]*B[2]-1<Q(1,2)
    assert (Q(49,10)-4)*B[2]*B[3]-1<1
    assert Q(2829,1000)**2>8 and Q(49,10)**2>24
    assert Q(3,4)/(8*Q(5,3)**2)<Q(1,5)**2
    assert Q(74,100)**2*2/(1+Q(4,5))<Q(4,5)**2
    yield 'corner',T+[(Q(4*down(3),M)-2)*one-X[2]-2*X[3]]
def main():
    w=json.loads(Path(__file__).with_suffix('.json').read_text())
    for (k,T),z in zip(run(22,tests),w,strict=True):
        print(k,'energy x 10^9 lower',verify(22,T,z))
if __name__=='__main__':main()
