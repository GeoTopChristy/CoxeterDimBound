"""Second arithmetic implementation for cone25. Only the coordinates and input data are shared."""
from cone25 import R,Klist
from fractions import Fraction as F
from pathlib import Path
from math import gcd,isqrt,lcm
import json
if not __debug__:raise RuntimeError('assertions required')
base=Path(__file__).resolve().parent
def normalize(r):
    g=gcd(*r)
    assert g
    return [x//g for x in r]
def linear(M,b):
    n=len(b);assert len(M)==n
    rows=[]
    for r,y in zip(M,b):
        assert len(r)==n
        s=list(r)+[y]
        t=lcm(*(x.denominator for x in s))
        rows.append([int(t*x)for x in s])
    for i in range(n):
        j=next(k for k in range(i,n)if rows[k][i])
        u=rows[j];rows[j]=rows[i];rows[i]=u
        for k in range(i+1,n):
            v=rows[k]
            if v[i]:rows[k]=normalize([a*u[i]-c*v[i]for a,c in zip(v,u)])
    z=[F(0)]*n
    for j in reversed(range(n)):
        r=rows[j]
        z[j]=F(r[-1]-sum(r[k]*z[k]for k in range(j+1,n)),r[j])
    return z
def form(u,v):return sum(a*b for a,b in zip(u,v))-2*u[0]*v[0]
def sum2(u,v,b=1):return tuple(a+b*c for a,c in zip(u,v))
def down(v):
    m=10**24
    return F(isqrt(v.numerator*m*m//v.denominator),m)
def position(i,drop,j):
    K=Klist[i-31]
    cap=F(12,5)if i==38 else F(2)
    C=sum2(R[i],K,cap-1)
    S=[k for k in range(1,31)if not form(K,R[k])and k not in drop and k!=j]
    assert len(S)==23
    A=[R[k]for k in S]+[C,K]
    z=(F(0),*linear([r[1:]for r in A],[0]*24+[-2]))
    z=sum2(z,K,form(z,z)/4)
    assert not form(z,z) and form(z,K)==-2
    assert all(form(z,r)==0 for r in A[:-1])
    assert all(form(z,R[k])<0 for k in list(drop)+[j])
    h=sum2(z,K,2)
    return h[1:],h[0]-2*(down(F(2))+F(1,10**24))
def vertex(item,tail):
    indices=[k for k in range(1,26)if k not in item[0]]+item[1]
    assert len(indices)==25
    walls=[sum2(R[k],Klist[-1])if k==38 and tail else R[k]for k in indices]
    y=linear([r[1:]for r in walls],[r[0]for r in walls])
    d=1-sum(x*x for x in y)
    assert d>0
    return y,d
def audit():
    book=json.loads((base/'cone25.json').read_text())
    for j,rows in enumerate(book[:-1]):
        A=[F(0)]*25
        c=F(0)
        for a,s in rows:
            if s[0]=='pos':
                v,b=position(j+31,*s[1:])
                # Convert the multiplier from the sqrt(2)*x convention to x.
                u=F(a,10**12)/down(F(2))
            else:
                v,d=vertex(s,j==8)
                b=1-down(d)-F(1,10**24)
                u=F(a,10**12)/down(F(2))
            c+=b*u
            A=sum2(A,v,u)
        norm=sum(t*t for t in A)
        assert c>0 and c*c>norm
        print(j+1,'Cauchy square floor /1e10',c*c*10**10//norm)
    L=[F(line.split()[1])for line in (base/'cone25.tsv').read_text().splitlines()[1:]]
    assert len(L)==len(book[-1])==25 and min(L)>0
    y=[F(0)]*25
    for w,s in zip(L,book[-1]):
        t,d=vertex(s,False)
        p=sum((24-i)*q for i,q in enumerate(t))
        assert p<70 and (70-p)**2==4900*d
        y=sum2(y,t,w)
    assert [70*q for q in y]==list(reversed(range(25)))
    print('25 exact coordinates recomputed by full wall systems')
if __name__=='__main__':audit()
