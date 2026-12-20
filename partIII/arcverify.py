"""Independent raw-coordinate check of the E8-cusp displacements."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
from arc16 import coeff,pair
from turn17 import make
base=Path(__file__).resolve().parent

def scalar(x,y):
    assert len(x)==len(y)
    return sum(a*b for a,b in zip(x,y))
def plus(x,y,a=1):
    return [p+a*q for p,q in zip(x,y)]
def lin(B,v):
    r=len(v)
    assert all(len(a)==r for a in B)and len(B)==r
    A=[[F(x)for x in row+[y]]for row,y in zip(B,v)]
    for j in range(r):
        h=next(i for i in range(j,r)if A[i][j])
        A[j],A[h]=A[h],A[j]
        c=A[j][j]
        A[j]=[x/c for x in A[j]]
        for i in range(r):
            if i!=j and A[i][j]:
                A[i]=plus(A[i],A[j],-A[i][j])
    x=[a[-1]for a in A]
    assert [scalar(a,x)for a in B]==v
    return x
def up(x):
    h=10**24
    y=F(x)*h*h
    a=isqrt(y.numerator//y.denominator)
    return F(a+int(a*a<y),h)

def check(s,cases):
    r=s+8
    e=[[int(a==b) for a in range(r)]for b in range(r)]
    # Scaled old roots have norm sqrt(2). u and W are scaled by sqrt(s).
    A=[plus(e[h],e[h+1],-1)for h in range(r-1)]+[plus(e[-2],e[-1])]
    U=lin(A,[int(h==s)for h in range(1,r+1)])
    assert scalar(U,U)==s
    # Twice the last dual root, projected horizontally.
    tail=plus(lin(A,[0]*(r-1)+[2]),U,-1)
    assert scalar(tail,tail)==8 and scalar(tail,U)==0
    assert scalar(A[s-1],tail)==-1
    cnt=touch=spins=0
    scores=[]
    for (k,h),weights in cases.items():
        P=[int(i==k or not k and i in (1,s-1))for i in range(1,s)]
        c=lin(A[:s-1]+[U]+e[s:],P+[0]*9)
        assert scalar(c,c)<=2
        # Set the missing wall's negative product with the old root to h/2.
        ad=s*(h-scalar(A[s-1],c))
        assert ad>0
        x=[F(0)]*r
        val=0
        for i,j,m in weights:
            assert i and m>0
            B=[U,c];z=[0,ad]
            for a in range(1,r+1):
                if a!=i and a!=s and a!=s+j:
                    B.append(A[a-1]);z.append(0)
            if j:
                B.append(tail);z.append(s)
            V=lin(B,z)
            distances=[scalar(A[a-1],V)for a in ([i,s+j] if j else [i])]
            assert min(distances)>0
            d=F(scalar(V,V),s)
            # The old ball centre, in the same scale as V.
            C=plus([s*y for y in A[s-1]],U,-1)
            assert scalar(C,U)==0 and scalar(C,C)==s*(2*s-1)
            g=F(scalar(plus(V,C),plus(V,C)),s)-2*s
            if h:T2=2*s;B2=T2
            elif g:T2=min(abs(g),2*s);B2=T2
            else:
                touch+=1
                T2=0
                B2=F(min([s]+distances)**2,2*s)
            z0=F(d-1+T2,2)
            Z=plus(V,U,z0)
            v,b=pair(k,h,i,j)if s==8 else make(s,k,h,i,j)
            assert Z==[4*a for a in v]if s==8 else Z==v
            assert b<=1+z0-up(B2)or (1+z0-b>=0 and (1+z0-b)**2>=B2)
            w=F(m,10**8)
            x=plus(x,Z,w)
            val+=2*w*(1+z0-up(B2))
            cnt+=1
            spins+=int(j>=7)
        e0=(val-scalar(x,x)/s)*10**9//1
        if s==9 and (k,h)==(3,0):assert e0>=657150000
        else:scores.append(e0)
    assert min(scores)>={8:713815991,9:816831281,10:873064676,11:886667114,12:884156818,13:883187772}[s]
    print('rank',r,'cases',len(cases),'vertices',cnt,'tangent',touch,'spin',spins,'floor',min(scores))
def linkage():
    for n,counts in [('23',[108,94,87,84]),('22',[426,403,381,354])]:
        def read(t):
            a=(base/(t+n+'.tsv')).read_text().splitlines()[1:]
            u={tuple(b.split()[:2]):b for b in a}
            assert len(a)==len(u) and list(u.values())==a
            return u
        f=read('weave')
        assert len(f)==counts[0]
        for k,t,m in zip(('collar16','arc16','turn17'),('collar','arc','turn'),counts[1:]):
            entries=json.loads((base/(k+'.json')).read_bytes())
            removed={('all',v) for v in entries if '+'in v and sum(int(s[1:]) for s in v.split('+'))==int(n)}
            assert removed<=set(f)
            f={u:w for u,w in f.items()if u not in removed}
            assert len(f)==m and list(f.items())==list(read(t).items())
        print(n,'row chain',*counts)
if __name__=='__main__':
    check(8,coeff)
    data=json.loads((base/'turn17.json').read_bytes())
    for s in (9,10,11):
        check(s,{tuple(map(int,k.split('_')[1:])):v for k,v in data.items()if k.startswith(str(s)+'_')})
    linkage()
