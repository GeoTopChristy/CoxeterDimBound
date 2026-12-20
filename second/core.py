"""Data and independent metrics. No calls into proof generators."""
from pathlib import Path
import json,csv,sys,math,hashlib,itertools,collections
from functools import cache
from math import isqrt
from fractions import Fraction as R
from collections import Counter
from itertools import product, combinations, combinations_with_replacement
assert __debug__
here=Path(__file__).resolve().parent
data=here.parent/'partIII'
M=10**9
def read(k):return json.loads((data/(k+'.json')).read_bytes())
def table(k,d=data):
    out={}
    with (d/(k+'.tsv')).open(encoding='utf-8-sig')as f:
        assert next(f).strip().split()==['branch','forest','prices_1e9']
        for row in f:
            z,l,p=row.split()
            v=list(map(int,p.split(',')))
            assert len(l.split('+'))==len(v) and 0<=min(v) and sum(v)<M and z+':'+l not in out
            out[z+':'+l]=v
    return out
def lo(q,S=M):return isqrt(q.numerator*S*S//q.denominator)
def hi(q,S=M):return lo(q,S)+1
def j(q):
    assert 0<=q<=1
    v=lo(q)*M//(M+hi(1-q))
    assert (2*M*v)**2<=q*(M*M+v*v)**2
    return v
def J(q,S=M):
    assert 0<=q<=1
    x=lo(q,S*S);y=hi(1-q,S*S)
    return x*S//(S*S+y)
def rank(s):return int(s[1:])
def paircost(G,Y,S=M):
    return max((Y[i]+Y[t])**2//(2*(S+hi(G[i][t],S)))for i,t in combinations_with_replacement(range(len(Y)),2))
def inverse(a):
    B=[]
    for v in a:
        n=len(B)
        c=[sum(k*b for k,b in zip(v,u)) for u in B]
        d=R(1)/(v[n]-sum(k*b for k,b in zip(v,c)))
        assert d>0
        B=[[x+d*C*D for x,D in zip(u,c)]+[-d*C]for u,C in zip(B,c)]+[[-d*z for z in c]+[d]]
    return B
@cache
def gram(s):
    s=s.upper()
    t=s[0];n=rank(s)
    assert t in 'ABDEFXI' and (t!='I'or n==2)
    # Scale to short roots on the right.
    mult=[R(2)]*n
    g=[[R(0) for r in range(n)]for i in range(n)]
    for i in range(1,n):
        k=i-1
        if t=='D' and i==n-1:k-=1
        if t in 'EX' and i==n-1:k=2
        mult[i]=mult[k]
        if t=='B' and i==n-1 or t=='F' and i==2:mult[i]=R(1)
        if t=='I':mult[i]=R(2,3)
        g[i][k]=g[k][i]=-mult[k]/2
    for i,w in enumerate(mult):g[i][i]=w
    C=inverse(g)
    D=[C[i][i]*mult[i] for i in range(n)]
    K=[[C[i][k]**2/C[i][i]/C[k][k] for k in range(n)]for i in range(n)]
    return D,K,C,mult

@cache
def completion(s):
    if s.startswith('H'):return []
    d,K,C,mul=gram(s)
    records=[]
    for i,y in enumerate(d):
        for l in ((1,2,3,4) if len(d)==1 else (1,2,3)):
            cost=y*l/4
            if cost<=R(3,4)or cost==1:
                records.append((((i,l),),cost,tuple(cost*a for a in K[i])))
    if len(d)>1 and s[0]=='A':
        assert all(x[0]+x[-1]==1 for x in C)
        records.append((((0,1),(len(d)-1,1)),R(1),tuple(1/q for q in d)))
    return records
def catalogue():
    D={k:tuple(y[:2])for k,y in read('tower').items()}
    D.update(A1=(0,71796000),I2=(70000000,100000000),H3=(140000000,)*2,H4=(150000000,)*2)
    D.update(A2=(71796000,95000000),A3=(D['A3'][0],128600000),D4=(171570000,)*2,B2=(D['B2'][0],100000000))
    for s,u in zip('B3 H4 B5 A5 B6 D6 E6 B7 D7 B8 B9 B10 B11 B12 B13 B14 B15 B16'.split(),[17157,22500,22876,23185,28790,28986,26712,37057,36257,42705,47121,55172,58788,58788,58788,66427,68916,70600],strict=True):
        x,y=D[s]
        v=max(y,u*10000)
        D[s]=(v if x==y else x,v)
    assert len(D)==118 and all(0<=a<=b<=M for a,b in D.values())
    return D
rates=catalogue()
vary={k for k,(a,b)in rates.items() if a<b}
