"""Independent cross-check using only standard-library rationals and data files."""
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from itertools import combinations
from collections import defaultdict,Counter
from functools import cache
import json
if not __debug__:raise ValueError('Remove -O')
HERE=Path(__file__).resolve().parent
SRC=HERE.parents[1]/'partIII'/'idealhalf'
H=Q(1,2)
D=10**18
def lo(t):
    assert isinstance(t,(int,Q)) and t>=0
    return Q(isqrt(t*D**2//1),D)
def hi(t):return lo(t)+Q(1,D)
def load(key):
    return json.loads((SRC/(key+'.json')).read_text(encoding='utf8'))
def log(tag):
    return (HERE/(tag+'.jsonl')).open('w',encoding='utf8',newline='\n')
def save(fp,**kw):
    print(json.dumps(kw,separators=(',',':'),default=str),file=fp)
def col(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def times(k,a):return tuple(k*x for x in a)
def add(*vs):return tuple(map(sum,zip(*vs,strict=True)))
def sub(a,b):return add(a,times(-1,b))
def mix(*terms):return add(*(times(x,a) for x,a in terms))
def basis(n,i):return tuple(int(j==i) for j in range(n))
def inverse(rows):
    """Invert by rational elimination with the smallest nonzero pivot."""
    n=len(rows)
    m=[[Q(c) for c in r]+list(map(Q,basis(n,j))) for j,r in enumerate(rows)]
    assert all(len(r)==n*2 for r in m)
    for i in range(n):
        j=min((k for k in range(i,n) if m[k][i]),key=lambda k:abs(m[k][i]))
        m[i],m[j]=m[j],m[i]
        m[i]=times(1/m[i][i],m[i])
        for j in range(n):
            if j!=i and m[j][i]:m[j]=sub(m[j],times(m[j][i],m[i]))
    return [r[n:] for r in m]
def combine(vs,coef):
    return add(*(times(x,a) for x,a in zip(coef,vs,strict=True) if x))
def vector(mat,coef):
    return tuple(col(r,coef) for r in mat)
@cache
def finite_D(s):
    # Including D3 (A3) and D2 (A1+A1).
    e=[basis(s,i) for i in range(s)]
    roots=[sub(a,b) for a,b in zip(e,e[1:])]+[add(*e[-2:])]
    return inverse(tuple(tuple(H*col(a,b) for a in roots) for b in roots))
def contacts(s):
    # Exhaust ordinary half contacts of affine extensions.
    C=finite_D(s)
    assert all(x>=0 for r in C for x in r)
    singles=tuple(i for i in range(s) if C[i][i]==4)
    pairs=[]
    for i,j in combinations(range(s),2):
        r=C[i][i]+2*C[i][j]+C[j][j]
        if r==4:pairs.append((i,j))
        if s>=3:assert r>=4
    assert s==2 or 3*min(C[i][i] for i in range(s))>4
    if s>=5:
        assert singles==((1,s-2,s-1) if s==8 else (1,)) and not pairs
    if s==4:assert singles==(1,) and not pairs
    if s==3:assert not singles and pairs==[(1,2)]
    if s==2:assert not singles and not pairs
    return singles,tuple(pairs)
