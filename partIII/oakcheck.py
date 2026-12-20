"""Independent last-stage replay using rational affine forms, no project imports."""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
import json
if not __debug__:raise RuntimeError("assertions required")
def rt(n):
    x=Q(n)
    d=10**18
    a=isqrt(x.numerator*d*d//x.denominator)
    return Q(a+int(a*a*x.denominator<x.numerator*d*d),d)
class Form(tuple):
    # constant, 21 times sqrt(2) x_i, v
    def __new__(cls,v=0):
        if isinstance(v,(Q,int)):v=[v]+[0]*22
        return super().__new__(cls,map(Q,v))
    def __add__(self,b):return Form(x+y for x,y in zip(self,Form(b)))
    __radd__=__add__
    def __neg__(self):return Form(-x for x in self)
    def __sub__(self,b):return self+-Form(b)
    def __rsub__(self,b):return Form(b)+-self
    def __mul__(self,c):return Form(x*c for x in self)
    __rmul__=__mul__
def U(i):return Form([int(j==i) for j in range(23)])
v=U(22)
assert len(v)==23 and v[-1]==1
a=(1-v)*Q(1,2)
T=[sum((U(k)for k in range(1,i+1)),Form())for i in range(22)]
V=[2*(1+v)+Q(i,2)*a-T[i]for i in range(22)]
points=list(range(2,20))+[21]
def initial():
    L=[v,Q(7,100)-v,1-v-T[2],T[1]+rt(2)-2,1-V[8]]
    L +=[U(i)-U(i+1)for i in range(1,20)]+[U(20)]
    for i in points:
        L.append(4-4*a-V[i])
        if i<=8:
            gap=4-Q(i,2)
            L.append((2*rt(gap)-gap*a if gap else 1)-V[i])
    return L
def ball(m):
    for j in points:
        g=Q(abs(j-m),2)-1
        if abs(g)>4:continue
        t=0 if g<0 else 2 if j==21 else 1
        if g>0:t=min(g,t)
        yield max(2*rt(abs(g)),t+abs(g)/2)-abs(g)*a-V[j]
def G(i,k,h,j=0):
    # Inverted point. Orthogonal increments have squared norms L and m.
    L=Q(k-i,2)
    m=Q(i-j,2) if j else 0
    H=h*(V[k]-V[i]-L*a)
    if j:H+=V[j]-V[i]-m*a
    return 2*a+H+Q(1,2)*(h*h*L+m)*V[i]

def lifted():
    # Unscaled time, then 22 spatial coordinates of sqrt(2) z/E.
    x=[Form(2)-U(1),1-U(1)+v,1-U(1)-v]+[U(i)for i in range(2,22)]
    def raw(t,*terms):
        return [Q(t)]+[sum(Q(c)for j,c in terms if i<=j)for i in range(1,23)]
    def combine(*terms):return [sum(c*r[i]for c,r in terms)for i in range(23)]
    def lor(Y,Z):return sum(a*b for a,b in zip(Y[1:],Z[1:]))-Y[0]*Z[0]
    def H(Y):return -lor(x,Y)
    P=raw(2,(2,1))
    assert H(P)==Form(2)
    assert H(raw(1))==2-U(1)
    K=raw(9,(8,2),(17,1))
    Z=raw(Q(9,4),(8,Q(1,2)),(13,Q(1,2)),(17,Q(-1,4)))
    W=raw(3,(9,1))
    D=raw(0,(22,1),(17,-1))
    R=raw(0,(18,1),(16,1),(17,-2))
    S=combine((1,Z),(1,D),(Q(5,4),K))
    L=combine((1,W),(2,D),(5,K))
    assert lor(K,K)==lor(D,K)==lor(Z,D)==lor(W,D)==0
    assert lor(K,S)==lor(K,L)==-2 and lor(S,S)==lor(L,L)==0
    assert lor(S,R)==0 and -lor(K,R)==1
    assert H(K)==12-2*T[7]-T[16]
    return 1-H(K),Q(1,2)-H(S),2*rt(2)-H(L)-H(K)

def cases():
    P=initial()
    P+=[U(20)-U(21),U(21)]
    yield '8',P+[1-V[8],2*rt(2)-V[8]-G(8,21,2)]
    k,r,s=lifted()
    P.append(k)
    for i in (12,16):
        P.extend(ball(i-2))
        h=2
        D=P+[2-Q(1,2)*V[i]-G(i,21,h,6),4-2*V[i]-G(i,21,h)]
        a0=Q(1,2)*(G(i,21,h-1)-G(i,21,h+1))
        for w in ('der',4,5,6,7,8):
            y=a0 if w=='der'else 1-G(i,21,h,w)
            for num,x in enumerate([r,s],1):
                yield f'{i}_{w}_{num}',D+[y,x]
        P.append(2-Q(1,2)*V[i]-G(i,21,1,6))
    P.extend(ball(18))
    for j,e in enumerate((r,s)):
        yield 'end'+str(j),P+[e]
def verify():
    data=json.loads(Path(__file__).with_name('oak.json').read_bytes())
    checked={}
    for key,R in cases():
        assert key not in checked
        z=Form()
        for i,m in data[key]:
            assert type(i)==type(m)==int and 0<=i<len(R) and m>=0
            z+=Q(m,10**8)*R[i]
        y=-z[0]-sum(x*x for x in z[1:-1])/2-z[-1]*z[-1]/4
        assert y>1,key
        checked[key]=y
    assert set(checked)==set(data)and len(data)==27
    print('direct coordinate verification',len(data),'minimum / 1e12',min(checked.values())*10**12//1)
if __name__=='__main__':verify()
