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
    # constant, 23 times sqrt(2) x_i, v
    def __new__(cls,v=0):
        if isinstance(v,(Q,int)):v=[v]+[0]*24
        return super().__new__(cls,map(Q,v))
    def __add__(self,b):return Form(x+y for x,y in zip(self,Form(b)))
    __radd__=__add__
    def __neg__(self):return Form(-x for x in self)
    def __sub__(self,b):return self+-Form(b)
    def __rsub__(self,b):return Form(b)+-self
    def __mul__(self,c):return Form(x*c for x in self)
    __rmul__=__mul__
def U(i):return Form([int(j==i) for j in range(25)])
v=U(24)
a=(1-v)*Q(1,2)
T=[sum((U(k)for k in range(1,i+1)),Form())for i in range(24)]
V=[2*(1+v)+Q(i,2)*a-T[i]for i in range(24)]
points=list(range(2,22))+[23]
def initial():
    L=[v,Q(7,100)-v,1-v-T[2],T[1]+rt(2)-2,1-V[8]]
    L +=[U(i)-U(i+1)for i in range(1,22)]+[U(22)]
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
        t=0 if g<0 else 2 if j==23 else 1
        if g>0:t=min(g,t)
        yield max(2*rt(abs(g)),t+abs(g)/2)-abs(g)*a-V[j]
def G(i,k,h,j=0):
    # Inverted point. Orthogonal increments have squared norms L and m.
    L=Q(k-i,2)
    m=Q(i-j,2) if j else 0
    H=h*(V[k]-V[i]-L*a)
    if j:H+=V[j]-V[i]-m*a
    return 2*a+H+Q(1,2)*(h*h*L+m)*V[i]
def cases():
    P=initial()
    yield '8',P+[1-V[8],2*rt(2)-V[8]-G(8,23,2)]
    for i,k in [(12,23),(16,23),(20,21)]:
        P.extend(ball(i-2))
        C=P+[2-Q(1,2)*V[i]-G(i,k,2,6)]
        if i<20:C.append(4-2*V[i]-G(i,k,2))
        # derivative from three values of a quadratic at 1,2,3
        yield str(i)+'d',C+[Q(1,2)*(G(i,k,1)-G(i,k,3))]
        for j in range(4,9):
            B=C+[1-G(i,k,2,j)]
            if (i,j)==(20,8):
                for t in range(4,9):yield '208_'+str(t),B+[1-G(12,23,1,t)]
            else:yield str(i)+str(j),B
        P.append(2-Q(1,2)*V[i]-G(i,k,1,6))
def verify():
    data=json.loads(Path(__file__).with_name('shortend24.json').read_bytes())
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
    assert set(checked)==set(data)and len(data)==23
    print('direct coordinate verification',len(data),'minimum / 1e12',min(checked.values())*10**12//1)
if __name__=='__main__':verify()
