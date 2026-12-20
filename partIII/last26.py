from lengths26 import *
from fan import row,exact
from collections import Counter
import json
class Expr(Counter):
    def same(self,y):return not any((self-y).values())
    def __add__(self,other):
        x=Expr(self);x.update(other if isinstance(other,Expr)else {0:other});return x
    __radd__=__iadd__=__add__
    def __mul__(self,k):return Expr({i:v*k for i,v in self.items()})
    __rmul__=__mul__
    def __neg__(self):return self*(-1)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return (-self)+y
    def ge(self,y=0):
        w=self-y
        a=w.pop(0,0)
        return row(w,-a)
    def le(self,y):return (y-self).ge()
def X(i):return Expr({i:Q(1)})if i else Expr()
class Scale:
 def __init__(self,r):
    self.r=r;self.n=26
    self.A=[[min(i,j) if i<=r and j<=r else Q(i==j,2) for i in range(27)]for j in range(27)]
    self.v=X(26);self.u=X(25) if r==24 else Expr()
    self.a=(1-self.v)*Q(1,2)
 def V(self,j,l=0):
    return 2+2*self.v+(Q(j,2)+l)*self.a-X(j)-2*l*self.u
 def beginning(self):
    r=self.r;v=self.v;u=self.u;a=self.a
    L=[v.ge(),v.le(Q('.07')),(v+X(2)).le(1),X(1).ge(2-high(2)),self.V(8).le(1)]
    if r==24:L+=[u.ge(Q(J2(1,4),M)),(2*u+v).le(1)]
    for i in range(1,r-1):L.append((2*X(i)-X(i+1)-X(i-1)).ge())
    L.append((X(r-1)-X(r-2)).ge())
    for l in range(26-r):
        for j in list(range(2,r-1))+[r]:
            L.append(self.V(j,l).le(4-4*a))
            t=Q(j+2*l,2)
            if t<=4:
                L.append(self.V(j,l).le(2*high(4-t)-(4-t)*a if t<4 else 1))
    return L
 def ball(self,m,l=0):
    R=[]
    for w in range(26-self.r):
        for j in list(range(2,self.r-1))+[self.r]:
            gap=Q(abs(j-m),2)+abs(l-w)-1
            d=abs(gap);I=0 if gap<0 else 1 if j!=self.r else 2
            if gap>0:I=min(I,gap)
            if d<=4:
                R.append((self.V(j,w)+d*self.a).le(max(2*high(d),I+d/2)))
    return R
 def G(self,i,h=2,j=0,l=0,k=None):
    L=Q((k or self.r)-i,2)
    a=self.a;A=self.V(i,l)
    Y=self.V(k or self.r,l)
    s=(2-h*L)*a+(h*h*L/2-h)*A+h*Y
    if j:
        m=Q(i-j,2)
        s=s+self.V(j,l)-m*a+(m/2-1)*A
    return s
 def long(self,i,l=0):
    A=self.V(i,l)
    L=[A.le(1)]
    if i==8:L.append((self.G(i,2,0,l)+A).le(2*high(2)))
    else:
        L.append((self.G(i,2,0,l)+2*A).le(4))
        if i>=12:L.append((self.G(i,2,6,l)+Q(1,2)*A).le(2))
    return L
def finalrows(f):
    r=f.r
    L=f.beginning()
    for i in ([8,12] if r==24 else [8,12,16,20]):
        K=L+f.long(i)
        if i==12:
            deriv=(r-i-1)*f.V(i)+f.V(r)-Q(r-i,2)*f.a
            yield 'deriv',K+[deriv.le(0)]
            for j in range(4,9):
                yield f'large_{i}_{j}',K+[f.G(i,2,j).le(1)]
        else:
            yield f'large_{i}',K
        L+=f.ball(i+2)
        if i==12:
            L.append((f.G(i,1,6)+Q(1,2)*f.V(i)).le(2))
            if r==24:
                for j in range(4,9):
                    yield f'unit_{i}_{j}',L+[f.G(i,1,j).le(1)]
                return
    yield 'unit_20',L

def second26(r,rows,ws):
    # Work directly in orthonormal coordinates, independently of Scale.A.
    # First r entries are the coefficients before multiplication by sqrt(2).
    a=[0]*26;h=0
    for idx,w in ws:
        cs,b=rows[idx];h+=w*b
        for j,t in cs:
            if j>r:
                a[j-1]+=w*t
            else:
                for k in range(j):a[k]+=w*t
    S=M*10**8
    value=Q(4*h*S-2*sum(x*x for x in a[:r])-sum(x*x for x in a[r:]),4*S*S)
    assert value>=1
    return value

def final26(propose=None):
    path=base/'last26.json'
    data={}if propose else json.loads(path.read_text())
    assert {(F[0],tuple(F[1:])) for F,P in tailrows26('forest26')}=={(t+str(r),w)for t in 'BD'for r,w in [(24,('A1','a1')),(25,('a1',)),(25,('A1',))]}
    assert high(2)*6-8<Q('.07')*7
    seen=set()
    for r in [24,25]:
        f=Scale(r)
        if propose:e=propose(f)
        vals={}
        for tag,rows in finalrows(f):
            label=f'{r}_{tag}'
            assert label not in seen
            seen.add(label)
            # Check the expanded expression at h=0, and the two first moments.
            assert f.G(12,0).same(2*f.a)
            assert f.V(8).same(Expr({0:4,8:-1}))
            assert (f.G(12,2)-f.G(12,1)).same(f.V(r)-Q(r-12,2)*f.a+(Q(3*(r-12),4)-1)*f.V(12))
            assert all(type(c)==int for R,b in rows for j,c in R)
            if propose:
                _,w,_=e.opt(rows,6000)
                data[label]=w
            assert exact(f,rows,data[label]),label
            vals[tag]=second26(r,rows,data[label])
        print('r',r,'verified',len(vals),'two checks; least norm bound x1e9 floor',min(vals.values())*10**9//1,'at',min(vals,key=vals.get))
    assert seen==set(data) and len(seen)==22
    if propose:path.write_text(json.dumps(data,separators=(',',':')))
if __name__=='__main__':final26()

