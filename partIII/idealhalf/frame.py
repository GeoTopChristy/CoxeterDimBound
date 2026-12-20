"""Recompute moving-point inequalities in original D_r axes (standard library).
Compare each family passed to cost() against the independent reconstruction.
A linear form has constant c/sqrt(d) and coefficients in g=x/sqrt(2).
The constant term for a bound v is handled separately. No float arithmetic."""
from fractions import Fraction as Q
from collections import Counter
from contextlib import redirect_stdout
from io import StringIO
from fork import run
from path import M
import chain,near
if not __debug__:raise RuntimeError('Enable assertions')
def add(*terms):
    return tuple(sum(k*x for k,x in zip((p[0] for p in terms),xs))
                 for xs in zip(*(p[1] for p in terms),strict=True))
def dot(P,T):
    return sum(x*y for x,y in zip(P,T,strict=True))
def check(r,W,ok,cost,row):
    O=(0,)*r
    def chart(i):
        # X_i = 2 sum_{1..i} g_j. All four i lie before the fork.
        X=(2,)*i+(0,)*(r-i)
        # s=sqrt(i/2), c=s*sqrt(d), b=sqrt(d)/s
        d,c,b={1:(2,1,2),2:(1,1,1),8:(1,2,Q(1,2)),9:(2,3,Q(2,3))}[i]
        assert 2*c*c==d*i and b*c==d
        a=(c,)+add((-Q(1,2),X))
        def raw(P):
            assert dot(X,P)==0
            return add((Q(dot(P,P),2),a),(1,(b,)+add((Q(1,i),X),(2,P))))
        def inv(P,Z):
            assert dot(X,Z)==0
            return add((2+dot(P,Z),a),(Q(dot(Z,Z),4),raw(P)),(2,(0,)+Z))
        return a,raw,inv
    def tail(i,count,k=None):
        P=(0,)*i+(-1,)*count+(0,)*(r-i-count)
        assert len(P)==r
        if k==r-1:
            assert P[-1]==-1
            P=P[:-1]+(1,)
        return P
    def left(i,j,m):
        return tuple(2*(Q(j,i)-int(u<=j))/m for u in range(1,i+1))+(0,)*(r-i)
    def avg(fn):
        if r==25:return fn(r)
        return add((Q(1,2),fn(r-1)),(Q(1,2),fn(r)))
    def canon(u):
        return tuple((i,v) for i,v in u if v)
    def take(F,v=0):
        c,*t=F
        # -sum(t_j g_j) expressed in dual D fundamental weights X_j.
        co=[Q(b-a,2)for a,b in zip(t,t[1:])]+[Q(-t[-1]-t[-2],2)]
        u=canon([(i+1,-((-x*M)//1))for i,x in enumerate(co)])
        assert u not in targets or targets[u]==(c,v)
        targets[u]=(c,v)
        return u
    def compare(name,fn,d,cases):
        observed=Counter()
        def audit(F,rows):
            key=[]
            for u,q in rows:
                u=canon(u)
                c,v=targets[u]
                # 0 <= c/sqrt(d)-v-q/M <= 200/M, including negative constants
                def le(a,b):
                    if a<=0<=b:return True
                    if a>0>b:return False
                    return a*a*d<=b*b if a>=0 else a*a*d>=b*b
                w=Q(q,M)+v
                assert le(w,c) and le(-w-Q(200,M),-c),(u,q,c,v)
                key.append(u)
            observed[tuple(key)]+=1
            return '',2*M
        with redirect_stdout(StringIO()):fn(r,W,ok,audit,row)
        expected=Counter(cases)
        assert observed==expected,(observed-expected,expected-observed)
        print(r,name,'forms',len(targets),'branch tuples',len(expected),'calls',sum(observed.values()))
    targets={}
    a,raw,inv=chart(2)
    high=[take((2,-3,-1)+(0,)*(r-2))]
    for k in range(r-8,r-1):
        P=(-2,2)+tail(2,k-2)[2:]
        high.append(take(raw(P),1))
    e7=[]
    _,e,_=chart(8)
    for j in (0,2,3,4,5,6):
        m=[2,1,2,3,4,3,2,1][j]
        e7.append(take(e(add((1,left(8,j,m)),(1,tail(8,r-8)))),1))
    P=(-1,1)+tail(2,8)[2:]
    H=take(add((1,inv(P,add((2,tail(10,r-10))))),(2,raw(P))),4)
    low=[]
    for k in (r-1,r):
        for b in (0,1,2,4,5,6,7,8):
            if b==1:s=(Q(1,3),)*8
            elif b==2:s=(-Q(1,4),)+(Q(1,4),)*7
            else:
                m=6 if b==0 else 9-b
                s=(0,)*(8-m)+(Q(2,m),)*m
            Z=(0,0)+s+tail(10,r-10,k)[10:]
            low.append(take(inv(P,Z),1 if b>=7 else Q(2,3)))
    cases=[(u,)for u in high]+[(u,v)for u in e7 for v in [H]+low]
    compare('near',near.checks,1,cases*(12 if r==24 else 18))
    targets={}
    a,raw,inv=chart(1)
    _,e,_=chart(9)
    e8=[]
    for b,(j,m) in enumerate(((3,6),(0,3),(2,4),(1,2),(4,5),(5,4),(6,3),(7,2),(8,1))):
        if r==24 and b==3:continue
        v=Q(3,5) if b==7 and r==24 else 1 if m<=2 else Q(2,3)
        e8.append(take(avg(lambda k:e(add((1,left(9,j,m)),(1,tail(9,r-9,k))))),v))
    def Y(k):return tail(1,r-1,k)
    def V(n):return tail(1,n)
    tip=avg(lambda k:raw(Y(k)))
    ends=[take(raw(V(21)),1),take(raw(Y(r)),1),take(add((1,tip),(Q(1,2),a)),Q(14143,10000))] if r==24 else []
    cases=[]
    for m,h in [(12,2),(16,2),(20,2),(20,1)]+([(16,6)]if r==25 else []):
        X=V(m)
        def G(n,t):
            def one(k):
                U=V(17)if h==6 else Y(k)
                Z=add((1,V(n)),(t,U),(-1-t,X))
                return inv(X,Z)
            return avg(one)
        if h==1 and r==25:stage=[take(tip,1)]
        else:
            stage=[take(G(n,h),1) for n in range(2,6 if h==1 else 11)]
            if h>1:stage.append(take(add((Q(1,2),G(2,h+1)),(-Q(1,2),G(2,h-1)))))
        for u in e8:
            for w in stage:
                if ends and m==12:cases.extend((u,v,w)for v in ends)
                else:cases.append((u,w))
    compare('chain',chain.check,2,cases*(4 if r==24 else 8))
if __name__=='__main__':
    for r in (24,25):run(r,check)

