"""Common one-variable argument for the two highest isolated diagrams."""
from anchor import *

def corner(k,u):
    lo=Q(u,100000)
    hi=lo+Q(1,100000)
    assert Q(15,2)<lo<hi<Q(576,49)*(1-k*k)
    ld,lh=sqrtQ(Q2)
    t,T=sqrtQ(Q(17,23))
    rl=sqrtQ(1+lo-k*k)[0]
    rh=sqrtQ(1+hi-k*k)[1]
    a,b=ld*(1+k/rh),lh*(1+k/rl)
    assert 0<a<=b and b*lh<1
    y=(sqrtQ(lo)[0]/rh-b*T)/(1-a*ld)
    Y=(sqrtQ(hi)[1]/rl-a*t)/(1-b*lh)
    x,X=t-lh*Y,T-ld*y
    assert 0<x<=X and 0<y<=Y and X*X+Y*Y+2*lh*X*Y<1
    lower=M-root(1-x*x-y*y-2*ld*x*y)-1
    assert J(lo/(1+lo-k*k))>=7*M//10
    return [(1,int(X*M)+1),(2,int(Y*M)+1)],lower

def signatures(n):
    rows=[]
    for b,j,k in product((0,Q2),repeat=3):
        if j and k:continue
        u=Q(n-8,8)+b*b
        v=Q(n,16)
        e=1-j*j-k*k
        # Difference is strictly increasing because u>v and e>0.
        assert u>v and e>0
        def delta(h):
            x,y=sqrtQ(h*u)
            z,w=sqrtQ((h+e)*v)
            p,q=sqrtQ(v*k*k)
            return x-w-q-b*j,y-z-p-b*j
        a=Q(n-8,2)
        r=Q(576,49)*e
        low,high=delta(a)[0],delta(r)[1]
        assert low<=high<1
        possible=[x for x in (0,Q2)if low<=x<=high]
        if not possible:continue
        assert n==23 and b and not j and len(possible)==1
        value=possible[0]
        l,h=int(a*100000),int(r*100000)
        while l+1<h:
            m=(l+h)//2
            x,y=delta(Q(m,100000))
            if y<value:l=m
            else:assert x>value;h=m
        assert delta(Q(l,100000))[1]<value<delta(Q(h,100000))[0]
        rows.append(corner(k,l))
    assert len(rows)==(2 if n==23 else 0)
    return rows

def isolated(S):
    s=S.F[-1]
    n=rank(s)
    assert S.F==(U,'D'+str(n)) and n in (23,24)
    g=geo(s)
    assert g.C[0][:2]==[2,2] and min(g.D[1:])==4==g.D[1]
    rows=signatures(n)
    a=Q(n-8,2)
    B=1/a
    available={(w.a,w.h)for w in S.V}
    tests=set()
    for k in range(1,5):
        for H in combinations(range(n),k):
            if dot(s,H,H)!=Q(n,8):continue
            for y in [(),(0,)]:
                h=(a+len(y))/4
                if times(s,H,h):tests.add(((y,H),h))
    assert tests<=available and len(tests)==4*(n-22)
    tally=Counter()
    def pin(st):
        bad=gaps(st)
        if not bad:return True
        if 14 in bad:
            assert bad in ([14],[14,15]) and any(not w.a[0] and w.h==1 for w in st.W)
            tally['quarter']+=1
            return estimate(st,Q4,Q4)
        assert bad==([7] if n==24 else [7,8]) and any((w.a,w.h)in tests for w in st.W)
        finite={i for w in st.W for i,_,_ in times(s,w.a[1],w.h)}
        Y=list(st.Y[1])
        for i in set(range(1,n))-finite:
            d=g.D[i]
            floor=M-root((1 if d>=a else Q4)/d)-1
            Y[i]=max(Y[i],min(J(a/(a+1)),floor))
        def case(*values):
            v=tuple(max(y,z) for y,z in zip(Y,values))+tuple(Y[len(values):])
            return replace(st,Y=(st.Y[0],v))
        if estimate(case(),B,B):
            tally['updated']+=1
            return True
        w,=st.W
        assert w.a in [((),(n-2,)),((),(n-1,))]and not finite&{0,1}
        assert estimate(case(M-1-root(B)),B,B)
        for row in rows:
            assert fuse(case(J(Q(17,23)),7*M//10),[row])
        value=J(1/(a+1))**2//M+case(J(Q(n-8,n)),3*M//4).V()[1]
        assert value>=M
        tally['endpoint']+=1
        return True
    assert tree(S,'isolated',True,pin)
    assert tally=={'quarter':26-n,'updated':2+4*(n-23),'endpoint':2},tally
    print(title(S.F),tally)
    return True

if __name__=='__main__':
    for n in R:stage('after_scale','unresolved',n,lambda s,l:
                    title(s.F)=='D24+A1' and l=='isolated' and isolated(s))
    isolated(Space((U,'D23')))
