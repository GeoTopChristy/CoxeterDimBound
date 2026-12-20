"""Endpoint and height splits. All interval arithmetic is outward rounded."""
from whole import *

def estimate(st,l,r):
    assert st.F[0]==U and len(st.F)==2 and 0<=l<=r<=1
    stats['intervals']+=1
    t=l/(1+l)
    T=r/(1+r)
    rows=[]
    for w in st.W:
        assert w.i==1
        u=Q(len(w.a[0])**2,4)
        x=root(l*w.h)-root(u*(1+r))-1
        y=1+root(r*w.h)-root(u*(1+l))
        if y<M and all(not x<=d<=y for d in (0,M//2)):return True
        for i,v,z in times(st.F[1],w.a[1],w.h):
            a=root(v)-root(v*u*T/w.h)-1
            b=root(v)+1-root(v*u*t/w.h)
            if a>0 and b*b<(1-T)*M*M:
                rhs=M-1-root(1-t-Q(a*a,M*M))
                rows.append(([(0,root(T)+1),(1+i,b)],rhs))
    y0=max(st.Y[0][0],J(t))
    y1=tuple(max(x,min(J(1/(1+4*r)),M-root(r)-1))for x in st.Y[1])
    next=replace(st,Y=((y0,),y1))
    return sum(next.V())>=M or fuse(next,rows)

def gaps(st):
    if st.label=='ordinary':
        if J(Q2)**2//M+st.V()[1]<M:return [-1]
        a=range(20,60)
    else:
        assert st.label=='isolated'
        a=range(20)
    return [j for j in a if not estimate(st,Q(j,60),Q(j+1,60))]

def anchor(S,label):
    if label=='idealA1':return all(tree(o,label,True)for o in cusp(S.F))
    if isolate(S.F,label):return tree(S,label,True,lambda st:not gaps(st))
    return False
def isolate(F,label):
    return (label in ('ordinary','isolated') and len(F)==2 and F[0]==U
            and F[1][0]=='D' and rank(F[1])>=9)

def sqrtQ(x):
    d=10**18
    y=Q(isqrt((x*d*d)//1),d)
    z=Q(isqrt(x.numerator),isqrt(x.denominator))
    return (z,z) if z*z==x else (y,y+Q(1,d))

def crossed(st):
    for a,b in combinations(st.W,2):
        i,j=a.i,b.i
        if i==j or not(a.a[j]or b.a[i]):continue
        s,t=st.F[i],st.F[j]
        for (p,u,x),(q,v,y) in product(times(s,a.a[i],a.h),times(t,b.a[j],b.h)):
            z=v*proj(t,a.a[j])[q]/a.h
            w=u*proj(s,b.a[i])[p]/b.h
            assert max(z,w)<1
            zd,zu=sqrtQ(z)
            wd,wu=sqrtQ(w)
            lo=1-zu*wu
            hi=1-zd*wd
            if lo<=0:continue
            l1,l2=u*((1-zu)/hi)**2,v*((1-wu)/hi)**2
            h1,h2=u*((1-zd)/lo)**2,v*((1-wd)/lo)**2
            if h1+h2<1:gap=1-l1-l2
            elif l1+l2==1==h1+h2:gap=min(l1/geo(s).D[p],l2/geo(t).D[q])
            else:continue
            rhs=M-root(gap)-1
            if rhs>0:yield ([(st.S.off[i]+p,1+root(h1)),(st.S.off[j]+q,1+root(h2))],rhs)

def cross(st):
    rows=list(crossed(st))
    if rows and fuse(st,rows):return True
    F=st.F
    if not(st.label=='idealA1' and len(F)==3 and F[:2]==(U,U)and F[-1][0]=='D'
           and rank(F[-1])>=9 and st.S.V[st.S.force].i!=1):return False
    upper=replace(st,Y=(st.Y[0],(max(st.Y[1][0],J(Q2)),),st.Y[2]))
    if sum(upper.V())<M and not fuse(upper,rows):return False
    v=Global(F,1,((0,),(0,0),()),Q4)
    if any(not spectral(euc(F,v.a,w.a),v.h*w.h)for w in st.W):return True
    low=replace(st,W=st.W+(v,))
    return fuse(low,crossed(low))

def scale(st):
    S=st.S
    low=set(st.small)
    ids=set(st.ids)
    if st.label==E:
        # At this stage use only the actual endpoints of the walls.
        ids={p for w in st.W for p in w.rays}
        low={p for w in st.W for p,(v,r) in w.rays.items()if v}
    if not ids:return False
    high=set()
    coords={(j,k)for j,t in enumerate(st.F)for k in range(rank(t))}
    for p in ids:
        i,l=p
        if st.label=='ordinary' and S.D(p)<2:high.add(p)
        supports={p}
        for w in st.W:
            if p in w.rays:supports.update(w.rays[p][1])
            if not spectral(dot(st.F[i],(l,),w.a[i]),S.D(p)*w.h/4):high.add(p)
        if supports==coords and p not in low:high.add(p)
    if low&high:return True
    unknown=sorted(ids-low-high)
    for mask in range(1<<len(unknown)):
        stats['scales']+=1
        small=low|{unknown[j]for j in bits(mask)}
        if any(not spectral(S.C(p,q)/4,S.D(p)*S.D(q)/16)for p,q in combinations(small,2)):continue
        Y=[list(y)for y in st.Y]
        check=replace(st,ids=ids)
        check.raise_at(Y,ids-small,small)
        check.Y=tuple(map(tuple,Y))
        if sum(check.V())<M and not fuse(check,crossed(check)):return False
    return True

def cascade(S,label,finish):
    L=cusp(S.F) if label=='idealA1' else (S,)
    return all(tree(o,label,True,finish)for o in L)
def advanced(S,label):
    if isolate(S.F,label):
        return cascade(S,label,lambda st:scale(st)or not gaps(st))
    return cascade(S,label,lambda st:scale(st)or cross(st))

if __name__=='__main__':
    for n in R:
        stage('left','pending',n,anchor)
        stage('pending','after_cross',n,lambda s,l:cascade(s,l,cross))
        stage('after_cross','after_scale',n,advanced)
