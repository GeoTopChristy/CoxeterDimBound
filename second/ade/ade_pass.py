"""Price the exceptional disjunction, limiting rays and spectrum."""
from ade_base import *
E='E8'
A='A2'
C8=geo(E).C
taus=tuple(sorted({row[i]/row[6]**2 for i,row in enumerate(C8)}))
assert min(taus)==Q4 and max(taus)==Q2
specials={'A9':(Q(9,20),Q(9,5),Q(49,60)),'D9':(Q2,2,Q(2,3)),E:(Q4,1,Q2)}

@cache
def designated(s):
    g=geo(s)
    a,b,c=specials[s]
    vals=[]
    for w in walls(s):
        if not w.critical:continue
        j,=w.a
        p=[i for i,v in enumerate(proj(s,w.a)) if v==w.h]
        assert len(p)==int(s!=E)
        if p:
            i,=p
            r=isqrt(a//w.h)
            assert r*r*w.h==a==g.D[i]/4
            coeff=[(r*row[j]-row[i])/2 for row in g.C]
            assert coeff[i]==0
        else:coeff=[row[j]/2 for row in g.C]
        assert min(v for v in coeff if v)>=1 and all(v.denominator==1 for v in coeff)
        assert b*4*w.h<=1 and c*(1+4*w.h)<=1
        for i,x in enumerate(g.D):
            if x>=4 or i in p:continue
            h=g.C[i][j]**2/(16*w.h)
            assert h>=b and h>=c*(h+1-x/4)
        vals.append(dual(s,w.Y,(0,)*len(g.E)))
    assert len(vals)==(1 if s==E else 2)
    return min(vals)

def subset(s,fn):
    return sum(1<<i for i,w in enumerate(walls(s)) if fn(w))
@cache
def atoms(s):
    # Two different contacts have sum norm >= 1. Equality on A ends.
    g=geo(s)
    a=[((i,),x/4) for i,x in enumerate(g.D) if x<=4]
    if s==U:a.append(((0,0),Q(1)))
    for i,j in combinations(range(g.r),2):
        m=dot(s,(i,j),(i,j))
        assert m>=1
        if m==1:a.append(((i,j),m))
    return a

@cache
def support(s):
    ret=[]
    if s==U:return ()
    g=geo(s)
    for k in range(1,4):
        for a in combinations(range(g.r),k):
            h=dot(s,a,a)-1
            if h<=0 or h>=Q2 or len(a)==1 and special.get(s)==h:continue
            if max(proj(s,a))>h:ret.append((a,h,cuts(s,a,h)))
    ret.sort()
    if s==A:
        for i in range(2):
            a=i,i
            ret.append((a,Q(1,3),cuts(s,a,Q(1,3))))
    assert all(w.a in {a for a,h,y in ret} for w in walls(s) if not w.q and w.h<Q2 and not w.critical)
    return ret

@cache
def joint(a,b,z):
    floor=J(a)
    for v in taus:
        if v+b<1:
            rhs=M-2-root(1-v-a)-root(v*z)
            floor=max(floor,rhs*M//(1+root(b)))
    return floor
@cache
def baseline(z):
    return min(joint(Q(i,160),Q(i+1,160),z) for i in range(80,160))

def projected(s,y,p):
    # In projection-only tests the same inflated Gram diagonal
    # applies to A1 as to every higher-rank summand.
    if s==U:return max(y[0],0)**2//(M+1)
    return dual(s,y,p)

@cache
def probe(s,t,z,ray=False):
    if ray:
        R=geo(t).D[0]/4
        H=1/(4*R)
        v=J(H/(H+1))
        ideal=M-root(R)-1
    else:
        R,H,f=specials[t]
        v=baseline(z) if t==E else J(f)
        ideal=M-root(special[t])-1
    g=geo(s)
    I=tuple(max(ideal,y) for y in g.G)
    P=envelope(s,subset(s,lambda w:w.h>=H))
    lower=projected(s,tuple(min(y,v)for y in I),P)
    for a,m in atoms(s):
        if Q(3,4)<m<1:continue
        B=proj(s,a)
        if max(B)<=R:continue
        def value(u,y):
            if u>R:return joint(R/u,R/u,z) if t==E else J(R/u)
            return y if u==R else min(y,max(v,J(u/R)))
        Y=tuple(map(value,B,I))
        if sum(root(g.D[i])*Y[i] for i in a)>=M*M:continue
        if max(2*root(u)*y for u,y in zip(B,Y))>=M*M:continue
        P1=list(P)
        for e,(i,j) in enumerate(g.E):
            if min(B[i],B[j])>=R and max(B[i],B[j])>R:
                P1[e]=min(P1[e],(Y[i]+Y[j])//2)
        lower=min(lower,projected(s,Y,tuple(P1)))
    return lower

def second(F):
    yield 'free',sumprice(F,False,True)
    for t in special:
        if t not in F or t==E and U not in F:continue
        rem=list(F)
        rem.remove(t)
        if t==E:rem.remove(U)
        p=designated(t)
        low=M
        for h in ([18,19,20,22,24,26,28,30,33,36,40,45,50,55,60,70,80,100] if t==E else [100]):
            if h*M<=p*100:continue
            low=min(low,p+sum(probe(s,t,Q(h,100)) for s in rem))
            p=h*M//100
        yield t,low

@cache
def generic_out(s,h,t,floor):
    g=geo(s)
    y=tuple(min(J(t),max(q,floor)) for q in g.G)
    P=envelope(s,subset(s,lambda w:w.h>=h and not w.critical))
    return projected(s,y,P)

@cache
def own(t,k):
    a,h,v=support(t)[k]
    p=envelope(t,subset(t,lambda w:not w.critical and ((not w.q and w.a==a) or h*w.h>=dot(t,a,w.a)**2)))
    val=dual(t,tuple(map(max,v,base(t))),p)
    dh=1/(4*h)
    t2=dh/(1+dh)
    for i,d in enumerate(geo(t).D):
        if d>=4:continue
        z=dot(t,(i,),a)**2/h
        if z>=d/4:
            dh=min(dh,z)
            t2=min(t2,z/(1+z-d/4))
    return val,dh,t2,M-root(h)-1

@cache
def raycost(t):
    if t==U:return 0
    g=geo(t)
    def fits(w):
        x=dot(t,(0,),w.a)
        y=g.D[0]*w.h/4
        return not w.critical and (y==x*x or y>=(x+Q2)**2)
    y=base(t)
    return dual(t,(g.G[0],)+y[1:],envelope(t,subset(t,fits)))

def third(F):
    prices=[charge(t,F[:i]+F[i+1:],True,True)for i,t in enumerate(F)]
    yield 'ordinary',sum(prices)
    for i,t in enumerate(F):
        if i and t==F[i-1]:continue
        rest=F[:i]+F[i+1:]
        vals=prices[:i]+prices[i+1:]
        least=charge(t,rest,False,True)
        def subtotal(fn):
            return sum(max(y,fn(s))for s,y in zip(rest,vals))
        if t==U:
            def bound(j):
                h=Q(j,60)
                return J(Q(j-1,59+j))**2//M+subtotal(
                    lambda s:generic_out(s,1/(4*h),1/(1+4*h),M-root(h)-1))
            yield 'isolated',min(bound(j) for j in range(1,21))
        if t[0]=='A':
            yield 'ideal'+t,max(least,raycost(t))+subtotal(lambda s:probe(s,t,1,True))
        for k in range(len(support(t))):
            y,h,p,f=own(t,k)
            yield f'pure{t}_{k}',max(y,least)+subtotal(lambda s:generic_out(s,h,p,f))

def role(label):
    if label.startswith('pure'):
        t,k=label[4:].split('_')
        return t,'pure',int(k)
    if label.startswith('ideal'):return label[5:],'ray',None
    if label=='isolated':return U,label,None
    if label=='ordinary':return None,label,None
    assert label in special
    return label,'source',None

@cache
def normal(s,out):
    if s==U:return REG**2//M
    live=allowed(s,out,True,True)
    live&=subset(s,lambda w:not w.low)
    return price(s,base(s,True),live)

@cache
def outside(s,t,out,mode,k):
    g=geo(t)
    if mode=='pure':
        a,R,_=support(t)[k]
        floor=min(J(own(t,k)[2]),M-1-root(R))
    elif mode=='ray':
        a=(0,)
        R=g.D[0]/4
        floor=min(J(1/(1+4*R)),M-1-root(R),J(R))
    else:
        R,_,f=specials[t]
        a=(g.r-1 if t=='A9' else 0,)
        floor=min(J(f),M-1-root(special[t]),J(R))
    extra=[(Q(0),Q(0))]
    if t==E and mode=='source':extra.append((R,R))
    else:extra.extend((d/4,dot(t,(i,),a)) for i,d in enumerate(g.D) if d<4)
    L=given(out)
    def fits(w):
        if w.critical and mode!='source':return False
        return any(u<=w.h and L.get(w.q-u,M)<=w.h and spectral(v,R*w.h)
                   and (mode=='source' or u or not w.low) for u,v in extra)
    return price(s,tuple(max(y,floor) for y in base(s)),subset(s,fits))

def spectralcost(F,t,mode,k):
    if mode=='isolated':return 0
    if mode=='ordinary':return sum(normal(s,F[:i]+F[i+1:])for i,s in enumerate(F))
    i=F.index(t)
    rem=F[:i]+F[i+1:]
    if mode=='source':
        if t==E:
            assert rem[0]==U
            rem=rem[1:]
        val=designated(t)
    else:
        val=max(charge(t,rem,False,True),raycost(t) if mode=='ray' else own(t,k)[0])
    for j,s in enumerate(rem):
        other=rem[:j]+rem[j+1:]
        term=outside(s,t,other,mode,k)
        if mode!='source':
            term=max(term,charge(s,tuple(sorted(other+(t,),key=types.index)),True,True))
            if mode=='ray':term=max(term,probe(s,t,1,True))
        elif t!=E:term=max(term,probe(s,t,1))
        val+=term
    if mode=='pure' and t.startswith('A') and t!=U:
        a,h,_=support(t)[k]
        r=rank(t)
        if a in [(0,r-2),(1,r-1)] and h==Q(r,2*r+2):
            val=max(val,spectralcost(F,t,'ray',None))
    return val

def process(tag,after,n):
    before=table(tag,n)
    signed=table(after,n)
    log=[]
    for F,old in before.items():
        if after=='second':cost=dict(second(F))
        elif after=='third':
            cost=dict(old)
            if 'free' in cost:
                del cost['free']
                cost.update(third(F))
        elif after=='filtered':
            cost={k:max(v,spectralcost(F,*role(k))) for k,v in old.items()}
        elif after=='open':
            from light import compare
            cost={k:max(v,compare(F,k))for k,v in old.items()}
        wanted=signed.pop(F,{})
        assert wanted.keys()<=cost.keys(),(title(F),wanted,cost)
        for label,v in cost.items():
            need=wanted.get(label,M)
            assert v>=need,(after,title(F),label,v,need)
            log.append((title(F),label,v,need))
    assert not signed
    print(n,after,len(log),stats,flush=True)
    with (HERE/(after+str(n)+'.tsv')).open('w')as f:
        print('graph\tbranch\tverified\tneeded',file=f)
        for x in log:print(*x,file=f,sep='\t')

if __name__=='__main__':
    for n in R:
        for a,b in [('remaining','second'),('second','third'),('third','filtered')]:process(a,b,n)
