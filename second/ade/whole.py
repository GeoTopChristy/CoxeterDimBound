"""Global contacts via an additive generating function; masks of live walls."""
from light import *
from dataclasses import dataclass,replace

@cache
def extensions(F,d):
    # Coefficients indexed by (sum,maximum). Enumerate all actual
    # contacts, including all symmetrically equal choices of vertices.
    V=defaultdict(list)
    V[0].append(((),Q(0)))
    for j,t in enumerate(F):
        H=defaultdict(list)
        T=[((),Q(0))]
        if j!=d:T.extend(((k,),q/4)for k,q in enumerate(geo(t).D)if q<4)
        for z,a in V.items():
            for v,u in T:
                if z+u<1:H[z+u].extend((b+(v,),max(s,u))for b,s in a)
        V=H
    return dict(V)

def euc(F,B,C):return sum((dot(t,a,b)for t,a,b in zip(F,B,C,strict=True)if a and b),Q(0))

class Global:
    def __init__(self,F,i,a,h):
        self.i=i
        self.a=a
        self.h=h
        self.q=1+h-dot(F[i],a[i],a[i])
        assert self.q>=0 and euc(F,a,a)==1+h
        self.w=Wall(F[i],a[i],self.q,h)
        self.cuts={}
        self.rays={}
        self.event=(F[i],a[i],self.q)
        for j,b in enumerate(a):
            if not b:continue
            t=F[j]
            self.cuts[j]=cuts(t,b,h)
            assert bool(times(t,b,h))==(i==j)
            for l,z in enumerate(proj(t,b)):
                if z!=h:continue
                g=geo(t)
                rate=2*dot(t,(l,),b)/g.D[l]
                assert rate>0 and rate**2*g.D[l]==h
                support={}
                for d,s in enumerate(F):
                    for k,R in enumerate(geo(s).C):
                        v=sum((R[m]for m in a[d]),Q(0))/2
                        if d==j:v-=R[l]*rate
                        assert v>=0
                        if v:support[d,k]=v
                delta=min([Q(1),*support.values()])
                assert delta<=2*rate
                self.rays[j,l]=(rate<delta,frozenset(support))

class Space:
    def __init__(self,F,required=None):
        self.F=F
        self.off=[]
        r=sum(map(rank,F))
        self.K=[[0]*r for _ in range(r)]
        k=0
        contacts=[]
        for i,s in enumerate(F):
            self.off.append(k)
            for m,row in enumerate(geo(s).K):
                self.K[k+m][k:k+rank(s)]=row
            k+=rank(s)
            H=extensions(F,i)
            for w in walls(s):
                for b,largest in H.get(w.q,()):
                    if largest<=w.h:
                        a=b[:i]+(w.a,)+b[i+1:]
                        contacts.append(Global(F,i,a,w.h))
        contacts.sort(key=lambda z:(-z.w.deficit,z.i,z.w.a,z.w.q,z.a))
        assert len({z.a for z in contacts})==len(contacts)
        self.force=None
        if required:
            j,a=required
            self.force=next((k for k,z in enumerate(contacts)if z.a==a),len(contacts))
            if self.force==len(contacts):
                w=Global(F,j,a,Q4)
                assert not w.w.prices
                contacts.append(w)
            assert contacts[self.force].i==j
        self.V=contacts
        self.mask=(1<<len(contacts))-1
        self.R={}
        self.compat={}
    def pair(self,j):
        if j not in self.compat:
            w=self.V[j]
            self.compat[j]=sum(1<<i for i,z in enumerate(self.V) if j!=i and
                          spectral(euc(self.F,w.a,z.a),w.h*z.h))
        return self.compat[j]
    def D(self,p):
        i,k=p
        return geo(self.F[i]).D[k]
    def C(self,p,q):
        if p[0]!=q[0]:return Q(0)
        return geo(self.F[p[0]]).C[p[1]][q[1]]
    def permits(self,p):
        if p not in self.R:
            i,l=p
            self.R[p]=sum(1<<j for j,z in enumerate(self.V)
                if spectral(dot(self.F[i],(l,),z.a[i]),z.h*self.D(p)/4))
        return self.R[p]
    def start(self,label,combined=True):
        F=self.F
        t,kind,_=role(label)
        s=F.index(t) if t else None
        i0=F.index(U) if t==E else s
        reg=set(range(len(F)))-{i0}
        if kind=='source' and (t!=E or not combined):reg.clear()
        Y=tuple(base(u,i in reg)for i,u in enumerate(F))
        allowed=self.mask
        forced=self.force
        for k,z in enumerate(self.V):
            if kind=='source':
                if forced is None and z.i==s and z.w.critical and (t!=E or z.a[i0]):
                    forced=k
                continue
            if (z.w.critical or (z.i in reg and not z.q and z.h<Q2)
                or (z.w.low and (s is None or not z.a[s]))):
                allowed^=1<<k
        initial=set()
        if kind=='ray' or kind=='pure' and t==A or t==E:
            initial.add((i0,0))
            allowed&=self.permits((i0,0))
        if kind=='source':assert forced is not None
        if forced is not None:assert (1<<forced)&allowed
        return allowed,forced,reg,initial,Y

@dataclass
class State:
    S:Space
    label:str
    F:tuple
    W:tuple
    Y:tuple
    P:tuple
    small:set
    ids:set
    def V(self):
        return [dual(s,y,p)for s,y,p in zip(self.F,self.Y,self.P,strict=True)]
    def raise_at(self,Y,large,small):
        S=self.S
        for p in self.ids:
            i,j=p
            a=M-1-root(1/((4 if p in large else 1)*S.D(p)))
            for q in small-{p}:
                h=root(S.C(p,q)**2/(S.D(q)*S.D(p)))
                a=max(a,M-((root(S.D(q)/4)+1)*(M-h)+M-1)//M)
            Y[i][j]=max(Y[i][j],a)

def groups(W,n):
    for seq in combinations(W,n):
        D={w.i for w in seq}
        if len(D)==n and all(not w.a[j] for w in seq for j in D-{w.i}):yield seq

def tree(S,label,combined=False,finish=None):
    F=S.F
    live,force,reg,initial,baseY=S.start(label,combined)
    stats['roots']+=1
    stack=[(live,0)]
    while stack:
        live,chosen=stack.pop()
        stats['nodes']+=1
        W=tuple(S.V[j] for j in bits(chosen))
        Y=[list(y)for y in baseY]
        P=[list(geo(s).P)for s in F]
        ids=set(initial)
        low=set(initial)
        for w in W:
            for p,(small,support)in w.rays.items():
                ids.add(p)
                if small:low.add(p)
            for j,row in w.cuts.items():Y[j]=list(map(max,row,Y[j]))
        for p in low:live&=S.permits(p)
        if any(chosen&~S.permits(p)for p in low):
            stats['impossible_light']+=1
            continue
        if combined and label=='isolated' and W:
            assert F[0]==U and all(w.i for w in W)
            v=max(1/(4*w.h+(not w.a[0]))for w in W)
            if v>Q4:
                stats['isolated']+=1
                continue
            Y[0][0]=max(Y[0][0],J(v))
        for j in bits(live|chosen):
            w=S.V[j]
            row=P[w.i]
            for e,p in w.w.prices.items():row[e]=min(row[e],p)
        test=State(S,label,F,W,(),tuple(map(tuple,P)),low,ids)
        if W:
            large={p for p in ids if (p[0]in reg and S.D(p)<2) or chosen&~S.permits(p)}
            test.raise_at(Y,large,low)
        test.Y=tuple(map(tuple,Y))
        d=test.V()
        if sum(d)>=M:
            stats['price']+=1
            continue
        if len(W)>=2:
            cases={k:[tuple((w.i,w.event)for w in seq)for seq in groups(W,k)]for k in (2,3)}
            if multi(sum(d),d,cases)>=M:
                stats['group']+=1
                continue
        if live:
            if force is not None and not chosen:
                bit=1<<force
                assert live&bit
            else:
                bit=live&-live
                stack.append((live^bit,chosen))
            stack.append((live&S.pair(bit.bit_length()-1),chosen|bit))
            if force is None or chosen:stack[-1],stack[-2]=stack[-2],stack[-1]
            continue
        if combined and fuse(test):
            stats['combined']+=1
            continue
        if finish and finish(test):
            stats['detail']+=1
            continue
        stats['open']+=1
        return False
    return True

def extra(test):
    for size in (2,3):
        for seq in groups(test.W,size):
            for V in product(*(times(test.F[w.i],w.w.a,w.h)for w in seq)):
                total=sum(t for i,t,x in V)
                if total>1:continue
                gap=1-total if total<1 else min(x for i,t,x in V)
                b=M-root(gap)-1
                if b>0:
                    yield tuple((test.S.off[w.i]+i,root(t)+1)for w,(i,t,x) in zip(seq,V)),b

def fuse(st,additional=()):
    rows=list(additional)
    rows.extend(extra(st))
    if not rows:return False
    K=st.S.K
    for t,y,p,o in zip(st.F,st.Y,st.P,st.S.off,strict=True):
        rows.extend(([(o+i,M)],z)for i,z in enumerate(y)if z>0)
        rows.extend(([(o+i,M//2),(o+j,M//2)],z)for (i,j),z in zip(geo(t).E,p)
                    if 2*z>y[i]+y[j])
    # Integer coordinate ascent in the dual. Each accepted step adds
    # 2*db*d - curvature*d^2 to the exact objective.
    pref=[]
    for row,b in rows:
        assert all(a>=0 for i,a in row)
        vec=[sum(K[i][j]*a for i,a in row)for j in range(len(K))]
        delta=[(j,v)for j,v in enumerate(vec)if v]
        pref.append((b*M**3,sum(a*vec[i]for i,a in row),delta,row))
    W=[0]*len(rows)
    x=[0]*len(K)
    value=0
    for _ in range(50):
        gain=value
        for i,(z,h,dx,row)in enumerate(pref):
            slope=z-sum(x[j]*a for j,a in row)
            d=max(-W[i],(2*slope+h)//(2*h))
            if d:
                value+=d*(2*slope-d*h)
                W[i]+=d
                for j,v in dx:x[j]+=d*v
        if value>=M**5:
            # Independent recomputation before accepting the branch.
            assert min(W)>=0
            coeff=[0]*len(K)
            linear=0
            for (row,b),a in zip(rows,W):
                for k,z in row:coeff[k]+=a*z
                linear+=2*b*a*M**3
            assert value==linear-sum(c*d*K[i][j]for i,c in enumerate(coeff)if c for j,d in enumerate(coeff)if d)
            return True
        if gain==value:break
    return False

def cusp(F):
    assert F[0]==U
    # Representatives modulo permutations fixing the specified A1.
    for j in range(1,len(F)):
        t=F[j]
        if t in F[1:j]:continue
        for a,z in atoms(t):
            if z!=1:continue
            if any((sum(row[i]for i in a)/2).denominator>1 for row in geo(t).C):continue
            B=tuple((0,) if i==0 else a if i==j else ()for i in range(len(F)))
            if not exceptional(t,Wall(t,a,Q4,Q4)):yield Space(F,(j,B))

def stage(start,target,n,runner):
    before=table(start,n)
    after=table(target,n)
    log=[]
    for F,labels in before.items():
        wanted=after.pop(F,{})
        assert wanted.items()<=labels.items()
        S=Space(F)
        for label in labels:
            b=stats.copy()
            covered=runner(S,label)
            details=stats-b
            assert covered or label in wanted,(start,target,n,title(F),label,details)
            row=[title(F),label,int(label in wanted),int(covered),json.dumps(details,sort_keys=True)]
            log.append(row)
    assert not after
    print(n,target,len(log),stats,flush=True)
    with (HERE/(target+str(n)+'.tsv')).open('w')as f:
        print('forest\tlabel\tretained\tclosed\tcounts',file=f)
        for row in log:print(*row,sep='\t',file=f)

if __name__=='__main__':
    for n in R:
        stage('open','residual',n,tree)
        stage('residual','left',n,lambda s,l:tree(s,l,True))
