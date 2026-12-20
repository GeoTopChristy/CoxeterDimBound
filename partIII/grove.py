"""Choose one companion of a forced third-root wall in dimension 22."""
from top23 import *
from sprig import *
def clip(F,P,i,j):
    assert F[i]=='D9' and i!=j
    b,w,c=select(F,P,'all',j,0)
    def ok(v):
        S,m,X,Y,_,p=v
        q=b.out[id(p)];z=dict(b.ranges).get(q,q)
        x=low(Q(X,2*b.H));y=high(Q(Y,2*b.H))
        return y>=Q(1,2)and(not fails(x,y)or z>=12 and not fails(x-Q(1,2),y-Q(1,2)))
    b.V=[v for v in b.V if ok(v)]
    b.compat.clear()
    improve(b)
    return b,w,c
def minimums(b,w):
    T=b.P.copy()
    for v in b.V:
        for k,x in v[-1].items():T[k]=min(T[k],x)
    return [({i:Q(v,M)for i,v in r},Q(z,M))for r,z in proof.origin(b,dual(b.t,b.r),b.normal if w else b.Y,T)]
def opts9(t):
    for o in support(t):
        for a in [Q(1,4),Q(1,2),Q(523,800)]:
            yield o,(a,a if a!=Q(523,800) else None)
def testing(t,o,s,H):
    return fill9([t],[o],[0],[s],[H])
def pick(X):
    if 'D9'in X:return X.index('D9')
    for t in ('D4','B4','D5','D12','B13'):
        if t in X:return X.index(t)
    assert False

def focus9(F,P,j,i,o,s):
    assert F[j]in ('B13','D5')
    b,w,c=select(F,P,'all',j,0)
    a,h=s
    def ok(v):
        S,m,X,Y,_,p=v
        q=b.out[id(p)];z=dict(b.ranges).get(q,q)
        x=low(Q(X,2*b.H));y=high(Q(Y,2*b.H))
        if y<Q(1,2):return False
        if fails(x,y)and(z<12 or fails(x-Q(1,2),y-Q(1,2))):return False
        if o[1]!=1 or not h:return True
        if a<=Q(1,2) and S==o[0] and q<=48*a<=z and X<=a*2*b.H<=Y:return True
        def dot(r):
            return Q(sum(b.C[k][l]*b.w[k][d][r]*b.w[l][u][r]for k,d in S for l,u in o[0]),b.H)
        for adj in [0,1]:
            if adj and z<12:continue
            l=x-Q(adj,2);u=y-Q(adj,2)
            if u<Q(1,2)or fails(l,u):continue
            if not fails(2*low(a)*l-dot(1),2*high(h)*u-dot(0)):return True
        return False
    b.V=[v for v in b.V if ok(v)]
    b.compat.clear()
    improve(b)
    return minimums(b,w)


def finecases(t,o0,s0):
    if o0[0]!=((1,3),):return [s0]
    if t=='D9':
        return [(Q(1),None)] if not s0[1] else []
    if s0[1] or t not in ('B13','D5'):return [s0]
    return [(Q(523,800),Q(655,1000)),(Q(3,4),Q(3,4))]+[(Q(i,100),Q(i+1,100))for i in range(81,100)]+[(Q(1),Q(2)),(Q(2),None)]

def dualtest(K,L,W,c):
    b=0;z=Counter()
    for k,w in W:
        assert type(k)==type(w)==int and 0<=k<len(L) and w>0
        a,t=L[k]
        b+=w*t
        for i,x in a.items():z[i]+=w*x
    H=10**8
    return M*(2*H*b-sum(x*y*K[i][j]for i,x in z.items()for j,y in z.items()))>=c*H**2

def verify(finder=None,oracle=None):
    from near30 import set30
    ds=json.loads((base/'tower.json').read_text())
    assert all(a<b for r,t,a,b in set30([(10,'A',*ds['A10'][:2]),(9,'D',*ds['D9'][:2])]))
    configure()
    src=base/'grove.json'
    dst=base/'grove22.tsv'
    left=(base/'iris22.tsv').read_text().splitlines()[:1]
    book={}if finder else json.loads(src.read_bytes());seen=set()
    counts=Counter()
    for raw,F,P in rows24('iris22'):
        z,key,_=raw.split()
        if z=='ordinary'and 'd9'in F:
            assert F==['d9','X8','D5']and J2(47,50)**2+M*sum(P[1:])>=M*M
            counts['ordinary']+=1;continue
        if z!='all'or not set(F)&{'A10','D9'}:
            left.append(raw);continue
        assert not ('A10'in F and 'D9'in F)
        assert key not in seen
        seen.add(key)
        if finder:book[key]=[[],[]]
        def tree(b,w,k,i):
            c=M-sum(P)+P[i]
            f=dual(b.t,b.r)
            with apply():
                if finder:
                    v,T=finder(b,w,c,f,P[i])
                    assert v==c,(key,v,c)
                    book[key][k]=T
                ok,C=solve(b,w,c,f,book[key][k])
                assert ok
                counts['trees']+=1;counts['nodes']+=C[0]
        if 'A10'in F:
            i=F.index('A10')
            b,w,c=select(F,P,z,i,0)
            tree(improve(b),True,0,i)
            assert book[key][1]==[]
            counts['A10']+=1;continue
        i=F.index('D9')
        b,w,c=select(F,P,z,i,0)
        assert w
        b.V=[v for v in b.V if v[0]!=((2,3),)or v[1]]
        b.compat.clear()
        tree(improve(b),True,0,i)
        counts['D9']+=1
        X=F[:i]+F[i+1:]
        j=pick(X);j+=int(j>=i)
        t=F[j]
        assert t in ('D9','D5','B13','D12','D4','B4')
        if t=='D9':assert P[i]==P[j]
        b,w,c=clip(F,P,i,j)
        if t=='D12':
            tree(b,w,1,j);continue
        A=minimums(b,w)
        target=M-(sum(P)-P[i]-P[j])
        num=0
        for o,s0 in opts9(t):
            for s in finecases(t,o,s0):
                L0=focus9(F,P,j,i,o,s)if t in ('B13','D5')else A
                K,L=testing(t,o,(s[0],s[0]if s[0]==s[1]else None),L0)
                if finder:book[key][1].append(oracle(K,L,target))
                assert dualtest(K,L,book[key][1][num],target)
                num+=1
        assert len(book[key][1])==num and num>0
        counts['weights']+=num
    if finder:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert seen==set(book)and dst.read_text().splitlines()==left
    print(22,dict(counts),'remaining',len(left)-1)
if __name__=='__main__':verify()
