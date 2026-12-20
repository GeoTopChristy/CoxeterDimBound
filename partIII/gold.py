"""A very short pure wall on a rank-nine component and one more component."""
from sprig import *
from nine25 import ntree
@lru_cache(None)
def layout(U):
    i,k,h=(8,2,Q(1,20))if U=='A9'else (0,8,Q(1,8))
    _,C,_=shape(U)
    d=C[i][i]
    assert C[i][k]**2==4*d*h and C[k][k]==4*(1+h)
    V=[({},Q(0),Q(0),h)]
    for j in range(9):
        if j==i:continue
        r=C[i][j]/d
        p=C[j][k]-r*C[i][k]
        assert p>0
        t=4*h/p**2
        W={j:2*high(t),i:-2*r*low(t)}
        V.append((W,t*(C[j][j]-r*r*d),2*r*C[i][k]/p,t))
    assert max(z[3]for z in V)==d/4
    return i,k,h,d,V
def single(U,T,o,short,highs=None):
    i,k,h,d,V=layout(U)
    s,m,R=o
    assert m==1
    a=d*short
    H=[({},Q(0),d/4)]
    for j,r in enumerate(R):
        t=a/r
        g=t/d2(T)[j]
        H.append(({9+j:2*high(g*shape(T)[0][j])},t,g))
    L=[]
    def item(u,j,c):
        A=dict(u)
        A[i]=A.get(i,0)+(high(j*j/d)if j>=0 else -low(j*j/d))
        L.append((A,c))
    for W,D,r,t in V:
        for X,B,g in H:
            if not D+B:continue
            u={**W,**X}
            M0=D+B-1
            G=M0-r
            item(u,M0+d,M0+d+2-2*high(d))
            if B and short>Q(1,2):continue
            if G:
                b=min(abs(G),d)
                item(u,M0+b,M0+b+2-2*high(b))
            else:
                item(u,M0,M0+2-2*high(min(t,g,d/4)))
    for off,f in [(0,U),(9,T)]:
        for j,G in enumerate(shape(f)[2]):
            L.append(({off+k:q for k,q in enumerate(G)if q},Q()))
    L.append(({k:-1},-2*high(h)))
    for j,c in enumerate(shape(U)[1]):
        b=c[k]**2/(4*c[j])
        y=js(h/b) if b>h else M-1-root(1/c[j])if b==h else min(js(b/h),M-root(h)-1+root(b))
        if y>0:L.append(({j:1},low(c[j])*y/M))
    if short<=Q(1,2):
        C={i:-low(short)}
        for j,l in s:
            C[j+9]=-low(Q(shape(T)[0][j]*{3:1,4:2,6:3}[l],4))
        L.append((C,-high(a)))
    tree=ntree(U.lower(),[T,U.lower()],[0,0],0,R if short==Q(1,4) else None)
    if short==Q(1,4):
        tree.V=[v for v in tree.V if 10*v[3]>=9*tree.H or v[0]==s]
    if U=='D9' and s==((1,3),) and short>Q(1,2):
        trim(tree,short,highs)
    improve(tree)
    for r,z in addition(tree):L.append(({j+8:x for j,x in r.items()},z))
    return L
def trim(b,a,z):
    # D9, second root half contact on T
    def ok(v):
        S,m,X,Y,_,G=v
        q=b.out[id(G)]
        if q:assert q==12 and dict(b.ranges)[q]==12
        L=low(Q(X,b.H))-high(Q(q,24))
        H=high(Q(Y,b.H))-low(Q(q,24))
        if H<0 or fails(L*low(Q(1,8)),H*high(Q(1,8))):return False
        if not z:return True
        def rho(x):return Q(sum(b.C[1][i]*b.w[1][3][x]*b.w[i][j][x]for i,j in S),b.H)
        return not fails(max(L,0)*low(2*a)-rho(1),H*high(2*z)-rho(0))
    b.V=[v for v in b.V if ok(v)]
    b.compat.clear()

def cases(U,T):
    for o in support(T):
        if o[1]!=1:continue
        for a in [Q(1,4),Q(1,2)]:yield o,a,a
        if U=='D9'and o[0]==((1,3),):
            for l,u in [(Q(523,800),Q(655,1000)),(Q(3,4),Q(3,4)),(Q(81,100),Q(1)),(Q(1),None)]:
                yield o,l,u
        else:yield o,Q(523,800),None
def verify(oracle=None):
    configure()
    src=base/'gold.json'
    book={}if oracle else json.loads(src.read_bytes())
    labels=set()
    for n in [23,22]:
        c=Counter()
        dst=base/f'gold{n}.tsv'
        left=(base/f'sprig{n}.tsv').read_text().splitlines()[:1]
        for raw,F,P in rows24('sprig'+str(n)):
            if raw.split()[0]!='low'or len(F)!=2:
                left.append(raw);continue
            assert F[1]in ('a9','d9')and F[0]in ('A13','B13','B14','D13','D14')
            key=raw.split()[1]
            labels.add(key);c['rows']+=1
            U,T=F[1].upper(),F[0]
            K=[v[1:]for v in bigK((U,T))[1:]]
            H=list(cases(U,T))
            assert H
            if oracle:book[key]=[]
            for j,(o,l,u)in enumerate(H):
                L=single(U,T,o,l,u)
                if oracle:book[key].append(oracle(K,L))
                assert exact(K,L,book[key][j]),(key,j)
                c['weights']+=1;c['rows of inequalities']+=len(L)
            assert len(book[key])==len(H)
        print(n,dict(c),'remaining',len(left)-1)
        if oracle:dst.write_text('\n'.join(left)+'\n')
        assert dst.read_text().splitlines()==left
    assert set(book)==labels
    if oracle:src.write_text(json.dumps(book,separators=(',',':')))
if __name__=='__main__':verify()

