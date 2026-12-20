"""Last four disconnected finite cases in dimension 23."""
from gold import *
def u9():
    W=[None]
    L=[({3:-1},-high(2))]
    H,C,G=shape('D9')
    for j,g in enumerate(G):
        L.append(({1+i:v for i,v in enumerate(g)if v},Q()))
        a=C[j][2]**2/(4*C[j][j])
        y=js(1/(2*a)) if a>Q(1,2) else M-1-root(1/C[j][j])
        assert a>=Q(1,2)
        L.append(({j+1:1},low(C[j][j])*y/M))
        if not j:continue
        b=C[j][0]/2
        z=2/(C[j][2]-b*C[0][2])**2
        assert low(2*z)**2==2*z
        W.append(({1+j:2*high(z),1:-2*b*low(z)},z*(C[j][j]-2*b*b),z,2*b*low(2*z),True))
    assert max(w[2]for w in W if w)==Q(1,2)
    return W,L
def fill9(F,O,J,S,B):
    K=bigK(tuple(['D9']+F))
    W,L=u9()
    d=Q(2);blocks=[W]+[[None]for _ in S]
    offset=10
    roots=[{1:-low(b)} if b else {}for a,b in S]
    for t,(s,m,R),j,H in zip(F,O,J,B):
        A,C,G=shape(t)
        L.extend(({i+offset-1:w for i,w in r.items()},z)for r,z in H)
        a,b=S[j]
        if b:
            for k,l in s:roots[j][offset+k]=-low(Q({0:4,3:1,4:2,6:3}[l]*A[k],4))
        for i,v in enumerate(R):
            y=0
            if b==a:
                if a*d<v:y=js(a*d/v)
                elif a*d==v:y=M-1-root(1/d2(t)[i])
                else:y=min(js(v/(a*d)),M-1-root(a*d)+root(v))
            if y>0:L.append(({offset+i:1},low(C[i][i])*y/M))
            L.append(({offset+k:x for k,x in enumerate(G[i])if x},Q()))
            D=a*d/v
            blocks[j+1].append(({offset+i:2*high(D/C[i][i])},D,D/d2(t)[i],Q(0),a==b))
        offset+=len(R)
    for r,(a,b) in zip(roots,S):
        if b:L.append((r,-high(b*d)))
    for W in product(*blocks):
        if not any(W):continue
        U={};D=0;exact=True;Z=d/4;r=0
        for item in W:
            if item:
                u,l,z,m,e=item
                D+=l;r+=m
                U.update(u);Z=min(Z,z);exact=exact and e
        x=D-1;g=x-r
        h=d if not exact else min(abs(g),d)
        U[1]=U.get(1,0)+(high((x+h)**2/d)if x+h>=0 else -low((x+h)**2/d))
        L.append((U,x+2+h-2*high(h if h else Z)))
    return K,L

def all9(F):
    for O,J in ac(tuple(F)):
        if any(o[-1]!=Q(523,800)for o in O):continue
        for S in product([(Q(1,4),Q(1,4)),(Q(1,2),Q(1,2)),(Q(523,800),None)],repeat=len(set(J))):
            yield tuple(o[:3]for o in O),J,S
def primary(F,P,i):
    b,w,c=select(F,P,'all',i,0)
    T=b.P.copy()
    improve(b)
    for v in b.V:
        for j,t in v[-1].items():T[j]=min(T[j],t)
    return [({i:Q(v,M)for i,v in r},Q(z,M))for r,z in proof.origin(b,dual(b.t,b.r),b.normal if w else b.Y,T)]

def options9(X):
    for O,J,S in all9(X):
        if X[0]=='D9'and O[0][0]==((1,3),):
            assert O[0][1]==1 and J==(0,1)
            if S[0][1]:continue
            S=((Q(1),None),)+S[1:]
        yield O,J,S
def verify(finder=None,oracle=None):
    from near30 import set30
    src=base/'top23.json'
    configure()
    B={}if finder else json.loads(src.read_bytes())
    s=json.loads((base/'tower.json').read_text())
    assert all(a<b for r,t,a,b in set30([(10,'A',s['A10'][0],s['A10'][1]),(9,'D',s['D9'][0],s['D9'][1]),(1,'A',0,71796000)]))
    counts=Counter();keys=set()
    for raw,F,P in rows24('iris23'):
        z,key,_=raw.split()
        assert key not in keys
        keys.add(key)
        if z=='ordinary':
            assert F==['d9','X8','B6']
            a=(3+low(5))/8;b=(3+high(5))/8
            assert Q(47,50)<4-2/a<=4-2/b<1
            assert J2(47,50)**2+sum(P[1:])*M>=M*M
            if finder:B[key]=[]
            assert B[key]==[]
            counts['ordinary']+=1;continue
        assert z=='all' and F in (['A10','D8','D4','A1'],['D12','D9','A1','A1'],['D9','D9','B5'])
        i=0 if F[0]=='A10'else 1
        b,w,c=select(F,P,z,i,0)
        if i==1:
            assert w
            b.V=[v for v in b.V if v[0]!=((2,3),)or v[1]]
            b.compat.clear()
        improve(b)
        assert c==M-sum(P)+P[i]
        f=dual(b.t,b.r)
        if finder:B[key]=[[],[]]
        with apply():
            if finder:
                v,tree=finder(b,True,c,f,P[i])
                assert v==c
                B[key][0]=tree
            ok,st=solve(b,True,c,f,B[key][0])
            assert ok
            counts['trees']+=1;counts['nodes']+=st[0]
        if i==0:
            assert not B[key][1]
            continue
        assert F[1]=='D9' and (F.count('D9')==1 or P[0]==P[1])
        A=[primary(F,P,j)if t!='A1'else [({1:1},low(Q(P[j],M)))]for j,t in enumerate(F)if j!=1]
        X=F[:1]+F[2:]
        n=0
        for O,J,S in options9(X):
            K,L=fill9(X,O,J,S,A)
            if finder:B[key][1].append(oracle(K,L))
            assert exact(K,L,B[key][1][n]),(key,n)
            n+=1
        assert n==len(B[key][1])and n>0
        print(key,'joint certificates',n,flush=True)
        counts['weights']+=n
    assert len(keys)==4 and set(B)==keys
    dst=base/'top23.tsv'
    header=(base/'iris23.tsv').read_text().splitlines()[0]
    if finder:
        src.write_text(json.dumps(B,separators=(',',':')))
        dst.write_text(header+'\n')
    assert dst.read_text().splitlines()==[header]
    print(23,dict(counts),'remaining 0')
if __name__=='__main__':verify()

