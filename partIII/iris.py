"""A3 cases. Ordinary branches and two possible walls at a strict exception."""
from lilac import *
def block3(T):
    h=Q(1,8)if T==0 else Q(3,8)
    A,C,G=shape('A3')
    L=[]
    for g in G:L.append(({1+j:v for j,v in enumerate(g)if v},Q()))
    B=[low(Q(3,4)),0]if T==0 else [Q(1,2)]*2
    L.append(({j+1:-b for j,b in enumerate(B)if b},-high(h)))
    W=[None]
    for j,r in enumerate([Q(1,3),Q(2,3)]):
        k=(C[j][0]-r*C[2][0])**2*Q(3,4)if T==0 else ((C[j][0]+C[j][1]-r*(C[2][0]+C[2][1]))/2)**2
        t=h/k
        R={1+j:2*high(t),3:-2*r*low(t)}
        d=Q(3,2)
        assert low(t*d)**2==t*d
        W.append((R,t*(C[j][j]-r*r*d),t,2*r*low(t*d),True))
        b=C[j][0]**2*Q(3,4)if T==0 else ((C[j][0]+C[j][1])/2)**2
        L.append(({j+1:1},low(C[j][j])*js(h*C[j][j]/b)/M))
    assert max(h,W[1][2],W[2][2])==Q(3,8)
    L.append(({3:1},low(d)-1))
    return W,L

def ck3(F,P,t,o,a):
    b,w,c=select(F,P,'all',t,0)
    s,m,R=o
    assert w and b.exception
    def ok(v):
        S,q,X,Y,_,p=v
        if 3*Y>=2*b.H:return True
        return a==Q(1,4) and S==s and X<=3*b.H//8<=Y
    b.V=[v for v in b.V if ok(v)]
    return addition(improve(b))
def triple(F,O,S,basic,T):
    K=bigK(tuple(['A3']+F[:-1]))
    W,L=block3(T)
    d=Q(3,2);blocks=[W]
    offset=4
    for t,(s,m,R),(a,b),B in zip(F,O,S,basic):
        opt=[None]
        assert m==1
        L.extend(({i+offset-1:w for i,w in r.items()},z)for r,z in B)
        A,C,G=shape(t)
        if b:
            r={3:-low(b)}
            for j,l in s:r[offset+j]=-low(Q({3:1,4:2,6:3}[l]*A[j],4))
            L.append((r,-high(b*d)))
        for j,v in enumerate(R):
            Y=J2(2,5)if a>Q(1,4) or v<Q(3,8) else 0
            if a==b:
                if a*d<v:Y=max(Y,js(a*d/v))
                elif a*d==v:Y=max(Y,max(M-1-root(1/d2(t)[j]),M-1-root(Q(3,8))))
                else:Y=max(Y,min(js(v/(a*d)),M-1-root(a*d)+root(v)))
            L.append(({offset+j:1},low(C[j][j])*Y/M))
            L.append(({offset+k:x for k,x in enumerate(G[j])if x},Q()))
            D=a*d/v
            opt.append(({offset+j:2*high(D/C[j][j])},D,D/d2(t)[j],Q(0),a==b))
        offset+=len(R)
        blocks.append(opt)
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
        U[3]=U.get(3,0)+(high((x+h)**2/d)if x+h>=0 else -low((x+h)**2/d))
        L.append((U,x+2+h-2*high(h if h else Z)))
    return K,L

def ordinary(F,P):
    assert F.count('A1')<=1 and all(t[0].isupper()for t in F)
    for t in F:
        if t=='A1':continue
        assert min(d2(t))/4>=Q(3,8)
    return [max(p,171572874)if t=='A3'else p for t,p in zip(F,P)]

def verify(oracle=None):
    from near30 import set30
    s=json.loads((base/'tower.json').read_text())['A3']
    assert all(a<b for r,t,a,b in set30([(1,'A',0,71796000),(3,'A',s[0],s[1])]))
    assert J2(1,2)**2>=171572874*M and J2(21,50)**2>133000000*M
    assert 9*111111111<M
    configure()
    src=base/'iris.json'
    book={}if oracle else json.loads(src.read_bytes());keys=set()
    for n in [23,22]:
        counts=Counter()
        dst=base/f'iris{n}.tsv'
        left=(base/f'lilac{n}.tsv').read_text().splitlines()[:1]
        for raw,F,P in rows24('lilac'+str(n)):
            if 'A3'in F:
                assert raw.split()[0]=='all'
                G=ordinary(F,P)
                if sum(G)>=M:counts['ordinary removed']+=1
                else:
                    counts['ordinary strengthened']+=1
                    left.append('all\t'+'+'.join(F)+'\t'+','.join(map(str,G)))
                continue
            if 'a3'not in F:
                left.append(raw);continue
            assert F[-1]=='a3'and raw.split()[0]=='all'and set(F[:-1])<={'E6','E7','X8','B6','D5'}
            assert min(min(d2(t))for t in F[:-1])>=2 and M-sum(P[:-1])<=133000000
            for v in product(*([0]+[m for _,m,_ in support(t)if m<1]for t in F[:-1])):
                assert sum(v)!=1
            key=raw.split()[1];assert key not in keys
            counts['exceptional']+=1;keys.add(key)
            if oracle:book[key]=[]
            H={}
            for i,t in enumerate(F[:-1]):
                for o in support(t):
                    if o[1]==1:
                        for a in [Q(1,4),Q(1,2),Q(523,800)]:H[i,o,a]=ck3(F,P,i,o,a)
            num=0
            for T in (0,1):
                if T and M-sum(P[:-1])<=111111111:continue
                for O in a2part(F):
                    for S in product([(Q(1,4),Q(1,4)),(Q(1,2),Q(1,2)),(Q(523,800),None)],repeat=len(O)):
                        K,L=triple(F,O,S,[H[i,o,S[i][0]]for i,o in enumerate(O)],T)
                        if oracle:book[key].append(oracle(K,L))
                        assert exact(K,L,book[key][num]),(key,num)
                        num+=1
            assert num==len(book[key])and num
            counts['weights']+=num
        if oracle:dst.write_text('\n'.join(left)+'\n')
        print(n,dict(counts),'remaining',len(left)-1,flush=True)
        assert dst.read_text().splitlines()==left
    if oracle:src.write_text(json.dumps(book,separators=(',',':')))
    assert keys==set(book)
if __name__=='__main__':verify()
