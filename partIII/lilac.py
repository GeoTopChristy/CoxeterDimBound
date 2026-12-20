"""Small A2 components with and without a strict ideal direction."""
from sprig import *
@lru_cache(None)
def a2bounds(j):
    if j==7:x,y=Q(9009,10000),Q(901,1000)
    elif j==8:x,y=low((2+low(2))/4),high((2+high(2))/4)
    else:x=y=Q(1)
    return x,y,low(4*x*x/3-1),high(4*y*y/3-1)
def fix(F,P,i,j):
    b,w,c=select(F,P,'all',i,0)
    assert w and b.exception
    A,B,l,u=a2bounds(j)
    def ok(v):
        S,m,X,Y,_,G=v
        q=b.out[id(G)]
        a=low(Q(X,b.H));d=high(Q(Y,b.H))
        z=dict(b.ranges).get(q,q)
        if not fails(a*l,d*u):return True
        if q==0:return False
        for p,r in [(Q(1,2),Q(1,2)),(low(Q(1,2)),high(Q(1,2))),((1+low(5))/4,(1+high(5))/4)]:
            if 32*p*p>z or 32*r*r<q and 32*p*p+Q(48,5)>z:continue
            for t in [Q(2,3),Q(4,3)]:
                if not fails(a*l-t*r*B,d*u-t*p*A):return True
        return False
    b.V=[v for v in b.V if ok(v)]
    if j==7:b.normal=[max(v,J2(59,100))for v in b.normal]
    b.compat.clear()
    return improve(b)
def cost2(j):
    A,B,l,u=a2bounds(j)
    assert j in [7,8]
    return js(l*l*3/(B*B))**2//M

from pair25 import icY
def single2(F,O,S,basic):
    K=bigK(tuple(['A2']+F[:-1]))
    L=[]
    d=Q(4,3)
    # coord 1 is u_f dual, 2 is u_e dual
    L.append(({1:1},low(d)-1))
    L.append(({2:-1},-high(Q(1,3))))
    L.append(({2:1},low(d)*Q(js(Q(1,4)),M)))
    L.append(({1:2,2:-1},Q()))
    L.append(({2:2,1:-1},Q()))
    blocks=[[None,({1:-low(Q(1,3)),2:2*high(Q(1,3))},Q(1,3),Q(1,3),Q(2,3),True)]]
    offset=3
    for t,(s,m,R),(a,b),B in zip(F,O,S,basic):
        opt=[None]
        assert m==1
        L.extend(({i+offset-1:w for i,w in r.items()},z)for r,z in B)
        A,C,G=shape(t)
        if b:
            r={1:-low(b)}
            for j,l in s:r[offset+j]=-low(Q({3:1,4:2,6:3}[l]*A[j],4))
            L.append((r,-high(b*d)))
        for j,v in enumerate(R):
            Y=icY(v)if a==Q(1,4)else J2(3,7)
            if a==b:
                if a*d<v:Y=max(Y,js(a*d/v))
                elif a*d==v:Y=max(Y,M-1-root(1/d2(t)[j]))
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
        U[1]=U.get(1,0)+(high((x+h)**2/d)if x+h>=0 else -low((x+h)**2/d))
        L.append((U,x+2+h-2*high(h if h else Z)))
    return K,L
def a2part(F):
    V=[[o for o in support(t)if o[1]==1]for t in F[:-1]]
    return product(*V)
def bfix(F,P,i,o,a):
    if F[i]=="I2":return []
    b=fix(F,P,i,0)
    s,m,R=o
    def ok(v):
        S,q,X,Y,_,p=v
        if 4*Y>=3*b.H:return True
        t=b.out[id(p)]
        return a<=Q(1,2) and S==s and X<=4*a*b.H/3<=Y and t<=32*a<=dict(b.ranges).get(t,t)
    b.V=[v for v in b.V if ok(v)]
    return addition(b)

def prerequisites():
    p,q=Q(1415,1000),Q(1414,1000)
    assert q*q<2<p*p and (js(4*q/(2+p)**2)+js(4*q/(1+2*p)**2))**2>3*M*176000000
    def poly(x):return 8*x**3-4*x**2-4*x+1
    assert poly(Q(9009,10000))<0<poly(Q(901,1000))
    assert js(4-3/Q(88,100))**2>M*176000000
    assert J2(61,100)**2>M*226000000
    assert high(Q(61,39))-low(Q(1,3))<low(Q(3,4))
    assert high(Q(61,39)*Q(3,5))-low(Q(1,12))<low(Q(3,4))
    assert Q(16,25)>Q(61,100)
    assert Q(901,1000)**2/(9*Q(901,1000)**2-6)>Q(59,100)
    assert Q(901,1000)**2<Q(82,100)
def checkrow(F,P):
    assert F[-1]=='a2' and F.count('a2')==1
    assert set(F[:-1])<={'X8','D13','D14','D8','A4','E7','B5','B4','B6','D4','F4','I2'}
    assert P[-1]>=71796000 and M-sum(P[:-1])<226000000
    assert all(t=='I2'or min(d2(t))>=Q(8,5) for t in F[:-1])
    # A merged affine component would contain a subset of at least two labels of total square one.
    for v in product(*([0]+[m for _,m,_ in support(t)if m<1]for t in F[:-1])):
        assert sum(v)!=1
    for i,t in enumerate(F):
        assert P[i]==P[F.index(t)]
    G=[max(p,333330000)if t=='X8'else p for t,p in zip(F,P)]
    assert M-sum(G[:-1])<176000000
    return G
def verify(finder=None,oracle=None):
    configure()
    prerequisites()
    path=base/'lilac.json'
    book={}if finder else json.loads(path.read_bytes())
    keys=set()
    for n in (23,22):
        counts=Counter();dst=base/f'lilac{n}.tsv'
        left=(base/f'gold{n}.tsv').read_text().splitlines()[:1]
        for raw,F,P in rows24('gold'+str(n)):
            if 'a2'not in F:
                left.append(raw);continue
            assert raw.split()[0]=='all'
            key=raw.split()[1];assert key not in keys
            keys.add(key)
            G=checkrow(F,P)
            counts['rows']+=1
            if finder:book[key]=[[],[],[]]
            D=book[key]
            with apply():
                for j in (7,8):
                    L=G[:];L[-1]=max(L[-1],cost2(j))
                    trees=D[j-7]
                    if finder:
                        for i,t in enumerate(F[:-1]):
                            if sum(L)>=M:break
                            if t in F[:i]or not suitable(t):continue
                            b=fix(F,P,i,j)
                            v,data=finder(b,True,M-sum(L)+L[i],dual(b.t,b.r),L[i])
                            if v>L[i]:update(F,L,i,v);trees.append([i,v,data])
                    else:
                        for i,v,data in trees:
                            assert type(i)==type(v)==int and 0<=i<len(F)-1 and sum(L)<M
                            b=fix(F,P,i,j)
                            ok,C=solve(b,True,v,dual(b.t,b.r),data)
                            assert ok
                            update(F,L,i,v)
                    counts['trees']+=len(trees)
                    assert sum(L)>=M,(key,j)
            H={}
            for i,t in enumerate(F[:-1]):
                for o in support(t):
                    if o[1]!=1:continue
                    for a in [Q(1,4),Q(1,2),Q(523,800)]:
                        H[i,o,a]=bfix(F,P,i,o,a)
            num=0;choices=0
            for O in a2part(F):
                for S in product([(Q(1,4),Q(1,4)),(Q(1,2),Q(1,2)),(Q(523,800),None)],repeat=len(O)):
                    choices+=1
                    # Reverse the two roots of I2(6), permute identical components.
                    if any(t=='I2'and O[i][0]!=((0,3),)for i,t in enumerate(F[:-1])):continue
                    if any((O[i][0],S[i][0])>(O[j][0],S[j][0])for i in range(len(O))for j in range(i+1,len(O))if F[i]==F[j]):continue
                    K,L=single2(F,O,S,[H[i,o,S[i][0]]for i,o in enumerate(O)])
                    if finder:D[2].append(oracle(K,L))
                    assert exact(K,L,D[2][num]),(key,num)
                    num+=1
            assert num==len(D[2])and num>0
            counts['before symmetry']+=choices;counts['weights']+=num
            if finder:print(key,counts,flush=True)
        if finder:dst.write_text('\n'.join(left)+'\n')
        print(n,dict(counts),'remaining',len(left)-1,flush=True)
        assert dst.read_text().splitlines()==left
    assert keys==set(book)
    if finder:path.write_text(json.dumps(book,separators=(',',':')))
if __name__=='__main__':verify()

