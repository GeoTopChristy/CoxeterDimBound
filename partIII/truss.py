"""Two simultaneous displacements in one B or D component of a forest."""
from weavelow import *
import fan as ff
@lru_cache(None)
def module(t):
    return ff.Fan(t[0],int(t[1:]))
@lru_cache(None)
def knownrays(f,k,m,q):
    # k is the old root (one-based), m the label, q=24 times squared exterior projection
    u=ff.lam2(f,k)*{3:1,4:2,6:3}[m]
    a=(f.D[k]*u-2)/2+Q(q,24)
    assert a>0
    L=[]
    for i in f.R:
        if u*f.A[i][k]**2!=2*f.D[i]*a:continue
        d,r,P=ff.sector(f,i)
        B={j:a/(u*P(k,j)**2)for j in f.R if j!=i and P(k,j)}
        L.append((i,B))
    return L
@lru_cache(None)
def basic(f,w):
    k,m,q=w
    u=ff.lam2(f,k)*{3:1,4:2,6:3}[m]
    a=(f.D[k]*u-2)/2+Q(q,24)
    C=[ff.row({k:-ff.low(u)},-2*ff.high(a))]
    for i in f.R:
        b=Q(f.A[k][i]**2)*u/(2*f.D[i])
        y=js(a/b)if b>a else M-1-root(1/(2*ff.lam2(f,i)*f.D[i]))if b==a else min(js(b/a),M-1-root(a)+root(b))
        if y>0:C.append(ff.row({i:ff.high(Q(1,2*f.D[i]))},Q(y,M)))
    return C
@lru_cache(None)
def together(f,w,v):
    L=[]
    found=False
    for i,B in knownrays(f,*w):
        for j,C in knownrays(f,*v):
            if i!=j:continue
            d,r,P=ff.sector(f,i)
            if set(B)&set(C):return None
            if not B or not C:continue
            found=True
            for l,x in [(0,None)]+list(B.items()):
                for h,y in [(0,None)]+list(C.items()):
                    if not l and not h:continue
                    D={a:t for a,t in [(l,x),(h,y)]if a}
                    g=sum(2*z*P(a,a)for a,z in D.items())-1
                    h0=g-2*sum(ff.high(d*z/ff.lam2(f,i))*r(a)for a,z in D.items())
                    h1=g-2*sum(ff.low(d*z/ff.lam2(f,i))*r(a)for a,z in D.items())
                    H=max(abs(h0),abs(h1),d)/4
                    L.append(ff.caprow(f,i,H,D))
    return L if found else False
def score(f,rows,res):
    T=[0]*(f.n+1)
    L=0
    for i,w in res:
        assert type(i)==int and 0<=i<len(rows) and type(w)==int and w>=0
        X,b=rows[i]
        L+=w*b
        for j,t in X:T[j]+=w*t
    S=M*10**8
    return (2*S*L-sum(w*v*f.A[i][j] for i,w in enumerate(T)if w for j,v in enumerate(T)if v))*M//(2*S*S)
@lru_cache(None)
def yy(f):
    return [None]+[ff.row({j:ff.high(Q(1,2*f.D[j]))},0)[0] for j in f.R]
@lru_cache(None)
def ee(f,i,j):
    return ff.row({l+1:ff.high(Q(1,2*f.D[l+1]))/2 for l in (i,j)},0)[0]
def origin(b,f,Y,T):
    z=yy(f)
    return [(z[i+1]if i==j else ee(f,i,j),t)for i,j,t in b.linear(Y,T)]
@lru_cache(None)
def one(f,w):
    L=basic(f,w).copy()
    for i,B in knownrays(f,*w):
        d,r,P=ff.sector(f,i)
        for j,x in B.items():
            g=2*x*P(j,j)-1
            H=abs(g)+2*ff.high(d*x/ff.lam2(f,i))*r(j)+1
            L.append(ff.caprow(f,i,H,{j:x}))
    return L
def tagv(b,v):
    a,e,x,y,Y,g=v
    if len(a)!=1:return
    k,m=a[0];q=b.out[id(g)]
    if m not in (3,4,6)or q and dict(b.ranges)[q]!=q:return
    return k+1,m,q
def richer(b,f,chosen,Y,P):
    L=origin(b,f,Y,P)+list(ff.chamber(f))
    W=[w for v in chosen if (w:=tagv(b,b.V[v]))]
    for w in W:L+=one(f,w)
    for w,v in combinations(W,2):
        X=together(f,w,v)
        if X is None:return None
        if X:L+=X
    return L
def solve(b,w,c,f,tree,opt=None,fast=None,lim=2000):
    V=b.V
    ids=[i for i,(_,g,_,y,_,_)in enumerate(V)if not w or g or 2*y>=b.H]
    cnt=[0,0,0,0];chosen=[]
    def branch(Y,T,A,data):
        cnt[0]+=1
        if opt and cnt[0]>lim:return False
        P=T.copy()
        for i in A:
            for j,t in V[i][-1].items():P[j]=min(P[j],t)
        if opt:
            weights=fast(b,Y,P)
            val=b.cost(Y,P,weights)
            if val>=c:
                data.extend([0,weights]);cnt[1]+=1
                return True
            if not A or chosen and val+100000000>c and (len(chosen)<=2 or len(A)<=3):
                L=richer(b,f,chosen,Y,P)
                if L is None:
                    data.append(2);cnt[3]+=1
                    return True
                u,weights,x=opt(f,L,220)
                if score(f,L,weights)>=c:
                    data.extend([1,weights]);cnt[2]+=1
                    return True
            if not A:
                b.unresolved=[V[i]for i in chosen];b.gap=c-score(f,L,weights)
                return False
            data.extend([3,[],[]])
        else:
            assert data and data[0]in(0,1,2,3)
            if data[0]==0:
                assert len(data)==2 and b.cost(Y,P,data[1])>=c
                cnt[1]+=1;return True
            if data[0]in (1,2):
                L=richer(b,f,chosen,Y,P)
                if data[0]==1:
                    assert L is not None and len(data)==2 and score(f,L,data[1])>=c
                    cnt[2]+=1
                else:
                    assert L is None and len(data)==1
                    cnt[3]+=1
                return True
        assert A and len(data)==3
        v=A[0];A=A[1:]
        G=T.copy()
        for j,t in V[v][-1].items():G[j]=min(G[j],t)
        chosen.append(v)
        ok=branch(list(map(max,Y,V[v][-2])),G,[j for j in A if b.ok(v,j)],data[1])
        chosen.pop()
        return ok and branch(Y,T,A,data[2])
    ok=branch(b.normal if w else b.Y,b.P,ids,tree)
    return ok,cnt
from turn17 import arms,right,dual,add,dot
def cases(n):
    assert 9<=n<=13
    for k in range(n):
        x=Q(k*(n-k),2*n)if k else Q(1)
        if k:
            assert dot(arms(n,k),arms(n,k))/2==x
            assert 2*x>1 or Q(3,4)<2*x<1
            assert 3*x>1
            for j in range(k+1,n):
                w=add(arms(n,k),arms(n,j))
                assert dot(w,w)>2 or (k,j)==(1,n-1)and dot(w,w)==2
        if x>1 or Q(3,4)<x<1:continue
        if k!=1:yield k,0
        yield k,1

def arcbounds(book,prop):
    used=set();price={}
    for n in range(9,14):
        H=[]
        for k,h in cases(n):
            key='%d_%d_%d'%(n,k,h)
            used.add(key)
            if prop:book[key]=prop(n,k,h)
            v=dual(n,k,h,book[key])
            if n==9 and k==3 and not h:continue
            H.append(v)
        price['D'+str(n+8)]=min(H)
    assert set(book)==used
    return price
def initial(F,P,z,i,price):
    b,w,c=select(F,P,z,i,0)
    s=F[i]
    assert b.r>=10 and b.t in 'BD'
    if c<=price.get(s,0):
        if s=='D17':assert any(u[0].islower() for u in F)
        gone(b,drops(s))
    if 'a1'not in F:
        assert dict(b.ranges).get(6,6)==6
        gone(b,[(((1,3),),6)])
    return b,w,c
def verify(prop=None,opt=None,fast=None):
    configure()
    path=base/'truss.json'
    book={'arc':{}}if prop else json.loads(path.read_bytes())
    price=arcbounds(book['arc'],prop)
    print('spin',price,flush=True)
    used={'arc'}
    for n in (23,22):
        lines=(base/f'turn{n}.tsv').read_text().splitlines()
        dst=base/f'truss{n}.tsv'
        left=lines[:1];st=[0]*4;counts=Counter()
        for raw,F,P in rows24('turn'+str(n)):
            z,name,_=raw.split();key=z+':'+name
            if not prop and key not in book:
                left.append(raw);continue
            for i,t in enumerate(F):
                if t[0]not in 'BDbd'or int(t[1:])<10:continue
                if t=='D17'and not any(u[0].islower()for u in F):continue
                if not prop and i!=book[key][0]:continue
                b,w,c=initial(F,P,z,i,price)
                f=module(t.upper())
                data=[]if prop else book[key][1]
                ok,cnt=solve(b,w,c,f,data,opt,fast,4000)
                if not ok:continue
                if prop:book[key]=[i,data]
                assert key not in used
                used.add(key)
                st=list(map(sum,zip(st,cnt)))
                counts[t]+=1
                break
            else:
                assert prop
                left.append(raw)
        if prop:dst.write_text('\n'.join(left)+'\n')
        assert dst.read_text().splitlines()==left and len(left)+sum(counts.values())==len(lines)
        print(n,'removed',sum(counts.values()),counts,'nodes / old / extra / overlap',st,'remaining',len(left)-1,flush=True)
    assert set(book)==used
    if prop:path.write_text(json.dumps(book,separators=(',',':')))
if __name__=='__main__':verify()
