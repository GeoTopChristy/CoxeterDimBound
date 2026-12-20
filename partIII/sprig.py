"""Simultaneous displacements at the cusp of a strict exceptional singleton."""
from basil import *
from together25 import constraints
@lru_cache(None)
def support(t):
    d=d2(t)
    K,_=vectors(t)
    H=[]
    if t=='I2':
        # affine with an I2(l) of l>=5 necessarily l=6 
        for i in range(2):H.append((((i,3),),Q(1),tuple(K[i])))
        return H
    for i,D in enumerate(d):
        for m,x in [(3,1),(4,2),(6,3),(0,4)]:
            p=D*x/4
            if p==1 or p<=Q(3,4):
                if t=='E8' and (i!=6 or m!=3):continue
                H.append((((i,m),),p,tuple(p*g for g in K[i])))
    if t[0]=='A'and len(d)>=2:
        H.append((((0,3),(len(d)-1,3)),Q(1),tuple(1/x for x in d)))
    assert set(x[2]for x in H)==set(map(tuple,vectors(t)[1]))
    return H
def initialcase(t,s,m,R,a,u):
    L=[]
    for i,(r,d) in enumerate(zip(R,d2(t))):
        v=a/r
        p=js(min(v,Q(1,2)))
        p=max(p,(1-u)*low(v)*M//2)
        if a<=Q(1,2):
            c,z=constraints([(i+1,v,v/d)])
            p=max(p,(z-c.get(0,0)*u)*M//high(v))
            if v>1:p=max(p,min(js(1/v),M-1-root(a)+root(r)))
        L.append(p)
    return L

def narrow():
    yield Q(523,800),Q(655,1000)
    yield Q(3,4),Q(3,4)
    for i in range(81,200):yield Q(i,100),Q(i+1,100)
    yield Q(2),None
@lru_cache(None)
def piece(x,y,D,U):
    if x>=2:return (1-U)*low(x)*M//2
    assert y
    val=M
    if x<1:val=min(val,js(x))
    if x<=1<=y:val=min(val,M//2 if D<=4 else M-1-root(1/D))
    if y>1:
        L=max(x-1,0);H=min(1,y-1)
        k=min(H,max(L,1/(4*(1-U)**2)))
        v=1+(1-U)*k-high(k)
        val=min(val,v*M//high(1+H))
    return val
@lru_cache(None)
def dirbound(r,d,U):
    return max(J2(1,2),min(piece(a/r,b/r if b else None,d,U) for a,b in narrow()))
@lru_cache(None)
def ys(t,s,m,R,a,u):
    A=initialcase(t,s,m,R,a,u)
    if a>Q(1,2):
        return tuple(max(y,dirbound(r,d,Q(-(-u*40//1),40)))for y,r,d in zip(A,R,d2(t)))
    return tuple(A)
@lru_cache(None)
def two(t,Y):
    K,_=vectors(t)
    h=max(Y)**2//M
    for i in range(len(Y)):
        for j in range(i):
            p,q=Y[i],Y[j];k=K[i][j]
            c=root(k)+1
            if c*max(p,q)>=M*min(p,q):continue
            h=max(h,((p*p+q*q)*M-2*p*q*c)//(M*M-c*c))
    return h

@lru_cache(None)
def variants0(t):
    for_s=[]
    for s,m,R in support(t):
        for a in [Q(1,4),Q(1,2),Q(523,800)]:
            if t=='X8'and a==Q(1,4)or t=='E8'and a>Q(1,4):continue
            for_s.append((s,m,R,a))
    return tuple(for_s)

from itertools import combinations
@lru_cache(None)
def group(F):
    A=[]
    for B in product(*(variants0(t)for t in F)):
        e=B[0][3]
        if any(h[3]!=e for h in B)or sum(h[1] for h in B)!=1:continue
        if e<=Q(1,2) and sum(h[1]>e for h in B)>1:continue
        A.append(B)
    return A
@lru_cache(None)
def ac(F):
    if not F:return [((),())]
    out=[]
    for z in range(min(4,len(F))):
        for I in combinations(range(1,len(F)),z):
            I=(0,)+I
            T=tuple(F[i]for i in I)
            U=tuple(t for i,t in enumerate(F)if i not in I)
            for V in group(T):
                for X,J in ac(U):
                    b=iter(V);c=iter(X);d=iter(J)
                    out.append((tuple(next(b)if i in I else next(c)for i in range(len(F))),tuple(0 if i in I else next(d)+1 for i in range(len(F)))))
    return out

def grid(a,b):
    if a<=Q(1,2):return [(a,a)]
    if b is None:
        return [(a,Q(655,1000)),(Q(3,4),Q(3,4)),(Q(81,100),Q(1)),(Q(1),Q(3,2)),(Q(3,2),None)]
    return [(a,b)]
def yg(t,o,u,G):
    s,m,R,a=o
    A=ys(t,s,m,R,a,u)
    if G[0]<=Q(1,2)or G==(a,None):return A
    g,h=G
    B=[]
    for y,r,d in zip(A,R,d2(t)):
        w=max(y,(1-u)*low(g/r)*M//2)
        if h:
            w=max(w,piece(g/r,h/r,d,u))
            if g>r:w=max(w,min(js(r/h),M-root(h)-1+root(r)))
        B.append(w)
    return tuple(B)
@lru_cache(None)
def mixed(B):
    t=sum(d for _,d,z,h in B)
    C={i:high(d) for i,d,z,h in B}
    if all(d==h for i,d,z,h in B):
        return [constraints([(i,d,z)for i,d,z,h in B])]
    L=[({**C,0:t/2},t/2)]
    if any(h is None for i,d,z,h in B)or t>=2:return L
    U=sum(h for i,d,z,h in B)
    C={i:high(h)for i,d,z,h in B}
    rhs=[]
    if t<1:rhs.append(1-high(1-t))
    if t<=1<=U:rhs.append(1-min([Q(1,2)]+[high(z*h/d)for i,d,z,h in B]))
    if U>1:
        g=max(t-1,0)
        H=min(Q(1),U-1)
        x=max(g,min(H,Q(1,4)))
        C[0]=(U-1+H)/2
        rhs.append(1+x-high(x))
    L.append((C,min(rhs)))
    return L

@lru_cache(None)
def shape(t):
    if t=='I2':
        return (1,3),((Q(4),Q(2)),(Q(2),Q(4,3))),((2,-3),(-3,6))
    s='E'if t=='X8'else t[0]
    r=int(t[1:])
    from pivotcheck import matrix
    A,G=matrix(s,r)
    W,C,k,_=build(s,r)
    assert W==A
    return A,tuple(tuple(Q(x,k)for x in v)for v in C),G
def whole(F,O,J,l,u,S):
    # all columns are in Xi notation after conversion
    D=[Q(1)]; r=1
    blocks=[[None]for _ in set(J)]; L=[({0:1},l),({0:-1},-u)]
    for t,(s,m,R,a),j in zip(F,O,J):
        A,K,G=shape(t)
        D.extend(K[k][k]for k in range(len(R)))
        Y=yg(t,(s,m,R,a),u,S[j]);ga,hb=S[j]
        for i,(g,y,v,d) in enumerate(zip(G,Y,R,d2(t))):
            L.append(({r+h:k for h,k in enumerate(g)if k},Q()))
            L.append(({r+i:1},low(D[r+i])*y/M))
            blocks[j].append((r+i,ga/v,ga/(v*d),hb/v if hb else None))
        r+=len(R)
    for j in range(len(blocks)):
        idx=1;C=Counter();H=0
        for t,(s,m,R,a),k in zip(F,O,J):
            if j==k:
                H=a
                A=shape(t)[0]
                for i,w in s:C[idx+i]=-low(Q(A[i]*{0:4,3:1,4:2,6:3}[w],4))
            idx+=len(R)
        H=S[j][1]
        if H:
            C[0]=-low(H)
            L.append((dict(C),-high(H)))
    for W in product(*blocks):
        B=[w for w in W if w]
        if not B:continue
        for C,c in mixed(tuple(B)):
            L.append(({i:val/low(D[i])for i,val in C.items()},c))
    return L
@lru_cache(None)
def bigK(F):
    r=sum(int(t[1:])for t in F)+1
    K=[[Q(0)]*r for i in range(r)]
    K[0][0]=1
    p=1
    for t in F:
        A,H,G=shape(t)
        for i,row in enumerate(H):
            for j,v in enumerate(row):
                K[p+i][p+j]=v
        p+=len(A)
    return K

def data(F,P,O,J,S,l,u):
    vals=[]
    for t,v,o,j in zip(F,P,O,J):
        vals.append(max(v,two(t,yg(t,o,u,S[j]))))
    return vals
def first(O,J):
    S=[None]*len(set(J))
    for (s,m,R,a),j in zip(O,J):
        S[j]=(a,a if a<=Q(1,2)else None)
    return tuple(S)
def baseline(F,P,O,J):
    u=high(Q(M-sum(P),M))
    S=first(O,J)
    p=data(F,P,O,J,S,0,u)
    if sum(p)>=M:return
    return S,high(Q(M-sum(p),M))

def bisect(S):
    d,i=max(((b-a,j)for j,(a,b) in enumerate(S) if b and a<b),default=(0,0))
    if not d:return []
    a,b=S[i];c=(a+b)/2
    return [S[:i]+(w,)+S[i+1:] for w in [(a,c),(c,b)]]

def specb(F,P,O,J):
 assert F in (['B13','E8','a1'],['D17','F4','a1'])
 b,w,c=select(F,P,'low'if 'E8'in F else 'all',0,0)
 assert w and b.exception and J==(0,1)
 ((k,p),),m,R,a=O[0]
 assert a<=Q(1,2) and m==1 and O[1][3]==Q(1,4)
 def ok(v):
    S,q,X,Y,_,G=v
    t=b.out[id(G)]
    if S==((k,p),)and t<=24*a<=dict(b.ranges).get(t,t):return True
    A=low(Q(X,b.H));B=high(Q(Y,b.H))
    def dot(h):return Q(sum(b.C[k][i]*b.w[k][p][h]*b.w[i][j][h]for i,j in S),b.H)
    for ((f,g),),x,y in exts(1):
        if 24*x>dict(b.ranges).get(t,t)or 24*y<t:continue
        l=A-g;u=B-f
        if u<1 or fails(l/2,u/2)or fails(low(a)*l-dot(1),high(a)*u-dot(0)):continue
        return True
    return False
 b.V=[v for v in b.V if ok(v)]
 b.compat.clear()
 return improve(b)
def addition(b):
 T=b.P.copy()
 for v in b.V:
    for j,t in v[-1].items():T[j]=min(T[j],t)
 return [({i:Q(v,M)for i,v in r},Q(c,M))for r,c in proof.origin(b,dual(b.t,b.r),b.normal,T)]

def extras(F,P,O,J,S):
 if F in (['B13','E8','a1'],['D17','F4','a1'])and S[0][0]<=Q(1,2)and S[1][0]==Q(1,4):
    return addition(specb(F,P,O,J))
 if F==['E8','X8','B5','a1'] and S[1][0]>=Q(81,100):
    assert J==(0,1,2)and O[1][0]==((6,3),)
    b,w,c=select(F,P,'low',1,0)
    assert w and b.exception
    assert J2(73,75)**2+P[2]*M>=M*M
    b.V=[v for v in b.V if (v[3]>=b.H or v[0]==((6,3),) and 100*v[3]>=81*b.H)and (v[1]or v[0]!=((0,3),))]
    b.compat.clear()
    return [({k+8:x for k,x in A.items()},v) for A,v in addition(improve(b))]
 return []

def exact(K,L,W):
    c=0;z=Counter()
    assert W
    for i,w in W:
        assert type(i)==type(w)==int and 0<=i<len(L) and w>0
        r,t=L[i]
        c+=t*w
        for j,x in r.items():z[j]+=w*x
    h=10**8
    return 2*h*c-sum(x*y*K[i][j]for i,x in z.items()for j,y in z.items())>=h*h

def verify(oracle=None,hook=None):
    configure()
    path=base/'sprig.json'
    B={}if oracle else json.loads(path.read_bytes())
    keys=set()
    for n in [23,22]:
        c=Counter()
        dst=base/f'sprig{n}.tsv'
        left=(base/f'brace{n}.tsv').read_text().splitlines()[:1]
        for raw,F,P in rows24('brace'+str(n)):
            if not scope(F):
                left.append(raw);continue
            assert F[-1]=='a1'and F.count('a1')==1 and P[-1]==0 and F.count('E8')<=1
            key=raw.split()[1];assert key not in keys
            keys.add(key)
            K=bigK(tuple(F[:-1]))
            c['rows']+=1
            if oracle:B[key]=[]
            z=iter(B[key])
            for O,J in ac(tuple(F[:-1])):
                c['partitions_with_data']+=1
                if hook:hook(F,O,J)
                t=baseline(F,P,O,J)
                if not t:continue
                S,h=t
                c['subcases']+=1
                def solve(S,d,step):
                    if sum(data(F,P,O,J,S,0,h))>=M:
                        c['direct']+=1
                        return []
                    if oracle or d and d[0]!=2:
                        L=whole(F,O,J,0,h,S)
                        for k in (0,1) if oracle else (d[0],):
                            if k==1:
                                A=extras(F,P,O,J,S)
                                if not A:
                                    assert oracle
                                    continue
                                L+=A
                            else:assert k==0
                            if oracle:
                                W=oracle(K,L)
                                if not W or not exact(K,L,W):continue
                            else:
                                W=d[1]
                                assert exact(K,L,W)
                            c['weights']+=1;c['extra']+=k
                            return [k,W]
                    if step==0:
                        children=list(product(*(grid(a,b)for a,b in S)))
                    else:
                        children=bisect(S)
                    assert children and step<=12,(key,S,O)
                    c['splits']+=1
                    if not oracle:assert d[0]==2 and len(d)==1+len(children)
                    return [2]+[solve(U,None if oracle else d[i+1],step+1)for i,U in enumerate(children)]
                # Split nodes carry tag 2, so inspect only tags 0,1 above.
                v=None if oracle else next(z)
                p=solve(S,v,0)
                if oracle:B[key].append(p)
                else:assert p==v
            if not oracle:assert list(z)==[]
            if oracle:print(key,len(B[key]),flush=True)
        if oracle:dst.write_text('\n'.join(left)+'\n')
        print(n,dict(c),'remaining',len(left)-1,flush=True)
        assert dst.read_text().splitlines()==left
    if oracle:path.write_text(json.dumps(B,separators=(',',':')))
    assert keys==set(B)
if __name__=='__main__':verify()

