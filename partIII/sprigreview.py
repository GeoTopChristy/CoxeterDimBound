"""Independent checks of the ideal strict-root calculations in sprig."""
from basilreview import *
import sprig as sg,sprigcheck as scg
@lru_cache(None)
def interval(x,y,d,V):
    if x>=2:return lower((1-V)*sqrt(x)/2)
    A=[]
    if x<1:A.append(price(x))
    if x<=1<=y:A.append(max(M//2,lower(1-sqrt(1/d,1))))
    if y>1:
        l=max(0,x-1);h=min(1,y-1)
        z=max(l,min(h,1/(4*(1-V)**2)))
        A.append(lower((1+(1-V)*z-sqrt(z,1))/sqrt(1+h,1)))
    return min(A+[M])
ranges=[(Q(523,800),Q('.655')),(Q(3,4),Q(3,4))]+[(Q(i,100),Q(i+1,100))for i in range(81,200)]+[(Q(2),None)]
@lru_cache(None)
def longbound(b,d,U):
    assert U<1
    return max(J(1,2),min(interval(l/b,h/b if h else None,d,U)for l,h in ranges))
@lru_cache(None)
def directions0(t0,o,u,B):
    key,m,vec,a=o;g,h=B
    Y=sg.yg(t0,o,u,B)
    for b,d,y in zip(vec,fj.D(t0),Y,strict=True):
        x=a/b
        p0=max(price(min(x,Q(1,2))),lower((1-u)*sqrt(x)/2))
        if a<=Q(1,2):
            (A,w0),=aligned(((1,x,x,d),))
            p0=max(p0,lower((w0-u*A.get(0,0))/sqrt(x,1)))
            if x>1:p0=max(p0,min(price(1/x),lower(1-sqrt(a,1)+sqrt(b))))
        else:
            V=Q(-(-u*40//1),40)
            assert u<=V
            p0=max(p0,longbound(b,d,V))
            if (g,h)!=(a,None):
                p0=max(p0,lower((1-u)*sqrt(g/b)/2))
                if h is not None:
                    p0=max(p0,interval(g/b,h/b,d,u))
                    if g>b:p0=max(p0,min(price(b/h),lower(1-sqrt(h,1)+sqrt(b))))
        assert 0<=y<=p0,(t0,b,d,y,p0)
    return Y
@lru_cache(None)
def dualprice(t0,Y):
    G=forestfeed.vectors(t0)[0]
    B=max(Y)**2//M
    for i,a in enumerate(Y):
        for j,b in enumerate(Y[:i]):
            k=sqrt(G[i][j],1)
            if k*max(a,b)<min(a,b):B=max(B,(a*a+b*b-2*k*a*b)//(M*(1-k*k)))
    p0=sg.two(t0,Y)
    assert p0<=B
    return p0
def cost(F,P,O,J,S,h):
    return sum(max(v,dualprice(s,directions0(s,o,h,S[j]))) for s,v,o,j in zip(F,P,O,J,strict=True))
def cols(F,O,J,S,V):
    yield {0:1},0
    yield {0:-1},-V
    W=[ [()] for j in S];parts=[{}for j in S]
    diag=[1]
    for t0,o,j in zip(F,O,J,strict=True):
        l,u=S[j]
        a,K,G=sg.shape(t0)
        p=len(diag)
        Y=directions0(t0,o,V,S[j])
        for i,b in enumerate(o[2]):
            diag.append(K[i][i])
            yield {p+k:v for k,v in enumerate(G[i])if v},0
            yield {p+i:1},Q(Y[i],M)*sqrt(K[i][i])
            W[j].append(((p+i,l/b,u/b if u else None,K[i][i]*a[i]),))
        for i,m in o[0]:parts[j][p+i]=-sqrt(Q(a[i]*{0:4,3:1,4:2,6:3}[m],4))
    for d,(_,h)in zip(parts,S,strict=True):
        if h:
            d[0]=-sqrt(h)
            yield d,-sqrt(h,1)
    for options in product(*W):
        seq=sum(options,())
        if not seq:continue
        for A,rhs in aligned(seq):
            yield {i:v/sqrt(diag[i])for i,v in A.items()},rhs
class Add(Low):
    def necessary(self,facts,edges,q,z,one,status,ell):
        tmp=super().necessary(facts,edges,q,z,one,status,ell)
        if not tmp:return
        x,y,Y,T=tmp;k=self.nameof[id(facts)];H=self.H
        if self.name=='X8':
            if y<H and (k!=((6,3),)or 100*y<81*H):return
            if not q and k==((0,3),):return
        else:
            tag,a=self.opt['tag']
            if k==tag and q<=24*a<=z:return tmp
            assert self.lo and all(all(i==1 for i,v,w in A)for A in self.pattern[q,z,one])
            u=sqrt(Q(x,H))-sqrt(Q(z,24),1);v=sqrt(Q(y,H),1)-sqrt(Q(q,24))
            if v<1 or not allowed(u/2,v/2):return
            if not allowed(sqrt(a)*max(u,1)-Q(self.G.product(k,1,tag),H),sqrt(a,1)*v-Q(self.G.product(k,0,tag),H)):return
        return tmp
@lru_cache(None)
def more(tup,P0,O,J,S):
    F=list(tup)+['a1'];P=list(P0)+[0]
    if F==['E8','X8','B5','a1']:
        assert L(Q(73,75))+P[2]>=M and S[1][0]>=Q('.81')and O[1][0]==((6,3),)
        i=1;o={}
    else:
        assert F in (['D17','F4','a1'],['B13','E8','a1'])and J==(0,1)
        assert O[1][3]==Q(1,4)and O[0][1]==1 and O[0][3]<=Q(1,2)
        i=0;o={'tag':(O[0][0],O[0][3])}
    tmp=sg.improve
    try:
        sg.improve=lambda b:b
        if i==0:b=sg.specb(F,P,O,J)
        else:
            b,flag,cap=r.select(F,P,'low',1,0)
            b.V=[v for v in b.V if (v[3]>=b.H or v[0]==((6,3),)and 100*v[3]>=81*b.H)and(v[1]or v[0]!=((0,3),))]
    finally:sg.improve=tmp
    C=Counter()
    view,B,Y=setupview(C,F,P,i,b,True,Add,**o)
    assert all(x<=y for x,y in zip(b.normal,Y,strict=True))
    improve(b,B,C)
    T=b.P[:]
    for v in b.V:
        for j,w0 in v[-1].items():T[j]=min(T[j],w0)
    result=[]
    for j,k,t0 in b.linear(b.normal,T):
        y={a+1+i*8:1/sqrt(2*sp.dual(b.t,b.r).D[a+1])/(1 if j==k else 2) for a in (j,k)}
        result.append((y,Q(t0,M)))
    return result
def weights(F,P,O,J,S,u,q,C):
    tag,weights0=q
    assert tag in (0,1)
    old=sg.whole(F,O,J,0,u,S)
    if tag:old+=sg.extras(list(F)+['a1'],list(P)+[0],O,J,S)
    required=Counter()
    for i,k in weights0:
        assert type(i)==type(k)==int and k>0 and 0<=i<len(old)
        required[i]+=k
    assert required
    def options0():
        yield from cols(F,O,J,S,u)
        if tag:yield from more(F,P,O,J,S)
    H=Counter();target=0
    for i,(a,v)in enumerate(options0()):
        if i not in required:continue
        w=Q(required.pop(i),10**8)
        # Reconstruct the used rows, independently of the original rounding.
        b,t0=old[i]
        assert b.keys()==a.keys() and all(b[j]>=a[j]for j in b)and t0<=v,(F,i,b,t0,a,v)
        for j,x in b.items():H[j]+=w*x
        target+=2*w*t0
        if not required:break
    assert not required
    loss=H[0]**2
    p=1
    for t0 in F:
        _,K=scg.gram(t0)
        for i,r0 in enumerate(K):
            loss+=H[i+p]*sum(H[p+j]*x for j,x in enumerate(r0))
        p+=len(K)
    assert target-loss>=1
    C['weights']+=1;C['extras']+=tag
def auditideal():
    scg.main()
    book=data('sprig')
    for n in (23,22):
        C=Counter();N=str(n);left=[]
        for z,F,P,line in lines('brace'+N):
            if 'a1'not in F or F[0]in ('D21','B21'):left.append(line);continue
            assert F[-1]=='a1' and P[-1]==0 and F.count('E8')<=1
            seq=iter(book.pop('+'.join(F)))
            F,P=tuple(F[:-1]),tuple(P[:-1])
            high0=sg.high(Q(M-sum(P),M))
            assert high0**2*M>=M-sum(P)
            for O,J in sg.ac(F):
                C['groupings']+=1
                S=sg.first(O,J)
                assert all(S[j]==(o[3],o[3]if o[3]<=Q(1,2)else None)for o,j in zip(O,J))
                p=cost(F,P,O,J,S,high0)
                if p>=M:continue
                u=sg.high(Q(M-p,M));assert u*u*M>=M-p
                stack=[(S,next(seq),0)]
                while stack:
                    R0,q,depth=stack.pop()
                    if not q:
                        assert cost(F,P,O,J,R0,u)>=M
                        C['no weights']+=1
                    elif q[0]!=2:weights(F,P,O,J,R0,u,q,C)
                    else:
                        C['splits']+=1
                        if depth==0:
                            kids=list(product(*([(l,h)]if h else [(l,Q('.655')),(Q(3,4),)*2,(Q('.81'),Q(1)),(Q(1),Q('1.5')),(Q('1.5'),None)]for l,h in R0)))
                        else:
                            kids=sg.bisect(R0)
                            a,b=kids
                            j,=[i for i in range(len(R0))if a[i]!=b[i]]
                            assert all(a[i]==R0[i]==b[i]for i in range(len(R0))if i!=j)
                            assert a[j][0]==R0[j][0]<a[j][1]==b[j][0]<b[j][1]==R0[j][1]
                        stack.extend((child,h,depth+1)for child,h in zip(kids,q[1:],strict=True))
            assert not list(seq)
        assert left==tab('sprig'+N)and len(left)=={23:15,22:112}[n]
        print(n,len(left),sorted(C.items()),flush=True)
    assert not book
if __name__=='__main__':
    r.configure()
    auditideal()
