"""Whole-graph expansion of ADE candidates; standard library only."""
from light import *
@lru_cache(None)
def match(out,q,h):
    if q==0:return ((),)
    if not out or q<Q(1,4):return ()
    C=graph(out[0])[0]
    L=[tuple((i+1,j)for i,j in s)for s in match(out[1:],q,h)]
    for j,row in enumerate(C):
        z=row[j]/4
        if z<=min(h,q):
            for s in match(out[1:],q-z,h):
                L.append(((0,j),)+tuple((i+1,k)for i,k in s))
    return tuple(L)

@lru_cache(None)
def geom(S,a,h):
    C=graph(S)[0]
    B=[sum(row[k]for k in a)**2/(4*row[i])for i,row in enumerate(C)]
    Y=tuple(J(h/u)if u>h else M-rt(1/row[i])-1 if u==h else min(J(u/h),M-rt(h)-1+rt(u))for i,(row,u) in enumerate(zip(C,B)))
    I=tuple(i for i,u in enumerate(B)if u==h)
    H=tuple(i for i,u in enumerate(B)if u>h)
    return Y,I,H
@lru_cache(None)
def dot(S,a,b):
    C=graph(S)[0]
    return sum(C[i][j]for i in a for j in b)/4
@lru_cache(None)
def dual(S,Y,L):
    if S==U:return max(0,Y[0])**2//M
    return block(S).certify(Y,L)
@lru_cache(None)
def systems(F):
    offsets=[]
    r=sum(T[0]for T in F)
    K=[[0]*r for _ in range(r)]
    i=0
    for S in F:
        offsets.append(i)
        for j,row in enumerate(block(S).K):
            K[i+j][i:i+len(row)]=row
        i+=S[0]
    return offsets,K

@lru_cache(None)
def times(S,a,h):
    C=graph(S)[0]
    out=[]
    for i,row in enumerate(C):
        u=sum(row[k]for k in a)**2/(4*row[i])
        if u>h:out.append((i,h/u,h/(u*row[i])))
    return out

def fused(F,A,known,Y,L,extra=()):
    off,K=systems(F)
    r=len(K)
    rows=list(extra)
    for m in [2,3]:
        for ix in combinations(known,m):
            D=tuple(A[k][0]for k in ix)
            if len(set(D))!=m or any(A[k][1][j] for k in ix for j in D if j!=A[k][0]):continue
            P=[times(F[d],A[k][1][d],A[k][2])for d,k in zip(D,ix)]
            for es in product(*P):
                q=sum(v for i,v,w in es)
                if q>1:continue
                b=M-rt(1-q if q<1 else min(w for i,v,w in es))-1
                if b<=0:continue
                rows.append(([(off[d]+i,rt(v)+1)for d,(i,v,w)in zip(D,es)],b))
    if not rows:return False
    for d,S in enumerate(F):
        for i,y in enumerate(Y[d]):
            if y>0:rows.append(([(off[d]+i,M)],y))
        for (i,j),u in zip(graph(S)[1],L[d]):
            if 2*u>Y[d][i]+Y[d][j]:
                rows.append(([(off[d]+i,M//2),(off[d]+j,M//2)],u))
    values=[]
    for row,b in rows:
        v=[sum(a*K[i][j]for i,a in row)/(M*M)for j in range(r)]
        values.append((v,sum(v[i]*a/M for i,a in row)))
    x=[0.]*r
    alpha=[0.]*len(rows)
    for _ in range(50):
        moved=False
        for k,(row,b)in enumerate(rows):
            v,h=values[k]
            t=max(-alpha[k],(b-sum(a*x[i]for i,a in row))/(h*M))
            if abs(t)<1.e-8:continue
            moved=True
            alpha[k]+=t
            for i in range(r):x[i]+=t*v[i]
        if not moved:break
    coeff=[0]*r
    val=0
    for (row,b),u in zip(rows,alpha):
        k=max(0,round(u*M))
        val+=2*k*b*M**3
        for i,a in row:coeff[i]+=k*a
    val-=sum(a*b*w for a,row in zip(coeff,K) for b,w in zip(coeff,row))
    return val>=M**5

class System:
    def __init__(self,F):
        self.F=F
        n=len(F)
        self.P=[tuple(block(S).P) for S in F]
        self.base=[tuple(block(S).f)if S!=U else (0,) for S in F]
        A=[]
        for i,S in enumerate(F):
            out=F[:i]+F[i+1:]
            for a,q,h,Y,w in block(S).V:
                for ext in match(out,q,h):
                    b=[()]*n
                    b[i]=a
                    for j,l in ext:b[j+int(j>=i)]=(l,)
                    data={j:geom(T,b[j],h)for j,T in enumerate(F)if b[j]}
                    assert data[i][2] and all(not z[2]for j,z in data.items()if j!=i)
                    assert sum(dot(T,u,u)for T,u in zip(F,b)if u)==1+h
                    L=list(self.P[i])
                    for k,v in w.items():L[k]=v
                    A.append((i,tuple(b),h,data,tuple(L),q))
        A.sort(key=lambda v:sum(v[4])-sum(self.P[v[0]]))
        self.A=A
        self.ok=[set()for v in A]
        for i,(r,a,h,_,_,_)in enumerate(A):
            for j in range(i):
                b=A[j][1]
                u=sum(dot(S,x,y)for S,x,y in zip(F,a,b)if x and y)
                if spectral(u,h*A[j][2]):
                    self.ok[i].add(j)
                    self.ok[j].add(i)
        self.nodes=0
    def initial(self,label):
        F=self.F
        Y=self.base.copy()
        norm=J(Q(1,4))
        source=None
        if label=='ordinary':Y=[tuple(max(z,norm)for z in x)for x in Y]
        if label.startswith(('ideal','pure')) or label=='isolated':
            T=U if label=='isolated' else decode(label[5 if label.startswith('ideal')else 4:].split('_')[0])[0]
            source=F.index(T)
            for i in range(len(F)):
                if i!=source:Y[i]=tuple(max(z,norm) for z in Y[i])
        allow=[]
        for k,(i,b,h,data,L,q) in enumerate(self.A):
            if label not in ['E8','A9','D9'] and critical(F[i],b[i],q,h):continue
            if label=='ordinary' or source is not None:
                if i!=source and not q and h<Q(1,2):continue
                if lowideal(F[i],b[i],q,h) and (source is None or not b[source]):continue
            allow.append(k)
        return tuple(allow),tuple(Y)
    def info(self):
        self.rays=[]
        self.sound={}
        for i,b,h,data,L,q in self.A:
            rays={}
            for j,(y,I,H)in data.items():
                C=graph(self.F[j])[0]
                for l in I:
                    r=C[l][l]/4
                    ratio=sum(C[l][k]for k in b[j])/(2*C[l][l])
                    assert C[l][l]*ratio**2==h
                    coeff=[]
                    for z,T in enumerate(self.F):
                        if not b[z]:continue
                        for row in graph(T)[0]:
                            coeff.append(sum(row[k] for k in b[z])/2-(ratio*row[l] if j==z else 0))
                    assert min(coeff)>=0
                    a=min([Q(1)]+[v for v in coeff if v])
                    assert 2*ratio>=a
                    rays[(j,l)]=ratio<a
            self.rays.append(rays)
    def allowed(self,p):
        if p in self.sound:return self.sound[p]
        i,k=p
        C=graph(self.F[i])[0]
        r=C[k][k]/4
        self.sound[p]={l for l,(_,a,h,_,_,_)in enumerate(self.A)
                         if spectral(sum(C[k][j]for j in a[i])/4,r*h)}
        return self.sound[p]
    def close(self,label,cap=15000,preset=None,leaf=None):
        F=self.F;A=self.A
        n=len(F)
        G,Y=self.initial(label)
        first=self.nodes
        src=None
        if label.startswith('ideal') or label.startswith('pureA2_') or label=='E8':
            T=U if label=='E8' else T2 if label.startswith('pure')else decode(label[5:])[0]
            src=F.index(T)
            G=tuple(k for k in G if k in self.allowed((src,0)))
        force=[]
        if label in ['E8','A9','D9']:
            T=decode(label)[0]
            i=F.index(T)
            target=next(k for k in G if A[k][0]==i and critical(T,A[k][1][i],A[k][5],A[k][2])and
                        (T!=EE or A[k][1][src]))
            G=(target,)+tuple(k for k in G if k!=target)
            force=[target]
        if preset is not None:
            assert preset in G and not force
            G=(preset,)+tuple(k for k in G if k!=preset)
            force=[preset]
        if label=='ordinary':normal=set(range(n))
        elif label in ['A9','D9','E8']:normal=set()
        else:
            name0=U if label=='isolated' else decode(label[5 if label.startswith('ideal')else 4:].split('_')[0])[0]
            normal=set(range(n))-{F.index(name0)}
        if label=='E8':
            normal=set(range(n))-{src}
            Y=tuple(tuple(max(v,J(Q(1,4))) for v in y) if i!=src else y for i,y in enumerate(Y))
        def visit(G,Y,P,known,ids,low):
            if self.nodes-first>=cap:return False
            self.nodes+=1
            L=[list(row)for row in P]
            for k in G:
                i,_,_,_,d,_=A[k]
                for j,s in enumerate(d):
                    if s<L[i][j]:L[i][j]=s
            Z=[dual(S,y,tuple(l))for S,y,l in zip(F,Y,L)]
            total=sum(Z)
            if total>=M:return True
            if len(known)>1:
                H={}
                for r in (2,3):
                    for I in combinations(known,r):
                        W=tuple(A[l][0]for l in I)
                        if len(set(W))<r or any(A[l][1][i]for l in I for i in W if i!=A[l][0]):continue
                        v=together(tuple((F[A[l][0]],A[l][1][A[l][0]],A[l][5])for l in I))
                        if total-sum(Z[j]for j in W)+v>=M:return True
                        if r==2:
                            ix=tuple(sorted(W))
                            H[ix]=max(v,H.get(ix,0))
                for a,b,c in combinations(range(n),3):
                    if 2*(total-Z[a]-Z[b]-Z[c])+H.get((a,b),0)+H.get((a,c),0)+H.get((b,c),0)>=2*M:return True
            if not G:return fused(F,A,known,Y,L) or (leaf is not None and leaf(F,A,known,Y,L,label))
            v=G[0]
            if v not in force and not visit(G[1:],Y,P,known,ids,low):return False
            i,a,h,data,W,q=A[v]
            B=list(Y)
            for j,(y,I,H) in data.items():B[j]=tuple(map(max,B[j],y))
            if label=='isolated':
                if i==0:raise AssertionError
                w=1/(1+4*h-int(bool(a[0])))
                if w>Q(1,4):return True
                B[0]=(max(B[0][0],J(w)),)
            R=list(P);R[i]=tuple(map(min,R[i],W))
            live=set(self.ok[v])
            chosen=known+(v,)
            I=ids|set(self.rays[v])
            small=low|{p for p,z in self.rays[v].items()if z}
            for p in small:
                if any(k not in self.allowed(p) for k in chosen):return True
                live.intersection_update(self.allowed(p))
            for p in I:
                j,l=p
                C=graph(F[j])[0]
                d=C[l][l]
                y=M-rt(1/d)-1
                if j in normal and d<2 or any(k not in self.allowed(p)for k in chosen):
                    y=M-rt(1/(4*d))-1
                for x,m in small:
                    if (x,m)==p:continue
                    D=graph(F[x])[0][m][m]
                    k=rt(C[l][m]**2/(d*D))if x==j else 0
                    y=max(y,M-((rt(D/4)+1)*(M-k)+M-1)//M)
                r=list(B[j]);r[l]=max(r[l],y);B[j]=tuple(r)
            return visit(tuple(k for k in G if k in live),tuple(B),tuple(R),chosen,I,small)
        initial={(src,0)}if src is not None else set()
        return visit(G,Y,tuple(self.P),(),initial,initial)

def batch(n):
    lines=Path('residual'+str(n)+'.tsv').read_text().splitlines()
    out=[];cleared=[]
    count=0
    for row in lines:
        title,p=row.split('\t')
        F=decode(title)
        obj=System(F)
        obj.info()
        rem=[]
        for cl in p.split():
            label,old=cl.split('=')
            if not obj.close(label):rem.append(cl)
        count+=obj.nodes
        if rem:out.append(title+'\t'+' '.join(rem))
        else:cleared.append(title)
    Path('left'+str(n)+'.tsv').write_text('\n'.join(out)+'\n',encoding='utf8')
    print(n,len(lines),len(out),'nodes',count,'removed',cleared,flush=True)
if __name__=='__main__':
    for n in range(25,21,-1):batch(n)
