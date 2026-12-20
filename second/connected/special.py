"""Independent arithmetic checks for the geometric extra rows."""
from sections import *
def solve(matrix,target):
    A=[list(map(Q,row))+[Q(t)] for row,t in zip(matrix,target,strict=True)]
    n=len(A)
    for j in range(n):
        p=next(k for k in range(j,n)if A[k][j])
        A[p],A[j]=A[j],A[p]
        for l in range(j+1,n):
            f=A[l][j]/A[j][j]
            for m in range(j,n+1):A[l][m]-=f*A[j][m]
    out=[0]*n
    for j in reversed(range(n)):out[j]=(A[j][-1]-dot(A[j][:-1],out))/A[j][j]
    assert [dot(a,out) for a in matrix]==target
    return out
def cycle(v,S0,G,j):
    assert not ({'17/4','18'}&set(S0)) and {'17/4','18'}<=v.label.keys()
    slots,=v.choices['1.15']
    assert slots[0]==16 and [u for u,_ in slots[1]]==['17/4',None,'18',None]
    assert len(G)==2
    for r,(_,tail) in zip(G,slots[1][1::2],strict=True):assert r[-len(tail):]==tail
    a=sqrt(8)-X[16]/2
    def m(l,h):
        L=Q(l*(16-l),8)+Q((v.n-16)*h*h,2)
        return 1/sqrt(8)+X[16]/16+L*a-2*X[l]+Q(l,8)*X[16]+h*(X[16]-X[j])
    def blocks(h,L,cap=2,w=0):
        d=(v.n-16)*h*a+X[16]-X[j]
        return singles(-d,*(cap-w*a-m(l,h)for l in L))
    if v.n==23:
        rows=blocks(Q('2.732'),range(4,10))+blocks(H5,[5,6])+blocks(H4,range(5,9),Q('1.7'))
        rows.append([v.chord(16,sqrt(8),{17:sqrt(32),**({14:sqrt(8)} if l else {})})for l in (0,14)])
        ends=Section(v,1).end23(S0)
        return [g+r+t for b,g in enumerate(G)for k,r in enumerate(ends)for t in (rows if b and k>=3 else [[]])]
    assert v.n==25 and v.D and j in (24,25)
    W=[(1,{3:1}),(3,{11:1}),(4,{1:1,15:1}),(Q(5,2),{1:1,j:Q(1,2)}),(8,{16:1,18:1})]
    assert all(conv(u,u,v.M)==2+t*t for t,u in W)
    def vertex(inds,labels):
        A=[[conv(W[l][1],{i:1},v.M)for i in inds]for l in labels]
        p=dict(zip(inds,solve(A,[W[l][0]for l in labels])))
        s=conv(p,p,v.M)
        assert s<1
        return expand(p)-sqrt(2)*(1-sqrt(1-s)),p
    shared=[]
    for inds,labels in [([1,49-j],[0,3]),([1,12,49-j],[0,1,3]),([14],[2]),([21],[3]),([5,10,j],[0,1,3])]:
        z,p=vertex(inds,labels)
        shared.append(z)
    tangent={5:4,6:-5,10:1}
    assert conv(tangent,p,v.M)==0 and conv(tangent,tangent,v.M)==20
    assert all(conv(tangent,W[l][1],v.M)==0 for l in labels)
    assert p[5]==Q(9,105) and 105**2*(1-conv(p,p,v.M))==20
    shared.append(945*(expand(p)-sqrt(2))-4*expand(tangent)+sqrt(40)*(5+sqrt(10)))
    rows=[[vertex([17],[4])[0],sqrt(2)-m(1,2)-a/2]]+blocks(H4,range(4,8),Q('1.7'),Q('.56'))+blocks(H5,range(4,8))
    return [G[0]+shared]+cross([G[1]+shared],rows)
def lor(x,y):return dot(x[1:],y[1:])-x[0]*y[0]
def lin(rows,d):return tuple(sum(m*rows[j][i] for j,m in d.items())for i in range(len(next(iter(rows.values())))))
def roots(v):
    R={j:(0,)+tuple(-z for z in v.e[j])for j in v.R}
    for i,b in enumerate([1,3,4],v.n+1):R[i]=(b,)+v.T[b*b+2]
    return R
def arm(v,yes):
    i=v.n-9
    assert v.D and '1.'+str(i) in yes
    R=roots(v)
    R[0]=(sqrt(i+1),)+tuple(x+y for x,y in zip(v.T[1],v.T[i]))
    base,_=v.constraints(yes,[],False)
    hi=next(j for j in range(len(base)) if base[j] is v.ch[-1])
    out=base[:hi+1]
    for l,r in [(1,2),(2,1)]:
        marks={0:5,1:4,2:3,3:2,4:1,i:6}
        for inc,length in [(-1,l),(1,r)]:
            for d in range(1,length+1):marks[i+inc*d]=6-6*d//(1+length)
        K=lin(R,marks)
        assert overlaps(lor(K,K),0) and overlaps(lor(K,R[5]),-1)
        assert all(overlaps(lor(K,R[j]),0)for j in marks)
        out.append(1-sqrt(2)*K[0]+sum(X[j]*(K[j]-K[j+1])for j in range(1,v.n-1)))
    return [out]
def alltrees(v):
    R=roots(v)
    labels=[*range(1,22),24,25,26]
    # Generate connected nine-node subsets by closing one boundary edge
    # at a time. Recognise an induced (1,2,5) tree by peeling arms.
    adjacent={i:{j for j in labels if lor(R[i],R[j])==-1}for i in labels}
    assert all(lor(R[i],R[j]) in (-1,0)for i,j in combinations(labels,2))
    subsets={frozenset([i]) for i in labels}
    for _ in range(8):
        subsets={s|{j} for s in subsets for i in s for j in adjacent[i]-s}
    out=[]
    for s in sorted(map(sorted,subsets)):
        graph={i:adjacent[i]&set(s)for i in s}
        if sorted(map(len,graph.values()))!=[1]*3+[2]*5+[3]:continue
        c=next(k for k,g in graph.items() if len(g)==3)
        roads=[]
        for k in graph[c]:
            path=[c,k]
            while len(graph[path[-1]])==2:
                path.append(next(iter(graph[path[-1]]-{path[-2]})))
            roads.append(path[1:])
        if sorted(map(len,roads))!=[1,2,5]:continue
        mark={c:6}
        for road in roads:
            for a,k in enumerate(road,1):mark[k]=6-6*a//(len(road)+1)
        K=lin(R,mark)
        assert lor(K,K)==0 and K[-2:]==(0,0) and all(lor(K,R[i])==0 for i in s)
        if not any(lor(K,R[i])==-1 for i in labels):continue
        out.append(1-K[0]*sqrt(2)+sum(X[j]*(K[j]-K[j+1])for j in range(1,22)))
    assert len(out)==42
    return out


class Second:
    """Explicit null coordinates verified by their original wall pairings."""
    def __init__(self,v):
        n=v.n; self.v=v;self.d=n-17
        self.leaves=[n-1,n] if v.D else [n]
        R=roots(v);R.pop(n+3)
        B=dict(zip([*range(9,17),n+2],[2,4,6,5,4,3,2,1,3]))
        left=[*range(1,8),n+1]
        right=list(range(18,n+1))
        self.K=(9,{8:2,17:1})
        self.Z={9:(3,{9:1}),13:(Q(9,4),{8:Q(1,2),13:Q(1,2),17:Q(-1,4)}),15:(Q(9,2),{8:1,15:1,17:Q(-1,2)}),16:(9,{8:2,16:2,17:-1})}
        self.W={0:(0,{}),1:(-5,{1:1,8:-2}),7:(-3,{7:1,8:-2}),23:(Q(-16,3),{8:-2})}
        self.V={i:(0,{i:1,17:-1}) for i in self.leaves}
        def vec(p):return (p[0],)+tuple(sum(x*v.T[j][l] for j,x in p[1].items())for l in range(n))
        K=vec(self.K)
        assert K==lin(R,B) and lor(K,K)==0
        assert all(-lor(K,R[i])=={8:2,17:1}.get(i,0)for i in R)
        for k,u in self.Z.items():
            z=vec(u)
            assert lor(z,z)==0 and lor(z,K)==-2
            assert all(lor(z,R[i])==(-Q(2,B[k]) if i==k else 0) for i in [*B,*left,*right])
        assert lor(vec(self.Z[9]),vec(self.Z[16]))==-2
        for J in (left,right):
            gram=[[lor(R[i],R[j]) for j in J] for i in J]
            diag=[]
            for a in range(len(J)):
                col=solve(gram,[int(k==a)for k in range(len(J))])
                assert min(col)>0
                diag.append(gram[a][a]*col[a])
            if J==left:assert diag==[8,28,60,40,24,12,4,16]
            else:assert diag[:2]==[2,4] and all(x>4 or 2<x<4 for x in diag[2:])
        assert all(not lor(R[i],R[j])for A,C in combinations((left,B,right),2)for i,j in product(A,C))
        for p in self.V.values():
            w=vec(p)
            assert lor(w,w)==self.d and lor(w,K)==0
            k=13 if n==22 else 15
            assert lor(vec(self.Z[k]),R[17])+lor(w,R[17])+Q(self.d,4)*lor(K,R[17])==0
        self.norm={l:lor(vec(a),vec(a))for l,a in self.W.items()}
        assert list(self.norm.values())==[0,4,2,Q(32,9)]
        for l,p in self.W.items():
            w=vec(p)
            assert all(not lor(w,vec(x))for x in (self.K,*self.Z.values(),*self.V.values()))
            assert all(not lor(w,R[i]) for i in left if i!=(n+1 if l==23 else l))
            if l:assert lor(w,vec(self.W[7]))==2
        self.V[0]=(0,{17:-1,**{j:Q(1,len(self.leaves)) for j in self.leaves}})
    def phi(self,p):return p[0]*sqrt(2)-expand(p[1])
    def value(self,k,l,s,j,h):
        return self.phi(self.Z[k])+s*self.phi(self.W[l])+h*self.phi(self.V[j])+Q(self.norm[l]*s*s+self.d*h*h,4)*self.phi(self.K)
    def bounds(self,h):
        k=9 if h==2 else 13 if self.d==5 else 15
        limit=2*sqrt(2)-self.phi(self.K) if h==2 else Q(1,2) if self.d==5 else 1
        return [limit-self.value(k,0,0,j,h)for j in self.leaves]
    def long(self):
        a=self.phi(self.K)/2
        for j in self.leaves:
            yield 'right'+str(j),[-self.phi(self.V[j])-10*a]
            yield 'height'+str(j),[2-a-self.value(9,0,0,j,2)]
        yield 'unit',[1-self.value(9,1,1,0,2)]
        yield 'top',[2*sqrt(2)-2*a-self.value(9,l,Q(12,5),0,2)for l in (1,23)]
        yield 'left',[-self.phi(self.W[7])-4*a]
        endpoints=[Q(j,100)for j in [200,223,232,237,240]]
        for u,w in zip(endpoints,endpoints[1:]):
            t=w*w-4
            assert 0<t<2 and (u!=2 or t<1)
            cap=2 if u==2 else 2*sqrt(t)-t*a
            yield 'gap'+str(int(100*u)),[cap-self.value(16,7,u,0,2)]
    def crag(self):
        s=Section(self.v,1)
        base=self.v.ch+[sqrt(2)-X[3],3*sqrt(2)-X[11]]
        a=self.bounds(1);b=self.bounds(2)
        long=list(self.long())
        for i,j in product([12,16,20],J5):
            f=base+[s.cap(i,2,j=j)]
            p='' if i==12 else 'step'+str(i)+'.'
            if i==12 and not self.v.D:
                yield 'higher12',f+a+[s.cap(12,H4,j=j)]
                for k,l in product((14,16,20),J5):
                    yield 'at'+str(k),f+a+[s.cap(k,H4 if k==14 else 2,j=l,b=2 if k<20 else 1)]
            else:yield p+'one',f+a
            for tag,rows in long:yield p+tag,f+b+rows
