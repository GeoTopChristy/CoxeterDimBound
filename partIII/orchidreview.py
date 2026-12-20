"""Second check of A2/A3 exterior tests, symmetry reduction and weighted rows."""
from goldreview import *
import iris as ir,lilac as li,orchidcheck as oc
@lru_cache(None)
def beta(j):
    if j==7:a,b=Q('.9009'),Q('.901')
    elif j==8:a,b=sqrt((2+sqrt(2))/4),sqrt((2+sqrt(2,1))/4,1)
    else:assert j==0;a=b=Q(1)
    return a,b,sqrt(4*a*a/3-1),sqrt(4*b*b/3-1,1)
class CheckA(Low):
    def necessary(self,facts,edges,q,z,one,status,ell):
        res=super().necessary(facts,edges,q,z,one,status,ell)
        if not res:return
        x,y,Y,T=res
        j,o,a=self.opt['case']
        s=self.nameof[id(facts)];H=self.H
        if j==3:
            if 3*y>=2*H or a==Q(1,4)and s==o[0]and 8*x<=3*H<=8*y:return res
            return
        if j==0 and 4*y<3*H:
            if a>Q(1,2) or s!=o[0] or not(3*x<=4*a*H<=3*y and q<=32*a<=z):return
        b,B,l,h=beta(j)
        X=sqrt(Q(x,H))*l;Z=sqrt(Q(y,H),1)*h
        if allowed(X,Z):return res
        if not q:return
        for u,v in [(Q(1,2),)*2,(sqrt(Q(1,2)),sqrt(Q(1,2),1)),((1+sqrt(5))/4,(1+sqrt(5,1))/4)]:
            if 32*u*u>z or (32*v*v<q and 32*u*u+Q(48,5)>z):continue
            if any(allowed(X-t*B*v,Z-t*b*u) for t in [Q(4,3),Q(2,3)]):return res
def checkb(C,F,P,i,j,o=None,a=None):
    orig=li.improve
    try:
        li.improve=lambda b:b
        b=r.select(F,P,'all',i,0)[0] if j==3 else li.fix(F,P,i,j)
    finally:li.improve=orig
    view,S,Y=setupview(C,F,P,i,b,True,CheckA,case=(j,o,a))
    if j==7:Y=[max(y,price(Q(59,100))) for y in Y]
    assert all(x<=y for x,y in zip(b.normal,Y,strict=True))
    used=improve(b,S,C)
    return view,b,Y,used
def noideal(C,F,P,record):
    assert M-sum(P[:-1])<226000000
    assert F.count('a2')==1 and F[-1]=='a2'
    assert all(x=='I2'or min(fj.D(x))>=Q(8,5)for x in F[:-1])
    for j,trees in zip((7,8),record,strict=True):
        A,B,l,u=beta(j)
        G=[max(p,333330000)if t=='X8'else p for t,p in zip(F,P)]
        assert M-sum(G[:-1])<176000000 and B<1
        assert li.cost2(j)<=L(4-3/A**2)
        G[-1]=max(G[-1],li.cost2(j))
        for i,v,h in trees:
            assert sum(G)<M and G[i]<v and 0<=i<len(F)-1
            view,b,Y,used=checkb(C,F,P,i,j)
            safe=ra.CheckPairs(b,view,used,C)
            with scale():analyze(view,safe,True,v,h,Y,C,dualrich)
            r.update(F,G,i,v)
        assert sum(G)>=M
def extras(C,F,P,i,j,o,a):
    if F[i]=='I2':
        assert j==0
        return []
    view,b,Y,used=checkb(C,F,P,i,j,o,a)
    T=b.P[:]
    for k in used:
        for e,val in b.V[k][-1].items():T[e]=min(T[e],val)
    if j==0:rows=li.bfix(F,P,i,o,a)
    else:rows=ir.ck3(F,P,i,o,a)
    K=sp.dual(b.t,b.r)
    analog={}
    for k,l,w0 in b.linear(b.normal,T):
        analog[frozenset([k+1,l+1])]=({q+1:1/sqrt(2*K.D[q+1])/(1 if k==l else 2)for q in (k,l)},Q(w0,M))
    for row,t0 in rows:
        key=frozenset(row)
        if key not in analog:
            # Smaller edge bound than the mean of two already checked directions
            k,l=key
            assert t0<=Q(b.normal[k-1]+b.normal[l-1],2*M)
            B={q:1/sqrt(2*K.D[q])/2 for q in key}
            assert all(row[q]>=B[q]for q in key)
        else:compare([(row,t0)],[analog[key]])
    return rows
def startrows(U,T):
    if U=='A2':
        yield {1:1},sqrt(Q(4,3))-1
        yield {2:-1},-sqrt(Q(1,3),1)
        yield {2:1},sqrt(Q(4,3))*price(Q(1,4))/M
        yield from order(U,1)
    else:
        yield from order(U,1)
        h=Q(3,8)if T else Q(1,8)
        yield ({1:Q(-1,2),2:Q(-1,2)}if T else {1:-sqrt(Q(3,4))}),-sqrt(h,1)
        _,K=scg.gram(U)
        for j in range(2):
            x=(K[j][0]+K[j][1])**2/4 if T else 3*K[j][0]**2/4
            assert x>=K[j][j]*h
            yield {j+1:1},sqrt(K[j][j])*price(h*K[j][j]/x)/M
        yield {3:1},sqrt(Q(3,2))-1
def prefix(U,T,F,O,S,B):
    yield from startrows(U,T)
    i,d,H=oc.inner(U,T)
    p=len(H)+1
    for f,o,(a,b),rows in zip(F,O,S,B,strict=True):
        for A,t0 in rows:yield {p-1+k:v for k,v in A.items()},t0
        if b:yield {i:-sqrt(a),**wall(f,p,o[0])},-sqrt(d*a,1)
        E,K=scg.gram(f)
        for j,(v,R)in enumerate(zip(o[2],order(f,p),strict=True)):
            y=0 if a==Q(1,4)and v>=d/4 else price(1/(1+d))
            if b:
                h=d*a
                if v==h:y=max(y,lower(1-min(sqrt(1/(E[j]*K[j][j]),1),sqrt(d/4,1))))
                elif h>v:y=max(y,min(price(v/h),lower(1-sqrt(h,1)+sqrt(v))))
                else:y=max(y,price(h/v))
            yield {p+j:1},sqrt(K[j][j])*y/M
            yield R
        p+=len(E)
def checkw(U,T,F,O,J,S,rows,W,C,k):
    assert len(rows)-k==int(U[1:])*oc.prod(1+sum(len(o[2])for o,i in zip(O,J)if i==j)for j in range(len(S)))-1
    oc.check(U,T,F,O,J,S,rows,W,C)
    weights=[]
    for i,x in W:
        assert type(i)==int and 0<=i<len(rows)
        r0,c=rows[i]
        weights.append(({j-1:v for j,v in r0.items()},c))
    dualwt([U]+F,weights,[(i,x)for i,(_,x)in enumerate(W)],C)
def both():
    li.prerequisites()
    for U,src,dst in [('A2','gold','lilac'),('A3','lilac','iris')]:
        two=U=='A2'
        book=data(dst)
        for n in (23,22):
            C=Counter();N=str(n);left=[]
            for z,F,P,line in lines(src+N):
                if not two and 'A3'in F:
                    assert z=='all' and F.count('A1')<=1
                    assert all(t0.isupper() and (t0=='A1'or min(fj.D(t0))>=Q(3,2))for t0 in F)
                    assert L(Q(1,2))>=171572874
                    W=[max(x,171572874)if t0=='A3'else x for t0,x in zip(F,P)]
                    if sum(W)<M:left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,W)))
                    C['ordinary chains']+=1
                    continue
                if U.lower()not in F:left.append(line);continue
                assert F[-1]==U.lower()and z=='all'
                data0=book.pop('+'.join(F))
                if two:
                    noideal(C,F,P,data0[:2])
                    data0=data0[2]
                else:
                    assert all(min(fj.D(t0))>=2 for t0 in F[:-1]) and M-sum(P[:-1])<=133000000<L(Q('.42'))
                X=F[:-1];items=iter(data0)
                opts=[[o for o in sg.support(s)if o[1]==1]for s in X]
                for i,s in enumerate(X):
                    assert set(opts[i])=={o[:3]for o in scg.audit_support(s)if o[1]==1}
                    assert P[i]==P[F.index(s)]and opts[i]
                assert not any(sum(m0)==1 for m0 in product(*({Q(0)}|{o[1]for o in scg.audit_support(s)if o[1]<1}for s in X)))
                V=[(Q(1,4),)*2,(Q(1,2),)*2,(Q(523,800),None)]
                H={(i,o,l):extras(C,F,P,i,0 if two else 3,o,l)for i,L0 in enumerate(opts)for o in L0 for l,h in V}
                for T in ([0] if two or 9*(M-sum(P[:-1]))<M else [0,1]):
                    seen=set();actual=set()
                    for O in product(*opts):
                        for S in product(V,repeat=len(X)):
                            C['labelled']+=1
                            sig=[]
                            for s,o,(l,h)in zip(X,O,S):
                                key=o[0]
                                if s=='I2':
                                    assert key in (((0,3),),((1,3),))
                                    key=((0,3),)
                                sig.append((s,key,l))
                            key=tuple(sorted(sig));seen.add(key)
                            if two:
                                if any(t=='I2' and O[i][0]!=((0,3),)for i,t in enumerate(X)):continue
                                if any(X[i]==X[j]and sig[i]>sig[j]for i in range(len(X))for j in range(i+1,len(X))):continue
                                assert key not in actual
                            actual.add(key)
                            B=[H[i,o,S[i][0]]for i,o in enumerate(O)]
                            K,rows=li.single2(F,O,S,B)if two else ir.triple(F,O,S,B,T)
                            start=list(prefix(U,T,X,O,S,B))
                            compare(rows[:len(start)],start)
                            checkw(U,T,X,O,tuple(range(len(X))),S,rows,next(items),C,len(start))
                    assert actual==seen and actual
                assert not list(items)
            assert left==tab(dst+N)and len(left)==({23:7,22:98}if two else {23:4,22:79})[n]
            print(n,dst,len(left),sorted(C.items()),flush=True)
        assert not book
if __name__=='__main__':
    r.configure()
    both()
