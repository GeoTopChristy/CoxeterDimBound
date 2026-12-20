"""Check the actual exterior coverage before each hinge deletion, then
reconstruct its three endpoint possibilities with one-sided lower bounds."""
from cuffreview import *
import hinge as hg,pivotcheck as pc
@lru_cache(None)
def residual(t0,n,i,s,q):
    A,G=pc.matrix(t0,n)
    R=pc.inv(t0,n,i)
    sq={3:Q(1,4),4:Q(1,2),5:(3+sqrt(5))/8,6:Q(3,4),7:Q(81,100)}
    a=Q(q,24)
    for j,m in s:
        for k,l in s:
            assert R[j][k]>=0
            a+=2*R[j][k]*sqrt(A[j]*sq[m]*A[k]*sq[l])
    return a
def improve(b,S,C):
    data0={id(g):(s,x,Y[:],g.copy(),b.out[id(g)]) for s,_,x,_,Y,g in b.V}
    assert len(data0)==len(b.V)
    keys={id(b.V[i][-1])for i in S}
    hg.improve(b)
    out={id(g):i for i,(*_,g)in enumerate(b.V)}
    assert len(out)==len(b.V)
    d,A=pc.matrix(b.t,b.r);R=pc.inv(b.t,b.r,-1)
    assert all(2*b.k*R[i][j]==x for i,row in enumerate(b.C)for j,x in enumerate(row))
    used=set()
    for key in sorted(keys):
        s,x,Y,edges,q=data0[key]
        D={}
        for e,val in edges.items():
            i,j=b.E[e];u=Q(x,b.H)
            def endpoints(k):
                l=residual(b.t,b.r,k,s,q)
                if l>1:return []
                I=max(Y[k],lower(1-sqrt(1/(2*d[k]*R[k][k]),1)))
                if l==1:return [(0,I)]
                return [(0,I),(1,max(Y[k],price(u/(u+1-l))))]
            K=sqrt(R[i][j]**2/(R[i][i]*R[j][j]))
            choices=[(y,w)for (f,y),(g,w)in product(endpoints(i),endpoints(j))if f or g]
            C['combinations']+=len(choices)
            if not choices:continue
            low=max(val,min(max(a+c,(1+K)*max(a,c))//2 for a,c in choices))
            if low>=b.P[e]:continue
            assert key in out
            v=b.V[out[key]]
            assert e in v[-1]and v[-1][e]<=low,(b.t,b.r,s,q,e,v[-1],low)
            D[e]=dict(zip((i,j),map(min,zip(*choices))))
        if D:
            v=b.V[out[key]]
            assert all(y<=min(u.get(i,Y[i])for u in D.values())for i,y in enumerate(v[-2]))
            used.add(out[key])
    return used
def setupview(C,F,P,i,b,flag,View=Low,**opts):
    s,st,O,out,lo,ell=exterior(F,P,i)
    assert bool(st)==flag and b.exception==bool(ell)
    G=fastgeom(s);view=View(G,out,lo,M-P[i],'all',C);view.opt=opts
    Y=list(map(max,G.base,sat(s,st,O,M-sum(lo))))
    if st:Y=[max(y,J(1,4))for y in Y]
    if 'dirs'in opts:Y=list(map(max,Y,opts['dirs']))
    S,m,n=probe(view,b,st,view.boxes,ell)
    C.update(cases=m,active=n)
    return view,S,Y
def hinges():
    book=data('hinge')
    for n in [23,22]:
        N=str(n);C=Counter();left=[]
        for z,F,P,line in lines('knot'+N):
            cert=book.pop(z+':'+'+'.join(F),[])
            for i,v,h in cert:
                b,flag,cap=r.select(F,P,z,i,0)
                assert sum(P)<M and P[i]<v<=cap
                view,S,Y=setupview(C,F,P,i,b,flag)
                used=improve(b,S,C)
                safe=ra.CheckPairs(b,view,used,C)
                C.update(walk(view,safe,set(),flag,v,h,Y,{}))
                C['trees']+=1
                r.update(F,P,i,v)
            if sum(P)<M:left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
        assert left==tab('hinge'+N)and len(left)=={23:39,22:226}[n]
        total(C,*{23:(17,663),22:(146,1996)}[n])
    assert not book
if __name__=='__main__':
    r.configure()
    hinges()
