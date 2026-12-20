"""Full a2 split, including intersections of tangency options."""
from middle import *
def axis(tr,z,F,P,db):
    for i,p,h in db.pop(tr.key):
        assert 0<=i<len(P)and P[i]<p<=cap(P,i)
        b=make(F,P,i,'axis')
        tr.check(b,b.flag,p,h)
        orig=P[i]
        for q,s in enumerate(F):
            if s==F[i]:
                assert P[q]==orig
                P[q]=p
    if sum(P)<M:return P
def ic(v):
    if 3*v==1:return M-hi(v)
    if 3*v>1:return j(1/(3*v))
    return max(j(R(3,7)),min(j(3*v),M-hi(R(1,3))+lo(v)))
def value(t,n):
    if t=='a2':return 0
    if t.startswith('H'):return M
    if t=='I2' and n==25:return wall(t,j(R(1,3)))
    return min([wall(t,j(R(3,7)))]+[paircost(gram(t)[1],list(map(ic,b)))for b in options(t)])
def tangent(i,t,q):
    a=options(t)[i-1][q]
    d=1/(3*a)
    return d,d/gram(t)[0][q]
idx={'X8':1,'E7':1,'A7':3}
def both(t,s):
    if t=='A7':t,s=s,t
    if t=='A7':return 0
    a,b=tangent(1,t, (5 if t=='X8' else 1) if s=='A7' else (4 if t=='X8' else 2))
    c,d=tangent(idx[s],s,{'A7':2,'X8':4,'E7':2}[s])
    assert a+c==1 and b==R(1,27 if s=='A7' else 48)
    return (M-hi(b))**2//M
targets={'D8':380000000,'X8':333330000,'E7':350000000,'A7':400000000,'D5':330000000}
def pair(tr,z,F,P,db):
    n=sum(map(rank,F))
    if 'a2' not in F or n==25 and F[0]in ('B23','D23'):return P
    D=db.pop('+'.join(F))
    if D==None:return P
    a=F.index('a2')
    B=[max(x,333330000 if s=='X8'else 0) for s,x in zip(F,P)]
    assert sum(B)>=M or cap(B,a)<=(95000000 if n==25 else 150000000)
    y=j(R(59,100))
    W=[max(x,wall(s,y))for s,x in zip(F,B)]
    if sum(W)<M:
        assert n<25
        b=normal(make(F,W,0),y)
        tr.check(cut(b,lambda S,m,x,y,q,z:y>1),True,cap(W,0),D.pop('7'))
    L=[max(x,value(s,n))for s,x in zip(F,P)]
    gains={}
    if sum(L)<M:
        for i,t in enumerate(F):
            if t in F[:i] or (t not in targets if n==25 else t not in D):continue
            assert t[0]in 'BDAEFX' and rank(t)>=4 and all(L[k]==L[i]for k,x in enumerate(F)if x==t)
            G=[M,M]
            cases=None if n==25 else D.pop(t)
            for a,v in enumerate([None]+options(t)):
                typ=int(idx.get(t)==a)
                if n==25:
                    u,h=(L[i],None)if typ else (targets[t],D.pop(0))
                else:u,h=cases.pop(0)
                if h==None:assert u==L[i]
                else:
                    assert 0<u<=M
                    b=make(F,L,i)
                    cut(b,lambda S,m,x,y,q,z:4*y>=3 or m and (3*x<=2<=3*y or v!=None and 3*x<=1<=3*y))
                    normal(b,list(map(ic,v))if v else j(R(3,7)))
                    tr.check(b,True,u,h)
                G[typ]=min(u,G[typ])
            assert not cases
            gains[t]=G
    assert not D
    weak=[i for i,t in enumerate(F)if t in idx]
    for u in range(1<<len(weak)):
        W={p for i,p in enumerate(weak)if (u>>i)&1}
        Q=[max(x,gains.get(t,(0,0))[int(i in W)]) for i,(t,x)in enumerate(zip(F,L))]
        cost=sum(Q)+max([0]+[both(F[i],F[k])-Q[i]-Q[k] for i,k in combinations(W,2)])
        assert cost>=M,(F,Q,W,cost)
    tr.msg.append(1<<len(weak))
if __name__=='__main__':
    assert j(R(46,100))**2>150000000*M
    assert j(R(47,147))**2>95000000*M
    for n in ('25','24','23','22'):
        audit(('ordinary' if n=='25' else 'nine' if n=='24' else 'force')+n,'pair'+n,pair)
    audit('pair24','axis24',axis)
