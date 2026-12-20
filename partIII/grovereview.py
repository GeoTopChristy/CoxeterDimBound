"""Two-component test at a forced ideal direction, including partial factors."""
from topreview import *
import grove as gv,elm as em,elmcheck as ec,ordinary25 as ord25
from contextlib import contextmanager
@contextmanager
def postpone(mod):
    a=mod.improve
    try:
        mod.improve=lambda b:b
        yield
    finally:mod.improve=a

class Clip(Low):
    def necessary(self,facts,edges,q,z,one,status,ell):
        a=super().necessary(facts,edges,q,z,one,status,ell)
        if not a:return
        x,y,Y,T=a;H=self.H
        if 2*y<H:return
        l=sqrt(Q(x,2*H));h=sqrt(Q(y,2*H),1)
        s=self.nameof[id(facts)]
        half=Q(1,2)
        o=self.opt.get('focus')
        if o:
            o,(u,v)=o
            if o[1]!=1 or v is None:o=None
        if o and u<=half and o[0]==s and x<=2*u*H<=y and q<=48*u<=z:return a
        for delta in ([0,half]if z>=12 else [0]):
            L0=l-delta;L1=h-delta
            if not allowed(L0,L1):continue
            if not o:return a
            if L1<half:continue
            lo=Q(self.G.product(s,0,o[0]),H)
            hi=Q(self.G.product(s,1,o[0]),H)
            if allowed(2*sqrt(u)*max(half,L0)-hi,2*sqrt(v,1)*L1-lo):return a
def tree0(C,F,P,i,b,w,tree,View=Low,boost=0,**opts):
    view,S,Y=setupview(C,F,P,i,b,w,View,**opts)
    if boost:Y=[max(y,price(boost))for y in Y]
    safe=ra.CheckPairs(b,view,improve(b,S,C),C)
    with scale():analyze(view,safe,w or bool(boost),M-sum(P)+P[i],tree,Y,C,dualrich)
def minimum(C,F,P,i,b,w,View,**opts):
    view,S,Y=setupview(C,F,P,i,b,w,View,**opts)
    if not w:b.normal=b.Y
    assert all(x<=y for x,y in zip(b.normal,Y,strict=True))
    H=list(wallrows(b,S,C,1))
    old=gv.minimums(b,True)
    compare(old,H)
    return old
def clipped(C,F,P,i,j,o=None,s=None):
    if o is None:
        with postpone(gv):b,w,_=gv.clip(F,P,i,j)
        return minimum(C,F,P,j,b,w,Clip)
    old=gv.minimums
    try:
        gv.minimums=lambda b,w:(b,w)
        with postpone(gv):b,w=gv.focus9(F,P,j,i,o,s)
    finally:gv.minimums=old
    return minimum(C,F,P,j,b,w,Clip,focus=(o,s))
def sweep(C,rows,offset,obj,T,o,ab,W,diagrams,target):
    i,d,H,r0=obj
    A,K=scg.gram(T)
    a,b=ab
    assert a==b or b is None
    assert len(rows)==offset+len(H)*(1+len(A))-1
    if o[1]<1:C['partial']+=1
    for D0,g0,R0,h0 in H:
        for j in range(len(K)+1):
            if not j and D0==0:continue
            q=d*a/o[2][j-1]if j else Q()
            D=D0+q;g=g0+q
            w=d if j and b is None else min(d,abs(g))
            R={k:2*d*v for k,v in R0.items()}
            R[i]=R.get(i,0)+D-1+w
            B={k:sqrt(v*v/d,1)if v>=0 else -sqrt(v*v/d)for k,v in R.items()}
            t=min(h0,d/4)
            if j:
                R1=K[j-1][j-1]
                t=min(t,q/(A[j-1]*R1))
                B[r0+j]=2*sqrt(q/R1,1)
            compare([rows[offset]],[(B,1+D+w-2*sqrt(w or t,1))])
            offset+=1
            C['positions']+=1
            if not w:C['tangent']+=1
    assert W and offset==len(rows)
    Z=Counter();v=0
    for k,m in W:
        assert type(k)==type(m)==int and 0<=k<len(rows)and m>0
        R,t=rows[k]
        lam=Q(m,10**8)
        v+=2*t*lam
        for j,u in R.items():Z[j]+=lam*u
    l=1
    for name in diagrams+[T]:
        _,G=scg.gram(name)
        v-=sum(x*Z[l+j]*Z[l+k]for j,row in enumerate(G)for k,x in enumerate(row))
        l+=len(G)
    assert l==r0+len(K)+1 and all(0<j<l for j in Z)and v*M>=target
    C['weights']+=1
first=Q(523,800)
def options(T):
    opts=list(sg.support(T))
    assert set(opts)=={s[:3]for s in scg.audit_support(T)}
    for o in opts:
        for a in [Q(1,4),Q(1,2),first]:yield o,(a,a if a<first else None)
def grove():
    distinct();oc.check9()
    C=Counter();book=data('grove');left=[]
    for z,F,P,line in lines('iris22'):
        if z=='ordinary'and 'd9'in F:
            assert F==['d9','X8','D5'] and L(Q(47,50))+sum(P[1:])>=M
            assert Q(47,50)<4-16/(3+sqrt(5))<4-16/(3+sqrt(5,1))<1
            C['ordinary']+=1
            continue
        if z!='all'or not set(F)&{'A10','D9'}:left.append(line);continue
        item=book.pop('+'.join(F))
        assert len(item)==2
        if 'A10'in F:
            assert not item[1]
            i=F.index('A10')
            b,w,_=r.select(F,P,z,i,0)
            tree0(C,F,P,i,b,w,item[0],boost=Q(1,4))
            C['A10']+=1
            continue
        i=F.index('D9')
        b,w,_=r.select(F,P,z,i,0)
        assert w
        b.V=[v for v in b.V if v[1]or v[0]!=((2,3),)]
        b.compat.clear()
        tree0(C,F,P,i,b,w,item[0],no3=True)
        C['D9']+=1
        j=gv.pick(F[:i]+F[i+1:]);j+=int(j>=i)
        T=F[j]
        if T=='D12':
            with postpone(gv):b,w,_=gv.clip(F,P,i,j)
            tree0(C,F,P,j,b,w,item[1],Clip)
            continue
        if T=='D9':assert P[j]==P[i]
        L0=clipped(C,F,P,i,j)
        W=iter(item[1])
        for o,s0 in options(T):
            many=T in ('B13','D5')
            if o[0]==((1,3),)and T=='D9':
                assert o[1]==1
                if s0[1]:continue
                cases=[(Q(1),None)]
            elif o[0]==((1,3),)and not s0[1]and many:
                cases=[(first,Q('.655')),(Q(3,4),)*2]+[(Q(k,100),Q(k+1,100))for k in range(81,100)]+[(Q(1),Q(2)),(Q(2),None)]
                assert first<(3+sqrt(5))/8<(3+sqrt(5,1))/8<Q('.655')and lo7**2>Q('.81')
            else:cases=[s0]
            for s in cases:
                L1=clipped(C,F,P,i,j,o,s)if many else L0
                a,h=s;ab=(a,h if a==h else None)
                _,rows=gv.testing(T,o,ab,L1)
                pre=list(pre9([T],[o],[0],[ab],[L1]))
                compare(rows[:len(pre)],pre)
                sweep(C,rows,len(pre),(*oc.inner('D9',0),9),T,o,ab,next(W),['D9'],M-sum(P)+P[i]+P[j])
        assert not list(W)
    assert not book and left==tab('grove22')and len(left)==56
    assert (C['trees'],C['nodes'],C['weights'])==(23,285,260)
    print(22,len(left),sorted(C.items()))
if __name__=='__main__':
    r.configure()
    grove()
