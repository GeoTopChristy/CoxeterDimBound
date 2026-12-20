"""All 54 rows, with independently specified compulsory walls and active factors."""
from grovereview import *
class Elm(Low):
    def necessary(self,facts,edges,q,z,one,status,ell):
        t=super().necessary(facts,edges,q,z,one,status,ell)
        if not t:return
        s=self.nameof[id(facts)];H=self.H
        if self.opt.get('strong'):
            x,y,Y,T=t
            if q and y<H and (2*x>H or 2*y<H or z<12):return
            if not q and y<2*H and not x<=H<=y:return
        if self.G.name in ('D4','D5','D8','D12')and s==((1,3),)and q==z==6:return
        if (s,q)in self.opt.get('removed',()):
            assert (q,z)in ((0,0),(6,6),(9,10),(10,11))
            return
        return t

def forced():
    assert em.spec==dict(X8=('X8',6,0,1,1),B5=('B5',0,2,1,Q(1,2)),B6=('B6',0,2,1,Q(1,2)),D5=('D5',0,2,1,Q(1,2)),
        S5=('D5',0,4,2,Q(1,4)),F6=('B6',1,5,1,Q(1,2)),E6=('E6',4,0,2,Q(1,3)),D12=('D12',3,11,1,Q(1,2)),
        D8=('D8',1,7,1,Q(1,4)),A9=('A9',8,2,1,Q(1,20)),D9=('D9',0,8,1,Q(1,8)))
    for u,(t,i,k,n,h)in em.spec.items():
        ec.moves(u)
        A,K=scg.gram(t)
        if t[0]=='D' or t in ('A9','E6'):
            N=len(A)
            m=list(range(N))
            if t[0]=='D':m[-2:]=m[-2:][::-1]
            elif t=='E6':m[:5]=m[:5][::-1]
            else:m.reverse()
            assert all(A[j]==A[m[j]]and K[j][l]==K[m[j]][m[l]]for j in range(N)for l in range(N))
    K=scg.gram('A9')[1]
    assert K[1][4]**2==K[1][1]*Q(5,4) and K[1][7]*4==K[1][1]
    assert Q(47,50)<4-16/(3+sqrt(5))<4-16/(3+sqrt(5,1))<1 and L(Q(47,50))>600000000
    K=scg.gram('E6')[1]
    assert K[5][5]==4 and K[0][5]**2*2==3*K[0][0] and 1+sqrt(Q(3,8))-sqrt(Q(2,5),1)>Q(3,4) and price(Q(15,16))*4>3*M
    K=scg.gram('A10')[1]
    assert 3<2*sqrt(5)<2*sqrt(5,1)<8 and K[2][2]==Q(48,11) and {K[2][j]/4 for j in (0,9)}=={Q(3,22),Q(8,22)}
    assert 1<(1+sqrt(5))/2*sqrt(Q(1,2))<(1+sqrt(5,1))/2*sqrt(Q(1,2),1)<sqrt(Q(1,2))+Q(1,2)
    assert sqrt(Q(1,8),1)<Q(1,2)
def basic(h,b,d):
    if b>h:return price(h/b)
    if b==h:return lower(1-sqrt(1/d,1))
    return min(price(b/h),lower(1-sqrt(h,1)+sqrt(b)))
def known(t,k,n,h,extra=False,include=False):
    E,K=scg.gram(t)
    R={k+1:-sqrt(E[k]*n)}
    if extra:R[9]=-1
    assert 4*(1+h)==n*E[k]*K[k][k]+extra
    yield R,-2*sqrt(h,1)
    if extra:yield {9:1},1-sqrt(Q(1,2),1)
    for j,(col,L0)in enumerate(zip(K,order(t,1),strict=True)):
        if include:yield L0
        y=basic(h,n*E[k]*col[k]**2/(4*col[j]),E[j]*col[j])
        if y>0:yield {j+1:1},sqrt(col[j])*y/M
def start(u,T,o,a,b,B):
    t,i,k,n,h=em.spec[u]
    yield from known(t,k,n,h,u=='D8',True)
    p,d,H,size=ec.moves(u)
    for R,y in B:yield {j+size:x for j,x in R.items()},y
    A,K=scg.gram(T)
    for j,(v,r0)in enumerate(zip(o[2],order(T,1+size),strict=True)):
        if b:
            y=basic(a*d,v,A[j]*K[j][j])
            if y>0:yield {size+1+j:1},sqrt(K[j][j])*y/M
        yield r0
    if b:
        R={p:-sqrt(a)}
        for j,m in o[0]:R[size+1+j]=-sqrt(Q({3:1,4:2,6:3,0:4}[m]*A[j],4))
        yield R,-sqrt(d*a,1)
def shortr(F,P,z,j,k,C):
    b,w,_=r.select(F,P,z,j,1)
    assert w
    G=fastgeom(F[j])
    boxes=[(q,u,0<q<12)for q,u in ((0,0),(6,6),(8,8),(9,10),(10,12),(12,16),(16,20),(20,24))]
    S,m,n=probe(G,b,2,boxes,10,lambda s,q,u,x,y:not fits_short(k,q,u,x,y,G.H))
    C.update(cases=m,active=n)
    for l,v in enumerate(b.normal):
        p=Q(9,20)if k=='a9'and Q(G.D[l]*G.d[l],G.k)in (2,4,Q(4,3))else Q(1,2)
        assert v<=max(price(p),G.base[l])
    exp=list(wallrows(b,S,C,1))
    rows=gv.minimums(b,True)
    compare(rows,exp)
    return rows
def elm():
    forced()
    C=Counter();book=data('elm');left=[]
    for z,F,P,line in lines('grove22'):
        if 'a1'in F:left.append(line);continue
        key=z+':'+'+'.join(F);entry=book.pop(key)
        assert len(F)==len(P)and all(P[j]==P[F.index(t)]for j,t in enumerate(F))
        def tree(t,special=None):
            i=F.index(t);cert=entry.pop('tree '+t)
            if t in ('D13','D17'):
                assert 'b5'in F
                b=ord25.high5(F,P,i)
                tree0(C,F,P,i,b,True,cert,Elm,Q(1,2),strong=True)
                return
            if special is None:
                M0={'D12':[(10,3),(11,3)],'B6':[(2,3),(5,3)],'E6':[(0,4),(4,4)],'B5':[(2,3)],'X8':[(0,3)],'D5':[(2,3),(3,4),(4,4)],'D8':[(6,3),(7,3)]}
                special=[(k,m,6 if t=='D8'else 0)for k,m in M0[t]]
            skip=[(((k,m),),q)for k,m,q in special]
            with postpone(em):b,w,_=em.testwall(F,P,i,skip)
            tree0(C,F,P,i,b,w,cert,Elm,removed=skip)
        def pair(u,t):
            i=F.index(u.lower()if z=='low'else em.spec[u][0])
            j=next(j for j,s in enumerate(F)if t==s and i!=j)
            T=t.upper()
            if z=='low':
                assert (u,T)in [('D9','A4'),('A9','D5')]and len(F)==3
                rest=F[3-i-j]
                assert not any(v[1]+w[1]==1 for v in scg.audit_support(rest)for w in scg.audit_support(T))
                B=shortr(F,P,z,j,u.lower(),C)
            else:
                with postpone(em):b,w,_=em.testwall(F,P,j)
                B=minimum(C,F,P,j,b,w,Elm)
            if t in ('b5','d10','D12'):
                assert u=='X8'
                k=int(t[1:])-1
                R=em.supplemental(T,k)
                compare(R,known(T,k,1,Q(1,2)if t=='D12'else Q(1,4)))
                B+=R
            target=M-sum(P)+P[i]+P[j]
            diagrams=[em.spec[u][0]]
            if u=='D8':
                target+=P[F.index('A1')]
                diagrams+=['A1']
            proofs=iter(entry.pop(u+' '+t))
            for o,(a,h)in options(T):
                if z=='low'and o[1]!=1:continue
                if F==['X8','X8','B6']and o[0]==((1,3),)and not h:
                    assert o[1]==1 and (u,T)==('X8','B6')
                    a=Q(3,4)
                _,L0=em.full(u,[T],[o],[0],[(a,h)],[B])
                pre=list(start(u,T,o,a,h,B))
                compare(L0[:len(pre)],pre)
                sweep(C,L0,len(pre),ec.moves(u),T,o,(a,h),next(proofs),diagrams,target)
            assert not list(proofs)
        def two(u,j,k):
            assert j!=k and F.index(em.spec[u][0])not in (j,k)
            for t in sorted({F[j],F[k]}):
                assert min(o[1]for o in scg.audit_support(t))>=Q(1,2)
                pair(u,t)
            C['two']+=1
        if z=='low':
            pair('A9','D5')if 'a9'in F else pair('D9','A4')
        elif z=='ordinary':
            assert F[:2]==['a9','X8']and 8*L(Q(4,5))>=5*(M-sum(P[1:]))
            tree('X8')
        else:
            assert z=='all'
            for t in ('b5','d10'):
                if t in F:assert sum(P)-P[F.index(t)]>=400000000
            if 'a10'in F:
                assert F==['a10','X8','A4']
                tree('a10',[(2,3,0),(7,3,0)])
                tree('X8',[(0,3,0),(6,3,9),(6,3,10)])
            elif 'a4'in F:
                assert F==['E6']*3+['a4']and 16*sum(P[1:])>=7*M
                tree('E6',[(5,3,9)])
            elif 'H4'in F and 'd10'in F:pass
            elif F[0]in ('D13','D17'):tree(F[0])
            elif 'X8'in F:
                tree('X8')
                if not set(F)&{'H3','H4','i2'}:
                    if F==['X8','X8','B6']:tree('B6')
                    if 'D12'in F:tree('D12')
                    pair('X8',next(s for s in ['D4','B4','D5','D12','B6','E6','b5','d10']if s in F))
            elif 'D8'in F:
                assert 'A1'in F
                tree('D8')
                if 'D12'in F:tree('D12')
                else:two('D8',2,3)if 'A5'in F else two('D8',1,2)
            elif 'B5'in F:
                tree('B5');pair('B5','D4'if 'D4'in F else 'E7')
            elif 'D5'in F:
                tree('D5')
                t=next(s for s in ('D4','B4','E7')if s in F)
                pair('D5',t);pair('S5',t)
            elif 'B6'in F:
                tree('B6');pair('B6','D4');two('F6',len(F)-1,len(F)-2)
            elif 'E6'in F:
                tree('E6');pair('E6','D4')
            else:tree('D12');two('D12',1,2)
        assert not entry
        C['forests']+=1
    assert left==tab('elm22')and len(left)==2 and not book
    assert (C['forests'],C['trees'],C['nodes'],C['weights'])==(54,54,586,879)
    print(22,len(left),sorted(C.items()))
if __name__=='__main__':
    r.configure()
    elm()
