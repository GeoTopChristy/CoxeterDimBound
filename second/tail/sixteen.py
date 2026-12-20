"""Joint geometry when one of the D16 spin walls occurs."""
from base import *
from twowall import vector
sys.path.insert(1,str(HERE.parent))
import middle as N
import joint as J
def moves(t,b,x,p):
    D=N.gram(t)[0]
    return [(p+i,x/z,x/(z*D[i])) for i,z in enumerate(b)]
def columns(t,variant):
    b,x,y=variant
    yield {1:high(Q(1,2))},1-high(Q(1,2))
    yield {7:high(Q(7,32)),9:high(Q(9,32))},Q(3,4)
    u,=[v for v in N.options('D16') if v[1]==1]
    ds=moves('D16',u,Q(1,4),1)
    assert [z[1] for z in ds]==[Q(1,2)]+[Q(i,8) for i in range(2,15)]+[2,2]
    for z in ds:yield from J.rect([z],x,x)
    for i,v in enumerate(b,17):
        yield {i:Q(1)},root(L(min(Q(1,2),x/v)))
    for z in [None]+ds:
        for h in moves(t,b,x,17):yield from J.rect([z,h] if z else [h],x,y)
def value(t,variant,proof):
    co=defaultdict(Q)
    p=defaultdict(Q)
    for i,h in proof:
        assert type(i)==type(h)==int and min(i,h)>=0
        p[i]+=Q(h,10**8)
    result=Q(0)
    for idx,(c,y) in enumerate(columns(t,variant)):
        if idx not in p:continue
        w=p.pop(idx)
        result+=2*w*y
        for row,a in c.items():co[row]+=w*a
        if not p:break
    assert not p
    for t0,off in [('A1',0),('D16',1),(t,17)]:
        G=N.gram(t0)[1]
        supp=[i for i in range(len(G)) if co[off+i]]
        result-=sum(high(G[i][k])*co[off+i]*co[off+k] for i in supp for k in supp)
    return result*M//1
def joint16(t,n,db,book):
    cost=[]
    certs=db.pop(t)
    for i,var in enumerate(J.choices(t)):
        if n==24 and t=='E7' and var[1]>=Q(1,2):continue
        goal=value(t,var,certs[str(i)] if n==24 else certs[i])
        book.put('variant',block=t,index=i,box=var[1:],energy=goal)
        cost.append(goal)
    assert len(certs)==len(cost)
    return min(cost)
def cases16(A,P,n,cost):
    assert A[0]=='D16' and A[-1]=='a1' and P[-1]==0
    assert P[0]>=587880000 and sum(P[1:])>=300000000
    t='F4' if 'F4' in A else A[1]
    assert cost+sum(P[1:])-P[A.index(t)]>=M
    assert vector(16,2,7,9)==tuple([Q(1,4)]*7+[Q(1,8)]*2+[0]*7)
    assert vector(16,2,1,0)==tuple([Q(1,2)]+[0]*15)
    assert L(Q(1,5))>Q('.05572')
    assert Q('.24')+Q('.415')**2+2*Q('.585')**2>1
    assert Q('.415')**2+Q('.58788')+Q('.24')>1
    cap=M-sum(P[1:])
    assert cap-55720000<688850000
    b=lambda: block(A,P,mode='axis' if n==24 else 'end')
    yield spec(spin(b()),cap)
    u=strong(b())
    yield spec(cut(u,[single(3)],lambda v:v[3]>=u.H),cap-55720000)
    if n==24 and t=='E7':
        u=strong(block(A,P,1))
        yield spec(cut(u,rule=lambda v:v[3]*(1+v[1])>=u.H),M-619910000)
def omit(t):
    r=int(t[1:])
    if t.lower().startswith('d'):
        return [single(i,3,6 if t=='D8' else 0) for i in range(r-2,r)]
    return {'F4':[single(0,3,6),single(3,3,6)],'X8':[single(0)],'B6':[single(5)],'E7':[single(0,3,6)]}[t]
def alter(A,P,i,gone=None,goal=None):
    b=block(A,P,i)
    if A[i]=='X8':cut(b,[single(6,3,6)])
    return spec(cut(b,omit(A[i]) if gone is None else gone),goal if goal else M-sum(P)+P[i])
def displacement(t,k,j,h):
    D,G,*_=N.gram(t.upper())
    return 4*h/(D[k]*G[k][j])
def link(A,P):
    t,u=A[:2]
    def together(i,k,j,m,l,h):
        cost=displacement(t,k,j,m)+displacement(A[i],l[0],l[1],h)
        assert 0<cost<1 and L(cost)*M+sum(P)-P[0]-P[i]>=M
    if t=='D8':
        yield alter(A,P,0)
        if u=='D8':
            a,c=[displacement(t,7,j,Q(1,4)) for j in (2,7)]
            assert a==Q(2,3) and c==Q(1,4) and P[0]==P[1]
            assert 2*(1-high(1-a-c))**2/(a+3*c)+Q(sum(P[2:]),M)>1
        elif 'F4' in A:
            i=A.index('F4')
            yield alter(A,P,i)
            if 'a1' in A:together(i,7,2,Q(1,4),(0,0),Q(1,4))
            else:assert 'a1' not in A  # forced C_F would make the exterior singleton exceptional
        else:
            assert u=='X8'
            yield alter(A,P,1)
            together(1,7,5,Q(1,4),(0,7),1)
    elif t=='X8':
        yield alter(A,P,0)
        assert u=='X8'
        if A[2]=='X8':
            assert len(set(P))==1 and displacement(t,0,5,1)==Q(3,4)
        elif A[2]=='a8':
            b,w,c=alter(A,P,2,[])
            yield cut(b,rule=lambda v:v[1] or 4*v[3]>=b.H),w,c
        else:
            assert A[2:]==['E7','a1']
            yield alter(A,P,2)
            together(2,0,1,1,(0,3),Q(1,4))
    elif t in ('d10','d11'):
        yield alter(A,P,0)
        h=Q(int(t[1:])-8,8)
        if u=='D8':
            assert A==['d10','D8','B6'] and h/2<Q(1,4)
            yield alter(A,P,2)
        else:
            assert u=='X8'
            yield alter(A,P,1)
            if t=='d10':together(1,9,5,h,(0,7),1)
            else:assert Q(1,4)<h<Q(1,2)
    elif t=='D15':
        if u=='D8':
            yield alter(A,P,1)
            b,w,c=alter(A,P,0,[])
            yield cut(b,rule=lambda v:v[1] or v[3]>=b.H),w,c
        else:
            assert u=='d9' and len(A)==2 and Q(1,2)<Q(9,16)<(3+root(5))/8
            for x in [None]+N.options(t):
                b=N.short9(make(A,P,0),u)
                if not x:cut(b,rule=lambda v:10*v[3]>=9*b.H)
                N.normal(b,[N.ninecost(u,v) for v in x] if x else J2(2,3))
                yield cut(b,[single(10)]),True,M-P[1]
    elif t in ('D17','D18','D19'):
        assert u=='F4'
        yield alter(A,P,1)
        if t=='D18':
            yield alter(A,P,0,[single(i,3,6) for i in (16,17)])
            assert Q(1,4)<Q(3,8)<Q(1,2) and 0<high(Q(3,8))-Q(1,4)<Q(1,2)
        else:
            yield alter(A,P,0)
            assert Q(1,4)<Q(int(t[1:])-8,32)<Q(1,2)
    else:raise AssertionError(A)
def run():
    for n,tag in [(25,'last16'),(24,'link24')]:
        book=Ledger(tag);db=load(tag);costs={}
        for z,k,A,P in rows('joint'+str(n),tag):
            trees=db.pop(k)
            if A[0]=='D16':
                specs=[]
                if n==24 and A[1]=='F4':specs.append(alter(A,P,1))
                if 'H3' in A:assert n==24 and A[1]=='F4'
                else:
                    s='F4' if 'F4' in A else A[1]
                    if s not in costs:costs[s]=joint16(s,n,db,book)
                    specs+=list(cases16(A,P,n,costs[s]))
            else:
                assert n==24
                specs=list(link(A,P))
            book.check(k,trees,specs)
        assert not db
        print(costs)
        book.finish()
if __name__=='__main__':run()
