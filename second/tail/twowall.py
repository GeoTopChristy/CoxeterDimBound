"""Pairs of walls on one D block, ranks 12,16,17,20."""
from base import *
# Table of numerical certificates, including which directions are deleted.
TABLE={
 (12,2):(1,1,1,646790000,[(1,11,83012),(3,5,45187)]),
 (12,1):(1,1,Q(1,2),477590000,[(3,5,104482)]),
 (16,4):(2,1,1,688850000,[(1,9,83535),(2,15,37435),(7,9,4991)]),
 (16,2):(2,1,Q(1,2),619910000,[(1,0,30316),(7,9,105053)]),
 (17,3):(1,Q(3,2),1,657150000,[(1,16,42992),(8,10,84099)]),
 (17,6):(1,Q(3,2),2,727160000,[(3,11,85694),(4,16,25394),(8,10,14897)]),
 (20,4):(3,1,1,867320000,[(5,0,764),(0,13,6206),(4,19,126646)])}
def vector(r,j,i,k):
    d,s,t,_,_=TABLE[r,j]
    equations=[]
    if i:equations.append((j,t))
    if k:equations.append((r,2*s))
    return solve(r,equations,[x for x in (i,k) if x])
def verify_bounds():
    # Use rational weights h/(sqrt2 * 100000), handling the sqrt2 in the linear part.
    for (r,j),(d,s,t,target,rows0) in TABLE.items():
        assert d*s*s==Q(r,4)-2
        basis=[]
        value=0
        for i,k,h in rows0:
            v=vector(r,j,i,k)
            x=Q(h,100000)
            n=d*dots(v,v)
            assert x>0 and 0<n<1
            value+=root(2)*x*(1-high(1-n))-d*x*x*n/(2*d)
            for y,u in basis:value-=d*x*y*dots(u,v)
            basis.append((x,v))
        assert value*M>=target
    a,c,z,_=build('E',8)
    assert c[0][0]==8*z and set(a)=={1}
    def metric(v,u):
        x,i=v;y,j=u
        return dots(x,y)+(Q(4*c[i-1][j-1]*z,c[0][i-1]*c[0][j-1]) if i*j else 0)
    test=[(3,0,8,388834),(1,16,0,212865),(8,10,0,521764),(0,0,6,355600)]
    proof=[(Q(h,10**6),(vector(17,3,i,j) if i or j else [0]*17,e)) for i,j,e,h in test]
    assert weighted(proof,metric)>=1043820000
    x,y=Q('.9'),Q('.98')
    assert root(3*x*x-Q(3,2))-x/2>Q(1,2)
    assert high(3*y*y-Q(3,2))-y/2<root(Q(1,2))<high(Q(1,2))<root(Q(3,2))-Q(1,2)
    assert high(Q(3,2))-Q(1,2)<Q('.8') and L(2-1/y**2)>Q('.69')**2
def specifications(n,A,P):
    r=int(A[0][1:])
    cap=M-sum(P[1:])
    special=A.count('D12')==2
    if special:
        assert A==['D12','D12']+['A1']*(n-24) and P[0]==P[1]
        cap=(M if n==24 else 920000000)//2
        assert cap*2+sum(P[2:])>=M
    def prime():
        return block(A,P,mode='end') if n==25 else block(A,P,limit=cap)
    result=[spec(spin(prime()),cap)]
    b=prime()
    extra=n==25 and r==17 and 'a1' not in A
    if extra:
        assert A[1:] in (['D8'],['X8'])
        c=TABLE[17,3][3]
        w=strong(block(A,[c,P[1]],1,'end'))
        cut(w,[single(0)] if A[1]=='X8' else [],lambda v:v[3]>=w.H or v[-1].z>=12)
        result.append(spec(w,M-c))
    omit=[]
    patterns0=patterns(tuple(s.upper() for s in A[1:]))
    for (rank,j),(d,s,t,target,_) in TABLE.items():
        if r!=rank:continue
        if n==25 and r==17:
            if (j==3)!=extra:continue
        elif target<cap:continue
        # Recover q from deletion equation, and check all exterior multisets
        # represented by this lower bin actually have the required q.
        for label in (3,4):
            q=12*((label-2)*d*t*t-(label-2)*j+2)
            if q not in (0,6,12):continue
            if q and not all(z==q for z,_ in patterns0.get(q,())):continue
            omit.append(single(j-1,label,int(q)))
    cut(b,omit)
    if r==20 and (n!=25 or A==['D20','A4','a1']):
        for v in b.V:
            if (v[0],v[-1].q)==single(0,7):
                assert v[3]<=b.H
                v[4][1]=max(v[4][1],690000000)
    result.append(spec(b,cap))
    return result
def run():
    verify_bounds()
    for n,previous,current in [(25,'pair25','joint25'),(24,'axis24','joint24'),(23,'together23','twins23'),(22,'together22','twins22')]:
        data=load(current)
        book=Ledger(current)
        for scenario,key,A,P in rows(previous,current):
            assert scenario=='all' and A[0] in ('D12','D16','D17','D20')
            book.check(key,data.pop(key),specifications(n,A,P))
        assert all(v is None for v in data.values())
        assert set(data)<={line.split()[1] for line in table(current)}
        book.finish()
if __name__=='__main__':run()
