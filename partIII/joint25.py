"""Two walls in one D component at a finite maximum, dimension 25."""
from pair25 import *
from fan import low

def past():
 for row in (base/'pair25.tsv').read_text().splitlines()[1:]:
    z,f,p=row.split()
    assert z=='all'
    yield f.split('+'),list(map(int,p.split(',')))

# n,j -> delta, a_spin/sqrt(delta), a_j/sqrt(delta), floor, weights.
# T_n . W = 2 a_spin, T_j . W = a_j (after normalizing the second wall).
sets={
 (12,2):(1,1,1,646790000,[(1,11,83012),(3,5,45187)]),
 (12,1):(1,1,Q(1,2),477590000,[(3,5,104482)]),
 (16,4):(2,1,1,688850000,[(1,9,83535),(2,15,37435),(7,9,4991)]),
 (16,2):(2,1,Q(1,2),619910000,[(1,0,30316),(7,9,105053)]),
 (17,3):(1,Q(3,2),1,657150000,[(1,16,42992),(8,10,84099)]),
 (17,6):(1,Q(3,2),2,727160000,[(3,11,85694),(4,16,25394),(8,10,14897)]),
 (20,4):(3,1,1,867320000,[(5,0,764),(0,13,6206),(4,19,126646)])
}
def normvec(n,j,i,k):
    d,s,t,_,_=sets[n,j]
    assert d*s*s==Q(n,4)-2
    def T(u):
        return [int(l<=u)-int(u==n-1 and l==n) for l in range(1,n+1)]
    def dot(a,b):return sum(x*y for x,y in zip(a,b))
    u,v=T(i),T(k)
    a,b=dot(T(n),u),dot(T(n),v)
    c,e=dot(T(j),u),dot(T(j),v)
    if i*k:
        x,y=Q(2*s*e-t*b,a*e-b*c),Q(a*t-2*s*c,a*e-b*c)
    elif i:x,y=Q(t,c),0
    else:x,y=0,Q(2*s,b)
    w=[x*o+y*p for o,p in zip(u,v)]
    assert (not k or dot(T(n),w)==2*s) and (not i or dot(T(j),w)==t)
    return w

def bound(n,j):
    d,s,t,cap,rows=sets[n,j]
    S=[0]*n
    z=0
    for i,k,h in rows:
        w=normvec(n,j,i,k)
        a=d*sum(x*x for x in w)
        assert 0<a<1 and h>0
        z+=Q(h,100000)*(1-high(1-a))
        S=[x+Q(h,100000)*y for x,y in zip(S,w)]
    val=(low(2)*z-Q(d,2)*sum(x*x for x in S))*M//1
    assert val>=cap,(n,j,val)
    return val

def extraX():
    A,C,k,_=build('E',8)
    assert k==1 and all(a==1 for a in A) and C[0][0]==8
    def dot(u,v):return Q(4*C[u-1][v-1],C[0][u-1]*C[0][v-1])if u*v else 0
    S=[0]*17
    R={};z=0
    for i,k,e,h in [(3,0,8,388834),(1,16,0,212865),(8,10,0,521764),(0,0,6,355600)]:
        w=normvec(17,3,i,k)if i or k else [0]*17
        a=sum(x*x for x in w)+dot(e,e)
        assert 0<a<1
        z+=Q(2*h,10**6)*(1-high(1-a))
        S=[x+Q(h,10**6)*y for x,y in zip(S,w)]
        if e:R[e]=Q(h,10**6)
    val=(z-sum(x*x for x in S)-sum(R[u]*R[v]*dot(u,v) for u in R for v in R))*M//1
    assert val>=1043820000
    return val

def check20():
    # Pure single label at node 1, beta>=cos(pi/7)>.9.
    # Pairing with the spin wall is sqrt(3 beta^2-3/2)-beta/2.
    def lo(a):return low(3*a*a-Q(3,2))-a/2
    def hi(a):return high(3*a*a-Q(3,2))-a/2
    assert lo(Q(9,10))>Q(1,2) and hi(Q(98,100))<low(Q(1,2))
    assert lo(1)>high(Q(1,2)) and hi(1)<Q(4,5)
    t=2-1/Q(98,100)**2
    assert js(t)>690000000
    jointbound()  # rational check for label 7

def cases(F,P):
    n=int(F[0][1:])
    cap=M-sum(P[1:])
    if F[1]=='D12':
        assert F==['D12','D12','A1'] and P[0]==P[1] and P[2]+920000000>=M
        cap=460000000
    def make():return choose27(F,P,0)
    def std(b):return b,b.exception,cap
    yield std(nos(make()))
    b=make()
    elim={}
    if n==12:
        elim={ (2,3,12):2,(2,4,0):2,(1,4,6):1 }
    if n==16:
        elim={ (4,3,0):4,(2,3,6):2 }
    if n==17:
        if 'a1'in F:elim={(6,3,0):6}
        else:
            assert F[1:] in [['D8'],['X8']]
            a=super17(choose27(F,[sets[n,3][3],P[1]],1))
            if F[1]=='X8':remove(a,[((0,3),)])
            yield a,True,M-sets[n,3][3]
            elim={(3,3,0):3}
    if n==20:
        elim={(4,3,12):4,(4,4,0):4}
    def keep(v):
        s,m,x,y,Y,g=v
        if len(s)!=1:return True
        i,l=s[0]
        q=b.out[id(g)]
        assert bool(m)==bool(q)
        j=elim.get((i+1,l,q))
        if not j:return True
        if q and dict(b.ranges)[q]!=q:
            assert F==['D20','A3','A1','a1'] and q==12 and dict(b.ranges)[q]==13
        assert (n,j)==(17,3) or sets[n,j][3]>=cap,(F,s,q)
        assert Q(j*(1 if l==3 else 2)-2,1)+Q(q,12)==(1 if l==3 else 2)*sets[n,j][0]*sets[n,j][2]**2
        return False
    b.V=[v for v in b.V if keep(v)]
    if F==['D20','A4','a1']:
        for v in b.V:
            if not v[1]and v[0]==((0,7),):
                assert v[3]<=b.H
                v[4][1]=max(v[4][1],690000000)
    yield std(b)

def checkjoint(propose=None):
 print('two-wall bounds / 1e9', {k:bound(*k)for k in sets})
 print('D17 X8 / 1e9',extraX())
 check20()
 src=base/'joint25.json'
 data={}if propose else json.loads(src.read_text())
 left=(base/'pair25.tsv').read_text().splitlines()[:1]
 seen=set();nt=nodes=0;cnt=Counter()
 for F,P in past():
    f='+'.join(F)
    if F[0]not in ('D12','D16','D17','D20') or (F[0]=='D16'and 'a1'in F and M-sum(P[1:])>619910000):
        left.append('all\t'+f+'\t'+','.join(map(str,P)))
        continue
    assert f not in seen
    seen.add(f)
    if propose:data[f]=[]
    n=0
    for b,flag,cap in cases(F,P):
        if propose:data[f].append([])
        assert b.check(flag,cap,data[f][n],propose),(f,n)
        nodes+=b.cells;nt+=1;n+=1
    assert len(data[f])==n
    cnt[F[0]]+=1
 dst=base/'joint25.tsv'
 if propose:
    src.write_text(json.dumps(data,separators=(',',':')))
    dst.write_text('\n'.join(left)+'\n')
 assert dst.read_text().splitlines()==left
 assert set(data)==seen and len(left)+len(seen)==83
 print('removed',len(seen),cnt)
 print('trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':checkjoint()
