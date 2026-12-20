"""Second check of the B,D product cusp cases including B+F4."""
from cuspmetric import *
def cases(n):
    if n<=23:return rows('short'+str(n))
    return [F for F in rows('open'+str(n)) if len(F)>1 and not any(t[0]=='E' for t in F)]
def one(t,k,s,S,p,q,rest):
    m,D,T,_=metric(t)
    cap=finite(S)
    out=[gap(p*x-S,q*x-s,s,ideal(q,m[j]))for j,x in enumerate(D[k])]
    for j in T:out[j]=min(out[j],cap)
    return certify(t,p,out,rest)
def box(t,k,s,S,p,q,rest,depth=0):
    q=min(q,(Q(finite(S),M)-rest)/V[t])
    if q<p or one(t,k,s,S,p,q,rest):return
    if s>=Q('.99') and S<=Q('1.016') and q<=Q('1.016') and t=='B19' and k==0 and rest==Q(1,3):
        yield s,S,p,q
        return
    assert depth<24,(t,k,s,S,p,q,rest)
    if q-p>S-s:
        mid=(p+q)/2
        yield from box(t,k,s,S,p,mid,rest,depth+1)
        yield from box(t,k,s,S,mid,q,rest,depth+1)
    else:
        mid=(s+S)/2
        yield from box(t,k,s,mid,p,q,rest,depth+1)
        yield from box(t,k,mid,S,p,q,rest,depth+1)
def b19():
    # G2. At wall 0 loss >=1. At 2 loss is 1/3 or >=2/3 when nonzero.
    m,D,p,*_=metric('G2')
    assert [m[j]*D[0][j]for j in (1,2)]==[4,4]
    assert all(m[j]*D[2][j]==Q(4,3)for j in (0,1))
    assert Q(8,9)<Q('.99') and (6-2*hi(Q(5)))*2/3>Q('1.016')
    Y=Q('1.016')
    assert Q(finite(Y),M)<V['B19']+Q('1.55')*V['G2']
    for j in p:
        assert two('B19',1,Y,0,'G2',1,Q('1.55'),j,Q('.99'),Y,Q('.99'))
def high(t,k,F):
    remaining=[]
    for u in sorted(set(F[1:])):
        rest=variance(F)-V[t]-V[u]
        lim=(C-rest-V[t])/V[u]
        m,D,P,reps=metric(u)
        found=[]
        for j in reps:
            for l,h in ratios(m[j],Q(1,2),lim/2):
                if one(u,j,2,2,2*l,2*h,rest+V[t]):continue
                ST['joint']+=1
                if not two(t,1,1,k,u,2*l,2*h,j,2,2,2,rest,300):
                    found.append((j,l,h))
        if not found:return []
        remaining.append((u,found))
    return remaining
def run():
    assert finite(Q('.84'))<down(Q('2.84')) and 8<Q('2.84')**2
    assert (C-Q('2.84'))<1 and Q('2.84')+Q('.68')>3
    assert Q(3,4)*(6-2*lo(Q(5)))<Q('1.49')
    assert Q('1.49')>Q(4,3) and Q('1.49')*3>4
    l,h=6-2*hi(Q(5)),6-2*lo(Q(5))
    assert Q('1.49')<l<=h<Q('1.53')
    for n in [24,25,26,23,22]:
        plans=cases(n)
        assert len(plans)=={22:48,23:23,24:11,25:8,26:0}[n]
        visits=Counter()
        tail=[]
        for F in plans:
            t=F[0];v=variance(F);rest=v-V[t]
            m,D,X,reps=metric(t)
            assert t[0]in 'BD' and int(t[1:])>=7 and V[t]>=1
            assert sum(int(s[1:])for s in F)==n-1 and v>=Q('2.84')
            for u in F:
                mm,EE,Y,_=metric(u)
                assert set(mm)<={1,2,3,4,8,9}
                # Default points have no isolated retained root except A1.
                for y in Y:
                    assert all(mm[j]*EE[y][j]>=Q(4,3)for j in range(len(mm)) if j!=y) if u!='A1' else mm==[1,1]
            assert all(m[j]*D[k][j]>=2 for k in X for j in range(len(m))if j!=k)
            for k in reps:
                s=1 if n>=24 else Q('.84')
                if n>=24:assert v>3
                visits['centers']+=1
                low=list(box(t,k,s,Q('1.49'),1,2,rest))
                if low:
                    assert k==0 and F==('B19','G2')
                    visits['G2']+=1
                    b19()
                if 'A1'in F:
                    assert not list(box(t,k,Q(3,2),Q(3,2),1,2,rest+Q(1,4)))
                for a,b in [(l,h),(Q(2),Q(2))]:
                    for x,y in ratios(m[k],1/b,min(Q(2),(C-rest)/V[t])/a):
                        if one(t,k,a,b,max(1,x*a),min(Q(2),y*b),rest):continue
                        assert a==b==2 and 2*x==2*y==1,(F,k,a,b,x,y)
                        visits['move second']+=1
                        rem=high(t,k,F)
                        if rem:tail.append((F,k,rem))
        if n!=22:assert not tail,tail
        else:
            assert tail==[(('B20','A1'),0,[('A1',[(0,Q(1,2),Q(1,2))])])],tail
            m,D,_,_=metric('B20')
            assert m[2]==m[16]==4 and m[20]==2
            assert D[0][2]+1==2 and D[2][20]+1==10
            assert D[20][16]==2 and D[2][16]+1==8
        print(n,len(plans),sorted(visits.items()),'special final midpoint',len(tail),flush=True)
    print('total',sorted(ST.items()))
if __name__=='__main__':run()
