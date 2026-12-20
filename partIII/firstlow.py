"""Dimension-free local lower bounds, and entry lists in ranks 22 and 23."""
from start26 import *
def jobsraw(ds,n):
 for F,P,z in jobs30(ds,n):
    P=[max(y,80000000)if s=='i2'else y for s,y in zip(F,P)]
    if z=='low':
        for label,y in [('D8',371570000),('A8',338200000)]:
            if label not in F:continue
            if 'E8'in F and (F.count('E8')!=1 or sum(P)-P[F.index(label)]-P[F.index('E8')]+600000000<M):continue
            P=[max(u,y)if k==label else u for u,k in zip(P,F)]
    if sum(P)<M:yield F,P,z
def stageraw(ds,n):
    for F,P,z in jobsraw(ds,n):
        if z=='low':
            if 'E8'in F:
                if set(F)&{'H3','H4'}:continue
                if F.count('E8')==1 and all(testE(F,P,a,a+1)for a in range(100) if sum(P)+a*a*100000<M):continue
            else:
                assert 'a9'in F or 'd9'in F
                j=J2(9,20)if 'a9'in F else J2(1,2)
                P=[max(p,be(s,j)) for s,p in zip(F,P)]
        if sum(P)<M:yield F,P,z
def nextraw(ds,n):
    for F,P,z in stageraw(ds,n):
        P=increase(F,P)
        if P:yield F,P,z
from axis24 import *
from tower import Block
@lru_cache(None)
def exterior(d):
    return [(q,z,q,1) for q,z in [(6,6),(8,8),(9,10),(10,11),(11,12),(12,12),(12,13),(13,16),(16,20),(20,24)] if q>=d]+[(q,min(q+3,24),d,2)for q in range(d*2,24,3)]
@lru_cache(None)
def single(s,status,d0,l):
    a,C,k,d,H,G,rec=angular(s)
    r=len(a)
    I=floors(s,status,False)
    cap=J2(1,2)
    common=[min(y,cap)for y in I]
    records=[]
    for q,z,h,cnt in [(0,0,0,0)]+exterior(d0):
        if q>=18:continue
        for m,u,L,R,T in rec:
            if q and cnt==1 and u<H:continue
            x=max(m-H+H*q//24,H*h//24 if q else H//2 if status else 0)
            y=u-H+(H*z+23)//24
            if status==2:
                # A wall of h <= 1/2 must couple to the strict exception.
                if 2*y<=H and z<l:continue
                x=max(x,(H*l//24 if z>=l else H//2))
            if y<max(1,x)or 2*x>=u:continue
            if not q and status==2 and 2*y<=H:continue
            if not q and m<=H<u and len(T)==1 and any((T[0][1],T[0][2])==wt(a[T[0][0]])[l] and a[T[0][0]]*d[T[0][0]]*v==4*k for l,v in ((3,1),(4,2),(6,3))):continue
            D={}
            for i in range(r):
                if 2*x*d[i]>=R[i]:continue
                # x/b^2, h/m>=h/(1+h-q) and m>=h+1-q.
                t=max(J2(x*d[i],R[i]),J2(x,x+H-H*q//24))
                if t<common[i]:D[i]=t
            if not D:continue
            Y=[]
            for i in range(r):
                if y*d[i]<L[i]:v=J2(x*d[i],R[i])
                elif x*d[i]>R[i]:
                    v=min(J2(L[i],y*d[i]),M-down(y,H)-1+down(L[i],H*d[i]))
                else:
                    v=I[i]
                    if x*d[i]<R[i]:v=min(v,J2(x*d[i],R[i]))
                    if y*d[i]>L[i]:v=min(v,J2(L[i],y*d[i]),M-down(y,H)-1+down(L[i],H*d[i]))
                Y.append(max(0,v))
            records.append((D,Y))
    return common,records
def directions(s,status,d,l,limit):
    C,W=single(s,status,d,l)
    G=angular(s)[5]
    Y=[0]*len(C)
    while True:
        Z0=C.copy()
        for D,V in W:
            if combine24(G,list(map(max,V,Y)))>=limit:continue
            for i,t in D.items():Z0[i]=min(Z0[i],max(t,V[i]))
        if Z0==Y:return Y
        assert all(x>=y for x,y in zip(Z0,Y))
        Y=Z0

def generic(s,status,d,l,limit):
    assert status in (0,1,2) and 6<=d<=12
    if status==2:assert d<=l<=12
    else:assert l==0
    t,r=s[0],int(s[1:])
    Y=directions(s,status,d,l,limit)
    class General(Block):pass
    L=[(a,b) for a,b,_,_ in exterior(d)]
    # Single exterior projections have 24q=6,8 or 24q>=9.
    General.ranges=sorted(set(L))
    General.exception=status==2
    b=General(t if t!='X'else 'E',r)
    if status:b.normal=list(map(max,b.normal,Y))
    else:b.Y=list(map(max,b.Y,Y))
    def keep(v):
        S,m,x,y,B,f=v
        if not m:return (status!=2 or 2*y>b.H)
        q=b.out[id(f)]
        if status==2 and 24*y<l*b.H:return False
        U=max(z for a,z in L if a==q)
        if status==2 and 2*y<=b.H and U<l:return False
        if t=='X' and S==((6,3),)and q==6 and 4*y==b.H:return False
        return True
    b.V=list(filter(keep,b.V))
    return b
def minouter(s):
    r=int(s[1:])
    return 12*r//(r+1) if s[0].upper()=='A' else 12
def labels(F,D):
    low=[s for s in F if s[0].islower()]
    assert len(low)<=1
    U=low[0] if low else None
    for i,s in enumerate(F):
        if s in F[:i] or not suitable(s) or s=='E8':continue
        st=2 if U and U!=s else int(s in D)
        d=min(minouter(t)for j,t in enumerate(F)if i!=j)
        l=minouter(U) if st==2 else 0
        yield i,(s.upper(),st,d,l)
def tags(ds):return {t+str(r)for r,t,u,v in set30(ds)if u<v}
def applytable(ds,out,data,used):
    D=tags(ds)
    TT=Counter()
    oldcount=Counter()
    left=[]
    for F,P,z in out:
        oldcount[z]+=1
        U=list(P)
        for i,k in labels(F,D):
            tag=':'.join(map(str,k))
            used.add(tag)
            p=data.get(tag)
            if p is None:continue
            for j,t in enumerate(F):
                if t==F[i]:U[j]=max(U[j],p[0])
        if sum(U)>=M:continue
        TT[z]+=1
        left.append((F,U,z))
    return oldcount,TT,left

def check_costs(data):
    cells=0
    for name,(value,cert)in data.items():
        s,u,d,l=name.split(':')
        st=int(u)
        assert 0<value<=M and type(value)==int
        b=generic(s,st,int(d),int(l),value)
        assert b.check(bool(st),value,cert),name
        cells+=b.cells
    print('universal bounds',len(data),'trees',cells,'nodes',flush=True)
def entries(ds,data,n,used,write):
    from crosscheck import choices
    cost=set30(ds)
    A=residue(n,cost)
    assert A==sorted(choices(n,cost))
    print(n,'raw',len(A),flush=True)
    print('initial',Counter(z for F,P,z in jobs30(ds,n)))
    print('small',Counter(z for F,P,z in jobsraw(ds,n)))
    print('short',Counter(z for F,P,z in stageraw(ds,n)))
    old,mid,left=applytable(ds,nextraw(ds,n),data,used)
    print('components',old)
    print('table',mid,flush=True)
    tail=Counter()
    lines=['branch\tforest\tprices_1e9']
    seen=set()
    for F,P,z in left:
        if 'a1'in F and rootcase(z,F,P):continue
        key=(z,tuple(F))
        assert key not in seen and sum(P)<M
        seen.add(key)
        tail[z]+=1
        lines.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
    path=base/f'first{n}.tsv'
    if write:path.write_text('\n'.join(lines)+'\n')
    assert lines==path.read_text().splitlines()
    print('after exception A1',tail,'remaining',len(seen),flush=True)
def verifyfirst(write=False):
    data=json.loads((base/'firstlow.json').read_bytes())
    check_costs(data)
    ds=table()
    assert 4*J2(1,3)**2>3*134690000*M and 2*J2(1,3)**2>1707107000*118350000
    assert 2*J2(4,9)**2>1800000000*154000000
    assert (M-down(1,2)-1)**2>85786000*M
    used=set()
    for n in [23,22]:entries(ds,data,n,used,write)
    assert set(data)<=used
if __name__=='__main__':verifyfirst()
