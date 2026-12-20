"""Conditional displacement inequalities in a product of affine factors."""
from pressure import V,v,without,groups,base
from central import Q,radical,info,diagram,length,lru_cache,spectrum
from collections import Counter
if not __debug__:raise RuntimeError("Keep assertions enabled.")
F=10**7
def up(z):return -int((-z*F)//1)
def down(z):return int(z*F//1)
@lru_cache(None)
def data(t):
    a=t[0];r=int(t[1:])
    _,m,c=diagram(a,r)
    if a=='A':grid=list(range(r+1))
    elif a=='B':grid=[0,1,r]
    elif a=='D':grid=[0,1,r-1,r]
    elif t=='E6':grid=[2,4,6]
    elif t=='E7':grid=[4,7]
    elif t=='E8':grid=[3,8]
    else:grid=[0,r]
    L=[[length(a,r,c,i,j)for j in range(r+1)]for i in range(r+1)]
    reps=[0]if a in 'AD' else [0,r]if a=='B' else grid[:1] if a in 'C' or t in ('E6','E7')else grid
    return m,L,grid,reps
def proof(A,B,L,rest=0,steps=65):
    # A and B already scaled (floor distances), L flattened (ceil upper bounds)
    # Search with floats; positive certificate rechecked by integers.
    m=len(A);n=len(B)
    assert m*n==len(L)
    def check(w):
        p=[0]*m;q=[0]*n
        for i,u in w.items():
            assert u>=0
            p[i//n]+=u;q[i%n]+=u
        s=sum(p)
        def cost(M,x):
            return sum(a*b*M[i][j]for i,a in enumerate(x) if a for j,b in enumerate(x[:i])if b)
        return s>0 and cost(A,p)+cost(B,q)+rest*s*s>=s*sum(u*L[i]for i,u in w.items())
    start=L.index(min(L))
    if L[start]<=rest:return True
    def row(i):
        k,l=divmod(i,n)
        return [x+y for x in A[k]for y in B[l]]
    w={start:1.}
    R={start:row(start)}
    g=[x-y for x,y in zip(R[start],L)]
    for it in range(steps):
        if it==0 or it%3==2:
            val=2*rest+sum(c*(g[i]-L[i])for i,c in w.items())
            if val>=-1.e-3 and check({i:round(c*10**9)for i,c in w.items()}):return True
        a=g.index(max(g))
        b=min(w,key=g.__getitem__)
        diff=g[a]-g[b]
        if diff<.0001:return check({i:round(c*10**9)for i,c in w.items()})
        if it%3==2 and val+2*diff<-.01:return False
        if a not in R:R[a]=row(a)
        u=min(w[b],diff/(2*R[a][b]))
        if u==w[b]:del w[b]
        else:w[b]-=u
        w[a]=w.get(a,0.)+u
        g=[x+u*(p-q)for x,p,q in zip(g,R[a],R[b])]
    return check({i:round(c*10**9)for i,c in w.items()})
@lru_cache(None)
def mat(t,H):
    return [[down(x*H)for x in row]for row in data(t)[1]]
@lru_cache(None)
def cap(s): # f of sqrt(s)
    if s>=2:return 36570000
    return min(36570000,up(4*radical(s)[1]-s))
@lru_cache(None)
def moved(H,a,b,skip=False):
    # displacement squared / H in [a,b], upper H
    m,D=info(8)
    h=radical(H)[1]
    C=[]
    for i,x in enumerate(D[3]):
        l=a+x-1;r=b+x-1
        c=cap(H*max(r,-l))
        ideal=min(28290000,up(4*h/m[i]))
        if l<=0<=r and not(skip and x==0):c=max(c,ideal)
        elif r>0:c=max(c,min(ideal,up(2*h*r)))
        C.append(c)
    return C
def intervals(s,y,z):
    # y <= H_i/H <= z, squared mark s. all cos^2 labels and continuous contact
    for n,x,X in spectrum():
        l=max(y,s*x*x);r=min(z,s*X*X)
        if l<=r:yield l,r
    l=max(y,Q('.939')**2*s)
    while l<=z:
        u=min(z,l+Q(1,50))
        yield l,u
        if u>=z:break
        l=u
def preliminary(t,k,a,b,g,r,M,B,rest):
    # E8 H in [a,b], remaining coordinate H_i/H in [g,r]
    m,D,Z,_=data(t)
    hmin=max(1,a*g)
    if rest+V[t][0]*hmin>=M:return True
    C=[];C0=moved(b,0,0)
    for j,x in enumerate(D[k]):
        row=moved(b,x*g,x*r)
        if j in Z:row=list(map(min,row,C0))
        C+=row
    return proof(mat(t,hmin),mat('E8',a),C,down(rest))
def prob(t,Z):
    r=int(t[1:])
    if t[0]=='B':
        return {0:Q(r,4*(r-1)),1:Q(r,4*(r-1)),r:Q(r-2,2*(r-1))}
    return {j:Q(1,len(Z)) for j in Z}
def options(t,k,a,b,g,r,M,B,rest,skip):
    from itertools import combinations
    m,D,Z,_=data(t)
    hmin=max(1,a*g);Vmin=rest+V[t][0]*hmin
    C0=moved(b,0,0)
    weights=prob(t,Z)
    for f in range(1,len(Z)+1):
        for X in combinations(Z,f):
            if k not in X or any(not list(intervals(m[p],g,r))for p in X):continue
            if any(D[p][q]*r<2 or 2<D[p][q]*g<=D[p][q]*r<3 or (skip and D[p][q]==2 and r< Q(3,2))
                  for p,q in combinations(X,2)):continue
            mass=sum(weights[p]for p in X)
            U=max(B,B+(Vmin-B)/mass)
            if U>=M:continue
            C=[]
            for j in range(len(D)):
                low=[moved(b,D[p][j]*g,D[p][j]*r,skip and D[p][j]==1)for p in X]
                row=[min(v)for v in zip(*low)]
                if j in Z:row=[min(y,z+(up(B-U)if j not in X else 0))for y,z in zip(row,C0)]
                C+=row
            if not proof(mat(t,hmin),mat('E8',a),C,down(rest)):
                yield X
def cases():
    G={i:group for group in groups()for i in [group[0]]}
    for n in (22,23):
        for row in (base/('pressure%d.tsv'%n)).read_text().splitlines()[1:]:
            l,stage,tags=row.split()
            if stage=='oneE8':
                yield n,without(l.split('+'),'E8'),[G[i]for i in tags.split(',')]

def stage(l,t,record):
    tag,a,b,M,B=record
    rest=v(l)-V[t][0]
    top=(M-rest)/V[t][0]
    m,D,grid,reps=data(t)
    out=set()
    for k in reps:
        for g,r in intervals(m[k],1/b,top/a):
            if preliminary(t,k,a,b,g,r,M,B,rest):continue
            if b==2:
                out.add((k,False,(),None));continue
            tests=[(g,r,True)]
            if g<=1<=r:tests.append((Q(1),Q(1),False))
            for x,y,skip in tests:
                if skip and x==y==1:continue
                for X in options(t,k,a,b,x,y,M,B,rest,skip):
                    out.add((k,skip,X, y<1))
    return out
def withY(t,k):
 m,D,Z,_=data(t);r=len(m)-1
 w,E=info(8)
 C=[];C0=moved(1,0,0)
 for j in range(r+1):
  row=moved(1,D[0][j],D[0][j])
  if j in Z:row=list(map(min,row,C0))
  if k:
   R=2 if k==8 else 1
   for i,z in enumerate(E[k]):
    gap=z+D[j][r]-R
    top=cap(abs(gap))
    if gap>=0:top=max(top,min(up(Q(4,w[i])),28290000,up(2*gap) if gap else 40000000))
    row[i]=min(row[i],top)
  C+=row
 return proof(mat(t,1),mat('E8',1),C,0,300)

def single():
    from central import branches,variance
    assert branches(8,True)==[(((i,4 if i==8 else 3),),0,0)for i in [8,7,3,1]]
    assert variance(8,1,0,{2:31,5:191,6:778},upper=Q('1.16'),linear=(6,))<Q('1.56')
    assert variance(8,3,0,{1:95,6:503,7:268,8:134},upper=Q('1.16'),linear=(7,))<Q('2.13')
    assert (radical(Q('1.56'))[1]+Q('1.2'))**2<6
    for k in (3,7,8):
        assert withY('B13',k)
        print('B13: Y sphere',k,'checked')
    # D13 two tangent caps and eight finite or ideal endpoints
    m,D,grid,_=data('D13')
    E=info(8)[1]
    assert cups1()<Q('1.905')
    assert Q(15,2)-3*Q('1.905')>Q('1.78')
    assert 4*radical(Q(1,3))[1]-Q(1,3)<Q('1.977')
    assert Q('1.977')-Q(15,8)<Q('.32')**2 and E[6][8]>Q('1.15')**2
    assert Q('1.78')+Q('.83')**2>Q(39,16)
    a=[(i,j)for i in grid for j in [6,7]]+[(2,8),(11,8)]
    T=sum(D[i][k]+E[j][u]for i,j in a for k,u in a)/200
    assert T==Q(401,200) and T>(4*Q('1.977')+12)/10
    print('D13: ten positions checked')
def cups1():
    from pressure import cups
    return cups(Q(1),Q(1))
def run():
    leftovers=Counter();counts=Counter();tagcount=Counter()
    for n,l,items in cases():
        counts[n]+=1
        for record in items:
            tag,a,b,M,B=record
            tagcount[n]+=1
            state={}
            for t in sorted(set(l)):
                state[t]=stage(l,t,record)
                if not state[t]:break
            if not all(state.values()):continue
            assert n==22 and tag!='max'
            name='+'.join(l)
            leftovers[name]+=1
            assert name in ('D13','B13','B9+F4','F4+F4+F4+A1')
            for t,options1 in state.items():
                for k,skip,X,less in options1:
                    assert k==0
                    if skip:assert name=='B13' and less and b<=Q('1.16')**2 and X==(0,)
                    if t=='D13':assert X==(0,1,12,13)
                    elif t.startswith('B'):assert X in [(0,),(0,1)]
                    else:assert X==(0,)
            if name=='B9+F4':
                assert v(l)+Q(15,16)*(cups1()-Q(7,4))>=cups1()
            if name=='F4+F4+F4+A1':assert v(l)==Q(7,4)
    assert counts=={22:20,23:7}
    print('Tested',sorted(counts.items()),'height intervals',sorted(tagcount.items()))
    print('Geometric last steps',sorted(leftovers.items()))
    single()
    for n,total in [(22,209),(23,143)]:
        rows=(base/('pressure%d.tsv'%n)).read_text().splitlines()
        assert len(rows)==total+1
        z=[row for row in rows if row.split()[1]!='oneE8']
        assert len(z)==total+1-counts[n]
        (base/('mixed%d.tsv'%n)).write_text('\n'.join(z)+'\n',encoding='ascii')
        print(n,len(z)-1,'remaining, no single E7 or E8')
if __name__=='__main__':run()
