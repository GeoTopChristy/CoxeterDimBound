"""Build in the initial Lorentz frame at squared length 2.
Transport by a 26-dimensional basis. No recurrence for horizontal distances.
"""
from common import *
e=[basis(26,j) for j in range(26)]
p=add(times(2,e[0]),e[1],e[2])
def form(a,b):return col(a,b)-2*a[0]*b[0]
def dual(a):return (-a[0],*a[1:])
def matrix(vs):return tuple(tuple(form(a,b) for b in vs) for a in vs)
def initial():
    n=[None,*[sub(e[j+1],e[j]) for j in range(1,25)],times(-1,add(e[24],e[25]))]
    def normal(t,contact):
        # Recover spatial vector from the required pairings.
        mat=inverse([r[1:] for r in n[1:]])
        r=(Q(t),*vector(mat,[-int(j in contact) for j in range(1,26)]))
        assert form(r,r)==2
        return r
    A=normal(1,[3]);B=normal(3,[11]);M=normal(4,[1,15]);Y=normal(Q(5,2),[1,24])
    w=[n[2],A,*n[3:24],n[25],n[24],n[1],B,M,Y]
    balls=[(0,2),(10,1),(14,1),(24,2)]
    for i,(k,r) in enumerate(balls,25):
        assert [form(w[i],v) for v in w[:25]]==[-int(j==k) for j in range(25)]
        for j,(l,s) in enumerate(balls[:i-25],25):
            assert form(w[i],w[j])==(r*r+s*s-H*abs(l-k))/(s*r)
    assert form(p,p)==-2 and [form(p,r) for r in w[:26]]==[-1]+[0]*25
    return w
marks=[1]*2+[2]*21+[1]*2
def order(B):
    return [B[i] for i in (*range(5,23),24,28,25,0,2,1,3)]
def affine(S):
    assert len(S)==25
    return combine(S,marks)
def distances(S,T):
    # D_j is null, with contact -4/m_j at j and zero elsewhere.
    # Fix time zero for a particular solution and add a multiple of T.
    assert T==affine(S) and form(T,T)==0 and T[0]>0
    space=inverse([r[1:] for r in S])
    for j,m in enumerate(marks):
        v=(0,*vector(space,times(Q(-4,m),basis(25,j))))
        assert form(v,T)==-4
        u=add(v,times(H*form(v,v)/4,T))
        assert form(u,u)==0 and form(u,T)==-4 and u[0]>0
        assert [form(u,r) for r in S]==list(times(Q(-4,m),basis(25,j)))
        yield u
def dual_root(roots,i):
    C=inverse(matrix(roots))
    return combine(roots,times(2,C[i]))
def reference(B):
    r=order(B)
    C=finite_D(25)
    assert all(C[i][j]==2*g for i,row in enumerate(inverse(matrix(r))) for j,g in enumerate(row))
    # The perpendicular line, independently normalized to squared norm -4.
    v=(Q(1),*vector(inverse([a[1:] for a in r]),[a[0] for a in r]))
    d=-form(v,v)
    assert d>0
    y=Q(isqrt(d.numerator),isqrt(d.denominator))
    assert y*y==d
    P=times(2/y,v)
    assert P[0]>0 and not any(form(P,a) for a in r) and form(P,P)==-4
    U=dual_root(r,0)
    T=times(H,sub(P,U))
    assert T[0]>0 and form(T,T)==0
    assert [form(B[4],x) for x in (P,U,dual_root(r,1))]==[-5,-3,-4]
    S=[B[3],B[1],*reversed(r[2:23]),(0,)*26,B[6]]
    X=S[23]=sub(T,affine(S))
    assert X==add(T,times(-1,U),times(2,r[0]),r[1])
    D=list(distances(S,T))
    assert D[0]==times(4,add(T,B[4])) and D[24]==times(4,add(T,B[5]))
    new={23:X,26:times(H,sub(D[10],T)),27:times(H,sub(D[14],T))}
    assert matrix(S+[B[4],new[26],new[27],B[5]])==matrix(B)
    # Orthogonal completion, gamma = 1/2.
    q=mix((Q(9,4),T),(Q(1,4),U))
    z=sub(q,times(H,add(T,U)))
    W=dual_root(r[1:],23)
    K=sub(times(3,q),times(H,dual_root(r[1:],17)))
    assert (form(q,q),form(z,z),form(q,z),form(K,K),form(W,W))==(-2,2,0,0,24)
    assert all(form(x,y)==0 for x in (q,z) for y in r[1:])
    assert [form(B[4],x) for x in (q,z,K,W)]==[-3,-1,0,-12]
    assert form(z,r[0])==Q(-9,4) and form(K,r[18])==-1
    # Cover beta=0,1/2,>=1 and gamma in [1,2].
    assert contacts(24)==((1,),())
    C=finite_D(24)
    assert [i for i in range(24) if C[i][i]<4]==[0]
    assert 0<5*lo(Q(3,4))/2-Q(7,4)<5*hi(Q(3,4))/2-Q(7,4)<H
    assert 0<5*lo(H)/2-Q(3,2)<5*hi(H)/2-Q(3,2)<H
    assert hi(2)/3<H<Q('.501') and 4*hi(2)<Q('5.657')
    assert contacts(16)==((1,),())
    assert finite_D(8)[7][7]==4
    panels=[Q(a,20) for a in [20,21,22,23,24,26,28,30,34,40]]
    assert panels[0]==1 and panels[-1]==2
    cases={23:[('tau',T,Q('.501')),('gamma=1/2',K,Q(1))]}
    for a,b in zip(panels,panels[1:]):
        assert 1<=a<b<=2
        sa,sb,t=lo(2+a*a),lo(2+b*b),lo(3/(2+b*b))
        row=mix(((3*a+5*sa)/4,T),((sb-b)/4,U),(-1/(2*sa),W))
        rhs=max(2*hi(1-t*t),2*(1-t)+t*hi(Q(1,3)))
        cases[23].append(((a,b),row,rhs))
    for j,i,k in [(26,8,24),(27,16,0)]:
        cases[j]=[(f'W{i}',mix((15,D[i]),(2,D[k]),(-14,T)),Q('5.657'))]
    # Cache coefficients in basis (spherical roots + old affine vector).
    base=order(B)+[affine(B[:25])]
    coeff=inverse(list(zip(*base)))
    def c(u):
        a=vector(coeff,u)
        assert combine(base,a)==u
        return a
    return c(P),c(T),{j:c(u) for j,u in new.items()},{j:[(name,c(u),rhs) for name,u,rhs in L] for j,L in cases.items()}
def vertex_checks(V,walls,fp):
    # Solve all incidences exactly, including against walls added later.
    earliest=[]
    for j,v in enumerate(V):
        a=[form(v,r) for r in walls]
        assert max(a)==0 and v[0]>0 and form(v,v)<0
        I=[i for i,x in enumerate(a) if not x]
        assert len(I)==25
        rebuilt=vector(inverse([walls[i][1:] for i in I]),[walls[i][0]*v[0] for i in I])
        assert tuple(v[1:])==rebuilt
        earliest.append(max(I)+1)
        save(fp,vertex=j,walls=I,first=max(I)+1,h=-form(v,v))
    return earliest
def detmag(rows):
    # Ordinary rational elimination. Enough to recover the positive
    # denominator without recomputing 25 minors.
    m=[tuple(map(Q,r)) for r in rows]
    product=1
    while m:
        i=next(i for i,r in enumerate(m) if r[0])
        pivot=m.pop(i)
        product*=abs(pivot[0])
        m=[sub(r[1:],times(r[0]/pivot[0],pivot[1:])) for r in m]
    assert product.denominator==1
    return int(product)
def run():
    roots,V,claims,last=load('double')
    assert all(len(v)==26 and all(type(t)==int for t in v) for v in roots+V)
    assert len(roots)==len(claims)+29==165 and len(V)==78
    w=[times(H,v) for v in roots]
    assert len(set(w))==165 and all(form(v,v)==2 and v[0]>=0 for v in w)
    pairs=Counter(4*form(x,y) for x,y in combinations(w,2))
    assert pairs=={-8:37,-4:5170,0:8323}
    ref=initial()
    assert ref==w[:29]
    gram=matrix(ref)
    cp,ct,cn,cc=reference(ref)
    patch={(m,j):a for m,j,a in load('top')[1]}
    assert set(patch)=={(31,j) for j in (0,6,7,8,9,10)}
    out=log('walls')
    early=vertex_checks(V,w,out)
    passed=defaultdict(list)
    usage=[set(),set()]
    def terms(data,m,chart):
        for i,c in data:
            assert type(i)==type(c)==int and c>=0
            if i<0:
                assert -i<=m
                a=times(-1,w[-i-1])
            else:
                assert 0<=i<len(V) and early[i]<=m
                u=V[i];h=-form(u,u)
                u0=times(hi(H*h),p) if chart else times(hi(h),e[0])
                a=times(Q(1,u[0]),sub(u,u0))
                usage[chart].add(i)
            yield times(Q(c,10**14),a)
    for m,(nums,target,rows) in enumerate(claims,29):
        assert len(nums)==len(set(nums))==29 and all(type(i)==int and 0<=i<m for i in nums)
        B=[w[i] for i in nums]
        assert matrix(B)==gram
        basis_now=order(B)+[affine(B[:25])]
        to=lambda a:combine(basis_now,a)
        assert to(cp)[0]>0 and to(ct)[0]>0 and to(cn[target])==w[m]
        R=order(B)
        X=to(cn[23])
        assert [form(X,r) for r in R]==[0,0,-1]+[0]*22
        if target!=23:
            assert X in w[:m]
            vertical=[B[3],B[1],*reversed(R[2:23]),X,B[6]]
            assert [form(w[m],r) for r in vertical]==[-int(i=={26:10,27:14}[target]) for i in range(25)]
        save(out,wall=m,prior=nums,target=target)
        for j,(data,(label,coef,rhs)) in enumerate(zip(rows,cc[target],strict=True)):
            u=to(coef)
            for chart in range(2):
                L=patch.pop((m,j),data) if chart else data
                shift=times(H*rhs,p) if chart else times(hi(H)*rhs,e[0])
                z=add(sub(u,shift),*terms(L,m,chart))
                gap=-form(z,z)
                assert z[0]>0 and gap>0,(chart,m,j,gap)
                save(out,wall=m,claim=target,case=j,interval=label,chart=chart,terms=L,time=z[0],gap=gap)
                passed[chart,target].append(gap)
    assert not patch and len(last)==len(set(last))==25
    for key,v in sorted(passed.items()):print(key,len(v),min(v)*10**12//1)
    assert Counter({k:len(v) for k,v in passed.items()})==Counter({(c,k):n for c in range(2) for k,n in [(23,209),(26,78),(27,39)]})
    # Tight equality in the first chart with exact rational weights.
    points=[V[i] for i in last]
    hs=[isqrt(-form(x,x)) for x in points]
    assert all(form(x,x)==-h*h for x,h in zip(points,hs))
    goal=(70,*range(24,-1,-1))
    coeff=vector(inverse(list(zip(*(v[1:] for v in points)))),goal[1:])
    assert min(coeff)>0 and form(goal,goal)==0
    total=combine(points,coeff);L=col(coeff,hs)
    assert sub(total,times(L,e[0]))==goal and Q('.4')<L<Q('.41')
    z=sub(total,times(hi(H)*L,p))
    assert z[0]>0 and -form(z,z)>3
    for ids in usage:assert ids.union(last)==set(range(len(V)))
    print('final',min(coeff),L,-form(z,z)*10**12//1)
    den=detmag([v[1:] for v in points])
    nums=times(den,coeff)
    assert den==347203594672736736909266248952208640
    assert min(nums)==55170167459487757487849332586880
    assert all(u.denominator==1 for u in nums)
    save(out,final=last,weights=coeff,image=goal,L=L,shifted_gap=-form(z,z),denominator=den,minimum=min(nums))
    out.close()
if __name__=='__main__':run()
