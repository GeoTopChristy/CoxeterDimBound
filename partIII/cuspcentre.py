"""Direct small affine center search from mark squares and grounded inverses."""
from cuspmetric import *
def supports(t,w,U,H,T,external):
    m,D,_,_=metric(t)
    I=range(len(m))
    assert 16*H<m[w]*U*U and finite(T)<down(U) and 4*T<U*U
    assert all(m[i]*D[w][i]>=1 for i in I if i!=w)
    assert all(D[i][j]+D[i][k]>=D[j][k]for i in I for j,k in combinations(I,2))
    X=Q('.939')**2
    # No retained contact >=cos(pi/9), using both bounds on R^2.
    assert X*m[w]*T>H
    for i in I:
        if i!=w:assert min(2,H/(m[i]*X))*(1-m[i]*D[w][i]*X)<T
    choices=[]
    for i in I:
        choices.append([(tag,l*m[i],h*m[i]) for tag,l,h in spectrum()
            if l*m[i]*T<H and l*m[i]*D[w][i]<1-T/2])
    for count in range(1,5):
        for S in combinations(I,count):
            if count==4 and w not in S:continue
            for tags in product(*(choices[i]for i in S)):
                L=[(i,lo(a),hi(b)) for i,(_,a,b) in zip(S,tags)]
                A=sum(x for i,x,y in L)**2
                B=sum(y for i,x,y in L)**2
                if len(L)==1:A,B=tags[0][1:]
                if B<Q(1,2) or A*T>=H:continue
                def norm(i):
                    diag=[sum(z[k]*D[i][j]for z,j in zip(tags,S))for k in (1,2)]
                    for (j,x,y),(p,u,v)in combinations(L,2):
                        d=D[i][j]+D[i][p]-D[j][p]
                        diag[0]+=d*x*u
                        diag[1]+=d*y*v
                    return diag[0]-1,diag[1]-1
                G=[norm(i)for i in I]
                e=max(T/2,T*A/H)
                cap=-G[w][0]-e
                if cap<=0:continue
                # Direct clipping of allowed Q including isolated tangencies.
                intervals={(Q(x),min(Q(y),cap))for x,y in external if x<cap}
                for j in I:
                    if j==w:continue
                    l,h=G[j]
                    nextset=set()
                    for x,y in intervals:
                        if x+l < -e:nextset.add((x,min(y,-e-l)))
                        if y+h > e:nextset.add((max(x,e-h),y))
                        if max(-h,x)<=min(-l,y):nextset.add((max(x,-h),min(y,-l)))
                    intervals=nextset
                    if not intervals:break
                for x,y in sorted(intervals):
                    if x<cap:yield tuple((j,z[0])for j,z in zip(S,tags)),A,B,G,x,y

def local(t,U,H,T,w=0):
    if t=='E8':external=[(0,0),(Q(1,2),Q(1,2))]
    else:
        external=[(0,0),(Q(1,3),1)]
        if t!='E7':external.append((Q(1,4),Q(1,4)))
    m=metric(t)[0]
    def check(G,a,b,x,y,A,B,V0):
        # H in [a,b], external loss Q in [x,y], k^2 in [A,B]
        caps=[]
        for j,(l,h)in enumerate(G):
            l+=x;h+=y
            y1=finite(b*max(abs(l),abs(h))/A)
            if h>=0:
                z=ideal(b,m[j])
                if l>0:z=min(z,up(2*hi(b/A)*h))
                y1=max(y1,z)
            caps.append(y1)
        return certify(t,a,caps,V0)
    def visit(keys,G,a,b,x,y,A,B,depth=0):
        if check(G,a,b,x,y,A,B,U):return
        if t=='F4' and x==y==0:
            if (keys in [((4,3),),((0,4),)] and a==b==1) or (keys==((4,4),) and a>=Q('1.58')):
                rem.add((keys,x,y))
                return
        if t=='E8' and x==y==0 and keys in [((8,4),),((7,3),),((3,3),)]:
            rem.add((keys,x,y))
            return
        assert depth<24,(t,keys,a,b,x,y,A,B)
        if y-x>b-a:
            z=(x+y)/2
            visit(keys,G,a,b,x,z,A,B,depth+1);visit(keys,G,a,b,z,y,A,B,depth+1)
        else:
            z=(a+b)/2
            visit(keys,G,a,z,x,y,A,B,depth+1);visit(keys,G,z,b,x,y,A,B,depth+1)
    rem=set()
    count=0
    for keys,A,B,G,x,y in supports(t,w,U,H,T,external):
        count+=1
        visit(keys,G,Q(1),min(H,2*B),x,y,A,B)
    assert all(x==y==0 for _,x,y in rem)
    print(t,'support intervals',count,'residual supports',sorted(k for k,x,y in rem))
    return {k for k,x,y in rem}

def four(F):
    G=list(F);G.remove('F4')
    r=variance(G)
    assert r>=Q(9,4) and 6-2*lo(Q(5))<Q('1.58')
    m,D,p,reps=metric('F4')
    for k,H,U in [(4,1,Q('2.629')),(0,1,Q('2.324')),(4,2,Q('2.342'))]:
        caps=[gap(H*d-2,H*d-2,2,ideal(H,m[i]))for i,d in enumerate(D[k])]
        assert certify('F4',H,caps,U,steps=1000)
        if r>=U:continue
        for t in sorted(set(G)):
            a,E,X,S=metric(t)
            rest=r-V[t]
            lim=(U-rest)/V[t]
            def moves():
                for j in S:
                    for x,y in ratios(a[j],Q(1,2),lim/2):
                        yield two('F4',H,H,k,t,2*x,2*y,j,2,2,2,rest,300,False)
            if all(moves()):break
        else:raise AssertionError((F,k,H))
def run():
    for t,U,T,w in [('E6',Q(2),Q('.343'),0),('F4',Q(9,4),Q('.458'),2),
                    ('E7',Q('1.71'),Q('.233'),0),('E8',Q('1.56'),Q('.19'),0)]:
        H={'E7':Q(2),'E8':Q('1.16')**2}.get(t,(C-U)/V[t])
        rem=local(t,U,H,T,w)
        assert rem=={'F4':{((4,3),),((0,4),),((4,4),)},'E8':{((8,4),),((7,3),),((3,3),)}}.get(t,set()),rem
    for n in range(22,27):
        cases=[F for F in rows(('grid'if n<24 else 'open')+str(n))if 'E7'not in F and 'E8'not in F]
        c=Counter()
        for F in cases:
            if 'E6'in F:
                assert variance(F)-V['E6']>=2
                c['E6']+=1
            elif n<=23 and 'F4'in F:
                four(F)
                c['F4']+=1
        print(n,sorted(c.items()))
    print('variance',sorted(ST.items()))
if __name__=='__main__':run()
