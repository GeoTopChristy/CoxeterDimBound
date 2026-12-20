"""Cyclic positions, D21 edge midpoint and the mixed G2 cases."""
from fanpair import *
def cyclic_bounds():
    w=sq(2);v=sq(5);b=Q(17,20)
    assert 1+Q(sq(3).l,Z)>Q('2.732')and (3+Q(v.l,Z))/2>Q('2.618')
    d=[Q(k*(16-k),8) for k in range(16)]
    assert d[1]==Q(15,8)<2 and min(d[2:15])==Q(7,2)>3
    assert d[1]+b*b>2 and d[1]<3*b*b and 1-d[1]/4<b*b and b*b>Q(2,3)
    assert (2+w).h*8*Z<(3*Z+v.l)**2<(3*Z+v.h)**2<32*(Z*Q('.939'))**2
    assert 8*939**3-6*939*10**6<10**9
    assert (3*Z+v.h)*Z<(Z+w.l)**2 and (Z+w.h)**2<6*Z*Z
    assert (Z+w.h)*(Z+v.h)<8*Z*Z
    assert Q(1,4)<Q(9,32)<Q(1,2)
    assert Q(7,4)/(d[1]-b*b)>Q(3,2)
    # If s>1 the two-step contact is cos(pi/4), forcing
    # 4/s-2=(-2+8 sqrt(2))/7 of nonintegral trace -4/7.
    assert (Q(4,7)+Q(2,7)*w).l>Z*Q(9,10)
    def height(c):return Q(7,4)/(1+c)
    m5=(1+v)/4;m6=sq(3)/2;m8=sq(2+w)/2
    assert (height(m5)+height(m8)).l>d[1]*Z>(height(m5)+height(Q('.939'))).h
    assert (2*height(m6)).l>d[1]*Z>(height(m6)+height(Q('.9'))).h
    # Right-sided distances from the far B7 leaf at unit height.
    Y=[1]*7
    for j in range(7):
        X=[int(k<j)for k in range(7)]if j!=1 else [2]+[0]*6
        D=Q(dot(mix(Y,X,1),mix(Y,X,1)),2)
        assert D==(Q(7,2)if j<=1 else Q(7-j,2))
def cyclecases(E):
    # displacement in unscaled coordinates, divide by sqrt(8)
    P=E.proj(16)
    assert P[23][23]==7 and P[17][17]==1
    for h,J,c in [(Q('2.732'),range(4,10),2),(Q('2.618'),[5,6],2),(Q('2.4142'),range(5,9),Q('1.7'))]:
        yield [line({23:1,16:Q(7,2)*h-1},56*h/sq(8))]
        for j in J:
            assert P[j][23]==0
            B={j:8,23:2*h*h}
            L=sum(2*z*P[k][k]for k,z in B.items())
            w={k:2*sq(z)/sq(8)for k,z in B.items()}
            w[16]=(L-1)/iv(16)-sum(x*Q(E.A[16][k],16)for k,x in w.items())
            yield [line(w,(1+L)/sq(8)-c)]
    for u in (0,14):assert u*(16-u)+64-1-2*u-64==-1
    yield [E.cap(16,8,{17:32}),E.cap(16,8,{14:8,17:32})]
def cycle():
    cyclic_bounds()
    E=Frame('B',23);v=Pair('B')
    left=table('eighteen23')
    left.remove('B\tc3\t3+11+1.15')
    assert left==table('cycle23')
    s=((1,3),(15,3))
    F=[((3,3),),((11,3),),s]
    assert ((18,3),)in E.f.W
    (i,H,U),=E.cut[s]
    assert i==16 and H==8 and U=={j:8 for j in range(1,16)}
    D=E.completes(i,U)
    assert [x[0]for x in D]==[((17,4),),((18,3),)] and D[1][-1][23]==2 and D[1][-1][17]==8
    G=batch(E,F)
    assert len(G)==2
    for Y,(tag,L)in zip(G,[v0 for v0 in E.plan(s,i,H,U)if v0[0]==None],strict=True):
        assert all(w0 in Y for w0 in L)
    proofs=iter(read('cycle23'));C=[]
    for num,Y in enumerate(G):
        for j,R in enumerate(v.end(['3','11','1.15'])):
            A=Y+R
            for L in (cyclecases(E)if num and j>=3 else [[]]):
                C.append(verify_bound(E,A+L,next(proofs)))
    assert len(C)==57 and not list(proofs)
    print('cycle23',len(left),len(C),min(C),flush=True)
def leaf():
    H=[1]*18+[0]*3;P=[1]*20+[0]
    A=[[1]*j+[0]*(21-j)for j in range(2,20)]+[[0]*21,[2]+[0]*20]
    Y=[P[:-1]+[s] for s in [-1,1]]
    L=mix(A[4],P,1)
    assert dot(L,L)==14 and dot(mix(H,P,1),mix(H,P,1))==2
    for y,z in [Y,Y[::-1]]:
        X=mix(y,H,1)
        assert dot(X,X)==3 and min(dot(mix(y,k,1),X)for k in A+[z])==2
        D=[2*v for v in mix(y,P,1)]
        assert dot(D,D)==4 and dot(D,L)==0
    assert sq(Q(1,2)).h<(sq(Q(3,2))-Q(1,2)).l and (sq(Q(3,2))-Q(1,2)).h<(Z+sq(5).l)//4
    assert (3*Z+sq(5).h)*3<16*Z and Q(2,3)<Q(3,4)
    assert 0<Z-sq(Q(1,2)).h<Z-sq(Q(1,2)).l<Z//2
    E=Frame('D',23);v=Four('D',23)
    idx={fan.name(s):s for s in E.f.W}
    book=read('leaf23')
    left=[];C=[]
    # The midpoint P has V(P)=V21-a/2. L and the signed shifts are perpendicular.
    U=v.V(21);P0=U-Q(1,2)*v.alpha
    B=2*v.alpha+v.V(6)-P0-7*v.alpha+Q(7+2+1,2)*P0
    extra0=[v.le(U+Q(3,8)*v.alpha,(1+sq(2))/2),v.le(B,2)]
    for row in table('cycle23'):
        t,z,k=row.split()
        if z!='c4':left.append(row);continue
        S=k.split('+')
        assert t=='D' and {'4','10','1/p'}<=set(S)
        G,=batch(E,[idx[x]for x in S])
        choices=list(v.choices(S))
        assert len(choices[-1])==5
        rows=(G+R+Z0 for j,l0 in enumerate(choices)for R in l0 for Z0 in ([[x]for x in extra0]if j==len(choices)-1 else [[]]))
        for L,h in zip(rows,book.pop(k),strict=True):C.append(verify_bound(E,L,h))
    assert len(C)==69 and not book and left==table('leaf23')
    print('leaf23',len(left),len(C),min(C),flush=True)
def simple(v):
    A=v.at(10)+list(v.twomoves())
    for B in v.step(12,2):yield A+B
def mixed():
    book=read('forklow')
    for n in (23,22):
        E=Frame('D',n);r0=n-2
        P=E.proj(r0)
        d={j:2*P[j][j] for j in range(1,r0)}
        assert all(d[j]==Q(2*j*(r0-j),r0)for j in d)
        assert all(1/x<Q(1,4) or Q(1,4)<1/x<Q(1,2)or Q(1,2)<1/x<(3+Q(sq(5).l,Z))/8 for x in d.values())
        assert 3*min(d.values())>4
        for i,j in combinations(d,2):
            u=d[i]+d[j]+4*P[i][j]
            assert u>=4 and (u==4)==(i==1 and j==r0-1)
        missing=((1,3),(r0-1,3))
        assert missing in E.f.W and all(P[j][k]==0 for j in d for k in (n-1,n))
        assert P[n-1][n]==0 and P[n][n]==P[n-1][n-1]==2
        price=line({r0:1},sq(2*r0)-Q(1,2))
        idx={fan.name(s):s for s in E.f.W}
        C=[];left=[]
        for row in table('leaf23'if n==23 else 'arms22'):
            t,z,k=row.split();key=str(n)+'_'+k
            if t!='D'or key not in book:left.append(row);continue
            S=k.split('+')
            F=[idx[x]for x in S]
            assert missing not in F and any(((n-1,a),(n,b))in F for a,b in [(3,6),(6,3)])
            if z=='other':
                assert len(F)==1
                G=[assemble(E,F,[])[0]];opts=[[]]
            else:
                G=batch(E,F)
                if z=='c3':
                    assert {'3','11'}<=set(S)and '1.15'not in S
                    opts=list(simple(Small(t,n)))
                elif z=='c4':
                    assert n==22 and {'4','10','1/p'}<=set(S)
                    v=Four(t,n)
                    p=v.initial(S)
                    opts=[p+[v.move(8,2,2)]]
                    p+=v.ball(10)
                    opts+=[p+[v.move(12,Q(42,5),4,k=13)]]
                    b=p+[v.move(12,2,4),v.move(12,2,1,j=6)]
                    opts+=[b+[v.slope(12,2)]]+[b+[v.move(12,2,0,j=j)]for j in range(4,9)]
                    p+=v.ball(14)+[v.move(12,1,1,j=6)]
                    opts+=[p+[v.move(12,1,0,j=j)]for j in range(4,9)]
                else:
                    assert z=='c5'and n==22 and k in (base/'fifthD22.tsv').read_text().splitlines()[1:]
                    opts=[a for a,_ in Slice(t,n,3).c45(S)]
            assert opts and G
            for (g,R),p in zip(product(G,opts),book.pop(key),strict=True):
                C.append(verify_bound(E,g+R+[price],p))
        assert left==table('fork'+str(n))and len(left)==(2 if n==23 else 51)
        print(n,'fork',len(left),len(C),min(C),flush=True)
    assert not book
if __name__=='__main__':
    cycle();leaf();mixed()
