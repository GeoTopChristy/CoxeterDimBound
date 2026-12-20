"""Dimension 34 to 39: ideal maxima and connected finite maxima."""
from tower import down,Block, M, base, Q, json, build, J2
from fan import second,Fan, Lower, exact, graph, name
from product import designs, model, direct, dp, passes
from central import info, radical
if not __debug__:raise RuntimeError("Enable assertions")
def check_small():
    # determinant recurrence: leading minors for H and I(5)
    a,b=radical(5)
    for u in [(3+a)/8,(3+b)/8]:
        L=[Q(1),Q(1),1-u]
        for i in (3,4):L.append(L[i-1]-L[i-2]/4)
        assert min(L)>0
        for r in (2,3,4):
            d=[L[i]*(r-i)/(2**(r-1-i))/L[r]for i in range(r)]
            if r==2:assert Q('2.89')<min(d) and max(d)<Q('2.9')
            if r==3:assert min(d[:2])>7 and Q('3.61')<d[2]<Q('3.62')
            if r==4:assert min(d)>10
    assert J2(1,4)**2>=71796000*M
    assert J2(49,200)**2>=70000000*M
    assert Q(361,400)>Q(9,10)
    assert J2(4,9)**2>=140000000*M and J2(3,5)**2>=150000000*M
    # E8 paired finite directions
    a,C,k,_=build('E',8)
    assert [C[i][i]//k for i in range(8)]==[8,28,60,40,24,12,4,16]
    assert [Q(x,k)for x in C[6]]==[4,8,12,10,8,6,4,6]
    assert (C[0][1]**2*8==C[0][0]*C[1][1]*7)
    for j,t in [(0,Q(1,2)),(1,Q(7,16))]:
        assert Q(k*C[j][j],C[j][6]**2)==t
    # K at A9,D9
    for t in 'AD':
        a,C,k,_=build(t,9)
        assert all(100*C[i][j]**2>=C[i][i]*C[j][j]for i in range(9)for j in range(9))
    b=Block('E',8)
    k,C=b.k,b.C
    Y=[J2(k*C[i][i],C[i][6]**2)for i in range(8)]
    assert b.cost(Y,[0]*7,[(0,350178877),(7,72448687)])>=172721240
    assert 4*Q('.9009')**2-3>Q(49,200)
    assert (1-Q(3,20)**2)**2/(16*Q(3,20)**2)>Q(23,10)
    print('I, H, E8 and exterior constants OK')
def cusp():
    m,D=info(8)
    assert m[0]==6 and m[4]==5 and D[0][4]==Q(1,15)
    assert min(D[8][0],D[8][4])==Q(8,5)
    assert all(m[j]**2*max(D[j][0],D[j][4])>=Q(8,5)for j in range(9))
    assert 4*radical(2)[1]-2<Q('3.657')
    H=2*Q('1.657')
    assert Q(4,5)**2*(2*Q('2.657')/3)<Q('1.3')**2
    assert 4*radical(H/30)[1]-H/30<Q('1.3')
    assert 1+(radical(Q(24,5))[0]-radical(Q('2.657'))[1])**2>Q('1.3')
    assert (1-Q('.18')**2)**2/(16*Q('.18')**2)>Q('1.8')
    assert J2(1,3)**2>100000000*M
    assert (M-1-down(1,2))**2*2*10> (M+1+down(1,2))*M
    for i in range(100,209):
        b=Q(i,100);B=b+Q(1,100)
        l=radical(Q(8,5)*(2+b*b))[0]-radical(Q('3.657')-Q(3,4))[1]
        assert l>0
        assert Q(3,4)+l*l>max(4*B/5,4*B*radical(Q(1,30))[1]-B*B/30)
    assert 2*(Q('3.657')-Q(3,4)-1)<Q(209,100)**2
    ds=[(t,r,V,model(t,r,V))for t,r,V in designs(38)]
    for m in range(33,39):
        total,first,last=dp(ds,m)
        T=list(direct(ds,m))
        L=[(l,x)for l,x,y in T if passes(x,y)]
        assert len(T)==first and len(L)==last
        assert all(l.count('E8')>=3 and x>=(Q(9,4)if m<=34 else Q(5,2))for l,x in L)
        print('ideal',m+1,total,first,last,'triple excluded',min(x for l,x in L))
def finite():
    data=json.loads((base/'spireA.json').read_text())
    data.update(json.loads((base/'spireA34.json').read_text()))
    for n in range(34,40):
        a=Block('A',n)
        assert a.check(False,M,data[str(n)],ext=False)
        print('A',n,a.cells,'nodes')
        for kind in 'BD':
            f=Fan(kind,n);eng=Lower(f)
            L,ok=graph(f)
            src=json.loads((base/('spire'+kind+str(n)+'.json')).read_text())
            assert list(map(name,L))==src['order']
            def verify(A,W,item):
                if item[0] is not None:
                    R=eng.rows(A,W)
                    if not W and n==34 and kind=='D':R+=[row for s in A for t in A+[None] for row in second(f,s,t)]
                    assert exact(f,R,item)
                    return 1
                assert len(item)==3 and W
                v,*T=W
                return verify(A+[v],[z for z in T if z in ok[v]],item[1])+verify(A,T,item[2])
            print(kind,n,len(L),'supports',verify([],L,src['proof']),'leaves')
if __name__=='__main__':
    check_small();cusp();finite()

