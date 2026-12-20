"""Irreducible fork links. Compute affine completions by inverse and null vector."""
from cert import *
def complete(t,nodes,j,b2):
    # Grounded weighted Gram. Solve G q = beta, then normalize marks.
    B=inv([[t.L[i][h] for h in nodes] for i in nodes])
    u=nodes.index(j)
    assert t.m[j]*b2*B[u][u]==1
    vals={i:t.m[i]*t.m[j]*b2*B[h][u]**2 for h,i in enumerate(nodes)}
    low=min(ONE,min(vals.values()))
    assert low>0
    return 1/low,{i:q/low for i,q in vals.items()}
def exclude(t,terms,out,kind):
    # Each term is a weighted average of bounds, plus normalized wide inequalities.
    weights=defaultdict(F)
    rhs=Z
    for w,i,b in terms:
        if isinstance(b,tuple):
            x=b[0]
            L=t.d[i][x]
            weights[x]+=F(w,1+L)
            weights[i]+=F(w,1+L)*L
            rhs+=F(w,1+L)*(3+L)
        else:
            weights[i]+=w
            rhs+=w*b
    assert all(v>=0 for v in weights.values())
    total=sum(weights.values())
    val=sum(t.d[i][j]*weights[i]*weights[j] for i,j in pairs_of(weights,2))/total**2-rhs/total
    assert val>0,(terms,val)
    write(out,row=t.name,case=kind,terms=terms,margin=val)
    return val
def attach(t,i,direction,out):
    r=t.rank
    if direction=='left':
        if i==2:known=[([j],j,ONE,ONE) for j in (0,1)]
        elif i==4:known=[(list(range(4)),0,HALF,F(2))]
        else:
            assert i==8
            known=[(list(range(i)),i-2,F(1,4),ONE)]
        unknown=list(range(i+1,r+1))
        far=r
        expected=[2*j for j in range(1,r-i)]+[r-i]
    else:
        assert direction=='right' and i in (r-4,r-8)
        known=[(list(range(i+1,r+1)),r if i==r-4 else i+2,F(1,4),F(2) if i==r-4 else ONE)]
        unknown=list(range(i-1,1,-1))+[0,1]
        far=0
        expected=[2*j for j in range(1,i-1)]+[F(i,2)]*2
    assert t.m[i]==4
    for nodes,j,b2,r2 in known:
        assert t.d[j][i]==r2 and b2*r2*t.m[j]==1
        a2,marks=complete(t,nodes,j,b2)
        assert a2==r2
        if i==r-4:assert sorted([a2]+list(marks.values()))==[1,2,4,8,9]
        write(out,row=t.name,i=i,known=j,squared_marks=marks,new=a2)
    B=inv([[t.L[u][v] for v in unknown] for u in unknown])
    assert min(min(z) for z in B)>0
    diag=[B[h][h]*t.m[u] for h,u in enumerate(unknown)]
    assert len(diag)>=13 and diag==expected and min(diag[2:])>4
    assert sum(diag[:2])/4>1
    # Only first or second node can occur. Exactly one needed.
    for j,d in zip(unknown[:2],diag):
        assert t.m[j]==4 and 1/d in (HALF,F(1,4))
        a2,m=complete(t,unknown,j,1/d)
        # old inverse radius = sqrt(m_old² beta²) + 2 gamma
        z=t.m[j]/d
        k2=a2*t.m[far]/m[far]
        assert k2>=1 and (root(z)+1)**2*k2>=4
        if j==unknown[0]:assert z*k2>=4
        else:
            assert z==k2==1 and t.d[i][j]==1
            if direction=='right':assert m[1]==m[0]
        write(out,row=t.name,i=i,attachment=j,new=a2,squared_marks=m,h2_gamma0=z*k2)
    # After division by h: coefficient (d(A)-3) <= -1 and positive linear term.
    return unknown[1]
def base():
    assert LAB[7][0]>F('.9')**2 and 6-2*root(5)-F(3,2)<F('.03')
    assert max(f2(F('.03')),f2(F(1,6)),F(1,3))<F('1.47')
    assert f2(F(19,81))<F('1.75')
    assert (2*roof(2)+f2(F(2)))/2-HALF<F('2.743')
    assert (roof(F('2.743'))+roof(2))**2<F('9.5')
    assert (roof(F('2.829'))+roof(F('2.329')))**2<F('10.5')
    assert (roof(F('2.5'))+roof(F('2.329')))**2<10
    assert f2(HALF)<F('2.329') and f2(F(1,3))<2
    assert 1/(2*LAB[5][0])<F(5,6)
    assert (roof(F('2.5'))+roof(2))**2<9
    assert f2(F('.69')**2)<F('2.30') and 2/F('.69')<3
    assert 2/(1+root(2))**2<F('.69')**2 and f2(HALF)<F('2.5')
    assert 1-F('.69')**2<F('.69') and 2*(1-F('.69')**2)/F('.69')<F('1.75')
    assert f2(F(1,4))==F('1.75')
    assert 1-F('.69')**2-F(1,4)<F('.28')<F('.69')/2 and F('.28')<HALF
    assert 1/(1+root(HALF))<F(10,17) and f2(F(10,17))<F('2.5')
    assert F(1,3)+HALF==F(5,6) and F(2,3)!=HALF
    assert max(f2(F(1,6)),F(1,3)/root(F(1,3)))<F('1.47')
def run(links):
    assert {r[0] for n,r in links['single']}=={x+str(i) for x in 'BD' for i in range(21,25)}
    base()
    with logs('fork') as out:
        for r in range(21,25):
            d=factor('D'+str(r))
            for leaf in d.w:
                assert min(d.m[i]*d.d[leaf][i] for i in d.ix if i!=leaf)>=2
                other,=[i for i in d.w if d.d[leaf][i]==2]
                assert complete(d,[i for i in d.ix if i!=leaf],other,HALF)[0]==2
            assert d.v==F(r+2,8)
            if r==21:
                assert [d.d[i][r]-HALF for i in (0,2,3)]==[10,9,F('8.5')]
                assert (roof(F('2.5'))+roof(F('1.75')))**2<9
                assert (roof(F('2.5'))+roof(F('1.47')))**2<F('8.5')
                assert d.v*4-6==F('5.5')
                a,b=F(31,40),F(22,25)
                assert f2(a*a)<F('2.5') and f2(b*b)<F('2.75') and a*a+b*b+a*b>2
                assert d.d[2][r-2]>8
            else:assert d.v>=3
            write(out,row=d.name,variance=d.v,stop='leaves' if r>=22 else 'tangent separation')
            t=factor('B'+str(r))
            for leaf in t.w:
                assert min(t.m[i]*t.d[leaf][i] for i in t.ix if i!=leaf)>=2
            vals=[]
            for k in (1,2):
                i=r-2*k
                assert t.d[i][r]==k and t.d[i+1][r]==k-HALF and t.m[i]==4
                def right(a,b,c):
                    return [(a,i,F(2)),(b,i+1,F('2.329'))]+([(c,r,C)] if k==2 else [])
                if r>=23:
                    if t.d[0][i]-HALF>=F('9.5'):
                        write(out,row=t.name,k=k,stop='right separation')
                        continue
                    assert (r,k)==(23,2) and t.d[0][i]==F('9.5')
                else:
                    for terms,w in [([(517,2,F('1.75'))],(310,150,57)),([(538,3,F('1.47'))],(291,114,57)),
                         ([(70,0,F(3)),(420,1,F('2.30'))],(338,114,57)),
                         ([(250,0,F('2.5')),(250,1,F('2.5'))],(328,114,57)),
                         ([(500,2,F(2))],(328,150,57)),([(293,1,F('2.829')),(207,4,F(2))],(328,172,0))]:
                        if k==2 and (w[-1]==0 or r==21 and terms[0][0]==500):continue
                        vals.append(exclude(t,terms+right(*w),out,'initial k='+str(k)))
                    if k==1:continue
                for O in ((1,2) if r==21 else (2,)):
                    positions={'right':[r-4,r-8],'left':[2] if O==1 else [4] if r==21 else [4,8]}
                    ends={}
                    for side,steps in positions.items():
                        for idx in steps:
                            if side=='right':
                                terms=([(358,2,2),(195,idx,(0,)),(195,idx,(1,))]+right(80,114,57) if O==1 else
                                       [(264,1,F('2.829')),(63,4,2),(432,idx,(0,))]+right(69,114,57))
                            else:
                                terms=([(631,idx,(r,))]+right(257,111,0) if O==1 else
                                       [(259,1,F('2.829')),(419,idx,(r,))]+right(206,114,1))
                            vals.append(exclude(t,terms,out,'wide, O²='+str(O)))
                            ends[side]=attach(t,idx,side,out)
                    beta=(t.d[ends['right']][ends['left']]-2)/2
                    assert beta in (F(3,4),F(1,4),-HALF,-F(1,4))
                    assert beta<0 or not ratio_ok(1,(beta**2,beta**2))
                    write(out,row=t.name,O2=O,ends=ends,contact=beta)
            assert len(vals)==[16,15,4,0][r-21]
            if vals:print('fork',r,len(vals),min(vals))
if __name__=='__main__':run(seeds())
