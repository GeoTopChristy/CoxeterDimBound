"""Mixed exceptional factors. Geometric losses and exact affine comparisons."""
from centres import *
def loss(t,I):
    J=F(2,5) if t==VIII else F(5,12)
    K=F(3,5) if t==VIII else F(2,3)
    exc={1,3} if t==VIII else {1}
    # singleton; any 2 members on larger supports
    for n in (1,2):
        for S in pairs_of(t.ix,n):
            a=max(sum(t.d[i][p]*max(F(t.m[p],4),HALF if n==1 else Z) for p in S) for i in I)
            assert a>=J
            if n==1 and S[0] in exc:
                assert 2*a>=K
            elif t==VII or sum(root(t.m[p]) for p in S)<=4:assert a>=K
    if t==VIII:assert min(t.m[i]*t.d[0][i] for i in t.ix if i)>=1
    else:assert min(t.m[i]*t.d[0][i] for i in t.ix if i)>=1
def multiple(out):
    I=(0,4)
    J=(2,0,5)
    loss(VIII,I);loss(VII,J)
    assert min(D8[8][i] for i in I)==F(8,5) and D8[0][4]==F(1,15)
    assert all(D7[i][j]==F(1,6) for i,j in zip(J,J[1:]))
    assert min(VIII.m[i] for i in I)==25
    # two E8. Apply the linear lower bound from the reference point
    # on polygons z>=y>=0 split at z=1/2; last edge is unbounded.
    assert 2*(F('2.315')-F('.75'))<F('1.77')**2
    assert f2(F(1,30))<F('.697') and 2/root(30)-F(1,30)<F('.332')
    for intercept,slope,l,h in [(F('2.25'),0,0,None),(F('2.169'),F('.822'),0,HALF),(F('2.579'),0,HALF,None)]:
        for edge in (0,1):
            for c,sy,sz in [(F('.8'),F('.4'),0),(F('.697'),0,F('.332'))]:
                d0=F('.75')+F('.672')-F(21,79)*intercept-c
                d1=F('.336')*(1+edge)-sy*edge-sz-F(21,79)*(edge if intercept==F('2.25') else slope)
                assert d0+l*d1>0 and (d0+h*d1>0 if h else d1>=0)
                write(out,case='88-grid',intercept=intercept,edge=edge,c=c,left=d0+l*d1,slope=d1)
    assert F(4,125)<F(1,30)
    cases=[(0,F(16,5),F(4,5),0),(F(8,5),F(8,5),4/root(30),F(1,30))]
    for p,q,i,j,ratio,g,L in [(3,3,0,6,ONE,Z,3),(3,1,0,5,F(9,4),-F(1,24),5),(1,1,5,2,ONE,F(1,36),F(13,4))]:
        r=F(4,VIII.m[p])
        assert ratio*4/VIII.m[q]==r and D8[p][i]+ratio*D8[q][j]-r==g
        assert D8[8][i]+ratio*D8[8][j]>=L  # 121/24 > 5 in the middle row
        if not g:
            assert VIII.m[i]==36
            cases.append((Z,L,F(2,3),Z))
        else:
            assert (2*root(2/r)+2/root(r))*roof(abs(g))<4
            cases.append((Z,L,4*roof(abs(g)),abs(g)))
    for w,R,start in [(HALF,F(3,2),0),(F(3,4),C-F(3,4),2)]:
        for A,B,p,q in cases[start:]:
            v=B/roof(A+B); d=root(A+B)-roof(R)
            assert d>0
            low=w+d*d-p+q-min(0,2*v*d-p+2*q)**2/(4*(v*v+q))
            assert low>F('.018')
            write(out,case='88-tangent',w=w,A=A,B=B,margin=low)
    # E7 with E8. Recompute midpoint distances and averages.
    ref=lambda i:(D7[i][4]+D7[i][7])/2-D7[4][7]/4
    assert all(ref(i)==F(3,4) for i in J+(3,))
    assert ref(0)-D7[0][2]/4==F(17,24)
    assert (D8[8][0]+D8[8][4])/2-D8[0][4]/4==F(97,60)
    assert F(17,24)/3+F(1,24)==F(5,18)
    assert F(97,60)/4+F(1,60)==F(101,240)
    assert D8[3][2]+D7[1][3]==1 and D8[2][8]==F(7,4) and VIII.m[2]==16
    assert F(4,25)*(1-F(5,12)-F(2,5))<F(1,30)
    assert F('2.315')-F(5,6)<F(3,2)
    for w,K in [(F(5,6),F('1.71')),(F(8,9),B0),(ONE,F('1.975'))]:
        assert 2*(K-w)<F(9,4)
        x=(K-w)/3
        y=(F('1.905')-w)/2
        diffs=[w+F(2,5)-x-F(4,5),w+F(2,5)-x-f2(F(1,30)),
               w+F(5,18)+F(101,240)-y+F(3,8)-x-f2(F(1,12)),
               w+F(5,8)+F(7,16)-y-x-1]
        assert min(diffs)>F('.00752')
        write(out,case='78-tangents',w=w,K=K,margins=diffs)
    assert 2/root(30)-F(1,30)<F(2,5)
    assert F(5,18)+F(3,8)>2/root(12)-F(1,12) and F(101,240)>F('.411')
    assert F(5,8)+F(7,16)-F('.411')>HALF
    # Triples 778,777. Upper endpoints in x=sqrt(A) or sqrt(B).
    assert quad(Z,F(4,5),Z,ONE,SQ)<F(3,4)+F(3,8)+F(2,5)-F(1,3)
    assert f2(F(2,30))<F(3,4)+F(3,8)+F(2,5)-F(1,3)
    assert quad(-F(1,12)-F(19,48),4/root(12),-F(3,4),ONE,SQ)<0
    assert quad(-F(3,8),ONE,-F(3,4),ONE,F(2))<0
    assert f2(F(1,9))<F(5,4) and roof(F(4,3))<F(5,4)
    assert D7[1][3]+D7[1][0]==1 and VII.m[0]==16
    assert min(D7[0][i] for i in VII.w)==F(3,2)
    assert F(4,3)*(1-F(2,3)-F(1,4))==F(1,9)
def run(links):
    with logs('mixed') as out:
        multiple(out)
        counts=Counter()
        for tag in ('i','ii','iii','88','7'):
            for n,row in links[tag]:
                v=vs(row)
                a=row.count('E7');b=row.count('E8')
                rule2=a and v>=F('2.5') and (a>=2 or 'A1' not in row or v>=F('2.621'))
                if tag=='i' or tag=='88':
                    assert b>=2 and (v>=2 if tag=='i' else v>=B0 or b==len(row)==3)
                    rule='888' if b==len(row)==3 else '88'
                elif tag=='iii':
                    assert b and v>=F('2.815')
                    rule='8-height'
                elif tag=='ii' or not b and rule2:
                    assert rule2
                    rule='7-height'
                elif a+b==len(row)==3:
                    assert len(row)==3
                    rule='777' if a==3 else '778'
                else:
                    assert a>=1 and b==1
                    w=v-F(5,4)
                    case=ONE if 'A1' in row else F(5,6) if w<F(8,9) else F(8,9)
                    assert w>=case
                    rule='78-'+str(case)
                counts[tag,rule]+=1
                write(out,n=n,row=title(row),category=tag,rule=rule)
        print('mixed',counts)
        assert counts['7','7-height']==351 and counts['7','777']==counts['7','778']==1
if __name__=='__main__':run(seeds())
