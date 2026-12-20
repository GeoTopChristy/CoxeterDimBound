"""Multi-exceptional affine products; exact arithmetic."""
from itertools import combinations
from collections import Counter
from central import Q,info,radical,branches,upperquad
from pressure import base,without,v
from idealhalf.ideal import affirm
if not __debug__:raise RuntimeError("Enable assertions.")
def f(s):return 4*radical(s)[1]-s
def maximum(H):return min(Q('2.315'),Q('1.905')+Q('.822')*(H-1))
def affine8():
    u=Q(536,1000);p=1-u
    c=4*radical(Q(1,3))[1]*u+2*p;b=u*(1+p)/3
    assert c-b<Q('1.905') and c/2-b<Q('.822')
    assert 2*(Q('2.315')-Q(3,4))<Q('1.77')**2
def low7():
    assert Q(3,4)*2+Q(5,6)>Q('2.315')
    a=branches(7,small=True)
    assert [k for k,x,y in a]==[((7,4),),((6,3),),((4,3),(7,3)),((4,4),),((3,3),)]+[((1,3),)]*4
    assert [(x,y) for k,x,y in a]==[(0,0)]*6+[(Q(1,4),Q(1,4)),(Q(733,2000),Q(2801,6000)),(Q(7,12),Q(7,12))]
    assert Q(2801,6000)-Q(1,4)<Q('.217')
    assert upperquad((0,4*radical(Q('.217'))[1],-Q('.217')-Q(1,4)),1,radical(2)[1])<Q('1.71')
    m,D=info(7)
    assert D[4][1]==Q(7,4) and D[4][6]==2 and D[1][6]==Q(3,4)
    assert (2*Q(7,4)+2)/3-Q(2,9)*D[1][6]<Q('1.71')
def distances():
    for r,T in [(8,[0,4]),(7,[2,0,5])]:
        m,d,lows=affirm(r,True)
        mm,D=info(r)
        assert m==mm
        assert all(d(i,j)==D[i][j]for i in range(r+1)for j in range(r+1))
        if r==8:
            assert min(D[i][8] for i in T)==Q(8,5)
            assert D[0][4]==Q(1,15)and Q(11**2,4*60)>=Q(2,5)
            stop=10
        else:
            assert D[2][0]==D[0][5]==Q(1,6)
            assert D[4][7]==3 and all(D[i][4]+D[i][7]==3 for i in T+[3])
            assert D[2][5]==Q(1,3)and Q(6**2,4*12)>=Q(2,3)
            stop=5
        cnt=0
        for n in range(1,r+2):
            for S in combinations(range(r+1),n):
                w=sum(m[i] for i in S)
                if w>stop:continue
                cnt+=1
                loss=max(d(i,S) for i in T)*max(Q(1,2),Q(w*w,4))
                if r==8:
                    assert loss>=Q(2,5)
                    if w<=4 and S not in [(3,),(1,)]:assert loss>=Q(3,5)
                elif S!=(1,):assert loss>=Q(2,3)
                else:assert loss==Q(5,12)
        print('E',r,cnt,'small supports verified')
def test88():
    # a,b are lower endpoints of h intervals, A,B the upper endpoints
    def row(a,b,A,B):
        w=Q(3,4)
        d88=max(4*A-A*A,Q('1.756')+maximum(B*B)-w)
        root=radical(Q(8,5)*(a*a+b*b))[0]-radical(d88-w)[1]
        low=w+max(0,root)**2
        return low-max(Q(4,5)*A,f(B*B/30))
    N=100
    margins=[row(Q(i,N),Q(j,N),Q(i+1,N),Q(j+1,N)) for i in range(100,177) for j in range(i,177)]
    print('88 intervals',len(margins),'lower gap x 1e6',int(min(margins)*10**6))
    assert min(margins)>0
    m,D=info(8)
    assert D[0][3]+D[6][3]==1 and D[0][8]+D[6][8]==3
    assert D[0][3]+Q(9,4)*D[5][1]==Q(23,24)
    assert D[0][8]+Q(9,4)*D[5][8]>5
    assert D[5][1]+D[2][1]-Q(4,9)==Q(1,36)
    assert D[5][8]+D[2][8]==Q(13,4)
    for d,c,kind in [(3,Q(2,3),'33'),(5,Q(1,24),'31'),(Q(13,4),Q(1,36),'11')]:
        vals=[]
        for i in range(100,177):
            a,b=Q(i,100),Q(i+1,100)
            if kind=='31' and a*3>2*Q('1.77'):continue
            if kind=='33' and a*a>2:continue
            w=Q(3,4)
            low=w+max(0,a*radical(d)[0]-radical(Q('3.657')-w)[1])**2
            vals.append(low-(c*b if kind=='33'else f(c*b*b)))
        print(kind,'lower gap x 1e6',int(min(vals)*10**6))
        assert min(vals)>0
def test78():
    a,D=info(7);b,E=info(8)
    assert (E[0][8]+E[4][8])/2-E[0][4]/4==Q(97,60)
    assert D[3][1]+E[2][3]==1 and E[2][8]==Q(7,4)
    for w,M in [(Q(5,6),Q('1.71')),(Q(8,9),Q('1.75')),(1,Q('1.975'))]:
        assert 2*(M-w)<Q(9,4)
        # 8 component, coefficient 1/4. Works for the ideal case and for short heights.
        U=w+Q(2,5)-(M-w)/3
        assert U>Q(4,5) and U>f(Q(1,30))
        # switching 7; mean over two rows and two columns
        s=Q(5,18)+Q(3,8)
        t=Q(101,240)-Q('.822')/2
        L=w+s+Q(101,240)-(Q('1.905')-w)/2-(M-w)/3
        assert s>2*radical(Q(1,12))[1]-Q(1,12) and t>0
        assert L>f(Q(1,12))
        print('78',w,'switch gap x 1e6',int((L-f(Q(1,12)))*10**6))
        A=w+Q(5,8)+Q(7,16)-(Q('1.905')-w)/2-(M-w)/3
        assert A>1 and Q(5,8)+Q(7,16)-Q('.822')/2>Q(1,2)
    # 778
    assert Q(3,4)+Q(3,8)+Q(2,5)-Q(1,3)>Q(4,5)*radical(2)[1]
    assert Q(3,4)+Q(3,8)>f(Q(2,30))
    assert Q(3,4)*(Q(19,48)+Q(1,12))>Q(1,3)
    assert Q(3,4)*Q(3,8)>Q(1,4)
    # 777
    assert Q(5,4)>radical(Q(4,3))[1] and Q(5,4)>f(Q(1,9))
    assert D[3][1]+D[0][1]==1
def run():
    affine8();low7();distances();test88();test78()
    for n,total in [(22,189),(23,136)]:
        rows=(base/('mixed%d.tsv'%n)).read_text().splitlines()
        assert len(rows)==total+1
        out=[rows[0]];cnt=Counter()
        for row in rows[1:]:
            names,stage,tags=row.split();l=names.split('+')
            p='7'*l.count('E7')+'8'*l.count('E8')
            if stage=='none':
                assert not p
                out.append(row);continue
            assert stage=='several' and p in ('78','88','777','778')
            cnt[p]+=1
            r=[t for t in l if t not in ('E7','E8')]
            if p=='88':assert v(r)>=Q(3,4)
            elif p=='78':
                if 'A1'in r:assert v(r)>=1
                elif v(r)<Q(8,9):assert v(r)>=Q(5,6)
            else:assert not r
        (base/('grid%d.tsv'%n)).write_text('\n'.join(out)+'\n',encoding='ascii')
        print(n,sorted(cnt.items()),'remaining without E7,E8',len(out)-1)
if __name__=='__main__':run()
