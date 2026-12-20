"""Known completion, long and short alternatives with exterior energy boxes."""
from smallrank import *
from sixteen import omit
def basic():
    for i in range(71):
        d,h=Q(i,100),Q(i+1,100)
        vf=d/(1+high(1+d*d))
        assert vf*vf+min((1-h)**2,L(1/(1+4*h*h)))>Q('.181')
    for q,x in [(Q4,'.071796'),(Q2,'.17157'),(Q(1,3),'.101'),(Q(7,12),'.21543'),(Q(3,4),'.33'),(Q(523,800),'.226')]:
        assert L(q)>Q(x)
    for r,m,p,v in [(20,'.226','.21543','.103'),(21,'.200','.17157','.169'),(22,'.181','.17157','.098')]:
        h=Q(v)
        assert h*h+Q(p)>Q(m) and (1-h)**2*r/16+Q(p)>1
    for r,m,p,v in [(21,'.145','.101','.21'),(22,'.142','.071796','.27')]:
        h=Q(v)
        assert h*h+Q(p)>Q(m) and (1-h)**2*r*523/6400+Q(p)>1
    for r,v in [(23,304),(24,280),(25,320)]:
        a=Q(r*523,6400)
        x=Q(v,1000)
        assert x<a*(1-x) and x*x+a*(1-x)**2>1
    for v,p,m in [(393,71796,226),(359,71796,200),(381,0,145),(426,0,181),
                  (331,71796,181),(375,0,140),(405,0,164),(304,71796,164)]:
        assert v*v+p>1000*m
    assert Q('.267')**2<Q('.071796') and Q('.64644')<1-high(Q(1,8))
    assert Q('2.43')==3-Q('.07')-Q2
    assert Q('2.86')==Q(15,4)-Q(7,4)*Q('.07')-(1-Q('.93')/4)
    assert (6*high(2)-8)/7<Q('.07')
    assert Q('.31')**2+Q('.071796')>Q('.164')
    assert 3*Q('.071796')>Q('.21538')
    assert Q(22,16)*Q('.8')**2+Q('.2')**2+Q('.101')>1 and Q(22,16)*Q('.9')**2>1
def impossible(lo,hi):
    return hi<0 or 0<lo<=hi<Q2 or Q2<lo<=hi<root(Q2) or high(Q2)<lo<=hi<root(L5)
def test_wall(r,isfork,q,j):
    if isfork:
        h=Q(r,8)+Q(q,24)-1
        dot=Q2
    else:
        h=Q(j,2)+Q(q,24)-1
        dot=Q(1)
    bad=[]
    for a,d in ([(Q4,Q4),(Q2,0),(0,Q2)] if q==12 else [(0,Q4),(Q4,0)]):
        assert a+d==Q(q,24)
        ll=root(h)-high(a);uu=high(h)-root(a)
        if uu<1 or impossible(ll/2-dot,uu/2-dot) or impossible(ll/2-high(d),uu/2-root(d)):continue
        bad.append((a,d))
    return bad
def direction(b,i):return b.r if b.t=='D' and i==b.r-1 else i
def short(b,c,U,restrict=False,linked=False,fork=False):
    assert b.exception
    # retain the forced record, with other records tested against it
    C=single(1,3,6)
    cut(b,rule=lambda v:v[3]>=b.H or ((v[0],b.q(v))==C if restrict else v[1]))
    require(b,C)
    u=Q(U,1000)
    for i in range(1,b.r+1):
        l=Q2 if i==1 else Q(direction(b,i),8)
        y=b.normal[i-1]
        if i>1:y=max(y,(root(l)*Q(93,200)*M)//1)
        if i==8:y=max(y,750000000)
        for a in {Q(0),c}:
            s=l+a
            if s<1:bound=1-high(1-s)
            elif not linked:continue
            elif s==1:bound=Q(3,4)
            else:
                g=min(1,s-1)
                bound=1+(s-1+g)*Q(93,200)-high(g)
            y=max(y,(bound-high(a)*u)*M//high(l))
        b.normal[i-1]=y
    if linked:
        assert c==Q4
        rejected=[]
        for i in (13,14,16,19,20,21):
            if b.t=='D' and i>b.r-2:continue
            assert not test_wall(b.r,False,12,i)
            rejected.append(single(i-1,3,12))
        assert not test_wall(b.r,False,6,20)
        rejected.append(single(19,3,6))
        if b.t=='D':
            assert not test_wall(b.r,True,6,b.r)
            rejected.extend(single(k,3,6) for k in (b.r-1,b.r-2))
            if b.r==22:
                assert test_wall(b.r,True,12,b.r)==[(Q4,Q4)]
                if fork:
                    for j,l,d in [(15,2,'2.43'),(20,Q(11,4),'2.86')]:
                        b.normal[j]=max(b.normal[j],Q(d)*M//(2*high(l)))
                else:rejected.extend(single(k,3,12) for k in (20,21))
        cut(b,rejected)
    return b
def longer(b,h,forced=None):
    if forced:require(b,forced)
    cut(b,rule=lambda v:v[3]>=b.H or ((v[0],b.q(v))==forced if forced else v[1]))
    for i in range(2,b.r+1):
        l=Q(direction(b,i),4)
        b.normal[i-1]=max(b.normal[i-1],root(l)*M*(100-h)//200)
    b.normal[3]=max(b.normal[3],646440000)
    return b
def interval(grid):
    assert all(l<h for l,h in zip(grid,grid[1:]))
    return zip(grid,grid[1:])
def cases24(A,P):
    r=int(A[0][1:]);s=A[1]
    assert A[-1]=='a1' and P[-1]==0
    start=lambda:block(A,P)
    if r==20:
        assert P[0]>774000000
        if s=='A1':
            assert A[1:-1]==['A1']*3 and L(Q(3,4))*M+P[0]>M
        else:
            assert s in ('A2','I2') and A[2]=='A1'
            yield spec(short(start(),Q(1,3),393,True),784570000)
        return
    if r==21:
        if s=='A1':
            assert P[0]>800000000 and A[1:-1]==['A1']*2
            yield spec(short(start(),Q4,359,True),828430000)
            return
        assert P[0]>855000000 and s in ('A2','I2')
        yield spec(short(start(),Q(1,3),381,True),899000000)
        grid=[0,21]
        price=101000000
    else:
        assert r==22 and A[1:]==['A1','a1'] and P[0]>819000000
        yield spec(short(start(),Q(0),0,True),828430000)
        if A[0]=='D22':
            yield spec(cut(start(),[single(i,3,q) for i in (20,21) for q in (0,6)]),858000000)
        else:assert P[0]>858000000
        for f in range(1+int(A[0]=='D22')):
            for l,h in interval([267,276,285,295,305,315,328,345,365,390,426]):
                yield spec(short(make(A,P,0),Q4,h,True,True,f),M-max(P[1],l*l*1000))
        grid=[0,21,24,27];price=P[1]
    for l,h in interval(grid):
        for forced in [single(0,4,6),single(1,3,12)]:
            yield spec(longer(start(),h,forced),M-price-l*l*100000)
def cases25(A,P):
    s=A[1]
    r=int(A[0][1:])
    assert A[-1]=='a1'
    get=lambda:make(A,P,0)
    if r==21:
        assert A[2]=='A1' and s in ('A2','B2','I2')
        yield spec(get(),800000000)
        return
    if r==22:
        if s=='A1':
            assert A[1:3]==['A1','A1']
            yield spec(get(),819000000)
            yield spec(short(get(),Q4,331),828430000)
        else:
            assert s in ('A2','B2','I2')
            yield spec(get(),860000000)
            if s!='B2':yield spec(short(get(),Q(1,3),375),899000000)
        return
    assert r==23 and A[1:]==['A1','a1'] and P[1]==71796000
    yield spec(get(),836000000)
    for l,h in interval([0,22,26,28,31]):
        yield spec(longer(get(),h),M-P[1]-l*l*100000)
    cuts=([267,290,310,340,375,405] if A[0]=='B23' else
        [267,269,271,273,275,277,279,282,285,288,291,295,300,305,311,318,327,337,350,365,385,405])
    for l,h in interval(cuts):
        yield spec(short(get(),Q4,h,True,True),M-max(l*l*1000,P[1]))
def run():
    basic()
    stage('rank25','rays25',cases25)
    stage('side24','rays24',cases24)
if __name__=='__main__':run()
