"""Check the last two rank-27 and six rank-26 isolated-ray families."""
from reduction import *

def long_move(b,v):
    band(pure(b),v,4)
    b.normal[3]=max(b.normal[3],646440000)
    return b

def final27(F,P):
    t=F[0][0]
    assert t in 'BD' and F==[t+'26','a1'] and P[1]==0
    def new():return make(F,P,0)
    yield 'base',new(),862000000
    assert 37**2*100000<138000000<39**2*100000
    for a in range(23,38,2):
        yield 'long'+str(a),long_move(new(),10*(a+2)),M-max(56600000,100000*a*a)
    for j in (26,23,24):
        b=small(new())
        last(b,j,70,Q('.71') if j==26 else Q(1,2))
        yield 'small' if j==26 else 'gap'+str(j),b,M
    for i in (22,18,14,10):
        b=small(new())
        for j in range(22,i-1,-4):last(b,j,70,Q(1,4) if i==j else Q(1,2))
        if i==10:exclude(b,9)
        yield 'left'+str(i),b,M
    points=sorted(set(GRID)|{332,334}|set(range(535,550)))
    for a,u in pairwise(points):
        tag='f'+str(a)
        cap=M-energy(a)
        def fresh():
            b=raised(finite(new(),a,u,372),u)
            if a>500:extended(b)
            if a>=700:exclude(b,3)
            return b
        if a==499:
            assert u==501
            yield tag+'none',exclude(fresh(),3),cap
            for l,v in pairwise([236,280,300,318,342,372]):
                b=both(raised(finite(new(),a,u,v),u),v)
                yield tag+'c'+str(v),b,M-max(55700000,1000*l*l)
        elif t=='D' and a==332:
            assert u==334
            yield tag+'no',nofork(fresh()),cap
            yield tag+'big',fresh(),960000000
            val=dual(Q(9,13),Q(1,10),Q(1,5))
            yield tag+'spin',push(fresh(),min(val,J2(10,13))),cap
        elif t=='D' and a==539:
            assert u==540
            yield tag,exclude(fresh(),((3,4),)),cap
        else:yield tag,fresh(),cap

def farther(b,u,j):
    force(b,((1,3),),12,False)
    t=1-Q(u,1000)
    for i in range(2,26):
        q=Q(25 if b.t=='D' and i==24 else i,4)
        b.Y[i-1]=max(b.Y[i-1],(t*t*q-(1-t)**2)*M//(2*high(q)*t))
    b.Y[3]=max(b.Y[3],646440000)
    q=Q(j,4)
    d=high(2)-t/2 if j==25 else high(Q(1,2))
    v=(2+(q-1)*t-d)*M//(2*high(q))
    b.Y[j-1]=max(v,b.Y[j-1])
    if b.t=='D' and j==25:b.Y[23]=max(v,b.Y[23])
    if j==17:
        assert b.t=='D'
        exclude(b,20,21,22,((23,3),(24,3)),((22,4),))
        for i in (20,21,22):drop(b,((i,3),),6)
    return b

def final26(F,P):
    T,*rest=F
    t=T[0]
    def new():return make(F,P,0)
    if ini.rank(T)==24:
        assert rest==['A1','a1']
        yield 'base',new(),855000000
        yield 'long',long_move(new(),280),M-P[1]
        return
    assert ini.rank(T)==25 and rest in (['A1'],['a1'])
    if rest==['A1']:
        yield 'base',new(),878000000
        yield 'root',force(new(),((0,4),),6,False),914214000
        for a,u in pairwise([292,310,325,350]):
            for j in ([25,21,22,23,17] if t=='D' else [25,21,22,23]):
                yield f'j{j}_{a}',farther(new(),u,j),M-max(85786000,1000*a*a)
        grid=[707,708,720,740,760,780,800]
        bound=350
    else:
        yield 'base',new(),898000000
        for a,u in pairwise([0,24,26,28,30,31,32]):
            yield 'long'+str(a),long_move(new(),10*u),M-a*a*100000
        grid=sorted(set(GRID)|{332,334,340,342,343,345,385,390,395,400,405,
                    553,556,558,565,575,580,585,594,595,600,605,615,620,705,707}|set(range(535,550)))
        bound=320
    refined={342,380,385,390,395,400,405,499,550,553,556,558,565,575,580,
             585,590,594,595,600,605,610,615,620,622,642,660,680,700,705,707}
    for a,u in pairwise(grid):
        e=energy(a)
        piv=[0,bound]
        if rest==['a1'] and a in refined:piv=[0,170,180,185,200,210,230,245,260,275,290,305,320]
        for l,v in pairwise(piv):
            if v*v*1000<e:continue
            cap=M-max(e,l*l*1000)
            def make_box():
                b=boost(finite(new(),a,u,420),a,u,v)
                if 500<a<u<707:extended(b)
                return b
            if t=='D' and a==594:
                assert u==595
                yield f'f{a}n{l}',nofork(make_box()),cap
                yield f'f{a}s{l}',exclude(make_box(),((0,7),)),cap
            else:yield f'f{a}_{l}',make_box(),cap

def run_rays(n):
    src,tag,gen=('forest26','lengths26',final26) if n==26 else ('close27','finish27',final27)
    d=load(tag)
    seen=Counter()
    for k,F,P in rows(BASE/(src+'.tsv')):
        for label,b,cap in gen(F,P):
            key='+'.join(F)+'_'+label
            try:b.check(b.exception,cap,d.pop(key))
            except Exception:
                print('FAILED',key)
                raise
            seen[k]+=1
    assert not d and len(seen)==(6 if n==26 else 2)
    report(tag,groups=seen)
if __name__=='__main__':
    for n in (27,26):run_rays(n)
