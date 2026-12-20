"""Rank 25. One outer exceptional component of rank two or three."""
from tri25 import *
from forest26 import rank2verify
def rows25(name):
    for l in (base/(name+'.tsv')).read_text().splitlines()[1:]:
        z,f,p=l.split()
        assert z=='all'
        yield f.split('+'),list(map(int,p.split(',')))
def reduced(b):
    return remove(single(no27(b)),[((1,4),)])
def spacings():
    rank2verify()
    a,b=Q('.90096'),Q('.90097')
    c,C=(3+low(5))/8,(3+high(5))/8
    # Entries are (floor of spectrum window, min s^2, max s^2, ceiling).
    H=Q(7,4)
    A3=[(0,Q(1,8),Q(1,8),Q(1,4)),(Q(1,2),2*c-1,2*C-1,c),
        (C,Q(3,8),Q(3,8),Q(3,4)),
        (b*b,Q(1,8)+low(2)/4,Q(1,8)+high(2)/4,(2+low(2))/4)]
    for l,d,D,r in A3:assert l<H*d<=H*D<r
    H=Q(15,8)
    S=[(0,4*a*a/3-1,4*b*b/3-1,Q(1,4)),
       (Q(1,2),Q(1,3),Q(1,3),c),
       (Q('.9397')**2,low(2)/3,high(2)/3,(5+low(5))/8),
       (Q(1,2),2*c-1,2*C-1,c),
       (b*b,1/high(5),1/low(5),(2+low(2))/4),
       (Q(1,2),Q(1,4)/(1-a*a)-1,Q(1,4)/(1-b*b)-1,c)]
    for l,d,D,r in S:assert l<H*d<=H*D<r
    assert J2(12,25)**2>125000000*M
    assert 3-2/(a*a)>Q(1,2)
    # B22 + A3, the middle node is ideal; both c6 and c11 are known.
    assert Q(1,4)<3*a*a-2<3*b*b-2<Q(1,2)
    assert 3*Q(1,2)*(2+low(2))/4-1>Q(1,4)
    assert Q(1,2)<Q(9,2)/8<c
    assert (1-high(Q(1,2)))**2+Q(3,2)*(Q(J2(1,5),M)-high(Q(1,3))*(1-low(Q(1,2))))**2>Q(89,1000)
    assert Q(J2(1,5),M)>high(Q(1,3))*(1-low(Q(1,2)))
    # B23 + A2
    assert J2(47,147)**2>95000000*M
    assert low(2)/3>Q(47,100)
    assert Q('.309')**2>Q('.095')
    assert (1-high(Q(3,100))-Q(309,2000))/high(Q(18,25))>Q('.790')
    assert Q('.723')**2*Q(23,3)>4 and (Q('.277')+Q(J2(1,4),M))**2>Q('.285')
def tasks(F,P):
    T,U=F
    cap=M-P[1]
    if T[0]=='D':
        assert T=='D22'and U=='a3'or T=='D23'and U in ('a2','b2','i2')
        yield reduced(choose27(F,P,0)),875000000
    def init():
        b=reduced(choose27(F,P,0))
        return nos(b)if T[0]=='D'else b
    if U=='a3':
        assert T[1:]=='22'
        yield init(),911000000
        yield remove(init(),[((5,3),)]),cap
        yield remove(init(),[((10,3),)]),cap
        b=init()
        assert dict(b.ranges)[12]==12
        yield bad(b,((1,3),),12),cap
    elif U=='a2':
        assert T[1:]=='23'
        yield init(),905000000
        if T[0]=='B':
            yield remove(init(),[((4,3),)]),cap
            b=init()
            b.normal[5]=max(b.normal[5],790000000)
        else:
            b=init()
            assert dict(b.ranges)[8]==8
            bad(b,((0,4),),8)
        yield b,cap
    else:
        assert T[1:]=='23'and U in ('b2','i2')
        yield init(),cap

def rowcheck(stem,prev,select,job,n,prop=None):
    src=base/(stem+'.json')
    book={}if prop else json.loads(src.read_text())
    seen=set();nt=nodes=0
    left=(base/(prev+'.tsv')).read_text().splitlines()[:1]
    for F,P in rows25(prev):
        f='+'.join(F)
        if not select(F):
            left.append('all\t'+f+'\t'+','.join(map(str,P)))
            continue
        assert f not in seen
        seen.add(f)
        if prop:book[f]=[]
        i=0
        for b,cap in job(F,P):
            assert b.exception
            if prop:book[f].append([])
            assert b.check(True,cap,book[f][i],prop),(f,i,cap)
            nt+=1;nodes+=b.cells;i+=1
        assert len(book[f])==i
    dst=base/(stem+'.tsv')
    if prop:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    assert set(book)==seen and len(seen)==n
    print(stem,'removed',len(seen),'trees',nt,'nodes',nodes,'remaining',len(left)-1)

def runrank(prop=None):
    spacings()
    rowcheck('rank25','tri25',lambda F:len(F)==2 and F[1]in ('a2','a3','b2','i2'),tasks,8,prop)
if __name__=='__main__':runrank()
