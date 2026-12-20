"""B23 at support 3,11,1.15. Cross-comparison at direction 16."""
from endpair23 import *
def gfar(u,h,c=2):
    D=u*(16-u)+28*h*h-1
    return row({u:2,16:D/16-Q(u,8)-h,23:h},(2+D)*low(Q(1,8))-c)
def slope(h):
    return row({23:1,16:Q(7,2)*h-1},56*h*low(Q(1,8)))
def cases16(f):
    h=Q('2.732')
    yield 'high',[slope(h)]
    for j in range(4,10):yield 'high',[gfar(j,h)]
    h=Q('2.618')
    yield 'five',[slope(h)]
    for j in (5,6):yield 'five',[gfar(j,h)]
    h=Q('2.4142')
    yield 'four',[slope(h)]
    for j in range(5,9):yield 'four',[gfar(j,h,Q('1.70'))]
    yield 'three',[caprow(f,16,8,{17:Q(32)}),caprow(f,16,8,{14:Q(8),17:Q(32)})]
def prove(prop=None):
    src=root/'cycle23.json'
    dst=root/'cycle23.tsv'
    lines=(root/'eighteen23.tsv').read_text().splitlines()
    key='3+11+1.15'
    left=[s for s in lines if s!='B\tc3\t'+key]
    assert len(left)+1==len(lines)
    assert 1+low(3)>Q('2.732') and 1+(1+low(5))/2>Q('2.618')
    # cos(pi/8)^2 < (1+2cos(pi/5))^2/8 < cos(pi/9)^2
    assert (2+high(2))/4<(3+low(5))**2/32
    assert (3+high(5))**2/32<Q('0.939')**2
    assert 8*939**3-6*939*10**6-10**9<0
    assert Q(30,16)<2 and Q(56,16)>3
    # h=1+sqrt(2). No radius 2 terminal-only projection.
    assert (1+low(2))**2/8>(3+high(5))/8 and (1+high(2))**2/8<Q(3,4)
    assert Q(17,20)**2*3>Q(15,8)
    assert (1+high(2))/2<4/(1+high(5)) and Q(4,3)/2<Q(17,20)**2
    assert Q(1,4)<Q(9,32)<Q(1,2)
    # If a squared height exceeds one the left contact falls in a gap.
    up=Q(15,8)-Q(17,20)**2
    assert up==Q(461,400) and Q(7,4)/up-1>Q(1,2)
    b=Q(314,1900)
    assert (1-b*b/2+b**4/24)**2 < (4+2*low(2))/7
    assert (4+2*high(2))/7 < (1+low((5+low(5))/8))/2
    # S_m=7/(4(1+cos(pi/m))). Pair sum cannot equal 15/8.
    def val(v):return Q(7,4)/(1+v)
    a,b=(1+low(5))/4,(1+high(5))/4
    c,d=low(Q(3,4)),high(Q(3,4))
    u=high((2+high(2))/4)
    assert Q(3,4)>high(Q(1,2))
    assert val(b)+val(u)>Q(15,8)>val(a)+val(Q('0.939'))
    assert 2*val(d)>Q(15,8)>val(c)+val(Q('0.9'))
    assert 8*9**3-4*9**2*10-4*9*10**2+10**3<0
    f=Fan('B',23);e=Engine(f)
    g=groups3(e)(key)
    assert len(g)==2
    s=((1,3),(15,3))
    i,H,U=next(x for x in radii(f,s)if x[0]==16)
    assert H==8 and U=={j:8 for j in range(1,16)}
    end=endings(f,i,U)
    assert [t[0]for t in end]==[ ((17,4),), ((18,3),)]
    assert all(t[0] in f.W for t in end)
    opts=plan(f,s,i,H,U)
    assert [t for t,_ in opts]==[ ((17,4),),None,((18,3),),None]
    choices=[W for t,W in opts if t is None]
    assert all(all(row0 in g[k]for row0 in W)for k,W in enumerate(choices))
    known=[((3,3),),((11,3),),s]
    assert [L for L in limits(e,known,[])if len(L)>1]==[choices]
    # Distances from the far B7 leaf, and the two A15 cyclic steps.
    assert [Q(7-i,2) for i in range(2,7)]==[Q(5,2),2,Q(3,2),1,Q(1,2)]
    assert Q(15,8)+Q(17,20)**2>2
    assert 1-Q(15,32)<Q(17,20)**2 and Q(1,2)<Q(17,20)**2
    assert Q(7,2)+1-2-1==Q(3,2)
    assert Q(7,16)*2==Q(7,8)
    book=[] if prop else json.loads(src.read_text())
    used=Counter()
    def check(L,a):
        index=sum(used.values())
        if prop:
            v,w,_=prop(f,L,1000)
            if not exact(f,L,w):v,w,_=prop(f,L,25000)
            book.append(w)
        assert exact(f,L,book[index]),(index,a)
        used[a]+=1
    for num,Y in enumerate(g):
        for j,P in enumerate(targetC(23,True,1)):
            L=Y+tenth(23,True)+P
            if not num or j<3:check(L,'old')
            else:
                for tag,W in cases16(f):check(L+W,tag)
    assert sum(used.values())==len(book)
    if prop:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert left==dst.read_text().splitlines()
    print('removed 1, remaining',len(left)-1,'certificates',len(book),used)
if __name__=='__main__':prove()
