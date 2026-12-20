"""26, disconnected. Finite and ordinary ideal rays, and the longer cusp move."""
from forest26 import *
from copy import copy as shallow
def boost26(b,d,u,v):
 # input d<=true d<=u (times 1000); v upper y_f in thousandths
 D=Q(d,1000);U=Q(u,1000);V=Q(v,1000)
 lo,hi=D*D/(1+D*D),U*U/(1+U*U)
 a=1/(1+4*U**2)
 mix=(1+U**2)/(1+4*U**2)
 J=lambda x:J2(x.numerator,x.denominator)
 g=min(J(mix),J(1-hi))
 if a+lo<1 and a>=Q(1,4):g=min(g,max(J(a),(1-high(1-a-lo)-high(hi)*V)*M//high(a)))
 else:g=min(g,J(a))
 for i in range(b.r):
    z=max(M-1-down(b.k,b.a[i]*b.C[i][i]),M-u*10**6)
    for B in [b.Y,b.normal]:B[i]=max(B[i],min(g,z))
 for s,m,x,y,Y,f in b.V:
    if m:continue
    for i in range(b.r):
        B=sum(b.C[i][j]*b.w[j][l][1] for j,l in s)
        A=sum(b.C[i][j]*b.w[j][l][0] for j,l in s)
        t=Q(x*b.C[i][i],B**2);w=Q(y*b.C[i][i],A**2)
        if w+hi<1:
            Y[i]=max(Y[i],(1-high(1-lo-t)-high(hi)*V)*M//high(w))
        elif w<1:Y[i]=max(Y[i],J(t))
 return b
def hold26(b,s,q):
    j=next(i for i,v in enumerate(b.V)if v[0]==s and b.out[id(v[-1])]==q)
    b.Y=list(map(max,b.Y,b.V[j][-2]));b.normal=list(map(max,b.normal,b.V[j][-2]))
    b.V=[v for i,v in enumerate(b.V)if i==j or b.ok(i,j)]
    b.compat.clear()
    return b
def big25(b,u,force=2):
    hold26(b,((1,3),) if force==2 else ((0,4),),12 if force==2 else 6)
    for i in range(2,b.r+1):
        j=b.r if b.t=='D' and i==b.r-1 else i
        l=Q(j,4)
        # old s=.707, eta=1-v, M<=1/eta
        eta=1-Q(u,1000)
        y=(eta**2*l-(1-eta)**2)*M//(2*high(l)*eta)
        b.Y[i-1]=max(b.Y[i-1],y)
    b.Y[3]=max(b.Y[3],646440000)
    return b
def top25(b,u,j=25):
 big25(b,u)
 l=Q(j,4)
 v=Q(u,1000)
 h=high(2)-(1-v)/2 if j==25 else high(Q(1,2))
 val=(1+l+(1-l)*v-h)*M//(2*high(l))
 b.Y[j-1]=max(b.Y[j-1],val)
 if j==25 and b.t=='D':b.Y[23]=max(b.Y[23],val)
 return b
def longS(b,u):
 pure1(b);long27(b,u)
 b.normal[3]=max(b.normal[3],646440000)
 return b
def bounds26():
    assert Q('.35')**2>Q('.122') and Q('.32')**2>Q('.102')
    assert 1/(2*Q('.65'))<Q('.8')
    assert Q('.65')**2*Q(25,2)>4
    assert Q('.271')**2>Q('.145')-Q('.071796')
    assert Q('.29289')**2>Q('.145')-Q('.071796')
    assert Q('.381')**2>Q('.145')
    assert J2(1,2)**2>145000000*M and J2(1,3)**2>101000000*M
    assert Q('.21')**2>Q('.145')-Q('.101')
    assert 2*Q('.21')/(1-Q('.21')**2)<Q('.44')
    assert 2*Q('.271')/(1-Q('.271')**2)<Q('.59')
    assert J2(10000,10000+4*59**2)**2>Q('.127')*M**2
    assert Q('.135')**2>Q('.145')-Q('.127')
    assert 2*Q('.135')/(1-Q('.135')**2)<Q('.28')
    assert J2(10000,10000+4*28**2)**2>145000000*M
    assert Q('.64644')<1-high(Q(1,8))
    assert Q('.707')**2<Q(1,2)<Q('.708')**2 and J2(1,3)**2>101000000*M
    assert Q('.707')<Q(1,2)/(1-Q('.29289'))
    assert Q('.708')*Q('.594')<Q('.5')
    assert Q('.708')**2 < Q('0.51')
    # 25, gamma-radius collision on D spin.
    assert Q(17,8)*Q('.594')**2> (3+high(5))/8
    assert Q(17,8)*Q('.595')**2<(2+low(2))/4
    assert (2+high(2))/4<Q(41,48)<Q('.9396')**2
    assert Q('.9')**2*2-1>0 and Q('.595')<low(Q(1,2))
    # R=sqrt2 sphere at the far D25 vertex
    A=Q(21,8)
    for k in (21,22,23):
        L=A*low(Q(k-2,4))-Q(k,4)
        U=A*high(Q(k-2,4))-Q(k,4)
        assert 0<L<=U<Q(1,2)
    assert A*low(Q(11,2))-6>0 and A*high(Q(11,2))-6<Q(1,2)
    assert Q(1,2)<A*low(11)-23*high(Q(1,8))<=A*high(11)-23*low(Q(1,8))<Q('.707')
    for k in (21,22,23):assert A*high(Q(2*k-3,8))-Q(k,4)-Q(13,16)*low(Q(1,2))<0
    assert 2*Q('.35')/(1-Q('.35')**2)<Q('.8')
    assert Q('.8')**2/(1+Q('.8')**2)>Q('.39')
    assert 2*Q('.32')/(1-Q('.32')**2)<Q('.714')
def nY(b):
    # D25 Y sphere, R = sqrt(2)
    for i in (20,21,22):remove(b,[((i,3),)])
    remove(b,[((23,3),(24,3)),((22,4),)])
    for i in (20,21,22):bad(b,((i,3),),6)
    return b
def lengths26(F,P):
    T,*out=F
    t=T[0];r=int(T[1:])
    assert (r==24 and out==['A1','a1']) or (r==25 and out in (['A1'],['a1']))
    original=choose27(F,P,0)
    def new():
        b=shallow(original)
        b.V=[(s,m,x,y,Y.copy(),f)for s,m,x,y,Y,f in original.V]
        b.compat={};b.normal=original.normal.copy();b.Y=original.Y.copy()
        return b
    if r==24:
        yield 'base',new(),855000000
        yield 'long',longS(new(),28),M-P[1]
        return
    if out==['A1']:
        yield 'base',new(),878000000
        yield 'root',hold26(new(),((0,4),),6),914214000
        for a,v in [(292,310),(310,325),(325,350)]:
            for j in [25,21,22,23]+([17]if t=='D'else []):
                b=top25(new(),v,j)
                if j==17:nY(b)
                yield f'j{j}_{a}',b,M-max(85786000,a*a*1000)
        pts=[707,708,720,740,760,780,800]
        bound=350
    else:
        yield 'base',new(),898000000
        for a,v in [(0,24),(24,26),(26,28),(28,30),(30,31),(31,32)]:
            yield f'long{a}',longS(new(),v),M-a*a*100000
        pts=sorted(set(grid+[332,334,340,342,343,345,385,390,395,400,405,553,556,558,565,575,580,585,594,595,600,605,615,620,705,707]+list(range(535,550))))
        bound=320
    assert all(u<v for u,v in zip(pts,pts[1:]))
    for a,u in zip(pts,pts[1:]):
        cap=M-J2(a*a,1000000+a*a)**2//M
        def create(v):
            b=finite27(new(),a,u,420)
            boost26(b,a,u,v)
            if a>500 and u<707:single(b)
            return b
        piv=[0,bound]
        if out==['a1']and a in (342,380,385,390,395,400,405,499,550,553,556,558,565,575,580,585,590,594,595,600,605,610,615,620,622,642,660,680,700,705,707):
            piv=[0,170,180,185,200,210,230,245,260,275,290,305,320]
        for l,v in zip(piv,piv[1:]):
            if v*v*1000<M-cap:continue
            c=min(cap,M-l*l*1000)
            if t=='D'and a==594:
                yield f'f{a}n{l}',nos(create(v)),c
                yield f'f{a}s{l}',remove(create(v),[((0,7),)]),c
            else:
                yield f'f{a}_{l}',create(v),c
def lengths(propose=None):
    bounds26()
    path=base/'lengths26.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();counts=Counter();tot=0
    for F,P in tailrows26('forest26'):
        for tag,b,c in lengths26(F,P):
            label='+'.join(F)+'_'+tag
            assert label not in seen
            seen.add(label)
            if propose:data[label]=[]
            if not b.check(b.exception,c,data[label],propose):
                if propose:
                    print('failed',label,c,flush=True)
                    data[label]=None
                    continue
                raise AssertionError(label)
            tot+=b.cells;counts[F[0]+'+'+F[1]]+=1
    assert set(data)==seen
    if propose:path.write_text(json.dumps(data,separators=(',',':')))
    else:assert all(x is not None for x in data.values()) and len(counts)==6
    print('26 rays',counts,len(data),'tests,',tot,'nodes')
if __name__=='__main__':lengths()
