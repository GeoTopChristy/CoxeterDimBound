"""All four large-block rows, when the single outer direction is finite."""
from small25 import *
from lengths26 import *
from copy import copy

def stock25(second):
    if not second:
        for j in [14,1,13]:
            r=int(j!=14)
            L=j*(16-j)+16*r
            g=L-1-2*j-32*r
            t=1 if j==14 else 2
            assert g==-t*t and L+t*t-1-2*j-32*r==0
            C={j-1:8*high(j)}
            if r:C[16]=8*high(17)
            yield C,L+1-2*t+t*t
    else:
        for j in [8,7,9]:
            L=4*j*(16-j)+16
            assert L-1-4*j>0
            yield {j-1:16*high(j),16:8*high(17),15:Q(L-1-4*j)},L+33-4*high(8)

def extra24(b,second):
    assert b.r==24 and b.t=='D'
    b.K=[r.copy()for r in b.K]
    for raw,y in stock25(second):
        assert all(t>=0 for t in raw.values()) and y>0
        d=high(sum(a*c*b.K[i][j] for i,a in raw.items()for j,c in raw.items())/M)
        col=[sum(a*r[i]/d for i,a in raw.items())//1+1 for r in b.K]
        for r,u in zip(b.K,col):r.append(u)
        b.K.append(col+[M+1])
        b.Y.append(y*M//d);b.normal.append(y*M//d)
        for v in b.V:v[4].append(0)
    b.r=len(b.K)
    return b

def plus24(b,second):
    hold26(b,((23,3),),0)
    if not second:
        hold26(b,((0,3),(14,3)),0)
    return extra24(b,second)
def creator(F,P):
 b=choose27(F,P,0)
 def new():
    a=copy(b)
    a.V=[(s,m,x,y,Y.copy(),f)for s,m,x,y,Y,f in b.V]
    a.normal=b.normal.copy();a.Y=b.Y.copy();a.compat={}
    return a
 return new

def mfin(new,a,u,v):
    b=boost26(finite27(new(),a,u,400),a,u,v)
    if a>500 and u<707:single(b)
    return nos(b) if b.t=='D'else b

def bounds25():
    assert Q(707,1000)**2<Q(1,2)<Q(708,1000)**2
    for j in range(1,16):
        for u in [1,2,3]:
            h=Q(j*(16-j)*u,32)
            assert h!=1 and all(h+Q(v,4)!=1 for v in [1,2,3])
    assert 2*Q(208,1000)/(1-Q(208,1000)**2)<Q(1,2)
    assert J2(1,9)**2>29000000*M and J2(2,3)<646000000
    assert Q('.354')**2>Q(1,8)
    assert J2(1,2)>393000000
    assert Q('.208')**2>Q('.043')
    assert Q(707,1000)*high(2)<1

def limits4(F):
    return {'B24+A1':(889500000,333,750),'B24+a1':(900000000,317,708),
            'D24+A1':(846000000,393,940),'D24+a1':(859000000,376,708)}['+'.join(F)]
def sets4(F,P):
    n=creator(F,P)
    lowprice,vcap,end=limits4(F)
    start=0 if F[1]=='a1'else 707
    assert lowprice+vcap**2*1000>M
    if start:assert 2*Q(vcap,1000)/(1-Q(vcap,1000)**2)<Q(end,1000)
    yield 'base',n(),lowprice
    if F[0]=='D24':
        for h in (0,1):
            if start:
                assert P[1]==85786000
                yield 'spin'+str(h),plus24(n(),h),914214000
            else:
                yield 'spin'+str(h),plus24(n(),h),957000000
                b=n()
                b.V=[v for v in b.V if v[3]>=2*b.H]
                b.normal=[max(y,J2(2,3))for y in b.normal]
                yield 'lowspin'+str(h),plus24(b,h),971000000
    # All d endpoints are thousandths. For a=499 the special rule in finite27
    # is used only on [499,500], including the endpoint 500.
    pts=sorted({k for k in grid+[start,end]+list(range(0,end,10))if start<=k<=end})
    for a,u in zip(pts,pts[1:]):
        assert a!=499 or u==500
        l=J2(a*a,1000000+a*a)
        floor=l//10**6
        if floor>vcap:continue
        def pick(A,V):
            cap=M-max(A*A*1000,l*l//M)
            return f'{a}_{A}',mfin(n,a,u,V),cap
        split=F[0]=='D24' and a in (707,708,710,720,730,740,750,760) or F[1]=='a1'and a in (350,400,499,500,570,610,630,700)
        if not split:yield pick(floor,vcap)
        else:
            step=2 if a in (499,500) else 10
            for A in range(floor,vcap+1,step):
                yield pick(A,min(A+step,vcap))

def runfinite(prop=None):
    bounds25()
    src=base/'finite25.json'
    book={}if prop else json.loads(src.read_text())
    seen=set()
    nt=nodes=0
    for F,P in rows25('small25'):
        before=nt;n0=nodes
        for key,b,cap in sets4(F,P):
            name='+'.join(F)+'_'+key
            assert name not in seen
            seen.add(name)
            if prop:book[name]=[]
            assert b.check(b.exception,cap,book[name],prop),(name,cap)
            nt+=1;nodes+=b.cells
        print(F,nt-before,nodes-n0,flush=True)
    assert set(book)==seen
    if prop:src.write_text(json.dumps(book,separators=(',',':')))
    print('finite f covered, trees',nt,'nodes',nodes,'ideal f still to check')
if __name__=='__main__':runfinite()
