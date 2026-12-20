"""Rebuild all simply laced D24,25 cliques and propose entirely new multipliers."""
from fork import *
def near(s,F):
    n,X=s.n,s.X
    assert (4,)in F and (10,)in F
    if (1,1)not in F:
        yield [2-X[1]-X[2]/2]
        for k in range(n-8,n-1):
            y=R(k-2,2)+4
            yield [y*one-(y/2-R(7,2))*X[2]-4*X[1]-X[k]]
        return
    a=1-X[2]/2
    mid=2+X[2]-2*X[1]
    def V(i,k=0):
        if i==0:return mid
        if i<0:return mid+2+X[2]-2*X[3]
        return mid+R(i,2)*a+X[2]-(2*X[k]if k else X[i+2])
    L=R(n-10,2)
    base=V(8)
    A=[(2-2*L)*a+2*L*base+2*V(n-2,n)-4]
    for k in (n-1,n):
        for h in (0,1,2,4,5,6,7,8):
            size=6 if h==0 else 9-h
            t,d,z=(V(0),4,R(1,3))if h==1 else (V(-1),4,R(1,4))if h==2 else (V(8-size),R(size,2),R(2,size))
            A.append((2-L)*a+L*base/2-base+V(n-2,k)+z*(t-base-d*a)+z*z*d*base/2-(1 if h>=7 else R(2,3)))
    for i,m in [(0,2),(2,2),(3,3),(4,4),(5,3),(6,2)]:
        d=R(n-8,2)+R(i*(8-i),4*m*m)
        y=2*d+R(1,2)-1-(d/2-R(9,8)-R(i,4*m))*X[8]-2*X[n]-2*X[i]/m
        for x in A:yield [y,x]
def chain(s,F):
    n,X=s.n,s.X
    assert (3,) in F and (11,)in F
    h=Form({-1:R(1)})
    a=h-X[1]/2
    tip=2*X[n]if n==25 else X[n]+X[n-1]
    def V(i):
        return (R(i,2)+2)*h+(2-R(i,4))*X[1]-(X[i+1]if i<n-1 else tip)
    def rigorous(form):
        t=form.pop(-1,0)
        return form+t*(up if t<0 else dn)(R(1,2))
    k=n-1
    U=V(k)
    primary=(1,15)not in F
    for e in eights(s,tip,'aux'):
        if primary:
            tails=[V(21)-1,U+tip-2*X[n]-1,U+a/2-R('1.4143')]if n==24 else [None]
            for t in tails:
                for v in high(V,a,12,k,2):yield [e]+([rigorous(Form(t))] if t else [])+[rigorous(v)]
        else:
            for p in (16,20):
                for v in high(V,a,p,k,2):yield [e,rigorous(v)]
            if n==25:
                for v in high(V,a,16,17,6):yield [e,rigorous(v)]
                yield [e,rigorous(U-1)]
            else:
                for v in high(V,a,20,k,1,stop=5,der=False):yield [e,rigorous(v)]
def options(s,F):
    n,X=s.n,s.X
    for w,i in [(3,9),(4,8)]:
        if (w,)not in F:continue
        if (i+2,)in F:
            yield from (chain if w==3 else near)(s,F)
        else:
            yield [dn(R(i,i+1))-R(s.norm[i+1],M)*X[i+1]]
            z=R(9*(n-i),2)+4
            yield [z*dn(R(i,2))+dn(R(2,i))-4-(z/2-R(1,i)-3)*X[i]-6*X[k] for k in (n-1,n)]
        return
    yield []

def runone(n):
    s=System(n)
    C=Counter();floor={}
    with (here/f'fork{n}.tsv').open('w')as f:
        for F in s.compatible():
            C['subsets']+=1
            assert (3,)not in F or (4,)not in F
            g='base'
            if (3,)in F:g='chain'if (11,)in F else 'force11'
            if (4,)in F:g='near'if (10,)in F else 'force10'
            base=s.rows(F,True)
            for i,e in enumerate(options(s,F)):
                assert all(-1 not in r for r in e)
                value=trial(e+base)
                assert value>M,(n,F,g,i,value)
                print(F,g,i,value,file=f,sep='\t')
                C[g]+=1
                floor[g]=min(floor.get(g,10*M),value)
            if C['subsets']%250==0:print(n,C,flush=True)
    assert (C['near'],C['chain'])==((1320,1728)if n==24 else (1980,2952))
    print(n,C,floor)
if __name__=='__main__':
    for n in map(int,sys.argv[1:]or (24,25)):runone(n)
