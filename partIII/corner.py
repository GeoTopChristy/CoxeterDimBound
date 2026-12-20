"""The remaining general-angle affine products. Exact bounds on height boxes."""
from mix import Q,base,v,cap,radical,up,down,data,mat,proof,F,lru_cache,spectrum
if not __debug__:raise RuntimeError("Enable assertions.")
def ranges(s,low,high):
    # H/R^2 = s beta^2, s is the square of the mark
    for m,x,y in spectrum():
        a=b=Q(s,2) if m==4 else Q(3*s,4) if m==6 else None
        if a==None:a,b=s*x*x,s*y*y
        if max(a,low)<=min(b,high):yield max(a,low),min(b,high)
    a=max(low,Q('.939')**2*s)
    while a<=high:
        b=min(a+Q('.02'),high)
        yield a,b
        if b==high:break
        a=b
def cases0(n=0):
    for d in ([n] if n else (22,23)):
        for s in (base/f'short{d}.tsv').read_text().splitlines()[1:]:
            yield s.split('+')
@lru_cache(None)
def ccap(l,r,T0,T1,w=Q(2)):
    # t^2 in [T0,T1], hence R >= sqrt(T0); gap in [l,r]
    f=cap(max(abs(l),abs(r)))
    u=min(28290000,up(4*radical(w)[1]))
    if l<=0<=r:return max(f,u)
    if r>0:return max(f,min(u,up(2*r/radical(T0)[0])))
    return f

def alone(t,k,a,b,p,q,rest):
    m,D,Z,_=data(t)
    C=[ccap(x*p-b,x*q-a,a,b,q/m[j])for j,x in enumerate(D[k])]
    for j in Z:C[j]=min(C[j],C[k])
    return proof(mat(t,p),[[0]],C,down(rest),120)

def box(t,k,rest,a,b,p,q,n=16):
    v0=v([t])
    q=min(q,(Q(cap(b),F)-rest)/v0)
    global boxes
    boxes+=1
    if q<p or alone(t,k,a,b,p,q,rest):return
    if n<1 or b-a+q-p<Q('.0001'):yield a,b,p,q
    elif b-a>=q-p:
        h=(a+b)/2
        yield from box(t,k,rest,a,h,p,q,n-1)
        yield from box(t,k,rest,h,b,p,q,n-1)
    else:
        h=(p+q)/2
        yield from box(t,k,rest,a,b,p,h,n-1)
        yield from box(t,k,rest,a,b,h,q,n-1)
def largest():
    best={}
    for l in cases0():
        t=l[0];best[t]=min(best.get(t,Q(9)),v(l)-v([t]))
    return best
def hor(t,k,rest,a,b):
    top=(Q(cap(b),F)-rest)/v([t])
    for p,q in ranges(data(t)[0][k],1/b,top/a):
        yield from box(t,k,rest,a,b,max(Q(1),p*a),q*b,n=12)
def joint(t,k,p,q,u,j,P,Q1,a,b):
    m,D,Z,_=data(t);n,E,Y,_=data(u)
    C=[]
    for i,x in enumerate(D[k]):
        for w,y in enumerate(E[j]):
            c=ccap(x*p+y*P-b,x*q+y*Q1-a,a,b,min(q/m[i],Q1/n[w]))
            if i in Z:c=min(c,ccap(y*P-b,y*Q1-a,a,b,min(q/m[k],Q1/n[w])))
            if w in Y:c=min(c,ccap(x*p-b,x*q-a,a,b,min(q/m[i],Q1/n[j])))
            if i in Z and w in Y:c=min(c,cap(b))
            C.append(c)
    return C
def start():
    assert all(sum(1 for l in cases0(n))==s for n,s in [(22,48),(23,23)])
    for l in cases0():
        t=l[0];m,D,Z,reps=data(t)
        assert t[0]in 'BD' and int(t[1:])>=7 and v([t])>=1 and v(l)>=Q('2.84')
        for k in Z:
            assert all(m[j]*D[k][j]>=2 for j in range(len(m))if j!=k)
            assert all(D[k][j]>=2 for j in range(len(m))if j!=k and m[j]<4)
        assert Q(cap(Q('.84')),F)<Q('2.84') and 8<Q('2.84')**2
        assert all(max(data(u)[0])<=4 for u in l)
    print('First factor: default vertices, inverse diagonal and variance bounds verified')
def low():
    hit=[]
    for t,rest in largest().items():
        for k in data(t)[3]:
            W=list(box(t,k,rest,Q('.84'),Q('1.49'),Q(1),Q(2)))
            if W:
                assert t=='B19' and k==0 and rest==Q(1,3)
                assert all(a>=Q('.99') and b<=Q('1.016')and q<=Q('1.016') for a,b,p,q in W)
                hit.append((t,k))
    assert hit==[('B19',0)]
    for l in cases0():
        if l[0]=='B19' and l[1:]!=['G2']:
            assert v(l[1:])>=Q(4,9)
    assert not list(box('B19',0,Q(4,9),Q('.84'),Q('1.49'),Q(1),Q(2)))
    # Off-centre G2: loss at least 1, or 1/3 or at least 2/3
    m,D,Z,reps=data('G2')
    assert [sorted(m[j]*D[k][j]for j in range(3)if j!=k)for k in Z]==[[4,4],[Q(4,3)]*2]
    assert (6-2*radical(5)[1])*2/3>Q('1.016')
    assert Q(4,3)*2/3<Q('.99')
    assert Q(cap(Q('1.016')),F)-v(['B19'])<Q('1.55')/3
    for j in reps:
        C=joint('B19',0,Q(1),Q('1.016'),'G2',j,Q(1),Q('1.55'),Q('.99'),Q('1.016'))
        assert proof(mat('B19',Q(1)),mat('G2',Q(1)),C,0,300)
    print('s <= 1.49: first factor test and B19+G2 verified')
def medium():
    a=6-2*radical(5)[1];b=6-2*radical(5)[0]
    assert Q('1.49')<a<=b<Q('1.53')
    for t,rest in largest().items():
        for k in data(t)[3]:
            assert not list(hor(t,k,rest,a,b))
    for l in cases0():
        if 'A1'in l:
            t=l[0];rest=v(l[1:])+Q(1,4)
            for k in data(t)[3]:
                assert not list(box(t,k,rest,Q(3,2),Q(3,2),Q(1),Q(2),12))
    print('s = 6-2 sqrt(5) or 3/2 verified')
def high():
    a=b=Q(2);count=0;remain=[]
    for l in cases0():
        t=l[0];rest=v(l[1:])
        for k in data(t)[3]:
            W=list(hor(t,k,rest,a,b))
            if not W:continue
            assert all(p==q==1 for c,d,p,q in W)
            S=[]
            for u in sorted(set(l[1:])):
                R=rest-v([u])
                top=(Q('3.657')-R-v([t]))/v([u])
                L=[]
                for j in data(u)[3]:
                    for p,q in ranges(data(u)[0][j],Q(1,2),top/2):
                        if alone(u,j,a,b,2*p,2*q,R+v([t])):continue
                        count+=1
                        C=joint(t,k,Q(1),Q(1),u,j,2*p,2*q,a,b)
                        if not proof(mat(t,Q(1)),mat(u,2*p),C,down(R),300):
                            L.append((j,2*p,2*q))
                S.append(L)
                if not L:break
            if all(S):remain.append((l,k,S))
    assert remain==[(['B20','A1'],0,[[(0,1,1)]])]
    print('s = 2:',count,'joint tests; only B20+A1 at (0,0), both heights 1')
def last():
    m,D,_,_=data('B20')
    J=data('A1')[1][0][1]
    assert J==1 and m[2]==m[16]==4 and m[20]==2
    assert D[0][2]+J==2 and D[20][16]==2
    assert D[2][20]+J==10 and D[2][16]+J==8
    assert (2+3)*2==10 and (2+2)*2==8
    print('B20+A1: forced far sphere and one tangent vertex verified')
if __name__=='__main__':
    boxes=0
    start();low();medium();high();last()
    print('one-factor boxes',boxes)
    for n in [22,23]:
        (base/('idealleft%d.tsv'%n)).write_text('graph\n',encoding='ascii')
        print('dimension',n,'all affine product cases exhausted')

