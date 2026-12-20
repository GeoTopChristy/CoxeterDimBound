"""Isolated direction at a finite endpoint: verify a full closed d,v covering."""
from rays import *
from copy import copy
STEPS=[285,499,501,514,534,622,642,708]
LIMITS={
 'B23+A1':(0,350,800),'D23+A1':(0,388,920),'B23+a1':(0,335,708),'D23+a1':(0,362,708),
 'B24+A1':(889500000,333,750),'B24+a1':(900000000,317,708),
 'D24+A1':(846000000,393,940),'D24+a1':(859000000,376,708)}
def clone(g):
    b=copy(g)
    b.Y=g.Y[:];b.normal=g.normal[:]
    b.K=[row[:] for row in g.K]
    b.V=[(*v[:4],v[4][:],v[5]) for v in g.V]
    return b
def new_direction(b,coeff,rhs):
    # This vector may be shorter than one after division by a rigorous upper norm.
    assert min(coeff.values())>0 and rhs>0
    numer=[sum(row[i]*x for i,x in coeff.items()) for row in b.K]
    den=high(sum(numer[i]*x for i,x in coeff.items())/M)
    for row,h in zip(b.K,numer):row.append(h//den+1)
    b.K.append([h//den+1 for h in numer]+[M+1])
    for y in (b.Y,b.normal):y.append(rhs*M//den)
    for v in b.V:v[4].append(0)
    b.r+=1
def two_six(r):
    for i,j,y in [(1,7,Q(3,4)),(3,11,Q(5,6))]:
        v=solve(r,[(2,1),(6,2)],[i,j])
        assert dots(v,v)==1-(1-y)**2
        yield i,j,y,v
def spin_vectors(b,long,V=None):
    r=b.r;s=r-8
    assert b.t=='D' and s in (15,16)
    for i in range(1,s):
        for k in range(1,4):
            assert Q(k*i*(s-i),2*s) not in (1,Q(3,4),Q2,Q4)
    # twice the inequality x.(W+zu) >= (1+z)a-T
    for j in ([8,7,9] if long else [s-2,1,s-3]):
        b0=1+long
        e=int(j!=s-2)
        length=b0*b0*j*(s-j)+s*e
        gap=length-1-2*b0*j-2*s*e
        t=2*s if long else -gap
        if not long:assert gap in (-1,-4)
        z2=length-1+t
        coeff={j-1:2*b0*high(s*j)}
        if e:coeff[s]=2*high(s*(s+1))
        c=z2-2*b0*j-2*e*s
        assert c>=0
        if c:coeff[s-1]=Q(c)
        y=2+z2-2*high(t)
        if V is not None:
            assert s==15 and 2+z2<=(300 if long else 60)
            y-=max(0,1-root(Q(s+2,s))+high(Q(2,s))*Q(V,1000))*(300 if long else 60)
        new_direction(b,coeff,y)
    return b
def early(A,b):
    r=b.r
    if r==24:yield 'base',b,LIMITS['+'.join(A)][0]
    if b.t!='D':return
    for long in (0,1):
        for reduced in range(1+b.exception):
            tag='spin'+str((1+b.exception)*long+reduced) if r==23 else ('lowspin' if reduced else 'spin')+str(long)
            g=clone(b)
            target=914214000
            if b.exception:
                target=(941000000,969000000)[reduced] if r==23 else (957000000,971000000)[reduced]
                if reduced:
                    s=r-8
                    cut(g,rule=lambda v:8*v[3]>=s*g.H)
                    strong(g,J2(s,s+8))
            require(g,single(r-1))
            if not long:require(g,(((0,3),(r-10,3)),0))
            yield tag,spin_vectors(g,long),target
@cache
def match(x,y,H,q,z,l,u):
    # Fixed grid for the proof data. Check outwardness with rational roots too.
    a,b=down(x,H),down(y,H)+1
    c,d=down(q,24),down(z,24)+int(z>0)
    lo=a*l//1000-d*(down(10**6+u*u,10**6)+1)//M-1
    hi=(b*u+999)//1000-c*down(10**6+l*l,10**6)//M
    assert lo*M<=a*l*M//1000-d*(down(10**6+u*u,10**6)+1)
    assert lo<=hi
    if not q and 2*hi<M:return False
    if hi<0:return False
    if lo<=0 or hi>=M:return True
    return any(2*lo*Z<=M*w and M*v<=2*hi*Z for v,w in K.wt(1).values())
def floor_j(t):return J2(t.numerator,t.denominator)
@cache
def global_bound(l,u,U):
    d,v=Q(l,1000),Q(u,1000)
    a=1/(1+4*v*v)
    p=d*d/(1+d*d);q=v*v/(1+v*v)
    y=floor_j(a)
    if a>=Q4 and a+p<1:
        assert a>=p*(1-p)
        y=max(y,(1-high(1-a-p)-high(q)*Q(U,1000))*M//high(a))
    return min(y,floor_j(1-q),floor_j((1+v*v)*a)),p,q
@cache
def ratios(t,r,S,x,y):
    a,c,k,e=build(t,r)
    h=[]
    for i,row in enumerate(c):
        vals=[sum(row[j]*K.wt(a[j])[l][e] for j,l in S)**2 for e in (0,1)]
        h.append((Q(x*row[i],vals[1]),Q(y*row[i],vals[0])))
    return h
def box(g,l,u,V):
    b=clone(g)
    y,p,q=global_bound(l,u,V)
    for i in range(b.r):
        ideal=max(M-1-down(b.k,b.a[i]*b.C[i][i]),M-u*10**6)
        for w in [b.Y,b.normal]:w[i]=max(w[i],min(y,ideal))
    cut(b,rule=lambda v:match(v[2],v[3],b.H,v[-1].q,v[-1].z,l,u))
    for S,m,x,y,Y,f in b.V:
        if m:continue
        for i,(a,c) in enumerate(ratios(b.t,b.r,S,x,y)):
            if c+q<1:
                val=1-high(1-a-p)-high(q)*Q(V,1000)
                if val>0:Y[i]=max(Y[i],val*M//high(c))
            elif c<1:Y[i]=max(Y[i],floor_j(a))
        if l==499 and S==((3,3),):
            assert x==y==b.H and u==500
            for i in range(3,7):
                t=Q(2*i,min(i,4)**2)
                z=(1-high(Q(4,5)-t)-high(Q(1,5))*Q(2,5))*M//high(t)
                Y[i-1]=max(Y[i-1],z)
        if 500<l and u<707 and S==((0,7),):
            assert y<=b.H
            Y[0]=max(Y[0],J2(31,81));Y[1]=max(Y[1],J2(62,81))
    if b.t=='D':spin(b)
    return b
def special(b,l,k,V):
    if b.r!=23 or b.t!='D':return b
    if l==360:
        if k:
            require(b,single(22,3,6))
            return spin_vectors(b,k-1,V)
        cut(b,[single(i,3,6) for i in (21,22)])
    elif l in (499,500):
        if not k:cut(b,[single(3)])
        else:
            cut(b,[single(19,3,6)])
            if k==1:cut(b,[single(0,7)])
            else:
                assert all(y<=b.H for S,m,x,y,Y,f in b.V if S==((0,7),) and not m)
                new_direction(b,{0:high(Q(2,9)),5:high(Q(1,3))},1-high(Q(1,45))-high(Q(1,5))*Q(V,1000))
    elif l==707:
        if k<2:cut(b,[(single(5),single(1,4))[k]])
        else:
            for i,j,y,v in two_six(23):
                new_direction(b,{i-1:(v[0]-v[i])*high(i),j-1:v[i]*high(j)},y)
    return b
def checks():
    assert Q('.707')**2<Q2<Q('.708')**2 and root(L(Q2))>Q('.393')
    assert Q4<Q(15,32)<Q2 and L(Q(4,19))>Q('.059') and L(Q(2,17))>Q('.031')
    assert high(L(Q(15,23)))<1-high(Q(2,15))
    assert Q('.37')*high(Q(17,8))-Q2<Q2
    assert Q('.208')**2>Q('.043') and 2*Q('.208')/(1-Q('.208')**2)<Q2
    assert L(Q(1,9))>Q('.029') and high(L(Q(2,3)))<1-high(Q(1,8))
    assert Q('.96')<(root(37)-high(5))/4<(high(37)-root(5))/4<Q('.965')<root((2+root(3))/4)
    a=Q(314,1100)
    assert 1-a*a/2+a**4/24<Q('.96')
    assert Q(1,5)+Q(7,9)==1-Q(1,45)
def sources(n):
    for z in table('mix24' if n==24 else 'small25'):
        status,key,p=z.split()
        assert status=='all'
        yield key,key.split('+'),[int(x) for x in p.split(',')]
def run():
    checks()
    for n in (24,25):
        db=load('finite'+str(n))
        out=Ledger('finite'+str(n))
        for key,A,P in sources(n):
            g=make(A,P,0)
            low,v,end=LIMITS[key]
            assert g.exception==(A[1]=='a1')
            start=0 if g.exception else 707
            assert max(P[0],low)+v*v*1000>M
            if start:assert Q(2*v*1000,10**6-v*v)<Q(end,1000)
            for tag,b,cap in early(A,g):
                k=key+('_' if n==25 else '')+tag
                out.check(k,[db.pop(k)],[spec(b,cap)])
            grid=sorted({x for x in [start,end]+STEPS+list(range(0,end,10)) if start<=x<=end})
            for l,u in interval(grid):
                price=J2(l*l,l*l+10**6)
                init=price//10**6
                if init>v:
                    out.put('over',row=key,d=[l,u],bound=price)
                    continue
                for k in range(3 if n==24 and A[0]=='D23' and l in (360,499,500,707) else 1):
                    if n==24:
                        tag=f'{key}_{l}_{k}'
                        cert=db.pop(tag)
                    else:
                        # Parse v endpoints from certificate keys and require full coverage.
                        prefix=f'{key}_{l}_'
                        gridx=sorted(int(t[len(prefix):]) for t in db if t.startswith(prefix))
                        assert gridx and gridx[0]==init and gridx[-1]<=v,(key,l,init,gridx)
                        cert=[(z,db.pop(prefix+str(a))) for a,z in interval(gridx+[v]) if a<z] if gridx[-1]<v else [(z,db.pop(prefix+str(a))) for a,z in zip(gridx,gridx[1:]+[v])]
                    assert cert
                    a=init
                    for z,tree in cert:
                        assert a<=z<=v
                        b=special(box(g,l,u,z),l,k,z)
                        cap=M-max(price*price//M,a*a*1000,P[1] if n==24 else 0)
                        try:nodes=out.verify(b,g.exception,cap,tree)
                        except Exception:
                            print('failed',n,key,l,u,k,a,z,cap,len(b.V));raise
                        out.counts['nodes']+=nodes
                        out.put('tree',row=key,d=[l,u],v=[a,z],case=k,cap=cap,records=len(b.V),nodes=nodes)
                        a=z
                    assert a==v
        assert not db
        out.finish()
if __name__=='__main__':run()
