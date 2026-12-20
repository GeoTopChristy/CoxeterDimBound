"""Special E8 paths and the D16 spin estimate."""
from early import *
def branch(F,P):
    n=sum(map(rank,F))
    t=F[0]
    r=rank(t)
    h=M-172721240 if len(F)==3 else M-333340000
    assert n in (24,25) and P[F.index('E8')]>=172721240 and F[-1]=='a1'
    if 'X8'in F:
        assert n==24 and F[:2]==['E8','X8']and sum(P[2:])>=333330000
        b=excise(make(F,P,1),0)
        yield cut(b,lambda s,m,x,y,q,z:y>=(R(1,2)if m else 1)),M//2
        return
    assert F[1:]==(['E8','a1']if len(F)==3 else ['E8','A1','a1'])
    assert t[0]in 'BD'and 14<=r<=16 and (len(F)==3 or P[2]>=71796000)
    def base():
        b=make(F,P,0)
        def possible(s,m,x,y,q,z):
            if m:return y>=1 or q>=10 or q==6 and x<=R(1,4)
            return y>=4 or any(x*K.Z**2<=H*H and y*K.Z**2>=L*L for L,H in K.wt(1).values())
        if t=='D16':excise(b,14,15)
        return cut(b,possible)
    def index(i):return r if i==r-1 and t[0]=='D'else i
    def small(u=0):
        b=base()
        a,=[i for i,v in enumerate(b.V)if v[0]==((1,3),)and b.q(v)==6]
        normal(b,b.V[a][4])
        b.V=[v for i,v in enumerate(b.V)if i==a or b.ok(a,i)]
        normal(b,[0]+[lo(R(index(i),8))*93//200 for i in range(2,r+1)])
        b.normal[7]=max(b.normal[7],750000000)
        if u:
            for i in range(1,8):
                d=R(1,2)if i==1 else R(i,8)
                for p in spec:
                    if d+p<1:b.normal[i-1]=max(b.normal[i-1],M*(1-up(1-d-p)-up(p)*up(R(M-u,M)))//up(d))
        return b
    def long(u,large=False):
        b=base()
        for i in range(2,r+1):
            k=index(i)
            y=lo(k)*(100-u)//400
            if large:y=max(y,dn(R(k,2))*809*(100-u)*M//200000)
            b.normal[i-1]=max(b.normal[i-1],y)
        return b
    def moves(u,combined=False):
        b=long(u)
        if r==15:cut(b,lambda s,m,x,y,q,z:not m or y>=(1+dn(R(q,24)))**2 or (s,q)in [(((0,4),),6),(((1,3),),12)])
        for i in range(2,8):
            d=R(i,4)
            for p in [0]+(list(spec)if combined else []):
                D=d+p
                g=min(1,D-1)
                if D<=1:v=1-up(1-D if D<1 else R(1,8))
                else:v=R(1+D+g,2)-up(g)-R(u,200)*(D-1+g)
                y=(v-up(p)*up(R(19,100)))*M//up(d)
                b.normal[i-1]=max(b.normal[i-1],y)
        return b

    if n==25:
        if t=='D15':
            assert P[0]+22**2*100000>=h
            yield small(),h
            yield long(22),h
            return
        assert r==16
        m=12 if t=='B16'else 25
        yield base(),h-m*m*100000
        yield small(),790000000
        yield small(790000000),h
        if t=='B16':yield long(12),h
        else:
            for a,u in [(0,16),(16,21),(21,25)]:yield moves(u),h-a*a*100000
            yield long(25,True),h
        return
    if t=='B14':
        yield base(),h
        return
    if t=='D14':
        for a,c in [(0,594000000),(594000000,652000000),(652000000,h)]:
            yield small(a+71796000 if a else 0),c
        for a in range(0,28,5):yield moves(a+5),h-a*a*100000
        end=28
    else:
        assert r==15
        yield small(),780000000
        yield small(780000000),h
        for a in range(0,46,3):
            l=a*a*100000
            if 6<a<21:
                yield moves(a+3),810000000-l
                yield moves(a+3,True),h-l
            else:yield moves(a+3),h-l
        end=46
    assert P[0]+end*end*100000>=h
    for a in range(0,end,5):yield long(a+5,True),h-a*a*100000
def special(tr,z,F,P,db):
    if 'E8'not in F:return P
    assert z=='low'
    for (b,c),tree in zip(branch(F,P),db.pop('+'.join(F)),strict=True):
        assert b.exception
        tr.check(b,True,c,tree)
def spin():
    def proj(s,i,t,v):
        d,_,C,_=gram(s)
        return (s,i,R(v,2*C[i][t]))
    def scalar(U,V):
        return sum(a*b*2*gram(s)[2][i][k] for s,i,a in U for t,k,b in V if s==t)
    T=[]
    for i,k,v in [(0,7,4622166),(6,None,1925207),(8,None,1143831),(10,6,462078),(12,4,1131192),(14,5,3663139)]:
        W=[proj('D16',i,1 if i<=6 else 15,1 if i<=6 else 2)]
        if k is not None:W.append(proj('E8',k,6,1))
        T.append((W,R(v,10**7)))
    price=sum(2*h*(1-up(1-scalar(w,w)))for w,h in T)-sum(a*b*scalar(u,v)for u,a in T for v,b in T)
    print('spin',price*M//1)
    assert price>R('1.01883566')
if __name__=='__main__':
    spin()
    for n in ('25','24'):audit('together'+n,'special'+n,special)
