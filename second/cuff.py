from rich import *
from copy import deepcopy
H=R(1,2);A=R(1,4);I=R(1,3)
def rad(q):return dn(q),up(q)
spect=[(0,0),(H,H),rad(H),((1+dn(5))/4,(1+up(5))/4),rad(3*A),(R(9,10),1)]
def passes(a,c):
    return any(c>=l and a<=u for l,u in spect[:-1])or c>=R(9396,10000)or c>=R(9,10) and a<=up((2+up(2))/4)
@cache
def ext(m,q,z):
    return [W for W in product(spect,repeat=m) if 24*sum(b*b for a,b in W)>=q and sum(a*a for a,b in W)<1 and 24*sum(a*a for a,b in W)<=z]
def finitefilter(b,l,u):
    u=min(u,up(H))
    def test(s,m,x,y,q,z):
        for (a,h),other in ext(2,q,z):
            if passes(l*dn(x)-h*up(1+u*u),u*up(y)-a*dn(1+l*l)):return True
        return False
    return cut(b,test)
def idealfilter(b,m,tall=False):
    def test(s,_,x,y,q,z):
        if s==((1,3),)and q==6:return True
        d,c=[R(sum(b.C[1][i]*b.w[1][3][a]*b.w[i][l][a]for i,l in s),b.H) for a in range(2)]
        for (l,u),*W in ext(m,q,z):
            a,h=(dn(x)-u)/2,(up(y)-l)/2
            if h<H or not passes(a-c,h-d):continue
            if tall:a,h=a*dn(2),h*up(2)
            if all(passes(a-v,h-f)for f,v in W):return True
        return False
    return cut(b,test)
limits=dict(D18=873060000,D19=886660000,D20=884150000,D21=883180000)
def ideal(b,t,E,mode,v,V,p,P):
    if mode<3:
        key=[(((1,3),),6),(((0,4),),6),(((1,3),),12)][mode]
        cut(b,lambda s,m,x,y,q,z:y>=1 or (s,q)==key)
        hold(b,*key)
    diag=gram(t)[0]
    sums={sum(w)for n in range(len(E)+1)for w in combinations(E,n)}
    for i in range(b.r):
        k=b.r if b.t=='D'and i==b.r-2 else i+1
        if mode==3:
            b.normal[i]=max(b.normal[i],j(H),(1-V)*dn(R(k*523,1600))*M//2)
            continue
        d=R(k,4 if mode else 8)if i else [H,A,R(1)][mode]
        score=j(min(H,d))
        for a in sums:
            terms=[(i+1,d,d/diag[i])]+([(99,a,a)]if a else [])
            (coeff,rhs),=rect(terms,1,1)
            budget=P/2 if E==[A,A] and a==A else P
            val=rhs-coeff.get(0,0)*V-up(a*budget)
            score=max(score,val*M//up(d))
        b.normal[i]=max(score,b.normal[i])
    c=M-((p+v*v)*M//1)
    if c<=limits.get(t,0):remove(b,t)
    return b,c
def situations(F,P):
    X=F[1:-1]
    assert X[0]in ('A1','A2','B2','I2') and X[1:]in ([],['A1'])
    a=R(17157,100000)
    if X[0]!='B2':
        E=[A if s=='A1'else I for s in X]
        yield E,R(max(sum(P[1:]),cost(sum(E))),M),0
    else:assert len(X)==2
    if len(X)==2:
        if X[0]=='A1':
            assert P[0]+P[2]>=828430000
            return
        assert P[0]+P[1]>=828430000 and P[0]>=727430000
    if P[0]+sum(P[2:])<828430000:yield [A]*(len(X)-1),a+R(sum(P[2:]),M),a

def cells(F,P):
    t=F[0]
    x=make(F,P,0,'refine')
    assert x.exception and x.flag and P[-1]==0 and dict(x.ranges)[6]==6
    one=F[1:]==['A1','a1']
    def copy():
        import copy
        k=copy.copy(x)
        k.normal=x.normal.copy();k.Y=x.Y.copy();k.V=x.V.copy()
        return k
    ends=[R(i,100)for i in list(range(0,69,4))+[69,70,71]]
    assert ends[-1]>up(H)
    for l,u in zip(ends,ends[1:]):
        J0=min(j(1/(1+4*u*u)),M*(1-u)//1)
        cost0=sum(max(p,wall(s,J0))for s,p in zip(F[1:-1],P[1:-1]))+M*(l/(1+up(1+u*u)))**2//1
        c=M-cost0
        if c<=P[0]:continue
        b=normal(copy(),J0)
        cut(b,lambda s,m,x,y,q,z:4*u*u*y>=1)
        if t!='D18' and c<=limits.get(t,0):remove(b,t)
        omit(b,(((1,3),),6))
        if one:finitefilter(b,l,u)
        yield b,c
    top=R(M-P[0],M)
    for E,p,a in situations(F,P):
        assert a<=p<top
        gap=up(top-p)
        assert gap<R(2,5)
        if one:
            start,width=(71,7)if E else (171,8)
            assert R(start,1000)<=p and top<R(226,1000)
            for k in range(start,226,width):
                if R(k,1000)>=top:break
                b,c=ideal(copy(),t,E or [H],0,0,R(7,100),R(k,1000),R(k+width,1000))
                yield idealfilter(b,2,not E),c
        else:
            b,c=ideal(copy(),t,E,0,0,min(gap,R(7,100)),p,top-a)
            if F[1:-1]==['A1','A1']:idealfilter(b,3)
            yield b,c
        for m in range(1,4):
            step=100 if t=='D20' and one and m==1 else 20
            i=0
            while R(i,step)<gap:
                v=R(i,step)
                yield ideal(copy(),t,E,m,v,min(R(i+1,step),gap),p,top-v*v-a)
                i+=1
def cuff(tr,z,F,P,B):
    if F[-1]!='a1'or len(F)<3 or rank(F[0])<18:return P
    assert z=='all'and 18<=rank(F[0])<=21
    for (b,c),h in zip(cells(F,P),B.pop('+'.join(F)),strict=True):solve_tr(tr,b,True,c,h)
    assert tr.t
if __name__=='__main__':
    assert all(p>=limits.get(t,0)for t,p in bounds(read('truss')['arc'],range(9,14)).items())
    assert (6*up(2)-8)/7<R(7,100) and (3+dn(5))/8>R(523,800)
    keyed('truss','cuff',cuff,read('cuff'))
    print(metrics)
