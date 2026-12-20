from moves import *
def label(j):
    if j==7:l,u=Q('.9009'),Q('.901')
    elif j==8:l=low((2+low(2))/4);u=high((2+high(2))/4)
    else:l=u=Q(1)
    return l,u,low(4*l*l/3-1),high(4*u*u/3-1)
def fix2(F,P,i,j):
    l,u,L0,H0=label(j)
    b=select(F,P,i)
    assert b.flag and b.exception
    def retain(s,q,z,x,y):
        lo=low(x)*L0;hi=high(y)*H0
        if interval(lo,hi):return True
        if not q:return False
        for a,c in [(Q(1,2),)*2,(low(Q(1,2)),high(Q(1,2))),((1+low(5))/4,(1+high(5))/4)]:
            if 32*a*a>z or 32*c*c<q and 32*a*a+Q(48,5)>z:continue
            if any(interval(lo-t*c*u,hi-t*a*l)for t in (Q(2,3),Q(4,3))):return True
        return False
    if j==7:b.normal=[max(price(Q('.59')),w) for w in b.normal]
    return sharpen(filterb(b,retain))
def screens(F,P,O,small,log,key,weights):
    r=rank(F[-1]);n=len(O);J=tuple(range(n));small2=r==2
    @cache
    def blocks(i,o,h):
        if F[i]=='I2':return []
        b=fix2(F,P,i,0) if small2 else select(F,P,i)
        assert b.flag
        def keep(s,q,z,x,y):
            if small2:return 4*y>=3 or h<=Q(1,2) and s==o[0] and x<=4*h/3<=y and q<=32*h<=z
            return 3*y>=2 or h==Q(1,4) and s==o[0] and x<=Q(3,8)<=y
        return origin(sharpen(filterb(b,keep)))
    for u,group,S0 in product(small,product(*O),product(SCALES,repeat=n)):
        if small2:
            if any(F[i]=='I2'and group[i][0]!=((0,3),)for i in J) or any(F[i]==F[j]and (group[i][0],S0[i][0])>(group[j][0],S0[j][0])for i,j in combinations(J,2)):
                log('symmetric',key,[o[0]for o in group],S0);continue
        H=[blocks(i,o,S0[i][0])for i,o in enumerate(group)]
        diagrams,rows=joint(u,F[:-1],group,J,S0,H)
        log('weight',key,u,[o[0] for o in group],S0,validate(diagrams,rows,next(weights)))
    assert not list(weights)
def small(z,key,F,P,data,log):
    def nojoin(components):
        assert all(sum(p)!=1 for p in product(*([0]+[o[1]for o in options(t)if o[1]<1] for t in components)))
        return [[o for o in options(t)if o[1]==1] for t in components]
    if 'a2'in F and runner==2:
        assert z=='all' and F[-1]=='a2' and M-sum(P[:-1])<226000000 and P[-1]>=71796000
        assert all(min(shape(t)[3])>=Q(8,5) for t in F[:-1])
        a,b,c=data.pop(key)
        Q0=[max(p,333330000)if t=='X8'else p for t,p in zip(F,P)]
        assert M-sum(Q0[:-1])<176000000
        for j,T in [(7,a),(8,b)]:
            x,y,l,h=label(j)
            prices=Q0.copy()
            prices[-1]=max(prices[-1],price(3*l*l/(y*y))**2//M)
            for i,u,proof in T:
                tree(fix2(F,P,i,j),u,proof,log,(key,j,i))
                replace(F,prices,i,u)
            assert sum(prices)>=M
            log('angle',key,j,prices)
        screens(F,P,nojoin(F[:-1]),['A2'],log,key,iter(c))
        return True
    if runner==3:
        if 'A3'in F:
            assert z=='all' and F.count('A1')<=1 and all(t.isupper()for t in F)
            assert all(min(shape(t)[3])>=Q(3,2)for t in F if t!='A1')
            P[:]=[max(171572874,x)if t=='A3'else x for t,x in zip(F,P)]
            log('ordinary',key,sum(P))
            return sum(P)>=M
        if 'a3'in F:
            assert z=='all'and F[-1]=='a3'and M-sum(P[:-1])<=133000000
            assert all(min(shape(t)[3])>=2 for t in F[:-1])
            cases=['A3a']+(['A3b']if M-sum(P[:-1])>111111111 else [])
            screens(F,P,nojoin(F[:-1]),cases,log,key,iter(data.pop(key)))
            return True
    return False
if __name__=='__main__':
    assert price(Q(1,2))**2>=171572874*M and price(Q('.42'))**2>=133000000*M
    assert price(Q('.61'))**2>=226000000*M
    for runner,src,dst in [(2,'gold','lilac'),(3,'lilac','iris')]:
        stage(small,src,dst,load(dst))
