"""Isolated root in dimension 22. Subdivision coverage and actual forced rows."""
from pivotreview import *
import ash
def checks():
    pv.checks()
    ash.spectrum21()
    assert Q('.392')**2<Q(2,13)<Q('.393')**2 and Q('.4')*sqrt(Q(15,8),1)<1
    assert Q('.436')<(sqrt(66)+sqrt(34))/32<(sqrt(66,1)+sqrt(34,1))/32<Q('.4362')
    assert Q('.436')*sqrt(Q(33,4))-sqrt(1+Q('.437')**2,1)/2>Q(1,2)
    assert Q('.437')*sqrt(Q(33,4),1)-sqrt(1+Q('.436')**2)/2<(1+sqrt(5))/4
    assert Q(7,3)*Q('.437')**2<Q(1,2) and 1/(1+2*Q('.437')**2)>Q('.7')
    a=Q('.42');b=Q('.4362')
    assert Q(1,4)/b**2>1 and 1/(1+4*a*a)*Q('.92')**2<Q(1,2)
    for h,m in [(Q('.421'),10),(b,15)]:
        l=Q('.42')if m==10 else Q('.436')
        def cos2(m):
            t=Q(314159,100000*m);u=Q(314160,100000*m)
            return 1-u*u+(u**4)/3-2*u**6/45,1-t*t+t**4/3-2*t**6/45+t**8/315
        assert cos2(m)[1]<(1+l*l)/(2-4*l*l)<(1+h*h)/(2-4*h*h)<cos2(m+1)[0]
    assert Q('.92')**2/(1-Q('.92')**2)<Q('2.35')**2 and 1/(1-Q('.92')**2)<Q('2.56')**2
    assert Q('.54')*2/(1+Q('.54')**2)<sqrt(Q('.7'))
    assert Q('.66')*2/(1+Q('.66')**2)<Q('.92')
    # The positive kernel of the first affine completion has
    # coefficients 1, sqrt(2) (20 times), 1.
    assert all(Q(21-i,4)>1 for i in range(5,17))
    assert all(1-Q(21-i,4)==Q(i-17,4)for i in range(17,22))
    assert 1-sqrt(Q(1,8),1)>Q('.64644')
def first(l,u,far):
    Y=[]
    v0=Q(l,1000);v1=Q(u,1000)
    for j in range(1,22):
        y=(1-v1)*sqrt(j)/4
        if j==4:y=max(y,1-sqrt(Q(1,8),1))
        if j>4:
            B=max(Q(1),sqrt(2,1)-(1-v1)/2)
            if far and j>=17:
                t=1-Q(21-j,4)
                B=2*sqrt(t,1)-(1-v1)*t if t else sqrt(Q(1,2),1)
            b=1+v0+(1-v1)*Q(j,4)-B
            if b>0:y=max(y,b/sqrt(j,1))
        Y.append(lower(y))
    return {'fixed':[(((0,4),),6,6)]},Y,[({1:-sqrt(Q(1,2))},-(1-v0)/2)]
def mixed(h,k):
    # Compute in the translated frame of the actual neighbouring vertex.
    n=13
    f=sqrt(Q(15,13))-Q(h,1000)*sqrt(Q(2,13),1)
    assert f>0
    factor=min(1,f)
    for i,j in ([(i,1)for i in range(3,11)]if k else product(range(1,n),range(2))):
        W=[(k+1)*(n*(l<i)-i)if l<n else n*(l==n)*j for l in range(21)]
        c=[n*((l==n-1)-(l==n))-(l<n)for l in range(21)]
        D=Q(sum(x*x for x in W),n)
        g=Q(sum((x+y)**2 for x,y in zip(W,c)),n)-2*n
        v=2*n if k else min(abs(g),2*n)
        t=(D-1+v)/2
        rhs=(1+t)*factor-sqrt(v or Q(n,2),1)
        A=[x+t*(l<n)for l,x in enumerate(W)]
        assert A[-2:]==[0,0]
        yield {i+1:x-y for i,(x,y)in enumerate(zip(A,A[1:]))},rhs*sqrt(2*n,rhs<0)
def finite(t,a,u,h,k):
    boost=[0]*21
    if type(k)==tuple and k[0]==6:
        assert t=='D21'and (a,u)==(392,393)
        opt={'cell':(Q(a,1000),Q(u,1000),Q(h,1000)),'fixed':[(((20,3),),6,6)]}
        return opt,boost,list(mixed(h,k[1]))
    opt,adds=finiteopts(t,a,u,k,h)
    if k==10:
        assert (t,a,u)==('D21',436,437)
        opt['skip']=[(((17,3),),6)]
    if k in (11,12):
        assert (t,a,u)in [('D21',436,437),('B21',420,421)]
        boost[k-11]=[540000000,660000000][k-11]
    if t=='D21'and a>=380 and u<=400 and a!=392:
        assert u<=392 or a>=393
        opt['skip']=[(((i,3),),6)for i in (19,20)]
    return opt,boost,adds
def review(F,P,b,cap,tree,C,opt,Y,rows):
    extra(b,rows)
    G=fastgeom(F[0]);tmp=Single(G,F[1:],P[1:],M-P[0],'all',C)
    tmp.opt=opt
    for s,q,z in opt.get('fixed',()):
        Y=list(map(max,Y,fix(G,s,q,z,2)))
        if 'cell'in opt:
            a=tmp.necessary(*G.cover[s],q,z,bool(q),2,6)
            assert a
            Y=list(map(max,Y,a[2]))
    if 'cell'in opt:
        a,u,v=opt['cell']
        _,_,g=boostbounds(a,u,v)
        for i,d in enumerate(fj.D(F[0])):strengthen(Y,i,min(g,lower(max(1-u,1-sqrt(1/d,1)))))
    view,S,start=setupview(C,F,P,0,b,True,Single,dirs=Y,**opt)
    assert all(x<=y for x,y in zip(b.normal,start,strict=True)),(F,opt,b.normal,start)
    safe=ra.CheckPairs(b,view,improve(b,S,C),C)
    analyze(view,safe,True,cap,tree,start,C)
def schedule21(t,top):
    if t=='B21':
        for far in (0,1):
            for l in range(0,top,10):yield f'first {far} {l}',l,l+10,(far,)
    grid=ash.grid21
    assert grid==sorted(set(grid))and grid[0]==0 and grid[-1]==708
    assert {380,392,393,400,420,421,436,437,499,501,707}<=set(grid)
    for a,u in zip(grid,grid[1:]):
        J0=ash.J2(a*a,a*a+10**6)
        assert 0<=J0<=floorJ(Q(a,1000))
        if J0>=top*10**6:continue
        modes=[0]
        if a==499:modes=[0,1,2]
        if (t,a)==('B21',420):modes=[11,12]
        if (t,a)==('D21',436):modes=[10,11,12]
        if t=='D21'and a in (392,554,634,679,706):
            modes=[(-1,0),(0,0),(0,1),(6,0),(6,1)]if a==392 else [(-2,0),(0,0),(0,1)]
        for mode in modes:
            tag='spin'if type(mode)==tuple else 'finite'
            yield f'{tag} {a} {u} {mode}',J0//10**6,top,(a,u,mode,J0)
def run():
    checks();C=Counter();book=data('ash')
    assert set(book)=={'B21','D21'}
    for z,F,P,line in lines('elm22'):
        t=F[0];top=330 if t=='B21'else 362
        assert F[1:]==['a1']and z=='all'and P[1]==0 and M-P[0]<=1000*top*top and top*10**6<price(Q(1,2))
        group=book.pop(t);b,w,_=r.select(F,P,z,0,0)
        assert w and b.exception
        f=pv.module(t)
        for name,l,h,args in schedule21(t,top):
            for v,tree in group.pop(name):
                assert type(v)==int and l<v<=h
                cap=M-l*l*1000
                if len(args)==1:
                    block=ash.first21(b,f,l,v,args[0])
                    spec=first(l,v,args[0])
                else:
                    a,u,k,J0=args
                    block=ash.test21(b,f,a,u,v,k)
                    spec=finite(t,a,u,v,k)
                    cap=min(cap,M-J0*J0//M)
                review(F,P,block,cap,tree,C,*spec)
                C[name.split()[0]]+=1
                l=v
            assert l==h
        assert not group
        print(22,t,'cumulative',sorted(C.items()),flush=True)
    assert not book and (C['trees'],C['nodes'])==(387,66369)
if __name__=='__main__':
    r.configure()
    old,old2=pv.improve,ash.improve
    try:
        pv.improve=ash.improve=lambda b:b
        with pv.extra_rows():run()
    finally:pv.improve,ash.improve=old,old2
