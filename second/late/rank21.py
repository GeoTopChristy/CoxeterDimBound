"""The two rank-21 endpoint families not covered by the second ideal completion.

Read the consecutive d subdivision from the certificate labels. Generate the
required disjunctions independently, and check both axes without assuming any
particular mesh beyond the mathematical breakpoints.
"""
from basis import *
sys.path.insert(1,str(here.parent))
import arcs
import rich
from itertools import pairwise
from math import factorial
def cosine2(k):
    # Taylor brackets from cos(2*pi/k).
    t=Q(628318,100000*k)
    u=Q(628320,100000*k)
    def series(x,n):return sum((-1)**i*x**(2*i)/factorial(2*i)for i in range(n))
    return (1+series(u,6))/2,(1+series(t,5))/2
def arithmetic():
    def lam(x):return (1+x*x)/(2-4*x*x)
    for l,h,k in [('.420','.421',10),('.436','.4362',15)]:
        assert cosine2(k)[1]<lam(Q(l))<lam(Q(h))<cosine2(k+1)[0]<1
    for v,b in [(Q('.54'),low(Q('.7'))),(Q('.66'),Q('.92'))]:assert 2*v/(1+v*v)<b
    A,B=Q('.42'),Q('.437')
    assert Q(7,3)*B**2<Q(1,2) and 1/(1+2*B**2)>Q('.7')
    assert Q('.92')**2/(1+4*A**2)<Q(1,2)
    assert 1/(1-Q('.92')**2)<Q('2.56')**2 and Q('.92')**2/(1-Q('.92')**2)<Q('2.35')**2
    for f in (0,1):
        # First-contact coefficient and lower/upper bounds on b/A.
        x=high((1+f*A**2)/(4*A**2))
        m=low((1+4*A**2)/(1+f*A**2))
        assert (1+4*B**2)/(1+f*B**2)<2 and x*(1-m/high(2))<Q(1,4)
    assert Q('2.35')*x*(1-m/(Q('.92')*high(2)))<Q(1,4)
    assert (Q('.92')*high(2)/m-1)*Q('2.56')<Q(1,2)
    a=Q('.436')
    assert low(Q(33,4))*a-high(1+B**2)/2>Q(1,2)
    assert high(Q(33,4))*B-low(1+a**2)/2<(1+low(5))/4
    assert a<(low(66)+low(34))/32< (high(66)+high(34))/32<Q('.4362')
    assert Q('.392')**2<Q(2,13)<Q('.393')**2
    assert Q('.4')*high(Q(15,8))-Q(1,2)<Q(1,2)
    assert cosine2(7)[1]<Q('.707')**2*Q(13,8)<Q('.708')**2*Q(13,8)<cosine2(8)[0]
    assert 1-high(Q(1,8))>Q('.64644')
    # No one-contact left completion of A12, with or without merging.
    for i in range(1,13):
        assert all(k*Q(i*(13-i),26)+Q(j,4)!=1 for k in range(1,4) for j in range(4))
        for j in range(i+1,13):
            c=i*(13-i)+j*(13-j)+2*i*(13-j)
            assert c>26 or c==26 and (i,j)==(1,12)
    assert Q(7,9)+Q(1,5)==Q(44,45)
def first(b,l,h,far):
    arcs.force(b,((0,4),),6,False)
    v=Q(l,1000);eta=1-Q(h,1000)
    b.extra=[rich.row({1:-low(Q(1,2))},-(1-v)/2)]
    assert dict(b.ranges)[6]==6
    for i in range(1,22):
        bound=eta*low(i)/4
        if i==4:bound=max(bound,1-high(Q(1,8)))
        if i>=5:
            old=max(1,high(2)-eta/2)
            if far and i>=17:
                t=1-Q(21-i,4)
                old=2*high(t)-eta*t if t else high(Q(1,2))
            bound=max(bound,(1+v+eta*i/4-old)/high(i))
        b.normal[i-1]=max(b.normal[i-1],bound*M//1)
    return sharpen(b)
def fork(b,charge,long,h):
    if charge<0:
        arcs.nofork(b)
        if charge==-1:
            for i in (19,20):arcs.drop(b,((i,3),),6)
        return
    arcs.force(b,((20,3),),charge,False)
    if not charge and not long:arcs.force(b,((0,3),(11,3)),0,False)
    v=Q(h,1000)
    alpha=min(1,low(Q(15,13))-v*high(Q(2,13))) if charge else 1
    assert alpha>0
    b.extra=[]
    for i,e in (product(range(3,11),[1]) if long else product(range(1,13),range(2))):
        # W times sqrt(13), in the fixed Euclidean frame.
        W=[(1+long)*(13*(j<i)-i)for j in range(13)]+[13*e]+[0]*7
        D=Q(sum(x*x for x in W),13)
        g=D-1+2*(W[12]-W[13])
        s=26 if long else min(abs(g),26)
        z=(D-1+s)/2
        rhs=(1+z)*alpha-high(s or Q(13,2))
        U=[w+z*(j<13) for j,w in enumerate(W)]
        u={j:U[j-1]-U[j]for j in range(1,21)}
        b.extra.append(rich.row(u,rhs*(low(26)if rhs>=0 else high(26))))
def box(b,a,u,h,kind):
    arcs.boost(arcs.finite(b,a,u,h),a,u,h)
    if a>500 and u<707:arcs.extended(b)
    if b.t=='D':
        if a==707:arcs.nofork(b)
        if 380<=a and u<=400 and a!=392:
            assert u<=392 or a>=393
            for i in (19,20):arcs.drop(b,((i,3),),6)
    if isinstance(kind,tuple):fork(b,*kind,h)
    elif kind==10:arcs.drop(b,((17,3),),6)
    elif kind in (11,12):
        j=kind-11
        b.normal[j]=max(b.normal[j],[540000000,660000000][j])
    elif a==499:
        if kind==0:arcs.exclude(b,3)
        elif kind==1:arcs.exclude(b,((0,7),))
        else:
            assert kind==2 and all(y<=b.H for s,m,x,y,*r in b.V if not m and s==((0,7),))
            b.extra=[rich.row({1:Q(1,3),6:Q(1,6)},1-high(Q(1,45))-high(Q(1,5))*Q(h,1000))]
    return sharpen(b)
def branches(t,a,u):
    if a==499:
        assert u==501
        return [0,1,2]
    if t=='B21'and a==420:
        assert u==421
        return [11,12]
    if t=='D21'and a==436:
        assert u==437
        return [10,11,12]
    if t=='D21'and a==392:
        assert u==393
        return [(-1,0),*product((0,6),(0,1))]
    if t=='D21'and a in (554,634,679,706):
        return [(-2,0),(0,0),(0,1)]
    return [0]
def schedule(t,top,D):
    if t=='B21':
        for far in (0,1):
            for l in range(0,top,10):yield f'first {far} {l}',l,l+10,0,(far,)
    edges=sorted(set(tuple(map(int,k.split()[1:3]))for k in D if not k.startswith('first')))
    x=0
    for a,u in edges:
        assert a==x and a<u<=708
        x=u
        p=price(Q(a*a,10**6+a*a))
        for mode in branches(t,a,u):
            key='spin' if type(mode)==tuple else 'finite'
            yield f'{key} {a} {u} {mode}',p//10**6,top,p*p//M,(a,u,mode)
    assert 2*x*x>=10**6 or price(Q(x*x,10**6+x*x))>=top*10**6


def leaves(b,root,price0,log,tag):
    live=tuple(i for i,v in enumerate(b.V)if v[1] or 2*v[3]>=b.H)
    log('pool',tag,[(i,v[0],v[5].q)for i,v in enumerate(b.V)if i in live])
    todo=[('',root,(),live,b.normal)]
    c=Counter()
    f=rich.fan(b.t,21)
    @cache
    def ok(i,j):return b.ok(i,j)
    while todo:
        path,p,keep,pending,y=todo.pop()
        opcode=p[0]
        assert type(opcode)==int and opcode in range(4)
        c[opcode]+=1
        if opcode==3:
            assert len(p)==3 and pending
            j,*tail=pending
            compatible=[i for i in tail if ok(j,i)]
            todo.append((path+'0',p[2],keep,tail,y))
            todo.append((path+'1',p[1],keep+(j,),compatible,list(map(max,y,b.V[j][4]))))
            log('split',tag,path,j,[i for i in tail if not ok(j,i)])
            continue
        assert len(p)==(1 if opcode==2 else 2)
        edges=b.P.copy()
        for i in chain(pending,keep):
            for e,d in b.V[i][-1].items():edges[e]=min(edges[e],d)
        if opcode==0:
            score=K.square(b,y,edges,p[1],price0)
        else:
            rows=rich.richrows(f,b,y,edges,keep)
            assert rows is not None and opcode==1
            score=rich.score(f,rows,p[1])
        assert score>=price0,(tag,path,price0,score)
        log('weight',tag,path,opcode,price0,score,score-price0)
    assert c[0]+c[1]==1+c[3]
    return c
def run():
    arithmetic()
    log=output('ash22')
    book=load('ash')
    for z,key,F,P in records('elm22'):
        t=F[0]
        top={'B21':330,'D21':362}[t]
        assert F==[t,'a1'] and z=='all' and P[1]==0 and P[0]+top**2*1000>=M
        b=select(F,P,0)
        assert b.exception and b.flag
        lengths=Counter()
        groups=book.pop(t)
        for label,lo,end,charge,args in schedule(t,top,groups):
            for hi,node in groups.pop(label):
                assert type(hi)==int and lo<hi<=end
                B=deepcopy(b)
                if len(args)==1:first(B,lo,hi,*args)
                else:box(B,args[0],args[1],hi,args[2])
                target=M-max(charge,lo**2*1000)
                tag=(t,label,lo,hi)
                lengths.update(leaves(B,node,target,log,tag))
                lengths[label.split()[0]]+=1
                lo=hi
            assert lo==end
        assert not groups
        print(t,lengths,flush=True)
    assert not book
if __name__=='__main__':run()
