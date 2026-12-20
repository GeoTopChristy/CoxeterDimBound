"""Ordinary components at a strict exceptional singleton, dimensions 22,23."""
from truss import *
from lengths26 import hold26
from last16 import constraints
from copy import copy
def branchcopy(orig):
    b=copy(orig)
    b.V=orig.V[:];b.Y=orig.Y[:];b.normal=orig.normal[:];b.compat={}
    return b
def dmov(b,mode):
 return [(j, (Q(1,2)if mode==0 else Q(1,4)if mode==1 else Q(1)) if j==1 else Q(k,4 if mode else 8))for j in range(1,b.r+1)for k in [b.r if b.t=='D'and j==b.r-1 else j]]
def finite(F,P,b,low,hi):
    x=Q(low,100);t=Q(hi,100)
    J=min(js(1/(1+4*t*t)),(1-t)*M//1)
    p=(M*(x/(1+high(1+t*t)))**2//1)
    cap=M-p-sum(max(be(s,J),q)for s,q in zip(F[1:-1],P[1:-1]))
    if cap<=P[0]:return None
    b.normal=[max(J,k)for k in b.normal]
    b.V=[v for v in b.V if 4*t*t*v[3]>=b.H]
    b.compat.clear()
    if cap<=dict(D19=886660000,D20=884150000,D21=883180000).get(F[0],0):gone(b,drops(F[0]))
    gone(b,[(((1,3),),6)])
    return b,cap
from fan import low
from itertools import product
@lru_cache(None)
def exts(m):
 labels=[(Q(0),Q(0)),(Q(1,2),Q(1,2)),(low(Q(1,2)),high(Q(1,2))),((1+low(5))/4,(1+high(5))/4),(low(Q(3,4)),high(Q(3,4))),(Q(9,10),Q(1))]
 return [(A,sum(x*x for x,y in A),sum(y*y for x,y in A))for A in product(labels,repeat=m)if sum(x*x for x,y in A)<1]
def fails(l,h):
 return h<0 or 0<l and h<Q(1,2) or Q(1,2)<l and h<low(Q(1,2)) or high(Q(1,2))<l and h<(1+low(5))/4 or (1+high(5))/4<l and h<low(Q(3,4)) or high(Q(3,4))<l and h<Q(9,10) or high((2+high(2))/4)<l and h<Q(9396,10000)
def cut(b,n,tall):
    def ok(v):
        S,m,X,Y,G,P=v
        q=b.out[id(P)]
        if S==((1,3),)and q==6:return True
        a=low(Q(X,b.H));c=high(Q(Y,b.H))
        # dot with omega2/2
        def times(t):return Q(sum(b.C[1][i]*b.w[1][3][t]*b.w[i][l][t]for i,l in S),b.H)
        lo=times(0);hi=times(1)
        for A,u,z in exts(n):
            if 24*u>dict(b.ranges).get(q,q)or 24*z<q:continue
            f,g=A[0]
            x=(a-g)/2;y=(c-f)/2
            if y<Q(1,2)or fails(x-hi,y-lo):continue
            if tall:x*=low(2);y*=high(2)
            if any(fails(x-d,y-h)for h,d in A[1:]):continue
            return True
        return False
    b.V=[v for v in b.V if ok(v)]
    b.compat.clear()
    return b
def finef(b,l,h):
    d=Q(l,100);u=min(Q(h,100),high(Q(1,2)))
    def ok(v):
        S,m,X,Y,G,P=v
        q=b.out[id(P)]
        a=low(Q(X,b.H));c=high(Q(Y,b.H))
        for A,j,k in exts(2):
            if 24*j>dict(b.ranges).get(q,q)or 24*k<q:continue
            f,g=A[0]
            x=a*d-high(1+u*u)*g;y=c*u-low(1+d*d)*f
            if not fails(x,y):return True
        return False
    b.V=[v for v in b.V if ok(v)]
    b.compat.clear()
    return b
def ideal(F,P,b,ext,mode,v0,v1,w0,w1):
    # ext=1 or 2 independent ordinary factors, called with displaced length squares. w1 bounds the squared norm in the moved blocks.
    ds={Q(0)}
    for a in ext:ds|={u+a for u in ds}
    if mode<3:
        key=[(((1,3),),6),(((0,4),),6),(((1,3),),12)][mode]
        b.V=[v for v in b.V if v[3]>=b.H or (v[0],b.out[id(v[-1])])==key]
        b.compat.clear()
        hold26(b,*key)
    for i,d in dmov(b,mode):
        if mode==3:
            j=b.r if b.t=='D'and i==b.r-1 else i
            b.normal[i-1]=max(b.normal[i-1],J2(1,2),((1-v1)*low(Q(j*523,1600))*M//2))
            continue
        b.normal[i-1]=max(b.normal[i-1],js(min(Q(1,2),d)))
        for a in ds:
            z=d/d2(b.t+str(b.r))[i-1]
            A,c=constraints([(i,d,z)]+([]if not a else [(100,a,a)]))
            g=c-A.get(0,0)*v1-high(a*w1/(2 if ext==[Q(1,4)]*2 and a==Q(1,4)else 1))
            b.normal[i-1]=max(b.normal[i-1],g*M//high(d))
    cap=M-(M*(w0+v0**2)//1)
    if cap<=dict(D18=873060000,D19=886660000,D20=884150000,D21=883180000).get(F[0],0):gone(b,drops(F[0]))
    return b,cap

def situations(F,P):
    U=F[1]
    X=F[1:-1]
    assert U in ('A1','A2','B2','I2')and X[1:]in ([],['A1'])
    p=Q(sum(P[1:]),M)
    A=Q(171570000,M)
    if U!='B2':
        ext=[Q(1,4)if s=='A1'else Q(1,3)for s in X]
        yield ext,max(p,Q(pr(sum(ext)),M)),Q()
    else:assert U=='B2'and len(X)==2
    if len(X)==2:
        if U=='A1':
            assert P[0]+P[2]+171570000>=M
            return
        assert P[0]+P[1]+171570000>=M
        assert P[0]+171570000+101000000>=M
    if P[0]+sum(P[2:])+171570000<M:
        yield [Q(1,4)]*(len(X)-1),A+Q(sum(P[2:]),M),A

def tasks(F,P):
    x,w,c=select(F,P,'all',0,0)
    assert w and x.exception and P[-1]==0 and dict(x.ranges)[6]==6
    ends=list(range(0,69,4))+[69,70,71]
    for l,h in zip(ends,ends[1:]):
        data=finite(F,P,branchcopy(x),l,h)
        if data:
            b,cap=data
            if F[1:]==['A1','a1']:finef(b,l,h)
            yield 'fin',b,cap
    top=Q(M-P[0],M)
    for ext,q,other in situations(F,P):
        assert q<top and q>=other
        gap=high(top-q)
        assert gap<Q(2,5)
        if ext==[Q(1,4)] and F[1:]==['A1','a1']:
            for l in range(71,226,7):
                if Q(l,1000)>=top:break
                b,c=ideal(F,P,branchcopy(x),ext,0,0,Q(7,100),Q(l,1000),Q(l+7,1000))
                yield 'e',cut(b,2,False),c
            assert top<Q(226,1000)
        elif F[1:]==['A1','a1']:
            assert not ext and q==Q(17157,100000)
            assert top<Q(226,1000)
            for l in range(171,227,8):
                if Q(l,1000)>=top:break
                b,c=ideal(F,P,branchcopy(x),[Q(1,2)],0,0,Q(7,100),Q(l,1000),Q(l+8,1000))
                yield 'tall',cut(b,2,True),c
        else:
            b,c=ideal(F,P,branchcopy(x),ext,0,0,min(gap,Q(7,100)),q,top-other)
            if F[1:-1]==['A1','A1']:cut(b,3,False)
            yield 'short',b,c
        for mode in (1,2,3):
            size=100 if F[0]=='D20'and F[1:] == ['A1','a1'] and mode==1 else 20
            for j in range(size):
                l=Q(j,size)
                if l>=gap:break
                v=min(Q(j+1,size),gap)
                b,c=ideal(F,P,branchcopy(x),ext,mode,l,v,q,top-l*l-other)
                yield 'long'+str(mode),b,c
def constants():
    assert Q(71,100)>high(Q(1,2))
    x=Q(9,10);y=Q(9396,10000)
    assert 8*x**3-4*x*x-4*x+1<0 and 4*y**3-3*y<Q(1,2)
    assert Q(523,800)<(3+low(5))/8
    assert J2(1,2)**2>=171570000*M and J2(1,3)**2>=101000000*M
    assert Q(71,1000)<Q(pr(Q(1,4)),M)
    assert high(Q(226,1000))<Q(476,1000)
    assert 2*Q(476,1000)/Q(93,100)<Q(103,100)
    assert js(Q(523,800))**2>226000000*M
    assert Q(103,100)**2-1<Q(1,16)
    assert (6*high(2)-8)/7<Q(7,100)
def verify(opt=None,fast=None):
    configure();constants()
    # Recheck the spin exclusions used at the smaller budgets.
    book0=json.loads((base/'truss.json').read_bytes())
    scores=arcbounds(book0['arc'],None)
    assert all(scores['D'+str(i)]>=v for i,v in enumerate((873060000,886660000,884150000,883180000),18))
    path=base/'cuff.json'
    book={}if opt else json.loads(path.read_bytes())
    used=set()
    for n in (23,22):
        src=base/f'truss{n}.tsv'
        top=src.read_text().splitlines()
        dst=base/f'cuff{n}.tsv'
        left=top[:1];cnt=Counter();st=[0]*4
        for raw,F,P in rows24('truss'+str(n)):
            if F[-1]!='a1' or len(F)<3 or int(F[0][1:])<18:
                left.append(raw);continue
            key='+'.join(F)
            assert key not in used and raw.startswith('all')
            assert F[0][0]in 'BD'and 18<=int(F[0][1:])<=21
            used.add(key)
            if opt:book[key]=[]
            i=0
            for tag,b,c in tasks(F,P):
                if opt:book[key].append([])
                ok,C=solve(b,True,c,module(F[0]),book[key][i],opt,fast,4000)
                assert ok,(key,tag,i,c,getattr(b,'gap',None))
                st=list(map(sum,zip(st,C)))
                cnt[tag]+=1;i+=1
            assert i==len(book[key])and i
            if opt:print(key,i,flush=True)
        if opt:dst.write_text('\n'.join(left)+'\n')
        assert left==dst.read_text().splitlines()
        print(n,'removed',len(top)-len(left),'trees',sum(cnt.values()),cnt,'nodes / old / extra / overlap',st,'remaining',len(left)-1,flush=True)
    assert set(book)==used
    if opt:path.write_text(json.dumps(book,separators=(',',':')))
if __name__=='__main__':verify()
