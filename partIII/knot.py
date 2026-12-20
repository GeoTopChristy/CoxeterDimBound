"""Small ordinary and exceptional exterior components in dimensions 22,23."""
from cuff import *
from rank25 import reduced
def pairguard(b):
    def ok(v):
        S,m,X,Y,y,P=v
        if S==((0,7),)and not m:return False
        q=b.out[id(P)]
        if q not in (0,8,16):return True
        if q and dict(b.ranges)[q]!=q:return True
        a=low(Q(X,3*b.H));c=high(Q(Y,3*b.H))
        if not q:return not fails(a,c)
        for i in (1,2):
            s=Q(i*i*q,72)
            if not fails(a-high(s),c-low(s)):return True
        return False
    b.V=[v for v in b.V if ok(v)]
    b.compat.clear()
    return b
def props2(b,cap=106000000):
    pairguard(b)
    g=module(b.t+str(b.r))
    w=high(Q(cap,M))
    v=high(3*Q(cap,M))-Q(J2(1,4),M)
    for S,m,X,Y,U,P in b.V:
        q=b.out[id(P)]
        if len(S)!=1:continue
        k,z=S[0];k+=1
        if k==1 and z==4 and q==8:
            for i in g.R:
                L=Q(g.D[i],3)
                U[i-1]=max(U[i-1],((1-v)**2*L-v*v)*M//(2*(1-v)*high(L)))
        if not m and z in (3,4,6):
            a=ff.lam2(g,k)*{3:1,4:2,6:3}[z]
            for i in g.R:
                d=(g.D[k]-2/a)*g.D[i]/g.A[k][i]**2
                if 0<d<Q(3,4):
                    U[i-1]=max(U[i-1],(1-high(Q(3,4)-d)-w/2)*M//high(d))
    return b
def tag7(b):
    b.V=[v for v in b.V if v[3]>b.H and (v[1] or v[3]*100>267*b.H)]
    b.compat.clear()
    return b
def more7(b):
    b=tag7(b)
    a=Q(90096,100000);c=Q(90097,100000)
    def ok(v):
        S,m,X,Y,y,P=v
        q=b.out[id(P)]
        u=low(Q(X,b.H)*(4*a*a/3-1));w=high(Q(Y,b.H)*(4*c*c/3-1))
        if q==0:return not fails(u,w)
        if q in (8,16)and dict(b.ranges)[q]==q:
            return any(not fails(u-c*high(Q(j*j*q,72)),w-a*low(Q(j*j*q,72)))for j in (1,2))
        return True
    b.V=[v for v in b.V if ok(v)]
    b.compat.clear()
    return b
def lowordinary(b,n):
    assert n in (1,2)
    def ok(v):
        S,m,X,Y,G,P=v
        q=b.out[id(P)]
        a=low(Q(X,b.H));c=high(Q(Y,b.H))
        for A,u,z in exts(2):
            if 24*u>dict(b.ranges).get(q,q)or 24*z<q:continue
            if all(not fails((a-g)*low(Q(1,2)) if a>=g else -1,(c-f)*high(Q(1,2)) if c>=f else -1)for f,g in A[:n]):return True
        return False
    b.V=[v for v in b.V if ok(v)]
    b.compat.clear()
    return b
from side24 import verify_constants
def constants():
    verify_constants()
    a,b=Q(90096,100000),Q(90097,100000)
    c,C=(3+low(5))/8,(3+high(5))/8
    l,L=1/(4*(1-a*a))-1,1/(4*(1-b*b))-1
    assert pr(l/(l+Q(3,4)))>=90000000
    assert pr((1/high(5))/(1/low(5)+Q(1,2)))>=90000000
    assert pr(3*(2*c-1)/(2*C))>=170000000
    for x,y in ((2*c-1,2*C-1),(l,L),(1/high(5),1/low(5))):
        for h in (Q(3,2),Q(13,8)):
            assert fails(low(h*x),high(h*y))
    for x,y in ((Q(1,8),Q(1,8)),(Q(3,8),Q(3,8)),(Q(1,8)+low(2)/4,Q(1,8)+high(2)/4)):
        for h in (Q(11,8),Q(3,2)):assert fails(low(h*x),high(h*y))
    assert Q(5,6)>b*b and Q(5,6)<(2+low(2))/4
    assert (2*Q(81,100)-1)*(Q(1,8)+low(2)/4)>Q(1,4)
    assert low(Q(7,32))-high(3)/8>0 and high(Q(7,32))<Q(1,2)<3*low(3)/8
    assert pr(Q(1,3))>101000000 and (1-high(Q(1,2)))**2*M>85786000
    assert Q(267,1000)+Q(71796,10**6)+Q(77,100)>1
    assert pr(Q(1,4))>=71796000 and pr(Q(46,100))>141000000
    assert 4*(4*b*b/3-1)*Q(267,100)<1
    assert high(Q(1,2))**2<Q(51,100)
    assert 4*Q(1,2)/3==Q(2,3)

def tasks(F,P):
    t,u=F[:2]
    r=int(t[1:])
    def fresh():
        b,flag,c=select(F,P,'all',0,0)
        if u[0].islower():
            assert flag
            reduced(b);b.compat.clear()
        return b,flag
    def init(cap):
        b,w=fresh()
        if t[0]=='D':
            if u=='a2':assert cap<=884150000
            gone(b,drops(t))
        return b,w,cap
    if F[1:]==['A1','A1']:
        assert t in ('D20','D21')and P[0]>=770000000
        for j in (0,1,2):
            b,w,c=init(M-101000000*(2-j)-85786000*j)
            assert dict(b.ranges)[6]==6
            gone(b,[(((1,3),),6)])
            if j:lowordinary(b,j)
            yield b,w,c
        return
    assert len(F)==2
    if u in ('A3','H3'):
        assert r==19
        b,w,c=init(M-(171570000 if u=='A3'else P[1]))
        if u=='H3':gone(b,[(((2,3),),0)])
        yield b,w,c
        return
    if u in ('i2','b2'):
        assert r in (20,21)
        b,w,c=init(M-max(P[1],90000000))
        gone(b,[(((4,3),),0)])
        yield b,w,c
    elif u=='a3':
        assert r in (19,20)
        yield init(830000000)
        for cap in (894000000,899000000):
            b,w,c=init(cap)
            gone(b,[(((4,3),),0),(((0,7),),0)])
            if cap==899000000:
                gone(b,[(((10,3),),0)])
                b.V=[v for v in b.V if v[1]or v[3]>=2*b.H]
                if t=='D19':
                    assert dict(b.ranges)[9]==9
                    gone(b,[(((j,3),),9)for j in (17,18)])
                b.compat.clear()
            yield b,w,c
    else:
        assert u=='a2'and r in (20,21)
        yield init(859000000)
        b,w=fresh()
        yield more7(b),w,920000000
        for p,h in [(141000000,106000000),(106000000,90000000),(90000000,82000000),(82000000,75000000),(75000000,71796000)]:
            b,w=fresh()
            assert dict(b.ranges)[8]==8
            yield props2(b,p),w,M-h

def verify(opt=None,fast=None):
    configure();constants()
    p=arcbounds(json.loads((base/'truss.json').read_bytes())['arc'],None)
    assert min(p[t]for t in ('D19','D20','D21'))>=883180000 and p['D20']>=884150000
    path=base/'knot.json'
    book={}if opt else json.loads(path.read_bytes())
    used=set()
    for n in (23,22):
        top=(base/f'cuff{n}.tsv').read_text().splitlines()
        left=top[:1];cnt=Counter();st=[0]*4;nt=0
        for raw,F,P in rows24('cuff'+str(n)):
            if F[0][0]not in 'BD' or int(F[0][1:])<19 or F[1:]in (['A1'],['a1']):
                left.append(raw);continue
            key='+'.join(F)
            assert key not in used and raw.startswith('all')
            used.add(key);cnt[F[1]]+=1
            if opt:book[key]=[]
            i=0
            for b,w,c in tasks(F,P):
                if opt:book[key].append([])
                ok,C=solve(b,w,c,module(F[0]),book[key][i],opt,fast,8000)
                assert ok,(key,i,c,getattr(b,'gap',None))
                st=list(map(sum,zip(st,C)))
                nt+=1;i+=1
            assert len(book[key])==i and i>0
            if opt:print(key,i,flush=True)
        dst=base/f'knot{n}.tsv'
        if opt:dst.write_text('\n'.join(left)+'\n')
        assert dst.read_text().splitlines()==left
        print(n,'removed',sum(cnt.values()),cnt,'trees',nt,'nodes / old / extra / overlap',st,'remaining',len(left)-1,flush=True)
    if opt:path.write_text(json.dumps(book,separators=(',',':')))
    assert set(book)==used
if __name__=='__main__':verify()
