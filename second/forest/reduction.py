"""Rank 26/27 initial residuals and the small blocks."""
from arcs import *

def intersection(blocks,terms):
    # A component has a name, contact, and numerator d in
    # W_i^2=d*C_ii/C_ij^2. Keep the contact column for each direction.
    vec=[]
    for coords,w in terms:
        q=[]
        for idx,(s,j,d) in zip(coords,blocks,strict=True):
            if idx is not None:
                _,C,k,_=build(s[0],int(s[1:]))
                feasible=[j0 for j0 in (j if type(j)==tuple else (j,))
                          if C[idx][idx]*k*d<C[idx][j0]**2]
                assert len(feasible)==1,(idx,s,j)
                q.append((idx,Q(1,C[idx][feasible[0]]),C,d*k))
            else:q.append(None)
        assert w>0
        vec.append((q,w))
    def gram(X,Y):
        return sum(a[1]*c[1]*a[2][a[0]][c[0]]*a[3] for a,c in zip(X,Y) if a and c)
    assert all(0<gram(x,x)<1 for x,w in vec)
    return sum(2*w*(1-high(1-gram(x,x))) for x,w in vec)-sum(
            w*u*gram(x,y) for x,w in vec for y,u in vec)

def joint_checks():
    d=('D16',15,4)
    e=('E8',6,1)
    a=('A1',0,Q(1,4))
    x=('D10',9,1)
    h=('D16',(15,3),4)
    N=None
    tests=[([d,e],[(8,N),(10,6),(12,4),(13,2),(14,5)],[179230,90130,222404,253563,280079],10**6,869930000),
           ([h,x],[(6,N),(8,N),(N,2),(2,8),(14,5)],[611960,2018940,2557190,4609264,4108164],10**7,M),
           ([d,e,a],[(N,0,0),(10,N,0),(12,4,N),(13,2,N),(14,5,N)],[2413103,4767005,1125610,1151072,3290114],10**7,M),
           ([e,a],[(0,0),(7,0)],[2000,12],3000,333344500)]
    for blocks,coords,W,D,cap in tests:
        y=intersection(blocks,list(zip(coords,[Q(w,D) for w in W])))
        assert y*M>cap
        print('joint',blocks,'floor',y*M//1)

def inc27(F,P):
    ret=P[:]
    for j,s in enumerate(F):
        out=F[:j]+F[j+1:]
        if min(map(ini.rank,out))>=4:
            val={'A2':127010000,'B2':127010000,'I2':127010000,'A3':151520000,'H3':145890000}.get(s,0)
            if s=='A1' and any(t.islower() for t in out):val=101000000
            ret[j]=max(val,ret[j])
        if 'a1' in out and all(t=='a1' or ini.rank(t)>=4 for t in out):
            val={'A2':127010000,'B2':127010000,'I2':101000000}.get(s,0)
            ret[j]=max(val,ret[j])
        if s=='A4' and F==['D17','A6','A4']:ret[j]=max(ret[j],161600000)
    for s in ('E8','X8'):
        k=F.count(s)
        if k<2:continue
        cap=k*310344827 if s=='E8' else min(k*332000000,268640000+(k-1)*333330000)
        assert s=='E8' or 'a2' in F
        assert sum(y for t,y in zip(F,ret) if t!=s)+cap>=M
        return None
    if sum(ret)<M:return ret

def addjoint(b,q,u):
    for i in range(1,8):
        t=Q(1,2) if i==1 else Q(i,8)
        if t+q<1:b.normal[i-1]=max(b.normal[i-1],dual(t,q,u))
    return b

def advance(n,z,F,P):
    T,*out=F
    cap=M-sum(P[1:])
    def new(i=0):return make(F,P,i)
    if z=='low':
        if 'E8' not in F:
            assert T[0] in 'BD' and ini.rank(T)==n-9 and out[0] in ('a9','d9')
            yield short_cut(new(),out[0]),True,cap
            return
        assert F.count('E8')==1 and 'a1' in out
        def wall():return force_low(new(),F)
        if T=='D16':
            if n==27:
                assert sum(P[2:])>=130070000 or out==['E8','I2','a1']
                yield wall(),True,cap
            else:
                assert out==['E8','A1','a1']
                yield wall(),True,739000000
            return
        if n==26 and T=='D9':
            assert sum(P[1:])>M//2
        else:
            b=small(wall())
            if n==26 and T=='D17':
                yield b,True,785000000
                b=small(wall())
                for q in ini.spec:addjoint(b,q,high(Q('0.215')))
            yield b,True,cap
        end=42 if n==26 else 40
        assert sum(P)+end**2*100000>=M
        for a in range(0,end,3):
            if sum(P)+a*a*100000<M:
                yield band(wall(),10*(a+3),4),True,cap-a*a*100000
        return
    ten=next((s for s in F if s in ('a10','d10')),None)
    if ten:
        j=F.index(ten)
        if n==27:
            assert 'A1' in F and sum(P)-P[F.index('A1')]+127010000>=M
        p,r=(3,8) if n==27 else (1,8 if ten=='a10' else 4)
        b=new(j)
        b.V=[v for v in b.V if v[1] or v[3]*r>p*b.H]
        yield b,False,M-sum(P)+P[j]
        if n==27:return
        if sum(max(x,ini.wall(s,J2(2,5))) for s,x in zip(F,P))>=M:return
        i=0 if T=='D16' else 1
        assert T=='D16' or (j==0 and out in (['D8','D8'],['X8','X8']))
        def strong():
            b=new(i)
            a,d=(11,4) if ten=='a10' else (1,1)
            b.V=[v for v in b.V if v[1] or d*v[3]>=a*b.H]
            return push(b,J2(5,11) if ten=='a10' else J2(1,2))
        cost=M-sum(P)+P[i]
        if ten=='a10':
            yield strong(),True,cost
        else:
            if T=='D16':yield nofork(strong()),True,cost
            else:assert P[2]>=300010000
            yield exclude(strong(),0 if F[i]=='X8' else 3),True,cost
        return
    if n==27:
        if T=='D16':
            if out==['A6','A4','a1']:
                assert sum(P)>=999410000 and P[0]+P[1]+161600000>=M
                return
            if out==['D8','I2','a1']:assert sum(P)>=988890000 and P[0]+P[1]+127010000>=M
            else:assert set(out)&{'a3','a11','d11'}
            yield nofork(new()),True,cap
        elif (T=='B24' and out==['a3']) or (T=='B25' and out in (['b2'],['i2'])):
            yield new(),True,850000000 if T=='B24' else 861100000
            yield extended(exclude(new(),2,3)),True,cap
            yield parallel(exclude(new(),2,3)),True,cap
        else:
            assert ini.rank(T) in (24,25,26)
            b=new()
            yield b,b.exception,cap
        return
    if T=='D12':
        assert out[0]=='D12' and sum(P[:2])+171570000>=M
        yield nofork(new()),False,cap
    elif T=='D17' and z=='all':
        yield nofork(new()),False,cap
        yield exclude(new(),2),False,cap
        if P[0]+sum(max(y,ini.wall(s,J2(1,2))) for y,s in zip(P[1:],out))<M:
            assert out in (['A9'],['D9'])
            b=new(1)
            b.V=[v for v in b.V if v[3]>=b.H or v[5].z>=12]
            yield push(b,J2(1,2)),True,M-P[0]
    else:
        assert T=='D16'
        yield nofork(new()),True,cap
        if 'a1' in F:
            assert sum(P)>=959000000
            if out!=['D8','A1','a1']:
                yield small(new()),True,cap
                yield band(pure(new()),250,4),True,cap
        elif 'a9' in out:assert 'A1' in out and sum(P[:2])+127010000>=M

def reduction(n):
    tag='reduce'+str(n)
    archive=load(tag)
    kept=[]
    for key,F,P in rows(BASE/('start'+str(n)+'.tsv')):
        cert=archive.pop(key)
        if n==27:P=inc27(F,P)
        if cert is None:
            assert P
            kept.append(line(key,P))
            continue
        if P is None:
            assert cert==[]
            continue
        for (b,flag,c),tree in zip(advance(n,key.split(':')[0],F,P),cert,strict=True):
            b.check(flag,c,tree)
    assert not archive
    assert kept==(BASE/(tag+'.tsv')).read_text().splitlines()[1:]
    report(tag,kept=len(kept))

def blocks():
    d=load('blocks26')
    kept=[]
    for k,F,P in rows(BASE/'reduce26.tsv'):
        if max(map(ini.rank,F))>8:
            kept.append(line(k,P))
            continue
        tree=d.pop(k)
        if 'a2' in F:
            assert F.count('a2')==1 and sum(P)+F.count('X8')*(333330000-268640000)>=M
            if 'D8' in F:
                assert F==['D8','X8','X8','a2'] and P[0]+P[-1]>=336000000
                P[2]=333330000
                make(F,P,0).check(True,M-sum(P[1:]),tree)
                continue
            assert sum(max(v,{'A4':203200000,'I2':127010000}.get(s,0)) for s,v in zip(F,P))>=M
        else:
            assert F[-2:]==['A1','a1']
            G=F[:-2]
            L=P[:-2]
            if k.startswith('all:'):
                assert G in (['D8']*3,['D8','D8','A4','A4'])
                assert sum(L)+min(71796000+169**2*1000,127010000)>=M
                assert sum(L[1:])+min(550000000,371570000+71796000)>=M
            elif G==['D8','D8','E8']:
                assert L[0]+min(771570000,550000000+L[2])>=M
                assert 2*371570000+333340000>=M
            elif G==['D8','E8','E8']:
                assert L[0]+min(620689654+171570000,700000000)>=M
            else:
                assert G[0]=='E8' and 333340000+sum(L[1:])>=M
        assert tree==[]
    assert not d and kept==(BASE/'blocks26.tsv').read_text().splitlines()[1:]
    report('blocks26',kept=len(kept))

def move(b,u):
    a=1-Q(u,1000)
    for S,m,x,y,Y,f in b.V:
        if S!=((1,3),) or f.q!=12:continue
        for i in range(2,b.r+1):
            j=b.r if b.t=='D' and i==b.r-1 else i
            t=Q(j,4)
            Y[i-1]=max(Y[i-1],(a*a*t-(1-a)**2)*M//(2*high(t)*a))
    return b

def residual(n,F,P):
    T,S,*rest=F
    cap=M-sum(P[1:])
    def new():return make(F,P,0)
    def minus():return extended(exclude(new(),2,3))
    def minus4():return exclude(extended(nohalf(new())),((1,4),))
    def mixed():return addjoint(small(new()),Q(1,3),Q('.362'))
    if n==26:
        if T=='D22':
            assert rest==['A1','a1'] and P[1]>=95000000
            yield new(),819000000
        elif T in ('B23','D23') and rest:
            if S=='A1':
                assert rest==['A1','a1']
                yield new(),836000000
            else:
                assert rest==['a1'] and P[1]>=101000000
                yield new(),869000000
                if S=='I2':yield mixed(),899000000
        elif T=='D24' and S in ('A1','A2','B2','I2'):
            assert rest==(['A1'] if S=='A1' else [])
            yield new(),846000000
        else:
            assert not rest and S in ('a2','a3','b2','i2')
            def lastb():return nofork(minus4()) if T[0]=='D' else minus4()
            if T[0]=='D':yield minus4(),885000000
            if S=='a2':
                yield lastb(),916000000
                yield drop(lastb(),((0,4),),8),cap
            else:yield lastb(),cap
    elif T=='D24':
        if S=='A1':
            assert rest==['A1','a1']
            yield new(),850000000
            yield minus(),cap
            yield parallel(exclude(new(),2,3)),cap
        elif S in ('A2','B2','I2'):
            assert rest==['a1'] and P[1]>=101000000
            yield new(),859000000
            yield band(pure(new()),210,4),cap
            yield small(new()),869500000
            if S=='I2':
                b=small(new())
                for i in range(2,6):
                    b.normal[i-1]=max(b.normal[i-1],dual(Q(i,8),Q(1,3),Q('.362')))
                yield b,cap
        elif S in ('A3','H3'):
            yield new(),846000000
            if S=='A3':
                yield move(exclude(extended(new()),((1,4),)),315),cap
                yield parallel(new()),cap
        else:
            assert S=='a3'
            yield new(),885000000
            yield drop(minus4(),((1,3),),12),899000000
    elif T in ('B25','D25'):
        if S=='A1':
            yield new(),871000000
            for _,b,c in smallcases(new,cap):yield b,c
        else:
            assert not rest and S in ('a2','b2','i2')
            yield new(),861100000
            if T=='B25':
                assert S=='a2'
                yield extended(nohalf(new())),cap
                yield parallel(exclude(new(),2,3)),cap
            elif S=='a2':
                yield extended(nohalf(new())),916000000
                yield drop(nofork(extended(nohalf(new()))),((0,4),),8),cap
            else:yield nofork(extended(nohalf(new()))),cap
    else:
        assert T in ('D26','B26') and S=='A1'
        if T=='D26':
            yield new(),862000000
            yield third(new(),372),893000000
            yield both(finite(new(),809,810,263),-1),876000000
        else:yield new(),890000000
        yield third(new()),899000000
        yield minus(),906000000
        yield move(exclude(minus(),((1,4),)),307),914214000
        yield parallel(exclude(new(),2,3)),914214000

def consume(n):
    src,tag=('blocks26','forest26') if n==26 else ('reduce27','close27')
    d=load(tag)
    retained=[]
    for k,F,P in rows(BASE/(src+'.tsv')):
        assert k.startswith('all:')
        proof=d.pop('+'.join(F))
        if proof is None:
            retained.append(line(k,P))
            continue
        for tree,(b,c) in zip(proof,residual(n,F,P),strict=True):
            b.check(b.exception,c,tree)
    assert not d and retained==(BASE/(tag+'.tsv')).read_text().splitlines()[1:]
    report(tag,kept=len(retained))

if __name__=='__main__':
    joint_checks()
    for n in (26,27):reduction(n)
    blocks()
    for n in (26,27):consume(n)
