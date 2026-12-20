"""Verification for the second set of disconnected cases, total rank 26."""
from start26 import *
from finish27 import *

qdata.update({'D14':(0,[(12,12)]),'D17':(0,[(12,12)])})

def rows26():
    for line in (base/'start26.tsv').read_text().splitlines()[1:]:
        z,f,p=line.split()
        yield z,f.split('+'),list(map(int,p.split(',')))
def super17(b):
    b.V=[v for v in b.V if v[3]>=b.H or (v[1]and dict(b.ranges)[b.out[id(v[-1])]]>=12)]
    b.normal=[max(y,J2(1,2))for y in b.normal]
    return b
def no17(b):
    return remove(b,[((2,3),)])
def typeU(b,k):
    a,b0=(11,4) if k=='a10'else(1,1)
    b.V=[v for v in b.V if v[1]or b0*v[3]>=a*b.H]
    b.normal=[max(x,J2(5,11)if k=='a10'else J2(1,2))for x in b.normal]
    return b

def jointE(b,cap):
 for i in range(1,8):
    l=Q(1,2)if i==1 else Q(i,8)
    for u in spec:
        if l+u<1:
            y=(1-high(1-l-u)-high(u)*high(Q(M-cap,M)))/high(l)
            b.normal[i-1]=max(b.normal[i-1],y*M//1)
 return b
def vectors26(t,r,j,d):
    a,C,k,_=build(t,r)
    assert max(a)==1
    return [(t,r,i,d*k,C[i][j])for i in range(r) if d*k*C[i][i]<C[i][j]**2]
@lru_cache(None)
def dot26(x,y):
    t,r,i,d,b=x;u,m,j,e,c=y
    assert (t,r)==(u,m)
    a=high(Q(d*e))
    assert a*a==d*e  # all scalar products here are rational
    return Q(build(t,r)[1][i][j],b*c)*a

def check_dual(groups,weights):
    A=[{x[2]:x for x in g}for g in groups]
    assert all(len(a)==len(g)for a,g in zip(A,groups))
    B=[]
    for entry,w in weights:
        assert w>0 and len(entry)==len(A)
        B.append(([None if i is None else a[i] for a,i in zip(A,entry)],Q(w,10**7)))
    def dot(X,Y):
        return sum(dot26(x,y)for x,y in zip(X,Y)if x and y)
    assert all(0<dot(X,X)<1 for X,w in B)
    z=2*sum(w*(1-high(1-dot(X,X)))for X,w in B)
    z-=sum(w*u*dot(X,Y)for X,w in B for Y,u in B)
    assert z>1
    return z
def quick():
    spin(16)
    assert Q('.86993')+Q('.17157')>1 and J2(1,2)**2>171570000*M
    assert Q('.739')+Q(1,3)>1
    assert J2(43,44)**2+300010000*M>M*M
    assert J2(47,48)**2+300010000*M>M*M
    assert Q(5,16)+Q(2,3)==Q(47,48)
    assert Q('.215')>Q('.21') and Q('.21')**2>Q('.041')
    assert 2*Q('.21')/(1-Q('.21')**2)<Q('.5')
    T=vectors26('D',16,15,4)
    W=vectors26('D',16,3,4)
    X=vectors26('D',10,9,1)
    E=vectors26('E',8,6,1)
    e=vectors26('A',1,0,Q(1,4))
    for g,i,v in ((T,10,Q(8,11)),(X,8,Q(5,16)),(e,0,Q(1,4)),
                  (vectors26('E',8,0,4),4,Q(2,3)),
                  (vectors26('D',8,3,4),2,Q(2,3))):
        a=next(x for x in g if x[2]==i)
        assert dot26(a,a)==v
    assert [dot26(x,x)for x in E]==spec
    N=None
    x=check_dual([T+W,X],[
        ((6,N),611960),((8,N),2018940),((N,2),2557190),
        ((2,8),4609264),((14,5),4108164)])
    y=check_dual([T,E,e],[
        ((N,0,0),2413103),((10,N,0),4767005),((12,4,N),1125610),
        ((13,2,N),1151072),((14,5,N),3290114)])
    print('joint bounds, floor in millionths:',x*10**6//1,y*10**6//1)
def branch26(z,F,P):
    T,*out=F
    cap=M-sum(P[1:])
    def init():return choose27(F,P,0)
    if z=='low'and 'E8'not in F:
        assert T in ('B17','D17')and F[1]in ('a9','d9')and len(F)==2
        yield alt18(F[1],F,P),True,cap
        return
    if set(F)&{'a10','d10'}:
        j=next(i for i,k in enumerate(F)if k in ('a10','d10'))
        k=F[j];b=choose27(F,P,j)
        b.V=[v for v in b.V if v[1]or (8 if k=='a10'else 4)*v[3]>b.H]
        yield b,False,M-sum(P)+P[j]
        L=[max(p,be(s,J2(2,5)))for s,p in zip(F,P)]
        if sum(L)>=M:return
        i=0 if T=='D16'else 1
        assert (T=='D16'and len(F)==2)or (j==0 and out in (['D8','D8'],['X8','X8']))
        def shorter():return typeU(choose27(F,P,i),k)
        s=F[i];target=M-sum(P)+P[i]
        if k=='a10':
            yield shorter(),True,target
            return
        if s=='D16':
            yield nos(shorter()),True,target
            yield remove(shorter(),[((3,3),)]),True,target
        else:
            assert P[2]>=300010000
            yield remove(shorter(),[((3 if s=='D8'else 0,3),)]),True,target
        return
    if T=='D12':
        assert out[0]=='D12'and out[1:] in [['A1','A1'],['A2'],['B2'],['I2']]
        assert P[0]+P[1]+171570000>=M
        yield nos(init()),False,cap
        return
    if T=='D17' and z=='all':
        yield nos(init()),False,cap
        yield no17(init()),False,cap
        L=[P[0]]+[max(p,be(s,J2(1,2)))for s,p in zip(out,P[1:])]
        if sum(L)<M:
            assert out in (['A9'],['D9'])
            yield super17(choose27(F,P,1)),True,M-P[0]
        return
    if 'E8'in F and T in ('D9','D15','D17'):
        assert z=='low'and F.count('E8')==1 and 'a1'in out
        def new():
            b=init();trim(b,F)
            return b
        if T=='D9':
            assert P[1]+P[2]+M//2>M and Q(2,9)>Q('.47')**2
        else:
            b=new();small27(b)
        if T=='D17':
            yield b,True,785000000
            b=new();small27(b);jointE(b,785000000)
        if T!='D9':yield b,True,cap
        assert sum(P)+42**2*100000>=M
        for a in range(0,42,3):
            if sum(P)+a*a*100000>=M:break
            yield long27(new(),a+3),True,cap-a*a*100000
        return
    if T=='D16':
        if 'a1'not in out:
            assert set(out)&{'a3','a2','i2','b2','a9','d9'}
            if 'a9'in out:assert 'A1'in out and P[0]+P[1]+127010000>=M
            yield nos(init()),True,cap
            return
        if 'E8'in out:
            assert out==['E8','A1','a1']
            b=init();trim(b,F)
            yield b,True,739000000
            return
        yield nos(init()),True,cap
        assert sum(P)>=959000000
        if out==['D8','A1','a1']:return
        b=pure1(init());small27(b)
        yield b,True,cap
        yield long27(pure1(init()),25),True,cap
        return
    yield None,False,0

def reduce26(propose=None):
    quick()
    path=base/'reduce26.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();tot=0;tests=0;cuts=Counter()
    left=['branch\tforest\tprices_1e9']
    for z,F,P in rows26():
        key=z+':'+'+'.join(F)
        assert key not in seen
        seen.add(key)
        todo=list(branch26(z,F,P))
        assert todo
        if propose:
            data[key]=[[]for _ in todo]
            for j,((b,flag,c),tree) in enumerate(zip(todo,data[key])):
                if b is None or not b.check(flag,c,tree,propose):
                    if b is not None:print('open',key,j,c,flush=True)
                    data[key]=None
                    break
        if data[key] is None:
            left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
            continue
        assert len(todo)==len(data[key])
        for (b,flag,c),tree in zip(todo,data[key]):
            assert b is not None
            if not propose:
                q=b.cells
                assert b.check(flag,c,tree),key
                tot+=b.cells-q
            tests+=1
        cuts[F[0]]+=1
    assert seen==set(data) and len(seen)==116
    filename=base/'reduce26.tsv'
    if propose:
        filename.write_text('\n'.join(left)+'\n')
        path.write_text(json.dumps(data,separators=(',',':')))
    assert left==filename.read_text().splitlines()
    print('26, starting',len(seen),'certified',cuts,tests,'tests',tot,'replayed nodes, remaining',len(left)-1)
if __name__=='__main__':reduce26()
