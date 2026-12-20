from reduce27 import *
from copy import copy
def rem():
    for line in (base/'reduce27.tsv').read_text().splitlines()[1:]:
        z,f,p=line.split()
        yield z,f.split('+'),list(map(int,p.split(',')))
def remove(b,ls):
 b.V=[v for v in b.V if v[1]or v[0]not in ls]
 return b
def nohalf(b):return remove(b,[((0,6),),((2,3),)])
def no27(b):return nohalf(rm34(b))
def nos(b):return remove(b,[((b.r-1,3),),((b.r-2,3),)])
def bad(b,s,q):
 b.V=[v for v in b.V if v[0]!=s or b.out[id(v[-1])]!=q]
 return b
def mv(b,q,u):
 for v in b.V:
    if v[0]==((1,3),)and b.out[id(v[-1])]==q:
        for i in range(2,b.r+1):
            j=b.r if b.t=='D'and i==b.r-1 else i
            l2=Q(q*j,48);a=1-Q(u,1000)
            Y=v[-2];Y[i-1]=max(Y[i-1],(a*a*l2-(1-a)**2)*M//(2*high(l2)*a))
 return b

def pure1(b):
    b.V=[v for v in b.V if v[1] or v[3]>=b.H]
    return b
def extra3(b,ceil=372):
    # e time 1/sqrt(2)
    finite29(b,707,708)
    for s,m,x,y,Y,f in b.V:
        if m or s not in (((2,3),),((3,3),)):continue
        k=1+s[0][0]
        for i in range(2,6):
            t=Q((k-2)*i,min(i,k)**2)
            if 3*t>=2:continue
            val=(1-high(Q(2,3)-t)-high(Q(1,3))*Q(ceil,1000))/high(t)
            Y[i-1]=max(Y[i-1],val*M//1)
    return b
def in4(b,d,up):
    g=(1-high(1-Q(1,2)-d)-high(d+Q(1,1000))*up)*M//high(Q(1,2))
    b.normal[3]=max(b.normal[3],g);b.Y[3]=max(b.Y[3],g)
    for s,m,x,y,Y,f in b.V:
        if not m and s in (((0,7),),((0,7),(1,3))):
            Y[0]=max(Y[0],g if len(s)==1 else J2(8,9))
    return remove(b,[((0,7),(1,4))])
def scalar27():
    assert Q('.372')**2>Q('.138')
    assert Q('.332')**2+Q('.893')>1
    assert Q('.395')<Q('.809')**2/(1+Q('.809')**2)<Q('.8091')**2/(1+Q('.8091')**2)<Q('.396')
    assert J2(395,1000)**2>124000000*M
    assert Q('.809')<(1+Q(down(5),M))/4 and (1+high(5))/4<Q('.8091')

    assert J2(1,3)**2>101000000*M
    assert 2*J2(4,9)**2>Q('1.8')*154000000*M
    assert J2(1,3)>317800000
    assert high(Q(3,4))*Q('.3178')<Q('.2753')
    assert Q('1.5')*Q('.3178')**2+2*(Q('.315')-Q('.2753'))**2>Q('.154')
    assert Q('.315')<Q(J2(1,3),M)
    assert (1-Q('.315'))**2*24>(1+high(1+Q('.315')**2))**2
    assert Q('.205')**2>Q('.04') and 2*Q('.205')/(1-Q('.205')**2)<Q('.43')
    assert J2(10000,10000+4*43**2)**2>141000000*M
    assert Q('.362')**2>Q('.1305')
    assert Q('.8695')+Q('.13469')>1
    assert J2(1,2)**2>141000000*M
    assert Q('.29')**2>Q('.084')
    assert (1-Q('.29'))**2*25/3>(1+high(1+Q('.29')**2))**2
    assert J2(30,100)**2>84000000*M
    assert 4-3/Q('.9009')**2>Q('.30')
    assert Q('.809')**2< Q(17,8)*Q('.309') and Q(17,8)*Q('.3091')<Q(3,4)
    assert Q(1,4)/(1-Q('.9009')**2)-1>Q('.327')
    assert Q(1,4)/(1-Q('.902')**2)-1<Q('.342')
    assert Q('.81')**2<Q(17,8)*Q('.327')<Q(17,8)*Q('.342')<Q(3,4)
    assert Q('.44721')**2<Q(1,5)<Q('.44722')**2
    assert 1-(Q(3,13)-Q(3,13)**3/6)**2<Q(17,8)*Q('.44721')
    assert Q(17,8)*Q('.44722')<(1+Q('.9009'))/2
    assert Q('.24')**2>Q('.129')-Q('.071796')
    assert Q('.76')**2*25/16+Q('.24')**2+Q('.071796')>1
    assert Q('.307')**2>Q('.094')
    assert (1-Q('.307'))**2*26>(1+high(1+Q('.307')**2))**2
    for i in [25,27]:assert Q(1,2)<Q(i,16)-1< Q('.707')
def close27(F,P):
    T,S,*rest=F
    def make():return choose27(F,P,0)
    cap=M-sum(P[1:])
    if T=='D24':
        if S=='A1':
            assert rest==['A1','a1']
            yield make(),850000000
            yield single(rm34(make())),cap
            yield para(rm34(make())),cap
        elif S in ('A2','B2','I2'):
            assert rest==['a1'] and P[1]>=101000000
            yield make(),859000000
            yield long27(pure1(make()),21),cap
            b=pure1(make());small27(b)
            yield b,869500000
            if S=='I2':
                b=pure1(make());small27(b)
                for i in range(2,6):
                    l=Q(i,8)
                    b.normal[i-1]=max(b.normal[i-1],(1-high(1-l-Q(1,3))-high(Q(1,3))*Q('.362'))*M//high(l))
                yield b,cap
        elif S=='H3':
            assert not rest
            yield make(),846000000
        elif S=='A3':
            assert not rest
            yield make(),846000000
            yield mv(remove(single(make()),[((1,4),)]),12,315),cap
            yield para(make()),cap
        else:
            assert S=='a3'and not rest
            yield make(),885000000
            yield bad(remove(single(no27(make())),[((1,4),)]),((1,3),),12),899000000
        return
    if T in ('B25','D25'):
        if S=='A1':
            assert rest==['a1']
            yield make(),871000000
            for b,c,name in ideal29(make(),T[0],25,F[1:],P[1:]):yield copy(b),c
            return
        assert S in ('a2','b2','i2')and not rest
        yield make(),861100000
        if T=='B25':
            assert S=='a2'
            yield single(no27(make())),cap
            yield para(rm34(make())),cap
        elif S=='a2':
            yield single(no27(make())),916000000
            yield bad(nos(single(no27(make()))),((0,4),),8),cap
        else:
            yield nos(single(no27(make()))),cap
        return
    assert T in ('B26','D26')and not rest
    if S=='A1':
        if T=='D26':
            yield make(),862000000
            yield extra3(make()),893000000
            yield in4(finite29(make(),809,810),Q('.395'),Q('.372')),876000000
        else:yield make(),890000000
        b=make();shorten(b)
        yield b,899000000
        yield single(rm34(make())),906000000
        yield mv(remove(single(rm34(make())),[((1,4),)]),12,307),914214000
        yield para(rm34(make())),914214000
        return
    assert S=='a1'
    yield None,0

def verify27(propose=None):
    scalar27()
    path=base/'close27.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();tot=0;tests=0;cuts=Counter()
    left=['branch\tforest\tprices_1e9']
    for z,F,P in rem():
        key='+'.join(F)
        assert key not in seen and z=='all'
        seen.add(key)
        todo=list(close27(F,P))
        assert todo
        if propose:
            data[key]=[[]for _ in todo]
            for j,((b,c),tree) in enumerate(zip(todo,data[key])):
                if b is None or not b.check(b.exception,c,tree,propose):
                    print('open',key,j,c,flush=True)
                    data[key]=None
                    break
        if data[key] is None:
            left.append(z+'\t'+key+'\t'+','.join(map(str,P)))
            continue
        assert len(todo)==len(data[key])
        for (b,c),tree in zip(todo,data[key]):
            assert b is not None
            if not propose:
                q=b.cells
                assert b.check(b.exception,c,tree),key
                tot+=b.cells-q
            tests+=1
        cuts[F[0]]+=1
    assert seen==set(data) and len(seen)==17
    filename=base/'close27.tsv'
    if propose:
        filename.write_text('\n'.join(left)+'\n')
        path.write_text(json.dumps(data,separators=(',',':')))
    assert left==filename.read_text().splitlines()
    print('27, starting',len(seen),'certified',cuts,tests,'tests',tot,'replayed nodes, remaining',len(left)-1)
if __name__=='__main__':verify27()
