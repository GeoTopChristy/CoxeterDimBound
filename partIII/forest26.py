"""26, disconnected. One large block and two to four remaining nodes."""
from reduce26 import *
from fan import low
def tailrows26(file='blocks26'):
    for line in (base/(file+'.tsv')).read_text().splitlines()[1:]:
        z,f,p=line.split()
        assert z=='all'
        yield f.split('+'),list(map(int,p.split(',')))
def rank2verify():
    # Both positive contacts are possible in B2. The inverse diagonal
    # is >= 2, so m < 15/8 forces each contact squared below one.
    # At the minimum h=1/sqrt(2), h/(h+3/4)>7/15 iff 16*sqrt(2)>21.
    assert Q(3,2)<1+low(2)/2<1+high(2)/2<Q(15,8)
    assert Q(15,8)/2<1 and 16*low(2)>21
    assert 2*low(2)/(3+2*high(2))>Q(7,15)
    assert J2(7,15)**2>154000000*M
    assert J2(12,25)**2>154000000*M
    assert 4*J2(2,5)**2>3*154000000*M
    assert J2(1,2)**2>171570000*M
    assert Q('1.74')<Q(1,3)+Q(4,3)*((3+low(5))/8+(1+low(5))/8)
    assert Q(1,3)+Q(4,3)*(Q(3,4)+low(Q(3,4))/2)>Q(15,8)
    c5=(3+low(5))/8;C5=(3+high(5))/8
    assert Q('.6545')<c5<=C5<Q('.6546')
    assert c5/(1-c5)>Q(15,8) and Q(1,2)/(1-C5)<Q(3,2)
    c8=(2+low(2))/4;C8=(2+high(2))/4
    assert 4-3/c8>Q(12,25)
    assert Q('.29289')**2>Q('.154')-Q('.071796')
    assert J2(1,3)**2>101000000*M
    assert Q(3,4)/(1-Q(29,100))<Q('1.06')
    assert J2(29,100)**2>82204000*M
    assert J2(25,31)**2>154000000*M
    # isolate cos(pi/7) by polynomial; cos(pi/9) likewise
    def seven(x):return 8*x**3-4*x*x-4*x+1
    def nine(x):return 8*x**3-6*x-1
    a,b=Q('.90096'),Q('.90097')
    assert seven(a)<0<seven(b)
    assert nine(Q('.9396'))<0<nine(Q('.9397'))
    # squared products with the D24 half spin
    r=Q(1,4)/(1-b*b)
    assert r<Q('1.329') and Q('1.327')<Q(1,4)/(1-a*a)
    assert C5<2*(Q(1,4)/(1-a*a)-1)<2*(r-1)<Q(3,4)
    assert Q(1,2)<2*(2*c5-1)<2*(2*C5-1)<c5
    assert Q('.9397')**2<2/high(5)<2/low(5)<(5+low(5))/8
    assert 2*(4*b*b/3-1)<Q(1,4)
    assert 4-3/c8>Q('.48')
    assert C5<Q(2,3)<Q(3,4)
    assert Q(2,3)*low(2)>Q('.94') and Q(2,3)*high(2)<Q('.95')
    assert 1-(Q(314,1300)-Q(314,1300)**3/6)**2<Q(2,3)*low(2)
    assert Q(2,3)*high(2)<(1+a)/2
    # D23+A3
    assert Q(15,8)*Q(1,8)<Q(1,4)
    assert 3-2/(a*a)>Q('.5')
    assert Q(1,2)<Q(15,8)*(2*c5-1)<Q(15,8)*(2*C5-1)<c5
    assert C5<Q(15,8)*Q(3,8)<Q(3,4)
    assert Q('.9397')**2<Q(15,8)*(Q(1,8)+low(2)/4)<Q(15,8)*(Q(1,8)+high(2)/4)<(5+low(5))/8
    assert Q('.29')**2>Q('.084') and Q('.71')**2*8>4
    assert Q('.115')<Q('.17157')
def extverify():
    assert Q('.174')**2>Q('.131')-Q('.101')
    assert 2*Q('.174')/(1-Q('.174')**2)<Q('.36')
    assert Q(23,16)*Q('.826')**2+Q('.101')>1
    assert Q('.362')**2>Q('.131')
    assert 4*J2(1,3)**2>3*134690000*M
    assert 2*Q('.071796')+Q('.836')>1-Q('.174')**2
    assert Q('.071796')+Q('.095')+Q('.819')>1-Q('.174')**2
    assert Q('.071796')+Q('.101')>Q('.164')
    assert J2(7,12)**2>181000000*M
    assert Q('.101')+Q('.12701')>Q('.181')
    assert Q('.071796')+Q('.13469')>Q('.181')
    assert Q('.17157')+Q('.095')>Q('.181')
    assert J2(10000,10000+4*36**2)**2>181000000*M

def extjoint(b,q,upper):
    pure1(b);small27(b)
    for i in range(1,8):
        l=Q(1,2)if i==1 else Q(i,8)
        if l+q<1:
            a=(1-high(1-l-q)-high(q)*Q(upper,1000))*M//high(l)
            b.normal[i-1]=max(b.normal[i-1],a)
    return b
def forest26(F,P):
    T,S,*rest=F
    def init():return choose27(F,P,0)
    if T in ('D25','B25')or (T in ('B24','D24')and S=='A1'and rest==['a1']):
        yield None,0
        return
    if T=='D22':
        assert S in ('A2','B2','I2') and rest==['A1','a1'] and P[1]>=95000000
        yield init(),819000000
        return
    if T in ('B23','D23')and rest:
        if S=='A1':
            assert rest==['A1','a1']
            yield init(),836000000
        else:
            assert rest==['a1'] and S in ('A2','B2','I2') and P[1]>=101000000
            yield init(),869000000
            if S=='I2':yield extjoint(init(),Q(1,3),362),899000000
        return
    if T=='D24' and S in ('A1','A2','B2','I2'):
        assert rest==(['A1'] if S=='A1'else [])
        yield init(),846000000
        return
    assert not rest and (T in ('D23','B23')and S=='a3'or T in ('D24','B24')and S in ('a2','b2','i2'))
    def reduced():return remove(single(no27(init())),[((1,4),)])
    if T[0]=='D':yield reduced(),885000000
    def final():
        b=reduced()
        return nos(b)if b.t=='D'else b
    if S=='a2':
        yield final(),916000000
        yield bad(final(),((0,4),),8),M-P[1]
    else:yield final(),M-P[1]
def go26(propose=None):
    rank2verify();extverify()
    path=base/'forest26.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();tot=0;tests=0;cuts=Counter()
    left=['branch\tforest\tprices_1e9']
    for F,P in tailrows26():
        key='+'.join(F)
        assert key not in seen 
        seen.add(key)
        todo=list(forest26(F,P))
        assert todo
        if propose:
            data[key]=[[]for _ in todo]
            for j,((b,c),tree) in enumerate(zip(todo,data[key])):
                if b is None or not b.check(b.exception,c,tree,propose):
                    print('open',key,j,c,flush=True)
                    data[key]=None
                    break
        if data[key] is None:
            left.append('all'+'\t'+key+'\t'+','.join(map(str,P)))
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
    assert seen==set(data) and len(seen)==26
    filename=base/'forest26.tsv'
    if propose:
        filename.write_text('\n'.join(left)+'\n')
        path.write_text(json.dumps(data,separators=(',',':')))
    assert left==filename.read_text().splitlines()
    print('26, starting',len(seen),'certified',cuts,tests,'tests',tot,'replayed nodes, remaining',len(left)-1)
if __name__=='__main__':go26()
