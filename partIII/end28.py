"""All eleven remaining disconnected forests, dimension 28."""
from tail28 import *
def single(b):
 for s,m,x,y,Y,f in b.V:
    if s==((0,7),) and not m:
        Y[1]=max(Y[1],J2(62,81))
        Y[0]=max(Y[0],J2(31,81))
 return b
def para(b):
 b.normal[1]=max(b.normal[1],500000000)
 b.normal[0]=max(b.normal[0],J2(1,2))
 b.Y[1]=max(b.Y[1],500000000)
 b.Y[0]=max(b.Y[0],J2(1,2))
 b.V=[v for v in b.V if v[1] or v[0]!=((3,4),)]
 return b
def finite28(b,a,u):
    V=b.V;H=b.H
    def ok(v):
        s,m,x,y,Y,f=v
        q=b.out[id(f)]
        beta=0 if not q else down(q,24)
        beta_hi=0 if not q else down(dict(b.ranges)[q],24)+1
        A=down(x,H);B=down(y,H)+1
        L=A*a//1000-(beta_hi*(down(1000000+u*u,1000000)+1))//M-1
        U=(B*u+999)//1000-beta*down(1000000+a*a,1000000)//M
        if not m and 2*U<M:return False
        if a==499 and s==((3,3),)and not m:
            assert x==y==H
            for i in range(3,7):
                t=Q(2*i,min(i,4)**2)
                val=(1-high(1-t-Q(1,5))-high(Q(1,5))*Q(285,1000))/high(t)
                Y[i-1]=max(Y[i-1],val*M//1)
        return U>=0 and (L<=0 or U>=M or any(2*L*Z<=d*M and 2*U*Z>=c*M for c,d in wt(1).values()))
    b.V=list(filter(ok,V));b.compat.clear()
    return b

grid=[0,150,200,240,270,280,285,290,300,310,320,330,350,380,410,430,450,470,490,499,501,510,514,520,534,550,570,590,610,622]
def extraF(b,u):
 y=J2(1000000,1000000+4*u*u)
 y=min(y,M-1000000*u)
 b.normal=list(map(lambda l:max(l,y),b.normal))
 return b
def rm34(b):
    b.V=[v for v in b.V if v[1]or v[0]not in [((2,3),),((3,3),)]]
    b.compat.clear()
    return b

def scalars():
    assert down(3)-M*high(2)>0 and high(3)-Q(down(2),M)<Q(1,2)
    assert Q(62,81)==2-1/Q('.9')**2
    assert Q(31,81)==1-1/(2*Q('.9')**2)
    assert Q('.375')**2>Q('.14')
    assert J2(1,3)**2>101000000*M
    assert Q('.14')-Q('.101')<Q('.198')**2
    assert 2*Q('.198')/(1-Q('.198')**2)<Q('.413')<Q('.5')
    assert J2(1,2)**2>140000000*M and J2(7,16)**2>140000000*M
    assert J2(3,7)**2+J2(1,4)**2>140000000*M
    assert Q('1.5')-high(Q(7,12))>Q('.5')
    assert Q('.14')-Q('.071796')<Q('.262')**2
    v=Q('.262')
    assert (1-v)**2*Q(26,16)+v*v+Q('.071796')>1
    assert (1-v)*Q(26,16)>v
    v=Q('.285')
    assert v*v>Q('.081') and 2*v/(1-v*v)<Q('.622')
    assert Q(1,2)/(1-v)<down(1,2)/Q(M)
    assert Q(11,43)**2>Q('.0654')
    assert Q('.64644')<1-high(Q(1,8))
    assert Q('.11')<Q('.332')**2 and J2(1,3)**2>101000000*M
    assert grid[0]==0 and grid[-1]==622 and all(v<u for v,u in zip(grid,grid[1:]))
    for r in (26,27,28):
        q=Q(r,16)-1
        assert Q(1,2)<q<down(1,2)/Q(M)or high(Q(1,2))<q<Q(4,5)
def tasks28(ds):
    scalars()
    keys=(base/'tail28.tsv').read_text().splitlines()[1:]
    assert len(keys)==len(set(keys))==11
    seen=set()
    for F,P,z in redB(ds):
        key='+'.join(F)
        if key not in keys:continue
        assert key not in seen and z=='all'
        seen.add(key)
        main,*out=F;w,*lo=P
        t=main[0];r=int(main[1:])
        def start():return End(t,r,out,lo,M-w,'all')
        cap=M-sum(lo)
        assert t in 'BD'
        if r==25 or (r==26 and len(out)==1):
            assert t=='D'and ((r==25 and out in [['A2','a1'],['a3']])or r==26 and out[0]in ('a2','b2','i2'))
            yield key+'_34',start(),850000000 if r==25 else 861100000
            yield key+'_no34_regular',single(rm34(start())),cap
            yield key+'_no34_parallel',para(rm34(start())),cap
            continue
        if r==27 and out==['A1']:
            yield key+'_no34',rm34(start()),914214000
            yield key+'_first',start(),890000000
            b=start()
            shorten(b)
            yield key+'_short',b,899000000
            continue
        if r==26:
            assert out==['A1','a1'] and lo[0]>=71796000
            yield key+'_first',start(),860000000
        else:
            assert r==27 and out==['a1']
            yield key+'_first',start(),919000000
            b=start()
            for i in range(1,28):
                j=27 if t=='D' and i==26 else i
                b.normal[i-1]=max(b.normal[i-1],down(j)*715//4000)
            b.normal[3]=max(b.normal[3],646440000)
            b.V=[v for v in b.V if v[1]or v[3]>=b.H]
            b.compat.clear()
            yield key+'_long',b,934600000
            for a,u in zip(grid,grid[1:]):
                b=extraF(finite28(start(),a,u),u)
                if 500<a and u<=622:single(b)
                yield key+'_finite'+str(u),b,M-J2(a*a,1000000+a*a)**2//M
        for b,c,label in ideal29(start(),t,r,out,lo):
            yield key+'_'+label,b,c
    assert seen==set(keys)
def check28(ds,propose=None):
    path=base/'end28.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();nodes=0;counts=Counter()
    for label,b,cap in tasks28(ds):
        assert label not in seen
        seen.add(label)
        if propose:data[label]=[]
        prev=b.cells
        assert b.check(b.exception,cap,data[label],propose),label
        nodes+=b.cells-prev
        counts[label.split('_')[0]]+=1
        if propose and len(seen)%20==0:print(label,len(seen),flush=True)
    assert set(data)==seen and len(counts)==11
    if propose:path.write_text(json.dumps(data,separators=(',',':')))
    for key,val in sorted(counts.items()):print(key,val)
    print('28, last',len(counts),'forests,',len(seen),'tests,',nodes,'nodes, none open')
if __name__=='__main__':check28(table())
