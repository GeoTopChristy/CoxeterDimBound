from near31 import *
def newds(ds):
 return [(r,t,71796000 if t=='A'and r==2 else x,128600000 if r==3 and t=='A' else y)for r,t,x,y in extra32(ds)]

better30={'B3':17157,'H4':22500,'B5':22876,'A5':23185,'B6':28790,'D6':28986,'E6':26712,'B7':37057,'D7':36257,'B8':42705,'B9':47121,'B10':55172,'B11':58788,'B12':58788,'B13':58788,'B14':66427,'B15':68916,'B16':70600}
def set30(ds):
 return [(r,t,max(x,better30.get(t+str(r),0)*10000 if x==y else 0),max(y,better30.get(t+str(r),0)*10000))for r,t,x,y in newds(ds)]
def res30(ds,n):
 for f,w in res31(ds,n):
    if any(s[0].islower()for s in f):
        w+=f.count('D12')*(524330000-427070000)
    if w<M:yield f,w

class Low(Block):
 ranges=[(6,6),(8,8),(9,10),(10,12),(12,16),(16,20),(20,24)]
 def __init__(self,t,r):
    super().__init__('E'if t=='X'else t,r)
    H=self.H
    def keep(v):
        s,m,x,y,Y,f=v
        q=self.out[id(f)]
        if t=='X' and s==((6,3),) and q==6:return False
        if y>=H:return True
        if q in (0,8,9):return False
        if q==6 and x*4>H:return False
        return True
    self.V=list(filter(keep,self.V))

low30={'A5':24158,'A2':13469,'A3':15152,'B2':11835,'A4':18327,'B5':28790,'D5':32668,'B6':37157,'E6':35726,'B7':42705,'E7':33333,'X8':33333,'B9':52015,'D9':44771,'D10':52015,'A11':45639,'D11':56151,'D12':58788,'B13':61911,'D13':60711,'D14':59034,'D15':62068,'D17':67462,'D19':71591,'D21':75159}
def getcost(ds):
 return {t+str(r):u for r,t,x,y in ds for t,u in [(t,y),(t.lower(),x)]}|{'E8':172721240}
def jobs30(ds,n):
 ds=set30(ds)
 cost=getcost(ds)
 for F,W in res30(ds,n):
    P=[cost[t]for t in F]
    if 'X8' in F and not 'a2'in F:
        P=[333330000 if t=='X8'else y for t,y in zip(F,P)]
    if any(s[0].islower()for s in F):P=[524330000 if t=='D12'else v for t,v in zip(F,P)]
    if F.count('E8')>=2:P=[281250000 if t=='E8'else x for t,x in zip(F,P)]
    assert W==sum(P)
    if any(t[0].islower()for t in F):P=[max(y,151520000)if t=='A3'else y for t,y in zip(F,P)]
    if sum(P)>=M:continue
    if any(t in F for t in ['E8','a9','d9']):
        if any(t in F for t in ['a9','d9']):
            C=[max(x,306580000)if t in ('a9','d9')else x for t,x in zip(F,P)]
            if sum(C)<M:yield F,C,'ordinary'
        P=[max(x,low30.get(t,0)*10000)for t,x in zip(F,P)]
        if sum(P)<M:yield F,P,'low'
    else:yield F,P,'all'
def finite30(b,a,u):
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
                val=(1-high(1-t-Q(1,5))-high(Q(1,5))/4)/high(t)
                Y[i-1]=max(Y[i-1],val*M//1)
        return U>=0 and (L<=0 or U>=M or any(2*L*Z<=d*M and 2*U*Z>=c*M for c,d in wt(1).values()))
    b.V=list(filter(ok,V));b.compat.clear()
    return b
def ideal30(b,t,r,out,lo):
    j=next(i for i,v in enumerate(b.V) if v[0]==((1,3),) and b.out[id(v[-1])]==6)
    L=[v for i,v in enumerate(b.V)if (i==j or b.ok(i,j))and(v[1]or v[3]>=b.H)]
    b.normal=list(map(max,b.normal,b.V[j][-2]))
    b.V=L;b.compat.clear()
    old=b.normal.copy()
    for i in range(2,r+1):
        z=r if t=='D' and i==r-1 else i
        b.normal[i-1]=max(old[i-1],down(z,8)*93//200)
    b.normal[7]=max(b.normal[7],750000000)
    keep=b.normal.copy()
    for i in [r,r-4,r-3,r-2] if r==29 else [0]:
        b.normal=keep.copy()
        if i:
            V=Q(7,100)
            L=Q(i,8)
            cap=1-(1-V)/4 if i==r else Q(1,2)
            val=(1+L+(1-L)*V-cap)/(2*high(L))
            b.normal[i-1]=max(b.normal[i-1],val*M//1)
            if t=='D'and i==r:b.normal[i-2]=max(b.normal[i-2],val*M//1)
        yield b,M-sum(lo),'ideal'+str(i)
def cases30(b,k,t,r,out,lo,budget):
    if k in ('D28+A1+a1','B28+A1+a1'):
        yield b,897300000,'standard'
        b=End(t,r,out,lo,budget,'all')
        yield from ideal30(b,t,r,out,lo)
        return
    if k in ('B29+A1','D29+A1'):
        yield b,900000000,'c3'
        b=End(t,r,out,lo,budget,'all')
        b.V=[v for v in b.V if v[0]!=((2,3),) or v[1]]
        yield b,M-85786000,'no3'
        return
    if out!=['a1'] or t not in 'DB':
        yield b,M-sum(lo),'all'
        return
    assert r==29
    yield b,M-62500000,'first'
    top=0
    for u in [150,200,240,270,280,285,290,300,310,320,330,350,380,410,430,450,470,490,499,501,510,534]:
        a,top=top,u
        b=End(t,r,out,lo,62500000,'all')
        finite30(b,a,u)
        yield b,M-J2(a*a,1000000+a*a)**2//M,'finite'+str(u)
    b=End(t,r,out,lo,62500000,'all')
    yield from ideal30(b,t,r,out,lo)
def low_a2_cases():
    # Under HIGH30 section 2, a short mixed cutoff on this A2 can
    # have m=1,h=1/4. The one-label-6 case makes the opposite ray
    # ideal. Its pairing with the exterior scale 1/2 forces s>=1.
    # Only the complementary case uses two uniform direction bounds.
    d2=Q(4,3)
    k=Q(1,2)
    assert d2*Q(3,4)==1 and d2*Q(3,4)*k**2==Q(1,4)
    assert 2*d2*(1+k)/4==1 and Q(1,4)*d2==Q(1,3)
    cost=low30['A2']*10000
    assert M//4>=cost and 4*J2(1,3)**2>=3*cost*M
def small30():
    low_a2_cases()
    # prices are in billionths
    for name,v in better30.items():
        if name=='H4':
            assert J2(3,5)**2>=v*10000*M
            continue
        b=Block(name[0],int(name[1:]))
        yield 'better'+name,b,name=='B5',v*10000
    b=Block('D',12)
    b.V=[z for z in b.V if z[1]or 2*z[3]>b.H]
    yield 'outD12',b,True,524330000
    for t in 'AD':
        b=Block(t,9)
        b.V=[z for z in b.V if z[1]or 8*z[3]>b.H]
        yield 'nosmall'+t+'9',b,False,306580000
    assert J2(1,3)>=317837240
    assert 3*J2(1,3)**2>=2*151520000*M
    assert 2*J2(1,3)**2>=118350000*(M+down(1,2)+1)
    for s,c in low30.items():
        if s in ('A3','B2'):continue
        b=Low(s[0],int(s[1:]))
        # For A2 the tree applies only after the direct ideal case above.
        if s in ('A2','A4','A5'):
            b.normal=[max(y,317837240)for y in b.normal]
        yield 'low'+s,b,True,c*10000
def tasks30(ds):
    yield from small30()
    for F,P,z in jobs30(ds,30):
        k='+'.join(F)
        main,*out=F;w,*lo=P
        t=main[0];r=int(main[1:])
        assert r>=12 and t in 'ABD'
        b=End(t,r,out,lo,M-w,'all')
        if z=='low':
            assert any(s[0].islower()for s in out)
            b.V=[v for v in b.V if v[3]>=b.H or (v[1] and (b.out[id(v[-1])]>=10 or b.out[id(v[-1])]==6 and 4*v[2]<=b.H))]
        for v,c,mode in cases30(b,k,t,r,out,lo,M-w):
            yield k+'_'+z+'_'+mode,v,v.exception,c
def check30(ds,propose=None):
    path=base/'near30.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();nodes=0
    for label,b,normal,cap in tasks30(ds):
        assert label not in seen
        seen.add(label)
        if propose:data[label]=[]
        prev=b.cells
        assert b.check(normal,cap,data[label],propose),(label,cap)
        nodes+=b.cells-prev
        if propose and len(seen)%15==0:print(label,len(seen),flush=True)
    if propose:path.write_text(json.dumps(data,separators=(',',':')))
    assert set(data)==seen
    print(30,len(list(jobs30(ds,30))),'forests',len(seen),'tests including prices',nodes,'nodes')
if __name__=='__main__':check30(table())
