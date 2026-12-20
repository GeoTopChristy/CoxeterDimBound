from near30 import *
def jobs29(ds):
 for F,P,z in jobs30(ds,29):
    if z=='low':
        for label,y in [('D8',371570000),('A8',338200000)]:
            if label not in F:continue
            if 'E8'in F:
                assert F.count('E8')==1 and sum(P)-P[F.index(label)]-P[F.index('E8')]+600000000>=M, (F,sum(P))
            P=[max(u,y)if k==label else u for u,k in zip(P,F)]
        if sum(P)>=M:continue
    yield F,P,z
qdata.update({'D10':(0,[(12,12)]),'A10':(0,[(10,11),(19,20),(21,22)]),'A6':(0,[(10,11),(17,18),(20,21)]),'A7':(0,[(10,11),(18,18),(21,21),(22,23)])})
def trim(b,F):
    def good(v):
        s,m,x,y,Y,f=v
        H=b.H
        q=b.out[id(f)]
        if m and y<H and not(q>=10 or (q==6 and 4*x<=H)):return False
        if 'E8'in F:
            if m:return True
            if s in [((14,3),),((15,3),)] and b.t=='D'and b.r==16:return False
            return y>=4*H or any(x*Z*Z<=u*u*H and y*Z*Z>=l*l*H for l,u in wt(1).values())
        if q==6 and y<2*H:return False
        return m or y>=(5 if 'a9'in F else 2)*H
    b.V=list(filter(good,b.V))
def finite29(b,a,u):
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
                val=(1-high(1-t-Q(1,5))-high(Q(1,5))*Q(263,1000))/high(t)
                Y[i-1]=max(Y[i-1],val*M//1)
        return U>=0 and (L<=0 or U>=M or any(2*L*Z<=d*M and 2*U*Z>=c*M for c,d in wt(1).values()))
    b.V=list(filter(ok,V));b.compat.clear()
    return b
def ideal29(b,t,r,out,lo):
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
    for i in [r,r-4,r-3,r-2] :
        b.normal=keep.copy()
        if i:
            V=Q(7,100)
            L=Q(i,8)
            cap=1-(1-V)/4 if i==r else Q(1,2)
            val=(1+L+(1-L)*V-cap)/(2*high(L))
            b.normal[i-1]=max(b.normal[i-1],val*M//1)
            if t=='D'and i==r:b.normal[i-2]=max(b.normal[i-2],val*M//1)
        yield b,M-sum(lo),'ideal'+str(i)
def shorten(b):
    finite29(b,707,708)
    for s,m,x,y,Y,f in b.V:
        if m or s not in (((2,3),),((3,3),)):continue
        k=1+s[0][0]
        for i in range(2,6):
            t=Q((k-2)*i,min(i,k)**2)
            if 3*t>=2:continue
            val=(1-high(Q(2,3)-t)-high(Q(1,3))*Q(332,1000))/high(t)
            Y[i-1]=max(Y[i-1],val*M//1)
def cases29(t,r,out,lo,budget,b):
    def start():return End(t,r,out,lo,budget,'all')
    if t in 'BD' and ((r==26 and (out in (['A3'],['a3']) or len(out)==2 and out[1]=='a1' and out[0]in ('A2','B2','I2'))) or r==27 and len(out)==1 and out[0]in ('A2','B2','I2','a2','i2')):
        yield b,850000000 if r==26 else 885000000,'34'
        b=start()
        b.V=[v for v in b.V if v[1]or v[0]not in (((2,3),),((3,3),))]
        yield b,M-sum(lo),'no34'
    elif t in 'BD' and r==27 and out==['A1','a1']:
        yield b,889000000,'first'
        b=start()
        yield from ideal29(b,t,r,out,lo)
    elif t in 'BD' and r==28 and out==['A1']:
        yield b,890000000,'first'
        b=start()
        shorten(b)
        yield b,899000000,'short'
        b=start()
        b.V=[v for v in b.V if v[1] or v[0]not in (((2,3),),((3,3),))]
        yield b,914214000,'no34'
    elif t in 'BD' and r==28 and out==['a1']:
        yield b,931000000,'first'
        a=0
        for u in [150,200,240,270,280,285,290,300,310,320,330,350,380,410,430,450,470,490,499,501,510,514,520,534,550,570]:
            b=start()
            finite29(b,a,u)
            yield b,M-J2(a*a,1000000+a*a)**2//M,'finite'+str(u)
            a=u
        b=start()
        yield from ideal29(b,t,r,out,lo)
    else:yield b,M-sum(lo),'all'
def spin(R):
 _,C,k,_=build('D',R)
 _,E,z,_=build('E',8)
 def dot(i,j):
    if i>=R or j>=R:
        if min(i,j)<R:return Q(0)
        i-=R;j-=R
        return Q(z*E[i][j],E[i][6]*E[j][6])
    return Q((R-8)*k*C[i][j],2*C[i][R-1]*C[j][R-1])
 assert R==16
 A=[(8,),(10,22),(12,20),(13,18),(14,21)]
 def g(a,b):return sum(dot(i,j)for i in a for j in b)
 P=[Q(x,10**6)for x in (179230,90130,222404,253563,280079)]
 assert all(0<g(a,a)<1 for a in A)
 u=2*sum(w*(1-high(1-g(a,a)))for a,w in zip(A,P))
 v=sum(w*t*g(a,b)for a,w in zip(A,P)for b,t in zip(A,P))
 assert u-v>Q('.86993')
def short29():
    for kind,cap in [('D',371570000),('A',338200000)]:
        b=Low(kind,8)
        if kind=='D':
            b.V=[v for v in b.V if b.out[id(v[-1])]!=6 or v[0]not in [((6,3),),((7,3),)]]
        else:
            b.V=[v for v in b.V if v[3]>=b.H or b.out[id(v[-1])]!=6]
        yield 'pair'+kind,b,True,cap
def tasks29(ds):
    spin(16)
    assert J2(3,10)**2>=80000000*M and J2(39,100)**2>=115000000*M
    assert J2(1,3)**2>101000000*M
    assert Q('0.263')**2>Q('.069') and Q('.263')*2/(1-Q('.263')**2)<Q('.57')
    assert Q('.263')<(Q(28-16,28+16)) and Q('.8')**2*27>16
    assert Q(13,16)>(1+high(5))/4 and Q(13,16)**2<Q(3,4)
    yield from short29()
    for F,P,z in jobs29(ds):
        main,*out=F;w,*lo=P
        t=main[0];r=int(main[1:])
        assert t in 'ABD' and r>=12
        if main=='D16' and 'E8'in F:
            assert sum(P)-w-P[F.index('E8')]+869930000>=M
        lo=[max(y,80000000)if s=='i2'else y for s,y in zip(out,lo)]
        b=End(t,r,out,lo,M-w,'all')
        k='+'.join(F)+'_'+z
        if z=='low':
            assert 'E8'in F or 'a9'in F or 'd9'in F
            trim(b,F)
            yield k,b,b.exception,M-sum(lo)
        else:
            assert z=='all'
            for v,c,m in cases29(t,r,out,lo,M-w,b):
                yield k+'_'+m,v,v.exception,c
def check29(ds,propose=None):
    path=base/'near29.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();nodes=0
    for label,b,normal,cap in tasks29(ds):
        assert label not in seen
        seen.add(label)
        if propose:data[label]=[]
        prev=b.cells
        assert b.check(normal,cap,data[label],propose),(label,cap)
        nodes+=b.cells-prev
        if propose and len(seen)%20==0:print(label,len(seen),flush=True)
    if propose:path.write_text(json.dumps(data,separators=(',',':')))
    assert set(data)==seen
    print(29,len(list(jobs29(ds))),'forests',len(seen),'tests including prices',nodes,'nodes')
if __name__=='__main__':check29(table())
