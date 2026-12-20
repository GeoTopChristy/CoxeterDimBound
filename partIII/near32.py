from near33 import *
qdata.update({'X8':(0,[]),'B4':(0,[(12,12)]),'B5':(0,[(12,12)]),'F4':(0,[])})
def extra32(ds):
 return [(r,t,x,95000000 if r==2 and t=='A' else 100000000 if t=='B' and r==2 else y)for r,t,x,y in better(ds)]
def jobs32(ds):
 ds=extra32(ds)
 cost={t+str(r):u for r,t,x,y in ds for t,u in [(t,y),(t.lower(),x)]}
 cost['E8']=172721240
 for F,W in newres(32,ds):
    main,*out=F
    assert 'X8' not in F
    assert int(main[1:])>=13 and main[0]in 'ABD',F
    assert W==sum(cost[z]for z in F)
    yield '+'.join(F),main[0],int(main[1:]),out,[cost[z]for z in out],M-cost[main]
def cases32(b,k,t,r,out,lo,budget):
    if k in ('D30+A1+a1','B30+A1+a1'):
        yield b,M-85786000,'standard'
        b=End(t,r,out,lo,budget,'all')
        yield b,M-82000000,'first2'
        b=End(t,r,out,lo,budget,'all')
        j=next(i for i,v in enumerate(b.V) if v[0]==((1,3),) and b.out[id(v[-1])]==6)
        L=[v for i,v in enumerate(b.V)if (i==j or b.ok(i,j))and(v[1]or v[3]>=b.H)]
        b.normal=list(map(max,b.normal,b.V[j][-2]))
        b.V=L;b.compat.clear()
        for i in range(2,r+1):
            z=r if t=='D' and i==r-1 else i
            b.normal[i-1]=max(b.normal[i-1],down(z,8)*89//200)
        yield b,M-71796000,'parallel'
        return
    if k=='D31+A1':
        yield b,900000000,'c3'
        b=End(t,r,out,lo,budget,'all')
        b.V=[v for v in b.V if v[0]!=((2,3),) or v[1]]
        yield b,M-85786000,'no3'
        return
    if out!=['a1'] or t not in 'DB':
        yield b,M-sum(lo),'all'
        return
    assert r==31
    yield b,M-44100000,'first'
    b=End(t,r,out,lo,44100000,'all')
    b.V=[v for v in b.V if 10*v[3]>=12*b.H]
    yield b,M,'finite'
    b=End(t,r,out,lo,44100000,'all')
    j=next(i for i,v in enumerate(b.V) if v[0]==((1,3),) and b.out[id(v[-1])]==6)
    L=[v for i,v in enumerate(b.V)if (i==j or b.ok(i,j))and(v[1]or v[3]>=b.H)]
    b.normal=list(map(max,b.normal,b.V[j][-2]))
    b.V=L;b.compat.clear()
    old=b.normal.copy()
    a=0
    for u in [10,12,13,14,15,16,17,18,19,20,21]:
        b.normal=old.copy()
        for i in range(2,r+1):
            z=r if t=='D' and i==r-1 else i
            b.normal[i-1]=max(old[i-1],down(z,8)*(100-u)//200)
        keep=b.normal.copy()
        for i in [r,27,28,29]:
            b.normal=keep.copy()
            L=Q(i,8)
            V=Q(u,100)
            cap=1-(1-V)/4 if i==r else Q(1,2)
            val=(1+L+(1-L)*V-cap)/(2*high(L))
            b.normal[i-1]=max(b.normal[i-1],val*M//1)
            if t=='D'and i==r:b.normal[i-2]=max(b.normal[i-2],val*M//1)
            yield b,M-a*a*100000,'ideal'+str(u)+'_'+str(i)
        a=u
def finish(ds,propose=None):
    path=base/'near32.json'
    data={}if propose else json.loads(path.read_text())
    if propose:data['A2']=[]
    assert Block('A',2).check(True,95000000,data['A2'],propose)
    assert J2(1,3)**2>100000000*M
    assert (1-Q('.21')**2)**2>16*Q('.21')**2*Q('1.2')
    assert (1-high(Q(1,2)))**2>Q('.085786')
    assert Q(15,16)**2>(2+high(2))/4 and Q(15,16)**2<Q('.939')**2
    count=rows=tot=0
    for k,t,r,out,lo,budget in jobs32(ds):
        count+=1
        u=End(t,r,out,lo,budget,'all')
        for b,c,mode in cases32(u,k,t,r,out,lo,budget):
            label=k+'_'+mode
            if propose:data[label]=[]
            before=b.cells
            assert b.check(b.exception,c,data[label],propose),(label,c)
            tot+=b.cells-before
            rows+=1
        if propose:
            print(k,'OK',flush=True)
            if count%10==0:path.write_text(json.dumps(data,separators=(',',':')))
    if propose:path.write_text(json.dumps(data,separators=(',',':')))
    print(32,count,'forests',rows,'tests',tot,'nodes')
if __name__=='__main__':finish(table())

