from near32 import *
def res31(ds,n=31):
 for f,w in residue(n,ds):
    if len(f)==1:continue
    if 'X8'in f and 'a2' not in f:w+=f.count('X8')*(333330000-268640000)
    if w<M:yield f,w
qdata.update({'A5':(0,[(10,10),(16,16),(18,18),(20,20)]),'D8':(0,[(12,12)]),'E7':(0,[(18,18)]),'D5':(0,[(12,12),(15,15)])})
def jobs31(ds):
 ds=extra32(ds)
 cost={t+str(r):u for r,t,x,y in ds for t,u in [(t,y),(t.lower(),x)]}
 cost['E8']=172721240
 for F,W in res31(ds):
    main,*out=F
    assert 'X8' not in F
    assert int(main[1:])>=12 and main[0]in 'ABD',F
    assert W==sum(cost[z]for z in F)
    yield '+'.join(F),main[0],int(main[1:]),out,[cost[z]for z in out],M-cost[main]
def cases31(b,k,t,r,out,lo,budget):
    if k in ('D29+A1+a1','B29+A1+a1'):
        yield b,M-85786000,'standard'
        b=End(t,r,out,lo,budget,'all')
        yield b,M-83200000,'first2'
        b=End(t,r,out,lo,budget,'all')
        j=next(i for i,v in enumerate(b.V) if v[0]==((1,3),) and b.out[id(v[-1])]==6)
        L=[v for i,v in enumerate(b.V)if (i==j or b.ok(i,j))and(v[1]or v[3]>=b.H)]
        b.normal=list(map(max,b.normal,b.V[j][-2]))
        b.V=L;b.compat.clear()
        old=b.normal.copy()
        a=0
        for u in (7,9,11):
            b.normal=old.copy()
            for i in range(2,r+1):
                z=r if t=='D' and i==r-1 else i
                b.normal[i-1]=max(b.normal[i-1],down(z,8)*(100-u)//200)
            yield b,M-71796000-a*a*100000,'parallel'+str(u)
            a=u
        return
    if k in ('B30+A1','D30+A1'):
        yield b,M-85786000,'single'
        return
    if out!=['a1'] or t not in 'DB':
        yield b,M-sum(max(128600000,y)if z=='A3'else y for z,y in zip(out,lo)),'all'
        return
    assert r==30
    yield b,M-50200000,'first'
    b=End(t,r,out,lo,50200000,'all')
    b.V=[v for v in b.V if 10*v[3]>=11*b.H]
    yield b,M-8100000,'finite2'
    b=End(t,r,out,lo,50200000,'all')
    b.V=[v for v in b.V if v[3]>=7*b.H]
    yield b,M,'finite1'
    b=End(t,r,out,lo,50200000,'all')
    j=next(i for i,v in enumerate(b.V) if v[0]==((1,3),) and b.out[id(v[-1])]==6)
    L=[v for i,v in enumerate(b.V)if (i==j or b.ok(i,j))and(v[1]or v[3]>=b.H)]
    b.normal=list(map(max,b.normal,b.V[j][-2]))
    b.V=L;b.compat.clear()
    old=b.normal.copy()
    a=0
    for u in [10,12,13,14,15,16,17,18,19,20,21,22,23]:
        b.normal=old.copy()
        for i in range(2,r+1):
            z=r if t=='D' and i==r-1 else i
            b.normal[i-1]=max(old[i-1],down(z,8)*(100-u)//200)
        keep=b.normal.copy()
        for i in [r,26,27,28]:
            b.normal=keep.copy()
            L=Q(i,8)
            V=Q(u,100)
            cap=1-(1-V)/4 if i==r else Q(1,2)
            val=(1+L+(1-L)*V-cap)/(2*high(L))
            b.normal[i-1]=max(b.normal[i-1],val*M//1)
            if t=='D'and i==r:b.normal[i-2]=max(b.normal[i-2],val*M//1)
            yield b,M-a*a*100000,'ideal'+str(u)+'_'+str(i)
        a=u
def check31(ds,propose=None):
    from fan import verify
    b=Block('A',31)
    assert b.check(False,M,json.loads((base/'single31.json').read_text()),ext=False)
    print(31,'connected A',b.cells)
    for t in 'BD':
        verify(t,31)
        assert (base/('fan'+t+'31.tsv')).read_text().splitlines()==['group\twalls']
    path=base/'near31.json'
    data={}if propose else json.loads(path.read_text())
    assert (1-high(Q(1,2)))**2*3/2>Q('.1286')
    assert Q('.0832')-Q('.071796')<Q('.11')**2
    for u,c in [(Q('.0502'),Q('1.1')),(Q('.09')**2,7)]:
        assert (1-u)**2>16*u*c
    assert 3<4*Q(7,8)**2<4*Q('.9')**2
    assert Q('.77')**2*30>16
    count=rows=tot=0
    for k,t,r,out,lo,budget in jobs31(ds):
        count+=1
        u=End(t,r,out,lo,budget,'all')
        for b,c,mode in cases31(u,k,t,r,out,lo,budget):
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
    print(31,count,'forests',rows,'tests',tot,'nodes')
if __name__=='__main__':check31(table())

