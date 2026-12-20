from near34 import *
from fan import high
qdata.update({'H3':(0,[(21,22)]),'A4':(250,[(9,10),(14,15),(19,20)])})
def better(ds):
 def fix(r,t,x,y):
    if t=='A' and r==2:return 60000000,86000000
    if t=='B' and r==2:return x,84110000
    if t=='D' and r==4:return 171570000,171570000
    if t=='I':return x,100000000
    return x,y
 return [(r,t,*fix(r,t,x,y)) for r,t,x,y in ds]
def newres(n,ds):
 for f,w in residue(n,ds):
    if len(f)==1:continue
    if 'X8'in f and not any(t in f for t in ['a2','A2']):
        w+=f.count('X8')*(333330000-268640000)
    if w<M:yield f,w
def jobs(ds,n):
    cost={t+str(r):u for r,t,x,y in ds for t,u in [(t,y),(t.lower(),x)]}
    cost['E8']=172721240
    for F,W in newres(n,ds):
        main,*out=F
        if not out:continue
        assert int(main[1:])>=24 and main[0]in 'ABD'
        assert W==sum(cost[z]for z in F)
        yield '+'.join(F),main[0],int(main[1:]),out,[cost[z]for z in out],M-cost[main]
def cases33(b,k,t,r,out,lo,budget):
    if out!=['a1'] or t not in 'DB':
        yield b,M-sum(lo),'all'
        return
    assert r==32

    yield b,M-36100000,'first'
    b=End(t,r,out,lo,36100000,'all')
    b.V=[v for v in b.V if 10*v[3]>=16*b.H]
    yield b,M,'finite'
    b=End(t,r,out,lo,36100000,'all')
    j=next(i for i,v in enumerate(b.V) if v[0]==((1,3),) and b.out[id(v[-1])]==6)
    L=[v for i,v in enumerate(b.V)if (i==j or b.ok(i,j))and(v[1]or v[3]>=b.H)]
    b.normal=list(map(max,b.normal,b.V[j][-2]))
    b.V=L;b.compat.clear()
    old=b.normal.copy()
    a=0
    for u in [10,12,13,14,15,16,17,18,19]:
        b.normal=old.copy()
        for i in range(2,r+1):
            z=r if t=='D' and i==r-1 else i
            b.normal[i-1]=max(old[i-1],down(z,8)*(100-u)//200)
        keep=b.normal.copy()
        for i in ([r,24] if t=='D' else [r]):
            b.normal=keep.copy()
            L=Q(i,8)
            V=Q(u,100)
            cap=Q(1,2)if i==24 else max(Q(1),high(2)-(1-V)/2)
            val=(1+L+(1-L)*V-cap)/(2*high(L))
            b.normal[i-1]=max(b.normal[i-1],val*M//1)
            if t=='D'and i==r:b.normal[i-2]=max(b.normal[i-2],val*M//1)
            yield b,M-a*a*100000,'ideal'+str(u)+'_'+str(i)
        a=u
def compact(ds,propose=None):
    path=base/'near33.json'
    data={}if propose else json.loads(path.read_text())
    for t,r,q,u,S,x in [('D',4,9,171570000,((1,3),),500000000),('X',8,8,333330000,((6,3),),333333334)]:
        b=prepare(t,r)
        def keep(v):
            if v[0]!=S or b.out[id(v[-1])]!=q:return True
            assert M*v[3]<=x*b.H
            return False
        b.V=list(filter(keep,b.V))
        if propose:data[t]=[]
        assert b.check(False,u,data[t],propose)
    assert J2(1,3)**2>100000000*M
    assert (1-Q('.19')**2)**2>16*Q('.19')**2*Q('1.6')
    ds=better(ds)
    count=rows=tot=0
    for k,t,r,out,lo,budget in jobs(ds,33):
        count+=1
        u=End(t,r,out,lo,budget,'all')
        for b,c,mode in cases33(u,k,t,r,out,lo,budget):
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
    print(33,count,'forests',rows,'tests',tot,'nodes')
if __name__=='__main__':compact(table())

