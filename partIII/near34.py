from ridge import *
qdata.update({'D4':(500,[(12,12)]),'H4':(0,[]),'B3':(570,[(12,12),(18,18)])})
def cases(b,k,t,r,out,lo,budget):
    if k in ['D33+A1','D33+A2','D33+B2','D33+I2']:
        yield b,900000000,'c3'
        b=End(t,r,out,lo,budget,'all')
        b.V=[v for v in b.V if v[0]!=((2,3),) or v[1]]
        yield b,M-sum(lo),'no3'
    elif out==['a1'] and t in 'DB':
        yield b,M-32400000,'first'
        b=End(t,r,out,lo,32400000,'all')
        b.V=[v for v in b.V if 5*v[3]>=9*b.H]
        yield b,M,'finite'
        b=End(t,r,out,lo,32400000,'all')
        j=next(i for i,v in enumerate(b.V) if v[0]==((1,3),) and b.out[id(v[-1])]==6)
        L=[v for i,v in enumerate(b.V)if (i==j or b.ok(i,j))and(v[1]or v[3]>=b.H)]
        b.normal=list(map(max,b.normal,b.V[j][-2]))
        b.V=L;b.compat.clear()
        old=b.normal.copy()
        a=0
        for u in [10,12,13,14,15,16,18]:
            b.normal=old.copy()
            for i in range(2,r+1):
                z=r if t=='D' and i==r-1 else i
                b.normal[i-1]=max(old[i-1],down(z,8)*(100-u)//200)
            yield b,M-a*a*100000,'ideal'+str(u)
            a=u
    else:
        yield b,M-sum(max(60000000,v)if z=='a2'else v for z,v in zip(out,lo)),'basic'
def jobs(ds,n):
    cost={t+str(r):u for r,t,x,y in ds for t,u in [(t,y),(t.lower(),x)]}
    cost['E8']=172721240
    for F,W in residue(n,ds):
        main,*out=F
        if not out:continue
        assert int(main[1:])>=25 and main[0]in 'ABD'
        assert W==sum(cost[z]for z in F)
        yield '+'.join(F),main[0],int(main[1:]),out,[cost[z]for z in out],M-cost[main]
def near(ds,propose=None):
    path=base/'near34.json'
    data={}if propose else json.loads(path.read_text())
    for n in (35,34):
        count=rows=tot=0
        for k,t,r,out,lo,budget in jobs(ds,n):
            count+=1
            u=End(t,r,out,lo,budget,'all')
            for b,c,mode in cases(u,k,t,r,out,lo,budget):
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
        print(n,count,'forests',rows,'tests',tot,'nodes')
if __name__=='__main__':near(table())

