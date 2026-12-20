"""End of the finite forest calculation. All exterior diagrams are retained."""
from tower import *
from itertools import product
def residue(n,ds):
    # Unordered forests. At most one exceptional component, lower case.
    @lru_cache(None)
    def cheap(R,J,used):
        if not R:return 0
        opt=[M]
        for j in range(J,-1,-1):
            r,c,x,y=ds[j]
            if r>R:continue
            opt.append(y+cheap(R-r,j,used))
            if not used:opt.append(x+cheap(R-r,j,True))
        return min(opt)
    def go(R,J,used,a,p):
        if a+cheap(R,J,used)>=M:return
        if R==0:
            yield tuple(sorted(p,key=lambda s:(-int(s[1:]),s))),a
            return
        for j in range(J,-1,-1):
            r,c,x,y=ds[j]
            if r>R:continue
            if x<y and not used:yield from go(R-r,j,True,a+x,p+[c.lower()+str(r)])
            yield from go(R-r,j,used,a+y,p+[c+str(r)])
    assert all(0<=x<=y<=M for r,c,x,y in ds)
    rows=set(go(n,len(ds)-1,False,0,[]))
    for j in range(1,4):
        e=172721240 if j==1 else 281250000*j
        if n>=1+8*j:rows.update(go(n-1-8*j,len(ds)-1,True,e,['a1']+['E8']*j))
    return sorted(rows)
# q in units 1/24. Minimum cosine, scaled by 1000, and intervals.
qdata={
    'A1':(1000,[(6,6),(12,12),(15,16),(18,18),(19,24)]),
    'A2':(500,[(8,8),(16,16),(20,21)]),
    'A3':(333,[(9,9),(12,12),(18,18),(23,24)]),
    'B2':(700,[(12,12)]),
    'I2':(800,[(17,18)]),
    'A9':(100,[(10,11),(19,20),(21,22)]),
    'D9':(100,[(12,12)]),
    'E8':(0,[])
}
class End(Block):
    def __init__(self,t,r,out,lo,budget,mode):
        self.exception=any(s[0].islower()for s in out)
        ext=[s.upper()for s in out]
        vals=[qdata[u]for u in ext]
        self.only=sum(bool(v)for k,v in vals)==1
        patterns={}
        for p in product(*([None]+w for k,w in vals)):
            q=sum(a[0]for a in p if a)
            if not 0<q<24:continue
            z=min(24,sum(a[1]for a in p if a))
            if q==12 and sum(bool(a)for a in p)>1:z=13  # q=1/2 shared by two exterior components
            patterns.setdefault(q,[]).append((z,p))
        self.ranges=[(q,max(z for z,p in L))for q,L in sorted(patterns.items())]
        self.outer={}
        for u,L in patterns.items():
            for w,W in patterns.items():
                def bounds(a,b):
                    A=B=0
                    for (k,_),i,j in zip(vals,a,b):
                        if i and j:
                            A+=k*isqrt(i[0]*j[0])
                            B+=1000*(isqrt(i[1]*j[1]-1)+1)
                    return A,B
                a,b=zip(*(bounds(i,j)for z,i in L for y,j in W))
                self.outer[u,w]=min(a),max(b)
        super().__init__(t,r)
        H=self.H
        def keep(v):
            s,m,x,y,Y,f=v
            if not m and self.exception and 2*y<=H:return False
            if mode=='finite' and 10*y<23*H:return False
            if mode=='ideal' and not m and y<H:return False
            if not m:return True
            q=self.out[id(f)]
            U=sum(self.C[i][j]*self.w[i][l][0]*self.w[j][w][0]for i,l in s for j,w in s)
            W=sum(self.C[i][j]*self.w[i][l][1]*self.w[j][w][1]for i,l in s for j,w in s)
            def fits(z,p):
                if W<H and sum(bool(a)for a in p)==1:return False
                lower=0
                for a,price in zip(p,lo):
                    use=price
                    if a:
                        h=H*a[0]//24
                        if y<h:return False
                        if y>h and (x*24>H*a[1] or U+H*(q-a[0])//24>H):
                            Y0=min(J2(h,y),M-down(y,H)-1+down(h,H))
                            use=max(use,max(Y0,0)**2//M)
                    lower+=use
                return lower<budget
            if not any(fits(z,p)for z,p in patterns[q]):return False
            # A single outer node, equality at its ideal edge
            if t in 'BD' and r>=10 and s==((1,3),) and q in (6,8,12) and all(z==q and sum(bool(a)for a in p)==1 for z,p in patterns[q]):
                j=48//q-1
                Y[j]=max(Y[j],M-1-(down(q,24)+1)//2)
            return True
        self.V=list(filter(keep,self.V))
        if mode=='ideal':
            assert t in 'BD' and ext==['A1']
            for i in range(2,r+1):
                k=r if t=="D" and i==r-1 else i
                self.normal[i-1]=max(self.normal[i-1],down(k,8)*85//200)
            self.normal[7]=3*M//4
    def ok(self,i,j):
        if (i,j)in self.compat:return self.compat[i,j]
        s,b,x,y,_,f=self.V[i];t,e,l,h,_,g=self.V[j]
        w=self.w;C=self.C
        def prod(z):return sum(C[p][q]*w[p][u][z]*w[q][v][z]for p,u in s for q,v in t)
        H=self.H
        a,d=self.outer.get((self.out[id(f)],self.out[id(g)]),(0,0))
        L=isqrt(x*l)-prod(1)-(H*d+23999)//24000
        U=isqrt(y*h)+1-prod(0)-H*a//24000
        ans=U>=0 and (L<=0 or U>=H or any(2*L*Z<=a*H and 2*U*Z>=b*H for b,a in wt(1).values()))
        self.compat[i,j]=ans
        return ans
def jobs(ds,n):
    cost={t+str(r):u for r,t,x,y in ds for t,u in [(t,y),(t.lower(),x)]}
    cost['E8']=172721240
    for F,W in residue(n,ds):
        main,*out=F
        if not out:continue
        assert int(main[1:])>=27 and main[0]in 'ABD'
        assert W==sum(cost[z]for z in F)
        yield '+'.join(F),main[0],int(main[1:]),out,[cost[z]for z in out],M-cost[main]
def endcheck(ds,propose=None):
    path=base/'ridge.json'
    data={}if propose else json.loads(path.read_text())
    seen=set()
    for n in range(36,40):
        count=split=tot=0
        for k,t,r,out,lo,budget in jobs(ds,n):
            assert k not in seen
            count+=1;seen.add(k)
            extra=out==['a1'] and (t=='D' or (t=='B'and r==35))
            modes=['all']
            if extra:
                split+=1
                modes+=['finite','ideal']
            for m in modes:
                lim=budget if m=='all' else 22500000
                cap=M-sum(lo) if m=='all' else M
                if extra and m=='all':cap=M-22500000
                b=End(t,r,out,lo,lim,m)
                label=k+'_'+m
                if propose:data[label]=[]
                assert b.check(b.exception,cap,data[label],propose),(label,cap)
                tot+=b.cells
            if propose:
                print(k,'OK',flush=True)
                if count%10==0:path.write_text(json.dumps(data,separators=(',',':')))
        if propose:path.write_text(json.dumps(data,separators=(',',':')))
        print(n,'forests',count,'small isolated roots',split,'nodes',tot)
if __name__=='__main__':
    endcheck(table())

