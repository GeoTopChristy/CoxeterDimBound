"""Actual exterior assignments in the 36--39 ridge trees.
Checks in addition to the 22--25 component audits. Standard library only.
"""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import product
from math import isqrt
from forestgeom import Z,M,root,J,Geometry,probe,walk,angles,Q,diagram
from forestfeed import initial,data
from crosscheck import choices
from ridge import qdata,End,Block
if not __debug__:raise RuntimeError('Assertions required')
@lru_cache(None)
def verify_outside(s):
    minimum,ranges=qdata[s]
    lower,upper=Q(22360679,10**7),Q(22360680,10**7)
    assert lower**2<5<upper**2
    c5,C5=(3+lower)/8,(3+upper)/8
    if s=='I2':
        assert 0<=minimum<=800 and Q(4,5)**2<c5
        assert any(l<=6/(1-c5) and u>=6/(1-C5)for l,u in ranges)
        assert 12/(1-c5)>24
        return minimum,ranges
    if s=='A1':
        D=[Q(1)]
        assert 0<=minimum<=1000
    else:
        a,_,R,k=diagram(s if s!='E8' else 'X8')
        D=[Q(R[i][i]*x,k)for i,x in enumerate(a)]
        assert all(10**6*v*v>=minimum**2*R[i][i]*R[j][j]for i,row in enumerate(R)for j,v in enumerate(row))
    for d in D:
        for lo,hi in [(Q(1,4),)*2,(Q(1,2),)*2,(c5,C5),(Q(3,4),)*2,(Q(9009,10000)**2,Q(1))]:
            if lo*d>=1:continue
            assert any(x<=24*lo*d and y>=min(24,24*hi*d)for x,y in ranges),(s,d,lo)
    assert all(0<=minimum<=1000 and 6<=a<=b<=24 for a,b in ranges)
    return minimum,ranges

@lru_cache(None)
def assignments(out):
    vals=[verify_outside(s.upper())for s in out]
    P=defaultdict(list)
    for seq in product(*([None]+v for t,v in vals)):
        A=[(i,*c)for i,c in enumerate(seq)if c]
        low=sum(a for i,a,z in A)
        if low>=24:continue
        top=min(24,sum(z for i,a,z in A))
        P[low].append((top,A))
    # Index by lower endpoint. Repeated components keep their own index.
    outer={}
    for q,z in product(P,repeat=2):
        bot=[];top=[]
        for (_,a),(_,b)in product(P[q],P[z]):
            x=0;y=0
            for i,u,U in a:
                for j,v,V in b:
                    if i==j:
                        x+=vals[i][0]*root(Z*Z*u*v)[0]
                        y+=1000*root(Z*Z*U*V)[1]
            bot.append(x//24000)
            top.append(-(-y//24000))
        outer[q,z]=min(bot),max(top)
    return P,outer

class View:
    def __init__(self,G,out,lo,lim,mode,count):
        self.G=G
        self.patterns,self.outer=assignments(tuple(out))
        self.lo=lo
        self.lim=lim
        self.mode=mode
        self.count=count
        self.nameof={id(v):s for s,(v,edges)in G.cover.items()}
        self.boxes=[(q,z,len(A)==1)for q,L in self.patterns.items()for z,A in L]
        self.pattern=defaultdict(list)
        for q,L in self.patterns.items():
            for z,A in L:self.pattern[q,z,len(A)==1].append(A)
        self.boxes=list(self.pattern)
    def __getattr__(self,k):
        return getattr(self.G,k)
    def fits(self,A,m,u,x,y,q):
        H=self.G.H
        step=H//24
        if len(A)==1 and u<H:return False
        if not A:return True
        lower=sum(self.lo)
        for i,a,z in A:
            if y<step*a:return False
            # h-q_i=m-1+sum_{k!=i}q_k
            if x>step*z or m+step*(q-a)>H:
                if y<=step*a:return False
                v=min(J(step*a,y),M-root(M*M*y,H)[1]+root(M*M*a,24)[0])
                lower+=max(0,max(0,v)**2//M-self.lo[i])
        return lower<self.lim
    def necessary(self,facts,edges,q,z,one,status,ell):
        result=self.G.necessary(facts,edges,q,z,one,status,ell)
        if result is None:return
        x,y,Y,T=result
        H=self.G.H
        if self.mode=='finite'and 10*y<23*H:return
        if self.mode=='ideal'and q==0 and y<H:return
        if not any(self.fits(A,*facts[:2],x,y,q)for A in self.pattern[q,z,one]):
            self.count['outside_removed']+=1
            return
        s=self.nameof[id(facts)]
        if self.G.name[0]in 'BD'and self.G.n>=10 and s==((1,3),) and q==z and q in (6,8,12)and one:
            j=48//q-1
            assert self.G.D[1]==4*self.G.k and self.G.D[j]*q==96*self.G.k
            assert self.G.C[1][j]==4*self.G.k and self.G.d[j]==1
            Y[j]=max(Y[j],M-root(q*M*M,96)[1])
            self.count['tangent']+=1
        return x,y,Y,T

class CheckPairs:
    def __init__(self,b,G,used,stats):
        self.b=b
        self.G=G
        self.used=used
        self.stats=stats
    def __getattr__(self,k):return getattr(self.b,k)
    def ok(self,i,j):
        yes=self.b.ok(i,j)
        if yes or i not in self.used or j not in self.used:return yes
        s,_,x,y,_,f=self.b.V[i];t,_,l,u,_,g=self.b.V[j]
        h=self.b.H
        G=self.G
        a,b=G.outer[self.b.out[id(f)],self.b.out[id(g)]]
        # Unit of the scaled pair interval is Z*h*G.H.
        low=(isqrt(x*l)*Z-h*b)*G.H-Z*h*G.product(s,1,t)
        up=(root(y*u)[1]*Z-h*a)*G.H-Z*h*G.product(s,0,t)
        H=h*G.H
        self.stats['pairs']+=1
        if up<0:return False
        assert up<Z*H and low>0
        assert all(2*up<l*H or 2*low>u*H for l,u in angles(1).values())
        return False

def check_tree(geom,b,st,target,proof,start,stats):
    S,m,n=probe(geom,b,st,geom.boxes,6 if st==2 else 0)
    safe=CheckPairs(b,geom,S,stats)
    # The pair filter has just been replaced by the version which
    # requires certified exterior scalar products for each deletion.
    stats.update(walk(geom,safe,set(),bool(st),target,proof,start,{}))
    stats.update(trees=1,cases=m,active=n)

def audit():
    ds,_,_=initial()
    costs={t+str(r):v for r,t,u,v in ds}
    costs.update({t.lower()+str(r):u for r,t,u,v in ds if u<v})
    costs['E8']=172721240
    assert Q(1,4)/(2*Q(15,100)/(1-Q(15,100)**2))**2>Q(23,10)
    assert Q(85,100)**2*35>16
    A=data('spireA')
    T=data('ridge')
    allstats=Counter()
    seen=set()
    rows=defaultdict(list)
    for n in range(36,40):
        for F,W in choices(n,ds):
            if len(F)==1:continue
            name,*out=F
            assert F.count('E8')<=1 and name[0]in 'ABD'and int(name[1:])>=27
            assert sum(map(costs.get,F))==W<M
            rows[name].append((out,n))
    for name in sorted(set(rows)|{'A'+str(n)for n in range(36,40)}):
        G=Geometry(name)
        t,r=name[0],G.n
        if t=='A'and r>=36:
            b=Block(t,r)
            S,m,n=probe(G,b,0,[(0,0,False)])
            stats=walk(G,b,S,False,M,A[str(r)],G.base,{},ext=False)
            print('connected',name,sorted(stats.items()),flush=True)
        for out,n in rows[name]:
            k='+'.join([name]+out)
            low=any(v.islower()for v in out)
            lo=[costs[v]for v in out]
            extra=out==['a1'] and (t=='D'or t=='B'and r==35)
            for mode in (['all','ideal','finite']if extra else ['all']):
                tag=k+'_'+mode
                assert tag not in seen
                seen.add(tag)
                st=2 if low else 0
                lim=M-costs[name] if mode=='all' else 22500000
                target=M-22500000 if mode=='all' and extra else M-sum(lo)
                b=End(t,r,out,lo,lim,mode)
                assert b.exception==bool(st)
                view=View(G,out,lo,lim,mode,allstats)
                start=[J(1,4)]*r if low else G.base
                if mode=='ideal':
                    assert low and t in 'BD' and r>=35
                    for j in range(1,r):
                        p=r if t=='D'and j==r-2 else j+1
                        # For the second-root completion, l_i^2 = Cii / Ci2^2.
                        assert 8*G.D[j]*G.k==p*G.C[j][1]**2
                        start[j]=max(start[j],root(p*M*M,8)[0]*85//200)
                    start[7]=3*M//4
                check_tree(view,b,st,target,T[tag],start,allstats)
                if mode=='all':allstats[n]+=1
        print('through',name,'ridge trees',len(seen),flush=True)
    assert seen==set(T) and len(A)==4
    print('ridge per rank',[(n,allstats.pop(n))for n in range(36,40)])
    assert allstats['splits']+allstats['leaves']==39524
    print('ridge',sorted(allstats.items()))
if __name__=='__main__':audit()

