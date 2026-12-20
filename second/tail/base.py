"""Utilities and branch ledgers for the independent tail audit."""
import sys
if not __debug__:raise ValueError('Do not run with -O')
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(1,str(HERE.parent/'forest'))
import kernel as K
from kernel import Q,M,Z,J2,down,load,build,make,patterns,BASE,Counter,defaultdict,combinations,cache,isqrt,product,json
F=Q
D=10**20
def root(a):
    assert isinstance(a,(Q,int)) and a>=0
    return Q(isqrt(a*D**2//1),D)
def high(a):
    b=root(a)
    return b if b*b==a else b+Q(1,D)
def L(s):
    assert 0<=s<=1
    return s/(1+high(1-s))**2
def table(name):
    raw=(BASE/(name+'.tsv')).read_text().splitlines()
    assert len(raw)==len(set(raw))
    return raw[1:]
def rows(previous,next_table):
    a=table(previous)
    b=table(next_table)
    left=set(b)
    assert [s for s in a if s in left]==b
    for line in a:
        if line in left:continue
        scenario,key,prices=line.split()
        F=key.split('+');p=list(map(int,prices.split(',')))
        assert len(F)==len(p) and min(p)>=0 and sum(p)<M
        yield scenario,key,F,p
def close_tree(b,flag,cap,tree,log,tree_id):
    active=[i for i,v in enumerate(b.V) if not flag or v[1] or v[3]*2>=b.H]
    initial=b.normal if flag else b.Y
    queue=[(tree,active,(),initial,'')]
    count=leaves=0
    memo={}
    def event(*args):
        log.write(json.dumps([tree_id,*args],separators=(',',':'))+'\n')
    event('root',active)
    while queue:
        t,pending,kept,Y,path=queue.pop()
        assert t and type(t)==list
        count+=1
        if t[0] is None:
            assert len(t)==3 and pending
            pivot,*tail=pending
            v=b.V[pivot]
            assert len(v[4])==len(Y)
            notok=set()
            for q in tail:
                if (pivot,q) not in memo:memo[pivot,q]=b.ok(pivot,q)
                if not memo[pivot,q]:notok.add(q)
            queue.append((t[2],tail,kept,Y,path+'0'))
            queue.append((t[1],[j for j in tail if j not in notok],kept+(pivot,),list(map(max,Y,v[4])),path+'1'))
            event('split',path,pivot,v[0],v[-1].q,v[-1].z,sorted(notok))
        else:
            leaves+=1
            T=b.P[:]
            for j in (*kept,*pending):
                for h,u in b.V[j][5].items():T[h]=min(T[h],u)
            lower=[(j,j,2*y) for j,y in enumerate(Y) if y>0]
            lower.extend((i,j,2*t0) for (i,j),t0 in zip(b.E,T,strict=True) if 2*t0>Y[i]+Y[j])
            co=Counter()
            val=0
            for j,w in t:
                assert type(j)==type(w)==int and w>=0 and 0<=j<len(lower)
                a,c,rhs=lower[j]
                co[a]+=w;co[c]+=w
                val+=4*w*M*rhs
            val-=sum(b.K[i][j]*u*v for i,u in co.items() for j,v in co.items())
            slack=val-4*cap*M*M
            assert slack>=0,(tree_id,path,cap,slack)
            event('leaf',path,slack)
    assert count==2*leaves-1
    return count

class Ledger:
    def __init__(self,name):
        self.name=name
        self.log=(HERE/(name+'.jsonl')).open('w',encoding='utf8',newline='\n')
        self.counts=Counter()
        self.events=None
    def verify(self,b,flag,cap,tree):
        if self.events is None:
            import gzip
            self.events=gzip.open(HERE/(self.name+'.jsonl.gz'),'wt',encoding='utf8',compresslevel=2)
        n=close_tree(b,flag,cap,tree,self.events,self.counts['tree'])
        assert n==b.check(flag,cap,tree)
        return n
    def put(self,kind,**obj):
        self.counts[kind]+=1
        print(json.dumps(dict(kind=kind,**obj),default=str,ensure_ascii=False,separators=(',',':')),file=self.log)
    def check(self,key,trees,specs):
        assert len(trees)==len(specs),(key,len(trees),len(specs))
        for i,(tree,(b,flag,goal,*more)) in enumerate(zip(trees,specs)):
            try:n=self.verify(b,flag,goal,tree,*more)
            except Exception:
                print('failed',self.name,key,i,b.t,b.r,flag,goal,len(b.V))
                raise
            self.counts['nodes']+=n
            self.put('tree',row=key,index=i,block=b.t+str(b.r),normal=flag,records=len(b.V),cap=goal,nodes=n)
        self.put('group' if self.name.startswith(('finite','rim')) else 'removed',row=key)
    def finish(self):
        self.log.close()
        if self.events:self.events.close()
        print(self.name,self.counts,flush=True)
def strong(b,floor=J2(1,2)):
    b.normal=[max(y,floor) for y in b.normal]
    b.flag=True
    return b
def cut(b,omit=(),rule=lambda v:True):
    b.V=[v for v in b.V if (v[0],b.q(v)) not in omit and rule(v)]
    return b
def single(i,tag=3,external=0):return (((i,tag),),external)
def spin(b):return cut(b,[single(b.r-2),single(b.r-1)])
def spec(b,cap):return (b,b.flag,cap)
def block(A,P,i=0,mode='axis',limit=None):
    if limit is None:return make(A,P,i,mode)
    b=make(A,P,i,'end')
    name,status,out=K.params24(A,i)
    b.flag=bool(status)
    y=b.normal if status else b.Y
    y[:]=map(max,y,K.directions(name,status,out,limit))
    return b
def dots(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def ray(r,i):
    assert 1<=i<=r
    a=[Q(j<i) for j in range(r)]
    if i==r-1:a[-1]=-1
    return a
def solve(r,walls,indices):
    """Equations on freely varied rays, using rational row reduction."""
    assert len(walls)==len(indices) and 0<len(indices)<=2
    dirs=[ray(r,i) for i in indices]
    rows=[[dots(ray(r,j),T) for T in dirs]+[Q(c)] for j,c in walls]
    for i in range(len(rows)):
        assert rows[i][i]
        rows[i]=[x/rows[i][i] for x in rows[i]]
        for j in range(len(rows)):
            if j!=i:rows[j]=[x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    return tuple(sum(row[-1]*v for row,v in zip(rows,U)) for U in zip(*dirs))
def weighted(cols,metric):
    z=Q(0)
    for j,(w,v) in enumerate(cols):
        assert w>0
        sq=metric(v,v)
        assert 0<sq<1
        z+=2*w*(1-high(1-sq))-w*w*sq
        for u,t in cols[:j]:z-=2*u*w*metric(v,t)
    return (z*M)//1
