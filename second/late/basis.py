"""Common rows in simple-dual coordinates for the late forest reductions."""
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'forest'))
import kernel as K
from kernel import M,Z,BASE,Q,Counter,cache,combinations,product,isqrt,load,defaultdict
from functools import lru_cache
from itertools import chain
from copy import deepcopy
PREC=10**21
L=Q(523,800)
SCALES=[(Q(1,4),)*2,(Q(1,2),)*2,(L,None)]
TO={3:1,4:2,6:3,0:4}
def rank(s):return int(s[1:])
def low(x):
    assert x>=0
    return Q(isqrt(x.numerator*PREC**2//x.denominator),PREC)
def high(x):
    v=low(x);return v+(v*v!=x)*Q(1,PREC)
def price(x):
    assert 0<=x<=1
    return K.J2(x.numerator,x.denominator) if x<1 else M
def rt(x):return K.down(x.numerator,x.denominator)
def interval(a,b):
    if b<0:return False
    if a<=0 or b>=Q(9396,10000) or b>=Q(9,10) and a<=high((2+high(2))/4):return True
    return any(a<=r and b>=l for l,r in [(Q(1,2),Q(1,2)),(low(Q(1,2)),high(Q(1,2))),((1+low(5))/4,(1+high(5))/4),(low(Q(3,4)),high(Q(3,4)))])
def actual(t,b,d):
    if t<b:return price(t/b)
    if b==t:return M-1-rt(1/d)
    return min(price(b/t),M-1-rt(t)+rt(b))
@cache
def shape(s):
    s=s.upper();r=rank(s)
    if s=='I2':a=[1,3];C=[[Q(4),Q(2)],[Q(2),Q(4,3)]]
    else:
        a,c,k,_=K.build(s[0],r)
        C=[[Q(x,k)for x in row]for row in c]
    G=[[0]*r for i in range(r)]
    for i in range(r):
        G[i][i]=2*a[i]
        if i:
            j=i-1
            if s[0] in 'EXD' and i==r-1:j=r-3 if s[0]=='D' else 2
            G[i][j]=G[j][i]=-a[i]
    assert all(sum(x*y for x,y in zip(row,col))==2*(i==j) for i,row in enumerate(G)for j,col in enumerate(C))
    return a,C,G,tuple(a[i]*C[i][i]for i in range(r))
def offset(row,j):
    d,b=row;return {k+j:t for k,t in d.items()},b
def chamber(s,off=0):
    for row in shape(s)[2]:yield {i+off:t for i,t in enumerate(row)if t},0
def validate(F,rows,weights,goal=M):
    v=defaultdict(int);b=0
    assert weights
    for j,w in weights:
        assert type(j)==type(w)==int and 0<=j<len(rows)and w>0,(F,j,w,len(rows))
        terms,rhs=rows[j];b+=rhs*w
        for k,x in terms.items():v[k]+=x*w
    c=2*10**8*b
    i=0
    for s in F:
        C=shape(s)[1]
        y=[v[i+j]for j in range(len(C))]
        c-=sum(x*z*C[h][k]for h,x in enumerate(y)if x for k,z in enumerate(y)if z)
        i+=len(C)
    assert all(0<=j<i for j in v)
    gap=c*10**12//10**16-goal*1000
    assert gap>=0,(F,len(rows),goal,gap,weights)
    return gap
def output(stem):
    f=(here/(stem+'.tsv')).open('w',encoding='utf8')
    def emit(*args):print(*args,sep='\t',file=f)
    emit.close=f.close
    return emit
def records(stem):
    seen=set()
    for line in (BASE/(stem+'.tsv')).read_text().splitlines()[1:]:
        case,name,raw=line.split()
        F=name.split('+');P=list(map(int,raw.split(',')))
        assert len(F)==len(P) and sum(P)<M and (case,name)not in seen
        seen.add((case,name));yield case,name,F,P
def replace(F,P,i,u):
    assert P[i]<u<=M-sum(P)+P[i]
    old=P[i]
    for j,x in enumerate(F):
        if x==F[i]:assert P[j]==old;P[j]=u
def stage(fn,src,dst,data):
    global log
    for n in (23,22):
        if isinstance(src,dict)and n not in src:continue
        start=src[n] if isinstance(src,dict)else src+str(n)
        end=dst+str(n)
        log=output(end)
        carry=[]
        for z,key,F,P in records(start):
            if fn(z,key,F,P,data,log):log('drop',z,key)
            else:log('pass',z,key,P);carry.append((z,key,F,P))
        log.close()
        expected=list(records(end))
        assert carry==expected,(end,[r for r in carry if r not in expected][:3],[r for r in expected if r not in carry][:3])
        print(end,len(carry),flush=True)
    assert not data,list(data)
@cache
def options(s):
    # Values are four times the contact square, enumerate admissible
    # one-root extensions. A second contact requires an ordinary cycle.
    a,C,_,D=shape(s)
    out=[]
    for j,d in enumerate(D):
        for label,n in TO.items():
            cost=d*n/4
            if cost==1 or cost<=Q(3,4):
                R=tuple(cost*C[i][j]**2/(C[i][i]*C[j][j])for i in range(len(D)))
                out.append((((j,label),),cost,R))
    if s[0]=='A'and len(D)>1:
        assert all(row[0]+row[-1]==2 for row in C)
        out.append((((0,3),(len(D)-1,3)),Q(1),tuple(1/u for u in D)))
    return out
def partitions(F):
    # Candidate partitions via ordered subsets containing the least unused index
    @cache
    def valid(group):
        choices=[]
        for block in product(*(tuple(o+(a,) for o in options(F[i])for a,_ in SCALES
                   if (F[i]!='X8' or a>Q(1,4))and (F[i]!='E8'or a==Q(1,4)))for i in group)):
            h=block[0][-1]
            if sum(t[1]for t in block)!=1 or any(o[-1]!=h for o in block):continue
            if h<=Q(1,2) and sum(t[1]>h for t in block)>1:continue
            choices.append(block)
        return choices
    # Interleave choice and partition axes by the stored pre-order.
    def rec(todo):
        if not todo:yield ();return
        for length in range(min(4,len(todo))):
            for others in combinations(todo[1:],length):
                block=(todo[0],)+others
                left=tuple(i for i in todo if i not in block)
                for data in valid(block):
                    for rest in rec(left):yield (dict(zip(block,data)),)+rest
    for parts in rec(tuple(range(len(F)))):
        j=tuple(next(k for k,p in enumerate(parts)if i in p)for i in range(len(F)))
        yield tuple(parts[k][i]for i,k in enumerate(j)),j
def sharpen(b):
    # Every possible finite-ideal pair of deletion states. Compute
    # the lower Schur costs before forming their union.
    H=b.H;new=[]
    for s,m,x,y,Y,p in b.V:
        q,z=p.q,p.z;fees=K.Record(q,z)
        floor={}
        for e,w in p.items():
            ends=b.E[e]
            alt=[]
            for i in ends:
                row=b.C[i];d=row[i]
                cost=Q(q,24)
                for j,label in s:
                    weight={3:Q(1,4),4:Q(1,2),5:(3+low(5))/8,6:Q(3,4),7:Q(81,100)}[label]
                    cost+=Q(b.a[j]*(b.C[j][j]*d-row[j]**2),d*b.k)*weight
                for (j,l),(k,r) in combinations(s,2):
                    cost+=Q(2*b.w[j][l][0]*b.w[k][r][0]*(d*b.C[j][k]-row[j]*row[k]),d*H)
                ideal=M-1-K.down(b.k,b.a[i]*d)
                A={}
                if cost<=1:A[0]=max(Y[i],ideal)
                if cost<1:A[1]=max(Y[i],price(Q(x,x+H*(1-cost))))
                alt.append(A)
            pairs=[(a,c)for j,a in alt[0].items()for k,c in alt[1].items()if j+k>0]
            if pairs:
                i,j=ends
                h=max(w,min(max((a+c)//2,(M+b.K[i][j]-1)*max(a,c)//(2*M))for a,c in pairs))
                if h<b.P[e]:
                    fees[e]=h;floor[e]=dict(zip(ends,map(min,zip(*pairs))))
        if fees:
            for i in set.intersection(*(set(a)for a in floor.values())):Y[i]=max(Y[i],min(a[i]for a in floor.values()))
            new.append((s,m,x,y,Y,fees))
    b.V=new
    return b
@lru_cache(16)
def raw(F,P,i,mode):
    return K.make(list(F),list(P),i,mode,'low' if mode=='option' else 'all')
def select(F,P,i,mode='refine'):
    return deepcopy(raw(tuple(F),tuple(P),i,mode))
def filterb(b,ok):
    b.V=[v for v in b.V if ok(v[0],v[-1].q,v[-1].z,Q(v[2],b.H),Q(v[3],b.H))]
    return b
def origin(b,Y=None,T=None):
    if Y is None:Y=b.normal if b.flag else b.Y
    if T is None:
        T=b.P[:]
        for *_,p in b.V:
            for j,u in p.items():T[j]=min(T[j],u)
    D=[Q(c[i],b.k)for i,c in enumerate(b.C)]
    rows=[({i:high(1/D[i])},Q(y,M))for i,y in enumerate(Y)if y>0]
    rows+=[({i:high(1/D[i])/2,j:high(1/D[j])/2},Q(t,M)) for (i,j),t in zip(b.E,T)if Y[i]+Y[j]<2*t]
    return rows
def scalar(b,s,t,right):
    return Q(sum(b.C[i][j]*b.w[i][m][right]*b.w[j][r][right]for i,m in s for j,r in t),b.H)
