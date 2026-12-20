from ordinary25 import *
def new25():
 for row in (base/'ordinary25.tsv').read_text().splitlines()[1:]:
    z,f,p=row.split()
    yield f.split('+'),list(map(int,p.split(',')))
def icY(v):
    g=Q(1,3)
    if v>g:return js(g/v)
    if g==v:return M-root(g)-1
    return max(J2(3,7),min(js(v/g),M-root(g)-1+root(v)))
def ic(s):
 if s[0]=='H':return M
 if s=='I2':return be(s,J2(1,3))
 G,B=vectors(s)
 return min([be(s,J2(3,7))]+[power(s,tuple(map(icY,b)))for b in B])
def icTree(F,L,i,b):
 T=choose27(F,L,i)
 T.V=[v for v in T.V if 4*v[3]>=3*T.H or v[1] and (3*v[2]<=2*T.H<=3*v[3] or b and 3*v[2]<=T.H<=3*v[3])]
 Y=[J2(3,7)]*T.r if b==None else [icY(v)for v in b]
 T.normal=list(map(max,Y,T.normal))
 return T
from itertools import product
def nonideal(F,P):
 L=[max(p,333330000)if s=='X8'else p for s,p in zip(F,P)]
 if sum(L)>=M:return
 assert sum(L)-L[F.index('a2')]+95000000>=M
 assert sum(max(p,be(s,J2(59,100)))for s,p in zip(F,L))>=M
def jointbound():
 # 7 is the only label with 3/4 < beta^2 < 21/25
 def pol(x):return 8*x**3-4*x**2-4*x+1
 assert pol(Q(9,10))<0<pol(Q(905,1000)) and Q(905,1000)**2<Q(82,100)
 assert Q(82,100)/(9*Q(82,100)-6)>Q(59,100)
 assert Q(2,3)*Q(707,1000)>Q(47,100)
 assert J2(47,147)**2>95000000*M
 assert 4-Q(3)/Q(21,25)>Q(47,147)
 assert (1-high(Q(7,75)))>Q(J2(59,100)+1,M)
 for t,j,i,r in [('E7',1,2,48),('X8',1,4,48),('X8',1,5,27),('A7',3,2,27)]:
    b=nlist(None,t)[j]
    assert max(b)==1
    d=1/(3*b[i])
    if r==48:assert d==Q(1,2)
    elif t=='A7':assert d==Q(5,9)
    else:assert d==Q(4,9)
    if t!='A7':assert d/d2(t)[i]==Q(1,r)
 return {r:(1-high(Q(1,r)))**2*M//1 for r in (27,48)}
weak={'X8':1,'E7':1,'A7':3}
targets={'D8':380000000,'X8':333330000,'E7':350000000,'A7':400000000,'D5':330000000}
def sumup(F,L,R):
 can=[i for i,t in enumerate(F)if t in weak]
 for bits in product([0,1],repeat=len(can)):
    W={i for i,h in zip(can,bits)if h}
    prices=[l if i in W else max(l,targets.get(t,0)) for i,(t,l)in enumerate(zip(F,L))]
    best=sum(prices)
    for i in W:
        for j in W:
            if i==j:continue
            if F[i]in ('X8','E7')and F[j]in ('X8','E7'):r=48
            elif F[i]=='X8'and F[j]=='A7':r=27
            else:continue
            best=max(best,sum(prices)-prices[i]-prices[j]+R[r])
    assert best>=M,(F,L,bits,best)
def checkpair(propose=None):
 R=jointbound()
 src=base/'pair25.json'
 data={}if propose else json.loads(src.read_text())
 left=(base/'ordinary25.tsv').read_text().splitlines()[:1]
 seen=set();nt=nodes=direct=0
 for F,P in new25():
    f='+'.join(F)
    if 'a2'not in F or F[0]in ('B23','D23'):
        left.append('all\t'+f+'\t'+','.join(map(str,P)))
        continue
    assert f not in seen and F.count('a2')==1
    seen.add(f)
    nonideal(F,P)
    L=[max(p,ic(s))if s!='a2'else p for s,p in zip(F,P)]
    if propose:data[f]=[]
    if sum(L)>=M:
        direct+=1
        assert data[f]==[]
        continue
    n=0
    for i,t in enumerate(F):
        if t in F[:i] or t not in targets:continue
        assert all(l==L[i]for u,l in zip(F,L)if u==t)
        for j,b in enumerate(nlist(None,t)):
            if weak.get(t)==j:continue
            tree=icTree(F,L,i,b)
            if propose:data[f].append([])
            assert tree.check(True,targets[t],data[f][n],propose),(f,t,j)
            n+=1;nt+=1;nodes+=tree.cells
    assert len(data[f])==n
    sumup(F,L,R)
 dst=base/'pair25.tsv'
 if propose:
    src.write_text(json.dumps(data,separators=(',',':')))
    dst.write_text('\n'.join(left)+'\n')
 assert set(data)==seen and len(data)==17 and len(left)==83
 assert dst.read_text().splitlines()==left
 print('tangencies',R)
 print('A2 removed',len(seen),'direct',direct,'trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':checkpair()
