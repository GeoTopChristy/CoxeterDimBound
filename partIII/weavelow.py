"""Conditional replacements in disjoint components."""
from tinylow import *
from link24 import cross,drops,gone
from functools import lru_cache
def choose(t):
 if t in ('X8','E7','D8','F4'):return drops(t)
 if t=='B4':return [(((3,3),),6)]
 if t=='D4':return [(((1,3),),6)]
 if t in ('D9','B5','D5','B6','D6','B7','D7'):return [(((2,3),),0)]
 if t in ('d9','d10','d11','D10','D11','D12','D14','D15','D16','D17','D18','D19','D20','D21'):return drops(t)
 return []
@lru_cache(None)
def spec(t):
 if t=='A1':return Q(1,4),True,(Q(1,4),)
 if t=='I2':return Q(1,4),True,(Q(1,3),)
 opts=choose(t)if t!='E8'else [(((6,3),),6)]
 ret=None
 for S,q in opts:
    assert len(S)==1 and S[0][1]==3
    k=S[0][0];u=t.upper()
    r=int(t[1:]);m=d2(u)[k]/4;h=m+Q(q,24)-1
    assert h>0
    if q:assert q==6 and m==1
    if t in ('F4','E7','E8','D4'):
        a,C,z,_=build(t[0],r)
        assert all(C[k][j]**2*a[k]*a[j]>=4*z*z for j in range(r))
    distances=sorted(set(cross(u,k,j,h)for j in range(r)))
    entry=h,bool(q),tuple(d for d in distances if d<1)
    assert ret is None or ret==entry
    ret=entry
 return ret
@lru_cache(None)
def boundset(T):
 if len(T)==1:return max([0]+[pr(t)for t in spec(T[0])[2]])
 if len(T)==2:
    (a,f,_),(b,g,_)=[spec(t)for t in T]
    p=a*b
    # Two mixed walls may use the same exterior root.
    if not(f and g) and (p<Q(1,4)or Q(1,4)<p<Q(1,2)or Q(1,2)<p<(3+low(5))/8 or (3+high(5))/8<p<Q(3,4)or Q(3,4)<p<Q(81,100)):return M
 d=max((sum(x)for x in product(*(spec(t)[2]for t in T))if sum(x)<1),default=Q(0))
 v=pr(d)if d else 0
 if T==('D8','D8'):
    a,c=Q(2,3),Q(1,4)
    assert cross('D8',7,2,Q(1,4))==a and cross('D8',7,7,Q(1,4))==c
    w,C,z,e=build('D',8)
    assert Q(w[7]*w[2]*C[7][2]**2,z*z)/4==Q(9,4)
    v=max(v,2*(1-high(1-a-c))**2*M//(a+3*c))
 return v
def grouped(F,P,selected):
 # Maximal total lower bound over disjoint groups of size <=3.
 @lru_cache(None)
 def best(J):
    if not J:return 0
    i=J[0]
    u=best(J[1:])+max(P[i],boundset((F[i],)))
    for size in (1,2):
        for A in combinations(J[1:],size):
            u=max(u,best(tuple(j for j in J[1:]if j not in A))+boundset(tuple(sorted(F[j]for j in (i,)+A))))
    return u
 if any(F[i]in ('E8','E7','F4','D4','A1','I2')for i in selected):
    if 'a1'not in F or set(F)&{'H3','H4'}:return M
 if any(spec(F[i])[1]for i in selected)and set(F)&{'H3','H4'}:return M
 return best(selected)+sum(p for i,p in enumerate(P)if i not in selected)
def fixed(F,P):
 W={}
 if 'a1'in F and not ('A1'in F and sum(P)+267000000-max(P[j]for j,s in enumerate(F)if s.lower()=='a1')<M):
    for s in ['A1','I2']:
        if s in F:W[s]=Y if s=='A1'else Z0
 return W
def testcases(F,P,W):
 active=[i for i,t in enumerate(F)if t in W]
 for bits in product((0,1),repeat=len(active)):
    S=tuple(i for i,t in enumerate(F)if t=='E8'or i in active and bits[active.index(i)])
    # Special diagrams are bounded individually on this pass only when single.
    assert F.count('E8')<=1
    U=[max(v,W[t])if t in W and i not in S else v for i,(t,v)in enumerate(zip(F,P))]
    if sum(U)<M and grouped(F,U,S)<M:return False
 return True
def work(n,fast=None,finder=None):
 configure()
 path=base/f'weave{n}.json';dst=base/f'weave{n}.tsv'
 book={}if fast else json.loads(path.read_text())
 top=(base/f'tiny{n}.tsv').read_text().splitlines()
 left=top[:1]
 used=set();cnt=Counter();nodes=nt=0
 for raw,F,P in rows24('tiny'+str(n)):
    z,f,_=raw.split();key=z+':'+f
    if not fast and key not in book or F.count('E8')>1:
        left.append(raw);continue
    B={}if fast else book[key]
    W=fixed(F,P)
    for i,t in enumerate(F):
        if t in F[:i]or not choose(t)or not fast and t not in B:continue
        assert all(v==P[i]for u,v in zip(F,P)if u==t)
        b,flag,cap=select(F,P,z,i,0)
        if t=='X8':gone(b,[(((6,3),),6)])
        gone(b,choose(t))
        if fast:
            w,m=finder(b,flag,cap,1200)
            if w<=P[i]:continue
            tree=[]
            assert b.check(flag,w,tree,fast)
            B[t]=[w,tree]
        else:
            w,tree=B[t]
            assert P[i]<w<=cap and b.check(flag,w,tree)
            nt+=1;nodes+=b.cells
        W[t]=w
    assert set(B)|set(fixed(F,P))==set(W)
    if fast:
        if not testcases(F,P,W):left.append(raw);continue
        for t in list(B):
            w=W.pop(t)
            if testcases(F,P,W):del B[t]
            else:W[t]=w
        book[key]=B
    assert testcases(F,P,W)
    cnt.update(B.keys())
    used.add(key)
 if fast:
    path.write_text(json.dumps(book,separators=(',',':')))
    dst.write_text('\n'.join(left)+'\n')
 assert set(book)==used and len(left)+len(book)==len(top)
 assert dst.read_text().splitlines()==left
 print(n,len(book),'removed',cnt,'trees',nt,'nodes',nodes,'remaining',len(left)-1,flush=True)
if __name__=='__main__':
 for n in (23,22):work(n)

