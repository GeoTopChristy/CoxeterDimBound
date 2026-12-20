"""Reconstruct the simultaneous moves and verify 22--25 together bounds."""
from forestfeed import data,base,vectors,SPEC
from forestroot import read,ceilroot,Z,jm,floorroot
from forestgeom import Q,M,diagram
from functools import lru_cache
from itertools import product
from collections import Counter
if not __debug__:raise RuntimeError('Keep assertions enabled.')
@lru_cache(None)
def D(s):
    if s=='A1':return [Q(1)]
    if s=='I2':return [Q(4)]*2
    a,_,C,k=diagram('X8'if s=='E8'else s)
    return [Q(v*C[i][i],k)for i,v in enumerate(a)]
@lru_cache(None)
def options(s):
    if not s:return [None]
    spans=[(Q(1,4),)*2,(Q(1,2),)*2]
    if s in ('X8','A16','I2','F4','D8','B8'):
        spans.append((Q(1),Q(1)))
        for i in range(13,32):spans.append((Q(i,20),Q(i+1,20)))
        spans.append((Q(8,5),None))
    else:spans.append((Q(13,20),None))
    cases=set()
    B=vectors(s)[1]
    for b in B:
        for L,H in spans:
            if s=='X8' and L==Q(1,4):
                assert len(B)==1 and max(b)==1
                continue
            cases.add((tuple(b),L,H))
    return sorted(cases)
@lru_cache(None)
def gram(s):
    return [[ceilroot(a)for a in row]for row in vectors(s)[0]]
def up(x):return -(-x.numerator*Z//x.denominator)
def dn(x):return x.numerator*Z//x.denominator
def coord(b,L,H):
    # Strict inequalities at a missing endpoint are used only when
    # b=1 and L or H is 1. The point gamma^2=1 gets its own test.
    v=jm(min(Q(1,2),L/b))
    if H is not None:
        if H<b or H==b==1 and L<1:v=max(v,jm(L/b))
        if b<L or b==L==1 and H>1:
            v=max(v,min(jm(b/H),M*(Z-ceilroot(H)+floorroot(b))//Z))
    return v*(Z//M)

def moved(n,s,choice):
    # Return exactly one row for a fixed move. For a variable move,
    # the chord to the starting point is always allowed. A further
    # estimate at actual endpoints uses the full range of the gap.
    blocks=[]
    for j in range(n):
        blocks.append([None]+[(1+8*j+i,t,t,t/D('E8')[i])for i,t in enumerate(SPEC)])
    if s:
        b,L,H=choice
        offset=1+8*n
        for i,v in enumerate(b):
            yield {offset+i:Z},coord(v,L,H)
        blocks.append([None]+[(offset+i,L/v,None if H is None else H/v,None if H is None else H/(v*D(s)[i]))for i,v in enumerate(b)])
    for ids in product(*blocks):
        A=[item for item in ids if item is not None]
        if not A:continue
        a=sum(t for _,t,_,_ in A)
        if s and ids[-1]and L!=H:
            yield dict([(0,up(a/2))]+[(i,ceilroot(t))for i,t,u,z in A]),dn(a/2)
            if H is None or a>=2:continue
        b=sum(t for _,_,t,_ in A)
        coeff={i:ceilroot(t)for i,l,t,z in A}
        lower=[]
        if a<1:lower.append(Z-ceilroot(1-a))
        if a<=1<=b:
            height=min([Z//2]+[ceilroot(z)for i,l,t,z in A])
            lower.append(Z-height)
        if b>1:
            coeff[0]=up((b-1+min(b-1,1))/2)
            if a<=2:
                v=min(b-1,max(a-1,Q(1,4)))
                lower.append(dn(1+v)-ceilroot(v))
            if b>=2:lower.append(dn(max(a/2,Q(1))))
        yield coeff,min(lower)

def energy(n,s,h,choice,cert):
    # Weight h/2 on all shared blocks, 1 on the last block.
    # All coefficients scaled by Z, all multipliers by R.
    R=10**8
    a=Counter()
    for k,v in cert:
        assert type(k)==type(v)==int and k>=0 and v>=0
        a[k]+=v
    assert a
    B=Counter()
    g=0
    for k,(line,rhs) in enumerate(moved(n,s,choice)):
        if k not in a:continue
        w=a.pop(k)
        for i,t in line.items():
            assert t>=0
            B[i]+=w*t
        g+=2*w*rhs
        if not a:break
    assert not a
    offset=0; quad=0
    for t,d in [('A1',h)]+[('E8',h)]*n+([(s,2)]if s else []):
        K=gram(t)
        v=[B[i+offset]for i in range(len(K))]
        quad+=sum((2//d)*K[i][j]*a*b for i,a in enumerate(v)if a for j,b in enumerate(v)if b)
        offset+=len(v)
    assert max(B)<offset
    return (g*R*Z*Z-quad)*M//(R**2*Z**3)
def pairx(data):
    import together25 as t
    from forestgeom import Geometry,probe,walk,J
    F=['E8','X8','X8','a1']; P=[172721240,333330000,333330000,0]
    G=Geometry('X8')
    b=t.choose27(F,P,1)
    b.V=[v for v in b.V if v[3]>=b.H and (v[1]or v[0]!=((0,3),))]
    assert all(v>=4*G.k for v in G.D)
    boxes=[(i,j,i>0)for i,j in [(0,0),(6,6),(12,12),(15,16),(18,18),(19,24)]]
    def omit(s,q,z,x,y):
        if y<G.H:return True
        if not q and s==((0,3),):
            assert G.D[0]==8*G.k
            assert Q(4*G.D[7]*G.k,G.C[0][7]**2)==Q(16,25)
            assert SPEC[5]+Q(16,25)==Q(73,75) and J(73,75)**2+333330000*M>M*M
            return True
        return False
    S,m,n=probe(G,b,2,boxes,6,omit)
    c=walk(G,b,S,True,M//2,data['X8-tree'],[J(1,4)]*8,{})
    print('X8 longer alternative',sorted(c.items()))
def audit(N):
    pre=read(base,('refine'if N<24 else 'reduce')+str(N))
    post=read(base,'together'+str(N))
    tree=data('together'+str(N))
    labels=tree['cases']
    caps={}
    stats=Counter()
    for tag,proof in tree.items():
        if tag in ('cases','X8-tree'):continue
        n,s,h,*extra=tag.split('/')
        if s=='None':s=None
        n,h=int(n),int(h)
        assert n in (1,2,3) and h in (1,2)
        cases=options(s)
        if extra:
            assert tag=='1/X8/1/short' and N==25
            cases=[x for x in cases if x[1]<1]
        assert len(proof)==len(cases)>0
        stats['assignments']+=len(cases)
        caps[tag]=min(energy(n,s,h,c,a)for c,a in zip(cases,proof))
    if N==25:
        assert caps['1/X8/1/short']>=M//2 and caps['3/None/2']>=M
        pairx(tree)
        print('rank 25 short X8 and three specials',caps['1/X8/1/short'],caps['3/None/2'])
    diffs=[]
    for key,P in pre.items():
        z,F=key.split(':')
        F=F.split('+')
        n=F.count('E8')
        if key in post:
            assert post[key]==P and n<=1
            continue
        assert z=='low'and n and F[-1]=='a1'and F.count('a1')==1 and P[-1]==0
        assert len(F)==len(P) and sum(int(s[1:])for s in F)==N
        label=labels[key if N==25 else key[4:]]
        stats['removed'+str(n)]+=1
        if label=='pair':
            assert N==25 and F==['E8','X8','X8','a1'] and P==[172721240,333330000,333330000,0]
            continue
        others=[(s,y)for s,y in zip(F,P) if s not in ('a1','E8')]or [(None,0)]
        assert sum(label)==2 and all(type(h)==int and h in (0,1,2)for h in label)
        cost=sum(caps[f'{n}/{s}/{h}']if h else p for h,(s,p)in zip(label,others,strict=True))
        assert cost>=M,(key,cost)
        diffs.append(cost-M)
    assert post.keys()<=pre.keys()
    print('rank',N,sorted(stats.items()),'least surplus outside pair',min(diffs),flush=True)
if __name__=='__main__':
    for N in (25,24,23,22):audit(N)

