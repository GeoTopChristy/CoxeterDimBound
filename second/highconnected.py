"""Higher-rank connected auxiliary certificates."""
from core import *
sys.path.insert(0,str(here/'connected'))
from frame import Frame,prove,cert,same
from frame import X,Lin,iv
X.extend(Lin({i:iv(1)}) for i in range(len(X),41))
from sections import Section
def high(v):
    z=cert('spire'+v.id)
    order=z['order']
    assert len(set(order))==len(order) and set(order)==v.label.keys()
    for k,d in v.cuts.items():
        v.choices[k]=[]
        v.basic[k]=v.basic[k][:1+sum(len(H[1])for H in d.values())]
    pending=[([],order,z['proof'])]
    leaves=0
    while pending:
        force,live,h=pending.pop()
        if h[0]==None:
            assert len(h)==3
            s,*rest=live
            pending.append((force+[s],[a for a in rest if a in v.ok[s]],h[1]))
            pending.append((force,rest,h[2]))
        else:
            rows,g=v.constraints(force,live,False)
            assert not g
            if v.id=='D34'and not live:
                for s in force:
                    for w in force+[None]:rows.extend(v.second(s,w))
            gap=prove(v,rows,h)
            assert gap>=0,(v.id,force,live,gap)
            v.report('leaf',v.id,force,live,gap)
            leaves+=1
    print(v.id,leaves)
def run(n,t):
    with (here/'connected'/f'{t}{n}.tsv').open('w')as f:
        v=Frame(t,n,lambda *a:print(*a,file=f,sep='\t'))
        if n>33:high(v)
        else:
            keep=v.initial()
            if n>=30:assert not keep
            if n<=29:follow(v,keep)
from frame import sqrt
def follow(v,keep):
    n=v.n
    s=Section(v,1)
    d=n-1
    extra=[[sqrt(3)-R(3,4)*s.a-s.V(d)],[1-s.V(d-2)],[1-s.V(d-3)]]
    for k in reversed(s.leaves) if v.D else [None]:
        extra.append([1-s.V(d-4),sqrt(2)-s.V(d-3)-s.a/2]+([1-s.V(k)]if k else []))
    prefix=v.id+'_'
    def relevant(name):return {k[len(prefix):]:p for k,p in cert(name).items()if k.startswith(prefix)}
    left=[];book=relevant('far')
    def test(tag,k,R,P):
        assert R
        for i,(L,p)in enumerate(zip(R,P,strict=True)):
            gap=prove(v,L,p)
            assert gap>=0,(v.id,k,tag,i,gap)
            v.report('proof',v.id,tag,k,i,gap,len(L))
    for g,k in keep:
        if g!='c3':left.append((g,k));continue
        p=book.pop(k)
        if p is None:left.append((g,k));continue
        B=v.batch(k.split('+'))
        for w,q in zip(extra,p,strict=True):test('far',k,[r+w for r in B],q)
    assert not book
    same('far'+v.id,(k for g,k in left if g=='c3'))
    if n>=28:assert not left;return
    if n==27:
        book={k[1:]:p for k,p in cert('bridge27').items()if k.startswith(v.t)}
        if v.D:extra[2].append(sqrt(R(2,3))-s.a/6-s.V(d-3))
        for g,k in left:
            assert g=='c3' and '11'in k
            test('bridge',k,[r+e+s.twelfth()for r in v.batch(k.split('+'))for e in extra],book.pop(k))
    else:
        book=relevant('middle26')
        for g,k in left:
            W=k.split('+')
            a=Section(v,int(g[1])-2)
            if g=='c3' and '1.15'in W:
                assert not v.D
                terms=extra[:3]+[extra[3]+q for q in a.step(16,2)]
            else:terms=a.middle(W)
            B=v.batch(W)
            test('middle',k,[r+e for e in terms for r in B],book.pop(k))
    assert not book
def chains():
    from forest.kernel import Block
    C=read('spireA34')|read('spireA')|read('summitA')
    for i in range(24,40):
        b=Block('A',i)
        t=b.check(False,M,C.pop(str(i))if i>=32 else read('single'+str(i)),ext=False)
        print('chain',i,t)
    assert not C
if __name__=='__main__':
    if 'chains' in sys.argv:chains()
    for n in sys.argv[1:]:
        if n!='chains':
            for t in 'BD':run(int(n),t)
