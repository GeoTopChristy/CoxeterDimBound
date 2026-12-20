"""End spheres of the c3 family and the two forced moves at rank 27."""
from fantree import *
def batch(E,F):
    assert all(E.f.compatible(a,b)for a,b in combinations(F,2))
    R,p=assemble(E,F,[])
    R+=E.combine(F)
    R+=E.strong(F)
    return [R+[x for group in case for x in group]for case in product(*p)]
def lin(t,n,terms,b):
    # Each entry contributes w times the scale a or V_j.
    # Constant entry is in units of 1/sqrt(2).
    N=n-1
    c=Counter()
    for w,j in terms:
        if not w:continue
        if j=='a':
            c[0]+=w;c[1]-=w*Q(1,2)
        elif j==0:
            c[0]+=2*w;c[1]+=w
        else:
            if j in ('-','+'):k=N
            else:k=j
            assert 2<=k<=N
            # V_j=V_O + 2 x dot W_j + |W_j|^2 a
            c[0]+=w*(2+Q(k,2))
            c[1]+=w*(2-Q(k,4))
            if j=='-':c[n-1]-=w
            elif j=='+':c[n]-=w
            elif t=='D' and j==N:
                c[n-1]-=w*Q(1,2);c[n]-=w*Q(1,2)
            else:c[j+1]-=w
    return line({j:-x for j,x in c.items()if j},c[0]*reciproot(2)-b)
def extra(t,n,sharp=False):
    N=n-1
    assert n in (24,26,27,28,29)
    x=Q(N,16)-1
    assert x>0 and x!=Q(1,2)and x*x!=Q(1,2)and x<Q(4,5)
    assert 6*Z-2*sq(5).l<Q(7,4)*Z
    def point(i,c=0,b=1):return lin(t,n,[(1,i),(c,'a')],b)
    yield [point(N,Q(3,4),sq(3))]
    yield [point(N-2)]
    W=[point(N-3)]
    if t=='D'and sharp:
        assert n==27
        assert Q(100,81)<Q(5,4)<Q(4,3)
        assert Q(4,3)*Z<6*Z-2*sq(5).h<6*Z-2*sq(5).l<Q(5,3)*Z
        W.append(point(N-3,Q(1,6),sq(Q(2,3))))
    yield W
    W=[point(N-4),point(N-3,Q(1,2),sq(2))]
    if t=='B':yield W
    else:
        for j in ['-','+']:yield W+[point(j)]
def joint(t):
    # At the first cusp N=26. Invert at W12 and use h=2
    # on the right (convexity from h=0 to the actual h).
    N=26
    def position(i):return [int(j<i)for j in range(N)]
    A=position(12)
    X=position(10)
    Y=position(26)
    B=[2]+[0]*(N-1)
    P=position(14)
    def distance(x,y):return Q(sum((a-b)**2 for a,b in zip(x,y)),2)
    assert distance(A,X)==distance(A,P)==1 and (distance(B,P)-5)/4==Q(1,2)
    L=distance(A,Y);m=distance(A,position(0))
    assert L==7 and m==6 and dot(A,mix(Y,A,1))==0
    # From V' <= 4-2 V_A, divide by two only after substituting h.
    for w in (0,1):
        h=2
        arr=[(2-h*L-w*m,'a'),(h,N),(w,0),(2-h-w+Q(h*h,2)*L+Q(w*w,2)*m,12)]
        yield lin(t,27,[(c*Q(1,2),j)for c,j in arr],2)
def run():
    first=json.loads((base/'far.json').read_bytes())
    end=json.loads((base/'bridge27.json').read_bytes())
    total=Counter()
    for n in (29,28,27,26,24):
        for t in 'BD':
            title=t+str(n)
            table=(base/('fan'+title+'.tsv')).read_text().splitlines()[1:]
            assert n<27 or all(x.startswith('c3\t')for x in table)
            keys=[v.split()[1]for v in table if v.startswith('c3\t')]
            remain=[k for k in keys if first[title+'_'+k]is None]
            assert remain==(base/('far'+title+'.tsv')).read_text().splitlines()[1:]
            if n>=28:assert not remain
            margins=[];last=[]
            if len(remain)<len(keys) or n==27:
                E=Frame(t,n)
                idx={fan.name(s):s for s in E.f.W}
            for key in keys:
                name=title+'_'+key
                proof=first.pop(name)
                if proof is None and n!=27:continue
                F=[idx[x]for x in key.split('+')]
                assert ((3,3),)in F
                G=batch(E,F);assert G
                if proof is None:
                    assert ((11,3),)in F and ((1,3),(15,3))in E.f.W and ((1,3),(15,3))not in F
                    lines=[R+X+list(joint(t))for R in G for X in extra(t,n,True)]
                    for R,p in zip(lines,end.pop(t+key),strict=True):last.append(verify_bound(E,R,p))
                else:
                    for X,part in zip(extra(t,n),proof,strict=True):
                        for R,p in zip(G,part,strict=True):margins.append(verify_bound(E,R+X,p))
            total.update(c3=len(keys),first=len(margins),second=len(last))
            print(title,'c3',len(keys),'first tests',len(margins),'kept',len(remain),'second tests',len(last),
                  'least x1e12',min(margins+last,default=None),flush=True)
            for fn in [fan.moves,fan.getwall]:fn.cache_clear()
    assert not first and not end
    print('total',sorted(total.items()))
if __name__=='__main__':run()
