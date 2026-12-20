"""Review one-component displacements without assuming that its factor is independent."""
from orchidcheck import inner,up,lower,gram,audit_support
import grove
from grove import Q,Counter
C=Counter()
active=[]
def run():
    prev,exact=grove.testing,grove.dualtest
    def note(t,o,s,H):
        active[:]=t,o,s
        return prev(t,o,s,H)
    def inspect(K,L,W,target):
        t,o,s=active
        assert o+(Q(523,800),) in audit_support(t)
        if o[1]<1:C['partial']+=1
        C['weights']+=1
        i,d,H=inner('D9',0)
        A,T=gram(t)
        a,b=s
        for k,w in W:
            p=k+9*(len(A)+1)-len(L)
            if p<=0:continue
            C['positions']+=1
            j,l=divmod(p,len(A)+1)
            D,g,R,h=H[j]
            Y={k:2*d*v for k,v in R.items()}
            row,c=L[k]
            if l:
                if j:C['joint']+=1
                q=d*a/o[2][l-1]
                D+=q;g+=q
                assert row[l+9]>=2*up(q/T[l-1][l-1])
                h=min(h,q/(A[l-1]*T[l-1][l-1]))
            x=d if l and not b else min(abs(g),d)
            if not x:C['tangent']+=1
            Y[i]=Y.get(i,0)+D-1+x
            for k,v in Y.items():
                assert row.get(k,0)>=(up(v*v/d)if v>=0 else -lower(v*v/d))
            assert set(row)<=set(Y)|({9+l}if l else set())
            assert c<=1+D+x-2*up(x or min(d/4,h))
        return exact(K,L,W,target)
    grove.testing=note;grove.dualtest=inspect
    try:grove.verify()
    finally:grove.testing=prev;grove.dualtest=exact
    print(dict(C))
if __name__=='__main__':run()
