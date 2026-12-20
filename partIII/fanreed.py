"""The complete D3, B4 and D4 tests, including prior wall choices."""
from fanlast import *
import reedcheck as rr,flintcheck as fl
def prior(v,S):
    if v.r==3:
        assert '5'in S and '1/6'in S
        assert '+'.join(S) in (base/('fifth'+v.t+'22.tsv')).read_text().splitlines()[1:]
        for B,_ in v.c45(S):yield True,B
        return
    assert {'4','10','1/p'}<=set(S)
    P=v.initial(S)
    yield False,P+[v.move(8,2,2)]
    P+=v.ball(10)
    if v.t=='D':yield False,P+[v.move(12,Q(42,5),4,k=13)]
    B=P+[v.move(12,2,4),v.move(12,2,1,j=6)]
    yield False,B+[v.slope(12,2)]
    for j in range(4,9):yield False,B+[v.move(12,2,0,j=j)]
    P+=v.ball(14)+[v.move(12,1,1,j=6)]
    for j in range(4,9):yield True,P+[v.move(12,1,0,j=j)]
def reed(v,S):
    def side(h,k,j):
        return [v.move(16,h,1,j=6,k=k),v.move(16,h,4,k=k),v.move(16,h,0,j=j,k=k)]
    def g2(j,r,u,T):
        d=Q(1)if r==1 else Q(4,3)
        L=Q(16-j,2)
        A=v.V(16)
        g=2*v.alpha
        for y,m,x in [(v.V(17),Q(1,2),2),(v.V(j),L,1),(v.V(16,r),d,u)]:
            g=g+x*(y-A-m*v.alpha)+Q(x*x,2)*m*A
        return v.le(g+T/2*A,2*sq(T)if T else 1)
    for active,P in prior(v,S):
        if not active:yield P;continue
        if v.r==2 or v.t=='B'or {'21/6','22/6'}&set(S):
            for j in range(4,9):yield P+side(2,17,j)
            continue
        for h,k in [(2,19),(4,17)]:
            for j in range(4,9):yield P+side(h,k,j)
        for j in range(4,9):
            A=P+side(2,17,j)
            if j<=5:yield A;continue
            yield A+[g2(j,1,Q(9,5),Q())]
            yield A+[g2(5,2,Q(1),Q(1,6))]
def flint(v,S):
    if '1/p'not in S:
        assert S==['4','10']and v.t=='D'
        for j,u,w,limit in [(6,Q(2),0,1),(2,Q(1207,500),4,4)]:
            x=(1-u)*v.V(j,0)+u*v.V(j,1)+(u*u-u+w)*v.alpha
            yield [v.le(x,limit)]
        return
    for active,P in prior(v,S):
        if not active:yield P;continue
        for j in range(4,9):
            for k,h in [(17,Q(1707,500)),(20,2)]:yield P+[v.move(16,h,0,j=j,k=k)]
            for key in ([20]if v.t=='B'else ['-','+']):
                m=Q(20-j,2)
                A=v.V(key)
                X=2*v.alpha+v.V(j)-A-m*v.alpha+m/2*A
                yield P+[v.le(X,1)]
        if v.t=='B':
            A=v.V(18,0)
            B=v.alpha+2*v.V(19,0)-A
            for j in [4,5,6,7,8,2,3]:
                m=Q(18-j,2)
                D=v.V(j,0)-A-m*v.alpha
                if j>=4:
                    yield P+[v.le(2*m*A-B)]
                    yield P+[v.le(B+2*D+2*m*A,2)]
                else:
                    # The right first displacement has h=2 on the original rank-eight block.
                    yield P+[v.move(12,2,0,j=4,k=13),v.le(B+D+m/2*A,1)]
def run():
    rr.geometry()
    for t in 'BD':fl.projections(t)
    for tag in (False,True):fl.remote(tag)
    fl.branchB()
    for prev,dst,make,number,total in [('shale22','reed',reed,17,411),('reed22','flint',flint,12,468)]:
        book=read(dst);C=[];left=[]
        for t in 'BD':
            E=Frame(t,22)
            idx={fan.name(s):s for s in E.f.W}
            assert '1/p'in idx
            for row in table(prev):
                ty,z,k=row.split()
                if ty!=t:continue
                S=k.split('+')
                pick=z=='c4'if make is flint else z=='c5'or z=='c4' and '1/p'in S and ('21/7'in S or '22/7'in S)
                if not pick:left.append(row);continue
                v=Four(t,22)if z=='c4'else Slice(t,22,3)
                G=batch(E,[idx[s]for s in S])
                R=list(make(v,S))
                assert R and G
                for (g,L),w in zip(product(G,R),book.pop(t+':'+k),strict=True):
                    C.append(verify_bound(E,g+L,w))
            for fn in [fan.moves,fan.getwall]:fn.cache_clear()
        assert left==table(dst+'22')and len(left)==number and not book and len(C)==total
        print(dst,len(left),len(C),min(C),flush=True)
if __name__=='__main__':run()
