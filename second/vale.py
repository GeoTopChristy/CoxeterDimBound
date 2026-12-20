"""Optional six-case reduction also bypassed by the crag certificate."""
from highconnected import *
def verify():
    book=cert('vale')
    base=(data/'flint22.tsv').read_text().splitlines()
    tail=(data/'vale22.tsv').read_text().splitlines()
    used=(data/'unit22.tsv').read_text().splitlines()
    kept=base[:1]
    V={}
    total=0
    with (here/'connected'/'vale.tsv').open('w') as f:
        for s in base[1:]:
            t,g,k=s.split()
            W=k.split('+')
            assert g=='c3'and {'3','11'}<=set(W)
            if '1.15'not in W:
                kept.append(s);continue
            assert s in used
            if t not in V:V[t]=Frame(t,22,lambda *a:None)
            v=V[t]
            section=Section(v,1)
            P=book.pop(t+':'+k)
            for L in v.batch(W):
                for j in range(4,9):
                    m=R(20-j,2)
                    b=section.V(21)
                    a=section.a
                    if v.D:row=1-(2-5*m/4)*a-(m/2)*b-section.V(j)
                    else:row=1-(1-m)*a-2*b-section.V(j)-(m/2-2)*section.V(20)
                    gap=prove(v,L+[row],P.pop(0))
                    assert gap>=0
                    total+=1
                    print(s,j,gap,file=f,sep='\t')
            assert not P
    assert not book and total==40 and kept==tail
    print('vale',total)
if __name__=='__main__':verify()
