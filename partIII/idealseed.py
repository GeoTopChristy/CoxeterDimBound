"""Check the initial affine multisets directly with closed coefficients."""
from collections import Counter
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required.')
base=Path(__file__).resolve().parent
def designs():
    for r in range(1,35):
        yield 'A',r,Q(r*(r+2),6*(r+1)),Q((r+2)//2,r+1)
        if r>=2:yield 'C',r,Q(r,4),Q(1,2) if r==2 else Q(0)
        if r>=3:yield 'B',r,Q(r*r,8*(r-1)),Q(9,16) if r==3 else Q(2,3) if r==4 else Q(r,4*(r-1))
        if r>=4:yield 'D',r,Q(r+2,8),Q(3,4) if r==4 else Q(1,2)
    yield 'G',2,Q(1,3),Q(1,2)
    yield 'F',4,Q(1,2),Q(1,2)
    yield 'E',6,Q(8,9),Q(0)
    yield 'E',7,Q(3,4),Q(0)
    yield 'E',8,Q(1,2),Q(1,2)
def tab(name):
    records={}
    for row in (base/(name+'.tsv')).read_text().splitlines()[1:]:
        F,*vals=row.split()
        f=tuple(sorted(F.split('+')))
        assert f not in records
        records[f]=tuple(map(Q,vals))
    return records
def check():
    types=list(designs())
    den=lcm(1000,*(a.denominator for t,r,v,p in types for a in [v,p]))
    # Sort by cost per rank, then by rank and type.
    A=sorted((v/r,r,t+str(r),int(v*den),int(p*den))for t,r,v,p in types)
    assert len(set(s for rate,k,s,v,p in A))==len(A)
    from product import model
    for t,r,v,p in types:
        assert model(t+str(r),r,v)==p,(t,r,v,p)
    print('types checked',len(A))
    def generate(m,j,F,V,P):
        if m==0:
            yield tuple(sorted(F)),Q(V,den),Q(P,den)
            return
        for i in range(j,len(A)):
            rate,r,s,v,p=A[i]
            if 1000*(V*r+m*v)>=3657*den*r:break
            if r<=m:yield from generate(m-r,i,F+(s,),V+v,P+p)
    total=[1]+[0]*34
    for _,r,*_ in A:
        for k in range(r,35):total[k]+=total[k-r]
    for n in range(22,36):
        count=Counter()
        saved=tab(('product'if n<24 else 'open')+str(n)) if n<31 else {}
        for F,V,P in generate(n-1,0,(),0,0):
            count['variance']+=1
            if 1000*(V-3)>=657*max(0,1-P):continue
            count['two']+=1
            if n<24:
                if len(F)>1:assert saved.pop(F)==(V,P)
                else:assert F[0][0]in 'BD'
                continue
            if F.count('E8')>=2 and V>=2:
                count['two E8']+=1
                continue
            assert n<31,(n,F,V)
            if 'E7'in F and V>=Q(5,2) and ('A1'not in F or F.count('E7')>=2 or V>=Q(2621,1000)):
                count['E7']+=1
                continue
            if 'E8'in F and V>=Q(2815,1000):
                count['one E8']+=1
                continue
            assert saved.pop(F)==(V,)
            count['in open table']+=1
        if n>=31:assert count['two']=={31:78,32:66,33:51,34:25,35:14}[n]
        assert not saved
        print(n,'total',total[n-1],sorted(count.items()),flush=True)
if __name__=='__main__':check()
