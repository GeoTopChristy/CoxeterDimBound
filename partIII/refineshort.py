"""Separate audit of the short-wall route inside the second pass for 22 and 23."""
from startaudit import *
import refine23 as r
def audit(n):
    C=Counter()
    book=data('refine'+str(n))
    input0=(base/('first'+str(n)+'.tsv')).read_text().splitlines()[1:]
    retained=(base/('refine'+str(n)+'.tsv')).read_text().splitlines()[1:]
    planned=defaultdict(list)
    actual=[]
    for line in input0:
        z,s,p=line.split()
        F=s.split('+');P=list(map(int,p.split(',')))
        key=z+':'+s
        assert sum(int(t[1:])for t in F)==n
        for i,k,v,h in book.pop(key):
            assert sum(P)<M and type(v)==int and k in (0,1)
            if k:
                t=F[i]
                assert z=='low'and t.isupper() and ('a9'in F or 'd9'in F)
                planned[t].append((F,P[:],z,i,v,h))
            else:C['deferred trees']+=1
            r.update(F,P,i,v)
        if sum(P)>=M:continue
        if 'a1'in F and r.rootcase(z,F,P):continue
        actual.append(z+'\t'+s+'\t'+','.join(map(str,P)))
    assert not book and actual==retained
    for s in sorted(planned):
        G=Geometry(s)
        for F,P,z,i,v,h in planned[s]:
            b,flag,target=r.select(F,P,z,i,1)
            assert flag and v<=target
            check_alt(G,b,'a9' if 'a9'in F else 'd9',v,h,C)
    assert C['trees']=={22:410,23:295}[n]
    print(n,'short-wall pass only',sorted(C.items()),'input',len(input0),'conditional output',len(actual),flush=True)
if __name__=='__main__':
    for n in [23,22]:audit(n)

