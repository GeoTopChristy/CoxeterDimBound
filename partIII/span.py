"""Simple-root dual coordinates for all the large finite diagrams."""
from hinge import *
import truss as proof
from contextlib import contextmanager
class Dual:
    def __init__(self,t,r):
        a,C,k,E=build(t,r)
        self.R=range(1,r+1);self.n=r;self.kind=t
        self.scaling=[None]+a
        self.A=[[0]*(r+1)]+[[0]+[Q(x,2*k)for x in row]for row in C]
        self.D=[v[i]for i,v in enumerate(self.A)]
        par=list(range(r-1))
        if t=='D':par[-1]=r-3
        if t=='E':par[-1]=2
        self.ch=[]
        for i in range(r):
            x={i+1:2*a[i]}
            for j,u in enumerate(par,1):
                if u==i:x[j+1]=-a[j]
                if j==i:x[u+1]=-a[j]
            assert all(sum(v*self.A[h][s]for h,v in x.items())==int(i+1==s)for s in self.R)
            self.ch.append(ff.row(x,0))
dual=lru_cache(None)(Dual)
@contextmanager
def apply():
    old_richer=proof.richer
    def augmented(b,f,chosen,Y,P):
        L=old_richer(b,f,chosen,Y,P)
        if L is None:return
        for v in chosen:
            s,m,x,y,G,g=b.V[v]
            r={i+1:-Q(b.w[i][l][0],2*10**14)for i,l in s}
            L.append(ff.row(r,-high(Q(y,b.H))))
        return L
    proof.richer=augmented
    old,old_ch=ff.lam2,ff.chamber
    ff.lam2=lambda f,i:Q(f.scaling[i])
    ff.chamber=lambda f:f.ch
    try:yield
    finally:ff.lam2,ff.chamber,proof.richer=old,old_ch,old_richer

from refine23 import update
def verify(findtree=None):
    configure()
    src=base/'span.json'
    book={}if findtree else json.loads(src.read_bytes());seen=set()
    for fn,n in [('anchor23',23),('pivot22',22)]:
        dst=base/f'span{n}.tsv'
        lines=(base/(fn+'.tsv')).read_text().splitlines()
        left=lines[:1];counts=Counter();st=[0]*4
        with apply():
            for raw,F,P in rows24(fn):
                z,name,_=raw.split()
                key=z+':'+name
                if findtree:
                    data=[]
                    for i,t in enumerate(F):
                        if not suitable(t)or t=='E8'or t in F[:i]:continue
                        b,w,c=select(F,P,z,i,0)
                        improve(b)
                        val,tree=findtree(b,w,c,dual(b.t,b.r),P[i])
                        if val<=P[i]:continue
                        data.append([i,val,tree])
                        update(F,P,i,val)
                        if sum(P)>=M:break
                    if not data:
                        left.append(raw);continue
                    book[key]=data
                else:
                    if key not in book:
                        left.append(raw);continue
                    assert book[key] and key not in seen
                    for i,val,tree in book[key]:
                        assert type(i)==type(val)==int and 0<=i<len(F)and sum(P)<M
                        b,w,c=select(F,P,z,i,0)
                        assert P[i]<val<=c
                        improve(b)
                        ok,C=solve(b,w,val,dual(b.t,b.r),tree)
                        assert ok
                        st=list(map(sum,zip(st,C)))
                        update(F,P,i,val)
                seen.add(key)
                counts.update(F[i]for i,t,T in book[key])
                if sum(P)<M:left.append(z+'\t'+name+'\t'+','.join(map(str,P)))
        if findtree:dst.write_text('\n'.join(left)+'\n')
        assert dst.read_text().splitlines()==left
        print(n,'removed',len(lines)-len(left),'remaining',len(left)-1,'trees',sum(counts.values()),counts,'nodes',st,flush=True)
    assert seen==set(book)
    if findtree:src.write_text(json.dumps(book,separators=(',',':')))
if __name__=='__main__':verify()

