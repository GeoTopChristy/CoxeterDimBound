"""Check every price update and independent leaf cover for refine{22,23}."""
from mid24review import *
import refine23 as r
def memoized(G):
    ref=G.necessary
    cache={}
    def compute(facts,edges,*args):
        key=id(facts),args
        if key not in cache:cache[key]=ref(facts,edges,*args)
        v=cache[key]
        if v is None:return
        return v[0],v[1],v[2][:],v[3]
    G.necessary=compute
    return G
def exterior(F,P,i):
    out=F[:i]+F[i+1:]
    lo=P[:i]+P[i+1:]
    assert F[i]!='E8' and len([t for t in F if t.islower()])<=1
    assert all(x==281250000 for t,x in zip(F,P,strict=True)if t=='E8' and F.count('E8')>=2)
    s,st,actual=a.params24(F,i)
    assert s==F[i].upper() and actual==tuple(sorted(t.upper()for t in out))
    U=next((t for t in out if t.islower()),None)
    assert st==(2 if U else int(F[i]in a.priced))
    ell=0
    if U:
        k=int(U[1:])
        ell=12*k//(k+1) if U.startswith('a')else 12
    return s,st,actual,out,lo,ell
def inspect(G,F,P,i,b,flag,v,h,C):
    s,st,actual,out,lo,ell=exterior(F,P,i)
    cap=M-sum(lo)
    assert bool(st)==flag and v<=cap and G.name==s
    view=ra.View(G,out,lo,M-P[i],'all',C)
    Y=list(map(max,sat(s,st,actual,cap),G.base))
    if st:Y=[max(y,J(1,4))for y in Y]
    S,m,n=probe(view,b,st,view.boxes,ell)
    safe=ra.CheckPairs(b,view,S,C)
    C.update(walk(view,safe,set(),bool(st),v,h,Y,{}))
    C.update(trees=1,cases=m,active=n)
def audit(n):
    r.configure()
    _,full,tag=initial()
    assert a.priced<=tag and all(full[s][0]<full[s][1]for s in a.priced)
    C=Counter();book=data('refine'+str(n))
    planned=defaultdict(list);kept=[]
    for z,F,P,line in lines('first'+str(n)):
        assert sum(int(t[1:])for t in F)==n
        for i,k,v,h in book.pop(z+':'+'+'.join(F)):
            assert sum(P)<M and type(v)==int and k in (0,1)
            planned[F[i].upper()].append((F,P[:],z,i,k,v,h))
            r.update(F,P,i,v)
        if sum(P)>=M or 'a1'in F and r.rootcase(z,F,P):continue
        kept.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
    assert not book and kept==tab('refine'+str(n))
    for s in sorted(planned,key=lambda s:(-int(s[1:]),s)):
        G=memoized(Geometry(s))
        for F,P,z,i,k,v,h in planned[s]:
            try:
                b,flag,cap=r.select(F,P,z,i,k)
                assert v<=cap
                if k:
                    assert z=='low' and flag and F[i].isupper() and ('a9'in F or 'd9'in F)
                    check_alt(G,b,'a9' if 'a9'in F else 'd9',v,h,C)
                else:inspect(G,F,P,i,b,flag,v,h,C)
            except Exception:
                print(n,F,P,i,k,v,file=sys.stderr,flush=True)
                raise
        a.single24.cache_clear()
        sat.cache_clear()
        print(n,s,len(planned[s]),'cumulative',C['trees'],flush=True)
    assert len(kept)=={22:2410,23:1126}[n] and C['short']=={22:410,23:295}[n]
    print(n,'retained',len(kept))
    total(C,*{23:(2220,99182),22:(4713,153419)}[n])
if __name__=='__main__':audit(23)
