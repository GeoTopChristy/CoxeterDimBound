"""Check rank 24--27 first specific component proofs using actual exteriors."""
from collections import defaultdict,Counter
from functools import lru_cache
import sys
from forestfeed import data,initial,base,choices,unit
from forestroot import read
from forestgeom import Q,M,Geometry,J,walk,probe
import ridgeaudit as ra
import start24,start25,start26,start27
if not __debug__:raise RuntimeError('Keep assertions enabled.')

# Additional external types H3,H4. This extension is local to this process.
original=ra.verify_outside
def outside(s):
    if s not in ('H3','H4'):return original(s)
    assert ra.qdata[s]==(0,[(21,22)]if s=='H3'else [])
    for x in (Q(22360679,10**7),Q(22360680,10**7)):
        c=(3+x)/8
        # principal inverse diagonals of a chain
        d=[Q(1),Q(1),1-c]
        for j in range(3,5):d.append(d[-1]-d[-2]/4)
        k=int(s[1:])
        V=[d[i]*(k-i)/2**(k-1-i)/d[k] for i in range(k)]
        if s=='H3':assert min(V[:2])>4 and 21<=V[2]*6<=22 and V[2]*12>24
        else:assert min(V)>4
    return ra.qdata[s]

def check_alt(G,b,k,target,tree,count):
    assert k in ('a9','d9') and G.n<19
    # A short pure wall on the designated 9-component forces h>=2
    # or the listed actual alternatives.
    pairs=[(9,9),(18,18),(16,36)]if k=='a9'else [(10,10)]
    H=G.H
    def omit(s,q,z,x,y):
        if not q:return y<(5 if k=='a9'else 2)*H
        if y>=2*H:return False
        for u,h in pairs:
            if not 20*x<=h*H<=20*y:continue
            if 20*q<=24*u<=20*z or 20*z>=24*(u+5):return False
        return True
    boxes=[(q,z,0<q<12)for q,z in ((0,0),(6,6),(8,8),(9,10),(10,12),(12,16),(16,20),(20,24))]
    S,m,n=probe(G,b,2,boxes,10,omit)
    start=[J(9,20) if k=='a9' and Q(G.D[i]*G.d[i],G.k)in (4,2,Q(4,3))else J(1,2)for i in G.I]
    count.update(walk(G,b,S,True,target,tree,start,{}))
    count.update(trees=1,cases=m,active=n,short=1)
def check(n):
    ra.verify_outside=lru_cache(None)(outside)
    ds,full,tag=initial()
    f={24:start24.next24,25:start25.next25,26:start26.next26,27:start27.stage27}[n]
    inp=data('start'+str(n))
    kept=read(base,'start'+str(n))
    counts=Counter()
    planned=defaultdict(list)
    for F,P,z in f(ds):
        key=z+':'+'+'.join(F)
        assert len(P)==len(F) and sum(P)<M and sum(int(s[1:])for s in F)==n
        case=inp.pop(key)
        if case is None:
            assert kept.pop(key)==P
            continue
        j,tree=case
        s=F[j].upper()
        assert F[j]!='E8' and s[0]in 'ABDEFX' and int(s[1:])>=4
        planned[s].append((list(F),P,z,j,tree))
    assert not kept and not inp
    print(n,'cases',sum(map(len,planned.values())),flush=True)
    for s in sorted(planned,key=lambda t:(-int(t[1:]),t)):
        G=Geometry(s)
        # Cache pre-exterior geometry for this diagram only. The
        # tangent refinement is a per-case operation on a fresh Y.
        def memo(G):
            ref=G.necessary
            cache={}
            def compute(facts,edges,*args):
                key=id(facts),args
                if key not in cache:cache[key]=ref(facts,edges,*args)
                v=cache[key]
                if v is None:return
                return v[0],v[1],v[2][:],v[3]
            return compute
        G.necessary=memo(G)
        for F,P,z,j,tree in planned[s]:
            T=F[j]
            out=F[:j]+F[j+1:]
            lo=P[:j]+P[j+1:]
            target=M-sum(lo)
            assert all(v==281250000 for t,v in zip(F,P)if t=='E8' and F.count('E8')>=2)
            b,normal=start26.option(F,P,z,j)
            if z=='low' and 'E8'not in F:
                assert T.isupper() and normal and ('a9'in F or 'd9'in F)
                check_alt(G,b,'a9'if 'a9'in F else 'd9',target,tree,counts)
            else:
                st=2 if any(t.islower()for t in out)else 0
                assert bool(st)==normal
                view=ra.View(G,out,lo,M-P[j],'all',counts)
                y=[J(1,4)]*G.n if st else G.base
                ra.check_tree(view,b,st,target,tree,y,counts)
        print(n,s,len(planned[s]),'cumulative',counts['trees'],flush=True)
    assert counts['leaves']+counts['splits']=={24:320462,25:134936,26:64841,27:52785}[n]
    print(n,'verified',sorted(counts.items()))
if __name__=='__main__':
    if len(sys.argv)==2:check(int(sys.argv[1]))
    else:
        from subprocess import run
        assert len(sys.argv)==1
        for n in (24,25,26,27):
            run([sys.executable,'-B','-S',__file__,str(n)],check=True)
