"""Negative controls and a separate per-edge count of the common-wall masks."""
from kernel import *
from copy import deepcopy

def controls():
    # The two children are intentionally asymmetric. Corrupt each child in turn.
    b=Block('A',3)
    x,_,tree,_=load('tower')['A3']
    assert tree[0] is None
    b.check(False,x,tree)
    reasons=[]
    def reject(label,t):
        try:b.check(False,x,t)
        except AssertionError:
            reasons.append(label)
            return
        raise AssertionError(('invalid proof accepted',label))
    reject('missing_negative',tree[:2])
    for h in (1,2):
        t=deepcopy(tree)
        t[h]=[[0,0]]
        reject(('zero_positive' if h==1 else 'zero_negative'),t)
    reject('negative_multiplier',[[0,-1]])
    reject('invalid_index',[[1000,1]])
    # Check that a local sharpening cannot contaminate another use.
    b.V[0][5].clear()
    assert Block('A',3).V[0][5]
    return reasons

def per_edge(t,r):
    g=geom(t,r)
    raw=g.supports()
    counts=Counter()
    U=6*10**18
    coeff=[]
    for a in g.a:
        def root(x):return isqrt(x*a*U*U)
        # Lower bound on 2 beta sqrt(a) with a separate precision and a
        # tighter spectral tail. True common records have all labels <=1.
        x=root(1)
        coeff.append({3:x,4:root(2),5:(x+root(5))//2,6:root(3),7:18018*x//10000})
    H=4*g.k*U*U
    for e,(i,j) in enumerate(g.E):
        pair=(i,j)
        D=[g.d[p] for p in pair]
        budget=[d*H for d in D]
        def form(p,k,l):return g.C[k][l]*g.d[p]-g.C[k][p]*g.C[l][p]
        options={}
        for k,labels in enumerate(coeff):
            allowed=[m for m,a in labels.items()
                     if all(form(p,k,k)*a*a<=B for p,B in zip(pair,budget))]
            if allowed:options[k]=allowed
        # Enumerate position sets directly. No use of proper-subset masks.
        for size in range(1,5):
            for pos in combinations(options,size):
                if size>=4 and (i not in pos or j not in pos):
                    # An edge deletion retaining 4 contacts has residual >=1.
                    # At size 4 and exact equality, the only way to attain it
                    # is 4 isolated vertices of the deleted diagram. Its maximum
                    # number of components is at most the original degree, <=3.
                    continue
                entries=[[(a,b,(1 if a==b else 2)*form(p,k,l))
                          for a,k in enumerate(pos) for b,l in enumerate(pos[:a+1])]
                         for p in pair]
                def cost(cs,w):
                    return sum(R*w[a]*w[b] for a,b,R in cs)
                base=[coeff[k][3] for k in pos]
                if any(cost(cs,base)>B for cs,B in zip(entries,budget)):continue
                for labels in product(*(options[k] for k in pos)):
                    S=tuple(zip(pos,labels))
                    weights=[coeff[k][m] for k,m in S]
                    delta=[B-cost(cs,weights) for cs,B in zip(entries,budget)]
                    if min(delta)<0 or not any(delta):continue
                    assert S in raw and raw[S][0]&(1<<e),(t,r,S,i,j)
                    counts['finer_pairs']+=1
    counts['grid_pairs']=sum(m[0].bit_count() for m in raw.values())
    assert counts['grid_pairs']>=counts['finer_pairs']
    return counts

def main():
    roll=Counter()
    log={}
    for name in sorted(load('tower')):
        t,r=name[0],int(name[1:])
        found=per_edge(t,r)
        roll.update(found)
        log[name]=dict(found)
    issues=controls()
    result={'totals':dict(roll),'rejected':issues,'diagrams':log}
    Path(__file__).with_name('controls.json').write_text(json.dumps(result,indent=2)+'\n')
    print(roll,issues,flush=True)
if __name__=='__main__':main()
