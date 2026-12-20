"""Shared walls with explicit finite or ideal status for both deletions."""
from cuff import *
from refine23 import update

def improve(z):
    for s,m,X,Y,V,g in z.V:
        C=z.C
        q=z.out[id(g)]
        bounds=[]
        for e in list(g):
            I=z.E[e];r=[]
            for i in I:
                d=C[i][i]
                lo=Q(q,24)
                for k,l in s:
                    a=Q((d*C[k][k]-C[i][k]**2)*z.a[k],d*z.k)
                    lo+=a*{3:Q(1,4),4:Q(1,2),5:(3+low(5))/8,6:Q(3,4),7:Q(81,100)}[l]
                    for j,t in s:
                        if j<k:lo+=Q(2*z.w[j][t][0]*z.w[k][l][0]*(d*C[k][j]-C[i][k]*C[i][j]),d*z.H)
                r.append(lo)
            if max(r)>1 or min(r)>=1:
                del g[e];continue
            t=[]; direction=[]
            for mask in (1,2,3):
                if any(mask>>k&1 and R>=1 for k,R in enumerate(r)):continue
                h=[max(V[i],js(Q(X,X+(1-R)*z.H)) if mask>>k&1 else M-1-down(z.k,z.a[i]*C[i][i])) for k,(i,R) in enumerate(zip(I,r))]
                direction.append(h)
                t.append(max(sum(h)//2,(M-1+z.K[I[0]][I[1]])*max(h)//(2*M)))
            g[e]=max(g[e],min(t))
            if g[e]<z.P[e]:
                bounds.append(dict(zip(I,map(min,zip(*direction)))))
            else:del g[e]
        if bounds:
            for i in set.intersection(*(set(B)for B in bounds)):
                V[i]=max(V[i],min(B[i]for B in bounds))
    z.V=[v for v in z.V if v[-1]]
    z.compat.clear()
    return z

def verify(finder=None,fast=None):
    configure()
    path=base/'hinge.json'
    data={}if fast else json.loads(path.read_bytes())
    used=set()
    for N in (23,22):
        src=base/f'knot{N}.tsv'
        dst=base/f'hinge{N}.tsv'
        left=src.read_text().splitlines()[:1]
        tally=Counter();trees=nodes=0
        for raw,F,P in rows24('knot'+str(N)):
            z,name,_=raw.split()
            key=z+':'+name
            if not fast and key not in data:
                left.append(raw);continue
            if fast:
                D=[]
                for i,t in enumerate(F):
                    if not suitable(t)or t=='E8'or t in F[:i]:continue
                    b,w,c=select(F,P,z,i,0)
                    improve(b)
                    val,num=finder(b,w,c,3200)
                    if val<=P[i]:continue
                    tree=[]
                    assert b.check(w,val,tree,fast)
                    D.append([i,val,tree])
                    update(F,P,i,val)
                    if sum(P)>=M:break
                if not D:
                    left.append(raw);continue
                data[key]=D
            else:
                assert data[key]
                for i,val,tree in data[key]:
                    assert sum(P)<M and type(val)==type(i)==int and 0<=i<len(F)
                    b,w,c=select(F,P,z,i,0)
                    improve(b)
                    assert b.check(w,val,tree)
                    update(F,P,i,val)
                    nodes+=b.cells
            assert key not in used
            used.add(key)
            trees+=len(data[key])
            if sum(P)>=M:tally[z]+=1
            else:left.append(z+'\t'+name+'\t'+','.join(map(str,P)))
        if fast:dst.write_text('\n'.join(left)+'\n')
        assert left==dst.read_text().splitlines()
        print(N,tally,'total removed',sum(tally.values()),'remaining',len(left)-1,'trees',trees,'nodes',nodes,flush=True)
    assert set(data)==used
    if fast:path.write_text(json.dumps(data,separators=(',',':')))
if __name__=='__main__':verify()

