"""Multiple actual ideal endpoints: forced completions and discrete scale choices."""
from cross import *
def scale(F,A,K,Y,L,label):
    n=len(F)
    ids=set()
    forced=set()
    if label=='idealA1' or label.startswith('pureA2_') or label=='idealA2':forced.add((0,0))
    # An idealA2 source or a pureA2 source is the first A2 component, not necessarily the first block.
    if label=='idealA2' or label.startswith('pureA2_'):forced={(F.index(T2),0)}
    for k in K:
        for i,(y,I,H)in A[k][3].items():
            ids.update((i,j)for j in I)
    ids|=forced
    if not ids:return False
    def D(p):
        i,j=p
        return graph(F[i])[0][j][j]
    def C(p,q):
        i,j=p;u,v=q
        return graph(F[i])[0][j][v] if i==u else Q(0)
    large=set()
    for p in ids:
        i,j=p
        full={(l,m)for l,T in enumerate(F)for m in range(T[0])}
        full.remove(p)
        for k in K:
            _,a,h,data,_,_=A[k]
            b=sum(C(p,(l,u))for l,t in enumerate(a)for u in t)/4
            if not spectral(b,h*D(p)/4):large.add(p)
            if h*D(p)/4!=b*b:continue
            r=2*b/D(p)
            V={}
            for l,T in enumerate(F):
                for m,row in enumerate(graph(T)[0]):
                    z=sum(row[u]for u in a[l])/2-r*C(p,(l,m))
                    assert z>=0
                    if z:V[l,m]=z
            full.difference_update(V)
            delta=min([Q(1)]+list(V.values()))
            if r<delta:forced.add(p)
        if not full and p not in forced:large.add(p)
    if large&forced:return True
    if label=='ordinary':
        large.update(p for p in ids if D(p)<2)
    if large&forced:return True
    def good(small):
        for p,q in combinations(small,2):
            if not spectral(C(p,q)/4,D(p)*D(q)/16):return False
        Z=[list(row) for row in Y]
        for p in ids:
            i,j=p
            z=M-rt(1/((1 if p in small else 4)*D(p)))-1
            for q in small-{p}:
                t=rt(C(p,q)**2/(D(p)*D(q)))
                z=max(z,M-((rt(D(q)/4)+1)*(M-t)+M-1)//M)
            Z[i][j]=max(Z[i][j],z)
        Z=tuple(map(tuple,Z))
        if sum(dual(S,y,tuple(l))for S,y,l in zip(F,Z,L))>=M:return False
        return not fused(F,A,K,Z,L,rows2(F,A,K))
    unknown=sorted(ids-forced-large)
    if len(unknown)>9:return False
    for r in range(len(unknown)+1):
        for S in combinations(unknown,r):
            if good(forced|set(S)):return False
    return True

def checked(F,label):
    if label=='idealA1':
        for j in range(1,len(F)):
            S=F[j]
            if j>1 and F[j-1]==S:continue
            C=graph(S)[0]
            for a,m in supports(S):
                if m!=1 or any((sum(row[i]for i in a)/2).denominator!=1 for row in C):continue
                if critical(S,a,Q(1,4),Q(1,4)):continue
                b=[()]*len(F);b[j]=a;b[0]=(0,)
                obj,k=addwall(F,tuple(b),j,Q(1,4),Q(1,4))
                def end(F,A,K,Y,L,label):
                    if scale(F,A,K,Y,L,label):return True
                    if S==U:return fused(F,A,K,Y,L,rows2(F,A,K))
                    return tryextra(F,A,K,Y,L,label)
                if not obj.close(label,preset=k,leaf=end):return False
        return True
    obj=System(F);obj.info()
    def end(F,A,K,Y,L,label):
        if scale(F,A,K,Y,L,label):return True
        if len(F)==2 and F[0]==U and F[1][1]=='D' and F[1][0]>=9 and label in ['ordinary','isolated']:
            return leaf(F,A,K,Y,L,label)
        return tryextra(F,A,K,Y,L,label)
    return obj.close(label,leaf=end)
def batch(n):
    lines=Path('after_cross'+str(n)+'.tsv').read_text().splitlines()
    out=[];cleared=[]
    for row in lines:
        title,p=row.split('\t')
        F=decode(title)
        rem=[s for s in p.split()if not checked(F,s.split('=')[0])]
        if rem:out.append(title+'\t'+' '.join(rem))
        else:cleared.append(title)
    Path('after_scale'+str(n)+'.tsv').write_text('\n'.join(out)+'\n',encoding='utf8')
    print(n,len(lines),len(out),cleared,flush=True)
if __name__=='__main__':
    for n in range(25,21,-1):batch(n)

