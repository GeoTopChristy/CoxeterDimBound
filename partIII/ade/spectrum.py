"""Fourth pass. Use the discrete gap in the pairing with a cusp or a pure wall."""
from separate import *
from copy import copy
@lru_cache(None)
def price(T,Y,ids):
    b=block(T)
    if T==U:return Y[0]**2//M
    p=copy(b)
    keep=set(ids)
    p.V=[(a,q,h,y,w if i in keep else {})for i,(a,q,h,y,w)in enumerate(b.V)]
    p.f=list(Y)
    p.memo={}
    return p.lower(False)
def spectral(U,h):
    return h==U**2 or h==(U+Q(1,2))**2 or h>=(U+1)**2
def lowideal(S,a,q,h):
    if not (h==q and 0<q<Q(1,2)):return False
    C=graph(S)[0]
    return all((sum(row[k]for k in a)/2).denominator==1 for row in C)
@lru_cache(None)
def ordinary(S,out):
    if S==U:return J(Q(1,4))**2//M
    b=block(S)
    L=given(out)
    ok=[i for i,(a,q,h,y,w) in enumerate(b.V)if q in L and h>=L[q] and (q or h>=Q(1,2)) and not lowideal(S,a,q,h) and not critical(S,a,q,h)]
    return price(S,tuple(b.normal),tuple(ok))

@lru_cache(None)
def exterior(T,S,out,mode,k=-1):
    # out excludes S AND the source.  Allowed contact in source represented as (q_T, B).
    # Pairing equals sqrt(R*h)-B.
    b=block(S)
    C=graph(T)[0]
    H=[(Q(0),Q(0))]
    if mode=='pure':
        idx,R,Y=pure(T)[k]
        H.extend((row[i]/4,sum(row[j]for j in idx)/4)for i,row in enumerate(C)if row[i]<4)
        floor=min(J(precalc(T,k)[2]),M-rt(R)-1)
    else:
        if mode=='source':
            R=data[T][0]
            if T==EE:
                H.append((R,R))
            else:
                j=len(C)-1 if T==AA else 0
                H.extend((row[i]/4,row[j]/4)for i,row in enumerate(C)if row[i]<4)
            floor=min(J(data[T][2]),M-rt(special[T])-1,J(R))
        else:
            R=C[0][0]/4
            H.extend((row[i]/4,row[0]/4)for i,row in enumerate(C)if row[i]<4)
            floor=min(J(1/(1+4*R)),M-rt(R)-1,J(R))
    L=given(out)
    ids=[]
    for j,(a,q,h,Y,w)in enumerate(b.V):
        if mode!='source' and critical(S,a,q,h):continue
        for u,m in H:
            if mode!='source' and not u and lowideal(S,a,q,h):continue
            if u<=h and q-u in L and L[q-u]<=h and spectral(m,R*h):
                ids.append(j)
                break
    Y=tuple(max(v,floor)for v in (b.f if S!=U else [0]))
    return price(S,Y,tuple(ids))

@lru_cache(None)
def pureimplies(T,k):
    a,h,Y=pure(T)[k]
    if T[1]!='A' or T==U:return False
    r=len(graph(T)[0])
    return a in [(0,r-2),(1,r-1)] and h==Q(r,2*(r+1))

def total(F,T,mode,k=-1):
    rem=list(F)
    rem.remove(T)
    if mode=='source':
        if T==EE:rem.remove(U)
        own=source(T)
    else:
        own=free(T,tuple(rem),False)
        if mode=='pure':own=max(own,precalc(T,k)[0])
        if mode=='ray':own=max(own,ray(T))
    w=own
    for i,S in enumerate(rem):
        out=tuple(rem[:i]+rem[i+1:])
        v=exterior(T,S,out,mode,k)
        if mode!='source':
            v=max(v,free(S,tuple(sorted(out+(T,))),True))
            if mode=='ray':v=max(v,rayout(T,S))
        if mode=='source' and T!=EE:v=max(v,score(T,S,1))
        w+=v
    return w
def check(F,label):
    if label=='ordinary':
        return sum(ordinary(S,F[:i]+F[i+1:])for i,S in enumerate(F))
    if label=='isolated':return 0
    if label.startswith('pure'):
        x,k=label[4:].split('_');T=decode(x)[0];k=int(k)
        v=total(F,T,'pure',k)
        if pureimplies(T,k):v=max(v,total(F,T,'ray'))
        return v
    if label.startswith('ideal'):return total(F,decode(label[5:])[0],'ray')
    return total(F,decode(label)[0],'source')

if __name__=='__main__':
    t.freeblocks={T:freeblock(T)for T in [AA,DD,EE]}
    for n in range(25,21,-1):
        lines=Path('third'+str(n)+'.tsv').read_text().splitlines()
        out=[]
        num=Counter()
        for row in lines:
            title,p=row.split('\t')
            F=decode(title)
            rem=[]
            for cl in p.split():
                label,old=cl.split('=')
                v=max(int(old),check(F,label))
                if v<M:rem.append(label+'='+str(v))
            if rem:
                num.update(set(k.split('=')[0].split('_')[0]for k in rem))
                out.append(title+'\t'+' '.join(rem))
        Path('filtered'+str(n)+'.tsv').write_text('\n'.join(out)+'\n',encoding='utf8')
        print(n,len(lines),len(out),num,flush=True)

