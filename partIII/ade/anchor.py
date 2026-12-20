"""The minimal light vector at an isolated direction and the pure finite case."""
from joined import *
def addwall(F,b,j,h,q):
    obj=System(F)
    for k,v in enumerate(obj.A):
        if v[1]==b:
            assert v[0]==j
            obj.info()
            return obj,k
    data={i:geom(T,b[i],h) for i,T in enumerate(F)if b[i]}
    # For the current call W is an integral dominant root of norm 1.
    assert sum(dot(T,u,u) for T,u in zip(F,b)if u)==1+h
    assert data[j][2] and not data[0][2]
    k=len(obj.A)
    obj.ok.append(set())
    for i,(_,a,g,_,_,_)in enumerate(obj.A):
        m=sum(dot(T,x,y)for T,x,y in zip(F,a,b)if x and y)
        if spectral(m,g*h):obj.ok[i].add(k);obj.ok[k].add(i)
    obj.A.append((j,b,h,data,obj.P[j],q))
    obj.info()
    return obj,k

def cusp(F):
    assert F[0]==U
    for j in range(1,len(F)):
        S=F[j]
        if j>1 and F[j-1]==S:continue
        C=graph(S)[0]
        for a,m in supports(S):
            if m!=1 or any((sum(row[i]for i in a)/2).denominator!=1 for row in C):continue
            if critical(S,a,Q(1,4),Q(1,4)):continue
            b=[()]*len(F)
            b[j]=a;b[0]=(0,)
            obj,k=addwall(F,tuple(b),j,Q(1,4),Q(1,4))
            if not obj.close('idealA1',preset=k):return False
    return True

def estimate(F,A,known,Y,L,lo,hi):
    # B^2 in [lo,hi] where B is the height of the pure isolated wall.
    t=lo/(1+lo)
    T=hi/(1+hi)
    for k in known:
        _,a,h,_,_,_=A[k]
        u=Q(len(a[0]),2)
        l=rt(lo*h)-rt(u*u*(1+hi))-1
        r=rt(hi*h)+1-rt(u*u*(1+lo))
        if not(l<=0<=r or l<=M//2<=r or r>=M):return True
    y0=max(Y[0][0],J(t))
    m=min(J(1/(1+4*hi)),M-rt(hi)-1)
    y1=tuple(max(m,z)for z in Y[1])
    if y0*y0//M+dual(F[1],y1,tuple(L[1]))>=M:return True
    rows=[]
    for k in known:
        d,a,h,_,_,_=A[k]
        assert d==1
        u=Q(len(a[0]),2)
        for i,v,z in times(F[1],a[1],h):
            # s=sqrt(v)*(1-tanh(length_e)*u/sqrt(h)).
            small=max(0,rt(v)-rt(v*T*u*u/h)-1)
            big=rt(v)+1-rt(v*t*u*u/h)
            if small<=0 or T+Q(big*big,M*M)>=1:continue
            low=M-rt(1-t-Q(small*small,M*M))-1
            rows.append(([(0,rt(T)+1),(i+1,big)],low))
    return fused(F,A,known,[(y0,),y1],L,rows)

def leaf(F,A,known,Y,L,label):
    if label=='ordinary':
        if J(Q(1,2))**2//M+dual(F[1],Y[1],tuple(L[1]))<M:return False
        start,stop=20,60
    else:
        assert label=='isolated'
        start,stop=0,20
    return all(estimate(F,A,known,Y,L,Q(i,60),Q(i+1,60)) for i in range(start,stop))

def wrap(F,label):
    if label=='idealA1':return cusp(F)
    if len(F)==2 and F[0]==U and F[1][1]=='D' and F[1][0]>=9 and label in ['ordinary','isolated']:
        obj=System(F);obj.info()
        return obj.close(label,leaf=leaf)
    return False

def batch(n):
    lines=Path('left'+str(n)+'.tsv').read_text().splitlines()
    out=[];cleared=[]
    for row in lines:
        title,p=row.split('\t')
        F=decode(title)
        rem=[s for s in p.split()if not wrap(F,s.split('=')[0])]
        if rem:out.append(title+'\t'+' '.join(rem))
        else:cleared.append(title)
    Path('pending'+str(n)+'.tsv').write_text('\n'.join(out)+'\n',encoding='utf8')
    print(n,len(lines),len(out),cleared,flush=True)
if __name__=='__main__':
    for n in range(25,21,-1):batch(n)

