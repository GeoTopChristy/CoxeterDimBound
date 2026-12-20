"""Two finite directions with cross contacts and an auxiliary isolated direction."""
from anchor import *
def exactsqrt(v):
    a,b=isqrt(v.numerator),isqrt(v.denominator)
    return Q(a,b) if a*a*v.denominator==v.numerator*b*b else None
def rows2(F,A,known):
    off,K=systems(F)
    rows=[]
    for l,k in combinations(known,2):
        i,a,h,_,_,_=A[l]
        j,b,g,_,_,_=A[k]
        if i==j or not (a[j] or b[i]):continue
        C=graph(F[i])[0];D=graph(F[j])[0]
        for (r,u,_),(s,v,_) in product(times(F[i],a[i],h),times(F[j],b[j],g)):
            z=v*sum(D[s][m]for m in a[j])**2/(4*D[s][s]*h)
            w=u*sum(C[r][m]for m in b[i])**2/(4*C[r][r]*g)
            assert z<1 and w<1
            Z=exactsqrt(z);W=exactsqrt(w)
            if Z!=None and W!=None:
                x=u*((1-Z)/(1-Z*W))**2
                y=v*((1-W)/(1-Z*W))**2
                if x+y>1:continue
                gap=1-x-y if x+y<1 else min(x/C[r][r],y/D[s][s])
                rhs=M-rt(gap)-1
                a0=rt(x)+1;b0=rt(y)+1
            else:
                den=M-rt(z*w)-1
                if den<=0:continue
                X=max(0,rt(u)*(M-rt(z)-1)//(M-rt(z*w)))
                Y=max(0,rt(v)*(M-rt(w)-1)//(M-rt(z*w)))
                a0=(rt(u)+1)*(M-rt(z))//den+1
                b0=(rt(v)+1)*(M-rt(w))//den+1
                if a0*a0+b0*b0>=M*M:continue
                rhs=M-rt(1-Q(X*X+Y*Y,M*M))-1
            if rhs>0:rows.append(([(off[i]+r,a0),(off[j]+s,b0)],rhs))
    return rows
def tryextra(F,A,known,Y,L,label):
    rows=rows2(F,A,known)
    if rows and fused(F,A,known,Y,L,rows):return True
    if label!='idealA1' or len(F)!=3 or F[:2]!=(U,U) or F[2][1]!='D' or F[2][0]<9:return False
    # For the other isolated root, either y >= J(sqrt(1/2)) or t=1/2
    # with actual terminating wall p/2-e/2-e'.
    y=list(Y);y[1]=(max(y[1][0],J(Q(1,2))),)
    if sum(dual(S,z,tuple(d))for S,z,d in zip(F,y,L))<M and not fused(F,A,known,y,L,rows):return False
    b=((0,),(0,0),())
    h=Q(1,4)
    for v in known:
        _,a,g,_,_,_=A[v]
        if not spectral(sum(dot(T,x,y)for T,x,y in zip(F,a,b)if x and y),g*h):return True
    A2=A+[(1,b,h,{},(),Q(1,4))]
    K=known+(len(A),)
    return fused(F,A2,K,Y,L,rows2(F,A2,K))
def test(F,label):
    if label=='idealA1':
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
                if S==U:
                    if not obj.close(label,preset=k,leaf=lambda F,A,K,Y,L,label:fused(F,A,K,Y,L,rows2(F,A,K))):return False
                elif not obj.close(label,preset=k,leaf=tryextra):return False
        return True
    obj=System(F);obj.info()
    return obj.close(label,leaf=tryextra)
def batch(n):
    lines=Path('pending'+str(n)+'.tsv').read_text().splitlines()
    out=[];cleared=[]
    for row in lines:
        title,p=row.split('\t')
        F=decode(title)
        rem=[s for s in p.split()if not test(F,s.split('=')[0])]
        if rem:out.append(title+'\t'+' '.join(rem))
        else:cleared.append(title)
    Path('after_cross'+str(n)+'.tsv').write_text('\n'.join(out)+'\n',encoding='utf8')
    print(n,len(lines),len(out),cleared,flush=True)
if __name__=='__main__':
    for n in range(25,21,-1):batch(n)

