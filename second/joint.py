"""Reconstruct simultaneous displacements, exact tangency and hulls of moving rows."""
from middle import *
Z=10**16
def up(q):return R(hi(q,Z),Z)
def dn(q):return R(lo(q,Z),Z)
@cache
def choices(t):
    if t=='None':return [((),0,0)]
    last=R(13,20)
    a=[(R(1,4),R(1,4)),(R(1,2),R(1,2))]
    if t in ('X8','A16','I2','F4','D8','B8'):
        a+=[(R(i,20),R(i+1,20))for i in range(13,32)]+[(R(1),R(1))]
        last=R(8,5)
    a.append((last,None))
    return sorted({(b,x,y)for b in options(t)for x,y in a if not(t=='X8' and x==R(1,4))})
def rect(T,x,y):
    # x,y bound the multiplier of the final optional displacement, others fixed.
    a=sum(d for i,d,u in T)
    c={i:up(d) for i,d,u in T}
    if x==y:
        if a<1:yield c,1-up(1-a)
        elif a==1:yield c,1-min([R(1,2)]+[up(u) for i,d,u in T])
        else:
            g=min(R(1),a-1)
            c[0]=(a-1+g)/2
            yield c,1+c[0]-up(g)
        return
    yield c|{0:a/2},a/2
    if y==None or a>=2:return
    k,d,u=T[-1]
    b=a+d*(y/x-1)
    c[k]=up(d*y/x)
    values=[]
    if a<1:values.append(1-up(1-a))
    if a<=1<=b:values.append(1-min([R(1,2),up(u*y/x)]+[up(v)for i,D,v in T[:-1]]))
    if b>1:
        g=min(R(1),b-1)
        h=min(g,max(R(1,4),a-1))
        values.append(1+h-up(h))
        c[0]=(b-1+g)/2
    yield c,min(values)
def rows(n,t,cell):
    b,x,y=cell
    V=[[None]+[(1+i*8+l,d,d/gram('E8')[0][l]) for l,d in enumerate(spec)]for i in range(n)]
    if b:
        p=1+8*n
        V.append([None]+[(p+i,x/u,x/u/gram(t)[0][i])for i,u in enumerate(b)])
        for i,u in enumerate(b):
            h=J(min(R(1,2),x/u),Z)
            # γ²=1 occurs separately as a singleton when the two adjacent open cells use this endpoint.
            if y!=None and (y<u or y==u==1 and x<y):h=max(h,J(x/u,Z))
            if y!=None and (u<x or x==u==1 and x<y):h=max(h,min(J(u/y,Z),Z-hi(y,Z)+lo(u,Z)))
            yield {p+i:R(1)},R(h,Z)
    for T in product(*V):
        if any(T):yield from rect([v for v in T if v],x,y if b and T[-1] else x)

def bound(n,t,cell,h,proof):
    P={};v=Counter()
    for i,y in proof:
        assert type(i)==type(y)==int and i>=0 and y>=0
        P[i]=P.get(i,0)+R(y,10**8)
    val=0
    for i,(c,u)in enumerate(rows(n,t,cell)):
        if i not in P:continue
        y=P.pop(i)
        val+=2*u*y
        for k,jj in c.items():v[k]+=jj*y
        if not P:break
    assert not P
    offset=0
    for k,r in enumerate(['A1']+['E8']*n+([t]if cell[0] else [])):
        G=gram(r)[1]
        factor=R(2,h)if k<=n else 1
        w=[(i,v[i+offset])for i in range(len(G))if v[i+offset]]
        val-=factor*sum(up(G[i][j])*a*b for i,a in w for j,b in w)
        offset+=len(G)
    return val*M//1
def calc(name,proofs):
    m,t,c,*tail=name.split('/')
    n,h=int(m),int(c)
    assert h in (1,2)
    cells=[e for e in choices(t)if not tail or e[1]<1]
    return min(bound(n,t,e,h,p)for e,p in zip(cells,proofs,strict=True))
def run(N):
    src=('refine'if N<24 else 'reduce')+str(N)
    dst='together'+str(N)
    D=read(dst)
    cases=D.pop('cases')
    tree=D.pop('X8-tree',None)
    weights={k:calc(k,p)for k,p in D.items()}
    print(N,'movement certificates',sum(map(len,D.values())))
    used=set()
    def one(tr,z,F,P,book):
        n=F.count('E8')
        if not n:
            if N==25:assert book.pop(tr.key)==None
            return P
        assert z=='low' and F[-1]=='a1' and not P[-1]
        result=book.pop(tr.key if N==25 else '+'.join(F))
        if result is None:return P
        if result=='pair':
            assert F==['E8','X8','X8','a1']and min(P[1:3])>=333330000
            a=gram('E8')[0]
            assert a[7]/(gram('E8')[2][7][0])**2+spec[5]==R(73,75)
            assert j(R(73,75))**2>=666670000*M
            b=excise(make(F,P,1),0)
            tr.check(cut(b,lambda S,m,x,y,q,z:y>=1),True,M//2,tree)
            assert weights['1/X8/1/short']>=M//2
            used.add('1/X8/1/short')
            return
        terms=[(s,p)for s,p in zip(F,P)if s not in ('E8','a1')]or [('None',0)]
        assert sum(result)==2
        price=0
        for (s,p),u in zip(terms,result,strict=True):
            if u:
                tag=f'{n}/{s}/{u}'
                used.add(tag)
                p=weights[tag]
            price+=p
        tr.msg.append(price)
        assert price>=M,(tr.key,price)
    audit(src,dst,one,cases)
    assert used==D.keys()
if __name__=='__main__':
    for N in (25,24,23,22):run(N)
