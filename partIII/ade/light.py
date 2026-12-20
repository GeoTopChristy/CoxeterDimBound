"""Simultaneous intersections and the limiting lightlike case. E8 indexing is zero-based."""
from spectrum import *
from itertools import product
T2=(2,'A')
def check8():
    C=C8
    # For every half support of norm <6 with b_0>0, test the necessary condition at q=0.
    def go(a,m):
        if m>=6:return
        if a:
            u=sum(C[0][i]for i in a)**2/32
            if 6*(m-1)<5*u:yield a
        for k in range(a[-1]+1 if a else 0,8):
            yield from go(a+(k,),m+(C[k][k]+2*sum(C[k][i]for i in a))/4)
    assert list(go((),Q(0)))==[(0,),(6,)]
    assert Q(4*5*12,17**2)<Q(5,6)
    assert 1-Q(5,12)+Q(1,8)>0 and (1-Q(5,12)+Q(1,8))**2>Q(1,2)
    for l,m in [(0,2),(6,1)]:assert C[l][l]==4*m
    assert [C[0][i]**2/(4*C[i][i]) for i in [0,1,4,5]]==[2,Q(7,4),Q(3,2),Q(4,3)]
    D=[C[i][i]/C[i][6]**2 for i in range(8)]
    assert D[0]+D[7]==Q(17,18) and D[2]+D[5]+D[6]==1
    assert C[2][6]/2==6
    alpha={0:Q(1),7:Q(1),2:Q(1,2),5:Q(1,2),6:Q(1,2)}
    G=sum(a*b*C[i][j]/(C[i][6]*C[j][6])for i,a in alpha.items()for j,b in alpha.items())
    assert G==Q(40,9)
    L=1-Q(rt(Q(1,18))+1,M)+Q(11,24)
    v=3*L*L/G
    assert v>Q(1009,1000)
    print('three E8 blocks, lower x 10^8:',int(M*v))
@lru_cache(None)
def lengths(S,a,q):
    C=graph(S)[0]
    h=sum(C[i][j]for i in a for j in a)/4+q-1
    pairs={}
    for i,row in enumerate(C):
        u=sum(row[k]for k in a)**2/(4*row[i])
        if u<=h:continue
        t=h/u
        pairs[t]=min(pairs.get(t,1),t/row[i])
    return tuple(pairs.items())
@lru_cache(None)
def together(data):
    if len(data)==3 and all(z==(EE,(6,),Q(1,4))for z in data):return M
    L=0
    for event in product(*(lengths(*z)for z in data)):
        v=sum(k for k,w in event)
        if v<1:L=max(L,J(v)**2//M)
        elif v==1:L=max(L,(M-rt(min(w for k,w in event))-1)**2//M)
    return L
@lru_cache(None)
def options(S,out,T,mode):
    # T is the sole A1 or A2, or None.
    R=Q(T[0],2*(T[0]+1)) if T else Q(0)
    if S==EE:
        a=[(None,5*M//12)]
        if mode!='ray' or T==U:a.append(((S,(0,),Q(0)),M//3))
        if T and mode!='ordinary' and (T!=U or mode=='E8'):
            a.append(((S,(6,),R),J(2*R)**2//M))
        return a
    b=block(S)
    L=given(out)
    allowed=[]
    for j,(a,q,h,Y,w)in enumerate(b.V):
        if q not in L or h<L[q]:continue
        if mode=='ordinary' and ((not q and h<Q(1,2))or lowideal(S,a,q,h)):continue
        if mode!='E8' and critical(S,a,q,h):continue
        if mode in ['ray','E8'] and q==0 and not spectral(Q(0),R*h):continue
        allowed.append(j)
    Z=tuple(b.normal if mode in ['ordinary','ray'] else b.f)
    common=price(S,Z,tuple(allowed))
    choose=[];rest=[]
    for j in allowed:
        a,q,h,Y,w=b.V[j]
        if q and (not T or q!=R):
            rest.append(j);continue
        value=b.certify(list(map(max,Y,Z)),[0]*len(b.E))
        if value>=M//2:
            rest.append(j);continue
        forced=tuple(k for k in allowed if k==j or k in b.ok[j])
        cost=price(S,tuple(map(max,Y,Z)),forced)
        choose.append(((S,a,q),max(common,value,cost)))
    choose.append((None,max(common,price(S,Z,tuple(rest)))))
    return choose
def lower(F,label):
    if EE not in F or any(S[0]>12 for S in F):return 0
    small=[S for S in F if S[0]<5]
    if len(small)>1 or small and small[0] not in [U,T2]:return 0
    T=small[0] if small else None
    if label=='E8' and T==U:mode='E8'
    elif label=='ordinary':mode='ordinary'
    elif label=='idealA1' and T==U or (label=='idealA2' or label.startswith('pureA2_'))and T==T2:mode='ray'
    else:return 0
    base=0
    if T==T2:base=J(Q(1,4))**2//M
    if T==U and mode=='ordinary':base=J(Q(1,4))**2//M
    L=[options(S,F[:i]+F[i+1:],T,mode)for i,S in enumerate(F) if S!=T]
    best=M
    for row in product(*L):
        if mode=='E8' and not any(z==(EE,(6,),Q(1,4))for z,v in row):continue
        if len(row)==3 and all(z==(EE,(0,),Q(0))for z,y in row):continue # exact 3 * (1/3)
        v=base+sum(y for z,y in row)
        if v>=best:continue
        tests={}
        for k in (2,3):
            for ix in combinations([i for i,(z,y)in enumerate(row)if z],k):
                a=together(tuple(row[i][0]for i in ix))
                tests[ix]=a
                v=max(v,base+a+sum(y for i,(z,y)in enumerate(row)if i not in ix))
        for i,j,k in combinations(range(len(row)),3):
            if all(row[l][0] for l in (i,j,k)):
                q=(tests[i,j]+tests[i,k]+tests[j,k])//2
                v=max(v,base+q+sum(y for l,(z,y)in enumerate(row)if l not in (i,j,k)))
        best=min(v,best)
    return best
if __name__=='__main__':
    check8()
    for n in range(25,21,-1):
        lines=Path('filtered'+str(n)+'.tsv').read_text().splitlines()
        out=[];cleared=[]
        for row in lines:
            title,p=row.split('\t')
            F=decode(title)
            rem=[]
            for cl in p.split():
                label,old=cl.split('=')
                v=max(int(old),lower(F,label))
                if v<M:rem.append(label+'='+str(v))
            if rem:out.append(title+'\t'+' '.join(rem))
            else:cleared.append(title)
        Path('open'+str(n)+'.tsv').write_text('\n'.join(out)+'\n',encoding='utf8')
        print(n,len(lines),len(out),'removed',cleared,flush=True)

