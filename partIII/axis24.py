from joint25 import *
def rows24(fn='pair24'):
 for raw in (base/(fn+'.tsv')).read_text().splitlines()[1:]:
    z,f,p=raw.split()
    yield raw,f.split('+'),list(map(int,p.split(',')))
from itertools import product
from tower import rt
# Nonexceptional labels require genuinely different columns in set30.
priced={'A1','A2','A3','A4','A8','A9','A11','B2','B5','D9','D10','D11','I2'}
def setup():
    for k in ('B20','B21','D18','D19'):
        assert min(d2(k))==2 and d2(k)[0]==2 and min(d2(k)[1:])>=4
        qdata[k]=(0,[(12,12)])
def labelstatus(F,i):
    external=any(s[0].islower()for j,s in enumerate(F)if j!=i)
    return 2 if external else int(F[i]in priced)
@lru_cache(None)
def outer24(out):
    qs=set()
    for p in product(*([None]+qdata[t][1]for t in out)):
        L=[v for v in p if v]
        q=sum(a for a,b in L)
        if not 0<q<24:continue
        qs.add((q,min(24,sum(b for a,b in L)),max(a for a,b in L),len(L)))
    return sorted(qs)
@lru_cache(None)
def angular(s):
    t,r=s[0],int(s[1:])
    a,C,k,E=build('E'if t=='X'else t,r)
    d=[C[i][i]for i in range(r)]
    H=4*k*Z*Z
    G=[[down(C[i][j]**2,d[i]*d[j])+1 for i in range(r)] for j in range(r)]
    opts=[]
    for i in range(r):
        # brackets 2 beta sqrt(a), for m=3..6 and beta in [.9,1.23].
        root0,root1=rt(a[i])
        vals=[wt(a[i])[m]for m in range(3,7)]
        assert 123**2*a[i]*d[i]>2*10000*k
        vals+=[(2*p*root0//100,(2*(p+1)*root1+99)//100)for p in range(90,123)]
        opts.append([(x,y)for x,y in vals if x*x*d[i]<2*H])
    rec=[]
    def visit(n,S):
        for i in range(n,r):
            for x,y in opts[i]:
                T=S+[(i,x,y)]
                def parts(j):
                    p=[sum(C[h][v[0]]*v[j]for v in T)for h in range(r)]
                    return sum(p[v[0]]*v[j]for v in T),[v*v for v in p]
                m,L=parts(1)
                if m>=2*H:continue
                u,R=parts(2)
                rec.append((m,u,L,R,T))
                visit(i+1,T)
    visit(0,[])
    return a,C,k,d,H,G,rec
def floors(s,status,noideal):
    a,C,k,d,H,G,rec=angular(s)
    Y=[]
    for i,v in enumerate(d):
        m=a[i]*v
        # s_i/d_i = 1/2 or >= sqrt(1/2)
        strict=status and (m<2*k or (m==2*k and status==2))
        y=M-1-down(k,m*(2 if strict else 1))
        if status:y=max(y,M-1-down(1,2))
        Y.append(M if noideal else y)
    return Y
def combine24(G,Y):
    r=len(Y)
    return max((Y[i]+Y[j])**2//(2*(M+G[i][j]))for i in range(r)for j in range(i+1))
@lru_cache(None)
def single24(s,status,out):
    a,C,k,d,H,G,rec=angular(s)
    r=len(a)
    I=floors(s,status,any(t.startswith('H')for t in out))
    cap=J2(1,2)
    common=[min(y,cap)for y in I]
    records=[]
    for q,z,h,cnt in [(0,0,0,0)]+outer24(out):
        if q>=18:continue
        for m,u,L,R,T in rec:
            if q and cnt==1 and u<H:continue
            x=max(m-H+H*q//24,H*h//24 if q else H//2 if status else 0)
            y=u-H+(H*z+23)//24
            if y<max(1,x)or 2*x>=u:continue
            if not q and status==2 and 2*y<=H:continue
            if not q and m<=H<u and len(T)==1 and any((T[0][1],T[0][2])==wt(a[T[0][0]])[l] and a[T[0][0]]*d[T[0][0]]*v==4*k for l,v in ((3,1),(4,2),(6,3))):continue
            D={}
            for i in range(r):
                if 2*x*d[i]>=R[i]:continue
                # x/b^2, h/m>=h/(1+h-q) and m>=h+1-q.
                t=max(J2(x*d[i],R[i]),J2(x,x+H-H*q//24))
                if t<common[i]:D[i]=t
            if not D:continue
            Y=[]
            for i in range(r):
                if y*d[i]<L[i]:v=J2(x*d[i],R[i])
                elif x*d[i]>R[i]:
                    v=min(J2(L[i],y*d[i]),M-down(y,H)-1+down(L[i],H*d[i]))
                else:
                    v=I[i]
                    if x*d[i]<R[i]:v=min(v,J2(x*d[i],R[i]))
                    if y*d[i]>L[i]:v=min(v,J2(L[i],y*d[i]),M-down(y,H)-1+down(L[i],H*d[i]))
                Y.append(max(0,v))
            records.append((D,Y))
    return common,records
def directions(s,status,out,limit):
    C,W=single24(s,status,out)
    G=angular(s)[5]
    Y=[0]*len(C)
    while True:
        Z0=C.copy()
        for D,V in W:
            if combine24(G,list(map(max,V,Y)))>=limit:continue
            for i,t in D.items():Z0[i]=min(Z0[i],max(t,V[i]))
        if Z0==Y:return Y
        assert all(x>=y for x,y in zip(Z0,Y))
        Y=Z0
def params24(F,i):
    return F[i].upper(),labelstatus(F,i),tuple(sorted(t.upper()for j,t in enumerate(F)if i!=j))
def suitable(t):return t[0].upper()in 'ABDEFX'and int(t[1:])>=2
def enhance(F,P,i,limit):
    b=choose27(F,P,i)
    s,status,out=params24(F,i)
    Y=directions(s,status,out,limit)
    flag=bool(status)
    if flag:b.normal=list(map(max,Y,b.normal))
    else:b.Y=list(map(max,Y,b.Y))
    return b,flag

def proof_axis(finder=None,fast=None):
    import crosscheck
    setup()
    crosscheck.exterior()
    src=base/'axis24.json'
    dst=base/'axis24.tsv'
    left=(base/'pair24.tsv').read_text().splitlines()[:1]
    seen=set()
    data={}if finder else json.loads(src.read_text())
    counts=Counter();nodes=nt=0
    for raw,F,P in rows24():
        key=raw.split()[0]+':'+'+'.join(F)
        assert key not in seen and not set(F)&{'E8'}
        seen.add(key)
        if finder:
            data[key]=[]
            for h in range(3):
                old=P.copy()
                for i in sorted(range(len(F)),key=lambda i:int(F[i][1:])):
                    t=F[i]
                    if not suitable(t)or t in F[:i]:continue
                    cap=M-sum(P)+P[i]
                    b,flag=enhance(F,P,i,cap)
                    val=finder(b,flag,cap)[0]
                    if val<=P[i]:continue
                    cert=[]
                    assert b.check(flag,val,cert,fast)
                    data[key].append([i,val,cert])
                    for j,u in enumerate(F):
                        if u==t:P[j]=val
                    if sum(P)>=M:break
                if sum(P)>=M or max(y-x for x,y in zip(old,P))<1000:break
            if len(seen)%40==0:print(len(seen),len(left)-1,flush=True)
        else:
            for i,val,cert in data[key]:
                t=F[i]
                assert suitable(t)and sum(P)<M and all(u!=t or p==P[i]for p,u in zip(P,F))
                cap=M-sum(P)+P[i]
                assert P[i]<val<=cap
                b,flag=enhance(F,P,i,cap)
                assert b.check(flag,val,cert),key
                for j,u in enumerate(F):
                    if u==t:P[j]=val
                nodes+=b.cells;nt+=1
        if sum(P)>=M:
            counts[F[0]]+=1
        else:
            left.append(raw.split()[0]+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
    if finder:
        src.write_text(json.dumps(data,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert len(seen)==387 and set(data)==seen
    assert left==dst.read_text().splitlines()
    print('eliminated by first component',counts)
    print('trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':proof_axis()
