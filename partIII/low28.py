from near29 import *
from collections import Counter
def red28(ds):
 for F,P,z in jobs30(ds,28):
    P=[max(y,80000000)if s=='i2'else y for s,y in zip(F,P)]
    if z=='low':
        for label,y in [('D8',371570000),('A8',338200000)]:
            if label not in F:continue
            if 'E8'in F:assert F.count('E8')==1
            if 'E8'in F and sum(P)-P[F.index(label)]-P[F.index('E8')]+600000000<M:continue
            P=[max(u,y)if k==label else u for u,k in zip(P,F)]
    if sum(P)<M:yield F,P,z
from functools import lru_cache
@lru_cache(None)
def be(s,j):
    if s[0].islower():return 0
    t=s[0]
    r=int(s[1:])
    if t in 'HI' or r==1:return j*j//M
    a,C,k,_=build('E' if t=='X'else t,r)
    W=max(Q(C[i][i]*C[p][p],C[i][p]**2)for i in range(r)for p in range(i+1))
    return 2*j*j//(M+down(W.denominator,W.numerator)+1)
def redA(ds):
    for F,P,z in red28(ds):
        if z=='low':
            if 'E8'in F:
                if set(F)&{'H3','H4'}:continue
                if F.count('E8')==3:
                    assert F==('E8','E8','E8','A3','a1') and P[0]==281250000 and P[3]==151520000
                    assert Q('.07')**2+Q('.15152')+3*Q('.28125')>1 and 3*J2(3,8)**2>2*(M-3*281250000)*M
                    continue
            else:
                j=J2(9,20)if 'a9'in F else J2(1,2)
                P=[max(p,be(s,j)) for s,p in zip(F,P)]
        if sum(P)<M:yield F,P,z
def root(w):return down(w.numerator,w.denominator)
def js(w):return J2(w.numerator,w.denominator)
@lru_cache(None)
def vectors(s):
    t=s[0];r=int(s[1:])
    assert t in 'ABDFEXI' and r>=1
    if t=='I':return [[Q(1),Q(3,4)],[Q(3,4),Q(1)]],[[Q(1),Q(3,4)],[Q(3,4),Q(1)]]
    if r==1:return [[Q(1)]],[[Q(1,4)],[Q(1,2)],[Q(3,4)],[Q(1)]]
    a,C,k,_=build('E'if t=='X'else t,r)
    W=[Q(a[i]*C[i][i],k) for i in range(r)]
    G=[[Q(C[i][j]**2,C[i][i]*C[j][j])for j in range(r)]for i in range(r)]
    B=[]
    for j in range(r):
        for b in (Q(1,4),Q(1,2),Q(3,4)):
            m=b*W[j]
            if m<=Q(3,4) or m==1:B.append([m*g for g in G[j]])
    if t=='A':B.append([1/v for v in W])
    assert all(w in (Q(4,3),Q(3,2)) or w>=Q(8,5) for w in W)
    return G,B
spec=[Q(1,2),Q(7,16),Q(5,12),Q(2,5),Q(3,8),Q(1,3),Q(1,4),Q(4,9)]
@lru_cache(None)
def cuts(s):
    G,B=vectors(s)
    r=len(G)
    V=[]
    for b in B:
        for q in [Q(1,4),Q(1,2),Q(13,20)]:
            L=[q/u for u in b]
            Y=[js(l) if l<1 and q!=Q(13,20) else 0 for l in L]
            joint=max([0]+[js(l+h)**2//M for l in L for h in spec if l+h<1 and q!=Q(13,20)])
            V.append(([root(l) for l in L],Y,joint))
    return V,[(i,j,2*(M+root(G[i][j])+1))for i in range(r)for j in range(i+1)]
@lru_cache(None)
def cs(s,u):
    V,den=cuts(s)
    w=[];z=[]
    for L,Y,joint in V:
        T=[max(y,(100-u)*l//200)for y,l in zip(Y,L)]
        val=max((T[i]+T[j])**2//d for i,j,d in den)
        w.append(val);z.append(max(val+172721240,joint))
    return min(w,default=M),min(z,default=M)
def testE(F,P,a,u):
    R=P.copy();joints=[]
    for i,s in enumerate(F):
        if s in ('E8','a1'):continue
        x,y=cs(s,u);R[i]=max(x,R[i]);joints.append((i,y))
    total=sum(R)+a*a*100000
    if total>=M:return True
    return any(total-R[i]-172721240+y>=M for i,y in joints)
def redB(ds):
    for F,P,z in redA(ds):
        if 'E8'in F:
            assert F.count('E8')==1
            if all(testE(F,P,a,a+1)for a in range(100) if sum(P)+a*a*100000<M):continue
        yield F,P,z
def alt(k,s):
    if s in ('B19','D19'):
        b=End(s[0],19,[k],[172720000],M-(760000000 if s[0]=='B'else 715910000),'all')
    else:b=Low('E' if s[0]=='X'else s[0],int(s[1:]))
    j=J2(9,20)if k=='a9'else J2(1,2)
    b.normal=[max(j if b.a[i]*b.C[i][i] in (2*b.k,4*b.k) or 3*b.a[i]*b.C[i][i]==4*b.k else J2(1,2),u)for i,u in enumerate(b.normal)]
    H=b.H
    def ok(v):
        support,m,x,y,Y,f=v
        if not m:return y>=(5 if k=='a9'else 2)*H
        if y>=2*H:return True
        q=b.out[id(f)]
        U=dict(b.ranges)[q]
        for a,h in ([(9,9),(18,18),(16,36)]if k=='a9'else [(10,10)]):
            if 20*x<=h*H<=20*y and 20*U>=a*24 and (20*q<=a*24 or 20*U>=(a+5)*24):return True
        return False
    b.V=list(filter(ok,b.V))
    return b
def smallE(b):
    j=next(i for i,v in enumerate(b.V)if v[0]==((1,3),)and b.out[id(v[-1])]==6)
    b.normal=list(map(max,b.normal,b.V[j][-2]))
    b.V=[v for i,v in enumerate(b.V)if i==j or b.ok(i,j)]
    b.compat.clear()
    for i in range(2,19):
        b.normal[i-1]=max(b.normal[i-1],down(18 if i==17 else i,8)*93//200)
    b.normal[7]=max(b.normal[7],750000000)
def items(ds):
    for F,P,z in redB(ds):
        if z!='low':continue
        key='+'.join(F)
        if 'E8' not in F:
            k='a9' if 'a9'in F else 'd9'
            assert k in F
            s=next(u for u in F if u!=k)
            assert int(s[1:])>=6 and s[0] in 'ABDX'
            if s in ('B19','D19'):
                assert F==(s,k) and P[0]>=(760000000 if s[0]=='B'else 715910000)
            yield key,alt(k,s),M-sum(P)+P[F.index(s)]
            continue
        main,*out=F;w,*lo=P
        t=main[0];r=int(main[1:])
        def fresh():
            b=End(t,r,out,lo,M-w,'all')
            trim(b,F)
            assert b.exception
            return b
        budget=M-sum(lo)
        if main in ('B19','D19'):
            yield key,fresh(),budget
        else:
            assert F==('D18','E8','A1','a1') and sum(P)+30**2*100000>=M
            b=fresh();smallE(b)
            yield key+'_small',b,budget
            for a in range(0,30,2):
                if sum(P)+a*a*100000>=M:break
                b=fresh()
                for i in range(2,19):
                    j=18 if i==17 else i
                    b.normal[i-1]=max(b.normal[i-1],down(j)*(98-a)//400)
                yield key+'_large'+str(a),b,budget-a*a*100000
def low28(ds,propose=None):
    path=base/'low28.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();nodes=0
    for label,b,cap in items(ds):
        assert label not in seen
        seen.add(label)
        if propose:data[label]=[]
        assert b.check(True,cap,data[label],propose),label
        nodes+=b.cells
    assert set(data)==seen
    rem=['type\tforest\tprices_1e9']
    for F,P,z in redB(ds):
        if z!='low':rem.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
    left=base/'finite28.tsv'
    if propose:
        path.write_text(json.dumps(data,separators=(',',':')))
        left.write_text('\n'.join(rem)+'\n')
    assert left.read_text().splitlines()==rem
    for f in [lambda d:jobs30(d,28),red28,redA,redB]:
        print(Counter(z for F,P,z in f(ds)))
    print('28, low branch',len(seen),'tests,',nodes,'nodes, other rows left',len(rem)-1)
if __name__=='__main__':low28(table())
