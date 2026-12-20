"""Coefficient expansion of the rank/price series, then immutable price passes."""
from core import *
destination=here/'initial'
destination.mkdir(exist_ok=True)
lowdict=dict(zip("A5 A2 A3 B2 A4 B5 D5 B6 E6 B7 E7 X8 B9 D9 D10 A11 D11 D12 B13 D13 D14 D15 D17 D19 D21".split(),
    [24158,13469,15152,11835,18327,28790,32668,37157,35726,42705,33333,33333,52015,44771,52015,45639,56151,58788,61911,60711,59034,62068,67462,71591,75159],strict=True))
def expansion(T,n):
    # Product of geometric series in rank and price, using ascending degree.
    a=[[] for _ in range(n+1)]
    a[0].append(((),0))
    for s,(_,y)in sorted(T.items()):
        for i in range(rank(s),n+1):
            a[i].extend((f+(s,),u+y) for f,u in a[i-rank(s)] if u+y<M)
    return a
def raw(a,T,n):
    seeds=[((),0)]+[((s.lower(),),x)for s,(x,y)in T.items() if x<y]
    seeds.extend((('a1',)+('E8',)*k,172721240 if k==1 else k*281250000) for k in range(1,(n-1)//8+1) if k<=3)
    for U,p in seeds:
        r=n-sum(map(rank,U))
        if r>=0:
            for f,v in a[r]:
                if p+v<M:yield tuple(sorted(U+f,key=lambda s:(-rank(s),s))),p+v
def typed(F,w):
    U=next((s for s in F if s.islower()),None)
    x=281250000 if F.count('E8')>1 else 172721240
    B=[x if s=='E8' else rates[s.upper()][int(s.isupper())]for s in F]
    assert sum(B)==w
    if len(F)==1:return
    inc={'X8':0 if U=='a2' else 333330000,'D12':524330000 if U else 0,'A3':151520000 if U else 0}
    P=[max(inc.get(s,0),v)for s,v in zip(F,B)]
    if sum(P)>=M:return
    if U in ('a9','d9'):
        C=[max(306580000,y) if s==U else y for s,y in zip(F,P)]
        if sum(C)<M:yield 'ordinary',C
    if 'E8'in F or U in ('a9','d9'):
        C=[max(lowdict.get(s,0)*10000,y) for s,y in zip(F,P)]
        if sum(C)<M:yield 'low',C
    else:yield 'all',P
g=gram('E8')
spec=tuple(x/(2*c[6])**2 for x,c in zip(g[0],g[2]))
assert spec==tuple(map(R,"1/2 7/16 5/12 2/5 3/8 1/3 1/4 4/9".split()))
@cache
def estimates(s):
    K=gram(s)[1]
    options=[]
    for _,_,B in completion(s):
        for q in map(R,['1/4','1/2','13/20']):
            L=[q/b for b in B]
            floors=[j(v) if q<R('13/20') and v<1 else 0 for v in L]
            both=max((j(v+h)**2//M for v in L for h in spec if v+h<1 and q<R('13/20')),default=0)
            options.append((list(zip(map(lo,L),floors)),both))
    return options,[(i,t,2*(M+hi(K[i][t]))) for i,t in combinations_with_replacement(range(len(K)),2)]
@cache
def one(s,i):
    lower=joint=M
    V,T=estimates(s)
    for bounds,both in V:
        Y=[max((99-i)*x//200,y)for x,y in bounds]
        w=max((Y[a]+Y[b])**2//d for a,b,d in T)
        lower=min(w,lower)
        joint=min(joint,max(w+172721240,both))
    return lower,joint
def possible(F,P):
    for i in range(100):
        total=sum(P)+i*i*100000
        if total>=M:break
        extra=0
        for s,y in zip(F,P):
            if s in ('a1','E8'):continue
            l,c=one(s,i)
            total+=max(l,y)-y
            extra=max(extra,c-172721240-max(l,y))
            if total+extra>=M:break
        if total+extra<M:return True
    return False

@cache
def wall(s,y):
    if s.islower():return 0
    if s[0] in 'HI' or s=='A1':return y*y//M
    return 2*y*y//(M+hi(min(map(min,gram(s)[1]))))
def small(F,P,z):
    P=[max(80000000,p)if s=='i2'else p for s,p in zip(F,P)]
    if z=='low':
        for t,m in [('D8',371570000),('A8',338200000)]:
            if t in F and ('E8'not in F or F.count('E8')==1 and sum(P)-P[F.index(t)]-P[F.index('E8')]>=400000000):
                P=[max(m,p)if s==t else p for s,p in zip(F,P)]
    return P
def short(F,P,z):
    if z=='low':
        if 'E8'in F:
            if {'H3','H4'}.intersection(F) or F.count('E8')==1 and not possible(F,P):return [M]
        else:
            assert set(F)&{'a9','d9'}
            y=j(R('9/20')if 'a9'in F else R('1/2'))
            P=[max(p,wall(s,y))for s,p in zip(F,P)]
    return P
def local(s,out):
    r=min(map(rank,out))
    if s=='H3':return 154000000
    if r>=4 and s in ('I2','B2'):return 127010000
    if 'a1'in out and all(t=='a1'or rank(t)>=4 for t in out) and s in ('A2','B2','I2'):
        return 101000000 if s=='I2' else 127010000
    if r<2:return 0
    exc=any(t.islower()for t in out)
    return dict(A1=101000000 if exc else 85786000,A2=134690000,A3=151520000,A4=161600000,B2=118350000 if exc else 0,I2=101000000).get(s,0)
def raise1(F,P,z):
    L=[max(p,local(F[i],F[:i]+F[i+1:]))for i,p in enumerate(P)]
    h=sum(L)
    k=F.count('X8')
    if k>=2 and 'a2'in F:h+=min(268640000+(k-1)*333330000,k*332000000)-sum(y for t,y in zip(F,L)if t=='X8')
    if F.count('E8')>=2:h+=sum(310344827-y for t,y in zip(F,L)if t=='E8')
    return [M]if h>=M else L
bounds=read('firstlow')
used=set()
def outer(s):return 12*rank(s)//(rank(s)+1) if s.upper()[0]=='A' else 12
def charge(F,P,z):
    u=next((s for s in F if s.islower()),None)
    Q=P.copy()
    for i,s in enumerate(F):
        if s.upper() in ('A1','H3','H4','I2','E8'):continue
        flag=2 if u and s!=u else int(s in vary)
        d=min(map(outer,F[:i]+F[i+1:]))
        k=f'{s.upper()}:{flag}:{d}:{outer(u) if flag==2 else 0}'
        used.add(k)
        if k in bounds:Q[i]=max(Q[i],bounds[k][0])
    return Q
def save(name,rows):
    with (destination/(name+'.tsv')).open('w',newline='')as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['branch','forest','prices_1e9'])
        for k,p in sorted(rows.items()):w.writerow([*k.split(':'),','.join(map(str,p))])
def run(a,n):
    key=('first' if n<24 else 'start')+str(n)
    before={}
    res={}
    c=Counter()
    with (destination/f'pass{n}.tsv').open('w',newline='')as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['forest','initial','case','stop','sum'])
        for F,v in raw(a,rates,n):
            c['raw']+=1
            l='+'.join(F)
            T=list(typed(F,v))
            if not T:w.writerow([l,v,'-','type','-'])
            for z,Q in T:
                k=z+':'+l
                assert k not in before
                before[k]=Q
                c['typed']+=1
                stop='retain'
                for fn in [small,short,raise1]+([charge]if n<=23 else []):
                    Q=fn(F,Q,z)
                    if sum(Q)>=M:
                        stop=fn.__name__
                        break
                    c[fn.__name__]+=1
                if stop=='retain':res[k]=Q
                w.writerow([l,v,z,stop,sum(Q)])
    print(n,c,flush=True)
    save(key,res)
    if n>=24:assert set(read(key))==res.keys()
    else:assert all(res.get(k)==v for k,v in table(key).items())
    # Check the labelled starting population only after generating it.
    references={
        22: (169454, 'ccae134e9cddbaf96c0c9e9bfc864f03455426391842505b82f33eef0cd61f91'),
        23: (101338, '625bd0e6e81ce485a67af6b9acc8b913f40c00f5e78248d876ffafd4718728f6'),
        24: (48899, '1e04af92a76f2722847f65675b295d23ba55e5931c06ee39cd3bd4902452394b'),
        25: (23202, '59863559043fc82535b06293e613b02bbb3f22df92d81f4c25a0b01c1c28e89f'),
    }
    check=hashlib.sha256()
    for k in sorted(before):
        check.update((k+'\t'+','.join(map(str,before[k]))+'\n').encode('ascii'))
    assert (len(before),check.hexdigest())==references[n],n
if __name__=='__main__':
    a=expansion(rates,25)
    for n in [25,24,23,22]:run(a,n)
    assert bounds.keys()<=used
