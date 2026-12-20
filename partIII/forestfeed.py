"""Check the passage from the component proofs to the first 22-25 forests.
The reconstructed side never calls residue, jobs30, increase, labels,
testE, cs or be. The comparison side consumes the actual entry streams.
"""
from forestgeom import diagram,M,root,Q,J
from collections import Counter
from functools import lru_cache
from pathlib import Path
from itertools import combinations_with_replacement as pairs
import json
import firstlow as f, start24,start25,axis24
from crosscheck import choices
if not __debug__:raise RuntimeError('Keep assertions enabled.')
base=Path(__file__).resolve().parent
def data(key):return json.loads((base/(key+'.json')).read_bytes())

def unit(v):
    a,b=v.numerator,v.denominator
    return root(M*M*a,b)[0]
def j(v):
    # Encode the same downward quantization as the public table.
    y=unit(v)*M//(M+unit(1-v)+1)
    assert 0<=y<=M and (2*y*M)**2<=v*(M*M+y*y)**2
    return y
def initial():
    ds=[(1,'A',0,71796000),(2,'I',70000000,70000000),(3,'H',140000000,140000000),(4,'H',150000000,150000000)]
    ds+= [(int(s[1:]),s[0],u,v) for s,(u,v,*_)in data('tower').items()]
    ds.sort()
    low={'A2':71796000,'D4':171570000}
    high={'A2':95000000,'A3':128600000,'B2':100000000,'D4':171570000,'I2':100000000}
    full={}
    for r,t,x,y in ds:
        s=t+str(r)
        u,v=low.get(s,x),high.get(s,y)
        if s in f.better30:
            a=f.better30[s]*10000
            if s!='B5':
                assert u==v
                u=max(u,a)
            v=max(v,a)
        full[s]=(u,v)
    assert len(full)==118 and [(r,t,*full[t+str(r)])for r,t,x,y in ds]==f.set30(ds)
    varying={s for s,(a,b)in full.items()if a<b}
    assert {'A1','A2','B2','I2','A3','A4','A8','A9','D9'}<=varying
    assert axis24.priced<=varying
    assert set(f.low30)<=set(full)
    return ds,full,varying
@lru_cache(None)
def vectors(s):
    if s=='I2':
        # the retained edge in an affine factor has label 6
        g=[(Q(1),Q(3,4)),(Q(3,4),Q(1))]
        return g,g
    if s=='A1':
        return [(Q(1),)],[(Q(i,4),)for i in range(1,5)]
    d,_,R,k=diagram('X8' if s=='E8'else s)
    I=range(len(d))
    D=[Q(d[i]*R[i][i],k) for i in I]
    g=[tuple(Q(R[i][j]**2,R[i][i]*R[j][j]) for j in I)for i in I]
    B=[]
    for i in I:
        for u in range(1,4):
            m=D[i]*u/4
            if m>Q(3,4) and m!=1:continue
            B.append(tuple(m*x for x in g[i]))
        for h in range(i):
            # m >= 1 from two half contacts. Square the radical only
            # if the diagonal terms by themselves are insufficient.
            v=4-D[i]-D[h]
            gap=4*Q(d[i]*d[h]*R[i][h]**2,k*k)
            if v<=0:continue
            assert gap>=v*v
            if gap==v*v:
                assert s[0]=='A' and h==0 and i==len(d)-1
                assert all(row[0]+row[-1]==2*k for row in R)
                B.append(tuple(1/t for t in D))
    # Cross-check the projections used as the input to the older code.
    c,b=f.vectors(s)
    assert list(map(tuple,c))==g and sorted(map(tuple,b))==sorted(B)
    return g,B
def special():
    d,_,R,k=diagram('X8')
    assert d==[1]*8 and R[6][6]==4*k
    t=[Q(R[i][i]*k,R[i][6]**2)for i in range(8)]
    assert t==f.spec
    for (a,b),scale,p,joint in [((0,1),Q(1,4),Q(9,29),Q(29,16)),((7,6),Q(1,3),Q(332,1000),Q(43,27))]:
        # w_i = sqrt(h)*2 omega_i/C_i6
        x,y=[4*scale*t[i]for i in (a,b)]
        dot=4*scale*Q(k*R[a][b],R[a][6]*R[b][6])
        assert x+y<1 and x+y+2*dot==joint
        assert (M-root((1-x-y).numerator*M*M,(1-x-y).denominator)[1])**2>=p*joint*M*M
    assert Q(9,29)*M>=310344827 and Q(9,32)*M==281250000
    return t
SPEC=special()
@lru_cache(None)
def projection(s):
    g,B=vectors(s)
    costs=[(i,h,2*(M+unit(g[i][h])+1)) for i,h in pairs(range(len(g)),2)]
    rows=[]
    for gamma in (Q(1,4),Q(1,2),Q(13,20)):
        for b in B:
            L=[gamma/v for v in b]
            fixed=gamma!=Q(13,20)
            dist=[unit(t)for t in L]
            one=[j(t)if fixed and t<1 else 0 for t in L]
            joint=max([0]+[j(t+w)**2//M for t in L for w in SPEC if fixed and t+w<1])
            rows.append((dist,one,joint))
    return rows,costs
@lru_cache(None)
def prices(s,u):
    rows,costs=projection(s)
    single=combined=None
    for dist,one,joint in rows:
        v=[max(w,d*(100-u)//200)for d,w in zip(dist,one)]
        m=max((v[a]+v[b])**2//den for a,b,den in costs)
        c=max(m+172721240,joint)
        single=m if single is None else min(m,single)
        combined=c if combined is None else min(c,combined)
    if not rows:return M,M
    return single,combined
def with_special(F,P,stats):
    assert F.count('E8')==1 and P[F.index('E8')]==172721240 and P[F.index('a1')]==0
    other=[(s,v) for s,v in zip(F,P)if s not in ('E8','a1')]
    for u in range(1,101):
        cost=(u-1)**2*100000
        if cost+sum(P)>=M:break
        stats['intervals']+=1
        Q0=cost+172721240
        gain=0
        for s,v in other:
            m,t=prices(s,u)
            a=max(v,m)
            Q0+=a
            gain=max(gain,t-172721240-a)
        if Q0+gain<M:return False
    return True
@lru_cache(None)
def with_nine(s,exception):
    y=j(Q(9,20) if exception=='a9'else Q(1,2))
    if s[0] in 'IH' or s=='A1':return y*y//M
    c=min(map(min,vectors(s)[0]))
    return 2*y*y//(M+unit(c)+1)
def routes(F,w,full,varying,stats,early=False):
    stats['raw']+=1
    if len(F)==1:return
    m=F.count('E8')
    l=[s for s in F if s.islower()]
    assert len(l)<=1 and (not l or l[0].upper()in varying)
    U=l[0]if l else None
    assert not m or U=='a1'
    # Special components are a single group. Split their cost only in
    # the final comparison with the historical data format.
    group=172721240 if m==1 else m*281250000
    P=[0 if s=='E8' else full[s.upper()][int(s.isupper())]for s in F]
    assert sum(P)+group==w
    for i,s in enumerate(F):
        if s=='X8' and U!='a2':P[i]=333330000
        if U and s=='A3':P[i]=max(P[i],151520000)
        if U and s=='D12':P[i]=524330000
    if sum(P)+group>=M:return
    nine=U in ('a9','d9')
    modes=('low','ordinary')if nine else (('low',)if m else ('all',))
    for z in modes:
        V=P[:]
        if z=='ordinary':
            i=F.index(U)
            V[i]=max(V[i],306580000)
        if z=='low':
            assert m or nine
            for i,s in enumerate(F):
                if s not in f.low30:continue
                assert U and s!=U and s!='E8'
                V[i]=max(V[i],f.low30[s]*10000)
        if sum(V)+group>=M:continue
        stats['initial']+=1
        if U=='i2':V[F.index(U)]=80000000
        if z=='low':
            for k,b in [('D8',371570000),('A8',338200000)]:
                old=V[:]
                for i,s in enumerate(F):
                    if s!=k:continue
                    if m and (m>1 or sum(old)-old[i]<400000000):continue
                    V[i]=max(b,old[i])
        if sum(V)+group>=M:continue
        stats['small']+=1
        if m:
            if 'H3'in F or 'H4'in F:continue
            if m==1:
                T=V[:]
                T[F.index('E8')]=group
                if with_special(F,T,stats):continue
        elif z=='low':
            assert nine
            V=[max(v,with_nine(s,U))if s!=U else v for s,v in zip(F,V)]
        if sum(V)+group>=M:continue
        stats['short']+=1
        if early:
            yield z,[group//m if s=='E8'else v for s,v in zip(F,V)],U
            continue
        for i,s in enumerate(F):
            others=F[:i]+F[i+1:]
            if s=='H3':V[i]=max(V[i],154000000)
            if s not in ('A1','A2','B2','I2','A3','A4'):continue
            assert s in varying
            if not any(t in ('a1','A1')for t in others):
                v={'A1':101000000 if U else 85786000,'A2':134690000,'B2':118350000 if U else 0,
                   'I2':101000000,'A3':151520000,'A4':161600000}[s]
                V[i]=max(V[i],v)
            if s in ('A2','B2','I2')and all(t=='a1'or int(t[1:])>=4 for t in others):
                if 'a1'in others:V[i]=max(V[i],101000000 if s=='I2'else 127010000)
                elif s!='A2':V[i]=max(V[i],127010000)
        check=sum(V)+(m*310344827 if m>=2 else group)
        k=F.count('X8')
        if U=='a2'and k>=2:
            assert all(v==268640000 for s,v in zip(F,V)if s=='X8')
            check+=min((k-1)*(333330000-268640000),k*(332000000-268640000))
        if check>=M:continue
        if m>1:stats['group']+=1
        stats['components']+=1
        yield z,[group//m if s=='E8' else v for s,v in zip(F,V)],U

@lru_cache(None)
def tick(s):
    r=int(s[1:])
    return 12*r//(r+1) if s[0].upper()=='A' else 12
def improve(F,V,U,varying,table,used,stats):
    for i,s in enumerate(F):
        if s=='E8'or s.upper()in ('A1','I2','H3','H4'):continue
        mode=2 if U and s!=U else int(s in varying)
        d=min(tick(t)for h,t in enumerate(F)if h!=i)
        l=tick(U)if mode==2 else 0
        key=f'{s.upper()}:{mode}:{d}:{l}'
        if key not in table:continue
        used.add(key)
        stats['applications']+=1
        if s in F[:i]:stats['repeat']+=1
        V[i]=max(V[i],table[key][0])
    return sum(V)<M

def check(n,ds,full,varying,table,used):
    stats=Counter()
    if n<=23:
        out=f.nextraw(ds,n)
        _,_,L=f.applytable(ds,out,table,set())
    else:L={24:start24.next24,25:start25.next25}[n](ds)
    actual={}
    import forestroot
    forestroot.audit(n,[((F,z),P)for F,P,z in L] if n<=23 else [],base,data,vectors)
    for F,P,z in L:
        assert (F,z)not in actual
        actual[F,z]=P
    if n>=24:
        jobs=data('start'+str(n))
        assert set(jobs)=={z+':'+'+'.join(F) for F,z in actual}
        for (F,z),P in actual.items():
            job=jobs[z+':'+'+'.join(F)]
            if job is not None:
                assert F[job[0]]!='E8'
                if F.count('E8')>1:
                    assert f.qdata['E8'][1]==[]
                    assert z=='low'
    for F,w in choices(n,f.set30(ds)):
        assert sum(int(s[1:])for s in F)==n and w<M
        for z,V,U in routes(F,w,full,varying,stats):
            if n<=23 and not improve(F,V,U,varying,table,used,stats):continue
            assert actual.pop((F,z))==V,(F,z,V)
            stats['target']+=1
    assert not actual
    print('rank',n,sorted(stats.items()),flush=True)
if __name__=='__main__':
    assert J(3,10)**2>80000000*M and J(1,3)**2>101000000*M and J(2,5)**2>127010000*M
    assert 8*J(1,3)**2>5*161600000*M
    assert 10*J(4,9)**2>9*154000000*M
    assert (M-root(M*M,2)[1])**2>85786000*M
    ds,full,varying=initial()
    table=data('firstlow')
    used=set()
    for n in (25,24,23,22):check(n,ds,full,varying,table,used)
    assert set(table)==used
    print('all four inputs matched, conditional tables used',len(used))

