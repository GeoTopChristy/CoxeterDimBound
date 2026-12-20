"""Compulsory walls at a finite maximum. Replay all branches with exact arithmetic."""
from grove import *
def testwall(F,P,i,skips=()):
    assert "a1" not in F
    b,w,c=select(F,P,'all',i,0)
    def ok(v):
        s,m,X,Y,_,G=v
        if not m:return (s,0)not in skips
        q=b.out[id(G)]
        if F[i]=='X8'and s==((6,3),)and q==6:return False
        if F[i]in ('D4','D5','D8','D12')and s==((1,3),)and q==6:return False
        if (s,q)not in skips:return True
        assert (q,dict(b.ranges)[q]) in ((6,6),(9,10),(10,11))
        return False
    b.V=[v for v in b.V if ok(v)]
    b.compat.clear()
    return improve(b),w,c

spec={
    'X8':('X8',6,0,1,Q(1)),
    'B5':('B5',0,2,1,Q(1,2)),
    'B6':('B6',0,2,1,Q(1,2)),
    'D5':('D5',0,2,1,Q(1,2)),
    'S5':('D5',0,4,2,Q(1,4)),
    'F6':('B6',1,5,1,Q(1,2)),
    'E6':('E6',4,0,2,Q(1,3)),
    'D12':('D12',3,11,1,Q(1,2)),
    'D8':('D8',1,7,1,Q(1,4)),
    'A9':('A9',8,2,1,Q(1,20)),
    'D9':('D9',0,8,1,Q(1,8)),
}
@lru_cache(None)
def oldcap(U):
    T,i,k,n,h=spec[U]
    A,C,G=shape(T)
    z=n*A[k]
    d=C[i][i]
    assert A[i]==1 and C[i][k]**2*z==4*d*h and C[k][k]*z+(U=='D8')==4*(1+h),U
    L=[({1+k:-low(z)},-2*high(h))]
    V=[None]
    if U=='D8':
        L[0][0][9]=-1
        L.append(({9:1},1-high(Q(1,2))))
        V.append(({9:2},Q(1),Q(1),0,True))
    for j,g in enumerate(G):
        L.append(({1+l:v for l,v in enumerate(g)if v},Q()))
        b=C[j][k]**2*z/(4*C[j][j])
        y=js(h/b)if b>h else M-1-root(1/(A[j]*C[j][j]))if b==h else min(js(b/h),M-1-root(h)+root(b))
        if y>0:L.append(({1+j:1},low(C[j][j])*y/M))
        if j==i:continue
        r=C[i][j]/d
        p=C[j][k]-r*C[i][k]
        if p==0:
            assert U in ('D12','F6','D8') and j<i
            continue
        assert p>0
        t=4*h/(p**2*z)
        W={j+1:2*high(t),i+1:-2*r*low(t)}
        V.append((W,t*(C[j][j]-r*r*d),t/A[j],2*r*C[i][k]/p,True))
    assert max([h]+[v[2]for v in V if v])==d/4
    return i+1,d,V,L
def full(U,F,O,J,S,B):
    T=spec[U][0]
    K=bigK(tuple([T]+['A1']*(U=='D8')+F))
    p,d,W,L0=oldcap(U);L=L0.copy()
    blocks=[W]+[[None]for _ in S]
    offset=len(shape(T)[0])+1+(U=='D8')
    roots=[{p:-low(b)} if b else {}for a,b in S]
    for t,(s,m,R),j,H in zip(F,O,J,B):
        A,C,G=shape(t)
        L.extend(({i+offset-1:w for i,w in r.items()},z)for r,z in H)
        a,b=S[j]
        if b:
            for k,l in s:roots[j][offset+k]=-low(Q({0:4,3:1,4:2,6:3}[l]*A[k],4))
        for i,v in enumerate(R):
            y=0
            if b==a:
                if a*d<v:y=js(a*d/v)
                elif a*d==v:y=M-1-root(1/d2(t)[i])
                else:y=min(js(v/(a*d)),M-1-root(a*d)+root(v))
            if y>0:L.append(({offset+i:1},low(C[i][i])*y/M))
            L.append(({offset+k:x for k,x in enumerate(G[i])if x},Q()))
            D=a*d/v
            blocks[j+1].append(({offset+i:2*high(D/C[i][i])},D,D/d2(t)[i],Q(0),a==b))
        offset+=len(R)
    for r,(a,b) in zip(roots,S):
        if b:L.append((r,-high(b*d)))
    for W in product(*blocks):
        if not any(W):continue
        U={};D=0;cnt=0;exact=True;Z=d/4;r=0
        for item in W:
            if item:
                u,l,z,m,e=item
                D+=l;r+=m;cnt+=1
                U.update(u);Z=min(Z,z);exact=exact and e
        x=D-1;g=x-r
        h=d if not exact else min(abs(g),d)
        U[p]=U.get(p,0)+(high((x+h)**2/d)if x+h>=0 else -low((x+h)**2/d))
        L.append((U,x+2+h-2*high(h if h else Z)))
    return K,L


def supplemental(t,k):
    A,C,G=shape(t)
    h=A[k]*C[k][k]/4-1
    L=[({1+k:-low(A[k])},-2*high(h))]
    for j,g in enumerate(G):
        b=C[j][k]**2*A[k]/(4*C[j][j])
        y=js(h/b)if b>h else M-1-root(1/(A[j]*C[j][j]))if b==h else min(js(b/h),M-1-root(h)+root(b))
        if y>0:L.append(({1+j:1},low(C[j][j])*y/M))
    return L

def skips(t):
    return [(((k,l),),6 if t=='D8'else 0)for k,l in {
      'X8':[(0,3)],'B5':[(2,3)],'B6':[(2,3),(5,3)],'D5':[(2,3),(3,4),(4,4)],
      'E6':[(0,4),(4,4)],'D12':[(10,3),(11,3)],'D8':[(6,3),(7,3)]
    }[t]]

def verify(finder=None,oracle=None):
    from ordinary25 import high5
    configure()
    src=base/'elm.json'
    dst=base/'elm22.tsv'
    left=(base/'grove22.tsv').read_text().splitlines()[:1]
    book={}if finder else json.loads(src.read_bytes());seen=set()
    counts=Counter()
    assert J2(47,50)**2>600000000*M
    assert 4-2/Q(5236,8000)>Q(47,50)and 2236**2<5000000
    for raw,F,P in rows24('grove22'):
        z,name,_=raw.split()
        key=z+':'+name
        if 'a1'in F:
            left.append(raw);continue
        assert key not in seen
        seen.add(key)
        if finder:book[key]={}
        data=book[key];used=set()
        def tree(t,removed=None,strong=False):
            i=F.index(t)
            k='tree '+t
            assert k not in used
            used.add(k)
            c=M-sum(P)+P[i]
            if strong:
                assert 'b5'in F and t in ('D13','D17')
                b=improve(high5(F,P,i));w=True
            else:
                b,w,r=testwall(F,P,i,skips(t)if removed is None else removed)
                assert r==c
            f=dual(b.t,b.r)
            with apply():
                if finder:
                    v,T=finder(b,w,c,f,P[i])
                    assert v==c,(key,t,v,c)
                    data[k]=T
                ok,C=solve(b,w,c,f,data[k])
                assert ok
                counts['trees']+=1;counts['nodes']+=C[0]
        def pair(u,t):
            k=u+' '+t
            i=F.index(spec[u][0].lower()if z=='low'else spec[u][0])
            j=next(l for l,a in enumerate(F)if a==t and l!=i)
            assert k not in used
            used.add(k)
            if finder:data[k]=[]
            if z=='low':
                assert (u,t)in [('D9','A4'),('A9','D5')]
                b,w,c=select(F,P,z,j,1)
                H=minimums(improve(b),w)
                third=next(a for l,a in enumerate(F)if l not in (i,j))
                assert all(r[1]+v[1]!=1 for r in support(third) for v in support(t))
            else:
                b,w,c=testwall(F,P,j)
                H=minimums(b,w)
            T=t.upper()
            if t in ('b5','d10','D12'):
                assert u=='X8'and (t!='D12'or 'tree D12'in used)
                H+=supplemental(T,len(shape(T)[0])-1)
            target=M-sum(P)+P[i]+P[j]+(P[F.index('A1')]if u=='D8'else 0)
            num=0
            for o,s in opts9(T):
                if z=='low'and o[1]!=1:continue
                if name=='X8+X8+B6'and o[0]==((1,3),)and not s[1]:
                    assert 'tree B6'in used and o[1]==1 and u=='X8'and t=='B6'
                    s=(Q(3,4),None)
                K,L=full(u,[T],[o],[0],[s],[H])
                if finder:data[k].append(oracle(K,L,target))
                assert dualtest(K,L,data[k][num],target)
                num+=1
            assert len(data[k])==num and num>0
            counts['weights']+=num
        def two_out(u,indices):
            assert len(set(indices))==2
            tried=set()
            for j in indices:
                t=F[j]
                assert j!=F.index(spec[u][0])and min(v[1]for v in support(t))>=Q(1,2)
                if t not in tried:pair(u,t)
                tried.add(t)
                assert all(p==P[j]for s,p in zip(F,P)if t==s)
        def eliminate():
            if z=='low':
                if 'a9'in F:pair('A9','D5')
                else:pair('D9','A4')
                return
            if z=='ordinary':
                assert F[0]=='a9'and F[1]=='X8'
                tree('X8')
                assert 8*J2(4,5)**2>=5*M*(M-sum(P[1:]))
                return
            assert z=='all'
            if 'a10'in F:
                assert F==['a10','X8','A4']
                tree('a10',[(((j,3),),0)for j in (2,7)])
                tree('X8',[(((6,3),),9),(((6,3),),10),(((0,3),),0)])
                assert 3<2*low(5)<2*high(5)<8
                return
            if 'a4'in F:
                assert F==['E6']*3+['a4']
                tree('E6',[(((5,3),),9)])
                assert Q(3,8)<Q(2,5) and 1-high(Q(2,5))+low(Q(3,8))>Q(3,4)
                assert J2(15,16)*4>=3*M and 16*sum(P[1:])>=7*M
                return
            if 'b5'in F or 'd10'in F:
                t='b5'if 'b5'in F else 'd10'
                assert sum(P)-P[F.index(t)]>=400000000
                if 'H4'in F:
                    assert t=='d10'
                    return
                if F[0]in ('D13','D17'):
                    tree(F[0],strong=True)
                    return
            if 'X8'in F:
                tree('X8')
                if 'H3'in F or 'H4'in F or 'i2'in F:return
                if name=='X8+X8+B6':tree('B6')
                if 'D12'in F:tree('D12')
                pair('X8',next(t for t in ('D4','B4','D5','D12','B6','E6','b5','d10')if t in F))
                return
            if 'D8'in F:
                tree('D8')
                if 'D12'in F:
                    tree('D12');return
                assert F[0]=='D8'and 'A1'in F and all(p==P[-1]for t,p in zip(F,P)if t=='A1')
                two_out('D8',[2,3]if 'A5'in F else [1,2])
                return
            if 'B5'in F:
                tree('B5')
                pair('B5','D4'if 'D4'in F else 'E7')
                return
            if 'D5'in F:
                tree('D5')
                t=next(t for t in ('D4','B4','E7')if t in F)
                for u in ('D5','S5'):pair(u,t)
                return
            if 'B6'in F:
                tree('B6')
                pair('B6','D4')
                assert F[-2:]==['D4']*2
                two_out('F6',[len(F)-1,len(F)-2])
                return
            if 'E6'in F:
                tree('E6');pair('E6','D4')
                return
            assert F[0]=='D12'
            tree('D12')
            two_out('D12',[1,2])
        eliminate()
        assert set(data)==used
    if finder:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert seen==set(book)and dst.read_text().splitlines()==left
    assert len(left)==3 and len(seen)==54
    print(22,dict(counts),'removed',len(seen),'remaining',len(left)-1)
if __name__=='__main__':verify()
