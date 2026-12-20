"""At a c5 cusp, two forced spheres. Replays every c5 row from fan."""
from fan import *
if not __debug__:raise RuntimeError('Enable assertions.')
def inputs(kind,n):
    raw=(root/('fan'+kind+str(n)+'.tsv')).read_text().splitlines()[1:]
    return [s.split()[1]for s in raw if s.split()[0]=='c5']
def setup(eng):
    f=eng.f
    W0,ok=graph(f)
    keys={name(s):s for s in W0}
    def gather(key):
        F=[keys[l]for l in key.split('+')]
        assert all(t in ok[s]for s,t in combinations(F,2))
        assert ((5,3),)in F and ((1,6),)in F
        R,sets=prepare(eng,F,[])
        R+=compound(f,F)+strong(f,F)
        return [R+sum(g,[])for g in product(*sets)]
    return gather
def lin(n,B,terms,b):
    # sum c*M + ca*a <= b; constants are a rational multiple of sqrt(3/2)
    N=n-3;X={};u=Q(0)
    for tag,j,c in terms:
        if tag=='a':
            A={3:Q(1,2)};q=Q(1)
        else:
            assert 2<=j<=N and (B or j!=N-1)
            L=Q(j,2)+[Q(4,3),Q(1,3),Q(0)][tag]
            q=L+Q(2,3)
            p=[2,1,0][tag]
            A={j+3:Q(1),3:L/2-Q(4+p*p,3)}
            if p:A[p]=Q(p)
            if j==N and not B:A[n-1]=A[n]=Q(1,2)
        for k,v in A.items():X[k]=X.get(k,0)+v*c
        u+=q*c
    return row(X,min(u*low(Q(3,2)),u*high(Q(3,2)))-b)
def testhigh(n,B,m,k,h,t2):
    L=Q(k-m,2)
    return [lin(n,B,[('a',0,2-h*L),(0,m,h*h*L/2-h+t2/2),(0,k,h)],2*high(t2)),
            lin(n,B,[(0,m,h*L-1),(0,k,1),('a',0,-L)],0)]
def ball(n,B,m):
    assert m in (10,14)
    out=[]
    for j in (0,1,2):
        for k in range(m-3,m+4):
            assert 2<=k<=n-5
            g=[Q(0),Q(1),Q(4,3)][j]+Q(abs(k-m),2)-1
            I=Q(1) if not g else Q(0) if g<0 else min(g,Q(1))
            t=abs(g)
            c=max(2*high(t),I+t/2)
            out.append(lin(n,B,[(j,k,1),('a',0,t)],c))
    return out
def check_diagrams():
    assert high(Q(1,2))+Q(1,4)<1-Q(5,121)
    assert low(Q(1,2))+Q(1,4)>high((5+high(5))/8)
    for r in (7,8,11,12):
        for kind in 'BD':
            f=type('Index',(),dict(B=kind=='B',n=r))()
            # all single attachments to a complete finite B or D
            ds=[2*j for j in range(1,r)]+[r]if f.B else [2*j for j in range(1,r-1)]+[Q(r,2)]*2
            sol=[(j,m)for j,x in enumerate(ds,1)for m,y in [(3,1),(4,2),(6,3)]if x*y==4]
            assert sol==[(1,4),(2,3)]+([(7,3),(8,3)] if r==8 and not f.B else [])
    from central import info
    m,D=info(8)
    assert m[3]==2 and m[8]==1 and D[3][8]==2 and m.count(1)==1
    assert [m[i]for i in [8,7,6,5,4,0]]==[1,2,3,4,5,6]
    print('Cusp extensions and exceptional E8 contact bounds verified')
def stages(kind,n):
    B=kind=='B'
    base=[('8',testhigh(n,B,8,n-3,Q(2),Q(2))),('10',[ball(n,B,10)])]
    base.append(('12',testhigh(n,B,12,n-3,Q(2),Q(4))))
    if kind=='D'and n==23:base.append(('spin',testhigh(n,B,12,13,Q(21,5),Q(4))))
    base.append(('14',[ball(n,B,14)]))
    return base
def extensions(kind,n):
    out=[]
    for tag,opt in stages(kind,n):
        if tag in ('10','14'):
            out.extend(opt[0])
            yield tag,out[:],False
        else:
            for a in opt:yield tag,out+[a],True
def audit(write):
    check_diagrams()
    data=json.loads((root/'fifth.json').read_text(encoding='ascii'))
    for kind in 'BD':
        for n in (22,23):
            f=Fan(kind,n);e=Engine(f);gen=setup(e)
            keys=inputs(kind,n)
            src=data[kind+str(n)]
            assert len(src)==len(keys) and set(src)==set(keys)
            rem=[];C=Counter();num=0
            for k in keys:
                tree=src[k]
                groups=gen(k)
                it=iter(tree)
                for tag,extra,must in extensions(kind,n):
                    item=next(it)
                    if not item:
                        assert not must
                        if tag=='14':rem.append(k)
                        continue
                    assert len(groups)==len(item)
                    for R,w in zip(groups,item):
                        assert exact(f,R+extra,w)
                        num+=1
                    C[tag]+=1
                    if not must:break
                assert not list(it)
            out=root/('fifth'+kind+str(n)+'.tsv')
            s=('walls\n'+''.join(z+'\n' for z in rem)).encode('ascii')
            if write:out.write_bytes(s)
            assert out.read_bytes()==s
            print(kind,n,len(keys),'input, certificates',num,'tests',sorted(C.items()),'remaining',len(rem))
            for fn in [allcaps,addboth,getwall,moves,second]:fn.cache_clear()
if __name__=='__main__':
    import sys
    audit('--tables' in sys.argv)

