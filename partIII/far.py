from fan import *
def lin3(n,B,j,t=0,c0=None):
    # V_j + t a <= b where b=1 (t=0), b=2 (t=1)
    c=Q(j,2)+2+t
    X={1:Q(j,4)-2+Q(t,2),j+1:Q(1)}
    if j+1==n and not B:X[n-1]=X[n]=Q(1,2)
    return row(X,c*low(Q(1,2))-((1+t) if c0==None else c0))
def groups3(eng):
 f=eng.f
 W0,ok=graph(f)
 keys={name(s):s for s in W0}
 def gather(key):
    F=[keys[l]for l in key.split('+')]
    assert ((3,3),)in F
    assert all(t in ok[s]for s,t in combinations(F,2))
    R,sets=prepare(eng,F,[])
    R+=compound(f,F)+strong(f,F)
    return [R+sum(g,[])for g in product(*sets)]
 return gather
def keys3(kind,n):
 return [l.split()[1]for l in (root/('fan'+kind+str(n)+'.tsv')).read_text().splitlines()[1:]if l.startswith('c3')]
def extra3(n,B):
 N=n-1
 g=[[lin3(n,B,N,Q(3,4),high(3))]]+[[lin3(n,B,N-j)]for j in (2,3)]+[[lin3(n,B,N-4),lin3(n,B,N-3,Q(1,2),high(2))]]
 if not B:
    w=g.pop()
    for j in [n-1,n]:
        g.append(w+[row({1:Q(N,4)-2,j:Q(1)},(Q(N,2)+2)*low(Q(1,2))-1)])
 return g

def advance(propose=None):
    path=root/'far.json'
    data={}if propose else json.loads(path.read_text())
    seen=set()
    assert 6-2*low(5)<Q(7,4)
    for n in (29,28,27,26,24):
        N=n-1
        z=Q(N,16)-1
        assert (0<z<Q(1,2) or Q(1,2)<z<low(Q(1,2)) or high(Q(1,2))<z<Q(4,5))
        for kind in 'BD':
            f=Fan(kind,n)
            eng=propose(f) if propose else Engine(f)
            gen=groups3(eng)
            W=keys3(kind,n)
            kept=[]
            total=0
            for k in W:
                label=kind+str(n)+'_'+k
                assert label not in seen
                seen.add(label)
                if propose:
                    L=[]
                    for X in extra3(n,kind=='B'):
                        T=[]
                        for r in gen(k):
                            v,w=eng.cert(r+X,500)
                            if not w:break
                            T.append(w)
                        if not w:break
                        L.append(T)
                    data[label]=L if w else None
                proof=data[label]
                if proof is None:
                    kept.append(k)
                    continue
                G=gen(k)
                E=extra3(n,kind=='B')
                assert len(proof)==len(E)>0 and G
                for X,T in zip(E,proof):
                    assert len(T)==len(G)
                    for r,w in zip(G,T):
                        assert exact(f,r+X,w)
                        total+=1
            dest=root/('far'+kind+str(n)+'.tsv')
            out=('walls\n'+''.join(k+'\n'for k in kept)).encode('ascii')
            if propose:dest.write_bytes(out)
            assert dest.read_bytes()==out
            if n>=28:
                assert not kept
                assert len((root/('fan'+kind+str(n)+'.tsv')).read_text().splitlines())==1+len(W)
            print(kind,n,len(W),'input,',total,'tests,',len(kept),'c3 remain',flush=True)
            if propose:propose.co.cache_clear()
            for fn in [allcaps,addboth,getwall,moves,second]:fn.cache_clear()
    assert set(data)==seen
    if propose:path.write_text(json.dumps(data,separators=(',',':')))
if __name__=='__main__':advance()
