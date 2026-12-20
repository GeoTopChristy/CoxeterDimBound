"""Finite branch of a strict isolated root, outside the single large diagrams."""
from span import *
from pivot import fresh
def floorb(t,u):
    q=min(js(1/(1+4*u*u)),(1-u)*M//1)
    return be(t,q)

def allow(b,v,l,u):
 s,m,x,y,Y,G=v;q=b.out[id(G)]
 a=low(Q(x,b.H));t=high(Q(y,b.H))
 if 2*t*u<1:return False
 if not fails(a*l,t*u):return True
 if not m:return False
 H=dict(b.ranges)[q]
 for (f,),v,w in exts(1):
    if f[0]==0 or 24*v>H or (24*w<q and 24*v+6>H):continue
    if not fails(a*l-high(1+u*u)*f[1],t*u-low(1+l*l)*f[0]):return True
 return False
def subf(b,t,l,u):
 b.V=[v for v in b.V if allow(b,v,l,u)]
 b.compat.clear()
 g=js(1/(1+4*u*u))
 for i,d in enumerate(d2(t)):
    z=max((1-u)*M//1,M-1-root(1/d))
    b.normal[i]=max(b.normal[i],min(g,z))
 return improve(b)
def each():
 for fn in ['brace23','brace22']:
    for raw,F,P in rows24(fn):
        if F[-1]=='a1':yield raw,F,P
def dgrid(N):
 T=[Q(i,N)for i in range(N)if 2*i*i<N*N]+[high(Q(1,2))]
 return list(zip(T,T[1:]))

def scope(F):
    return 'a1' in F and F[0] not in ('B21','D21')
def verify(finder=None):
    configure()
    assert Q(71,100)**2>Q(1,2) and low(Q(1,2))>Q(7,10)
    path=base/'basil.json'
    book={}if finder else json.loads(path.read_bytes())
    keys=set()
    with apply():
        for n in (23,22):
            cnt=Counter()
            total=[0]*4
            for raw,F,P in rows24('brace'+str(n)):
                if not scope(F):continue
                assert F[-1]=='a1' and P[-1]==0
                if 'E8'in F:
                    cnt['forced']+=1;continue
                key=raw.split()[1];assert key not in keys
                keys.add(key);cnt['finite']+=1
                if finder:book[key]=[]
                W={}
                for j,(l,u) in enumerate(dgrid(20)):
                    p=js(l*l/(1+l*l))**2//M
                    U=[max(q,floorb(t,u))for t,q in zip(F[:-1],P)]+[p]
                    if finder:book[key].append([])
                    data=book[key][j]
                    cnt['intervals']+=1
                    def at(i):
                        t=F[i];assert suitable(t)and t!='E8'and i<len(F)-1
                        if t not in W:
                            orig,normal,cap=select(F,P,raw.split()[0],i,0)
                            assert normal and orig.exception
                            W[t]=orig
                        b=subf(fresh(W[t]),t,l,u)
                        return b,dual(b.t,b.r)
                    if finder:
                        for i,t in enumerate(F[:-1]):
                            if sum(U)>=M:break
                            if t in F[:i]or not suitable(t):continue
                            b,f=at(i)
                            v,T=finder(b,True,M-sum(U)+U[i],f,U[i])
                            if v>U[i]:
                                update(F,U,i,v)
                                data.append([i,v,T])
                    else:
                        for i,v,T in data:
                            assert type(i)==type(v)==int and 0<=i<len(F)-1
                            assert sum(U)<M
                            b,f=at(i)
                            ok,C=solve(b,True,v,f,T)
                            assert ok
                            total=list(map(sum,zip(total,C)))
                            update(F,U,i,v)
                    cnt['trees']+=len(data)
                    assert sum(U)>=M,(key,j,U)
                assert len(book[key])==j+1
            print(n,cnt,total,flush=True)
    if finder:path.write_text(json.dumps(book,separators=(',',':')))
    assert set(book)==keys
if __name__=='__main__':verify()

