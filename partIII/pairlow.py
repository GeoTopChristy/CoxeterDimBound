from pair25 import *
from refine23 import configure
def rowslo(n):
 for raw in (base/f'force{n}.tsv').read_text().splitlines()[1:]:
    z,f,p=raw.split()
    yield raw,f.split('+'),list(map(int,p.split(',')))

def initial(F,P):return [max(p,333330000)if s=='X8'else p for s,p in zip(F,P)]
def iL(F,P):return [max(p,ic(s)if s!='I2'else min([be(s,J2(3,7))]+[power(s,tuple(map(icY,b)))for b in vectors(s)[1]]))if s!='a2'else p for s,p in zip(F,P)]
def apply7(F,L,i):
 b=choose27(F,L,i)
 b.V=[v for v in b.V if v[3]>b.H]
 b.normal=[max(y,J2(59,100))for y in b.normal]
 return b
def take(F,i):
 return all(t.upper()in qdata for j,t in enumerate(F)if i!=j) and F[i][0]in 'BDAEFX'and int(F[i][1:])>=4
def possible7(F,P):
    L=initial(F,P)
    if sum(L)>=M:return True
    return sum(L)-L[F.index('a2')]+150000000>=M

def tangency(L,F,val,R):
    pos=[i for i,t in enumerate(F)if t in weak]
    for bits in product((0,1),repeat=len(pos)):
        W={i for j,i in enumerate(pos)if bits[j]}
        P=[max(v,val.get(t,[0,0])[int(i in W)])for i,(v,t)in enumerate(zip(L,F))]
        top=sum(P)
        for i in W:
            for j in W:
                if i==j or F[i]=='A7':continue
                r=27 if F[j]=='A7'else 48
                top=max(top,sum(P)-P[i]-P[j]+R[r])
        if top<M:return False
    return True
def runpair(n,fast=None):
    configure()
    def pol(x):return 8*x**3-4*x**2-4*x+1
    R=jointbound()
    assert pol(Q(902,1000))>0 and Q(902,1000)**2<Q(9,11)
    assert J2(46,100)**2>150000000*M
    assert 4-3/Q(85,100)>Q(46,100)
    assert 1414**2<2*1000**2 and Q(1414,3000)*12/(2+Q(1415,1000))**2>Q(46,100)
    assert 1415**2>2*1000**2
    b=nlist(None,'E7')[1]
    assert 1/(3*b[1])==Q(4,9) and Q(4,9)/d2('E7')[1]==Q(1,27)
    path=base/f'pair{n}.json'
    data={}if fast else json.loads(path.read_text())
    dst=base/f'pair{n}.tsv'
    left=(base/f'force{n}.tsv').read_text().splitlines()[:1]
    seen=set();nt=nodes=0;counts=Counter()
    for raw,F,P in rowslo(n):
        if 'a2'not in F:
            left.append(raw);continue
        f='+'.join(F)
        assert f not in seen and F.count('a2')==1 and all(t=='a2'or t[0].isupper()for t in F)
        seen.add(f)
        if fast:data[f]={} if possible7(F,P)else None
        if data[f]is None:
            left.append(raw);continue
        assert possible7(F,P)
        D=data[f];keys=set()
        G=initial(F,P)
        W=[max(p,be(s,J2(59,100)))for p,s in zip(G,F)]
        if sum(W)<M:
            i=0
            if not take(F,i):
                assert fast
                data[f]=None;left.append(raw);continue
            B=apply7(F,W,i);B.compat.clear()
            if fast:D['7']=[]
            if not B.check(True,M-sum(W)+W[i],D['7'],fast):
                assert fast
                data[f]=None;left.append(raw);continue
            nt+=1;nodes+=B.cells;keys.add('7')
        L=iL(F,P)
        val={}
        if sum(L)<M:
            for i,t in enumerate(F):
                if t in F[:i]or not take(F,i)or int(t[1:])>10:continue
                assert all(l==L[i]for s,l in zip(F,L)if s==t)
                if fast:D[t]=[]
                keys.add(t)
                V=[M,M]
                for j,b in enumerate(nlist(None,t)):
                    B=icTree(F,L,i,b);B.compat.clear()
                    if fast:
                        lo=L[i];hi=M-sum(L)+L[i]+1000000;tree=None
                        while hi-lo>10000:
                            c=(lo+hi)//2;cert=[]
                            if B.check(True,c,cert,fast):lo=c;tree=cert
                            else:hi=c
                        D[t].append([lo,tree])
                    c,tree=D[t][j]
                    if tree is None:assert c==L[i]
                    else:
                        assert L[i]<c<=M
                        if not fast:assert B.check(True,c,tree)
                        nt+=1;nodes+=B.cells
                    h=int(j==weak.get(t))
                    V[h]=min(c,V[h])
                assert len(D[t])==j+1
                val[t]=V
        if fast and not tangency(L,F,val,R):
            pass
            data[f]=None;left.append(raw);continue
        assert set(D)==keys and tangency(L,F,val,R)
        counts[(sum(W)<M,sum(L)<M)]+=1
    if fast:
        dst.write_text('\n'.join(left)+'\n')
        path.write_text(json.dumps(data,separators=(',',':')))
    assert set(data)==seen
    assert dst.read_text().splitlines()==left
    print(n,len(seen),'A2 cleared by tree use (label 7, ideal)',counts)
    print('trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':
    for n in [23,22]:runpair(n)
