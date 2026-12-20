from ordinary25 import *
def items():
 for raw in (base/'special24.tsv').read_text().splitlines()[1:]:
    z,f,p=raw.split()
    yield raw,z,f.split('+'),list(map(int,p.split(',')))
def parts(z,F,P):
 k=next(s for s in F if s in ('a9','d9','b5'))
 assert (k=='b5')==(z=='all') and F.count(k)==1 and all(s==k or s[0].isupper()for s in F)
 assert 'E8' not in F
 def external(L):
    j=next(i for i,s in enumerate(F)if s!=k)
    assert all(s.upper()in qdata for i,s in enumerate(F)if i!=j)
    return j
 if z=='low':
    if any(s[0]=='H'for s in F):return
    L=[max(p,nine(k,s))if s!=k else p for s,p in zip(F,P)]
    if sum(L)>=M:return
    j=external(L)
    assert F[j] in ('A15','B15','D15','A8','D8','X8')
    for v in nlist(k,F[j]):yield ntree(k,F,L,j,v),True,M-sum(L)+L[j]
    return
 i=F.index(k)
 if k=='a9':
    assert z=='ordinary' and all(s.upper()in qdata for j,s in enumerate(F)if i!=j)
    b=tryord(F,P,i)
    b.V=[v for v in b.V if v[1]or v[0]not in [((3,3),),((5,3),)]]
    yield b,False,M-sum(P)+P[i]
    L=[max(p,be(s,J2(9,20)))for p,s in zip(P,F)]
    if sum(L)<M:
        j=external(L)
        assert F[j] in ('D8','X8','A8')
        b=choose27(F,L,j)
        b.V=[v for v in b.V if (v[1] and 20*v[3]>=9*b.H) or 4*v[3]>=5*b.H]
        b.normal=[max(y,J2(9,20))for y in b.normal]
        yield b,True,M-sum(L)+L[j]
    return
 assert sum(P)-P[i]+600000000>M
 if k=='d9':
    assert z=='ordinary'
    return
 L=hi5(F,P)
 if sum(L)>=M or any(s[0]=='H'for s in F):return
 j=external(L)
 assert F[j]in('D16','D19')
 yield high5(F,L,j),True,M-sum(L)+L[j]
def verify24(propose=None):
 src=base/'nine24.json'
 data={}if propose else json.loads(src.read_text())
 assert 2236**2<5000000 and 4-2/Q(5236,8000)>Q(47,50)
 assert J2(47,50)**2>600000000*M
 dst=base/'nine24.tsv'
 left=(base/'special24.tsv').read_text().splitlines()[:1]
 seen=set();nt=nodes=0;cnt=Counter()
 for raw,z,F,P in items():
    if z=='all' and 'b5'not in F:
        left.append(raw)
        continue
    key=z+':'+'+'.join(F)
    assert key not in seen
    seen.add(key)
    if propose:
        data[key]=[]
        for b,flag,cap in parts(z,F,P):
            b.compat.clear()
            tree=[]
            if not b.check(flag,cap,tree,propose):
                print('left',key,len(data[key]),flush=True)
                data[key]=None
                break
            data[key].append(tree)
    if data[key] is None:
        left.append(raw)
        continue
    n=0
    for b,flag,cap in parts(z,F,P):
        b.compat.clear()
        if not propose:assert b.check(flag,cap,data[key][n]),key
        nodes+=b.cells if not propose else 0
        nt+=1;n+=1
    assert n==len(data[key])
    cnt[(z,next(s for s in F if s[0].islower()),bool(n))]+=1
 if propose:
    src.write_text(json.dumps(data,separators=(',',':')))
    dst.write_text('\n'.join(left)+'\n')
 assert len(seen)==222 and set(data)==seen and left==dst.read_text().splitlines()
 print('cleared by branch, exceptional diagram, tree used',cnt)
 print('trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':verify24()
