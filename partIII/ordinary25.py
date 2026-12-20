from nine25 import *
def rowsnew():
 for row in (base/'nine25.tsv').read_text().splitlines()[1:]:
    z,f,p=row.split()
    yield z,f.split('+'),list(map(int,p.split(',')))
def hi5(F,P):
 return [max(p,be(t,J2(1,2)))for p,t in zip(P,F)]
def tryord(F,P,i):
 b=choose27(F,P,i)
 b.V=[v for v in b.V if v[1] or 8*v[3]>b.H]
 return b
def high5(F,L,i):
 b=choose27(F,L,i)
 b.V=[v for v in b.V if v[3]>=b.H or v[1]and 2*v[2]<=b.H<=2*v[3]and dict(b.ranges)[b.out[id(v[-1])]]>=12]
 b.V=[v for v in b.V if v[1]or v[3]>=2*b.H or v[2]<=b.H<=v[3]]
 b.normal=[max(y,J2(1,2))for y in b.normal]
 return b
def ordbranches(F,P):
 if 'd9'in F:
    assert sum(P)-P[F.index('d9')]+600000000>M
    return
 if 'a9'in F:
    i=F.index('a9')
    b=tryord(F,P,i)
    b.V=[v for v in b.V if v[1]or v[0]not in [((3,3),),((5,3),)]]
    yield b,False,M-sum(P)+P[i]
    L=[max(p,be(s,J2(9,20)))for p,s in zip(P,F)]
    if sum(L)<M:
        j=next(i for i,s in enumerate(F)if s!='a9')
        assert F[j] in ('D16','D8','X8')
        b=choose27(F,L,j)
        b.V=[v for v in b.V if (v[1] and 20*v[3]>=9*b.H) or 4*v[3]>=5*b.H]
        b.normal=[max(y,J2(9,20))for y in b.normal]
        yield b,True,M-sum(L)+L[j]
    return
 assert 'b5'in F and sum(P)-P[F.index('b5')]+600000000>M
 L=hi5(F,P)
 if sum(L)>=M or 'H4'in F:return
 assert F in [['D16','b5','D4'],['D20','b5']]
 j=F.index('D4')if 'D4'in F else 0
 yield high5(F,L,j),True,M-sum(L)+L[j]
def ordverify(propose=None):
 src=base/'ordinary25.json'
 data={}if propose else json.loads(src.read_text())
 left=(base/'nine25.tsv').read_text().splitlines()[:1]
 # beta^2=(3+sqrt(5))/8, t^2=4-2/beta^2
 assert 2236**2<5000000 and 4-2/Q(5236,8000)>Q(47,50)
 assert J2(47,50)**2>600000000*M
 seen=set();nt=nodes=0;cnt=Counter()
 for z,F,P in rowsnew():
    f='+'.join(F)
    if z!='ordinary'and 'b5'not in F:
        left.append(z+'\t'+f+'\t'+','.join(map(str,P)))
        continue
    assert (z=='all'and 'b5'in F)or(z=='ordinary'and ('a9'in F or 'd9'in F))
    assert f not in seen
    seen.add(f)
    if propose:data[f]=[]
    n=0
    for b,flag,cap in ordbranches(F,P):
        if propose:data[f].append([])
        assert b.check(flag,cap,data[f][n],propose),f
        nodes+=b.cells;nt+=1;n+=1
    assert len(data[f])==n
    cnt[next(s for s in F if s[0].islower())]+=1
 dst=base/'ordinary25.tsv'
 if propose:
    src.write_text(json.dumps(data,separators=(',',':')))
    dst.write_text('\n'.join(left)+'\n')
 assert dst.read_text().splitlines()==left
 assert set(data)==seen and len(left)+len(seen)==126
 print('ordinary and B5',cnt)
 print('trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':ordverify()
