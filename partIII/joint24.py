from axis24 import *
def cases24(F,P):
 n=int(F[0][1:])
 assert F[0]in ('D12','D16','D17','D20')
 cap=M-sum(P[1:])if F.count('D12')<2 else M//2
 def make():return enhance(F,P,0,cap)
 b,flag=make()
 yield nos(b),flag,cap
 b,flag=make()
 elim={ (12,2,3,12):2,(12,2,4,0):2,(12,1,4,6):1,(16,4,3,0):4,(16,2,3,6):2,(17,3,3,0):3,(17,6,3,0):6,(20,4,3,12):4,(20,4,4,0):4 }
 def keep(v):
    s,m,x,y,Y,g=v
    if len(s)!=1:return True
    i,l=s[0]
    q=b.out[id(g)]
    assert bool(m)==bool(q)
    j=elim.get((n,i+1,l,q))
    if not j or sets[n,j][3]<cap:return True
    if q and dict(b.ranges)[q]!=q:
        assert q==12 and dict(b.ranges)[q]==13
        if any(a<=12 and c>12 and a<=13 for a,c,z,k in outer24(tuple(sorted(t.upper()for t in F[1:])))):return True
    assert Q(j*(1 if l==3 else 2)-2,1)+Q(q,12)==(1 if l==3 else 2)*sets[n,j][0]*sets[n,j][2]**2
    return False
 b.V=[v for v in b.V if keep(v)]
 if n==20:
    for v in b.V:
        if not v[1] and v[0]==((0,7),):
            assert v[3]<=b.H
            v[4][1]=max(v[4][1],690000000)
 b.compat.clear()
 yield b,flag,cap

def verify24j(fast=None):
 setup()
 print('two-wall bounds / 1e9',{k:bound(*k)for k in sets})
 check20()
 src=base/'joint24.json'
 dst=base/'joint24.tsv'
 data={}if fast else json.loads(src.read_text())
 left=(base/'axis24.tsv').read_text().splitlines()[:1]
 seen=set();cnt=Counter();nt=nodes=0
 for raw,F,P in rows24('axis24'):
    if F[0]not in ('D12','D16','D17','D20'):
        left.append(raw);continue
    f='+'.join(F)
    assert f not in seen
    if F.count('D12')==2:assert F==['D12','D12'] and P[0]==P[1]
    seen.add(f)
    if fast:
        data[f]=[]
        for b,flag,cap in cases24(F,P):
            tree=[]
            if not b.check(flag,cap,tree,fast):
                data[f]=None
                break
            data[f].append(tree)
    if data[f]is None:
        left.append(raw);continue
    if not fast:
        assert len(data[f])==2
        for i,(b,flag,cap)in enumerate(cases24(F,P)):
            assert b.check(flag,cap,data[f][i])
            nodes+=b.cells;nt+=1
    cnt[F[0]]+=1
 if fast:
    src.write_text(json.dumps(data,separators=(',',':')))
    dst.write_text('\n'.join(left)+'\n')
 assert set(data)==seen and sum(cnt.values())+len(left)==155
 assert dst.read_text().splitlines()==left
 print('eliminated',cnt)
 print('trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':verify24j()
