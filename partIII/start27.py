from end28 import *
import tower
tower.build=lru_cache(None)(tower.build)
qdata.update({'D6':(0,[(12,12),(18,18)]),'D7':(0,[(12,12),(21,21)]),'D12':(0,[(12,12)]),'D13':(0,[(12,12)]),'B6':(0,[(12,12)]),'A12':(0,[(11,12),(20,21),(22,23)])})
def jobs27(ds):
 for F,P,z in jobs30(ds,27):
    P=[max(y,80000000)if s=='i2'else y for s,y in zip(F,P)]
    if z=='low':
        for label,y in [('D8',371570000),('A8',338200000)]:
            if label not in F:continue
            if 'E8'in F and (F.count('E8')!=1 or sum(P)-P[F.index(label)]-P[F.index('E8')]+600000000<M):continue
            P=[max(u,y)if k==label else u for u,k in zip(P,F)]
    if sum(P)<M:yield F,P,z
def stage27(ds):
    for F,P,z in jobs27(ds):
        if z=='low':
            if 'E8'in F:
                if set(F)&{'H3','H4'}:continue
                if F.count('E8')==1 and all(testE(F,P,a,a+1)for a in range(100) if sum(P)+a*a*100000<M):continue
            else:
                assert 'a9'in F or 'd9'in F
                j=J2(9,20)if 'a9'in F else J2(1,2)
                P=[max(p,be(s,j)) for s,p in zip(F,P)]
        if sum(P)<M:yield F,P,z
def option(F,P,z,j):
    s=F[j]
    T=s[0].upper();r=int(s[1:])
    if T=='X':T='E'
    assert s!='E8' and T in 'BDAEF' and r>=4
    if z=='low'and 'E8'not in F:
        assert s[0].isupper()and r<19
        b=alt('a9'if 'a9'in F else 'd9',s)
        return b,True
    out=list(F);out.pop(j)
    lo=list(P);w=lo.pop(j)
    b=End(T,r,out,lo,M-w,'all')
    return b,b.exception
def admissible(F,P,z):
    for j,s in enumerate(F):
        if s in F[:j] or s=='E8'or int(s[1:])<4 or s[0].upper()not in 'BDAEFX':continue
        if z=='low'and 'E8'not in F:
            if not s[0].isupper():continue
        elif any(t.upper()not in qdata for t in F[:j]+F[j+1:]):continue
        yield j
def trial(ds,note=None):
    path=base/'start27.json'
    data={}if note else json.loads(path.read_text())
    seen=set();tot=0;cuts=Counter()
    left=['branch\tforest\tprices_1e9']
    for F,P,z in stage27(ds):
        key=z+':'+'+'.join(F)
        assert key not in seen
        seen.add(key)
        if note:
            data[key]=None
            if len(seen)%100==0:print(len(seen),key,len(left)-1,flush=True)
            for j in admissible(F,P,z):
                b,flag=option(F,P,z,j)
                tree=[]
                if b.check(flag,M-sum(P)+P[j],tree,note):
                    data[key]=[j,tree]
                    break
        if data[key] is None:
            left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
            continue
        j,tree=data[key]
        assert j in admissible(F,P,z)
        if not note:
            b,flag=option(F,P,z,j)
            assert b.check(flag,M-sum(P)+P[j],tree),key
        tot+=b.cells
        cuts[z]+=1
    assert seen==set(data)
    filename=base/'start27.tsv'
    if note:
        filename.write_text('\n'.join(left)+'\n')
        path.write_text(json.dumps(data,separators=(',',':')))
    assert left==filename.read_text().splitlines()
    print(Counter(z for f,p,z in jobs30(ds,27)))
    print(Counter(z for f,p,z in jobs27(ds)))
    print(Counter(z for f,p,z in stage27(ds)))
    print('certified',cuts,tot,'nodes; remaining',len(left)-1)
if __name__=='__main__':trial(table())
