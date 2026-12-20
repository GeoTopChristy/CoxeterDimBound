from start26 import *
def jobs24(ds):
 for F,P,z in jobs30(ds,24):
    P=[max(y,80000000)if s=='i2'else y for s,y in zip(F,P)]
    if z=='low':
        for label,y in [('D8',371570000),('A8',338200000)]:
            if label not in F:continue
            if 'E8'in F and (F.count('E8')!=1 or sum(P)-P[F.index(label)]-P[F.index('E8')]+600000000<M):continue
            P=[max(u,y)if k==label else u for u,k in zip(P,F)]
    if sum(P)<M:yield F,P,z
def stage24(ds):
    for F,P,z in jobs24(ds):
        if z=='low':
            if 'E8'in F:
                if set(F)&{'H3','H4'}:continue
                if F.count('E8')==1 and all(testE(F,P,a,a+1)for a in range(100) if sum(P)+a*a*100000<M):continue
            else:
                assert 'a9'in F or 'd9'in F
                j=J2(9,20)if 'a9'in F else J2(1,2)
                P=[max(p,be(s,j)) for s,p in zip(F,P)]
        if sum(P)<M:yield F,P,z
def next24(ds):
    for F,P,z in stage24(ds):
        P=increase(F,P)
        if P:yield F,P,z
def trial(ds,note=None):
    from crosscheck import choices
    cost=set30(ds)
    raw=residue(24,cost)
    assert raw==sorted(choices(24,cost)) and len(raw)==74269
    print('raw forests independently enumerated',len(raw),flush=True)
    path=base/'start24.json'
    data={}if note else json.loads(path.read_text())
    seen=set();tot=0;cuts=Counter()
    left=['branch\tforest\tprices_1e9']
    for F,P,z in next24(ds):
        key=z+':'+'+'.join(F)
        assert key not in seen
        seen.add(key)
        if note:
            data[key]=None
            if len(seen)%1000==0:print(len(seen),key,len(left)-1,flush=True)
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
    filename=base/'start24.tsv'
    if note:
        filename.write_text('\n'.join(left)+'\n')
        path.write_text(json.dumps(data,separators=(',',':')))
    assert left==filename.read_text().splitlines()
    print(Counter(z for f,p,z in jobs30(ds,24)))
    print(Counter(z for f,p,z in jobs24(ds)))
    print(Counter(z for f,p,z in stage24(ds)))
    print(Counter(z for f,p,z in next24(ds)))
    assert 4*J2(1,3)**2>3*134690000*M and 2*J2(1,3)**2>1707107000*118350000
    assert 2*J2(4,9)**2>1800000000*154000000
    assert (M-down(1,2)-1)**2>85786000*M
    print('certified',cuts,tot,'nodes; remaining',len(left)-1)
if __name__=='__main__':trial(table())
