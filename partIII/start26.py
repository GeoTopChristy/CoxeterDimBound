from reduce27 import *
def jobs26(ds):
 for F,P,z in jobs30(ds,26):
    P=[max(y,80000000)if s=='i2'else y for s,y in zip(F,P)]
    if z=='low':
        for label,y in [('D8',371570000),('A8',338200000)]:
            if label not in F:continue
            if 'E8'in F and (F.count('E8')!=1 or sum(P)-P[F.index(label)]-P[F.index('E8')]+600000000<M):continue
            P=[max(u,y)if k==label else u for u,k in zip(P,F)]
    if sum(P)<M:yield F,P,z
def stage26(ds):
    for F,P,z in jobs26(ds):
        if z=='low':
            if 'E8'in F:
                if set(F)&{'H3','H4'}:continue
                if F.count('E8')==1 and all(testE(F,P,a,a+1)for a in range(100) if sum(P)+a*a*100000<M):continue
            else:
                assert 'a9'in F or 'd9'in F
                j=J2(9,20)if 'a9'in F else J2(1,2)
                P=[max(p,be(s,j)) for s,p in zip(F,P)]
        if sum(P)<M:yield F,P,z
def increase(F,P):
    for j,s in enumerate(F):
        others=F[:j]+F[j+1:]
        ext=any(t[0].islower()for t in others)
        a=min(int(t[1:])for t in others)
        y=P[j]
        if s=='H3':y=max(y,154000000)
        if a>=2:
            if s=='A1':y=max(y,101000000 if ext else 85786000)
            if s=='A2':y=max(y,134690000)
            if s=='A3':y=max(y,151520000)
            if s=='A4':y=max(y,161600000)
            if s=='B2' and ext:y=max(y,118350000)
            if s=='I2':y=max(y,101000000)
            if a>=4 and s in ('B2','I2'):y=max(y,127010000)
        if s in ('A2','B2','I2') and 'a1'in others and all(u=='a1'or int(u[1:])>=4 for u in others):
            y=max(y,101000000 if s=='I2'else 127010000)
        P[j]=y
    n=F.count('E8')
    k=F.count('X8')
    total=sum(P)
    if n>=2:
        assert all(x<=310344827 for x,t in zip(P,F)if t=='E8')
        total+=sum(310344827-x for x,t in zip(P,F)if t=='E8')
    if k>=2 and 'a2'in F:
        assert all(x==268640000 for x,t in zip(P,F)if t=='X8')
        total+=min(268640000+(k-1)*333330000,k*332000000)-k*268640000
    if total<M:return P
def next26(ds):
    for F,P,z in stage26(ds):
        P=increase(F,P)
        if P:yield F,P,z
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
    path=base/'start26.json'
    data={}if note else json.loads(path.read_text())
    seen=set();tot=0;cuts=Counter()
    left=['branch\tforest\tprices_1e9']
    for F,P,z in next26(ds):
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
    filename=base/'start26.tsv'
    if note:
        filename.write_text('\n'.join(left)+'\n')
        path.write_text(json.dumps(data,separators=(',',':')))
    assert left==filename.read_text().splitlines()
    print(Counter(z for f,p,z in jobs30(ds,26)))
    print(Counter(z for f,p,z in jobs26(ds)))
    print(Counter(z for f,p,z in stage26(ds)))
    print(Counter(z for f,p,z in next26(ds)))
    assert 4*J2(1,3)**2>3*134690000*M and 2*J2(1,3)**2>1707107000*118350000
    assert 2*J2(4,9)**2>1800000000*154000000
    assert (M-down(1,2)-1)**2>85786000*M
    print('certified',cuts,tot,'nodes; remaining',len(left)-1)
if __name__=='__main__':trial(table())
