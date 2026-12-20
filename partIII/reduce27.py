from start27 import *
def rows27():
    for line in (base/'start27.tsv').read_text().splitlines()[1:]:
        z,f,p=line.split()
        yield z,f.split('+'),list(map(int,p.split(',')))
def inc(F,P):
    for j,s in enumerate(F):
        others=F[:j]+F[j+1:]
        if all(int(t[1:])>=4 for t in others):
            if s in ('A2','B2','I2'):P[j]=max(P[j],127010000)
            if s=='A3':P[j]=max(P[j],151520000)
            if s=='H3':P[j]=max(P[j],145890000)
            if s=='A1'and any(x[0].islower()for x in others):P[j]=max(P[j],101000000)
        if s in ('A2','B2','I2') and 'a1'in others and all(u=='a1'or int(u[1:])>=4 for u in others):
            P[j]=max(P[j],101000000 if s=='I2'else 127010000)
        if F==['D17','A6','A4'] and s=='A4':P[j]=max(P[j],161600000)
    if F.count('E8')>=2:
        assert all(x<=310344827 for x,t in zip(P,F) if t=='E8')
        assert sum(310344827 if t=='E8'else x for x,t in zip(P,F))>=M
        return
    if F.count('X8')>=2:
        assert P[F.index('X8')]==268640000 and 'a2'in F
        n=F.count('X8')
        assert all(x==268640000 for x,t in zip(P,F) if t=='X8')
        assert sum(P)-n*268640000+min(268640000+(n-1)*333330000,n*332000000)>=M
        return
    if sum(P)<M:return P
qdata['D16']=(0,[(12,12)])
def choose27(F,P,j):
    s=F[j]
    out=list(F);out.pop(j);lo=list(P);w=lo.pop(j)
    return End(s[0].upper()if s[0]!='X'else 'E',int(s[1:]),out,lo,M-w,'all')

def alt18(k,F,P):
    b=choose27(F,P,0)
    j=J2(9,20)if k=='a9'else J2(1,2)
    b.normal=[max(j if b.a[i]*b.C[i][i] in (2*b.k,4*b.k) or 3*b.a[i]*b.C[i][i]==4*b.k else J2(1,2),u)for i,u in enumerate(b.normal)]
    H=b.H
    def ok(v):
        support,m,x,y,Y,f=v
        if not m:return y>=(5 if k=='a9'else 2)*H
        if y>=2*H:return True
        q=b.out[id(f)]
        U=dict(b.ranges)[q]
        for a,h in ([(9,9),(18,18),(16,36)]if k=='a9'else [(10,10)]):
            if 20*x<=h*H<=20*y and 20*U>=a*24 and (20*q<=a*24 or 20*U>=(a+5)*24):return True
        return False
    b.V=list(filter(ok,b.V))
    return b
def small27(b):
    j=next(i for i,v in enumerate(b.V)if v[0]==((1,3),)and b.out[id(v[-1])]==6)
    b.normal=list(map(max,b.normal,b.V[j][-2]))
    b.V=[v for i,v in enumerate(b.V)if i==j or b.ok(i,j)]
    b.compat.clear()
    for i in range(2,b.r+1):
        b.normal[i-1]=max(b.normal[i-1],down(b.r if b.t=='D' and i==b.r-1 else i,8)*93//200)
    b.normal[7]=max(b.normal[7],750000000)
def long27(b,u):
    for i in range(2,b.r+1):
        j=b.r if b.t=='D' and i==b.r-1 else i
        b.normal[i-1]=max(b.normal[i-1],down(j)*(100-u)//400)
    return b
def nospin(b):
    assert b.t=='D' and b.r==16
    b.V=[v for v in b.V if v[1] or v[0]not in (((14,3),),((15,3),))]
    return b
def constants():
    spin(16)
    _,E,k,_=build('E',8)
    def dot(i,j):return Q(k*E[i][j],E[i][6]*E[j][6])
    assert [dot(i,j)for i,j in [(0,0),(1,1),(0,1),(7,7),(6,6),(7,6)]]==[Q(1,2),Q(7,16),Q(7,16),Q(4,9),Q(1,4),Q(1,4)]
    assert Q(9,29)*M>310344827
    assert (1-high(Q(2,27)))**2*27/43>Q('.332')
    assert J2(2,5)**2>127010000*M
    assert 3*J2(1,3)**2>2*151520000*M
    assert 8*J2(1,3)**2>5*161600000*M
    assert J2(4,9)**2>145890000*M
    assert J2(1,3)**2>101000000*M
    assert 4*J2(1,3)**2>3*134690000*M
    assert J2(43,44)**2+300010000*M>M*M and J2(5,6)**2+587880000*M>M*M
    assert Q('.62')**2*12>(1+high(1+Q('.38')**2))**2
    assert Q('.106')**2>Q('.01111') and 2*Q('.106')/(1-Q('.106')**2)<Q('.215')
    assert Q('.025')**2>Q('.00059') and 2*Q('.025')/(1-Q('.025')**2)<Q('.051')
    assert high(Q(2,5))/(1+Q(down(3,5),M))<1-high(Q(3,8))
def cases27(z,F,P):
    T,*out=F
    cap=M-sum(P[1:])
    def make():return choose27(F,P,0)
    if z=='low' and out in (['a9'],['d9']):
        assert T in ('B18','D18')
        yield alt18(out[0],F,P),True,cap
        return
    if set(F)&{'a10','d10'}:
        j=next(i for i,x in enumerate(F)if x in ('a10','d10'))
        assert 'A1'in F and sum(P)-P[F.index('A1')]+127010000>=M
        b=choose27(F,P,j)
        b.V=[v for v in b.V if v[1]or 8*v[3]>3*b.H]
        yield b,False,M-sum(P)+P[j]
        return
    if 'E8'in F:
        assert z=='low' and F.count('E8')==1 and 'a1'in F
        def init():
            b=make();trim(b,F);return b
        if T=='D16':
            assert sum(P[2:])>=130070000 or out==['E8','I2','a1']
            yield init(),True,cap
            return
        assert F in [['D17','E8','A1','a1'],['D18','E8','a1']]
        b=init();small27(b)
        yield b,True,cap
        assert sum(P)+40**2*100000>=M
        for a in range(0,40,3):
            if sum(P)+a*a*100000>=M:break
            yield long27(init(),a+3),True,cap-a*a*100000
        return
    if T=='D16':
        if out==['A6','A4','a1']:
            assert sum(P)>=999410000 and P[0]+P[1]+161600000>=M
            return
        if out==['D8','I2','a1']:
            assert sum(P)>=988890000 and P[0]+P[1]+127010000>=M
        else:assert set(out)&{'a3','a11','d11'}
        yield nospin(make()),True,cap
        return
    r=int(T[1:])
    assert r in (24,25,26) and T[0] in 'BD'
    if T=='B24'and out==['a3'] or T=='B25'and out in (['b2'],['i2']):
        target=850000000 if r==24 else 861100000
        b=make()
        yield b,b.exception,target
        yield single(rm34(make())),b.exception,cap
        yield para(rm34(make())),b.exception,cap
        return
    b=make()
    yield b,b.exception,cap
def reduce27(propose=None):
    constants()
    path=base/'reduce27.json'
    data={}if propose else json.loads(path.read_text())
    seen=set();tot=0;tests=0;cuts=Counter()
    left=['branch\tforest\tprices_1e9']
    for z,F,P in rows27():
        key=z+':'+'+'.join(F)
        assert key not in seen
        seen.add(key)
        P=inc(F,P)
        todo=list(cases27(z,F,P)) if P else []
        if propose:
            data[key]=[[]for _ in todo]
            for (b,flag,c),tree in zip(todo,data[key]):
                if not b.check(flag,c,tree,propose):
                    data[key]=None
                    break
        if data[key] is None:
            assert P and todo
            left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
            continue
        assert len(todo)==len(data[key])
        for (b,flag,c),tree in zip(todo,data[key]):
            if not propose:assert b.check(flag,c,tree),key
            tot+=b.cells;tests+=1
        cuts['tree' if todo else 'direct']+=1
    assert seen==set(data) and len(seen)==87
    filename=base/'reduce27.tsv'
    if propose:
        filename.write_text('\n'.join(left)+'\n')
        path.write_text(json.dumps(data,separators=(',',':')))
    assert left==filename.read_text().splitlines()
    print('27, starting',len(seen),'certified',cuts,tests,'tests',tot,'nodes, remaining',len(left)-1)
if __name__=='__main__':reduce27()
