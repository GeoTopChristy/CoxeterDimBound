"""Two extra unit directions when c3 and c11 are both known."""
from last16 import *
def two(b):
    assert b.t=='D'and b.r in (21,22,23)
    for i,k,a,c in [(6,14,Q(2,15),Q(1,5)),(8,16,Q(2,9),Q(1,9))]:
        assert 3*(a+c)==1 and i*a+11*c==3 and 3*(11-i)>0
        d=i*(a+c)**2+(k-i)*c*c
        assert 0<d<1 and d=={6:Q(74,75),8:Q(80,81)}[i]
        u=[(i-1,high(i*a*a/d)),(k-1,high(k*c*c/d))]
        col=[sum(x*row[h]for h,x in u)//1+1 for row in b.K]
        for row,x in zip(b.K,col):row.append(x)
        b.K.append(col+[M+1])
        y=js(d)
        b.Y.append(y)
        b.normal.append(y)
    b.r=len(b.K)
    return b
def both(b):
    for i in (3,11):
        j,=[h for h,v in enumerate(b.V)if v[0]==((i-1,3),)and not v[1]]
        assert 2*b.V[j][2]==2*b.V[j][3]==(i-2)*b.H
        b.Y=list(map(max,b.Y,b.V[j][-2]))
        b.V=[v for h,v in enumerate(b.V)if h==j or b.ok(h,j)]
        b.compat.clear()
    return two(b)

def checkconst():
    # sqrt(45/8)-sqrt(2) between cos(pi/10) and cos(pi/11)
    assert high((5+high(5))/8)<low(Q(45,8))-high(2)
    assert high(Q(45,8))-low(2)<1-Q(22,7)**2/(2*11**2)
    assert 0<low(Q(15,16))-Q(1,2)<high(Q(15,16))-Q(1,2)<Q(1,2)
    assert J2(1,2)**2>171570000*M
    assert 2*(1-high(Q(1,2)))**2*M>171570000
    sets[13,2]=(5,Q(1,2),Q(2,5),619040000,[(1,0,56568),(4,6,82303)])
    assert 2*Q(2,5)==5*Q(2,5)**2
    print('D13 / 1e9',bound(13,2))

def branches(F,P):
    def make():return choose27(F,P,0)
    cap=M-sum(P[1:])
    if F[0]=='D13':
        assert F==['D13','E7','A4','a1'] and cap<619040000
        yield nos(make()),True,cap
        b=make()
        assert dict(b.ranges)[9]==10
        b.V=[v for v in b.V if v[0]!=((1,3),)or b.out[id(v[-1])]!=9]
        yield b,True,cap
        return
    def absence(spin):
        b=make()
        remove(b,[((2,3),)])
        if F[0]=='D23':
            if not spin:nos(b)
            else:remove(b,[((3,4),)])
            if F[1]=='A1':
                assert F[1:]==['A1','A1'] and dict(b.ranges)[6]==6 and dict(b.ranges)[12]==13
                excluded=(6,12) if spin else (6,)
                b.V=[v for v in b.V if v[0]!=((1,3),)or b.out[id(v[-1])] not in excluded]
        return b
    yield absence(False),False,cap
    if F[0]=='D23':
        assert F[1:] in (['A1','A1'],['A2'],['B2'],['I2'])
        yield absence(True),False,cap
        cap=M-171570000
    yield remove(make(),[((10,3),)]),False,cap
    yield both(make()),False,cap

def testtri(prop=None):
    checkconst()
    src=base/'tri25.json'
    book={}if prop else json.loads(src.read_text())
    seen=set()
    nt=nodes=0
    table=(base/'last16.tsv').read_text().splitlines()
    left=table[:1]
    for line in table[1:]:
        z,f,p=line.split()
        F=f.split('+')
        if F[0]!='D13'and (F[0]not in ['D21','D22','D23']or not all(t[0].isupper()for t in F)):
            left.append(line)
            continue
        assert z=='all' and f not in seen
        seen.add(f)
        P=list(map(int,p.split(',')))
        if prop:book[f]=[]
        n=0
        for b,flag,cap in branches(F,P):
            if prop:book[f].append([])
            assert b.check(flag,cap,book[f][n],prop),(f,n)
            nt+=1;nodes+=b.cells;n+=1
        assert len(book[f])==n
    dst=base/'tri25.tsv'
    if prop:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    assert set(book)==seen and len(seen)==11 and len(left)==33
    print('removed',len(seen),'trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':testtri()
