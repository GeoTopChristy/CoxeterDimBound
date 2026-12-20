"""The remaining small components of rank 25."""
from rays25 import *
def constants8():
    # A3 short walls
    assert J2(1,3)**2>101000000*M
    assert J2(2,5)**2>101000000*M
    assert J2(47,147)**2>95000000*M
    assert Q(1,8)+low(2)/4>Q(47,100)
    assert Q(1,2)<3-2/Q('.9')**2
    assert Q(1,8)/(Q(3,4)/2)==Q(1,3)
    assert Q(3,8)/(Q(5,4)**2*Q(2,3))==Q(9,25)
    assert Q(9,25)>Q(1,3)
    assert 3*(2*(3+low(5))/8-1)/((3+high(5))/4)>Q(1,2)
    # Unit roots, one-based directions
    a,C,k,_=build('D',8)
    def d(i,j):return Q(k*C[i-1][j-1],C[i-1][7]*C[j-1][7])
    assert Q(C[7][7],k)==4
    assert d(4,4)==Q(1,2)and d(7,7)==Q(4,9)and d(4,7)==Q(1,3)
    assert 2*(1-high(Q(1,18)))**2/(Q(17,18)+Q(2,3))>Q(725,1000)
    a,C,k,_=build('E',8)
    assert Q(C[0][0],k)==8 and Q(4*k*C[5][5],C[0][5]**2)==Q(3,4)
def dclean(F,P):
    i=F.index('D8')
    b=choose27(F,P,i)
    assert dict(b.ranges)[6]==6
    b.V=[v for v in b.V if b.out[id(v[-1])]!=6 or v[0]not in [((6,3),),((7,3),)]]
    return b
def steps8(F,P):
    if F[0]=='X8':
        assert F==['X8']*3+['a1'] and len(set(P[:3]))==1
        b=choose27(F,P,0)
        assert b.exception and dict(b.ranges)[6]==6
        bad(b,((6,3),),6)
        remove(b,[((0,3),)])
        yield b,333340000
        return
    if F[0]in ('A4','E6'):
        assert 'a3'in F and set(F)<=set(['A4','E6','a3','I2'])
        assert sum(P)-P[F.index('a3')]+95000000>=M
        return
    assert F.count('D8')in (2,3)and all(x==300010000 for t,x in zip(F,P)if t=='D8')
    assert sum(P)-600020000+725000000>=M
    # If no pair, at most one of these components has a fork wall.
    yield dclean(F,P),371570000
    price=sum(P)+(F.count('D8')-1)*(371570000-300010000)
    if F[0]=='A8':
        assert F==['A8','D8','D8','a1']
        yield choose27(F,P,0),370000000
        price+=370000000-P[0]
    assert price>=M
def smallrun(prop=None):
    constants8()
    src=base/'small25.json'
    book={}if prop else json.loads(src.read_text())
    seen=set();nt=nodes=0
    left=(base/'rays25.tsv').read_text().splitlines()[:1]
    for F,P in rows25('rays25'):
        f='+'.join(F)
        if int(F[0][1:])>8:
            left.append('all\t'+f+'\t'+','.join(map(str,P)))
            continue
        assert f not in seen
        seen.add(f)
        if prop:book[f]=[]
        i=0
        for b,cap in steps8(F,P):
            if prop:book[f].append([])
            assert b.check(b.exception,cap,book[f][i],prop),(f,i)
            nt+=1;nodes+=b.cells;i+=1
        assert len(book[f])==i
    dst=base/'small25.tsv'
    if prop:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    assert set(book)==seen and len(seen)==8 and len(left)==5
    print('small components removed',len(seen),'trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':smallrun()
