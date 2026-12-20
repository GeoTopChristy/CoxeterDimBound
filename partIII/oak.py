"""Rank 21 and exceptional singleton, second ideal completion."""
from shortend24 import Short25,Scale,X,high,Q
from pivot import module,base,json

class G21(Short25):
    def __init__(self):Scale.__init__(self,21)
def col21():
    def u(i):return 2-3*X(1)+X(i-1)
    t=2-X(1)
    K=9*t-2*u(8)-u(17)
    return K.le(1),(Q(27,2)*t-3*u(8)-u(13)*Q(1,2)-u(22)).le(Q(1,2)),(57*t-12*u(8)-u(9)-4*u(17)-2*u(22)).le(2*high(2))
def seq(f):
    K,Q0,Q1=col21()
    r=21
    L=f.beginning()+[(2*X(r-1)-X(r-2)-X(r)).ge(),(X(r)-X(r-1)).ge()]
    yield '8',L+f.long(8)
    L.append(K)
    for i in (12,16):
        L+=f.ball(i-2)
        h=2
        A=f.V(i)
        J=L+[(f.G(i,h,6)+A*Q(1,2)).le(2),(f.G(i,h)+2*A).le(4)]
        d=Q(r-i,2)
        for w in ('der',4,5,6,7,8):
            s=((h*d-1)*A+f.V(r)-d*f.a).le(0)if w=='der'else f.G(i,h,w).le(1)
            for num,k in enumerate((Q0,Q1),1):
                yield f'{i}_{w}_{num}',J+[s,k]
        L.append((f.G(i,1,6)+A*Q(1,2)).le(2))
    L+=f.ball(18)
    for j,k in enumerate((Q0,Q1)):
        yield 'end'+str(j),L+[k]

def verify(propose=None):
    from last26 import exact,second26
    from lastc23 import cuts23
    for t in 'BD':
        for h in (1,2):
            assert len(cuts23(module(t+'22'),h))==(1 if t=='B'else 2)
    assert 6*high(2)-8<7*Q(7,100)
    assert Q(2,13)<Q(2,9)<Q(1,4)<Q(2,5)<Q(1,2)
    f=G21()
    src=base/'oak.json'
    book={}if propose else json.loads(src.read_bytes())
    values={}
    for key,L in seq(f):
        assert key not in values and all(1<=i<=21 or i==26 for r,b in L for i,t in r)
        if propose:book[key]=propose(f,L,6200)[1]
        assert exact(f,L,book[key]),key
        values[key]=second26(21,L,book[key])
        assert values[key]>1
    assert len(values)==27 and set(values)==set(book)
    rows=(base/'elm22.tsv').read_text().splitlines()
    assert [s.split()[:2]for s in rows[1:]]==[['all',t+'21+a1']for t in 'BD']
    assert set(json.loads((base/'ash.json').read_bytes()))=={'B21','D21'}
    dst=base/'oak22.tsv'
    if propose:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text(rows[0]+'\n')
    assert dst.read_text().splitlines()==rows[:1]
    print('rank 21 second completion',len(values),'minimum / 1e12',min(values.values())*10**12//1,'case',min(values,key=values.get),'remaining',0)
if __name__=='__main__':verify()
