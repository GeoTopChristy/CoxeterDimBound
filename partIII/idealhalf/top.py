"""Isolated A1 over affine D24. Check both parts by rational arithmetic.
Run with Python 3.10+ next to double.py, double.json and top.json."""
from pathlib import Path
import json
import double as d
from double import F, e, lin, mul, summ, sub, inner, dot, up, down, walls, vertices
if not __debug__:raise RuntimeError('Enable assertions')
weights,edits=json.loads(Path(__file__).with_suffix('.json').read_text())
def first():
    # Row = constant + linear terms on (u,v_1,...,v_24), v_i=sqrt(2)*x_i.
    one,u=e[:2]
    a=mul(F(1,2),sub(one,u))
    C=mul(2,summ([one,u]))
    B=lin((3,one),(1,u),(-2,e[2]))
    V={j:lin((1,C),(F(j,2),a),(-1,summ(e[2:j+2])))for j in range(2,25)}
    T=[mul(-1,u)]+[sub(e[j+1],e[j])for j in range(2,25)]
    T.extend([mul(-1,summ(e[24:])),sub(summ(e[1:4]),one),sub(V[8],one),
              lin((1,B),(2,a),(-2*up(2),one))])
    assert len(T)==28
    def tests():
        yield '8',lin((-14,a),(15,V[8]),(2,V[24]),(-2*up(2),one))
        for name,m,k,h in [('12',12,24,2),('16',16,24,2),('16E',16,17,6),('20',20,24,2)]:
            L=F(k-m,2)
            yield name,lin((h*L-1,V[m]),(1,V[k]),(-L,a))
            for n in range(2,11):
                D=F(m-n,2)
                yield name,lin((2-h*L-D,a),((h*h*L+D)/2-h-1,V[m]),(h,V[k]),(1,V[n]),(-1,one))
        yield 'end',sub(V[24],one)
    stats={}
    for (name,r),cs in zip(tests(),weights,strict=True):
        assert all(type(t)==int and t>=0 for t in cs)
        w=summ([r]+[mul(F(t,10**8),v)for t,v in zip(cs,T,strict=True)])
        den=w[1]**2+2*dot(w[2:],w[2:])
        assert w[0]>0 and w[0]**2>den>0
        stats.setdefault(name,[]).append(w[0]**2/den)
    for name,L in stats.items():
        print(name,len(L),'energy x 10^9 floor',min(L)*10**9//1)
    assert sum(map(len,stats.values()))==42

# In the D25 chart the maximum is p/sqrt(2), in units of 1 (not a stored root).
p=(2,1,1)+(0,)*23
def upper(W,b):
    return lin((F(1,2),W),(-F(b,2),p))
def known(i,m):
    assert type(i)==int
    if i<0:
        assert -i<=m
        return mul(-F(1,2),walls[-1-i])
    v=d.vertex(i,m)
    return mul(F(1,v[0]),lin((1,v),(-up(F(-inner(v,v),2)),p)))
def second():
    assert inner(p,p)==-2 and list(p)==vertices[3]
    assert [inner(p,v)for v in walls[:26]]==[-2]+[0]*25
    d.used.clear()
    d.rank25(walls[1:26])
    # Verify the labelling of all contacts with the affine diagram and each other.
    for i,j in enumerate((0,10,14,24),25):
        assert [inner(walls[i],v)for v in walls[:25]]==[-4*int(k==j)for k in range(25)]
        for t,R in enumerate((2,1,1,2)[:i-25],25):
            S=(2,1,1,2)[i-25]
            assert inner(walls[i],walls[t])==4*F(R*R+S*S-F(abs(j-(0,10,14,24)[t-25]),2),R*S)
    patches={(m,l):v for m,l,v in edits}
    assert len(patches)==len(edits)==6
    assert F(5657,1000)**2>32 and F(501,1000)>F(1,2)
    assert F(9,4)**2>25*F(3,4)/4>F(7,4)**2
    assert F(3,2)**2<25*F(1,2)/4<4
    stats={23:[],26:[],27:[]}
    for m,(ids,j,old)in enumerate(d.proof,29):
        assert len(ids)==len(set(ids))==29 and all(type(i)==int and 0<=i<m for i in ids)
        assert j in stats
        B=[walls[i]for i in ids]
        assert [[inner(x,y)for x in B]for y in B]==d.gram
        new,data=d.frame(B,m==29)
        if j!=23:assert list(new[0])in walls[:m]
        assert list(new[(23,26,27).index(j)])==walls[m] and walls[m]not in walls[:m]
        for l,(r,w)in enumerate(zip(d.cuts(j,*data,upper=upper),old,strict=True)):
            w=patches.pop((m,l),w)
            assert all(type(c)==int and c>=0 for i,c in w)
            z=summ([r]+[mul(F(c,10**14),known(i,m))for i,c in w])
            gap=-inner(z,z)
            assert z[0]>0 and gap>0,(m,j,l,z[0],gap)
            stats[j].append(gap)
    assert not patches
    for j,v in stats.items():
        print('root',j,'tests',len(v),'min gap x 10^12 floor',min(v)*10**12//1)
    rows=[];hs=[]
    for i in d.last:
        v=d.vertex(i,len(walls))
        h=d.isqrt(-inner(v,v))
        assert h*h==-inner(v,v)
        rows.append((v[0]-h,*v[1:]))
        hs.append(h)
    w=d.solve(list(zip(*[q[1:]for q in rows])),range(24,-1,-1))
    target=(70,*range(24,-1,-1))
    assert min(w)>0 and summ(mul(c,q)for c,q in zip(w,rows))==target
    L=dot(w,hs)
    assert F(2,5)<L<F(41,100)
    result=lin((1,target),(L,e[0]),(-L*up(F(1,2)),p))
    assert result[0]>0 and -inner(result,result)>3
    print('verified',len(walls),'walls and',len(d.used),'finite vertices')
    print('final L',L,'gap x 10^12 floor',-inner(result,result)*10**12//1)
if __name__=='__main__':
    first()
    second()
