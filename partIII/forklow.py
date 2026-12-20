"""Mixed contacts at the two fork leaves give a G2 cusp and an A cycle."""
from seventeen23 import *
from fan import name
import middle26 as mm
import fourlow as fo
from itertools import combinations
def cycle(f):
    r=f.n-2
    assert not f.B and r in (20,21)
    # The last two orthogonal coordinates of sqrt(2) v are the
    # half-sum and half-difference of sqrt(3) and 1, up to exchange.
    assert Q(3+1,4)==1 and 1+low(3)>2
    for i,j in [(6,3),(3,6)]:
        assert ((r+1,i),(r+2,j))in f.W
    # Single contact, solve beta^2=1/C_ii.
    D=[Q(2*j*(r-j),r)for j in range(1,r)]
    assert min(D)==D[0]and Q(1,2)<1/D[0]<(3+low(5))/8
    assert Q(1,4)<1/D[1]<Q(1,2)and min(D[2:-2])>4
    for i,j in combinations(range(1,r),2):
        z=(D[i-1]+D[j-1]+4*Q(i*(r-j),r))/4
        assert z>=1 and (z==1)==(i==1 and j==r-1)
    assert 3*min(D)>4
    # A zero deleted-root contact is a wall in the enumerated list.
    s=((1,3),(r-1,3))
    assert s in f.W and f.cut[s][r]==2
    return row({r:1},low(2*r)-Q(1,2))
def task3(f,k):
    n=f.n;B=f.B
    assert {'3','11'}<=set(k.split('+'))and '1.15'not in k.split('+')
    assert ((1,3),(15,3))in f.W and n-13>=9
    R=walls25(n,B,10)+[multi(n,B,12,w)for w in (0,1)]
    for Y in ts(n,B,2,12,n-1):yield R+Y
def task4(f,k):
    assert f.n==22 and not f.B and {'4','10','1/p'}<=set(k.split('+'))
    # The D8 alternative at 12 has right multiplier >8.4.
    x,y=Q(314,1000),Q(22,77)
    assert 1-x*x/2+x**4/24<Q(1,4)+low(Q(1,2))<Q(1,4)+high(Q(1,2))<1-y*y/2
    assert high(Q(1,2))<Q(3,4)<Q(4,5)<(1+low(5))/4
    X=fo.prep4(f,k)
    yield X+[fo.high4(22,False,8,20,2,2)]
    X+=fo.ball4(22,False,10)
    yield X+[fo.high4(22,False,12,13,Q(42,5),4)]
    for Y in fo.step4(f,12):yield X+Y
    X+=fo.ball4(22,False,14)+[fo.center4(22,False)]
    for j in range(4,9):yield X+[fo.center4(22,False,j=j,t=0,C=1)]
def verifyfork(prop=None):
    src=root/'forklow.json'
    book={}if prop else json.loads(src.read_bytes())
    seen=set();total=Counter();valmin=None
    for n,source,final in [(23,'leaf23',2),(22,'arms22',51)]:
        f=Fan('D',n);e=Engine(f)
        price=cycle(f)
        rows=(root/(source+'.tsv')).read_text().splitlines()
        dest=root/f'fork{n}.tsv'
        left=rows[:1]
        names={name(s):s for s in f.W}
        for raw in rows[1:]:
            t,z,k=raw.split()
            if t!='D' or n==22 and z=='c3':
                left.append(raw);continue
            F=[]if k=='empty'else[names[a]for a in k.split('+')]
            if not any(s in F for s in [((n-1,3),(n,6)),((n-1,6),(n,3))]):
                left.append(raw);continue
            assert ((1,3),(n-3,3))not in F
            if z=='c3':
                G=groups3(e)(k);opts=list(task3(f,k))
            elif z=='c4':
                G=fo.gather4(e,k);opts=list(task4(f,k))
            elif z=='c5':
                assert k in (root/f'fifthD{n}.tsv').read_text().splitlines()
                G=mm.cc.setup(e)(k);opts=[Y for a,Y in mm.c5tasks(t,n,k)]
            else:
                assert len(F)==1
                G=[e.rows(F,[])];opts=[[]]
            key=str(n)+'_'+k
            assert key not in seen and G and opts
            seen.add(key)
            if prop:book[key]=[]
            for j,(X,Y)in enumerate(product(G,opts)):
                L=X+Y+[price]
                if prop:
                    w=prop(f,L,3500)[1]
                    if not exact(f,L,w):w=prop(f,L,35000)[1]
                    book[key].append(w)
                w=book[key][j]
                assert exact(f,L,w),(key,j)
                u=[0]*n;rhs=0
                for ind,weight in w:
                    terms,b=L[ind];rhs+=weight*b
                    for idx,c in terms:
                        for a in range(idx):u[a]+=weight*c
                        if idx==n-1:u[-1]-=weight*c
                B=M*10**8
                val=(2*B*rhs-sum(v*v for v in u))*10**12//(2*B*B)
                assert val>10**12
                valmin=val if valmin is None else min(valmin,val)
                total[n,z]+=1
            assert len(book[key])==j+1
        assert len(left)==1+final
        if prop:dest.write_text('\n'.join(left)+'\n')
        assert left==dest.read_text().splitlines()
        print(n,'removed',len(rows)-len(left),'remaining',final)
    assert set(book)==seen
    if prop:src.write_text(json.dumps(book,separators=(',',':')))
    print('certificates',sum(total.values()),total,'minimum / 1e12',valmin)
if __name__=='__main__':verifyfork()

