"""Remaining connected 24 rows. Integral replay only."""
from inside24 import *
def left24(B,i,j,h):
    # Left scale 2, G <= 2.  Right displacement h times the old one.
    L=Q(23-i,2);m=Q(i-j,2)
    return combo(24,B,2,('a',2-h*L-2*m),(23,h),(j,2),(i,h*h*L/2-h+2*m-2))
def sumleft24(a,b):
    u,v=a
    y,z=b
    s=Counter(dict(u));s.update(dict(y))
    return tuple(sorted(s.items())),v+z
def high24(B,i,h,last):
    L=Q(23-i,2)
    yield [combo(24,B,0,(23,1),('a',-L),(i,h*L-1))]
    for j in (range(2,6) if last==5 else range(4,9)):
        yield [left24(B,i,j,h)]
def tail24(B):
    yield 'long14',list(high24(B,14,Q(2618,1000),8))
    yield 'middle14',list(high24(B,14,Q(24142,10000),5))
    yield 'long16',list(high24(B,16,2,8))
    D=walls25(24,B,18)
    if B:
        yield 'short16B',[D+q+[left24(B,16,j,1)] for q in step24(B,2,20,21)for j in range(2,6)]
    else:
        yield 'short16D',[D+q+[sumleft24(left24(B,16,j,1),left24(B,16,k,1))]for q in step24(B,2,20,21)for j in range(2,5)for k in range(j,6)]
def close24(prop=None):
    assert high(Q(1,2))<Q(3,4)<(1+low(5))/4
    assert low(2)>Q('1.4142') and (1+low(5))/2>Q('1.618')
    assert Q(1,2)<(1+low(2))/4<(1+high(2))/4<low(Q(1,2))
    assert (1+low(Q(1,2)))**2>Q(8,5) and Q(9,4)>Q(8,5)
    assert Q(10)*(1-Q(5,14))>4
    path=root/'close24.json'
    book={}if prop else json.loads(path.read_text())
    src=(root/'inside24.tsv').read_text().splitlines()[1:]
    assert len(src)==5
    seen=set();tot=Counter()
    for t in 'BD':
        f=Fan(t,24);B=f.B
        e=(prop or Engine)(f);g=groups3(e)
        for line in src:
            typ,z,key=line.split()
            if typ!=t:continue
            assert z=='c3'and {'3','11'}<=set(key.split('+'))and '1.15' not in key
            G=g(key)
            assert G
            name0=t+'_'+key
            assert name0 not in seen;seen.add(name0)
            if prop:book[name0]=[]
            idx=0
            A=walls25(24,B,10)+[multi(24,B,12,w)for w in (0,1)]
            for Y in G:
                for Z in step24(B,2,12,23,False):
                    for a,opts in tail24(B):
                        for q in opts:
                            L=Y+A+Z+q
                            if prop:
                                v,w=e.cert(L,700)
                                if not w:v,w=e.cert(L,5500)
                                assert w,(name0,idx,a,v)
                                book[name0].append(w)
                            assert exact(f,L,book[name0][idx])
                            idx+=1
                            tot[a]+=1
            assert len(book[name0])==idx
            print(name0,idx,flush=True)
    assert seen==set(book)
    if prop:path.write_text(json.dumps(book,separators=(',',':')))
    print('24, connected certificates',tot,'total',sum(tot.values()),'remaining 0')
if __name__=='__main__':close24()
