"""The eighth direction of D16, with a pure spin wall."""
from weavelow import *

# (left contact, positive gap in the wall pairing) -> i,j,weight
coeff={
 (0,0):[(2,1,3125000),(4,1,3125000),(6,0,3125000)],
 (0,1):[(3,1,423700),(4,1,1258892),(5,1,423700)],
 (1,1):[(7,0,264077),(7,1,72837)],
 (2,1):[(7,1,961538)],
 (4,0):[(1,2,8935382),(2,7,4669622),(7,1,1295154)],
 (4,1):[(1,1,1056524),(7,1,1056524)],
 (6,0):[(1,1,1091776),(4,4,8423853)],
 (6,1):[(1,0,252185),(1,1,285244)],
 (7,0):[(1,0,199408),(1,1,120633),(6,6,4743331)],
 (7,1):[(1,0,121105),(1,1,3880)]}
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def L(i):return [int(j<i)-Q(i,8)for j in range(8)]+[0]*8
def R(i):return [0]*8+[int(j<i)-int(i==7 and j==7)for j in range(8)]
def add(x,y):return [a+b for a,b in zip(x,y)]
def mul(v,x):return [v*a for a in x]
def classify():
    cases=set()
    for k in range(1,8):
        m=dot(L(k),L(k))/2
        assert m==Q(k*(8-k),16)
        assert 2*m>1 or Q(3,4)<2*m<1
        assert 3*m>1
        if Q(3,4)<m<1:continue
        assert k in (1,2,4,6,7)
        cases.add((k,1))
        if k==1:
            assert Q(1,16)<Q(1,4)<m and 1-m>0
        elif k==2:
            assert 1-m==Q(1,4)
        else:cases.add((k,0))
        for j in range(k+1,8):
            w=add(L(k),L(j))
            assert dot(w,w)>2 or (k,j)==(1,7)and dot(w,w)==2
    for k in (3,5):
        for j in range(k+1,8):assert dot(add(L(k),L(j)),add(L(k),L(j)))>2
    cases.update(((0,0),(0,1)))
    assert cases==set(coeff)
    assert max([1]+[Q(2,j)for j in range(1,7)]+[Q(2,3),Q(1,2)])==2
def pair(k,long,i,j):
    assert 1<=i<=7 and 0<=j<=8
    c=L(k)if k else add(L(1),L(7))
    assert dot(c,c)<=2
    gamma=-2*c[7]+2*long
    assert gamma>0 and gamma/4+c[7]/2==Q(long,2)
    a=gamma/dot(L(i),c)
    b=Q(2,j if j!=7 else 6)if j else Q()
    w=add(mul(a,L(i)),mul(b,R(j)))
    assert dot(w,c)==gamma and sum(w[8:])==2*bool(j)
    assert sum(w[:8])==0
    d=2*dot(w,w)
    g=d-1+8*(w[7]-w[8])
    if long:
        t2=16
        t=Q(4)
    elif g==0:
        t2=0
        t=min(Q(2),a,(2*b if j>=7 else b)if j else Q(2))
    else:
        assert g>=-16
        t2=min(Q(16),abs(g))
        t=high(t2)
    z=Q(d-1+t2,2)
    return add(w,[z/4]*8+[0]*8),1+z-t
def estimate(k,long):
    v=[0]*16
    c=0
    for i,j,h in coeff[k,long]:
        assert h>0
        w,t=pair(k,long,i,j)
        f=Q(h,10**8)
        c+=2*t*f
        v=add(v,mul(f,w))
    return (c-2*dot(v,v))*M//1
def verify(fast=None):
    configure()
    classify()
    costs={(k,h):estimate(k,h) for k,h in coeff}
    print('D16 energy / 1e9',costs)
    m=min(costs.values())
    assert m>=713810000
    path=base/'arc16.json'
    book={}if fast else json.loads(path.read_bytes())
    used=set()
    for n in (23,22):
        lines=(base/f'collar{n}.tsv').read_text().splitlines()
        dst=base/f'arc{n}.tsv'
        left=lines[:1];nt=nc=0
        for raw,F,P in rows24('collar'+str(n)):
            if F[0]!='D16':
                left.append(raw)
                continue
            assert raw.startswith('all')and 'a1'not in F
            assert sum(int(s[1:])for s in F)==n
            tag='+'.join(F)
            assert tag not in used
            used.add(tag)
            b,flag,cap=select(F,P,'all',0,0)
            gone(b,drops('D16'))
            if fast:book[tag]=[]
            assert b.check(flag,cap,book[tag],fast),tag
            nt+=1;nc+=b.cells
            if m<cap:
                assert F==['D16','b5','A1']and m+P[1]+pr(Q(1,2))>=M
                assert min(d2('B5'))==2
        if fast:dst.write_text('\n'.join(left)+'\n')
        assert dst.read_text().splitlines()==left and len(left)+nt==len(lines)
        print(n,'removed',nt,'nodes',nc,'remaining',len(left)-1,flush=True)
    assert set(book)==used
    if fast:path.write_text(json.dumps(book,separators=(',',':')))
if __name__=='__main__':verify()
