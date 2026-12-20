"""Wall comparisons at the E8 cusp of D17 through D19."""
from weavelow import *
from reduce26 import super17
from joint25 import normvec,low
from arc16 import dot,add,mul

def arms(n,i):return [int(j<i)-Q(i,n)for j in range(n)]+[0]*8
def right(n,i):return [0]*n+[int(j<i)-int(i==7 and j==7)for j in range(8)]
def cases(n):
    assert 9<=n<=11
    for k in range(n):
        x=Q(k*(n-k),2*n)if k else Q(1)
        if k:
            assert dot(arms(n,k),arms(n,k))/2==x
            assert 2*x>1 or Q(3,4)<2*x<1
            assert 3*x>1
            for j in range(k+1,n):
                w=add(arms(n,k),arms(n,j))
                assert dot(w,w)>2 or (k,j)==(1,n-1)and dot(w,w)==2
        if x>1 or Q(3,4)<x<1:continue
        if k!=1:yield k,0
        yield k,1
def make(n,k,long,i,j):
    assert 0<i<n and 0<=j<=8
    c=arms(n,k)if k else add(arms(n,1),arms(n,n-1))
    assert (k or n)==-n*c[n-1]
    a=Q((k or n)+long*n,dot(c,arms(n,i)))
    b=Q(n,j if j!=7 else 6)if j else Q()
    w=add(mul(a,arms(n,i)),mul(b,right(n,j)))
    assert sum(w[:n])==0 and sum(w[n:])==n*bool(j)
    assert dot(c,w)==(k or n)+long*n
    d=dot(w,w)/n
    g=d-1+2*(w[n-1]-w[n])
    if long:tt=2*n;t=high(tt)
    elif g!=0:
        assert g>=-2*n
        tt=min(abs(g),2*n);t=high(tt)
    else:tt=0;t=min(n,a,(2*b if j>=7 else b)or n)*high(Q(1,2*n))
    z=Q(d-1+tt,2)
    return add(w,[z]*n+[0]*8),1+z-t
def dual(n,k,h,L):
    v=[0]*(n+8);price=0
    for i,j,w in L:
        assert type(w)==int and w>0
        a,c=make(n,k,h,i,j)
        f=Q(w,10**8)
        price+=2*f*c
        v=add(v,mul(f,a))
    return (price-dot(v,v)/n)*M//1

def triplet(t):
    common=[(0,0,3,20781132),(1,16,0,20905671),(3,0,5,40508099),(8,10,0,51871723)]
    if t=='D5':
        common=[(0,0,3,21013300),(0,0,5,109637),(1,16,0,17180403),(3,0,4,28256106),(3,0,5,28146470),(8,10,0,48891508)]
    z=0;u=[0]*17;v=[0]*5
    for i,j,l,h in common:
        w=normvec(17,3,i,j)if i or j else [0]*17
        a=[int(k<l)-int(k==4 and l==4 and t=='D5')for k in range(5)]
        if l:
            a=mul(Q(1,sum(a[:4])),a)
            assert sum(a[:4])==1
        r=dot(w,w)+2*dot(a,a)
        assert 0<r<1
        f=Q(h,10**8)
        z+=2*f*(1-high(1-r))
        u=add(u,mul(f,w));v=add(v,mul(f,a))
    b=Q(17303261,10**8)if t=='B5'else Q()
    z+=2*b*(low(2)-1)
    return (z-dot(u,u)-2*dot(v,v)-b*b-2*high(2)*v[0]*b)*M//1

def verify(propose=None,fast=None):
    configure()
    path=base/'turn17.json'
    book={}if propose else json.loads(path.read_bytes())
    used=set()
    def dualcase(n,k,h):
        key='%d_%d_%d'%(n,k,h)
        if propose:book[key]=propose(n,k,h)
        used.add(key)
        return dual(n,k,h,book[key])
    main={}
    for n in range(9,12):
        vals={(k,h):dualcase(n,k,h)for k,h in cases(n)}
        if n==9:
            assert vals.pop((3,0))>=657150000
            assert 657150000+2*pr(Q(1,2))>=M
        main[n]=min(vals.values())
        print(n+8,'costs',vals)
    print('triple B5 D5',triplet('B5'),triplet('D5'))
    assert min(triplet(t)for t in ('B5','D5'))>=M
    for N in (23,22):
        top=(base/f'arc{N}.tsv').read_text().splitlines()
        dst=base/f'turn{N}.tsv'
        left=top[:1];cnt=Counter();nt=nc=0
        for raw,F,P in rows24('arc'+str(N)):
            tag='+'.join(F)
            if F[0]not in ('D17','D18','D19')or (not propose and tag not in book):
                left.append(raw);continue
            n=int(F[0][1:])-8
            b,w,cap=select(F,P,'all',0,0)
            assert raw.startswith('all')and sum(int(s[1:])for s in F)==N
            gone(b,drops(F[0]))
            if propose:
                if cap>main[n]or not b.check(w,cap,tree:=[],fast):
                    left.append(raw);continue
                book[tag]=[tree]
            else:assert b.check(w,cap,book[tag][0])
            assert cap<=main[n] and tag not in used
            used.add(tag);nt+=1;nc+=b.cells
            need=n==9 and len(F)==2 and F[1][0].isupper()
            if need:
                s=F[1]
                assert s in ('A5','B5','D5','B6','E6')
                b=super17(choose27(F,[657150000,P[1]],1))
                if s=='B5':gone(b,[(((3,3),),0)])
                if s=='D5':gone(b,[(((3,3),(4,3)),0)])
                if propose:book[tag].append([])
                assert b.check(True,342850000,book[tag][1],fast),s
                nt+=1;nc+=b.cells
            assert len(book[tag])==1+int(need)
            cnt[F[0]]+=1
        if propose:dst.write_text('\n'.join(left)+'\n')
        assert dst.read_text().splitlines()==left and len(left)+sum(cnt.values())==len(top)
        print(N,'removed',cnt,'trees',nt,'nodes',nc,'remaining',len(left)-1,flush=True)
    assert set(book)==used
    if propose:path.write_text(json.dumps(book,separators=(',',':')))
if __name__=='__main__':verify()
