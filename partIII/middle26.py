from bridge27 import *
from collections import Counter
import fifth as cc
def vec3(n,B,k):
    # coefficients of 1/sqrt2, X1..Xn
    if k=='a':return {0:Q(1),1:-Q(1,2)}
    if k in ('plus','minus'):
        return {0:2+Q(n-1,2),1:2-Q(n-1,4),(n if k=='plus' else n-1):Q(-1)}
    if k==0:return {0:Q(2),1:Q(1)}
    if k=='B':return {0:Q(4),1:Q(2),2:Q(-2)}
    d={0:2+Q(k,2),1:2-Q(k,4),k+1:Q(-1)}
    if k+1==n and not B:d[n-1]=d[n]=Q(-1,2)
    return d
def combo(n,B,lim,*terms):
    P=Counter()
    for k,b in terms:
        for j,x in vec3(n,B,k).items():P[j]+=b*x
    c=P.pop(0,Q(0))
    return row({k:-x for k,x in P.items()if x},c*(low(Q(1,2))if c>=0 else high(Q(1,2)))-lim)
def mid(n,B,i,j,h=2,t2=1,lim=None,k=None):
    if k is None:k=n-1
    L=Q(n-1-i,2);m=Q(i-j,2)
    return combo(n,B,2*high(t2) if lim is None else lim,('a',2-h*L-m),(k,h),(j,Q(1)),(i,h*h*L/2-h+m/2-1+Q(t2,2)))
def midgap(n,B,i,j,h=2,k=None):
    return mid(n,B,i,j,h,0,Q(1),k)
def strongmids(n,B,i):
    ks=[None] if B else ['plus','minus']
    a=[mid(n,B,i,6)]
    L=Q(n-1-i,2)
    for k in ks:yield a+[combo(n,B,0,((n-1 if k==None else k),1),('a',-L),(i,2*L-1))]
    for J in product(range(4,9),repeat=len(ks)):
        yield a+[midgap(n,B,i,j,k=k)for j,k in zip(J,ks)]
def c3tasks(t,n,key):
    B=t=='B'
    S=key.split('+')
    if '11' not in S:
        L=Q(n-1-8,2)
        yield 'eight',[combo(n,B,2*high(2),('a',2-2*L),(n-1,2),(8,2*L-1))]
        return
    if '1.15'not in S:
        U=[multi(n,B,12,w)for w in (0,1)]
        for j,Z in enumerate(strongmids(n,B,12)):
            yield 'twelve'+str(j),U+Z
        return
    if n==26:
        assert B
        for j,X in enumerate(extra3(n,B)):
            if j!=3:
                yield 'early'+str(j),X
            else:
                for k,Z in enumerate(strongmids(n,B,16)):
                    yield 'sixteen'+str(k),X+Z
        return

def lin4(n,B,terms,b):
    X=Counter();u=0
    for l,j,c in terms:
        if l=='a':
            q=1;A={2:Q(1,2)}
        else:
            assert 2<=j<=n-2 and (B or j!=n-3)
            L=Q(j,2)
            q=1+L+l
            A={2:L/2-Q(3+l,2),j+2:Q(1),1:2*l}
            if j==n-2 and not B:A[n-1]=A[n]=Q(1,2)
        for i,k in A.items():X[i]+=k*c
        u+=q*c
    return row(X,u-b)
def high4(n,B,i,k,h=2,t2=2,l=1):
    L=Q(k-i,2)
    return lin4(n,B,[('a',0,2-h*L),(l,i,h*h*L/2-h+Q(t2,2)),(l,k,h)],2*high(t2))
def ball4(n,B,m,l=1):
    out=[]
    for j in [0,1]:
        for k in range(m-3,m+4):
            if k>=n-3:continue
            g=abs(l-j)+Q(abs(k-m),2)-1
            I=Q(1) if not g else Q(0) if g<0 else min(g,Q(1))
            t=abs(g)
            c=max(2*high(t),I+t/2)
            out.append(lin4(n,B,[(j,k,1),('a',0,t)],c))
    return out
def gather4(e,key):
 f=e.f
 W0,ok=graph(f);keys={name(s):s for s in W0}
 F=[keys[s]for s in key.split('+')]
 assert all(t in ok[s]for s,t in combinations(F,2))
 R,sets=prepare(e,F,[])
 R+=compound(f,F)+strong(f,F)
 return [R+sum(g,[])for g in product(*sets)]
def center4(n,B,l=1,i=12,j=6,h=1,t=1,C=None):
 k=n-2
 L=Q(k-i,2);m=Q(i-j,2)
 return lin4(n,B,[('a',0,2-h*L-m),(l,j,1),(l,k,h),(l,i,h*h*L/2-h+m/2-1+Q(t,2))],2*high(t) if C is None else C)
def center5(n,B,l=0,i=12,j=6,h=1,t=1,C=None):
 k=n-3
 L=Q(k-i,2);m=Q(i-j,2)
 return cc.lin(n,B,[('a',0,2-h*L-m),(l,j,1),(l,k,h),(l,i,h*h*L/2-h+m/2-1+Q(t,2))],2*high(t)if C is None else C)
def c4tasks(t,n,key):
    B=t=='B'
    assert {'4','10','1/p'}<=set(key.split('+'))
    L=[]
    for m in (8,12):
        yield 'force'+str(m),L+[high4(n,B,m,n-2,2,2 if m==8 else 4)]
        if n==22 and not B and m==12:
            yield 'spin',L+[high4(n,B,12,13,Q(21,5),4)]
        L=L+ball4(n,B,m+2)
    for j in range(4,9):
        yield 'end'+str(j),L+[center4(n,B),center4(n,B,j=j,t=0,C=1)]
def c5tasks(t,n,key):
    B=t=='B'
    L=[]
    for m in [8,12]:
        if n>=24:
            for j,y in enumerate(cc.testhigh(n,B,m,n-3,Q(2),Q(2 if m==8 else 4))):
                yield 'high'+str(m)+'_'+str(j),L+[y]
        L=L+cc.ball(n,B,m+2)
    for j in range(4,9):
        yield 'end'+str(j),L+[center5(n,B),center5(n,B,j=j,t=0,C=1)]
def previous26(t,n):
    records=[tuple(l.split())for l in (root/f'fan{t}{n}.tsv').read_text().splitlines()[1:]]
    if n in (26,24):
        A=(root/f'far{t}{n}.tsv').read_text().splitlines()[1:]
        assert set(A)<=set(keys3(t,n))
        records=[(z,k)for z,k in records if z!='c3'or k in A]
    if n in (22,23):
        A=(root/f'fifth{t}{n}.tsv').read_text().splitlines()[1:]
        assert set(A)<=set(cc.inputs(t,n))
        records=[(z,k)for z,k in records if z!='c5'or k in A]
    return records
def use26(z,key,n):
    if z=='other':return False
    if z=='c5':return True
    if z=='c4':return {'4','10','1/p'}<=set(key.split('+'))
    assert z=='c3'
    return n==26 or '1.15'not in key.split('+')
def audit26(propose=None):
    path=root/'middle26.json'
    data={}if propose else json.loads(path.read_text())
    assert Q(0)<(Q(7,2)-3)/(4*low(2))<Q(1,2)
    assert Q(3,4)*2>1 and 2*Q(1,2)**2==Q(1,2)
    assert Q(1,2)+low(Q(1,2))>high(Q(4,3))
    assert Q(1,2)+Q(1,2)==1
    seen=set()
    for n in (26,25,24,23,22):
        total=Counter();kept=Counter();cnt=0
        left=['kind\tgroup\twalls']
        for t in 'BD':
            f=Fan(t,n)
            assert ((1,3),(15,3)) in f.W and ((11,3),) in f.W
            e=propose(f)if propose else Engine(f)
            gen3=groups3(e);gen5=cc.setup(e)
            for z,key in previous26(t,n):
                label=t+str(n)+'_'+key
                assert label not in seen and z in ('c3','c4','c5','other')
                seen.add(label);total[z]+=1
                if propose:data[label]=None
                if use26(z,key,n)and (propose or data[label]is not None):
                    if z=='c3':
                        G=gen3(key);tasks=c3tasks(t,n,key)
                    elif z=='c4':
                        G=gather4(e,key);tasks=c4tasks(t,n,key)
                    else:
                        G=gen5(key);tasks=c5tasks(t,n,key)
                    assert G
                    rows=[r+supp for tag,supp in tasks for r in G]
                    assert rows
                    if propose:
                        W=[]
                        for row0 in rows:
                            v,w=e.cert(row0,500)
                            if not w and v>.98:v,w=e.cert(row0,6000)
                            if not w:break
                            W.append(w)
                        else:data[label]=W
                    if data[label]is not None:
                        assert len(rows)==len(data[label])
                        for r,w in zip(rows,data[label]):
                            assert w and exact(f,r,w)
                        cnt+=len(rows)
                        continue
                assert data[label]is None
                kept[z]+=1;left.append(t+'\t'+z+'\t'+key)
            if propose:propose.co.cache_clear()
            for fn in [allcaps,addboth,getwall,moves,second]:fn.cache_clear()
        file=root/f'middle{n}.tsv'
        if propose:file.write_text('\n'.join(left)+'\n')
        assert file.read_text().splitlines()==left
        print(n,'input',total,'tests',cnt,'open',kept,'total remaining',len(left)-1,flush=True)
    assert seen==set(data)
    if propose:path.write_text(json.dumps(data,separators=(',',':')))
if __name__=='__main__':audit26()
