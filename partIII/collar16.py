"""D16 and a strictly exceptional singleton, ranks 22 and 23."""
from weavelow import *
from last16 import root16,dmetric,dcolumns,bound,low

def columns16(s,j):
    for A,b in dcolumns(0,s,j):
        yield A,b
        if 0 in A:
            yield {i:x for i,x in A.items() if i},b-Q(7,100)*A[0]

from last16 import constraints,Dsel,moves
def extra(s,j):
    K=[r+[0]for r in dmetric(0,s,1)]
    K.append([0]*len(K)+[1])
    b,a,H=variants(s)[j]
    assert a==H==Q(1,4)and max(b)==1
    ext=list(columns16(s,j))
    for o,p in product(moves('D16',Dsel,1),moves(s,(b,a,H),17)):
        ext.append(constraints([r for r in (o,p,(21,Q(1,4),Q(1,4)))if r]))
    return K,ext

def total(s,j,weights,withA=False):
    K,L=extra(s,j)if withA else (dmetric(0,s,1),list(columns16(s,j)))
    v=[Q(0)]*len(K)
    z=0
    for i,h in weights:
        assert type(i)==type(h)==int and 0<=i<len(L) and h>=0
        row,c=L[i]
        t=Q(h,10**8)
        for l,x in row.items():
            assert x>=0
            v[l]+=x*t
        z+=2*t*c
    return (z-sum(K[i][j]*a*b for i,a in enumerate(v)if a for j,b in enumerate(v)if b))*M//1

def tasks(F,P):
    b,w,c=select(F,P,'all',0,0)
    assert w and P[-1]==0 and P[0]>=587880000 and sum(P[1:])>=240000000
    gone(b,drops('D16'))
    if F==['D16','F4','A1','a1']:
        yield b,w,739000000
        assert Y>=101000000 and P[1]+Y+739000000>M
        b,w,c=select(F,P,'all',1,0)
        gone(b,drops('F4'))
        yield b,w,M-739000000-P[2]
        assert cross('F4',0,0,Q(1,4))==Q(1,4)
        assert cross('F4',0,3,Q(1,4))==Q(1,2) and pr(Q(3,4))+739000000>M
    else:
        yield b,w,c
    # With a spin wall and a finite exceptional object.
    c=M-55720000-sum(max(v,be(s,J2(1,2)))for s,v in zip(F[1:-1],P[1:-1]))
    if c>P[0]:
        assert c<688850000
        b,w,_=select(F,P,'all',0,0)
        b.V=[v for v in b.V if v[3]>=b.H and (v[1] or v[0]!=((3,3),))]
        b.normal=[max(y,J2(1,2))for y in b.normal]
        b.compat.clear()
        yield b,w,c

def verify(prop=None,fast=None):
    configure()
    root16()
    assert bound(16,2)>=619910000
    v=Q(415,1000)
    assert Q(58788,100000)+Q(24,100)+v*v>1 and v<Q(2,3)
    assert Q(24,100)+v*v+2*(1-v)**2>1
    assert (6*high(2)-8)/7<Q(7,100)
    path=base/'collar16.json'
    book={} if prop else json.loads(path.read_bytes())
    S=set()
    prices={}
    more=set()
    count=0
    for n in (23,22):
        src=base/f'weave{n}.tsv'
        dst=base/f'collar{n}.tsv'
        top=src.read_text().splitlines()
        left=top[:1]
        nt=nc=removed=0
        for raw,F,P in rows24('weave'+str(n)):
            if F[0]!='D16' or F[-1]!='a1':
                left.append(raw)
                continue
            assert raw.startswith('all') and sum(int(s[1:])for s in F)==n
            tag='+'.join(F)
            assert tag not in S
            S.add(tag)
            removed+=1
            if prop:book[tag]=[]
            m=0
            for b,w,c in tasks(F,P):
                if prop:book[tag].append([])
                assert b.check(w,c,book[tag][m],fast),(tag,m,c)
                nt+=1;nc+=b.cells;m+=1
            assert len(book[tag])==m
            if 'H3'in F or 'H4'in F:continue
            s=F[1]
            if s not in prices:
                size=len(variants(s))
                if prop:book[s]=[prop(dmetric(0,s,1),list(columns16(s,j)),1500)[1] for j in range(size)]
                assert len(book[s])==size and size
                prices[s]=min(total(s,j,row)for j,row in enumerate(book[s]))
                count+=size
            if prices[s]+sum(P[2:])>=M:continue
            assert F[2:]==['A1','a1']and s in ('D4','F4')and P[2]==71796769
            assert prices[s]+Y>=M and 267000000+sum(P)>M
            for j,row in enumerate(book[s]):
                if total(s,j,row)+P[2]>=M:continue
                k=s+'plus'+str(j)
                if prop:book[k]=prop(*extra(s,j),1500)[1]
                assert total(s,j,book[k],True)>=M
                more.add(k)
                count+=1
        if prop:dst.write_text('\n'.join(left)+'\n')
        assert left==dst.read_text().splitlines() and len(left)+removed==len(top)
        print(n,'removed',removed,'trees',nt,'nodes',nc,'remaining',len(left)-1,flush=True)
    assert set(book)==S|set(prices)|more
    if prop:path.write_text(json.dumps(book,separators=(',',':')))
    print('dual certificates',count,prices)
if __name__=='__main__':verify()
