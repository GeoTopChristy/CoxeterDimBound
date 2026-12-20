"""Remaining D16 rows in rank 25, including an exceptional singleton."""
from joint25 import *
Dsel=next(x for x in variants('D16') if x[0][1]==1 and x[1]==Q(1,4))
@lru_cache(None)
def dmetric(n,s,w):
 o=metric(0,s,1)
 K=[[0]*(len(o)+16)for _ in range(len(o)+16)]
 for i,r in enumerate(o):
    for j,v in enumerate(r):
        K[i+(16 if i else 0)][j+(16 if j else 0)]=v
 assert w==1 and n==0
 K[0][0]=Q(1)
 for i,r in enumerate(vectors('D16')[0]):
    for j,v in enumerate(r):
        K[i+1][j+1]=high(v)/w
 return K
def dcolumns(n,s,j):
 # S and spin at indices 1 and 7+9, directions normalized
 yield {1:high(Q(1,2))},1-high(Q(1,2))
 yield {7:high(Q(7,32)),9:high(Q(9,32))},1-Q(1,4)
 for i in range(1,17):
    d=moves('D16',Dsel,1)[i]
    yield constraints([d])
 b,a,H=variants(s)[j]
 for i,u in enumerate(b,17):
    y=js(min(Q(1,2),Q(1,4)/u)) if a==Q(1,4) else J2(1,2)
    yield {i:1},Q(y,M)
 for k in product(moves('D16',Dsel,1),moves(s,(b,a,H),17)[1:]):
    A=[a0 for a0 in k if a0]
    if a==H:
        yield constraints(A)
        continue
    t=sum(d for i,d,z in A)
    yield {**{i:high(d)for i,d,z in A},0:t/2},t/2
    if H is None or t>=2:continue
    i,d,z=k[-1];tu=t-d+d*H/a
    C={i:high(d)for i,d,z in A}
    C[i]=high(d*H/a)
    rhs=[]
    if t<1:rhs.append(1-high(1-t))
    if t<=1<=tu:rhs.append(1-min([Q(1,2),high(z*H/a)]+[high(x[2])for x in A[:-1]]))
    if tu>1:
        g=max(0,t-1)
        U=min(Q(1),tu-1)
        y=max(g,min(U,Q(1,4)))
        rhs.append(1+y-high(y))
        C[0]=(tu-1+U)/2
    yield C,min(rhs)

def evald(s,j,weights):
    L=list(dcolumns(0,s,j))
    K=dmetric(0,s,1)
    v=[Q(0)]*len(K)
    z=0
    for i,h in weights:
        assert type(i)==type(h)==int and 0<=i<len(L)and h>=0
        r,c=L[i]
        t=Q(h,10**8)
        for l,x in r.items():
            assert x>=0
            v[l]+=x*t
        z+=2*t*c
    return (z-sum(K[i][j]*a*b for i,a in enumerate(v)if a for j,b in enumerate(v)if b))*M//1
def root16():
    rows=moves('D16',Dsel,1)[1:]
    assert [v[1]for v in rows]==[Q(1,2)]+[Q(i,8)for i in range(2,15)]+[2,2]
    assert normvec(16,2,7,9)==[Q(1,4)]*7+[Q(1,8)]*2+[0]*7
    assert normvec(16,2,1,0)==[Q(1,2)]+[0]*15
    assert (low(5)-2)**2*M>=55720000
    assert bound(16,4)>=688850000
    assert 587880000+300000000+115600000>M
    assert 2*Q(66,100)**2+Q(3,10)>1
def test16(prop=None,fast=None):
    root16()
    src=base/'last16.json'
    book={}if prop else json.loads(src.read_text())
    seen=set()
    costs={};nt=nodes=terms=0
    table=(base/'joint25.tsv').read_text().splitlines()
    left=table[:1]
    for line in table[1:]:
        z,f,p=line.split()
        F=f.split('+')
        if F[0]!='D16':
            left.append(line)
            continue
        P=list(map(int,p.split(',')))
        assert z=='all'and F[-1]=='a1'and P[-1]==0 and P[0]>=587880000 and sum(P[1:])>=300000000
        s='F4' if 'F4'in F else F[1]
        assert s in ('F4','A8','E7','X8','D8')
        if s not in costs:
            m=len(variants(s))
            if prop:book[s]=[prop(0,s,1,j,200)[1] for j in range(m)]
            assert len(book[s])==m
            costs[s]=min(evald(s,j,L) for j,L in enumerate(book[s]))
            terms+=m
        assert costs[s]+sum(P[1:])-P[F.index(s)]>=M
        assert f not in seen
        seen.add(f)
        if prop:book[f]=[[],[]]
        assert len(book[f])==2
        for j in range(2):
            b=choose27(F,P,0)
            assert b.exception
            cap=M-sum(P[1:])
            if not j:nos(b)
            else:
                cap-=55720000
                assert cap<688850000
                b.V=[v for v in b.V if v[3]>=b.H and (v[1]or v[0]!=((3,3),))]
                b.normal=[max(y,J2(1,2))for y in b.normal]
            assert b.check(True,cap,book[f][j],fast),(f,j)
            nt+=1;nodes+=b.cells
    dst=base/'last16.tsv'
    if prop:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    assert set(book)==seen|set(costs) and len(seen)==9 and len(left)==44
    print('short / 1e9',costs,'dual certificates',terms)
    print('removed',len(seen),'trees',nt,'nodes',nodes,'remaining',len(left)-1)
if __name__=='__main__':test16()
