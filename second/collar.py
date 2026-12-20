from early import *
from joint import rect,choices
def moves(t,B,c,o):
    D=gram(t)[0]
    return [None]+[(i+o,c/v,c/v/D[i])for i,v in enumerate(B)]
D,=[moves('D16',b,x,1) for b,x,y in choices('D16') if b[1]==1 and x==R(1,4)]
assert [d[1] for d in D[1:]]==[R(1,2)]+[R(i,8)for i in range(2,15)]+[2,2]
def base(T):
    b,x,y=cell=T[1]
    yield {1:up(R(1,2))},1-up(R(1,2))
    yield {7:up(R(7,32)),9:up(R(9,32))},R(3,4)
    for v in D[1:]:yield from rect([v],1,1)
    for i,v in enumerate(b,17):
        yield {i:1},R(J(min(R(1,2),x/v),10**16),10**16)
    for v,w in product(D,moves(T[0],b,x,17)[1:]):
        yield from rect([v,w]if v else [w],x,y)
def expanded(t,cell,extra):
    for a,v in base((t,cell)):
        yield a,v
        if 0 in a:yield {k:u for k,u in a.items()if k},v-R(7,100)*a[0]
    if extra:
        b,x,y=cell
        assert x==y==R(1,4) and max(b)==1 and len(b)==4
        for u,v in product(D,moves(t,b,x,17)):
            yield from rect([e for e in (u,v,(21,R(1,4),R(1,4))) if e],1,1)
def evaluate(t,cell,proof,extra=False):
    rows=list(expanded(t,cell,extra))
    coeff=Counter()
    c=0
    for k,u in proof:
        assert 0<=k<len(rows) and u>=0
        h=R(u,10**8)
        a,d=rows[k];c+=2*d*h
        for i,p in a.items():coeff[i]+=p*h
    i=0
    for s in ['A1','D16',t]+(['A1'] if extra else []):
        G=gram(s)[1]
        w=[(k,coeff[k+i])for k in range(len(G))if coeff[k+i]]
        c-=sum(a*b*up(G[j][k])for j,a in w for k,b in w)
        i+=len(G)
    return c*M//1
def chains(name,fn,src,dst,book):
    for n in (22,23):
        B={k:book.pop(k)for k in list(book)if sum(map(rank,k.split('+')))==n}
        audit(src+str(n),dst+str(n),fn,B)
    assert not book,name
def run():
    D=read('collar16')
    weights={t:D.pop(t)for t in list(D)if '+'not in t}
    prices={t:[evaluate(t,cell,p)for cell,p in zip(choices(t),values,strict=True)]for t,values in weights.items()if 'plus'not in t}
    print('collar bounds',sum(map(len,prices.values())),{k:min(v)for k,v in prices.items()})
    seen=set()
    def fn(tr,z,F,P,B):
        if F[0]!='D16'or F[-1]!='a1':return P
        assert z=='all'and P[0]>=587880000 and sum(P[1:])>=240000000 and not P[-1]
        h=B.pop('+'.join(F))
        b=remove(make(F,P,0,'refine'),'D16')
        if F==['D16','F4','A1','a1']:
            tr.check(b,True,739000000,h.pop(0))
            assert P[1]+Y>261000000 and cost(R(3,4))>261000000
            tr.check(remove(make(F,P,1,'refine'),'F4'),True,261000000-P[2],h.pop(0))
        else:tr.check(b,True,cap(P,0),h.pop(0))

        y=j(R(1,2))
        c=M-55720000-sum(max(v,wall(s,y))for s,v in zip(F[1:-1],P[1:-1]))
        if c>P[0]:
            assert c<688850000
            b=normal(excise(make(F,P,0,'refine'),3),y)
            tr.check(cut(b,lambda s,m,x,y,q,z:y>=1),True,c,h.pop(0))
        assert not h
        if not set(F)&{'H3','H4'}:
            t=F[1];seen.add(t)
            for k,u in enumerate(prices[t]):
                if u+sum(P[2:])>=M:continue
                assert t in ('D4','F4') and F[2:]==['A1','a1'] and u+Y>=M and sum(P)>733000000
                tag=f'{t}plus{k}';seen.add(tag)
                assert evaluate(t,choices(t)[k],weights[tag],True)>=M
    assert (dn(5)-2)**2*M>=55720000 and (6*up(2)-8)/7<R(7,100)
    v=R(415,1000)
    assert R(82788,100000)+v*v>1 and R(24,100)+v*v+2*(1-v)**2>1
    chains('collar',fn,'weave','collar',D)
    assert seen==weights.keys()
if __name__=='__main__':run()
