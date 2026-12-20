"""Last D23 c4 cases. Rigidity of tall endpoints over two fork leaves."""
import fourlow as fo
import frame24 as raw
from fourlow import Q,Fan,Engine,root,low,high,M,exact,Counter,json
def extra():
    # If one height <=1/2 including ideal, the other is <=sqrt(1/2).
    yield 'small',fo.lin4(23,False,[(1,21,1),('a',0,Q(3,8))],(1+high(2))/2)
    # V_P=V21-a/2.  New signed shifts from P have squared length two.
    # Move simultaneously to internal left position 6. G6+A/2<=2.
    m=Q(20-6,2)
    w=(m+1)/2
    yield 'middle',fo.lin4(23,False,[('a',0,2-m-w/2),(1,6,1),(1,21,w)],2)
def geometry():
    def W(j):return [1]*j+[0]*(21-j)
    def sub(a,b):return [x-y for x,y in zip(a,b)]
    P=W(20);B=W(18)
    Yp=W(21);Ym=W(20);Ym[-1]=-1
    assert raw.dist(Yp,Ym)==2 and raw.dist(P,B)==1
    assert raw.dist(P,W(6))==7
    for y,other in ((Yp,Ym),(Ym,Yp)):
        assert raw.dist(P,y)==Q(1,2)and raw.dist(y,B)==Q(3,2)
        assert raw.dot(sub(y,P),sub(B,P))==raw.dot(sub(y,P),sub(W(6),P))==0
        assert raw.dist([2*v for v in sub(y,P)],[0]*21)==2
        alt=[W(0),[2]+[0]*20,other]+[W(j)for j in range(2,20)]
        assert min(raw.dot(sub(y,T),sub(y,B))for T in alt)==1
    # s<1 is the interval contact on the retained wall at 1.
    # sqrt(2-2s^2)-s must itself be a contact.
    assert high(Q(1,2))<low(Q(3,2))-Q(1,2)<high(Q(3,2))-Q(1,2)<(1+low(5))/4
    assert (3+high(5))/8<Q(2,3)<Q(3,4)
    assert 0<1-high(Q(1,2))<1-low(Q(1,2))<Q(1,2)
    assert Q(1,4)<Q(2,5)<Q(1,2)and Q(5,8)+Q(1,4)<1<Q(5,8)+Q(1,2)
    raw.left(20)
def run(prop=None):
    geometry()
    f=Fan('D',23);e=Engine(f)
    src=root/'leaf23.json'
    lines=(root/'cycle23.tsv').read_text().splitlines()
    dst=root/'leaf23.tsv'
    book={}if prop else json.loads(src.read_bytes())
    left=lines[:1];seen=set();tot=Counter();smallest=None
    for line in lines[1:]:
        t,z,k=line.split()
        if z!='c4':left.append(line);continue
        assert t=='D' and {'4','10','1/p'}<=set(k.split('+'))and k not in seen
        seen.add(k)
        if prop:book[k]=[]
        idx=0
        G=fo.gather4(e,k)
        assert len(G)==1
        for tag,opts in fo.main(f,k):
            for R in opts:
                tail=[(a,[v])for a,v in extra()]if tag=='16sm'else [(tag,[])]
                for a,P in tail:
                    L=G[0]+R+P
                    if prop:
                        w=prop(f,L,3000)[1]
                        if not exact(f,L,w):w=prop(f,L,40000)[1]
                        book[k].append(w)
                    w=book[k][idx]
                    assert exact(f,L,w),(k,idx,a)
                    v=[0]*23;rhs=0
                    for j,u in w:
                        cs,b=L[j];rhs+=u*b
                        for i,c in cs:
                            for h in range(i):v[h]+=c*u
                            if i==22:v[22]-=c*u
                    S=M*10**8
                    val=(2*S*rhs-sum(t*t for t in v))*10**12//(2*S*S)
                    assert val>10**12
                    if smallest is None or val<smallest:smallest=val
                    idx+=1;tot[a]+=1
        assert idx==len(book[k])==23
    assert set(book)==seen and len(seen)==3 and len(left)==5
    if prop:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert dst.read_text().splitlines()==left
    print('removed',len(book),'remaining',len(left)-1,'certificates',sum(tot.values()),tot)
    print('minimum / 1e12',smallest)
if __name__=='__main__':run()
