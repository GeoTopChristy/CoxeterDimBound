"""First completion and ordinary second completion at isolated ideal ends."""
from isolated import *
def first(b,v,typ=1):
    require(b,single(0,4,6) if typ==1 else single(1,3,12))
    a=1-Q(v,1000)
    y=b.normal if b.exception else b.Y
    for i in range(2,b.r+1):
        l=Q(direction(b,i),4)
        z=(a*a*l-(1-a)**2)*M//(2*a*high(l))
        if b.exception:z=a*root(l)*M//2
        y[i-1]=max(y[i-1],z)
    y[3]=max(y[3],646440000)
    return b
def simultaneous(b):
    for i,k,a,c in [(2,10,Q4,Q4),(3,12,Q(1,3),Q(1,6))]:
        W=[a*(j<i)+c*(j<k) for j in range(23)]
        assert sum(W[:6])==2 and sum(W)==3 and dots(W,W)==1
        assert all(sum(W[:p])<=Q(min(p,6),2) for p in range(1,24))
        new_direction(b,{i-1:a*high(i),k-1:c*high(k)},1-high(c*c/2))
    return b
def terminal(r,a,u,weights):
    rows0=[(v+(0,),y) for i,k,y,v in two_six(r)]
    rows0.extend([([0]*r+[1],a),([-1,-1]+[0]*(r-2)+[-1],-1),
                  ([0,1,-1]+[0]*(r-2),0),
                  ([1]*r+[Q(r,4)-1],Q(r,4)+1-u)])
    dual=[0]*(r+1);value=0
    for (v,y),w in zip(rows0,weights,strict=True):
        assert w>0
        dual=[s+Q(w,10000)*q for s,q in zip(dual,v)]
        value+=2*Q(w,10000)*y
    assert value-dots(dual,dual)>1
    return (value-dots(dual,dual))*M//1
def cases(g,P):
    def get():
        b=clone(g)
        return spin(b) if b.t=='D' else b
    if not g.exception:
        assert P[1]==85786000
        if g.r==23:
            b=get()
            assert dict(b.ranges)[15]==16
            yield spec(require(b,single(1,3,15)),914214000)
            w=first(get(),388,2)
        else:
            if g.t=='D':yield spec(get(),859000000)
            w=require(get(),single(1,3,12))
        yield spec(cut(w,[single(5)]),914214000)
    if g.r==23:
        grid=list(range(200 if g.exception else 290,400,10))
        for a,u in list(interval(grid))+([(0,200)] if g.exception else []):
            cap=M-max(P[1],a*a*1000)
            yield spec(cut(first(get(),u),[single(5)]),cap)
            yield spec(simultaneous(first(get(),u)),cap)
    else:
        grid=[0,210,240,270,280,290,300,310,317,330,350,376] if g.exception else [292,295,298,300,305,310,376]
        for a,u in interval(grid):
            yield spec(first(get(),u),M-max(P[1],a*a*1000))
def run():
    assert Q('.376')**2>Q('.141') and 1/Q('.624')<Q('1.61')
    assert 1/(2*Q('.612'))<root(Q(3,4)) and 1/(2*Q('.624'))<root(L5)
    assert Q('.612')*root(Q(23,2))>2 and Q('.624')*root(12)>2
    assert 1-high(Q2)>Q('.292') and 1-high(Q(1,8))>Q('.64644')
    assert 0<root(Q2)-Q2<high(Q2)-Q2<Q2 and 0<root(Q(1,8))<high(Q(1,8))<Q2
    for n in (24,25):
        data=load('rim'+str(n))
        out=Ledger('rim'+str(n))
        if n==24:
            for l,u,mu in [(290,310,[4757,5804,2401,3402,1701,821]),(300,320,[5039,6273,3324,3870,1935,747]),
                    (320,350,[5631,7299,5314,4856,2428,577]),(350,388,[6513,8815,8263,6323,3161,328])]:
                out.put('joint',interval=(l,u),energy=terminal(23,Q(l,1000),Q(1000,1000-u),mu))
        else:
            out.put('joint',energy=terminal(24,1-high(Q2),Q('1.61'),[4897,6125,2787,3644,1822,757]))
        expect=[]
        for key,A,P in sources(n):
            if A[1]=='a1':expect.append('short\t'+key+'\t'+','.join(map(str,P)))
            g=make(A,P,0)
            a,c,k,e=build(g.t,g.r)
            assert [Q(x*c[i][i],k) for i,x in enumerate(a)][:2]==[2,4]
            assert min(Q(a[i]*c[i][i],k) for i in range(2,g.r))>4
            specs=list(cases(g,P))
            trees=data.pop(key) if n==24 else [data.pop(f'{key}_{i}') for i in range(len(specs))]
            out.check(key,trees,specs)
        assert not data and table('rim'+str(n))==expect and len(expect)==2
        out.finish()
if __name__=='__main__':run()
