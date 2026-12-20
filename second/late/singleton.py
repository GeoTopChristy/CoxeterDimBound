"""Ideal singleton. Explicit coverage of every affine partition and bin."""
from basis import *
bins=[(L,Q('.655')),(Q(3,4),Q(3,4)),(Q('.81'),Q(1)),(Q(1),Q(3,2)),(Q(3,2),None)]
def positions(points):
    # (index, D_lower, D_upper, diagonal d_i^2). Project to normalized directions.
    x=sum(p[1]for p in points)
    if any(a!=b for i,a,b,d in points):
        yield {0:x/2,**{i:high(a)for i,a,b,d in points}},x/2
        if x>=2 or any(b is None for i,a,b,d in points):return
    y=sum(p[2]for p in points)
    A={i:high(b)for i,a,b,d in points}
    caps=[]
    if x<1:caps.append(1-high(1-x))
    if x<=1<=y:caps.append(1-min(Q(1,2),*(high(b/d)for i,a,b,d in points)))
    if y>1:
        A[0]=(y-1+min(y-1,1))/2
        if x<=2:
            u=max(x-1,min(y-1,Q(1,4)))
            caps.append(1+u-high(u))
        if y>=2:caps.append(max(Q(1),x/2))
    yield A,min(caps)
@cache
def piece(x,y,d,u):
    if x>=2:return (1-u)*low(x)*M//2
    choices=[M]
    if x<1:choices.append(price(x))
    if x<=1<=y:choices.append(max(M//2,M-rt(1/d)-1))
    if y>1:
        L0=max(x-1,0);R=min(1,y-1)
        z=min(R,max(L0,1/(4*(1-u)**2)))
        choices.append((1+z*(1-u)-high(z))*M//high(1+R))
    return min(choices)
@cache
def sweep(r,d,u):
    bands=bins[:2]+[(Q(j,100),Q(j+1,100)) for j in range(81,200)]+[(Q(2),None)]
    return max(price(Q(1,2)),min(piece(l/r,h/r if h else None,d,u)for l,h in bands))
@cache
def directions(t,o,u,seg):
    _,_,R,h=o
    y=[]
    for r,d in zip(R,shape(t)[3]):
        x=h/r
        w=max(price(min(x,Q(1,2))),(1-u)*low(x)*M//2)
        if h<=Q(1,2):
            A,b=next(positions([(1,x,x,d)]))
            w=max(w,(b-A.get(0,0)*u)*M//high(x))
            if x>1:w=max(w,actual(h,r,d))
        else:
            w=max(w,sweep(r,d,Q(-(-u*40//1),40)))
            if seg!=(h,None):
                l,b=seg
                w=max(w,(1-u)*low(l/r)*M//2)
                if b:
                    w=max(w,piece(l/r,b/r,d,u))
                    if l>r:w=max(w,min(price(r/b),M-1-rt(b)+rt(r)))
        y.append(w)
    return tuple(y)
@cache
def floor2(t,Y):
    C=shape(t)[1]
    val=max(Y)**2//M
    for i,j in combinations(range(len(Y)),2):
        k=1+rt(C[i][j]**2/(C[i][i]*C[j][j]))
        a,b=sorted((Y[i],Y[j]))
        if k*b<M*a:val=max(val,((a*a+b*b)*M-2*a*b*k)//(M*M-k*k))
    return val
def extras(F,P,O,J,S):
    A=list(F)+['a1'];B=P+[0]
    if A==['E8','X8','B5','a1']:
        assert J==(0,1,2) and S[1][0]>=Q('.81') and O[1][0]==((6,3),) and price(Q(73,75))**2//M+P[2]>=M
        b=select(A,B,1)
        filterb(b,lambda s,q,z,x,y:(q or s!=((0,3),))and (y>=1 or y>=Q('.81')and s==((6,3),)))
        off=9
    else:
        assert A in (['B13','E8','a1'],['D17','F4','a1']) and J==(0,1)
        o,m,R,a=O[0]
        assert m==1 and a<=Q(1,2) and O[1][-1]==Q(1,4)
        b=select(A,B,0);off=1
        def ok(s,q,z,x,y):
            if s==o and q<=24*a<=z:return True
            l=low(x)-high(Q(z,24));h=high(y)-low(Q(q,24))
            if h<1 or not interval(l/2,h/2):return False
            return interval(low(a)*max(1,l)-scalar(b,o,s,1),high(a)*h-scalar(b,o,s,0))
        filterb(b,ok)
    assert b.flag
    return [offset(r,off) for r in origin(sharpen(b))]
def full(F,P,O,J,scales,u,add):
    rows=[({0:1},0),({0:-1},-u)]
    shifts=[[None]for _ in scales];roots=[{} for _ in scales];norm=[Q(1)]
    for t,o,j in zip(F,O,J):
        s,m,R,h=o;g,b=scales[j]
        a,C,_,D=shape(t);r=len(norm)
        y=directions(t,o,u,scales[j])
        for i,ch in enumerate(chamber(t,r)):
            k=r+i
            norm.append(C[i][i])
            rows.extend([ch,({k:1},low(norm[k])*y[i]/M)])
            shifts[j].append((k,g/R[i],b/R[i] if b else None,D[i]))
        for i,w in s:roots[j][r+i]=-low(Q(a[i]*TO[w],4))
    for (l,h),d in zip(scales,roots):
        if h:rows.append(({**d,0:-low(h)},-high(h)))
    for pos in product(*shifts):
        if any(pos):
            for d,rhs in positions([x for x in pos if x]):
                rows.append(({i:x/low(norm[i]) for i,x in d.items()},rhs))
    if add:rows+=extras(F,P,O,J,scales)
    return rows
def sprig(z,key,F,P,data,log):
    if 'a1'not in F or F[0] in ('D21','B21'):return False
    assert F[-1]=='a1' and P[-1]==0 and F.count('E8')<=1
    F=tuple(F[:-1]);P=P[:-1]
    queue=iter(data.pop(key));initial=high(Q(M-sum(P),M))
    for num,(O,J)in enumerate(partitions(F)):
        s=tuple((a,a if a<L else None)for a in [O[J.index(k)][3] for k in range(max(J)+1)])
        def bound(scales,u):
            return sum(max(p,floor2(t,directions(t,o,u,scales[j])))for t,p,o,j in zip(F,P,O,J))
        cut=bound(s,initial)
        log('partition',key,num,J,[(o[0],o[-1])for o in O],cut)
        if cut>=M:continue
        u=high(Q(M-cut,M))
        todo=[('',s,next(queue))]
        while todo:
            path,B,p=todo.pop()
            if not p:
                lb=bound(B,u)
                assert lb>=M,(key,num,B,lb)
                log('bound',key,num,path,lb)
            elif p[0]==2:
                if not path:children=list(product(*(bins if h is None else [(l,h)]for l,h in B)))
                else:
                    size,i=max((h-l,i)for i,(l,h)in enumerate(B)if h)
                    a,b=B[i]
                    assert size>0
                    children=[B[:i]+(seg,)+B[i+1:]for seg in [(a,(a+b)/2),((a+b)/2,b)]]
                log('split',key,num,path,len(children))
                for i,(q,d)in enumerate(zip(children,p[1:],strict=True)):todo.append((path+'/'+str(i),q,d))
            else:
                tag,w=p;assert tag in (0,1)
                gap=validate(['A1',*F],full(F,P,O,J,B,u,tag),w)
                log('weight',key,num,path,tag,gap)
    assert not list(queue)
    return True
if __name__=='__main__':stage(sprig,'brace','sprig',load('sprig'))
