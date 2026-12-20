"""D-rank 21 and 22 finite-wall alternatives, including all ring and spin cases."""
from affine import *

def seal(st,bad):
    n,X,T=core(st)
    assert st.F==(U,'D'+str(n))and st.label=='isolated'
    T.extend(y-x for x,y in zip(e[:n-1],e[1:n]))
    T.extend((-e[n-2]-e[n-1],-u))
    W={}
    for w in st.W:
        p,b=w.a
        assert len(p)<=1
        m=len(p)
        a=tuple(l+1 for l in b)
        W[m,a]=w.h
        T.append((m*u+sum(X[j]for j in a))/2-up(w.h))
    def setup(i,h,flip=0):
        T.append(dn(h)/(1+up(1+h))-u)
        T.append(u-up(h/(1+h)))
        s=dn(1+h)-up(h)*u if flip else one
        y=up(h)-dn(1+h)*u if flip else u
        return dn(Q(i,2))*s-X[i]/2,dn(Q(2,i))*s+X[i]/i,y
    def project(i,j,h,a):
        r=Q(2*j*(i-j),i)
        x=X[j]-Q(j,i)*X[i]
        assert r==x.norm(n)
        step=r*h*a-x
        return h*(step-x),step
    def singles(J):return [(k,m)for k in J for m in [0,1]if (m,(k,)) in W]
    slope=singles([4,6])
    spin=singles([n-1,n])
    if slope:
        k,m=slope[0]
        i=k-2
        assert W[m,(k,)]==Q(i,2)+Q(m,4) and (k,m)!=(4,1)
        h=Q(1,2*i)
        a,o,y=setup(i,h,m)
        d=4*(1+h)
        yield 'tangent'+str(k),T+[o+(4+d)*a-2*up(d)*y-X[i+8]+X[i]-1]
        return
    if spin:
        p,m=spin[0]
        i=n-8
        assert W[m,(p,)]==Q(i+2*m,8)
        a,o,_=setup(i,Q(2,i),m)
        assert all(2*j*(i-j)!=3*i for j in range(1,i))
        P,b=project(i,8,2,a)
        yield 'spin-slope',T+[b]
        yield 'spin-high',T+[o+P+2*a-2*up(2)]
        j=i-6
        P,_=project(i,j,1,a)
        def ring(l,x):
            k=abs(l-x)
            return Q(2*k*(i-k),i)
        assert all(ring(l,i-1)<8 for l in range(i))
        assert all(ring(l,j)>=3 for l in range(i)if ring(l,i-1)>=7)
        assert 6<ring(i-1,j)<7
        for z,k in [(2*n-1-p,3),(p,4)]+[(i+j,j)for j in range(6,2,-1)]:
            v=X[z]-X[i]/(2 if z>=n-1 else 1)
            yield 'spin-unit',T+[o+P+a*v.norm(n)/(k*k)-v*Q(2,k)-Q(2,3)]
        return
    if (1,(18,)) in W:
        assert n==21 and bad==[7] and W[1,(18,)]==Q(33,4)
        assert 2*dn(Q(7*33,240))>up(Q(68,60))
        assert 2*up(Q(8*33,240))<2+dn(Q(67,60))
        b=Q(33,256)
        assert (1+b)==Q(17,16)**2 and b*Q(33,4)==Q(33,32)**2
        setup(2,b)
        y=Q(17,25)
        d=1+1/(4*b)
        assert d==Q(97,33)<4 and (8*d).denominator!=1 and 4*b*y*y<(1-y*y)**2
        yield 'e18',T+[2*y-X[2]]
        return
    if (0,(n-1,n))in W:i=n-3
    elif (0,(n,n))in W or (0,(n-1,n-1))in W:i=n-2
    else:i=next(k-2 for k in (16,18,19) if (0,(k,))in W)
    assert 14<=i<=19
    L=st.S.start('isolated')[0]
    assert ((),(0,i-2)) in {st.S.V[k].a for k in bits(L)} and (0,(1,i-1)) not in W
    assert all(2*j*(i-j) not in [2*i,3*i,4*i] for j in range(1,i))
    actual={(i+2,)}
    if i==n-3:actual.add((n-1,n))
    if i==n-2:actual.update({(n,n),(n-1,n-1)})
    assert any(W.get((0,a))==Q(i,2)for a in actual)
    a=dn(Q(i,2))-X[i]/2
    o=dn(Q(2,i))+X[i]/i
    P,b=project(i,(3*i+2)//5,2,a)
    yield 'ring-slope',T+[b]
    yield 'ring',T+[o+P+4*a-4]

def verify(n,label,record):
    S=Space((U,'D'+str(n)))
    W=load('seal')[n-21]
    index=0
    result=defaultdict(list)
    def emit(st):
        nonlocal index
        if scale(st):return True
        bad=gaps(st)
        if not bad:return True
        if label=='ordinary':
            scores=ordinary_cases(st,bad)
        else:
            scores=[]
            for key,T in seal(st,bad):
                x=weights(T,W[index])
                assert n+2 not in x
                scores.append((key,x.energy(n)))
                index+=1
        record(st,scores)
        for tag,v in scores:result[tag].append(v)
        return True
    assert tree(S,label,True,emit)
    if label=='ordinary':
        assert len(load('ordinary'))==11
        assert sorted(k for k,V in result.items()for _ in V)==([0,0,1,2,3,4,5,6,8,9,10]if n==21 else[7,7])
    else:assert index==len(W)
    print(n,label,{k:(len(v),min(v))for k,v in result.items()},flush=True)

if __name__=='__main__':
    for n in (21,22):
        for label in ('isolated','ordinary'):verify(n,label,lambda *args:None)
