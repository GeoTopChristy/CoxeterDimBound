"""Exact symbolic cap checks and interval LDL in the X basis."""
from frame import *
@cache
def limits(v):
    assert v.id=='D22'
    table={};exceptions=set()
    for ij,k in v.K.items():
        i,j=ij
        x=1-k
        d=Q(49,100)*x*x/k
        s=Q(46 if i==1 else 48,100)
        b=sqrt((1-k**2)/k)
        u=b-s*d
        p=u**2/4
        r=(1+sqrt(1-4*s*s))/2
        m=2*p/(sqrt(x*x+4*k*p)+x)
        assert overlaps(2*k/(1-k*k),v.d[i]*v.d[j])
        assert all(y.l>0 for y in [u,2*p-x,u-2+sqrt(2+2*k)-b/sqrt(2),1/(2*k*x)-Q(9,4),
            4*51**2*k-49**2*(1+k)**2,r*m*m-(1-r)*p,r*m+(1-r)*p/m-s*u,p/m-m,b-2*d*s-(p/m-m)*2*s/(2*r-1)])
        possible=set()
        for edge,s0,(a,z) in v.test:
            if edge!=ij:continue
            residual=(1-sup(a,z*k))*(1-sup(z,a*k))
            flag=residual.u>p.l
            if flag:possible.add(s0)
            v.report('product',v.id,edge,s0,residual.u,p.l,int(flag))
        if i in (3,5):exceptions.update(possible-v.label.keys())
        else:
            assert possible<=v.label.keys(),possible-v.label.keys()
            table[ij]=p,possible
    assert exceptions=={'3.4','5.6/4'}
    return table
def first(v,s):
    m=v.label[s][0][1]
    assert m in (5,7,8)
    thresholds=[(5,835),(6,850)] if m==5 else [(3,750),(4,781)]
    A=v.A[s];B=v.B[s][1];k=1
    for i,threshold in thresholds:
        y=Q(threshold,1000);U=2*y/(1+y*y)
        assert 0<(A-B*sqrt(Q(k,i))).low() and (A-B*sqrt(Q(k,i))).high()<1-y
        z=A*U-B*sqrt(Q(k,i))
        if (m,i)==(5,6):
            assert z.u<0
            break
        assert z.l>0 and (z/sqrt(1-U**2)).high()<Q(1,2)
        for l in range(1,i):
            bmax=sqrt((1-Q(l*(i-l),2*i))/(1-U**2))
            def contradict(j,a,b):
                gain=a*U-b*sqrt(Q(j,i))
                return gain.u<0 or (bmax*gain-b*(min(l,j)-Q(l*j,i))/sqrt(2*j)).u<0
            assert contradict(1,v.A[s],v.B[s][1]) or contradict(k,A,B)
        assert all(2*v.P[i][j][j]*v.L[j]>=(2 if j==i+1 else 4)for j in range(i+1,23))
        t=B*sqrt(Q(k,i))/A
        B=1/sqrt(1-t*t);A=B*t;k=i
        assert (B/sqrt(i)).low()>1 and (B/sqrt(i)).high()<2
        if i==4:
            c=A*v.A[s]-B*v.B[s][1]/2
            assert (0<c.low() and c.high()<Q(1,2)) if m==7 else (Q(1,2)<c.low() and c.u<double[4].l//2)
    return [[v.Y[i]-Q(t,1000)]for i,t in thresholds]
def quadratic(v,W,G,p):
    fixed,=G
    E=[(ij,t)for ij,(t,q)in limits(v).items() if not q.intersection(W)]
    extra=first(v,next(s for s in W if s.startswith('1/'))) if len(p)==2 else [[]]
    for addition,weights in zip(extra,p,strict=True):
        R=fixed+addition
        # Build twice the homogeneous matrix. Each coefficient encloses
        # the analytic one, including both factors in every product.
        A=[[iv(0)for i in range(23)]for j in range(23)]
        A[0][0]=-iv(Q(200001,100000))
        axes=[X[i]-X[i-1]for i in range(1,21)]+[(X[21]+X[22])/2-X[20],(X[22]-X[21])/2]
        def add(a,b,c):
            for i,x in a.items():
                for j,y in b.items():
                    A[i][j]+=x*y*c
        for a in axes:add(a,a,1)
        count=0;one=Lin({0:iv(1)})
        for k,m in weights:
            assert type(k)==type(m)==int and 0<=k<len(R)+len(E) and m>0
            w=Q(m,10**8)
            if k<len(R):
                add(one,R[k],-w);add(R[k],one,-w)
            else:
                (i,j),cap=E[k-len(R)];count+=1
                a,b=1-v.Y[i],1-v.Y[j]
                A[0][0]-=2*w*cap
                add(a,b,w);add(b,a,w)
        # Eliminate directions in increasing order, retain constant last.
        pivots=[]
        pending=[*v.R,0]
        while pending:
            k=pending.pop(0)
            pivot=A[k][k]
            assert pivot.l>0,(W,k,pivot)
            pivots.append(pivot.l)
            for i in pending:
                if A[i][k].l==A[i][k].u==0:continue
                ratio=A[i][k]/pivot
                for j in pending:A[i][j]-=ratio*A[k][j]
        yield [count,*pivots]
