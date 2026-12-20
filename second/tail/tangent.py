"""Successive changes of cusp, evaluated as affine forms on orthogonal coordinates."""
from base import *
def completions(r,out):
    for n in (8,12,16,20):
        s=r-n
        for t in 'BD':
            # Finite right subsystem dual Gram, C_ij=2<i,j> with half prefix at each fork leaf.
            # Use exact squared ratios; only C_ii=4,2,4/3 can support one contact
            # because every C_ii >=3/2 and label five has irrational square.
            a,C,k,_=build(t,s) if s>=4 or t=='B' else ([1]*3,[[4,2,2],[2,3,1],[2,1,3]],2,[])
            d=[Q(x*C[i][i],k) for i,x in enumerate(a)]
            assert min(d)>=Q(3,2)
            contacts=[]
            for i,h in enumerate(d):
                if h not in (2,4):continue
                # h0= (old_mark_i*old_mark_k)/C_ik at gamma=0
                q=0 if s<=4 or (s==8 and t=='D' and i>=6) else s-1
                old=[4]*(s-1)+[2] if t=='B' else [4]*(s-2)+[1,1]
                h2=Q(old[i]*old[q]*k*k,a[i]*a[q]*C[i][q]**2)
                assert h2==4 or (h2==1 and i==1 and s>=5)
                if h2==1:
                    assert h==4 and old[i]==4
                if s==8 and t=='D' and i>=6:
                    assert h==4 and old[i]==1 and h2==4
                contacts.append((i+1,1/h,1+q,h2))
            for i,j in combinations(range(s),2):
                b=(d[i]+d[j])/4
                if b>=1:continue
                w=Q(a[i]*a[j]*C[i][j]**2,4*k*k)
                assert w>=(1-b)**2
                if w==(1-b)**2:
                    assert t=='D' and s==3 and (i,j)==(1,2)
                    assert C[1][0]==C[2][0]==k
                    contacts.append(('both leaves',Q(1,4),1,4))
            assert contacts
            out.put('completion',component=t+str(s),position=n,candidates=contacts)
def linear(r):
    # Affine constants followed by coefficients of X_1,...,X_r,v.
    def unit(i):return [Q(i==j) for j in range(r+2)]
    e=unit(0);v=unit(r+1)
    def add(*terms):
        return [sum(c*h for (c,_),h in zip(terms,vals)) for vals in zip(*(z for c,z in terms))]
    def diff(a,b):return add((1,a),(-1,b))
    a=add((Q(1,2),e),(-Q(1,2),v))
    V={j:add((2,e),(2,v),(Q(j,2),a),(-1,unit(j))) for j in range(1,r+1)}
    assert V[8]==add((4,e),(-1,unit(8)))
    def gap(i,h,k,j=0):
        l=Q(k-i,2)
        u=add((2-h*l,a),(h,V[k]),(h*h*l/2-h,V[i]))
        if j:
            d=Q(i-j,2)
            u=add((1,u),(1,V[j]),(-d,a),(d/2-1,V[i]))
        return u
    def le(z,c):
        return add((c,e),(-1,z))
    def six(i,h,k):
        return le(add((1,gap(i,h,k,6)),(Q(1,2),V[i])),2)
    rows=[v,le(v,Q('.07')),le(add((1,v),(1,unit(2))),1),add((1,unit(1)),(high(2)-2,e)),le(V[8],1)]
    for i in range(1,r-1):
        rows.append(add((2,unit(i)),(-1,unit(i+1)),(-int(i>1),unit(i-1))))
    rows.append(diff(unit(r-1),unit(r-2)))
    indices=[*range(2,r-1),r]
    for j in indices:
        rows.append(le(add((1,V[j]),(4,a)),4))
        t=4-Q(j,2)
        if t>0:rows.append(le(add((1,V[j]),(t,a)),2*high(t)))
        elif not t:rows.append(le(V[j],1))
    yield '8',rows+[le(V[8],1),le(add((1,gap(8,2,r)),(1,V[8])),2*high(2))]
    for i in (12,16,20):
        k=r if i<20 else 21
        for j in indices:
            g=Q(abs(j-i+2),2)-1
            if abs(g)>4:continue
            ideal=0 if g<0 else min(1+(j==r),g if g else 2)
            rows.append(le(add((1,V[j]),(abs(g),a)),max(2*high(abs(g)),ideal+abs(g)/2)))
        if i>=16 and r==24:
            # Rank 24 stores preceding position-6 estimates just after the next ball.
            rows.append(six(i-4,1,r))
        if i==16 and r==24:
            yield '16',rows+[six(16,2,24)]
            yield '16spinlarge',rows+[six(16,6,17)]
        else:
            suffix=i==12 and r==24
            extra=[le(add((1,gap(i,2,k)),(2,V[i])),4)] if i<20 else []
            common=rows+([le(V[i],1)]+extra+[six(i,2,k)] if suffix else [six(i,2,k)]+extra)
            l=Q(k-i,2)
            yield str(i)+'d',common+[le(add((2*l-1,V[i]),(1,V[k]),(-l,a)),0)]
            for j in range(4,9):
                more=common+[le(gap(i,2,k,j),1)]
                tag=str(i)+('_' if r==24 else '')+str(j)
                if i==20 and j==8:
                    for m in range(4,9):yield tag+'_'+str(m),more+[le(gap(12,1,r,m),1)]
                else:yield tag,more
        if r==23:rows.append(six(i,1,r))
def run():
    assert 6*high(2)-8<7*Q('.07')
    for r in (23,24):
        name='shortend'+str(r+1)
        certs=load(name)
        out=Ledger(name)
        completions(r,out)
        vals=[]
        for label,arr in linear(r):
            ws=certs.pop(label)
            z=[Q(0)]*(r+2)
            rounded=[0]*(r+2)
            for j,h in ws:
                assert type(j)==type(h)==int and h>=0 and 0<=j<len(arr)
                z=[x+y*Q(h,2*10**8) for x,y in zip(z,arr[j])]
                rounded=[x-h*((-y*M)//1) for x,y in zip(rounded,arr[j])]
            # Coordinate energy, with X_j=sqrt(2) times the first j-coordinate sum.
            value=-2*z[0]-z[-1]**2-2*sum(sum(z[i:r+1])**2 for i in range(1,r+1))
            assert value>1,(label,float(value))
            den=2*10**8*M
            grid_bound=Q(-2*rounded[0]*den-rounded[-1]**2-2*sum(sum(rounded[i:r+1])**2 for i in range(1,r+1)),den**2)
            assert grid_bound>1
            vals.append(grid_bound)
            out.put('linear',label=label,rows=len(arr),terms=len(ws),bound=value,rounded=grid_bound)
        assert not certs and len(vals)==(23 if r==23 else 19)
        print(name,min(vals)*M//1)
        out.finish()
if __name__=='__main__':run()
