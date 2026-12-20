"""Second-cusp tests on the short isolated direction and auxiliary rank 26.

Use affine forms in fixed coordinates including slot 0 for the constant.
Test each leaf against the complete quadratic expression, exactly.
"""
from arcs import *

class Aff(tuple):
    def __new__(cls,constant=0,**kw):
        return tuple.__new__(cls,[Q(constant)]+[Q(kw.get('x'+str(i),0)) for i in range(1,27)])
    def __add__(self,o):
        if not isinstance(o,Aff):o=Aff(o)
        return tuple.__new__(Aff,map(lambda a,b:a+b,self,o))
    __radd__=__add__
    def __mul__(self,a):return tuple.__new__(Aff,(x*a for x in self))
    __rmul__=__mul__
    def __neg__(self):return self*(-1)
    def __sub__(self,a):return self+(-a)
    def __rsub__(self,a):return (-self)+a

X=[Aff()]+[Aff(**{'x'+str(i):1}) for i in range(1,27)]
v=X[26]
scale=(1-v)*Q(1,2)

def V(j,w=0):
    return 4-X[j]+(Q(j,2)+w-4)*scale-2*w*X[25]

def G(r,i,h=2,j=0):
    # G is quadratic in h, with constant term 2a.
    b=Q(r-i,2)
    z=2*scale+h*(V(r)-V(i)-b*scale)+Q(h*h,2)*b*V(i)
    if j:z+=V(j)-V(i)+Q(i-j,4)*(V(i)-2*scale)
    return z

def begin(r):
    y=[v,Q('.07')-v,1-v-X[2],X[1]+high(2)-2,1-V(8)]
    if r==24:y+=[X[25]-Q(J2(1,4),M),1-2*X[25]-v]
    inc=[X[j]-X[j-1] for j in range(1,r)]
    y.extend(a-b for a,b in pairwise(inc))
    y.append(inc[-1])
    for w in range(2 if r==24 else 1):
        for j in [*range(2,r-1),r]:
            y.append(4-4*scale-V(j,w))
            d=4-Q(j,2)-w
            if d>=0:y.append((2*high(d)-d*scale if d else 1)-V(j,w))
    return y

def ball(r,m):
    for w in range(2 if r==24 else 1):
        for j in [*range(2,r-1),r]:
            gap=Q(abs(m-j),2)+w-1
            a=abs(gap)
            if a>4:continue
            I=0 if gap<0 else (2 if j==r else 1)
            if gap>0:I=min(gap,I)
            yield max(2*high(a),I+a/2)-V(j,w)-a*scale

def col22():
    r=22
    B=begin(r)
    yield '8',B+[1-V(8),2*high(2)-G(22,8)-V(8)]
    t=2-X[1]
    U=[2-3*X[1]+X[k] for k in range(23)]
    B.extend([2*X[21]-X[20]-X[22],X[22]-X[21],1-9*t+2*U[7]+U[16]])
    tail=[1-18*t+4*U[7]+U[14]+U[22],2*high(2)-66*t+14*U[7]+U[8]+5*U[16]+2*U[22]]
    for i,h in ((12,2),(16,2),(20,1)):
        B.extend(ball(r,i-2))
        L=B+[2-G(r,i,h,6)-V(i)*Q(1,2),4-G(r,i,h)-2*V(i)]
        d=Q(r-i,2)
        for j in ['der',4,5,6,7,8]:
            col=(d*scale-V(r)-(h*d-1)*V(i)) if j=='der' else 1-G(r,i,h,j)
            for k,y in enumerate(tail,1):yield f'{i}_{j}_{k}',L+[col,y]
        B.append(2-G(r,i,1,6)-V(i)*Q(1,2))

def col26(r):
    B=begin(r)
    for i in range(8,13 if r==24 else 21,4):
        A=V(i)
        L=B+[1-A]
        if i==8:L+=[2*high(2)-G(r,i)-A]
        else:L+=[4-G(r,i)-2*A,2-G(r,i,2,6)-Q(1,2)*A]
        if i!=12:yield f'large_{i}',L
        else:
            yield 'deriv',L+[Q(r-i,2)*scale-V(r)-(r-i-1)*A]
            for j in range(4,9):yield f'large_{i}_{j}',L+[1-G(r,i,2,j)]
        B.extend(ball(r,i+2))
        if i==12:
            B.append(2-G(r,i,1,6)-Q(1,2)*A)
            if r==24:
                for j in range(4,9):yield f'unit_{i}_{j}',B+[1-G(r,i,1,j)]
                return
    yield 'unit_20',B

def check(r,ineq,weights):
    # The certificate uses ceiling-rounded lhs coefficients and a
    # floor-rounded constant. Recompute on the finer rational forms too.
    def score(grid):
        z=[Q(0)]*27
        for i,w in weights:
            assert type(w)==type(i)==int and w>=0 and 0<=i<len(ineq)
            c=ineq[i]
            for j,x in enumerate(c):
                if x:z[j]+=w*((-(-x*M//1)) if grid else x*M)
        S=10**8*M
        # Scaled dual Gram of the first r columns is 2 min(i,j);
        # the remaining singleton columns are orthogonal.
        norm=sum(z[i]*z[j]*2*min(i,j) for i in range(1,r+1) for j in range(1,r+1))
        norm+=sum(v*v for v in z[r+1:])
        return Q(-4*S*z[0]-norm,4*S*S)
    v=score(True)
    assert v>1 and score(False)>1
    return v

def check_all(n):
    asserts={'anchor':(22,), 'last26':(24,25)}[n]
    d=load(n)
    if n=='anchor':del d['initial']
    vals={}
    for r in asserts:
        for name,ineq in (col22() if r==22 else col26(r)):
            label=name if r==22 else str(r)+'_'+name
            vals[label]=check(r,ineq,d.pop(label))*10**12//1
    assert not d
    (HERE/(n+'_columns.json')).write_text(json.dumps(vals,indent=2)+'\n')
    print(n,len(vals),'minimum',min(vals.values()))
if __name__=='__main__':
    for tag in ('anchor','last26'):check_all(tag)
