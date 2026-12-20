"""A high fibre over an affine E factor. Exact interval and variance checks."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from product import diagram,length
if not __debug__:raise RuntimeError("Keep assertions enabled.")
S=10**10
def radical(x):
    x=Q(x)
    a=Q(isqrt(x.numerator*S*S//x.denominator),S)
    return a,a if a*a==x else a+Q(1,S)
def spectrum():
    yield 3,Q(1,2),Q(1,2)
    yield 4,*radical(Q(1,2))
    l,u=radical(5)
    yield 5,(1+l)/4,(1+u)/4
    yield 6,*radical(Q(3,4))
    P=lambda x:8*x**3-4*x*x-4*x+1
    a,b=Q('.9009688679'),Q('.900968868')
    assert P(a)<0<P(b)
    yield 7,a,b
    l,u=radical(2)
    yield 8,radical((2+l)/4)[0],radical((2+u)/4)[1]
    x=Q('.939')
    assert 4*x**3-3*x<Q(1,2)and x*x>Q(7,8)
@lru_cache(None)
def info(r):
    _,m,c=diagram('E',r)
    D=[[length('E',r,c,i,j)for j in range(r+1)]for i in range(r+1)]
    return [isqrt(w)for w in m],D
def branches(r,far=False,small=False):
    m,D=info(r)
    L=[[D[i][0]+D[j][0]-D[i][j]for j in range(r+1)]for i in range(r+1)]
    size=(Q('3.657')-Q(7,4))/(Q(3,4)if r==7 else Q(1,2))
    T=Q(1,4)
    if far:
        assert r==8
        size=Q('1.16')**2
        T=Q('.19')
        assert 4*radical(T)[1]-T<Q('1.56')
        # even a single retained contact >=cos(pi/9) is too expensive
        assert size*(1-Q('.939')**2)<T*Q('.939')**2
    if small:
        assert r==7
        size=Q(2);T=Q('.233')
        assert 4*radical(T)[1]-T<Q('1.70')
        assert size*(1-Q('.939')**2)<4*T*Q('.939')**2
        assert all(D[j][0]*Q('.939')**2>1 for j in range(r+1)if m[j]==1)
    assert 16*size<Q(7,4)**2*m[0]**2 and (Q('.939')*m[0])**2>size/T
    cols=list(spectrum())
    def walk(j,b,k,K,z,Z):
        if k*k>=size/T or z>=1-T/2:return
        if j>r:
            if K*K<Q(1,2):return
            lo=max(T/2,k*k/(size/T))
            lim=1-z-lo
            # q strictly below lim
            if lim<=0:return
            root=[(0,0)]
            if lim>Q(1,4):root.append((Q(1,4),Q(1,4)))
            if lim>Q(1,3):root.append((Q(1,3),lim))
            if far:root=[(x,x)for x in (Q(0),Q(1,2))if x<lim]
            gaps=[]
            for i in range(1,r+1):
                a=z-1+k*k*D[i][0]-K*sum(y*L[i][p]for p,n,x,y in b)
                A=Z-1+K*K*D[i][0]-k*sum(x*L[i][p]for p,n,x,y in b)
                # admissible q: a+q < -lo, A+q > lo, or a+q <= 0 <= A+q
                gaps.append((a,A))
                W=[]
                for x,y in root:
                    if a+x < -lo:W.append((x,min(y,-lo-a)))
                    if A+y > lo:W.append((max(x,lo-A),y))
                    if a+x<=0<=A+y:W.append((max(x,-A),min(y,-a)))
                root=sorted(set(W))
            for x,y in root:
                if x<lim:yield tuple((p,n)for p,n,_,_ in b),x,y
            return
        yield from walk(j+1,b,k,K,z,Z)
        for n,l,u in cols:
            x,y=m[j]*l,m[j]*u
            a=x*x*D[j][0]+x*sum(v*L[j][p]for p,_,v,w in b)
            A=y*y*D[j][0]+y*sum(w*L[j][p]for p,_,v,w in b)
            if a+z>=1-T/2 or (k+x)**2>=size/T:break
            yield from walk(j+1,b+[(j,n,x,y)],k+x,K+y,z+a,Z+A)
    return list(walk(0,[],Q(0),Q(0),Q(0),Q(0)))
def upperquad(p,a,b):
    c,e,g=p
    xs=[a,b]
    if g<0 and a<-e/(2*g)<b:xs.append(-e/(2*g))
    return max(c+e*x+g*x*x for x in xs)
def variance(r,idx,q,p,lower=1,upper=None,linear=(),cap=(),pen=0):
    """One row of integer weights; p_i at the old i-th vertex."""
    m,D=info(r)
    k=Q(m[idx],2)
    lo=Q(lower);hi=min(Q('1.954')if r==8 else Q('1.595'),k*radical(2)[1])
    if upper!=None:hi=min(hi,Q(upper))
    assert lo<=hi
    c=a=b=Q(0)
    total=sum(p.values())
    for i,w in p.items():
        z=D[i][idx]-(1-q)/k**2
        if i in cap:
            c+=w*Q('3.657')
        elif not z:
            if i in linear:a+=w*Q(4,m[i])
            else:c+=w*Q('2.829')
        else:
            s=abs(z)
            if z>0:
                assert s*hi**2<4 and 4*radical(s)[0]>=2*s*k+s*hi,(r,idx,q,i,s,hi)
            a+=w*4*radical(s)[1]
            b-=w*s
        b-=sum(Q(w*u,total)*D[i][j]for j,u in p.items()if j<i)
    return upperquad((c/total+pen,a/total,b/total-pen),lo,hi)
def trials():
    yield 'E7-1',variance(7,1,0,{3:32,6:32,4:18,7:18})
    yield 'E7-3',variance(7,3,0,{1:50,4:25,6:15,7:10},linear=(6,))
    yield 'E7-1q25',variance(7,1,Q(1,4),{2:14,5:14,3:13,6:13,4:23,7:23},linear=(3,6))
    yield 'E7-1q7/12',variance(7,1,Q(7,12),{2:38,5:38,4:12,7:12},linear=(2,5),cap=(4,7))
    yield 'E8-1q3/8',variance(8,1,Q(3,8),{2:44,3:2,5:38,8:16},linear=(5,),cap=(8,))
    yield 'E8-3q1/3',variance(8,3,Q(1,3),{1:28,5:9,6:47,8:16},linear=(6,),cap=(8,))
    yield 'E8-7',variance(8,7,0,{1:54,2:15,8:31})
    yield 'E8-1',variance(8,1,0,{2:78,3:86,5:220,6:417,8:199},linear=(6,),cap=(8,))
    yield 'E8-3',variance(8,3,0,{1:215,6:457,7:36,8:292},linear=(7,))

@lru_cache(None)
def check():
    for r in [7,8]:
        split=branches(r)
        print('E',r,len(split),'intervals')
        out=[]
        for b,x,y in split:
            s=''.join(str(i)for i,n in b)
            if (s in ('4','7')and r==7):
                assert b[0][1]==4
            else:assert all(n==3 for i,n in b)
            if 0==x==y:out.append(s)
            else:
                out.append((s,x,y))
            print(b,x,y)
        if r==7:
            assert out==['7','6','47','4','3','1',('1',Q(1,4),Q(1,4)),
                         ('1',Q(3,8),Q(11,24)),('1',Q(7,12),Q(7,12)),'17','14']
        else:
            assert out==['7','3',('3',Q(1,3),Q(1,3)),'1',('1',Q(3,8),Q(3,8))]
    assert Q('2.829')**2>8 and Q('1.595')**2>Q('1.907')*4/3 and Q('1.954')**2>Q('1.907')*2
    limits={'E7-1q25':Q('1.975'),'E8-1':Q('1.764'),'E8-3':Q('2.315')}
    for name,x in trials():
        print(name,int(x*10**8)+1,'/10^8')
        assert x<limits.get(name,Q(7,4))
    assert variance(7,1,Q(1,4),{2:36,3:464,5:36,6:464},linear=(3,6),pen=1)<Q(7,4)
    assert variance(7,1,Q(1,4),{2:14,5:14,3:13,6:13,4:23,7:23},linear=(3,6),pen=Q(1,4))<Q('1.871')
    # E7-47; E7-1 with q in [3/8,11/24]; E7-14,17
    a=radical(2)[1]
    assert upperquad((0,2,-1),1,a)<Q(7,4)
    assert upperquad((0,4*radical(Q(5,24))[1],-Q(5,24)-Q(1,4)),1,a)<Q(7,4)
    h=Q('1.595')
    assert 4*h/3-h*h/9<Q('1.85') and (radical(Q('.1'))[1]+radical(Q('1.907'))[1])**2<3
    # E8-1 with h>sqrt2.  Unrelated ideal factors obey the same gap at sqrt2.
    m,d=info(8)
    A=(458*a+342*Q(4,3))/1000
    p={3:458,6:342,8:200}
    B=sum(Q(w*v,10**6)*d[i][j]for i,w in p.items()for j,v in p.items()if j<i)
    assert upperquad((Q('3.657')/5,A,-B),1,2)<Q(7,4)
    def short(y):return variance(8,1,0,{2:148,5:217,6:468,8:168},upper=y,linear=(6,),cap=(8,))
    assert short(a)<Q('1.756')and short(Q('1.38'))<Q(7,4)
    assert Q('1.024')-Q('1.38')**2*4/9<Q('.18')
    assert 4*radical(Q('.18'))[1]-Q('.18')<Q('1.744')
    print('Central support and exceptional contacts: OK')
def main():
    check()
if __name__=='__main__':main()
