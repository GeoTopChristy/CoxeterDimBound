"""Independent of the older lambda=4/9 tables. Two E8 factors and pure connected graphs."""
from tower import *
from product import designs,model,dp,direct,passes
from central import radical, info
from fan import verify
if not __debug__:raise RuntimeError('Enable assertions')
def pair():
    m,D=info(8)
    assert m==[6,3,4,2,5,4,3,2,1]
    assert D[0][4]==Q(1,15)
    assert min(D[8][0],D[8][4])==Q(8,5)
    assert all(m[j]**2*max(D[j][0],D[j][4])>=Q(8,5)for j in range(9))
    assert min(max(Q(m[j]**2,4),Q(1,2))*max(D[j][0],D[j][4]) for j in (2,5,6,7,8))>=Q(3,5)
    for j,k in combinations(range(9),2):
        if m[j]+m[k]<=4:assert max(m[j]**2*D[i][j]+m[k]**2*D[i][k]for i in (0,4))>=Q(12,5)
    assert D[0][3]+D[6][3]==1 and D[0][8]+D[6][8]==3
    assert D[0][3]+Q(9,4)*D[5][1]==Q(23,24)
    assert D[0][8]+Q(9,4)*D[5][8]>5
    assert D[5][1]+D[2][1]-Q(4,9)==Q(1,36)
    assert D[5][8]+D[2][8]==Q(13,4)
    assert 2*Q('2.657')-1<Q('2.09')**2
    def f(u):return 4*radical(u)[1]-u
    for j in range(100,209):
        a,b=Q(j,100),Q(j+1,100)
        for d,V in [(Q(8,5)*(1+a*a),max(Q(4,5)*b,f(b*b/30))),
                    (3*a*a,2*b/3),(5*a*a,f(b*b/24)),(Q(13,4)*a*a,f(b*b/36))]:
            u=radical(d)[0]-radical(Q('2.657'))[1]
            assert u>0 and 1+u*u>V
    print('two E8, supports and 436 interval tests OK')
    ds=[(t,r,V,model(t,r,V))for t,r,V in designs(32)]
    for m in (30,31,32):
        total,first,last=dp(ds,m)
        T=list(direct(ds,m))
        L=[(l,x)for l,x,y in T if passes(x,y)]
        assert len(T)==first and len(L)==last
        assert all(l.count('E8')>=2 and x>=2 for l,x in L)
        print('ideal',m+1,total,first,last,'pair excluded',min(x for l,x in L))
def single(write=False):
    data=json.loads((base/'summitA.json').read_text())
    for n in range(32,34):
        b=Block('A',n)
        assert b.check(False,M,data[str(n)],ext=False)
        print('A',n,b.cells,'nodes')
        for k in 'BD':
            verify(k,n,write)
            assert (base/('fan'+k+str(n)+'.tsv')).read_text().splitlines()==['group\twalls']
if __name__=='__main__':
    import sys
    pair()
    single('--tables' in sys.argv)

