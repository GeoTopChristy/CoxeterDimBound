"""Independent certificate for the descent lemma. No imports from the main checker.
Columns in the table are multipliers for symmetric pairs, in ten-thousandths."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__:raise RuntimeError('Enable assertions')
weights=[
    [2810],
    [2251,953],
    [1732,1795],
    [808,0,3218],
    [520,0,3836],
    [304,0,4329,0],
    [210,0,4114,561],
    [120,0,4056,0,954],
    [49,0,3982,0,1313],
    [0,0,4030,0,819,699],
    [0,0,4021,0,545,1183],
    [0,0,3965,0,678,668,623],
    [0,0,3928,0,721,394,1064],
    [0,0,3912,0,603,621,575,557],
    [0,0,3893,0,546,706,319,957],
    [0,0,3871,0,519,656,472,555,489],
    [0,0,3848,0,489,655,509,352,843],
    [1683,0,2487,0,886,369,623,405,512,441],
    [682,0,3283,0,648,522,537,447,494,446],
    [0,3181,0,1173,289,736,424,499,473,452],
    [0,0,3806,0,473,607,477,501,307,770],
]
M=10**13
def floor_sqrt(s):
    a=Q(isqrt((s*M*M)//1),M)
    assert a*a<=s<(a+Q(1,M))**2
    return a
def upper_sqrt(s):return floor_sqrt(s)+Q(1,M)
def inverse(t2):
    # Greatest grid y with 4 y^2/(1+y^2)^2 <= t2.
    l,h=0,M
    assert 0<t2<1
    while h>l+1:
        m=(l+h)//2
        if (2*m*M)**2*t2.denominator<=t2.numerator*(M*M+m*m)**2:l=m
        else:h=m
    return Q(l,M)
def calc(r,skip,w):
    n=r+1
    ids=range(1,n)
    # A_r in the sum-zero subspace. These are N/sqrt(2) times the duals.
    U=[[n*int(k<i)-i for k in range(n)]for i in range(n)]
    C=[[Q(2*sum(a*b for a,b in zip(x,y)),n*n)for y in U]for x in U]
    D=[C[i][i]for i in range(n)]
    def qualify(i,j):
        k2=C[i][j]**2/(D[i]*D[j])
        k=floor_sqrt(k2)
        assert k>=Q(1,2) and 4*k2==D[i]*D[j]*(1-k2)**2
        # Lower P using independent numerator and denominator enclosures.
        p=(1+k)*(1+k-upper_sqrt(2-2*k))/(4*upper_sqrt(k2))
        def avg(a,b):return max(a+b,(1+k)*max(a,b))/2
        A2=(D[i]+D[j]+2*C[i][j])/4-1
        def simple(h):
            B2=(D[h]+C[i][j])**2/(4*D[h])
            return inverse(A2/B2)
        q=[p,avg(simple(i),simple(j))]
        for f,g in ((i,j),(j,i)):
            t=f if f<g else n-f
            side=int(f>g)
            if skip[side]==t:continue
            finite=inverse(k2) if t<=2 else k
            q.append(avg(finite,1-upper_sqrt(1/D[g])))
            # Reconstruct every allowed mixed support. Parallel contact when t=1.
            for e in ((0,1) if t<=2 else (1,)):
                S=[f,1 if f<g else r]+[g]*e
                A=sum(C[u][v]for u in S for v in S)/4-1
                B=sum(C[f][u]for u in S)**2/(4*D[f])
                assert A==sum(C[g][u]for u in S)**2/(4*D[g])
                assert A/B==(4*k2/(1+k2)**2 if e else k2)
        return min(q)
    m=len(w)
    assert 2*m<r and all(t>=0 for t in w)
    pairs=[(i,Q(a,10000)) for i,a in enumerate(w,1)]
    pairs+= [(r-i,a) for i,a in pairs]
    alpha=[Q(0)]*n
    L=Q(0)
    for i,x in pairs:
        L+=x*qualify(i,i+1)
        alpha[i]+=x/2
        alpha[i+1]+=x/2
    # Unsymmetrized quadratic form in all r directions.
    energy=2*L-sum(alpha[i]*alpha[j]*upper_sqrt(C[i][j]**2/(D[i]*D[j]))
                   for i in ids for j in ids)
    assert energy>min(1,Q(r,21))
    print('A',r,skip,'floor x 10^10',energy*10**10//1)
cases=[(r,(0,0)) for r in range(4,21)]+[(21,t)for t in ((1,1),(1,2),(2,2))]+[(22,(0,0))]
for (r,skip),w in zip(cases,weights,strict=True):calc(r,skip,w)
a,b,c=[inverse(Q(1,z))**2 for z in (5,4,3)]
assert min(a,2*b/3,c/2)>Q(1,21)
print('21 rows and small-rank inequalities passed')


for r,u,v in [(2,Q(3,4),Q(1)),(3,Q(25,24),Q(11,8))]:
    g=Q(2*r,r+1)
    h=Q(2*(r-1),r+1)
    assert (g+h)**2/(4*g)==u
    assert (g+2*h+2*h)/4==v
    lower=Q(1,4) if r==2 else v-1
    assert lower/u>=Q(1,3)
print('short projections passed')
