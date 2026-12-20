"""Additional arithmetic/coverage checks for A.1 and C.2 of lemma.md.
No imports from the energy verifier. Equation labels refer to audit.md."""
from fractions import Fraction as Q
from itertools import combinations,product
if not __debug__:raise RuntimeError("Enable assertions")
# d=1-1/(4(1-u^2)).  y=u^2, 0 <= y < 1.
# m=4
y=Q(1,2)
d=1-Q(1,4)/(1-y)
assert 1/(4*d)==Q(1,2)
assert (1-d)/d==1
assert y*(1-d)**2/d**2==Q(1,2)
assert Q(1,2)>=d
# m=5, y=(3+sqrt(5))/8. Polynomial values are reduced in Q[s]/(s^2-5).
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def mul(a,b):return (a[0]*b[0]+5*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(x,a):return (x*a[0],x*a[1])
def sub(a,b):return add(a,scale(-1,b))
one=(Q(1),Q(0))
u=(Q(1,4),Q(1,4))
y=mul(u,u)
d=(Q(1,2),-Q(1,10))
assert y==(Q(3,8),Q(1,8))
assert scale(4,mul(sub(one,d),sub(one,y)))==one
assert scale(4,mul(d,scale(Q(1,2),add(one,u))))==one
a,b=sub(mul(u,sub(one,d)),d)
assert b>0 and a+2*b>0
# m>=6: even one contact of 1/2 gives a nonpositive projection.
assert Q(1,4)/(1-Q(3,4))==1
# In both ranks, two contacts on one wall already exceed the projection budget.
assert Q(1,2)/(1-Q(1,2))>=1
print('I2: projection cases m=4, m=5, m>=6 passed')
# D4: direct inverse check, all binary new attachments and pairs.
G=[[Q(1)if i==j else -Q(1,2)if min(i,j)==0 else Q(0)for i in range(4)]for j in range(4)]
C=[[4 if i==j==0 else 2 if i==j or min(i,j)==0 else 1 for i in range(4)]for j in range(4)]
assert all(sum(G[i][k]*C[k][j]for k in range(4))==int(i==j)for i,j in product(range(4),repeat=2))
def dot(a,b):return sum(a[i]*C[i][j]*b[j]for i,j in product(range(4),repeat=2))
S=list(product([Q(0),Q(1,2)],repeat=4))
T=[a for a in S if dot(a,a)<1]
assert len(T)==4 and all(not a[0]and sum(a)<=Q(1,2)for a in T)
values=set()
for a,b,c in product(T,T,[Q(0),Q(1,2)]):
    p=(c+dot(a,b))**2/((1-dot(a,a))*(1-dot(b,b)))
    if p<1:values.add(p)
assert values=={0,Q(1,4),Q(1,2)}
print('D4: 16 attachments, 32 pair cases, projected squared cosines 0,1/4,1/2')
# Finite-finite: at either deletion the new node may meet each retained
# subpath at most once. On the full path this bounds the support size by 3.
def at_most_one_each(S,i):
    return sum(x<i for x in S)<=1 and sum(x>i for x in S)<=1
def path_supports():
    total=0; mixed=0
    for r in range(4,23):
        for i in range(1,r):
            j=i+1
            good=[]
            for n in range(2,4):
                for S in combinations(range(1,r+1),n):
                    if not any(b-a==1 for a,b in zip(S,S[1:])):continue
                    if at_most_one_each(S,i)and at_most_one_each(S,j):good.append(S)
            assert good==[(i,j)]
            total+=1
            # Orient the finite side on the left, including reversed labelling.
            for f in (i,r-i):
                for touch in (0,1):
                    a=[1,f]+[f+1]*touch
                    # At f its two neighbours and the new wall cannot be independent.
                    if f>=3 and not touch:
                        assert f-1 not in a and f+1 not in a
                        continue
                    N=r+1
                    def gram(k,l):return Q(2*min(k,l)*(N-max(k,l)),N)
                    g=f+1
                    h=sum(gram(k,l)for k,l in product(a,repeat=2))/4-1
                    assert h==gram(g,g)*(1+touch)**2/4
                    proj=sum(gram(f,k)for k in a)**2/(4*gram(f,f))
                    assert proj-h==(1/gram(f,f)if touch else Q(f+1,2*f))
                    mixed+=1
    print('Paths: adjacent positions',total,'oriented mixed supports',mixed)
path_supports()
