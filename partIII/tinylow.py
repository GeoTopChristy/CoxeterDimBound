"""Independent small-rank bounds, strict low cusp and simultaneous replacements."""
from refine23 import *
from itertools import combinations
def pr(t):return js(t)**2//M
def exact_rank():
 a,b=Q(90096,100000),Q(90097,100000)
 def poly(t):return 8*t**3-4*t**2-4*t+1
 assert poly(a)<0<poly(b) and b*b<Q('.82')
 c,C=(3+low(5))/8,(3+high(5))/8
 z=(2+low(2))/4
 d=Q(485,1000)
 assert Q(1,4)/(1-b*b)<Q(3,2) and Q(1,2)/(1-C)<Q(3,2)
 assert (1/(4*(1-z))-1)/(1/(4*(1-z))-Q(1,4))>d
 assert 1/(4*(1-z))>Q(146,100)
 assert 1/(4*(1-a*a))>Q(13,10) and 1/(2*(1-c))>Q(13,10) and 2*c>Q(13,10)
 assert Q(3,4)/(1-d)<Q(146,100)
 assert (1-Q(3,4)/Q(13,10))/Q('.82')>d
 assert 2*high(Q(1,2))<Q(146,100) and low(Q(1,2))/(Q(1,2)*(1+high(Q(1,2)))**2)>d
 assert 1/(2*(1-low(Q(1,2))))>Q(146,100)
 assert Q(1,4)/(1-C)<Q(3,4) and Q(1,4)/(1-c)<1
 assert 1/(2*(1-low(c)))>2
 assert 1/(2*(1-high(Q(1,2))))<2
 assert 3*Q(1,2)+2*low(Q(1,2))**2>2
 assert (M-down(1,2)-1)**2>=85786437*M
 assert pr(Q(2,3))>267000000 and Q(3,2)-high(Q(3,8))>Q(3,4)
 assert (1-Q(1,2)/Q(4,5))**2>Q(102,1000)
 assert Q(1,2)/(Q(3,4))>d and Q(3,8)/Q(3,4)>d
 # The direct J-lower for the opposite position, and the affine case.
 assert pr(Q(1,3))==101020514 and pr(Q(4,9))==145898032 and pr(d)==164391732
Y=pr(Q(1,3))
Z0=pr(Q(485,1000))
def tiny(F,P):
 A=[i for i,s in enumerate(F)if s=='A1']
 I=[i for i,s in enumerate(F)if s=='I2']
 E=[i for i,s in enumerate(F)if s.lower()=='a1']
 exc=any(u[0].islower()for u in F)
 L=P.copy()
 for i,s in enumerate(F):
    if s=='I2':L[i]=max(P[i],Y if 'a1'in F else pr(Q(4,9))if 'a2'in F else Z0)
    if s=='B2':L[i]=max(P[i],Z0)
 if sum(L)>=M:return 'two',None
 if A and len(E)>=2 and sum(L)+267000000-max(L[i]for i in E)<M:
    return 'wide',L
 for i in A:
    L[i]=max(P[i],pr(Q(1,4))if 'a1'in F else Y if exc else 85786437)
 if sum(L)>=M:return 'one',None
 if 'a1'not in F or not(A or I):return 'left',L
 assert F.count('a1')==1
 # Every subset of the weak components may use the cusp at the same a1.
 budget=M+1
 for bits in product([0,1],repeat=len(A+I)):
    weak={i for i,b in zip(A+I,bits)if b}
    price=L.copy()
    for i in A+I:
        if i not in weak:price[i]=max(price[i],Y if i in A else Z0)
    cost=sum(price)
    for k in range(2,min(3,len(weak))+1):
        for S in combinations(sorted(weak),k):
            d=sum(Q(1,4) if i in A else Q(1,3)for i in S)
            if d<1:cost=max(cost,sum(price)-sum(price[i]for i in S)+pr(d))
    budget=min(budget,cost)
 if budget>=M:return 'swap',None
 return 'left',L
def tinycheck(n,write=False):
 dst=base/f'tiny{n}.tsv'
 cnt=Counter()
 src=(base/f'pair{n}.tsv').read_text().splitlines()
 left=src[:1]
 for raw in src[1:]:
    z,f,p=raw.split()
    F=f.split('+');P=list(map(int,p.split(',')))
    name,L=tiny(F,P)
    cnt[name]+=1
    if L is not None:
        assert sum(L)<M and all(x<=y for x,y in zip(P,L))
        left.append(z+'\t'+f+'\t'+','.join(map(str,L)))
 if write:dst.write_text('\n'.join(left)+'\n')
 assert dst.read_text().splitlines()==left
 print(n,'in',len(src)-1,'cases',cnt,'out',len(left)-1)
if __name__=='__main__':
 exact_rank()
 for n in (23,22):tinycheck(n)

