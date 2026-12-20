from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
from math import isqrt
if not __debug__:raise RuntimeError("Keep assertions enabled.")
base=Path(__file__).resolve().parent
def designs(m=22):
 for r in range(1,m+1):
  yield 'A'+str(r),r,Q(r*(r+2),6*(r+1))
  if r>=2:yield 'C'+str(r),r,Q(r,4)
  if r>=3:yield 'B'+str(r),r,Q(r*r,8*(r-1))
  if r>=4:yield 'D'+str(r),r,Q(r+2,8)
  if r==2:yield 'G2',2,Q(1,3)
  if r==4:yield 'F4',4,Q(1,2)
  if r==6:yield 'E6',6,Q(8,9)
  if r==7:yield 'E7',7,Q(3,4)
  if r==8:yield 'E8',8,Q(1,2)
def diagram(t,r):
    a=[]
    def join(i,j,m=3):a.append((i,j,m))
    if t=='A':
        w=[1]*(r+1)
        if r==1:join(0,1,0)
        else:
            for i in range(r+1):join(i,(i+1)%(r+1))
    elif t in 'BD':
        w=[1,1]+[4]*(r-(2 if t=='B' else 3))+([2] if t=='B' else [1,1])
        join(0,2);join(1,2)
        for i in range(2,r-1):join(i,i+1)
        if t=='B':join(r-1,r,4)
        else:join(r-2,r)
    elif t=='C':
        w=[1]+[2]*(r-1)+[1]
        for i in range(r):join(i,i+1,4 if i==0 or i==r-1 else 3)
    elif t=='E':
        arms={6:(2,2,2),7:(1,3,3),8:(1,2,5)}[r]
        c={6:3,7:4,8:6}[r];w=[c*c]
        for l in arms:
            k=0
            for h in range(l,0,-1):
                assert c*h%(l+1)==0
                j=len(w);join(k,j);w.append((c*h//(l+1))**2);k=j
    elif t in 'FG':
        w=[1,4,9,8,2] if t=='F' else [1,4,3]
        for i,m in enumerate([3,3,4,3] if t=='F' else [3,6]):join(i,i+1,m)
    else:raise ValueError(t)
    assert len(w)==r+1 and min(w)==1 and all(type(u)==int and u>0 for u in w)
    g=[{} for _ in w];c=[{} for _ in w]
    for i,j,m in a:
        assert i!=j and j not in g[i]
        g[i][j]=g[j][i]=m
        k=w[i]*w[j]*{0:4,3:1,4:2,6:3}[m]
        assert isqrt(k)**2==k
        c[i][j]=c[j][i]=Q(isqrt(k),2)
    assert [sum(x.values()) for x in c]==w
    return g,w,c


def length(t,r,c,a,b):
    if t=='A':
        k=abs(a-b)
        return Q(2*k*(r+1-k),r+1)
    ds={a:Q(0)};stack=[a]
    for x in stack:
        for y,z in c[x].items():
            if y not in ds:
                ds[y]=ds[x]+1/z
                stack.append(y)
    return ds[b]
def model(name,r,V):
    t=name[0]
    g,marks,c=diagram(t,r)
    if t=='A':pr={i:Q(1,r+1)for i in range(r+1)}
    elif t=='B':pr={0:Q(r,4*(r-1)),1:Q(r,4*(r-1)),r:Q(r-2,2*(r-1))}
    elif t=='D':pr={i:Q(1,4)for i in [0,1,r-1,r]}
    elif name=='E6':pr={i:Q(1,3)for i in [2,4,6]}
    else:
        i={'E7':4,'E8':3}.get(name,0)
        pr={i:Q(1,2),r:Q(1,2)}
    assert sum(pr.values())==1
    def dist(i,j):return length(t,r,c,i,j)
    assert sum(a*b*dist(i,j)for i,a in pr.items()for j,b in pr.items()if i<j)==V>=Q(r,16)
    E=[(i,j) for i in pr for j in pr if i<j and dist(i,j)<=2]
    if not E:return Q(0)
    # If R^2>H its center projects to a node of squared mark <4.
    for i,j in E:
        assert 1<=dist(i,j)<=2
        assert all(max(dist(i,k),dist(j,k))>=1 for k,w in enumerate(marks)if w<4)
    if t=='A':
        assert all((i,i+1)in E for i in range(r))and (0,r)in E
        mass=Q((r+2)//2,r+1)
    else:
        # all subsets of the (at most four) default vertices
        from itertools import combinations
        mass=1-max(sum(pr[i]for i in s)for k in range(len(pr)+1)
                   for s in combinations(pr,k)if all(i not in s or j not in s for i,j in E))
    if name=='A1':slope=Q(1,2)
    else:
        slope=max(max(dist(i,j)/2,1-dist(i,j)/4)for i,j in E)
    return min(mass,V/slope)
caps=Q(3657,1000)
def passes(V,P):
    return V<3+max(0,1-P)*(caps-3)
def direct(ds,m):
    # unordered multiset recursion; pruning only by additive variance
    def visit(n,i,v,p):
        if n==0:
            yield (),v,p
            return
        for j in range(i,-1,-1):
            name,r,V,P=ds[j]
            if r<=n and v+V+Q(n-r,16)<caps:
                for l,x,y in visit(n-r,j,v+V,p+P):yield (name,)+l,x,y
    yield from visit(m,len(ds)-1,Q(0),Q(0))
def dp(ds,m):
    counts=[Counter()for j in range(m+1)];counts[0][Q(0),Q(0)]=1
    alltypes=[0]*(m+1);alltypes[0]=1
    for _,r,V,P in ds:
        for n in range(r,m+1):
            alltypes[n]+=alltypes[n-r]
            for (v,p),num in counts[n-r].items():
                a,b=v+V,min(Q(1),p+P)
                if a+Q(m-n,16)<caps:counts[n][a,b]+=num
    return alltypes[m],sum(counts[m].values()),sum(num for (v,p),num in counts[m].items()if passes(v,p))
def main():
    def write(name,L):
        (base/name).write_text('\n'.join(L)+'\n',encoding='ascii')
    ds=[(t,r,V,model(t,r,V))for t,r,V in designs()]
    write('product_types.tsv',['graph\trank\tV\tP']+['\t'.join(map(str,row))for row in ds])
    print(len(ds),'affine types checked')
    for m in [21,22]:
        total,vcount,pcount=dp(ds,m)
        A=list(direct(ds,m))
        assert vcount==len(A)
        L=[row for row in A if passes(*row[1:])]
        assert pcount==len(L)
        Z=[row for row in L if len(row[0])>1]
        assert len(set(l for l,v,p in Z))==len(Z)
        write('product%d.tsv'%(m+1),['graph\tV\tP']+['+'.join(l)+'\t'+str(v)+'\t'+str(p) for l,v,p in Z])
        print('dimension',m+1,'all',total,'variance',vcount,'after pair test',pcount,'disconnected',len(Z))
        print('by number of E7 or E8',sorted(Counter(sum(s in ("E7","E8")for s in l)for l,v,p in Z).items()))
if __name__=='__main__':main()
