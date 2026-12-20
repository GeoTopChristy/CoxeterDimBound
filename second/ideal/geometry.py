"""New, local, standard-library implementation for Appendix 'Ideal vertex links'."""
from fractions import Fraction as F
from math import isqrt, lcm, prod
from itertools import combinations as pairs_of, product, permutations
from functools import cache
from collections import Counter, defaultdict
from pathlib import Path
import json, csv
if not __debug__:
    raise ValueError('Remove -O')
HERE=Path(__file__).resolve().parent
SRC=HERE.parents[1]/'partIII'
C=F('3.657')
EPS=10**21
Z=F(0)
HALF=F(1,2)
ONE=F(1)
def root(x):
    assert isinstance(x,(int,F)) and x>=0
    return F(isqrt((x*EPS**2)//1),EPS)
def roof(x):
    a=root(x)
    return a if a*a==x else a+F(1,EPS)
def f2(s):
    """Upper bound on f(sqrt(s))."""
    return 4*roof(s)-s
def labels():
    # squared contact. 2*cos(pi/n) isolated between rational endpoints.
    out={3:F(1,4),4:HALF,6:F(3,4)}
    ret={k:(v,v) for k,v in out.items()}
    for k,g,a in [(5,lambda x:x*x-x-1,F('1.6')),
                  (7,lambda x:x**3-x*x-2*x+1,F('1.8')),
                  (8,lambda x:x**4-4*x*x+2,F('1.8'))]:
        b=F(2)
        assert g(a)<0<g(b)
        for _ in range(78):
            m=(a+b)/2
            if g(m)>0:b=m
            else:a=m
        ret[k]=(a*a/4,b*b/4)
    # 4x^3-3x=1/2, increasing for x>=1/2.
    assert 4*F('.939')**3-3*F('.939')<HALF
    assert ret[8][1]<F('.939')**2
    return dict(sorted(ret.items()))
LAB=labels()
def inv(a):
    n=len(a)
    p=[list(map(F,row))+[F(i==j) for j in range(n)] for i,row in enumerate(a)]
    for i in range(n):
        d=p[i][i]
        assert d>0
        p[i]=[x/d for x in p[i]]
        for j,row in enumerate(p):
            if i!=j and row[i]:
                p[j]=[v-u*row[i] for v,u in zip(row,p[i])]
    return [row[n:] for row in p]
def paths(r,typ):
    """Weighted Laplacian entries from affine Coxeter edges using squared marks."""
    if typ=='A':
        yield from ((i,(i+1)%(r+1),3) for i in range(r+1))
    elif typ in 'BD':
        yield 0,2,3
        yield 1,2,3
        for j in range(3,r-(typ=='D')+1):
            yield j-1,j,4 if j==r else 3
        if typ=='D':yield r-2,r,3
    elif typ=='E':
        i=0
        for length in {6:[2,2,2],7:[1,3,3],8:[1,2,5]}[r]:
            for j in range(length):
                yield i if j else 0,i+1,3
                i+=1
    else:
        tags={'C':[4]+[3]*(r-2)+[4],'F':[3,3,4,3],'G':[3,6]}[typ]
        yield from ((i,i+1,x) for i,x in enumerate(tags))
class Factor:
    def __init__(self,name):
        self.name=name
        k=name[0]
        r=self.rank=int(name[1:])
        self.ix=I=range(r+1)
        marks={'A':[1]*(r+1),'B':[1,1]+[4]*(r-2)+[2],
               'C':[1]+[2]*(r-1)+[1],'D':[1,1]+[4]*(r-3)+[1,1],
               'F':[1,4,9,8,2],'G':[1,4,3]}
        if k=='E':
            t={6:[3,2,1,2,1,2,1],7:[4,2,3,2,1,3,2,1],8:[6,3,4,2,5,4,3,2,1]}[r]
            marks[k]=[x*x for x in t]
        self.m=M=marks[k]
        assert len(M)==r+1 and min(M)==1
        a=[[F(m*(i==j)) for j in I] for i,m in enumerate(M)]
        for i,j,t in paths(r,k):
            v=M[i]*M[j]*LAB[t][0]
            assert root(v)**2==v
            a[i][j]-=root(v)
            a[j][i]-=root(v)
        assert not any(map(sum,a))
        self.L=a
        b=inv([x[:r] for x in a[:r]])
        for row in b:row.append(Z)
        b.append([Z]*(r+1))
        self.d=D=[[b[i][i]+b[j][j]-2*b[i][j] for j in I] for i in I]
        assert all(D[i][j]<=D[i][l]+D[l][j] for i in I for l in I for j in I)
        selected={'A':list(I),'B':[0,1,r],'C':[0,r],'D':[0,1,r-1,r],
                  'E':[3,8] if r==8 else [i for i in I if M[i]==1],
                  'F':[0,4],'G':[0,2]}[k]
        self.w={i:F(1,len(selected)) for i in selected}
        if k=='B':self.w={0:F(r,4*r-4),1:F(r,4*r-4),r:F(r-2,2*r-2)}
        w=self.w
        assert sum(w.values())==1
        self.v=sum(w[i]*w[j]*D[i][j] for i,j in pairs_of(w,2))
        edges=[(i,j) for i,j in pairs_of(w,2) if (a[i][j]<0 if k=='A' else D[i][j]<=2)]
        assert all(1<=D[i][j]<=2 and all(max(D[i][l],D[j][l])>=1 for l in I if M[l]<4) for i,j in edges)
        self.p=Z
        if edges:
            c=max(max(D[i][j]/2,1-D[i][j]/4) for i,j in edges)
            if name=='A1':c=HALF
            if k=='A':
                # cycle vertex-cover by DP on path, both initial states
                choices=[]
                for start in (0,1):
                    prev={start:start}
                    for _ in range(r):
                        prev={t:t+min(z for s,z in prev.items() if s or t) for t in (0,1) if t or 1 in prev}
                    choices.extend(v for end,v in prev.items() if end or start)
                cover=F(min(choices),r+1)
            else:
                cover=min(sum(w[i] for i in sub) for h in range(len(w)+1)
                          for sub in pairs_of(w,h) if all(i in sub or j in sub for i,j in edges))
            self.p=min(cover,self.v/c)
        if name!='A1':
            assert min(M[j]*D[i][j] for i in w for j in I if i!=j)>=F(4,3)
        # Orbits only use verified involutions, rotations and arm permutations.
        perm=[list(I)]
        if k=='A':perm.extend([[(i+z)%(r+1) for i in I] for z in range(1,r+1)])
        if k in 'BD':perm.append([1,0]+list(I)[2:])
        if k in 'CD':perm.append(list(I)[::-1])
        if name=='E6':
            perm.extend([[0]+[2*i+j for i in u for j in (1,2)] for u in permutations(range(3))])
        if name=='E7':perm.append([0,1,5,6,7,2,3,4])
        for p in perm:
            assert sorted(p)==list(I) and all(M[i]==M[p[i]] and w.get(i)==w.get(p[i]) and
                all(D[i][j]==D[p[i]][p[j]] for j in I) for i in I)
        self.group=perm
        self.reps=[]
        unseen=set(w)
        while unseen:
            i=min(unseen)
            self.reps.append(i)
            orbit={i}
            while True:
                larger=orbit.union(p[x] for p in perm for x in orbit)
                if larger==orbit:break
                orbit=larger
            unseen-=orbit
@cache
def factor(t):return Factor(t)
def vs(row):return sum((factor(t).v for t in row),Z)
def key(row):return tuple(sorted(row,key=lambda t:(-int(t[1:]),t)))
def title(row):return '+'.join(row)
def logs(name):
    return (HERE/(name+'.jsonl')).open('w',encoding='utf8',newline='\n')
def write(handle,**kw):
    print(json.dumps(kw,ensure_ascii=False,separators=(',',':'),default=str),file=handle)
def category(n,row,v):
    a,b=row.count('E7'),row.count('E8')
    if n>=24:
        if b>=2 and v>=2:return 'i'
        if a and v>=F('2.5') and ('A1' not in row or a>=2 or v>=F('2.621')):return 'ii'
        if b and v>=F('2.815'):return 'iii'
    if b>=2:return '88'
    if a:return '7'
    if b:return '8'
    if 'E6' in row:return '6'
    if n<=23 and 'F4' in row:return '4'
    return 'single' if len(row)==1 else 'other'
@cache
def seeds():
    types=[factor(k+str(j)) for i,k in enumerate('ACBD',1) for j in range(i,25)]
    types+=[factor(s) for s in ('E6','E7','E8','F4','G2')]
    types.sort(key=lambda t:(-t.rank,t.name))
    scale=lcm(1000,*(a.denominator for t in types for a in (t.v,t.p)))
    vals=[(t.name,t.rank,int(scale*t.v),int(scale*t.p)) for t in types]
    coeff=[1]+[0]*24
    for t in types:
        for i in range(t.rank,25):coeff[i]+=coeff[i-t.rank]
    links=defaultdict(list)
    with logs('seeds') as out:
        for n in range(22,26):
            all_count=v_ok=0
            rows={}
            def visit(length,first,row,v,p):
                nonlocal all_count,v_ok
                if not length:
                    all_count+=1
                    if 1000*v>=3657*scale:return
                    v_ok+=1
                    if 1000*v>=3000*scale+657*max(0,scale-p):return
                    assert row not in rows
                    val=F(v,scale)
                    group=category(n,row,val)
                    rows[row]=(val,F(p,scale),group)
                    links[group].append((n,row))
                    write(out,n=n,row=title(row),v=val,p=F(p,scale),tag=group)
                else:
                    for j in range(first,len(vals)):
                        name,r,x,y=vals[j]
                        if r<=length:visit(length-r,j,row+(name,),v+x,p+y)
            visit(n-1,0,(),0,0)
            print(n,all_count,v_ok,len(rows),Counter(v[2] for v in rows.values()))
            assert coeff[n-1]==all_count
            assert (all_count,v_ok,len(rows))==[(142414,18873,1424),(218587,15957,1056),(331969,13101,747),(502237,10559,548)][n-22]
            for file in (['product','grid','short'] if n<=23 else ['open']):
                expected={k for k,(_,_,g) in rows.items() if
                    {'product':len(k)>1,'grid':len(k)>1 and g not in ('88','7','8'),
                     'short':g=='other','open':g not in ('i','ii','iii')}[file]}
                observed=set()
                with (SRC/f'{file}{n}.tsv').open(encoding='utf8') as fp:
                    reader=csv.reader(fp,delimiter='\t')
                    names=next(reader)
                    for fields in reader:
                        k=key(fields[0].split('+'))
                        assert k not in observed and k in expected,(file,n,k)
                        observed.add(k)
                        for i,label in enumerate(('V','P')):
                            if label in names:assert F(fields[names.index(label)])==rows[k][i]
                assert expected==observed,(file,n,expected-observed)
    return links
if __name__=='__main__':seeds()
