"""Full affine coverage, independent of the order of the earlier sieves."""
from cuspmetric import *
from math import lcm
def coefficients(t):
    m,D,p,_=metric(t)
    assert all(x==1 or x>=2 for x in m) and 1 in m
    if t[0]=='A':
        d=len(m)
        edges=[(i,(i+1)%d)for i in range(d)]
        mass=Q((d+1)//2,d)
    else:
        edges=[(i,j)for i,j in combinations(p,2) if D[i][j]<=2]
        mass=min(sum(p[j]for j in S)for k in range(1+len(p))for S in combinations(p,k)
                 if all(i in S or j in S for i,j in edges))
    c=Q(0)
    for i,j in edges:
        d=D[i][j]
        assert 1<=d<=2
        assert all(max(D[i][k],D[j][k])>=1 for k in range(len(m)) if m[k]<4)
        c=max(c,d/2,1-d/4)
    if t=='A1':c=Q(1,2)
    assert P[t]==(min(mass,V[t]/c) if edges else 0),t
    for i in p:
        if t!='A1':assert all(m[j]*D[i][j]>=Q(4,3)for j in range(len(m))if j!=i)
def check():
    for t in sorted(V):coefficients(t)
    scale=lcm(1000,*(a.denominator for w in (V,P)for a in w.values()))
    # Group by nonincreasing rank. Minimum remaining cost uses even
    # types/indices that have already been passed.
    types=sorted((-int(t[1:]),t,int(scale*V[t]),int(scale*P[t]))for t in V)
    cheap=[0]
    for r in range(1,35):cheap.append(min(v+cheap[r+s]for s,t,v,p in types if r+s>=0))
    def walk(i,F,r,v,p):
        if 1000*(v+cheap[r]-3*scale)>=657*max(0,scale-p):return
        if r==0:
            yield tuple(sorted(F))
            return
        for j in range(i,len(types)):
            s,t,x,y=types[j]
            if r+s>=0:yield from walk(j,F+(t,),r+s,v+x,p+y)
    print('models',len(V))
    def stored(file):return {tuple(sorted(F))for F in rows(file)}
    for n in range(22,36):
        L=list(walk(0,(),n-1,0,0))
        assert len(set(L))==len(L)
        T=set();c=Counter()
        for F in L:
            v=variance(F)
            assert sum(int(t[1:])for t in F)==n-1
            if n<24:
                if len(F)==1:
                    assert F[0][0]in 'BD'
                    c['connected']+=1
                    continue
            else:
                if F.count('E8')>=2 and v>=2:
                    c['88 direct']+=1
                    continue
                if 'E7'in F and v>=Q(5,2) and ('A1'not in F or F.count('E7')>=2 or v>=Q('2.621')):
                    c['7 direct']+=1
                    continue
                if 'E8'in F and v>=Q('2.815'):
                    c['8 direct']+=1
                    continue
            T.add(F)
        if n<24:assert T==stored('product'+str(n))
        elif n<=30:assert T==stored('open'+str(n))
        else:assert not T
        noE78={F for F in T if 'E7'not in F and 'E8'not in F}
        if n<24:
            assert noE78==stored('grid'+str(n))
            assert {F for F in noE78 if 'E6'not in F and 'F4'not in F}==stored('short'+str(n))
        for F in T:
            if F.count('E8')>=2:
                c['88']+=1
                assert variance(F)>=Q(7,4) or F==('E8',)*3
            elif 'E7'in F:c['7 or 78']+=1
            elif 'E8'in F:c['one8']+=1
            elif 'E6'in F:c['6']+=1
            elif n<24 and 'F4'in F:c['4']+=1
            elif len(F)==1:
                assert F[0][0]in 'BD' and n<=27
                c['connected']+=1
            else:
                assert n<=25
                c['corner']+=1
        assert sum(c.values())==len(L)
        print(n,len(L),sorted(c.items()))
if __name__=='__main__':check()
