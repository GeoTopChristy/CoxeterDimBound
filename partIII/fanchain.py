"""Alternate A22 and A23 proof. Generate the candidates using the forest
geometry and eliminate by same-round pair tests, with no input certificates."""
from forestgeom import Geometry,M,Z,angles,root
def audit(n):
    G=Geometry('A'+str(n));H=G.H
    I=list(G.I)
    assert G.E==[(i,i+1)for i in range(n-1)]
    # Use only interior edges. Each support has a finite endpoint.
    edges=list(range(1,n-2))
    walls={}
    for s,(facts,ids)in G.cover.items():
        out=G.necessary(facts,ids,0,0,False,0,0)
        if not out:continue
        x,y,Y,T=out
        if not any(i in edges and v<G.P[i]for i,v in T.items()):continue
        assert all(3<=l<=6 for _,l in s)
        walls[s]=out
    print('A',n,'generated',len(G.cover),'active',len(walls))
    def compatible(s,t):
        if s==t:return True
        a,b=walls[s][:2];c,d=walls[t][:2]
        lo=root(a*c)[0]-G.product(s,1,t)
        hi=root(b*d)[1]-G.product(s,0,t)
        return lo<=0<=hi or 10*hi>=9*H or any(2*lo*Z<=H*v and 2*hi*Z>=H*u for u,v in angles(1).values())
    cols=[(i,i)for i in I]+[G.E[e]for e in edges]
    B=[[sum(G.Kup[i][j]for i in q for j in r)for q in cols]for r in cols]
    assert all(G.Kup[i][j]*Z>=G.K[i][j][1]*M or G.Kup[i][j]==M for i in I for j in I)
    def test(s):
        Y=[0]*n if not s else walls[s][2]
        P=G.P[:]
        for t in walls:
            if not s or compatible(s,t):
                for e,v in walls[t][-1].items():P[e]=min(P[e],v)
        rhs=Y+[P[e] for e in edges]
        target=[4*M*r for r in rhs]
        active=[i for i,x in enumerate(target)if x]
        w=[0]*len(cols);z=target[:]
        for j in range(90):
            for i in (active if j%2==0 else reversed(active)):
                step=max(-w[i],(z[i]+B[i][i]//2)//B[i][i])
                if step:
                    w[i]+=step
                    z=[u-step*v for u,v in zip(z,B[i])]
        assert min(w)>=0
        v=[0]*n
        for a,(i,j)in zip(w,cols):
            v[i]+=a;v[j]+=a
        # x dot u_i receives coefficient v_i/(2M).
        cost=sum(v[i]*v[j]*G.K[i][j][1]for i in I for j in I)
        lower=8*Z*sum(a*b for a,b in zip(w,rhs))-cost
        return lower//(4*M*Z)
    for _ in range(len(walls)+1):
        v=test(None)
        if v>=M:
            print('whole lower x1e9',v)
            return
        checks={s:test(s)for s in walls}
        remove=[s for s,a in checks.items()if a>=M]
        assert remove
        print('removed',len(remove),'least x1e9',min(checks[s]for s in remove))
        for s in remove:del walls[s]
    raise AssertionError()
if __name__=='__main__':
    for n in (23,22):audit(n)
