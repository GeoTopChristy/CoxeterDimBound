"""Verify exceptional-height inequalities from geometric distances and weights."""
from cert import *
from supports import k2_z
VII=factor('E7')
VIII=factor('E8')
D7=VII.d
D8=VIII.d
B0=F(7,4)
SQ=roof(2)
def quad(a,b,c,lo,hi):
    """Maximum of a x²+b x+c at endpoints and any stationary point."""
    assert lo<=hi
    candidates=[lo,hi]
    if a and lo< -b/(2*a) <hi:candidates.append(-b/(2*a))
    return max((a*x+b)*x+c for x in candidates)
# Coefficients are data from the paper / cited weight lists.
MAIN7={2:14,5:14,3:13,6:13,4:23,7:23}
ALT8={2:148,5:217,6:468,8:168}
TOP=({6:536,7:464},{1:95,6:503,7:268,8:134},
     {1:138,6:486,7:185,8:191},{1:215,6:457,7:36,8:292})
tests=[
('E7',1,Z,{3:32,6:32,4:18,7:18},B0),
('E7',3,Z,{1:50,4:25,6:15,7:10},B0),
('E7',1,F(7,12),{2:38,5:38,4:12,7:12},B0,(4,7)),
('E7',1,F(1,4),MAIN7,F('1.975')),
('E7',1,F(1,4),MAIN7,F('1.871'),(),F(1,4)),
('E7',1,F(1,4),{2:36,3:464,5:36,6:464},B0,(),ONE),
('E8',1,F(3,8),{2:44,3:2,5:38,8:16},B0,(8,)),
('E8',3,F(1,3),{1:28,5:9,6:47,8:16},B0,(8,)),
('E8',7,Z,{1:54,2:15,8:31},B0),
('E8',1,Z,{2:78,3:86,5:220,6:417,8:199},F('1.764'),(8,)),
('E8',3,Z,TOP[-1],F('2.315')),
('E8',1,Z,ALT8,F('1.756'),(8,),Z,SQ),
('E8',1,Z,ALT8,B0,(8,),Z,F('1.38')),
('E8',1,Z,{3:458,6:342,8:200},B0,(8,),Z,F(2),root(2),True)]
def maximum(name,j,Q,weights,goal=None,uniform=(),penalty=Z,right=None,left=ONE,sharp=False):
    t=factor(name)
    k=root(t.m[j])/2
    assert k*k==F(t.m[j],4)
    if right is None:right=roof(min((C-B0)/t.v,2*k*k))
    a,b,c=-penalty,Z,penalty
    pi={i:F(w,sum(weights.values())) for i,w in weights.items()}
    assert min(pi.values())>0
    a-=sum(pi[i]*pi[h]*t.d[i][h] for i,h in pairs_of(pi,2))
    for i,x in pi.items():
        z=t.d[j][i]-(1-Q)/(k*k)
        if i in uniform:c+=C*x
        elif z==0:
            if sharp and i==3:
                assert name=='E8' and t.m[i]==4 and left==root(2)
                b+=SQ*x
            elif t.m[i]==1 or (name=='E8' and j==1 and i==3):c+=roof(8)*x
            else:b+=4*x/root(t.m[i])
        else:
            assert right**2*abs(z)<=4 and (z<0 or (2*k+right)**2*z<=16),(name,j,i,z)
            a-=x*abs(z)
            b+=4*x*roof(abs(z))
    val=quad(a,b,c,left,right)
    if goal is not None:assert val<goal,(name,j,Q,float(val),goal)
    return val
@cache
def top(h):
    return min(maximum('E8',3,Z,w,right=h) for w in TOP)
def main_bounds():
    with logs('quadratic') as out:
        for i,args in enumerate(tests):
            val=maximum(*args)
            write(out,case=i+1,spec=args,value=val,margin=args[4]-val)
        for i in range(100,125):
            h=F(i,100)
            write(out,case='band',h=h,value=top(h))
    # Remaining E7 branches, including the symmetric cases.
    for a,b in [(4,7),(7,4)]:
        K,G=k2_z(VII,((a,3),(b,3)),0)
        assert K==[1,1] and G[a]==G[b]==[F(3,4)]*2 and D7[a][b]==3
        assert quad(-ONE,2*ONE,Z,ONE,SQ)==1
        K,G=k2_z(VII,((1,3),(a,3)),0)
        p=a-2
        assert K==[F(9,4)]*2 and G[p]==[F(3,4)]*2
        assert F(9,4)*D7[p][b]>3 and f2((C-B0)/VII.v/9)<F('1.85')
        assert roof(F('.1'))+roof(C-B0)<root(3)
    assert D7[3][6]==1 and D7[1][3]==D7[1][6]==F(3,4)
    assert 5*SQ/12<B0 and quad(-F(11,24),4*roof(F(5,24)),Z,ONE,SQ)<B0
    # E7 lower bounds from the interval and a second copy.
    assert F('2.621')-VII.v==F('1.871') and VII.v+factor('A1').v==1
    assert F('2.815')-VIII.v==F('2.315')
    assert D8[3][6]==F(2,3) and D8[3][7]==1 and D8[3][8]==2 and D8[6][7]==F(1,3)
    p=F('.536')
    b=4*p/root(3)+2*(1-p)
    a=-p*(2-p)/3
    assert a+b<F('1.905') and a+b/2<F('.822')
    # If j=1, Q=0, h in (1.38,sqrt2], changing A1 gives 0<g<.18.
    assert D8[1][3]==D8[1][6]==F(4,9)
    u=F('1.756')
    J=1+4*(u-B0)
    assert 1-8*ONE/9>0 and J-F(4,9)*F('1.38')**2<F('.18')
    assert bound_d(Z,F('.18'),F(4,9)*F('1.38')**2,roof(8),False)<2*B0-u
    # For H>1 and a unit factor, the marked spectrum leaves only 2 or H<1.24².
    for m in (1,2,3):
        for label,(l,r) in LAB.items():
            if r*m<HALF or l*m>=1:continue
            assert l*m==r*m==HALF or 1/(m*l)<F('1.24')**2
    assert top(ONE)<F('1.905') and top(F('1.16'))<F('2.13')
def check_four(links):
    assert len(links['4'])==56 and len(links['6'])==46
    assert all(vs(row)-factor('E6').v>=2 for _,row in links['6'])
    t=factor('F4')
    assert all(vs(row)-t.v>=F('2.25') for _,row in links['4'])
    for m in (1,2,3):
        assert not any(max(HALF,x*m)<=min(1/F('1.58'),y*m) and x*m!=HALF for x,y in LAB.values())
    with logs('four') as out:
        for p,label,H,M in [(4,3,ONE,F('2.629')),(0,4,ONE,F('2.324')),(4,4,F(2),F('2.342'))]:
            assert H==2*t.m[p]*LAB[label][0]
            gaps=[H*x-2 for x in t.d[p]]
            pr=witness(t,H,M,one(t,H,[(v,v) for v in gaps],2))
            assert pr
            write(out,centre=p,label=label,M=M,proof=pr)
            for n,row in links['4']:
                others=list(row)
                others.remove('F4')
                if vs(others)>=M:
                    write(out,centre=p,label=label,row=title(row),stop='unit variance')
                    continue
                for name in dict.fromkeys(others):
                    s=factor(name)
                    base=vs(others)-s.v
                    valid=False
                    for j in s.reps:
                        for tag,(x,y) in ratios(s.m[j],HALF,(M-base)/(2*s.v)):
                            g=[[(v+2*x*z,v+2*y*z) for z in s.d[j]] for v in gaps]
                            cost=grid(t,H,s,2*y,g,2)
                            farther(cost,s=s,l=j)
                            proof=witness(t,H,base,cost,s,2*x)
                            write(out,centre=p,label=label,row=title(row),factor=name,k=j,tag=tag,ratio=(x,y),proof=proof)
                            valid|=proof is None
                    if not valid:
                        write(out,centre=p,label=label,row=title(row),stop=name)
                        break
                else:raise AssertionError((row,p,H))
if __name__=='__main__':
    main_bounds()
    check_four(seeds())
