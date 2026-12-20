"""Energy of simultaneous finite intersections and E8 directional cuts."""
from ade_pass import *
AX=(E,(6,),Q4)
EV=(E,(0,),Q(0))

def check():
    possible=set()
    for n in range(1,9):
        for a in combinations(range(8),n):
            x=dot(E,a,a)
            if x<6 and 6*(x-1)<5*proj(E,a)[0]:possible.add(a)
    assert possible=={(0,),(6,)} and Q(240,289)<Q(5,6)
    assert (1-Q(5,12)+Q(1,8))**2>Q2
    assert [C8[i][i]for i in (0,6)]==[8,4]
    assert [proj(E,(0,))[i]for i in (0,1,4,5)]==[2,Q(7,4),Q(3,2),Q(4,3)]
    a,b=[0,7],[2,5,6]
    v=proj(E,(6,))
    assert sum(1/(4*v[i]) for i in a)==Q(17,18)
    assert sum(1/(4*v[i]) for i in b)==1 and C8[2][6]==12
    L={i:(Q(1)if i in a else Q2)/C8[i][6]for i in a+b}
    G=sum(x*y*C8[i][j]for i,x in L.items()for j,y in L.items())
    assert G==Q(40,9)
    assert 3*(Q(35,24)-Q(1+root(Q(1,18)),M))**2>Q(1009,1000)*G

@cache
def times(s,a,h):
    return tuple((i,h/u,h/(u*geo(s).D[i]))for i,u in enumerate(proj(s,a))if u>h)
@cache
def jointcost(W):
    if W==(AX,)*3:return M
    # Coalesce equal sums after each component. At unit sum only
    # the smallest single directional term is needed.
    V={Q(0):Q(1)}
    for s,a,q in W:
        pending={}
        for i,t,x in times(s,a,dot(s,a,a)+q-1):
            for v,y in V.items():
                z=v+t
                if z<=1:pending[z]=min(x,y,pending.get(z,1))
        V=pending
    return max([0]+[(J(z) if z<1 else M-root(b)-1)**2//M for z,b in V.items()])

@cache
def choices(s,out,t,rule):
    q=geo(t).D[0]/4 if t else 0
    if s==E:
        V=[(None,5*M//12)]
        if rule!='ray' or t==U:V.append((EV,M//3))
        if t and rule!='ordinary' and (t==A or rule==E):V.append(((E,(6,),q),J(2*q)**2//M))
        return V
    F=allowed(s,out,rule=='ordinary',rule!=E)
    if rule=='ordinary':F&=subset(s,lambda w:not w.low)
    if rule in (E,'ray'):F&=subset(s,lambda w:w.q or spectral(0,q*w.h))
    y=base(s,rule!=E)
    P=(0,)*len(geo(s).E)
    p=price(s,y,F)
    R=F
    V=[]
    for i in bits(F):
        w=walls(s)[i]
        if w.q and w.q!=q:continue
        Y=tuple(map(max,y,w.Y))
        cost=dual(s,Y,P)
        if cost>=M//2:continue
        R^=1<<i
        val=price(s,Y,F&compatible(s,i)|(1<<i))
        V.append(((s,w.a,w.q),max(p,cost,val)))
    V.append((None,max(p,price(s,y,R))))
    return V

def multi(total,prices,items):
    H={}
    for k in (2,3):
        for ix in items[k]:
            indices,W=zip(*ix)
            b=jointcost(tuple(W))
            total=max(total,sum(p for i,p in enumerate(prices) if i not in indices)+b)
            if k==2:
                pair=tuple(sorted(indices))
                H[pair]=max(H.get(pair,0),b)
    if H:
        for S in combinations(range(len(prices)),3):
            v=sum(H.get(pair,0)for pair in combinations(S,2))//2
            total=max(total,sum(p for i,p in enumerate(prices) if i not in S)+v)
    return total

def compare(F,label):
    if E not in F or rank(F[-1])>12:return 0
    if rank(F[1])<5:return 0
    t=F[0] if rank(F[0])<5 else None
    if t not in (A,U,None):return 0
    if label=='ordinary':rule=label
    elif label==E and t==U:rule=E
    elif (t==U and label=='idealA1') or (t==A and (label=='idealA2' or label.startswith('pureA2_'))):rule='ray'
    else:return 0
    offset=(REG**2//M) if t==A or t==U and rule=='ordinary' else 0
    options=[choices(s,F[:i]+F[i+1:],t,rule)for i,s in enumerate(F)if s!=t]
    p=M
    for V in product(*options):
        W,d=zip(*V)
        stats['joint_choices']+=1
        if rule==E and AX not in W:continue
        if W==(EV,)*3:continue
        var=[(i,w) for i,w in enumerate(W) if w]
        q=multi(sum(d),d,{k:combinations(var,k) for k in (2,3)})
        p=min(p,q+offset)
    return p

if __name__=='__main__':
    check()
    for n in R:process('filtered','open',n)
