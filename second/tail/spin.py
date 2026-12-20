"""Rank-24 fork / final dimension-25 auxiliary frame, reconstructed in Q^26."""
from base import *
def combine(*pairs):
    return tuple(sum(a*b for (a,_),b in zip(pairs,z)) for z in zip(*(r for a,r in pairs),strict=True))
def lor(a,b):return dots(a,b)-2*a[0]*b[0]
def basis(i):return tuple(Q(i==j) for j in range(26))
def frm(t,*terms):
    return combine((Q(t),basis(0)),*((Q(x),tuple([Q(0),*ray(25,j)])) for j,x in terms))
p=frm(2,(2,1))
k=frm('4.5',(7,1),(25,'.5'))
R={i:combine((-1,basis(i)),(1 if i<25 else -1,basis(i+1 if i<25 else 24))) for i in range(1,26)}
R.update({26:frm(1,(3,1)),27:frm(3,(11,1)),28:frm(4,(1,1),(15,1)),30:frm('2.5',(1,1),(25,'.5'))})
basis_set=set(R)
H=[1,2,3,4,5,6,26,30];S=list(range(8,25))
def verify():
    assert lor(p,p)==-2 and lor(k,k)==0 and lor(p,k)<0
    assert all(lor(r,r)==2 for r in R.values())
    assert all(lor(a,b) in (0,-1) for a,b in combinations(R.values(),2))
    assert {i:-lor(p,r) for i,r in R.items() if lor(p,r)}=={2:1,27:4,28:5,30:3}
    old=[26,*range(3,26),1]
    for i,j in combinations(range(25),2):
        assert lor(R[old[i]],R[old[j]])==-int((i<22 and j==i+1) or (i==21 and j==23))
    for i,indices in [(2,[2,25]),(27,[10]),(28,[14,25]),(30,[24,25])]:
        assert [t+1 for t,h in enumerate(old) if lor(R[h],R[i])]==indices
    assert {i:-lor(k,r) for i,r in R.items() if lor(k,r)}=={7:1,25:1,27:1,28:2}
    assert combine(*[(x,R[i]) for i,x in zip(H,[2,3,4,3,2,1,2,1])])==k
    assert all(not lor(R[i],R[j]) for i in H for j in S)
    _,c,d,_=build('A',17)
    for i,row in enumerate(c):
        assert row[i]*2>3*d and row[i] not in (2*d,4*d) and row[0]+row[-1]==2*d
        for j in range(i):
            sq=row[i]+2*row[j]+c[j][j]
            assert sq>=4*d and (sq==4*d)==(i==16 and j==0)
    R[32]=combine((1,k),*[(-1,R[j]) for j in S])
    assert R[32]==frm('4.5',(8,1),(24,'.5')) and not lor(R[32],R[7])
    assert lor(R[32],R[32])==2 and all(lor(R[32],R[j]) in (0,-1) for j in basis_set)
def solve25(roots,rhs):
    # Solve the spatial equations with independent pivots.
    assert len(roots)==len(rhs)==25
    m=[list(r[1:])+[Q(c)] for r,c in zip(roots,rhs)]
    for j in range(25):
        i=next(i for i in range(j,25) if m[i][j])
        m[j],m[i]=m[i],m[j]
        m[j]=[x/m[j][j] for x in m[j]]
        for i in range(25):
            if j!=i and m[i][j]:
                m[i]=[x-y*m[i][j] for x,y in zip(m[i],m[j])]
    return tuple(r[-1] for r in m)
def term(tag,unit):
    if tag=='p0':tag=[[],[]]
    if tag[0]=='pos':
        _,(h,),j=tag
        assert h in H and j in S and not unit
        # Starting null ray at omitted h and with A17 fixed.
        roots=[R[l] for l in H+S if l!=h]
        v=(Q(0),*solve25(roots+[k],[0]*24+[-2]))
        initial=combine((1,v),(lor(v,v)/4,k))
        assert lor(initial,initial)==0 and lor(initial,k)==-2
        assert all(not lor(initial,r) for r in roots) and lor(initial,R[h])<0
        _,c,d,_=build('A',17)
        displacement=combine(*[(-2*Q(a,d),R[i]) for a,i in zip(c[j-8],S)])
        z=combine((1,initial),(1,displacement),(lor(displacement,displacement)/4,k))
        assert lor(z,k)==-2 and lor(z,z)==0
        assert not lor(z,combine((1,k),(1,R[32]))) and lor(z,R[j])==-4
        assert all(not lor(z,R[i]) for i in H+S if i not in (h,j))
        return combine((1,z),(2,k)),Q(4)
    if tag[0]=='wall':
        assert tag[1] in basis_set
        return combine((-1,R[tag[1]])),Q(0)
    drop,additional=tag
    assert set(drop)<=set(range(1,26)) and set(additional)<={26,27,28,30,32} and (unit or 32 not in additional)
    B=[R[i] for i in range(1,26) if i not in drop]+[R[i] for i in additional]
    u=(Q(1),*solve25(B,[r[0] for r in B]))
    assert lor(u,u)<0 and all(lor(u,r)==0 for r in B)
    assert all(lor(u,R[i])<=0 for i in basis_set|({32} if unit else set()))
    return u,high(-2*lor(u,u))
def run():
    verify()
    out=Ledger('spinend25')
    for unit,certificate in enumerate(load('spinend25')):
        assert len(certificate)==[19,17][unit]
        aggregate=[]
        rhs=Q(0)
        for w,tag in certificate:
            assert type(w)==int and w>0
            v,t=term(tag,unit)
            a=Q(w,10**12)
            aggregate.append((a,v))
            rhs+=a*(-lor(p,v)-t)
            out.put('term',unit=unit,tag=tag,weight=a,rhs=t)
        z=combine(*aggregate)
        n=2*lor(z,z)+lor(p,z)**2
        assert rhs>0 and rhs**2>n>0
        a,b=(2*rhs-n)*10**10//1,rhs**2*10**10//n
        assert a>10**10 and b>10**10
        print('frame',unit,a,b)
        out.put('frame',unit=unit,square=a,cauchy=b,scale=10**10)
    out.finish()
if __name__=='__main__':run()
