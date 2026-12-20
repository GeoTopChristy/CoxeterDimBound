"""Treat ranks 16 to 21 in a common orthogonal basis."""
from collar import *
arc8={'8_0_0':[(2,1,3125000),(4,1,3125000),(6,0,3125000)],
'8_0_1':[(3,1,423700),(4,1,1258892),(5,1,423700)],
'8_1_1':[(7,0,264077),(7,1,72837)],'8_2_1':[(7,1,961538)],
'8_4_0':[(1,2,8935382),(2,7,4669622),(7,1,1295154)],'8_4_1':[(1,1,1056524),(7,1,1056524)],
'8_6_0':[(1,1,1091776),(4,4,8423853)],'8_6_1':[(1,0,252185),(1,1,285244)],
'8_7_0':[(1,0,199408),(1,1,120633),(6,6,4743331)],'8_7_1':[(1,0,121105),(1,1,3880)]}
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))
def arm(n,k):return [int(j<k)-R(k,n)for j in range(n)]
def vector(n,k,h,i,j):
    assert 1<=i<n and 0<=j<=8
    u=arm(n,i)
    v=[int(m<j)-int(j==7 and m==7)for m in range(8)]
    a=R((k or n)+n*h,(min(k,i)-R(i*k,n)) if k else 1)
    b=R(n,sum(v)) if j else R(0)
    w=[a*t for t in u]+[b*t for t in v]
    d=dot(w,w)/n
    g=d-1+2*(w[n-1]-w[n])
    assert h or g>=-2*n
    y=2*n if h else min(abs(g),2*n)
    t=up(y)if y else min(n,a,(2*b if j>=7 else b)or n)*up(R(1,2*n))
    z=(d-1+y)/2
    return [x+z*(l<n)for l,x in enumerate(w)],1+z-t
def score8(n,k,h,P):
    c=0;v=[0]*(n+8)
    for i,l,w in P:
        assert type(w)==int and w>0
        x,b=vector(n,k,h,i,l)
        v=[p+q*w for p,q in zip(v,x)]
        c+=2*b*w
    return (10**8*c-dot(v,v)/n)//10**7
def types(n):
    # All single contacts and the two-end contact. Gaps (3/4,1)
    # cannot be filled by another root.
    for i in range(1,n):
        for k in range(i+1,n):
            w=[x+y for x,y in zip(arm(n,i),arm(n,k))]
            assert dot(w,w)>2 or (i,k)==(1,n-1)
    for k in range(n):
        d=R(k*(n-k),2*n)if k else 1
        assert 2*d>1 or R(3,4)<2*d<1
        if d>1 or R(3,4)<d<1:continue
        for h in (0,1):
            if not h and (k==1 or (k==2 and n==8)):continue
            yield k,h
def bounds(B,ns):
    out={}
    for n in ns:
        costs={(k,h):score8(n,k,h,B.pop(f'{n}_{k}_{h}'))for k,h in types(n)}
        if n==9:assert costs.pop((3,0))>=657150000 and 2*cost(R(1,2))+657150000>=M
        out['D'+str(n+8)]=min(costs.values())
    print('spin bounds',out)
    return out

def triple(t):
    terms=[(0,0,3,20781132),(1,16,0,20905671),(3,0,5,40508099),(8,10,0,51871723)]if t=='B5'else [(0,0,3,21013300),(0,0,5,109637),(1,16,0,17180403),(3,0,4,28256106),(3,0,5,28146470),(8,10,0,48891508)]
    # Solve the two projection conditions simultaneously.
    s=0;vec=[0]*22
    for i,k,l,w in terms:
        u=[int(j<i)for j in range(17)]
        v=[int(j<k)-int(k==16 and j==16)for j in range(17)]
        x,y=(1,0)if i==1 and not k else (R(1,3),0) if i==3 and not k else (0,0)
        if k:
            e=sum(v[:3])
            y=R(3*min(i,3)-i,sum(v)*min(i,3)-i*e)
            x=(1-e*y)/min(i,3)
        a=[x*z+y*b for z,b in zip(u,v)]
        f=[int(j<l)-int(t=='D5'and j==4 and l==4)for j in range(5)]
        if l:f=[R(z,sum(f[:4]))for z in f]
        assert not i or sum(a[:3])==1
        assert not k or sum(a)==3
        d=dot(a,a)+2*dot(f,f)
        assert 0<d<1
        s+=2*R(w,10**8)*(1-up(1-d))
        vec=[p+q*R(w,10**8)for p,q in zip(vec,a+f)]
    b=R(17303261,10**8) if t=='B5' else 0
    return (s+2*b*(dn(2)-1)-dot(vec,vec)-dot(vec[17:],vec[17:])-b*b-2*up(2)*vec[17]*b)*M//1
def test():
    T=read('turn17')
    limits=bounds(arc8.copy(),[8])|bounds(T,[9,10,11])
    assert limits['D16']>=713810000
    for s in ('B5','D5'):
        price=triple(s)
        print(s,price)
        assert price>=M
    def verify(tr,z,F,P,B):
        arc=tr.stage.startswith('arc')
        if arc and F[0]!='D16' or not arc and '+'.join(F) not in B:return P
        assert z=='all' and (arc or F[0] in ('D17','D18','D19'))
        t=F[0]
        c=cap(P,0)
        b=remove(make(F,P,0,'refine'),t)
        h=B.pop('+'.join(F))
        tr.check(b,b.flag,c,h if arc else h.pop(0))
        if c>limits[t]:
            assert F==['D16','b5','A1'] and limits[t]+P[1]+cost(R(1,2))>=M
        if t=='D17'and len(F)==2 and F[1].isupper():
            assert F[1]in ('A5','B5','D5','B6','E6')
            b=normal(make(F,[657150000,P[1]],1),j(R(1,2)))
            drop={'B5':((3,3),),'D5':((3,3),(4,3))}.get(F[1])
            cut(b,lambda S,m,x,y,q,z:(y>=1 or m and z>=12) and (m or S!=drop))
            tr.check(b,True,342850000,h.pop(0))
        assert arc or not h
    chains('arc',verify,'collar','arc',read('arc16'))
    chains('turn',verify,'arc','turn',T)
if __name__=='__main__':test()
