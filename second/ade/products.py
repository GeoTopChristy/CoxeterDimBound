"""Auxiliary products and affine-section estimates for D16."""
from affine import *

def moments(t,u,v):
    G=geo(t).C
    return sum(a*b*G[i][j]for i,a in u.items()for j,b in v.items())

def E6():
    D='D16'
    G,H=geo('E6').C,geo(D).C
    assert G[0][0]==G[4][4]==Q(8,3)==2*G[0][4]
    assert G[5][5]==4 and G[0][5]==G[4][5]==2
    assert G[2][2]==2*G[2][5]==12 and H[14][14]==8
    assert [H[3][k]for k in (0,1,7)]==[2,4,8]
    x={0:1181,2:466,4:1181,5:932}
    y={0:858,1:404,7:1434,14:466}
    b=2362*(2-2*up(Q(1,3)))+858*(2-up(2))+404+4302+2796
    z=moments('E6',x,x)+moments(D,y,y)
    assert b>0 and b*b>z>0
    return [int(10**9*b*b//z)]

def mixed():
    # Diagonalize the two orthogonal projectors before evaluating
    # distances. Sparse coefficients are in the full weight basis.
    H,J=geo(E).C,geo('D16').C
    assert H[0][0]==H[0][5]==J[15][15]==J[3][3]==8 and H[5][5]==12
    def dot(a,b):
        val=Q(0)
        for i,v in a.items():
            for j,w in b.items():
                if i<8 and j<8:val+=v*w*H[i][j]
                elif i>=8 and j>=8:val+=v*w*J[i-8][j-8]
        return val
    def norm(x):return dot(x,x)
    w=[V({i:1})for i in range(24)]
    a=w[0]/2
    b=w[-1]/2
    z=(a-b)/2
    assert norm(a)==norm(b)==2 and norm(z)==1
    L=[x-a*dot(x,a)/2 for x in w[:8]]
    R=[V(0)]+[x-b*dot(x,b)/2 for x in w[8:-1]]
    assert [norm(x)for x in L]==[0,Q(7,2),10,8,6,4,2,Q(7,2)]
    assert all(dot(x,y)==Q(min(i,j)*(16-max(i,j)),8)
               for i,x in enumerate(R)for j,y in enumerate(R))
    assert dot(a,w[5])==dot(b,w[8]+w[22])==4
    def pt(i,j,h,p=1,q=1):return h*z/2-p*L[i]-q*R[j]
    o,t,r=pt(1,0,1),pt(0,14,-1),pt(1,13,-1)
    assert norm(o-t)==8 and norm(r-o)==Q(47,8) and norm(r-t)==Q(43,8)
    I=[L[i]for i in (0,1,6,7)]
    losses=[]
    for x,y,h in product(I,R,(-1,1)):
        v=h*z/2-x-y
        if all(d in (0,8,12)or d>=16 for d in (norm(v-o),norm(v-t))):losses.append(8*norm(v-r))
    assert sorted(losses)==[39,43,47,63,67,83,87,91]
    for v,B in [(L[1],I),(R[13],R)]:
        assert all(norm(v-x)>=Q(15,8)for x in B if v!=x)
        assert all(norm(2*v-x-y)>=Q(15,8)for x,y in combinations(B,2))
    assert all(norm(2*L[1]-x)>=4 for x in L[2:6])
    c=Q(73,100)
    assert norm(pt(1,13,0)-t)==Q(45,8)
    assert c*c>Q(17,32)and 5<norm(r-t)<4+c*c+2*c
    data=[(pt(7,13,-1,2,1),2,[714,798,376,961]),
          (pt(7,11,-1,1,2),2,[940,1106,521,1168]),
          (r,c,[269,313,147,366])]
    ans=[]
    for v,h,W in data:
        g=norm(v)-Q2+h*h
        y=200*v-100*g*(a+b)
        x=100+200*g-200*h
        upper=Q(141422,100000)
        assert upper**2>2
        for i,k,m in zip((5,8,9,15),W,[2,2-upper,1,3],strict=True):
            assert k>0
            x+=k*m
            y-=k*w[i]
        assert x>0 and x*x>norm(y)>0
        ans.append(int(x*x*10**9//norm(y)))
    return ans

# Integer multipliers from the two product witnesses. Prefixes are
# grouped by origin of the constraint: cusp, tangent, large, small.
prod_proof={
4:[
 [('u',1310),('v',1310),('t',714,2,6),('t',714,2,8),('t',714,2,9),('t',1667,8,0)],
 [('v',1429),('g',571,0,1),('g',571,0,3),('l',1215,1,0),('t',1929,8,0)]],
5:[
 [('v',1291),('l',634,1,0),('t',430,3,4),('t',768,3,5),('t',329,4,1),
  ('t',556,8,0),('t',329,12,1),('t',337,13,4),('l',203,15,0)],
 [('v',1754),('g',392,0,1),('g',392,0,4),('g',392,0,5),('l',1362,1,0),('l',1959,7,0)]]}

def prod(n):
    m=16+n
    def seq(start,length):
        X=frame(length)
        return [V({i+start:t*a for i,t in x.items()}) for j,x in enumerate(X)
                for a in [2 if j in (1,length-1,length)else 1]]
    D=seq(0,16)
    B=seq(16,n)
    if n==4:B+=[x+2*e[20]for x in B]
    def norm(v):return v.dot(v,m)/4
    answer=[]
    q=(1-u)/2
    for high,proof in enumerate(prod_proof[n]):
        row=V(0)
        for key,k,*index in proof:
            assert k>0
            if key=='u':term=-u
            elif key=='v':term=u+D[2]-1
            else:
                i,j=index
                if high:assert key=='g' or j==0
                else:assert key!='g'
                v=D[i]+(2 if key=='g' else 1)*B[j]
                h=norm(v)
                term=2+2*u-v+h*q
                if key=='g':
                    assert j<=n
                    term+=4*q-4
                else:
                    delta=4-min(h,norm(v-D[16]))
                    if key=='t':
                        assert delta==0 and 2<=i<=14
                        term-=1
                    else:
                        assert key=='l'and delta>0
                        term+=delta*q-2*up(delta)
            row+=k*term
        answer.append(row.energy(m))
    return answer
if __name__=='__main__':print(mixed(),E6(),prod(4),prod(5))
