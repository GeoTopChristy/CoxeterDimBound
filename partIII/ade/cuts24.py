"""Last three disconnected ADE diagrams in dimension 24. Run with assertions."""
from scale import *
if not __debug__:raise RuntimeError('Enable assertions')
counts=Counter()
def rem(title,label,watch):
 F=decode(title)
 def done(o,k=None):
    def end(F,A,K,Y,L,label):
        if scale(F,A,K,Y,L,label) or tryextra(F,A,K,Y,L,label):return True
        return watch(F,A,K,Y,L,label)
    if k==None:return o.close(label,leaf=end)
    return o.close(label,leaf=end,preset=k)
 if label=='idealA1':
    for j in range(1,len(F)):
        S=F[j]
        if j>1 and F[j-1]==S:continue
        C=graph(S)[0]
        for a,m in supports(S):
            if m!=1 or any((sum(row[i]for i in a)/2).denominator!=1 for row in C):continue
            if critical(S,a,Q(1,4),Q(1,4)):continue
            b=[()]*len(F);b[j]=a;b[0]=(0,)
            obj,k=addwall(F,tuple(b),j,Q(1,4),Q(1,4))
            assert done(obj,k)
            print('preset',b,'nodes',obj.nodes)
 else:
    obj=System(F);obj.info()
    assert done(obj)
    print(title,'nodes',obj.nodes)

def triple(F,A,K,Y,L,label):
    assert F[:3]==(U,U,U)
    price=dual(F[3],Y[3],tuple(L[3]))
    assert price>84*M//100
    assert label=='idealA1'
    # If a second isolated endpoint is not short, its energy and that of
    # the D21 component suffice. Two short ones give a finite intersection.
    assert J(Q(1,2))**2//M+price>M
    counts['three']+=1
    print('D21 price',price)
    return True
def pair(F,A,K,Y,L,label):
    assert F[:2]==(U,U) and label=='ordinary'
    assert any(A[k][1]==((),(),(2,)) and A[k][2]==Q(1,2)for k in K)
    price=dual(F[2],Y[2],tuple(L[2]))
    assert price+2*(J(Q(1,3))**2//M)>M
    counts['two']+=1
    print('D22 price',price)
    return True
def mixed(F,A,K,Y,L,label):
    assert F==decode('D16+E8') and F[0][1]=='E'
    assert label=='ordinary'
    roots=[A[k][1]for k in K if A[k][2]==1]
    assert ((0,),())in roots and ((),(3,))in roots
    assert any(((),(j,))in roots for j in (14,15))
    counts['mixed']+=1
    return True
def local():
    E,D=decode('D16+E8')
    # Vector of coefficients in the dual basis. All inner products exact.
    H,J0=graph(E)[0],graph(D)[0]
    G=[tuple(row)+(0,)*16 for row in H]+[(0,)*8+tuple(row)for row in J0]
    assert H[0][0]==8 and H[0][5]==8 and H[5][5]==12
    assert J0[15][15]==8 and J0[3][3]==8
    def add(*terms):return tuple(sum(col)for col in zip(*terms,strict=True))
    def mul(c,x):return tuple(c*v for v in x)
    def prod(x,y):return sum(a*b*G[i][j]for i,a in enumerate(x)if a for j,b in enumerate(y)if b)
    def sub(x,y):return add(x,mul(-1,y))
    def norm(x):return prod(x,x)
    def delta(x,y):return norm(sub(x,y))
    w=[tuple(Q(i==j)for i in range(24))for j in range(24)]
    A,C=mul(Q(1,2),w[0]),mul(Q(1,2),w[23])
    I=mul(Q(1,2),sub(A,C))
    assert norm(A)==norm(C)==2 and norm(I)==1
    def project(x,v):return sub(x,mul(prod(x,v)/2,v))
    U=[project(t,A)for t in w[1:8]]
    V=[project(t,C)for t in w[8:23]]
    assert [norm(x)for x in U]==[Q(7,2),10,8,6,4,2,Q(7,2)]
    assert all(prod(x,y)==2*min(i,j)*(16-max(i,j))/Q(16)
               for i,x in enumerate(V,1)for j,y in enumerate(V,1))
    assert prod(w[5],A)==4 and prod(add(w[8],w[22]),C)==4
    zero=mul(0,I)
    left={0:zero,1:U[0],6:U[5],7:U[6]}
    right={0:zero,**dict(enumerate(V,1))}
    def pos(i,j,k,h=1,g=1):
        return add(mul(Q(k,2),I),mul(-h,left[i]),mul(-g,right[j]))
    o=pos(1,0,1)
    t=pos(0,14,-1)
    z=pos(1,13,-1)
    assert delta(o,t)==8 and delta(z,o)==Q(47,8) and delta(z,t)==Q(43,8)
    def ok(d):return d in (0,8,12)or d>=16
    big=[pos(i,j,k)for i,j,k in product(left,right,(-1,1))
         if ok(delta(pos(i,j,k),o))and ok(delta(pos(i,j,k),t))]
    losses=sorted(delta(z,b)for b in big)
    assert len(big)==8 and min(losses)==Q(39,8) and 4 not in losses
    print('big losses x 8',[int(8*r)for r in losses])
    for S,b in [(left,left[1]),(right,right[13])]:
        assert min(delta(b,x)for x in S.values()if x!=b)>=Q(15,8)
        assert min(delta(b,mul(Q(1,2),add(x,y)))for x,y in combinations(S.values(),2))>=Q(15,32)
    assert min(delta(left[1],mul(Q(1,2),U[i]))for i in range(1,5))>=1
    assert delta(pos(1,13,0),t)==Q(45,8)
    assert 5<Q(43,8)<4+Q(73,100)**2+2*Q(73,100)
    assert Q(73,100)**2>Q(17,32)
    # Verify 1) large left height, 2) large right height, 3) small finite height.
    for P,r,weights in [
      (pos(7,13,-1,2,1),Q(2),[714,798,376,961]),
      (pos(7,11,-1,1,2),Q(2),[940,1106,521,1168]),
      (z,Q(73,100),[269,313,147,366])]:
        h=norm(P)-Q(1,2)+r*r
        # row b + x.v <= 0
        b=1+2*h-2*r
        v=sub(mul(2,P),mul(h,add(A,C)))
        assert Q(141422,100000)**2>2
        for k,m,num in zip(weights,[5,8,9,15],[2,2-Q(141422,100000),1,3],strict=True):
            assert k>=0
            b+=Q(k,100)*num
            v=sub(v,mul(Q(k,100),w[m]))
        assert b>0 and b*b>norm(v)>0
        print('mixed energy x 10^9 floor',b*b*10**9//norm(v))
if __name__=='__main__':
    local()
    rem('D21+A1+A1+A1','idealA1',triple)
    rem('D22+A1+A1','ordinary',pair)
    rem('D16+E8','ordinary',mixed)
    assert counts==Counter(three=2,two=1,mixed=4)
    print('terminal counts',counts)
