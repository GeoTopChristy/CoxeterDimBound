"""D16+D4+2A1 and D16+D5+A1 in dimension 22."""
from short import Q,d,rem,dual,M,J
if not __debug__:raise RuntimeError('Enable assertions')
def local(n):
    # Coefficients on (u,sqrt(2)*x_1,...,sqrt(2)*x_(16+n),x_f)
    one,u=d.e[:2]
    a=d.mul(Q(1,2),d.sub(one,u))
    zero=d.mul(0,one)
    def factor(m,start):
        E=d.e[start:start+m]
        return [zero,d.mul(2,E[0])]+[d.summ(E[:j])for j in range(2,m-1)]+[
            d.lin((1,d.summ(E[:-1])),(k,E[-1]))for k in [-1,1]]
    V=factor(16,2);W=factor(n,18)
    if n==4:W.extend([d.lin((1,w),(2,d.e[22]))for w in W])
    def norm(p):
        return Q(d.dot(p[2:18+n],p[2:18+n]),2)+(Q(p[22]**2,4)if n==4 else 0)
    def row(name):
        if name=='u':return d.mul(-1,u)
        if name=='v':return d.lin((1,u),(1,V[2]),(-1,one))
        k,i,j=name
        p=d.lin((1,V[i]),(2 if k=='g' else 1,W[j]))
        m=d.lin((2,one),(2,u),(norm(p),a),(-1,p))
        if k=='g':
            assert j<=n
            return d.lin((1,m),(4,a),(-4,one))
        loss=min(norm(p),norm(d.sub(p,V[16])))
        if k=='t':
            assert 2<=i<=14 and loss==4
            return d.sub(m,one)
        assert k=='l' and loss<4
        return d.lin((1,m),(4-loss,a),(-2*d.up(4-loss),one))
    for high,(names,ws)in enumerate(proofs[n]):
        assert all(c>0 for c in ws)
        assert all(len(z)==1 or (z[0]=='g' or z[2]==0 if high else z[0]!='g')for z in names)
        b=d.summ(d.mul(t,row(z))for z,t in zip(names,ws,strict=True))
        den=b[1]**2+2*d.dot(b[2:18+n],b[2:18+n])+(b[22]**2 if n==4 else 0)
        assert den>0 and b[0]>0 and b[0]**2>den
        print(n,high,'energy x 10^9 floor',b[0]**2*10**9//den)
def check(n):
    title='D16+D4+A1+A1' if n==4 else 'D16+D5+A1'
    vals=[]
    def watch(F,A,K,Y,L,lab):
        assert any(A[k][1][:-1]==((),)*(len(F)-1)and A[k][1][-1]in [(14,),(15,)]and A[k][2]==1 for k in K)
        low=sum(dual(S,y,tuple(l))for S,y,l in zip(F[-2:],Y[-2:],L[-2:]))
        if n==4:
            assert low+J(Q(1,2))**2//M>=M
            low+=J(Q(1,4))**2//M
        assert low>91*M//100
        vals.append(low)
        return True
    rem(title,'idealA1',watch)
    print(title,len(vals),min(vals))
    local(n)
proofs={
 4:[(['u','v',('t',2,6),('t',2,8),('t',2,9),('t',8,0)],[1310,1310,714,714,714,1667]),
    (['v',('g',0,1),('g',0,3),('l',1,0),('t',8,0)],[1429,571,571,1215,1929])],
 5:[(['v',('l',1,0),('t',3,4),('t',3,5),('t',4,1),('t',8,0),('t',12,1),('t',13,4),('l',15,0)],
       [1291,634,430,768,329,556,329,337,203]),
    (['v',('g',0,1),('g',0,4),('g',0,5),('l',1,0),('l',7,0)],[1754,392,392,392,1362,1959])]}
if __name__=='__main__':
    check(4);check(5)

