"""Ordinary and ideal isolated directions in dimensions 22 and 23."""
from scale import *
import sys,json
if not __debug__:raise RuntimeError('Enable assertions')
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'idealhalf'))
import double as d
def rem(title,label,watch):
 F=decode(title)
 def done(o,k=None):
    def end(F,A,K,Y,L,label):
        if scale(F,A,K,Y,L,label):return True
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
 else:
    obj=System(F);obj.info()
    assert done(obj)

def verify(N,ws):
    one,u=d.e[:2]; f=d.e[N+2]
    a=d.mul(Q(1,2),d.sub(one,u))
    C=d.mul(2,d.summ([one,u]))
    B=d.lin((3,one),(1,u),(-2,d.e[2]))
    V={j:d.lin((1,C),(Q(j,2),a),(-1,d.summ(d.e[2:j+2])))for j in range(2,N+1)}
    T=[d.mul(-1,u)]+[d.sub(d.e[j+1],d.e[j])for j in range(2,N+1)]
    T.extend([d.mul(-1,d.summ(d.e[N:N+2])),d.sub(d.summ(d.e[1:4]),one),d.sub(V[8],one),
              d.lin((1,B),(2,a),(-2*d.up(2),one)),d.lin((2-d.up(3),one),(-1,f)),
              d.lin((1,V[6]),(1,a),(-2,f),(-1,one))])
    assert len(T)==N+6
    def tests():
        yield d.lin((10-N,a),(N-9,V[8]),(2,V[N]),(-2*d.up(2),one))
        for m,k,h in [(12,N,2),(16,N,2)]+([(12,13,6)]if N==20 else []):
            L=Q(k-m,2)
            yield d.lin((h*L-1,V[m]),(1,V[k]),(-L,a))
            for n in range(2,11):
                D=Q(m-n,2)
                yield d.lin((2-h*L-D,a),((h*h*L+D)/2-h-1,V[m]),(h,V[k]),(1,V[n]),(-1,one))
        yield d.sub(V[N],one)if N==20 else d.lin((1,V[N]),(Q(1,2),a),(-d.up(2),one))
    stats=[]
    for r,cs in zip(tests(),ws,strict=True):
        assert all(type(t)==int and t>=0 for t in cs)
        v=d.summ([r]+[d.mul(Q(t,10**8),w)for t,w in zip(cs,T,strict=True)])
        assert not any(v[N+3:])
        den=v[1]**2+2*d.dot(v[2:N+2],v[2:N+2])+v[N+2]**2
        assert v[0]>0 and v[0]**2>den>0
        stats.append(v[0]**2/den)
    print('rank',N,len(stats),'tests, min energy x 10^9 floor',min(stats)*10**9//1)

def test(title,label):
    bounds=[]
    def end(F,A,K,Y,L,lab):
        n=sum(T==U for T in F)
        rest=sum(dual(S,y,tuple(l))for S,y,l in zip(F[n:],Y[n:],L[n:]))
        D=F[-1][0]
        assert F[:n]==(U,)*n and F[-1][1]=='D'
        def root(a,h):
            return any(A[k][1]==((),)*(len(F)-1)+(a,)and A[k][2]==h for k in K)
        if lab=='idealA1':
            if n>=3:
                v=rest+(n-1)*(J(Q(1,2))**2//(2*M))
            else:
                assert n==2 and D in (20,21) and len(F)==3
                assert any(A[k][1]==((0,),(),(1,)) and A[k][2]==Q(1,4)for k in K)
                v=rest+J(Q(1,2))**2//M
        else:
            assert lab=='ordinary'
            if root((2,),Q(1,2)):
                v=rest+n*(J(Q(1,3))**2//M)
            else:
                assert n==2 and len(F)==3 and D in (20,21)
                v=rest+J(Q(1,3))**2//M+J(Q(1,4))**2//M
        assert v>=M,(title,label,rest,v)
        bounds.append(v)
        return True
    rem(title,label,end)
    print(title,label,len(bounds),min(bounds) if bounds else '-')
keys=[('D20+A1+A1+A1','idealA1'),('D21+A1+A1','ordinary'),('D21+A1+A1','idealA1'),
      ('D19+A1+A1+A1','idealA1'),('D20+A1+A1','ordinary'),('D20+A1+A1','idealA1'),
      ('D17+A1+A1+A1+A1+A1','ordinary'),('D16+A1+A1+A1+A1+A1+A1','idealA1'),
      ('D17+A2+A1+A1+A1','ordinary'),('D16+A2+A1+A1+A1+A1','idealA1')]
def specials(title,label):
    vals=[]
    def watch(F,A,K,Y,L,lab):
        N=F[-1][0]
        if N in (20,21):
            assert F[0]==T2
            assert any(A[k][1]==((0,),(1,)) and A[k][2]==Q(1,3)for k in K)
            # X1 >= sqrt(3)-1, X5 >= sqrt(10)*J(sqrt(5/6)).
            assert (rt(Q(3))-M)*3+rt(Q(10))*J(Q(5,6))//M>4*M
        else:
            assert N in (13,14)and lab=='E8'
            assert F[0]==U and F[1]==EE
            assert any(A[k][1]==((0,),(6,),())and A[k][2]==Q(1,4)for k in K)
            new=((0,),(),(1,))
            assert any(not spectral(sum(dot(T,l,r)for T,l,r in zip(F,new,A[k][1])if l and r),A[k][2]/4)for k in K)
            assert sum(dual(S,y,tuple(l))for S,y,l in zip(F[1:],Y[1:],L[1:]))+M//9>M
        vals.append(1)
        return True
    rem(title,label,watch)
    print(title,label,len(vals))
more=[('D%d+A2'%n,label)for n in [20,21]for label in ['pureA2_0','pureA2_1','idealA2']]+[('D%d+E8+A1'%n,'E8')for n in [13,14]]
if __name__=='__main__':
    for N,ws in zip((20,21),json.loads(Path(__file__).with_suffix('.json').read_text()),strict=True):
        verify(N,ws)
    for key in keys:test(*key)
    for key in more:specials(*key)

