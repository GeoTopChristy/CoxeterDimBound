"""D24/25 with c3,c11. Common A,D,E diagrams only. See chain.md."""
from fractions import Fraction as Q
from fork import run
from path import M,down
if not __debug__:raise RuntimeError('Enable assertions')
def check(r,W,ok,cost,row):
    fixed=((3,),(11,))
    assert (1,15) in W and (11,) in ok[(3,)]
    def recurse(F,A):
        yield F
        for i,S in enumerate(A):
            yield from recurse(F+(S,),[T for T in A[i+1:] if T in ok[S]])
    allF=list(recurse(fixed,[S for S in W if all(S in ok[t]for t in fixed)]))
    # Expression = constant / sqrt(2) - sum coeff[i] X_i
    def lin(*terms):
        c=Q(0);d={}
        for a,(t,u) in terms:
            c+=a*t
            for i,q in u.items():d[i]=d.get(i,0)+a*q
        return c,d
    def bound(E,v=0):
        c,d=E
        return row({i:M*q for i,q in d.items()},c*(down(1,2)+int(c<0))-M*v)
    a=(Q(1),{1:Q(1,2)})
    def V(n):
        return Q(n,2)+2,{1:Q(n,4)-2,n+1:Q(1)}
    def tip(k):
        return Q(r-1,2)+2,{1:Q(r-1,4)-2,k:Q(2)}
    Y=lin((Q(1,2),tip(r-1)),(Q(1,2),tip(r)))if r==24 else tip(r)
    def eight(b):
        j=[3,0,2,1,4,5,6,7,8][b]
        m=[6,3,4,2,5,4,3,2,1][b]
        Z=Q(r-9,2)+Q(2*j*(9-j),9*m*m)
        d={9:Z/2-Q(10,9)-Q(2*j,9*m)}
        if r==24:d[r-1]=d[r]=1
        else:d[r]=2
        if j:d[j]=Q(2,m)
        v=Q(2,3)if b<=6 and b!=3 else Q(1)
        if r==24 and b==7:v=Q(3,5)
        return bound((3*Z+Q(2,3),d),v)
    E8=[eight(b)for b in range(9) if b!=3 or r==25]
    def stage(m,h=2,exception=False):
        L=Q(1,2) if exception else Q(r-1-m,2)
        T=V(17)if exception else Y
        X=V(m)
        test=[]
        if h>=2:test.append(bound(lin((h*L-1,X),(1,T),(-L,a))))
        for n in range(2,6 if h==1 else 11):
            D=Q(m-n,2)
            test.append(bound(lin((2-h*L-D,a),((h*h*L+D)/2-h-1,X),(h,T),(1,V(n))),1))
        return test
    def prove(label,family,A,B):
        scores=[]
        for F in family:
            for j,c in enumerate(A):
                for k,d in enumerate(B):
                    v=cost(F,c+[d])[1]
                    scores.append((v,F,j,k))
        print(label,len(family),len(A),len(B),'min x 10^9',min(scores),flush=True)
        assert min(scores)[0]>M
    if r==24:
        ends=[bound(V(21),1),bound(tip(r),1),bound(lin((1,Y),(Q(1,2),a)),Q(14143,10000))]
        assert Q(14143,10000)**2>2
    else:ends=[]
    start=[F for F in allF if (1,15)not in F]
    late=[F for F in allF if (1,15)in F]
    C=[[b,c]for b in E8 for c in ends] if ends else [[b]for b in E8]
    prove('12 high',start,C,stage(12))
    C=[[b]for b in E8]
    prove('16 high',late,C,stage(16))
    if r==25:prove('16 high E8',late,C,stage(16,6,True))
    prove('20 high',late,C,stage(20))
    if r==24:prove('20 low',late,C,stage(20,1))
    else:prove('20 low',late,C,[bound(Y,1)])
if __name__=='__main__':
    for r in (24,25):run(r,check)

